#include <REMORA.H>
#include <REMORA_LatLonRegridMath.H>

#include <AMReX_BCRec.H>
#include <AMReX_Box.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_Geometry.H>
#include <AMReX_Interpolater.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <limits>

using namespace amrex;

/*
  Coupling reference context (implementation-side):

  1) Legacy state-passing contract:
     Warner et al. (2010), COAWST, Fig. 5 / Block B.
     REMORA receives atmospheric states and computes surface fluxes internally
     (bulk-physics/COARE-style path).

  2) Future direct flux-passing roadmap:
     COAWST's ATM2OCN_FLUXES pathway (documented in COAWST manuals/workshops
     and exercised in Zambon et al., 2014) motivates direct flux exchange
     (tau_x, tau_y, heat/moisture) instead of state-only exchange.
     COAWST code anchors:
       - Master/mct_roms_wrf.h
       - ROMS/Nonlinear/atm2ocn_flux.F
       - ROMS/Nonlinear/bulk_flux.F
*/

namespace {
constexpr int SSTIndex = 0;

// The relative wind lives in REMORA's bulk fluxes, which a driver passing fluxes skips
void
CheckRelativeWindForcingMode (bool relative_wind, bool use_coupling_driver,
                              REMORA::DriverAtmosForcingMode mode)
{
    if (relative_wind && use_coupling_driver && !REMORA::DriverUsesStateForcing(mode)) {
        amrex::Abort("remora.bulk_flux_relative_wind applies to REMORA's bulk fluxes, but the"
                     " coupling driver passes fluxes, so REMORA computes none");
    }
}

// One pass over the wet cells (mask > 0.5) of one component of a 2D field, on
// the valid region at the field's lowest k. Land cells hold zeros or whatever
// the atmosphere sent over land, so an unmasked min/max says nothing about what
// the ocean actually receives.
//
// min/max skip NaN, which nan_count reports: NaN in a min/max reduction is
// kept or dropped depending on the reduction order, so the result would depend
// on the decomposition. With no finite wet cell, has_finite() is false.
//
// bad_count counts the wet cells outside [lo, hi], NaN included; the test is
// !(lo <= v <= hi) because every comparison with NaN is false. One of them is
// named: the smallest flat (i,j) index, the same cell under any decomposition.
// Collective.
struct WetRangeCheck
{
    amrex::Long wet_cells;
    amrex::Real min_value;
    amrex::Real max_value;
    amrex::Long bad_count;
    amrex::Long nan_count;
    amrex::IntVect example;
    amrex::Real example_value;

    bool has_finite () const { return min_value <= max_value; }
};

WetRangeCheck
CheckWetRange (const amrex::MultiFab& mf, int comp, const amrex::MultiFab& mask,
               amrex::Real lo_bound = -std::numeric_limits<amrex::Real>::max(),
               amrex::Real hi_bound = std::numeric_limits<amrex::Real>::max())
{
    using namespace amrex;
    const Box domain = mf.boxArray().minimalBox();
    const Long nx = domain.length(0);
    const int k0 = domain.smallEnd(2);
    constexpr Long no_cell = std::numeric_limits<Long>::max();
    constexpr Real big = std::numeric_limits<Real>::max();

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum,
              ReduceOpMin, ReduceOpMax, ReduceOpMin> ops;
    ReduceData<Long, Long, Long, Real, Real, Long> data(ops);
    using Tuple = typename decltype(data)::Type;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        Box bx = mfi.validbox();
        bx.makeSlab(2, k0);
        const auto f = mf.const_array(mfi, comp);
        const auto m = mask.const_array(mfi);
        const auto dlo = lbound(domain);
        ops.eval(bx, data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple
        {
            const Real v = f(i,j,k);
            const bool wet = m(i,j,k) > Real(0.5);
            const bool bad = wet && !(v >= lo_bound && v <= hi_bound);
            const bool nan = wet && (v != v);
            const bool finite = wet && !nan;
            const Long flat = Long(j - dlo.y) * nx + Long(i - dlo.x);
            return { wet ? Long(1) : Long(0),
                     bad ? Long(1) : Long(0),
                     nan ? Long(1) : Long(0),
                     finite ? v : big,
                     finite ? v : -big,
                     bad ? flat : no_cell };
        });
    }
    auto r = data.value(ops);
    Long counts[3] = {get<0>(r), get<1>(r), get<2>(r)};
    Real extrema[2] = {get<3>(r), -get<4>(r)};   // max(v) = -min(-v)
    Long first = get<5>(r);
    ParallelDescriptor::ReduceLongSum(counts, 3);
    ParallelDescriptor::ReduceRealMin(extrema, 2);
    ParallelDescriptor::ReduceLongMin(first);

    WetRangeCheck out{counts[0], extrema[0], -extrema[1], counts[1],
                      counts[2], IntVect(0), big};
    if (out.bad_count == 0) { return out; }

    // Only when something is out of range: fetch the named cell's value.
    out.example = IntVect(domain.smallEnd(0) + static_cast<int>(first % nx),
                          domain.smallEnd(1) + static_cast<int>(first / nx),
                          k0);
    // Empty off the owning rank. Exactly one rank owns the cell, so a sum with
    // zero elsewhere carries its value, NaN included, which a min would not.
    const auto here = get_cell_data(mf, out.example);
    out.example_value = here.empty() ? Real(0) : here[comp];
    ParallelDescriptor::ReduceRealSum(out.example_value);
    return out;
}

// -------------------------------------------------------------------------
// NEW: Conservative Sparse Matrix Remap Engine (Reverse: OCN -> ATM)
// -------------------------------------------------------------------------

// Source index region each destination box's stencils actually reference.
//
// The entries in index_mf are *source* indices, and for non-conformal grids they
// routinely fall far outside the destination box's own index range, so staging the
// source on `dst.boxArray()` plus a fixed ghost halo leaves those reads outside
// the valid region - zero at best, out of bounds at worst. Mirror of the same
// helper on the ERF side of the coupling.
//
// The result becomes a BoxArray, which must be globally consistent, hence the
// reduction.
amrex::BoxArray
StagedSourceBoxArray (const amrex::MultiFab& src,
                      const amrex::MultiFab& dst,
                      const amrex::iMultiFab& index_mf,
                      int max_stencil_size)
{
    using namespace amrex;

    const Box src_domain = src.boxArray().minimalBox();
    const int nboxes = static_cast<int>(dst.boxArray().size());
    constexpr int int_big = std::numeric_limits<int>::max();

    Vector<int> lo(2 * nboxes,  int_big);
    Vector<int> hi(2 * nboxes, -int_big);

    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        const Box bx = mfi.validbox();
        auto const& idx = index_mf.const_array(mfi);

        ReduceOps<ReduceOpMin, ReduceOpMin, ReduceOpMax, ReduceOpMax> reduce_op;
        ReduceData<int, int, int, int> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            int i_min = int_big, j_min = int_big, i_max = -int_big, j_max = -int_big;
            for (int m = 0; m < max_stencil_size; ++m) {
                const int si = idx(i, j, k, m * 3);
                const int sj = idx(i, j, k, m * 3 + 1);
                if (si < 0 || sj < 0) { continue; }   // -1 marks an unused slot
                i_min = amrex::min(i_min, si); i_max = amrex::max(i_max, si);
                j_min = amrex::min(j_min, sj); j_max = amrex::max(j_max, sj);
            }
            return {i_min, j_min, i_max, j_max};
        });

        auto const& hv = reduce_data.value(reduce_op);
        lo[2*b  ] = amrex::get<0>(hv); lo[2*b+1] = amrex::get<1>(hv);
        hi[2*b  ] = amrex::get<2>(hv); hi[2*b+1] = amrex::get<3>(hv);
    }

    ParallelDescriptor::ReduceIntMin(lo.dataPtr(), static_cast<int>(lo.size()));
    ParallelDescriptor::ReduceIntMax(hi.dataPtr(), static_cast<int>(hi.size()));

    // The staged boxes must carry the source's index type from the start:
    // intersecting a cell-centered box with a staggered one trips
    // Box::operator&='s sameType assertion.
    const IndexType src_ixtype = src.boxArray().ixType();

    BoxList bl(src_ixtype);
    for (int b = 0; b < nboxes; ++b) {
        Box need;
        if (lo[2*b] > hi[2*b] || lo[2*b+1] > hi[2*b+1]) {
            // No stencil anywhere in this destination box. A BoxArray cannot hold
            // an empty box, so stage a single cell; nothing reads it.
            need = Box(src_domain.smallEnd(), src_domain.smallEnd(), src_ixtype);
        } else {
            need = Box(IntVect(lo[2*b], lo[2*b+1], src_domain.smallEnd(2)),
                       IntVect(hi[2*b], hi[2*b+1], src_domain.bigEnd(2)),
                       src_ixtype);
            need &= src_domain;
        }
        bl.push_back(need);
    }
    return BoxArray(std::move(bl));
}

// fallback_val fills destination cells that no source cell overlaps.
//
// Zero is the wrong default for a physical field: the receiving model cannot tell
// "no data here" from "the ocean says zero", and for an intensive quantity zero is
// not merely inaccurate, it drives the receiver's flux formulas outside their valid
// domain. This mirrors the rationale on the atmosphere->ocean twin at
// ERF/Source/Coupling/ERF_to_REMORA.cpp:122.
//
// The ocean->atmosphere SST lane deliberately leaves this at zero and relies on the
// per-cell coverage flag instead: where REMORA does not cover an ERF cell, ERF keeps
// its own wrflowinp SST rather than consuming a value invented here. That is a
// withholding contract, not a value, so no climatological constant belongs at that
// call site. The parameter exists because the mask blend below needs it and because
// other lanes have a meaningful value to pass.
void
ApplyConservativeRemap (const amrex::MultiFab& src,
                        amrex::MultiFab& dst,
                        const amrex::MultiFab& weight_mf,
                        const amrex::iMultiFab& index_mf,
                        int max_stencil_size,
                        const amrex::MultiFab* dst_mask = nullptr,
                        const amrex::iMultiFab* dst_land_mask = nullptr,
                        amrex::Real fallback_val = amrex::Real(0.0))
{
    using namespace amrex;

    // 1. Data Routing: Route REMORA SST data onto the ERF atmospheric layout,
    // staging exactly the source region the stencils reference.
    MultiFab src_on_dst(StagedSourceBoxArray(src, dst, index_mf, max_stencil_size),
                        dst.DistributionMap(), src.nComp(), 0);
    src_on_dst.setVal(0.0);
    src_on_dst.ParallelCopy(src);

    dst.setVal(0.0);

    // 2. Stencil Application: Execute the local sparse dot product
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Box bx = mfi.tilebox();

        auto const& w_arr   = weight_mf.const_array(mfi);
        auto const& idx_arr = index_mf.const_array(mfi);
        auto const& src_arr = src_on_dst.const_array(mfi);
        auto        dst_arr = dst.array(mfi);
        const bool has_mask = (dst_mask != nullptr);
        auto const& mask_arr = has_mask ? dst_mask->const_array(mfi) : Array4<const Real>{};
        // ERF land mask: 0 = water, anything non-zero is land. Destination cells
        // over land are zeroed out (wet/dry masking only, no vector rotation).
        const bool has_land_mask = (dst_land_mask != nullptr);
        auto const& land_arr = has_land_mask ? dst_land_mask->const_array(mfi) : Array4<const int>{};

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            // No stencil entry at all means no source cell overlapped this
            // destination cell. Hand back the fallback rather than an accumulated
            // zero, and do not apply the masks to it: a masked-out cell still gets
            // evaluated by the receiving model's flux formulas before the mask is
            // applied, so it too must hold an admissible value. Mirrors
            // ERF/Source/Coupling/ERF_to_REMORA.cpp:174.
            if (idx_arr(i, j, k, 0) < 0) {
                dst_arr(i, j, k) = fallback_val;
                return;
            }

            Real sum = 0.0;
            for (int m = 0; m < max_stencil_size; ++m) {
                Real w = w_arr(i, j, k, m);
                if (w > 0.0) {
                    int src_i = idx_arr(i, j, k, m * 3);
                    int src_j = idx_arr(i, j, k, m * 3 + 1);
                    int src_k = idx_arr(i, j, k, m * 3 + 2);

                    sum += w * src_arr(src_i, src_j, src_k);
                }
            }
            // Blend toward the fallback rather than multiplying by the mask.
            // Multiplying drives partially masked cells toward exactly zero, which
            // is right for a flux lane (fallback_val = 0, so this reduces to
            // sum *= mask and is bit-identical) but destructive for an intensive
            // state lane such as SST, where it scales a temperature toward 0 K.
            // Mirrors ERF/Source/Coupling/ERF_to_REMORA.cpp:202.
            if (has_mask) {
                const Real mask = mask_arr(i, j, k);
                sum = mask * sum + (Real(1.0) - mask) * fallback_val;
            }
            // Test against zero, not against 1: ERF stamps lmask = 2 for cells
            // under ImmersedForcing buildings (ERF/Source/ERF_MakeNewArrays.cpp:890),
            // so an == 1 test reads every building as water and hands it a remapped
            // SST. The driver's atmosphere->ocean side already uses the tolerant
            // form (ERFRemoraMultiBlockContainer.cpp:1767), so == 1 also made the
            // two directions disagree about the same cell within one timestep.
            if (has_land_mask && land_arr(i, j, k) != 0) { sum = Real(0.0); }
            dst_arr(i, j, k) = sum;
        });
    }
}

// The boxes of a 3D layout flattened to k = 0, keeping their index type and order, so a
// box of the slab and the 3D box it came from share an MFIter index
amrex::BoxArray
SurfaceSlabLayout (const amrex::BoxArray& ba3d)
{
    amrex::BoxList bl2d = ba3d.boxList();
    for (auto& b : bl2d) { b.setRange(2, 0); }
    return amrex::BoxArray(std::move(bl2d));
}

// Remaps src onto dst with the driver's weights, or copies it where they share a layout
// when there are none (un-stenciled or synthetic runs)
void
RemapOrCopy (const amrex::MultiFab& src, amrex::MultiFab& dst,
             const amrex::MultiFab* weight_mf, const amrex::iMultiFab* index_mf,
             int max_stencil_size, const amrex::iMultiFab* dst_land_mask)
{
    if (weight_mf != nullptr && index_mf != nullptr) {
        ApplyConservativeRemap(src, dst, *weight_mf, *index_mf, max_stencil_size,
                               nullptr, dst_land_mask);
    } else {
        dst.setVal(amrex::Real(0.0));
        dst.ParallelCopy(src, 0, 0, 1);
    }
}
}

amrex::Real
REMORA::EvolveOneStep (amrex::Real /*time*/, amrex::Real /*dt_request*/)
{
    BL_PROFILE("REMORA::EvolveOneStep()");
    Real cur_time = t_new[0];
    const int step = istep[0];

    if (cur_time >= elapsed_time(stop_time)) {
        return zero;
    }

    ComputeDt();
    update_wvel_before_checkpoint_step(step, cur_time, elapsed_time(stop_time));

    int lev = 0;
    int iteration = 1;
    // Must match Evolve's choice: the subcycle-only paths are gated on do_substep, not on
    // which driver ran, and timeStepML does not register the mass flux they read.
    if (max_level == 0 || do_substep) {
        timeStep(lev, cur_time, iteration);
    } else {
        timeStepML(cur_time, iteration);
    }

    cur_time += dt[0];

    WriteAtIntermediateTime(step, cur_time);

    post_timestep(step, cur_time, dt[0]);

    return dt[0];
}

void
REMORA::ConfigureDriverAtmosToOceanCoupling (bool use_coupling_driver,
                                             bool use_two_way_coupling,
                                             DriverAtmosForcingMode active_mode)
{
    // remora.drop_dry_boxes is decided when level 0 is made, and the driver's remap needs a
    // level 0 that covers the domain, so the driver has to be configured before InitData.
    if (use_coupling_driver && !grids.empty() && !grids[0].empty() && level0_has_holes()) {
        amrex::Abort("ConfigureDriverAtmosToOceanCoupling was called after level 0 dropped"
                     " boxes (remora.drop_dry_boxes); call it before InitData");
    }
    running_with_coupling_driver = use_coupling_driver;
    driver_uses_two_way_coupling = use_two_way_coupling;
    driver_atmos_forcing_mode = active_mode;
    CheckRelativeWindForcingMode(solverChoice.bulk_flux_relative_wind,
                                 running_with_coupling_driver, driver_atmos_forcing_mode);
}

void
REMORA::SetLongwaveFromDriver ()
{
    // "constant" is any non-computed type: it makes setup_step pass
    // vec_longwave_down to bulk_fluxes instead of leaving lw_ptr null. The two
    // flags below are what ReadParameters would have derived for that type.
    solverChoice.bulk_flux_type[BulkFlux::LWrad] = BulkForcingType::constant;
    solverChoice.longwave_down   = true;
    solverChoice.longwave_is_net = false;
}

void
REMORA::GetDeckConfiguredAtmosStateLanes (
    std::array<bool, AtmosState::NumTypes>& deck_configured) const
{
    // AtmosState and BulkFlux agree on lanes 0-8 today, but they are separate
    // enums of separate lengths (BulkFlux carries EminusP, which has no driver
    // lane). Map explicitly, so inserting into either breaks the build here
    // rather than silently transposing the answer.
    static constexpr std::array<int, AtmosState::NumTypes> lane_to_bulk_flux {{
        BulkFlux::Uwind, // AtmosState::Uwind
        BulkFlux::Vwind, // AtmosState::Vwind
        BulkFlux::Pair,  // AtmosState::Pair
        BulkFlux::Qair,  // AtmosState::Qair
        BulkFlux::Tair,  // AtmosState::Tair
        BulkFlux::Cloud, // AtmosState::Cloud
        BulkFlux::Rain,  // AtmosState::Rain
        BulkFlux::SWrad, // AtmosState::SWrad
        BulkFlux::LWrad  // AtmosState::LWrad
    }};

    deck_configured.fill(false);
    for (int lane = 0; lane < AtmosState::NumTypes; ++lane) {
        const int idx = lane_to_bulk_flux[lane];
        deck_configured[lane] = solverChoice.bulk_flux_type_specified[idx] ||
                                solverChoice.bulk_flux_value_specified[idx];
    }
}

void
REMORA::SetDriverAtmosToOceanForcingMode (DriverAtmosForcingMode mode)
{
    driver_atmos_forcing_mode = mode;
    CheckRelativeWindForcingMode(solverChoice.bulk_flux_relative_wind,
                                 running_with_coupling_driver, driver_atmos_forcing_mode);
}

void
REMORA::GetAtmosToOceanRhoLayout (amrex::BoxArray& ba,
                                  amrex::DistributionMapping& dm, int lev) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!level0_has_holes(),
        "The atmosphere coupling needs a level 0 that covers the domain; "
        "remora.drop_dry_boxes left boxes out");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        lev >= 0 && lev < static_cast<int>(vec_srflx.size()) && vec_srflx[lev] != nullptr,
        "REMORA::GetAtmosToOceanRhoLayout requires post-InitData rho-point forcing storage.");
    ba = vec_srflx[lev]->boxArray();
    dm = vec_srflx[lev]->DistributionMap();
}

void
REMORA::GetAtmosToOceanUFaceLayout (amrex::BoxArray& ba,
                                    amrex::DistributionMapping& dm) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!level0_has_holes(),
        "The atmosphere coupling needs a level 0 that covers the domain; "
        "remora.drop_dry_boxes left boxes out");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !vec_sustr.empty() && vec_sustr[0] != nullptr,
        "REMORA::GetAtmosToOceanUFaceLayout requires post-InitData u-face forcing storage.");
    ba = vec_sustr[0]->boxArray();
    dm = vec_sustr[0]->DistributionMap();
}

void
REMORA::GetAtmosToOceanVFaceLayout (amrex::BoxArray& ba,
                                    amrex::DistributionMapping& dm) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!level0_has_holes(),
        "The atmosphere coupling needs a level 0 that covers the domain; "
        "remora.drop_dry_boxes left boxes out");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !vec_svstr.empty() && vec_svstr[0] != nullptr,
        "REMORA::GetAtmosToOceanVFaceLayout requires post-InitData v-face forcing storage.");
    ba = vec_svstr[0]->boxArray();
    dm = vec_svstr[0]->DistributionMap();
}

void
REMORA::GetAtmosToOceanPsiCoordinates (const amrex::MultiFab*& x_psi,
                                       const amrex::MultiFab*& y_psi, int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(vec_xp.size()) || lev >= static_cast<int>(vec_yp.size()) ||
        vec_xp[lev] == nullptr || vec_yp[lev] == nullptr) {
        x_psi = nullptr;
        y_psi = nullptr;
        return;
    }
    x_psi = vec_xp[lev].get();
    y_psi = vec_yp[lev].get();
}

void
REMORA::GetAtmosToOceanPsiLonLat (const amrex::MultiFab*& lon_psi,
                                  const amrex::MultiFab*& lat_psi, int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(vec_lonp.size()) || lev >= static_cast<int>(vec_latp.size()) ||
        vec_lonp[lev] == nullptr || vec_latp[lev] == nullptr) {
        lon_psi = nullptr;
        lat_psi = nullptr;
        return;
    }
    lon_psi = vec_lonp[lev].get();
    lat_psi = vec_latp[lev].get();
}

void
REMORA::GetRhoLonLat (const amrex::MultiFab*& lon_rho,
                      const amrex::MultiFab*& lat_rho) const
{
    if (vec_lonr.empty() || vec_latr.empty() ||
        vec_lonr[0] == nullptr || vec_latr[0] == nullptr) {
        lon_rho = nullptr;
        lat_rho = nullptr;
        return;
    }
    lon_rho = vec_lonr[0].get();
    lat_rho = vec_latr[0].get();
}

void
REMORA::GetLandSeaMasks (const amrex::MultiFab*& mskr,
                         const amrex::MultiFab*& msku,
                         const amrex::MultiFab*& mskv, int lev) const
{
    auto at = [lev] (const Vector<std::unique_ptr<MultiFab>>& v) -> const MultiFab* {
        return (lev >= 0 && lev < static_cast<int>(v.size()) && v[lev]) ? v[lev].get() : nullptr;
    };
    mskr = at(vec_mskr);
    msku = at(vec_msku);
    mskv = at(vec_mskv);
}

/*
 * \brief Extracts SST from the 3D conservative state for the atmospheric driver.
 *
 * Reads Temp_comp at the top water-column cell (k_sfc), converts from
 * Celsius to Kelvin, and conservatively remaps the result into state[SSTIndex].
 */
void
REMORA::PackSurfaceState (Vector<MultiFab*>& state,
                          Real /*time*/,
                          const amrex::MultiFab* weight_o2a_mf,
                          const amrex::iMultiFab* index_o2a_mf,
                          int max_stencil_size,
                          const amrex::iMultiFab* dst_land_mask,
                          int lev)
{
    BL_PROFILE("REMORA::PackSurfaceState()");
    if (state.empty() || state[SSTIndex] == nullptr) { return; }

    // REMORA stores temperature in Celsius. Surface is at k=N (top of water column).
    const int k_sfc = cons_new[lev]->boxArray().minimalBox().bigEnd(2);

    // Build a temp MultiFab on REMORA's ba2d (k=0) derived from cons_new's BoxArray.
    const BoxArray ba2d = SurfaceSlabLayout(cons_new[lev]->boxArray());
    MultiFab tmp(ba2d, cons_new[lev]->DistributionMap(), 1, 0);

    for (MFIter mfi(*cons_new[lev]); mfi.isValid(); ++mfi) {
        auto const& c = cons_new[lev]->const_array(mfi);
        auto         t = tmp.array(mfi);
        Box bx = makeSlab(mfi.validbox(), 2, k_sfc);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) {
            // Write to k=0 in tmp (ba2d range); convert Celsius → Kelvin.
            t(i, j, 0) = c(i, j, k_sfc, Temp_comp) + Real(273.15);
        });
    }

    // Surface temperature sanity check on REMORA's own wet cells, in the SST
    // that is about to be sent to the atmosphere: one pass, once per exchange
    // (this runs at pack time, not every ERF substep). Warned the first time
    // and again only when it gets worse; remora.v >= 1 also prints the wet
    // min/max.
    // min/max exclude NaN, so the NaN count is tracked separately. verbose and
    // the reduced values are rank-uniform, so every rank takes the same
    // branches. Level 0 only: a finer level's surface is averaged into level 0's.
    if (lev == 0 && !vec_mskr.empty() && vec_mskr[lev] != nullptr) {
        MultiFab wet(ba2d, cons_new[lev]->DistributionMap(), 1, 0);
        wet.setVal(zero);
        wet.ParallelCopy(*vec_mskr[lev], 0, 0, 1);

        constexpr Real t_lo = Real(273.15 - 2.5);   // below seawater freezing
        constexpr Real t_hi = Real(273.15 + 40.0);
        const WetRangeCheck c = CheckWetRange(tmp, 0, wet, t_lo, t_hi);
        if (verbose >= 1) {
            amrex::Print os;
            os << "REMORA surface temperature over " << c.wet_cells
               << " wet cells: ";
            if (c.has_finite()) {
                os << "min/max = " << c.min_value << " / " << c.max_value
                   << " K";
            } else {
                os << "no finite values";
            }
            os << "\n";
        }
        // With no finite wet cell, min/max are the +/-max sentinels, which
        // never compare as worse; the NaN count still does.
        const bool worse = c.min_value < m_warned_surface_temp_min ||
                           c.max_value > m_warned_surface_temp_max ||
                           c.nan_count > m_warned_surface_temp_nan;
        if (c.bad_count > 0 && worse) {
            m_warned_surface_temp_min =
                std::min(m_warned_surface_temp_min, c.min_value);
            m_warned_surface_temp_max =
                std::max(m_warned_surface_temp_max, c.max_value);
            m_warned_surface_temp_nan =
                std::max(m_warned_surface_temp_nan, c.nan_count);
            amrex::Print os;
            os << "WARNING: REMORA surface temperature outside [" << t_lo
               << ", " << t_hi << "] K on " << c.bad_count << " of "
               << c.wet_cells << " wet cells (" << c.nan_count << " NaN";
            if (c.has_finite()) {
                os << "; min/max " << c.min_value << " / " << c.max_value
                   << " K";
            }
            os << "; e.g. REMORA (" << c.example[0] << "," << c.example[1]
               << ") = " << c.example_value
               << " K). Repeated only if it gets worse.\n";
        }
    }

    RemapOrCopy(tmp, *state[SSTIndex], weight_o2a_mf, index_o2a_mf, max_stencil_size,
                dst_land_mask);
}

/*
 * \brief Remaps the top-level ocean current onto the driver's layout as east and north
 *        components.
 *
 * What COAWST's mct_roms_wrf.h sends to WRF (with ROMS's CURVGRID rotation), taken here
 * from the top level of the new velocity.
 */
void
REMORA::PackSurfaceCurrents (MultiFab& east_dst, MultiFab& north_dst,
                             const MultiFab* weight_o2a_mf,
                             const iMultiFab* index_o2a_mf,
                             int max_stencil_size,
                             const iMultiFab* dst_land_mask,
                             int lev)
{
    BL_PROFILE("REMORA::PackSurfaceCurrents()");
    const int k_sfc = cons_new[lev]->boxArray().minimalBox().bigEnd(2);
    const BoxArray ba2d = SurfaceSlabLayout(cons_new[lev]->boxArray());
    MultiFab east(ba2d, cons_new[lev]->DistributionMap(), 1, 0);
    MultiFab north(ba2d, cons_new[lev]->DistributionMap(), 1, 0);

    const bool has_angle = !vec_angler.empty() && vec_angler[lev] != nullptr;
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(east, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& u = xvel_new[lev]->const_array(mfi);
        auto const& v = yvel_new[lev]->const_array(mfi);
        auto const& mskr = vec_mskr[lev]->const_array(mfi);
        auto const& angle = has_angle ? vec_angler[lev]->const_array(mfi)
                                      : Array4<const Real>{};
        auto const& e_arr = east.array(mfi);
        auto const& n_arr = north.array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            const Real xi  = Real(0.5) * (u(i,j,k_sfc) + u(i+1,j,k_sfc));
            const Real eta = Real(0.5) * (v(i,j,k_sfc) + v(i,j+1,k_sfc));
            // Turning the grid axes back by the angle gives east and north
            Real e = xi, n = eta;
            if (has_angle) {
                latlon_regrid::rotate_to_grid(xi, eta, -angle(i,j,0), e, n);
            }
            e_arr(i,j,0) = e * mskr(i,j,0);
            n_arr(i,j,0) = n * mskr(i,j,0);
        });
    }

    // A destination point with no ocean under it gets the remap's zero fallback: a surface
    // at rest
    RemapOrCopy(east, east_dst, weight_o2a_mf, index_o2a_mf, max_stencil_size, dst_land_mask);
    RemapOrCopy(north, north_dst, weight_o2a_mf, index_o2a_mf, max_stencil_size, dst_land_mask);
}

namespace {
// Sets every negative air humidity in the driver's states to hair. The driver sends a negative
// humidity where the atmosphere has no value for a cell (a cell it does not cover, or land),
// and the cell takes the constant remora.air_humidity instead. This runs before anything
// reads the states, so the interpolation onto finer levels never mixes the negative value
// with real ones. It changes the driver's own buffers, so applying the same buffers again
// leaves them as they are.
void
replace_missing_driver_humidity (const Vector<MultiFab*>& states, Real hair)
{
    if (states.size() <= AtmosState::Qair || states[AtmosState::Qair] == nullptr) { return; }
    MultiFab& qair = *states[AtmosState::Qair];
    const IntVect ng = qair.nGrowVect();
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(qair, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& q = qair.array(mfi);
        ParallelFor(mfi.growntilebox(ng), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (q(i,j,k) < Real(0.0)) { q(i,j,k) = hair; }
        });
    }
}
}

/*
 * \brief Receives atmospheric states from the driver and applies unit conversions.
 */
void
REMORA::ApplyAtmosphericStates (const Vector<MultiFab*>& states, Real /*time*/)
{
    BL_PROFILE("REMORA::ApplyAtmosphericStates()");
    running_with_coupling_driver = true;
    driver_atmos_forcing_mode = DriverAtmosForcingMode::State;
    driver_atmos_state_from_driver.fill(false);
    if (finest_level < 0) { return; }

    replace_missing_driver_humidity(states, solverChoice.Hair);
    apply_atmospheric_states_on_level(0, states);
    fill_driver_fields_on_finer_levels();
}

void
REMORA::ApplyAtmosphericStatesOnLevels (const Vector<Vector<MultiFab*>>& states,
                                        const Vector<const MultiFab*>& coverage, Real /*time*/)
{
    BL_PROFILE("REMORA::ApplyAtmosphericStatesOnLevels()");
    running_with_coupling_driver = true;
    driver_atmos_forcing_mode = DriverAtmosForcingMode::State;
    driver_atmos_state_from_driver.fill(false);
    if (finest_level < 0 || states.empty()) { return; }

    // Every level's states, before level 0's are interpolated onto the finer levels
    for (const auto& states_lev : states) {
        replace_missing_driver_humidity(states_lev, solverChoice.Hair);
    }
    apply_atmospheric_states_on_level(0, states[0]);
    apply_driver_lanes_on_finer_levels(states, coverage);
}

/*
 * \brief Puts the driver's atmospheric states on one level, converting units and turning
 *        the wind onto the grid's axes.
 *
 * Level 0's states are on the driver's layout and only their valid cells are taken. A finer
 * level's are on the receiving field's own layout and include its ghost cells, which were
 * filled from the level below, so the conversions cover the ghost cells there too.
 */
namespace {
// a * value + b in every cell of a driver lane put on level lev: the valid cells on level 0,
// where only those hold the driver's values until the ghost cells are filled, and the ghost
// cells too on a finer level, where every cell holds them
void
convert_driver_lane (int lev, MultiFab& mf, Real a, Real b)
{
    if (lev == 0) {
        if (a != one) { mf.mult(a, 0, 1, 0); }
        if (b != zero) { mf.plus(b, 0, 1, 0); }
        return;
    }
    const IntVect ng = mf.nGrowVect();
    for (MFIter mfi(mf, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const& v = mf.array(mfi);
        ParallelFor(mfi.growntilebox(ng), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            v(i,j,k) = a * v(i,j,k) + b;
        });
    }
}
}

void
REMORA::apply_atmospheric_states_on_level (int lev, const Vector<MultiFab*>& states)
{

    // Wind (m/s), eastward and northward at rho points: turned here onto the grid's axes,
    // which takes both components
    const bool has_uwind = vec_uwind[lev] != nullptr && states.size() > AtmosState::Uwind &&
                           states[AtmosState::Uwind] != nullptr;
    const bool has_vwind = vec_vwind[lev] != nullptr && states.size() > AtmosState::Vwind &&
                           states[AtmosState::Vwind] != nullptr;
    const bool has_angle = !vec_angler.empty() && vec_angler[lev] != nullptr;
    if (has_uwind != has_vwind && has_angle) {
        amrex::Abort("The coupled driver supplied only one of Uwind and Vwind. They come east and "
                     "north and are rotated onto the grid together, so it must supply both.");
    }
    if (has_uwind) {
        copy_driver_lane(lev, *vec_uwind[lev], *states[AtmosState::Uwind]);
        driver_atmos_state_from_driver[AtmosState::Uwind] = true;
    }
    if (has_vwind) {
        copy_driver_lane(lev, *vec_vwind[lev], *states[AtmosState::Vwind]);
        driver_atmos_state_from_driver[AtmosState::Vwind] = true;
    }
    // On level 0 only the valid cells hold the driver's values until the ghost cells are
    // filled. On a finer level every cell does, so every cell the angle reaches is turned.
    if (has_uwind && has_vwind && has_angle) {
        if (lev == 0) {
            rotate_to_grid_axes(*vec_uwind[lev], *vec_vwind[lev], *vec_angler[lev], true);
        } else {
            const IntVect ng = amrex::min(vec_uwind[lev]->nGrowVect(), vec_angler[lev]->nGrowVect());
            for (MFIter mfi(*vec_uwind[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const& u = vec_uwind[lev]->array(mfi);
                auto const& v = vec_vwind[lev]->array(mfi);
                auto const& a = vec_angler[lev]->const_array(mfi);
                ParallelFor(mfi.growntilebox(ng), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    const Real e = u(i,j,k), n = v(i,j,k);
                    latlon_regrid::rotate_to_grid(e, n, a(i,j,0), u(i,j,k), v(i,j,k));
                });
            }
        }
    }
    if (has_uwind) { vec_uwind[lev]->FillBoundary(geom[lev].periodicity()); }
    if (has_vwind) { vec_vwind[lev]->FillBoundary(geom[lev].periodicity()); }

    // Atmospheric pressure: Pa → mb (REMORA bulk flux expects mb)
    if (vec_Pair[lev] != nullptr) {
        if (states.size() > AtmosState::Pair && states[AtmosState::Pair] != nullptr) {
            copy_driver_lane(lev, *vec_Pair[lev], *states[AtmosState::Pair]);
            convert_driver_lane(lev, *vec_Pair[lev], Real(0.01), zero);
            vec_Pair[lev]->FillBoundary(geom[lev].periodicity());
            driver_atmos_state_from_driver[AtmosState::Pair] = true;
        }
    }

    // Air temperature: K → °C (REMORA stores/uses Celsius internally)
    if (vec_Tair[lev] != nullptr) {
        if (states.size() > AtmosState::Tair && states[AtmosState::Tair] != nullptr) {
            copy_driver_lane(lev, *vec_Tair[lev], *states[AtmosState::Tair]);
            convert_driver_lane(lev, *vec_Tair[lev], one, Real(-273.15));
            vec_Tair[lev]->FillBoundary(geom[lev].periodicity());
            driver_atmos_state_from_driver[AtmosState::Tair] = true;
        }
    }

    // Specific humidity (kg/kg), cloud fraction [0-1], rain, SW/LW radiation: no unit
    // conversion
    const std::pair<int, Vector<std::unique_ptr<MultiFab>>*> unconverted[] = {
        {AtmosState::Qair, &vec_qair},   {AtmosState::Cloud, &vec_cloud},
        {AtmosState::Rain, &vec_rain},   {AtmosState::SWrad, &vec_srflx},
        {AtmosState::LWrad, &vec_longwave_down},
    };
    for (const auto& [lane, mf_vec] : unconverted) {
        MultiFab* mf = (*mf_vec)[lev].get();
        if (mf == nullptr) { continue; }
        if (lane < static_cast<int>(states.size()) && states[lane] != nullptr) {
            copy_driver_lane(lev, *mf, *states[lane]);
            mf->FillBoundary(geom[lev].periodicity());
            driver_atmos_state_from_driver[lane] = true;
        }
    }
}

/*
 * \brief Copies a driver lane into the field that receives it on a level: on level 0 the
 *        valid cells from the driver's layout, on a finer level the whole field from a lane
 *        on the field's own layout.
 */
void
REMORA::copy_driver_lane (int lev, MultiFab& dst, const MultiFab& src)
{
    if (lev == 0) {
        dst.ParallelCopy(src, 0, 0, 1);
    } else {
        MultiFab::Copy(dst, src, 0, 0, 1, dst.nGrowVect());
    }
}

/*
 * \brief The field a driver lane is put into on a level, which also gives the layout a finer
 *        level's lane is built on.
 */
MultiFab*
REMORA::driver_lane_target (int lane, int lev)
{
    if (driver_atmos_forcing_mode == DriverAtmosForcingMode::State) {
        switch (lane) {
            case AtmosState::Uwind: return vec_uwind[lev].get();
            case AtmosState::Vwind: return vec_vwind[lev].get();
            case AtmosState::Pair:  return vec_Pair[lev].get();
            case AtmosState::Qair:  return vec_qair[lev].get();
            case AtmosState::Tair:  return vec_Tair[lev].get();
            case AtmosState::Cloud: return vec_cloud[lev].get();
            case AtmosState::Rain:  return vec_rain[lev].get();
            case AtmosState::SWrad: return vec_srflx[lev].get();
            case AtmosState::LWrad: return vec_longwave_down[lev].get();
            default: return nullptr;
        }
    }
    switch (lane) {
        case AtmosFluxes::TauX:
        case AtmosFluxes::TauY:
            ensure_stress_rho_arrays(lev);
            return (lane == AtmosFluxes::TauX) ? vec_sustr_rho[lev].get() : vec_svstr_rho[lev].get();
        case AtmosFluxes::SHflux: return vec_shflx[lev].get();
        case AtmosFluxes::LHflux: return vec_lhflx[lev].get();
        case AtmosFluxes::SWrad:  return vec_srflx[lev].get();
        case AtmosFluxes::LWrad:  return vec_lrflx[lev].get();
        case AtmosFluxes::Rain:   return vec_rain[lev].get();
        case AtmosFluxes::Evap:   return vec_evap[lev].get();
        default: return nullptr;
    }
}

/*
 * \brief Puts the driver's lanes on every level above 0 that it sent lanes for, in the
 *        current forcing mode.
 *
 * Each level's lane starts as the lane of the level below interpolated onto it, ghost cells
 * included. The level's own remapped values then go over it. A cell the remap fully covers is
 * simply replaced, and a cell it does not reach keeps the value from below. A cell at the edge
 * of the source's refined patch is only partly covered, so it takes the area-weighted average
 *
 *     lane = f * remapped + (1 - f) * from below,
 *
 * where f is the covered fraction of the cell. The lane is then converted and masked
 * on the level as level 0's is, and is the level below for the next one. Levels the driver
 * sent nothing for are filled from the level below, as when it exchanges on level 0 only.
 */
namespace {
// Sets every ghost cell of mf outside geom's domain, in the directions that are not
// periodic, to the value of the nearest cell inside it. The ghost cells inside the domain
// must be filled already: a ghost cell beyond a domain corner takes its value from one.
void
fill_ghosts_outside_domain_from_edge (MultiFab& mf, const Geometry& geom)
{
    Box dom = geom.Domain();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (geom.isPeriodic(dir)) { dom.grow(dir, mf.nGrow(dir)); }
    }
    const IntVect lo = dom.smallEnd();
    const IntVect hi = dom.bigEnd();
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.fabbox();
        if (dom.contains(gbx)) { continue; }
        auto const& a = mf.array(mfi);
        ParallelFor(gbx, mf.nComp(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
        {
            const int ii = amrex::min(amrex::max(i, lo[0]), hi[0]);
            const int jj = amrex::min(amrex::max(j, lo[1]), hi[1]);
            const int kk = amrex::min(amrex::max(k, lo[2]), hi[2]);
            if (ii != i || jj != j || kk != k) { a(i,j,k,n) = a(ii,jj,kk,n); }
        });
    }
}
}

void
REMORA::apply_driver_lanes_on_finer_levels (const Vector<Vector<MultiFab*>>& lanes,
                                            const Vector<const MultiFab*>& coverage)
{
    const bool state_mode = (driver_atmos_forcing_mode == DriverAtmosForcingMode::State);
    Vector<MultiFab*> below = lanes[0];
    Vector<std::unique_ptr<MultiFab>> below_storage;

    for (int lev = 1; lev <= finest_level; ++lev) {
        if (lev >= static_cast<int>(lanes.size()) || lanes[lev].empty()) {
            fill_driver_fields_on_finer_levels(lev);
            return;
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev < static_cast<int>(coverage.size()) && coverage[lev] != nullptr,
            "The coupled driver sent lanes for a level above 0 without their coverage");
        const MultiFab& cover = *coverage[lev];

        const Vector<MultiFab*>& in = lanes[lev];
        // A lane missing here would leave this level with the last exchange's values
        for (int lane = 0; lane < static_cast<int>(lanes[0].size()); ++lane) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                lanes[0][lane] == nullptr ||
                (lane < static_cast<int>(in.size()) && in[lane] != nullptr),
                "The coupled driver sent a lane on level 0 but not on a level above it");
        }
        Vector<std::unique_ptr<MultiFab>> mine(in.size());
        Vector<MultiFab*> mine_ptr(in.size(), nullptr);
        for (int lane = 0; lane < static_cast<int>(in.size()); ++lane) {
            if (in[lane] == nullptr || lane >= static_cast<int>(below.size()) ||
                below[lane] == nullptr) { continue; }
            MultiFab* target = driver_lane_target(lane, lev);
            if (target == nullptr) { continue; }

            mine[lane] = std::make_unique<MultiFab>(target->boxArray(), target->DistributionMap(),
                                                    1, target->nGrowVect());
            MultiFab& f = *mine[lane];
            // The interpolation reads the level below past its boxes and, at the domain
            // edge, past the domain, so it takes a copy with filled ghost cells
            const IntVect gc = target->nGrowVect() + IntVect(AMREX_D_DECL(1, 1, 0));
            MultiFab crse(below[lane]->boxArray(), below[lane]->DistributionMap(), 1, gc);
            crse.setVal(zero);
            MultiFab::Copy(crse, *below[lane], 0, 0, 1, 0);
            crse.FillBoundary(geom[lev-1].periodicity());
            fill_ghosts_outside_domain_from_edge(crse, geom[lev-1]);
            FillCoarsePatch(lev, t_new[lev], &f, &crse, foextrap_bc());

            // The remapped lane and its coverage on this lane's layout
            MultiFab in_here(f.boxArray(), f.DistributionMap(), 1, 0);
            in_here.ParallelCopy(*in[lane], 0, 0, 1);
            MultiFab cover_here(f.boxArray(), f.DistributionMap(), 1, 0);
            cover_here.ParallelCopy(cover, 0, 0, 1);
            for (MFIter mfi(f, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const& v = f.array(mfi);
                auto const& r = in_here.const_array(mfi);
                auto const& c = cover_here.const_array(mfi);
                ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    const Real frac = amrex::min(Real(1.0), amrex::max(Real(0.0), c(i,j,k)));
                    v(i,j,k) = frac * r(i,j,k) + (one - frac) * v(i,j,k);
                });
            }
            f.FillBoundary(geom[lev].periodicity());
            mine_ptr[lane] = mine[lane].get();
        }

        if (state_mode) {
            apply_atmospheric_states_on_level(lev, mine_ptr);
        } else {
            apply_atmospheric_fluxes_on_level(lev, mine_ptr);
        }
        below = mine_ptr;
        below_storage = std::move(mine);
    }
}

/*
 * \brief Fills a driver-supplied surface field on every level above 0 by interpolation
 *        from the level below, the way levels above 0 get NetCDF surface forcing.
 *
 * The driver exchanges fields on level 0 only. FillCoarsePatch gives the components it
 * fills consecutive boundary records starting at the one it is given, and only the first
 * of those is foextrap_bc(), so each component is filled on its own, through a
 * single-component alias (FillCoarsePatch reads coarse component 0).
 */
void
REMORA::fill_finer_levels_from_driver (Vector<std::unique_ptr<MultiFab>>& mf_vec, int lev_min)
{
    for (int lev = std::max(lev_min, 1); lev <= finest_level; ++lev) {
        if (mf_vec[lev] == nullptr || mf_vec[lev-1] == nullptr) { continue; }
        for (int n = 0; n < mf_vec[lev]->nComp(); ++n) {
            MultiFab fine_n(*mf_vec[lev], amrex::make_alias, n, 1);
            MultiFab crse_n(*mf_vec[lev-1], amrex::make_alias, n, 1);
            FillCoarsePatch(lev, t_new[lev], &fine_n, &crse_n, foextrap_bc());
        }
    }
}

/*
 * \brief Fills every field the driver supplied on the last exchange on levels 1 and up,
 *        from level 0 through each level in turn.
 *
 * Called at each exchange and after each regrid, since a regrid makes the finer levels'
 * surface fields again with their input-file values. Level 0's fields are not changed
 * between exchanges. Values the driver sent for levels above 0 are not kept, so after a
 * regrid those levels take level 0's values until the next exchange.
 * Levels above 0 are always filled from level 0 up, because a finer level's masked
 * stress and fluxes would carry land zeros into wet cells of the next level.
 */
void
REMORA::fill_driver_fields_on_finer_levels (int lev_min)
{
    if (!running_with_coupling_driver) { return; }

    if (driver_atmos_forcing_mode == DriverAtmosForcingMode::State) {
        const std::pair<int, Vector<std::unique_ptr<MultiFab>>*> received[] = {
            {AtmosState::Uwind, &vec_uwind}, {AtmosState::Vwind, &vec_vwind},
            {AtmosState::Pair, &vec_Pair},   {AtmosState::Qair, &vec_qair},
            {AtmosState::Tair, &vec_Tair},   {AtmosState::Cloud, &vec_cloud},
            {AtmosState::Rain, &vec_rain},   {AtmosState::SWrad, &vec_srflx},
            {AtmosState::LWrad, &vec_longwave_down},
        };
        for (const auto& [lane, mf_vec] : received) {
            if (driver_atmos_state_from_driver[lane]) {
                fill_finer_levels_from_driver(*mf_vec, lev_min);
            }
        }
        return;
    }

    // Levels above 0 interpolate the level-0 fluxes, then mask them with their own land
    for (auto* mf_vec : {&vec_sustr, &vec_svstr, &vec_srflx, &vec_lrflx, &vec_lhflx,
                         &vec_shflx, &vec_stflux, &vec_rain, &vec_evap}) {
        fill_finer_levels_from_driver(*mf_vec, lev_min);
    }
    auto apply_mask = [] (MultiFab* mf, const MultiFab* mask) {
        if (mf == nullptr || mask == nullptr) { return; }
        const IntVect ng = amrex::min(mf->nGrowVect(), mask->nGrowVect());
        for (int n = 0; n < mf->nComp(); ++n) {
            MultiFab::Multiply(*mf, *mask, 0, n, 1, ng);
        }
    };
    for (int lev = std::max(lev_min, 1); lev <= finest_level; ++lev) {
        apply_mask(vec_sustr[lev].get(), vec_msku[lev].get());
        apply_mask(vec_svstr[lev].get(), vec_mskv[lev].get());
        apply_mask(vec_stflux[lev].get(), vec_mskr[lev].get());
    }
}

void
REMORA::ApplyAtmosphericFluxes (const Vector<MultiFab*>& states, Real /*time*/)
{
    BL_PROFILE("REMORA::ApplyAtmosphericFluxes()");
    running_with_coupling_driver = true;
    driver_atmos_forcing_mode = DriverAtmosForcingMode::Flux;
    driver_atmos_state_from_driver.fill(false);
    if (finest_level < 0) { return; }

    if (!apply_atmospheric_fluxes_on_level(0, states)) { return; }
    fill_driver_fields_on_finer_levels();
    report_atmospheric_fluxes();
}

void
REMORA::ApplyAtmosphericFluxesOnLevels (const Vector<Vector<MultiFab*>>& states,
                                        const Vector<const MultiFab*>& coverage, Real /*time*/)
{
    BL_PROFILE("REMORA::ApplyAtmosphericFluxesOnLevels()");
    running_with_coupling_driver = true;
    driver_atmos_forcing_mode = DriverAtmosForcingMode::Flux;
    driver_atmos_state_from_driver.fill(false);
    if (finest_level < 0 || states.empty()) { return; }

    if (!apply_atmospheric_fluxes_on_level(0, states[0])) { return; }
    apply_driver_lanes_on_finer_levels(states, coverage);
    report_atmospheric_fluxes();
}

/*
 * \brief Puts the driver's atmospheric fluxes on one level and assembles the surface
 *        stress and tracer fluxes from them. Returns false, changing nothing, when a lane
 *        or a receiving field is missing.
 *
 * Level 0's lanes are on the driver's layout and only their valid cells are taken; a finer
 * level's are on the receiving field's own layout, ghost cells included (see
 * apply_atmospheric_states_on_level).
 */
bool
REMORA::apply_atmospheric_fluxes_on_level (int lev, const Vector<MultiFab*>& states)
{

    if (states.size() <= AtmosFluxes::Evap ||
        states[AtmosFluxes::TauX] == nullptr ||
        states[AtmosFluxes::TauY] == nullptr ||
        states[AtmosFluxes::SHflux] == nullptr ||
        states[AtmosFluxes::LHflux] == nullptr ||
        states[AtmosFluxes::SWrad] == nullptr ||
        states[AtmosFluxes::LWrad] == nullptr ||
        states[AtmosFluxes::Rain] == nullptr ||
        states[AtmosFluxes::Evap] == nullptr ||
        vec_sustr[lev] == nullptr || vec_svstr[lev] == nullptr ||
        vec_stflux[lev] == nullptr || vec_mskr[lev] == nullptr ||
        vec_msku[lev] == nullptr || vec_mskv[lev] == nullptr ||
        vec_srflx[lev] == nullptr || vec_lrflx[lev] == nullptr ||
        vec_lhflx[lev] == nullptr || vec_shflx[lev] == nullptr ||
        vec_rain[lev] == nullptr || vec_evap[lev] == nullptr) {
        return false;
    }

    const Real Hscale2 = one / (solverChoice.rho0 * Cp);
    const Real rho0 = solverChoice.rho0;

    MultiFab shflux_tmp(vec_shflx[lev]->boxArray(), vec_shflx[lev]->DistributionMap(), 1,
                        vec_shflx[lev]->nGrowVect());
    MultiFab lhflux_tmp(vec_lhflx[lev]->boxArray(), vec_lhflx[lev]->DistributionMap(), 1,
                        vec_lhflx[lev]->nGrowVect());
    MultiFab lwflux_tmp(vec_lrflx[lev]->boxArray(), vec_lrflx[lev]->DistributionMap(), 1,
                        vec_lrflx[lev]->nGrowVect());

    // The stress (N m-2), eastward and northward at rho points: made kinematic and turned
    // onto the grid's axes there, then averaged to the u and v points, as set_smflux does
    // with the stress from a lat-lon forcing file. The sign turns the atmosphere's flux
    // of momentum into the ocean's surface stress. msku and mskv then zero every face with
    // land on either side, as before.
    ensure_stress_rho_arrays(lev);
    for (auto* tau : {vec_sustr_rho[lev].get(), vec_svstr_rho[lev].get()}) { tau->setVal(zero); }
    copy_driver_lane(lev, *vec_sustr_rho[lev], *states[AtmosFluxes::TauX]);
    copy_driver_lane(lev, *vec_svstr_rho[lev], *states[AtmosFluxes::TauY]);
    convert_driver_lane(lev, *vec_sustr_rho[lev], -one / rho0, zero);
    convert_driver_lane(lev, *vec_svstr_rho[lev], -one / rho0, zero);
    rho_vector_to_grid_axes(lev, vec_sustr_rho, vec_svstr_rho, true, true);
    average_stress_to_faces(lev, *vec_sustr_rho[lev], *vec_svstr_rho[lev]);
    FillPatch(lev, t_old[lev], *vec_sustr[lev], GetVecOfPtrs(vec_sustr), foextrap_periodic_bc(),
              BdyVars::null, 0, false, false);
    FillPatch(lev, t_old[lev], *vec_svstr[lev], GetVecOfPtrs(vec_svstr), foextrap_periodic_bc(),
              BdyVars::null, 0, false, false);

    shflux_tmp.setVal(zero);
    copy_driver_lane(lev, shflux_tmp, *states[AtmosFluxes::SHflux]);
    shflux_tmp.FillBoundary(geom[lev].periodicity());

    lhflux_tmp.setVal(zero);
    copy_driver_lane(lev, lhflux_tmp, *states[AtmosFluxes::LHflux]);
    lhflux_tmp.FillBoundary(geom[lev].periodicity());

    lwflux_tmp.setVal(zero);
    copy_driver_lane(lev, lwflux_tmp, *states[AtmosFluxes::LWrad]);
    lwflux_tmp.FillBoundary(geom[lev].periodicity());

    vec_srflx[lev]->setVal(zero);
    copy_driver_lane(lev, *vec_srflx[lev], *states[AtmosFluxes::SWrad]);
    vec_srflx[lev]->FillBoundary(geom[lev].periodicity());

    vec_rain[lev]->setVal(zero);
    copy_driver_lane(lev, *vec_rain[lev], *states[AtmosFluxes::Rain]);
    vec_rain[lev]->FillBoundary(geom[lev].periodicity());

    vec_evap[lev]->setVal(zero);
    copy_driver_lane(lev, *vec_evap[lev], *states[AtmosFluxes::Evap]);
    vec_evap[lev]->FillBoundary(geom[lev].periodicity());

    vec_lrflx[lev]->setVal(zero);
    vec_lhflx[lev]->setVal(zero);
    vec_shflx[lev]->setVal(zero);
    vec_stflux[lev]->setVal(zero);

    for (MFIter mfi(*vec_sustr[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Array4<Real> const& sustr = vec_sustr[lev]->array(mfi);
        Array4<const Real> const& msku = vec_msku[lev]->const_array(mfi);
        Box ubx = mfi.grownnodaltilebox(0, IntVect(NGROW,NGROW,0));
        Box ubxD = ubx;
        ubxD.makeSlab(2,0);
        ParallelFor(ubxD, [=] AMREX_GPU_DEVICE (int i, int j, int ) {
            sustr(i,j,0) *= msku(i,j,0);
        });
    }

    for (MFIter mfi(*vec_svstr[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Array4<Real> const& svstr = vec_svstr[lev]->array(mfi);
        Array4<const Real> const& mskv = vec_mskv[lev]->const_array(mfi);
        Box vbx = mfi.grownnodaltilebox(1, IntVect(NGROW,NGROW,0));
        Box vbxD = vbx;
        vbxD.makeSlab(2,0);

        ParallelFor(vbxD, [=] AMREX_GPU_DEVICE (int i, int j, int ) {
            svstr(i,j,0) *= mskv(i,j,0);
        });
    }

    for (MFIter mfi(*vec_stflux[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Array4<Real> const& stflux = vec_stflux[lev]->array(mfi);
        Array4<Real> const& lrflx = vec_lrflx[lev]->array(mfi);
        Array4<Real> const& lhflx = vec_lhflx[lev]->array(mfi);
        Array4<Real> const& shflx = vec_shflx[lev]->array(mfi);
        Array4<const Real> const& mskr = vec_mskr[lev]->const_array(mfi);
        Array4<const Real> const& srflx = vec_srflx[lev]->const_array(mfi);
        Array4<const Real> const& rain = vec_rain[lev]->const_array(mfi);
        Array4<const Real> const& evap = vec_evap[lev]->const_array(mfi);
        Array4<const Real> const& shflux = shflux_tmp.const_array(mfi);
        Array4<const Real> const& lhflux = lhflux_tmp.const_array(mfi);
        Array4<const Real> const& lwflux = lwflux_tmp.const_array(mfi);

        Box gbx2 = mfi.growntilebox(IntVect(NGROW,NGROW,0));
        Box gbx2D = gbx2;
        gbx2D.makeSlab(2,0);

        ParallelFor(gbx2D, [=] AMREX_GPU_DEVICE (int i, int j, int ) {
            lrflx(i,j,0) = lwflux(i,j,0) * Hscale2;
            lhflx(i,j,0) = -lhflux(i,j,0) * Hscale2;
            shflx(i,j,0) = -shflux(i,j,0) * Hscale2;
            stflux(i,j,0,Temp_comp) =
                (srflx(i,j,0) * Hscale2 + lrflx(i,j,0) + lhflx(i,j,0) + shflx(i,j,0))
                * mskr(i,j,0);
            stflux(i,j,0,Salt_comp) =
                mskr(i,j,0) * (evap(i,j,0) - rain(i,j,0)) / rhow;
        });
    }

    vec_sustr[lev]->FillBoundary(geom[lev].periodicity());
    vec_svstr[lev]->FillBoundary(geom[lev].periodicity());
    vec_srflx[lev]->FillBoundary(geom[lev].periodicity());
    vec_lrflx[lev]->FillBoundary(geom[lev].periodicity());
    vec_lhflx[lev]->FillBoundary(geom[lev].periodicity());
    vec_shflx[lev]->FillBoundary(geom[lev].periodicity());
    vec_stflux[lev]->FillBoundary(geom[lev].periodicity());
    vec_rain[lev]->FillBoundary(geom[lev].periodicity());
    vec_evap[lev]->FillBoundary(geom[lev].periodicity());
    vec_stflux[lev]->FillBoundary(geom[lev].periodicity());
    return true;
}

/*
 * \brief Prints the range of the level-0 fluxes over the wet cells, once per run, or at every
 *        exchange with remora.v >= 1.
 */
void
REMORA::report_atmospheric_fluxes ()
{
    // Once per run, or every exchange at remora.v >= 1. verbose is a ParmParse
    // value, so every rank takes the same branch around the collectives.
    if (m_reported_atm_flux_validation && verbose < 1) { return; }
    m_reported_atm_flux_validation = true;

    struct Row { const char* name; const MultiFab* mf; int comp; const MultiFab* mask; };
    const Row rows[] = {
        {"sustr",        vec_sustr[0].get(),  0,         vec_msku[0].get()},
        {"svstr",        vec_svstr[0].get(),  0,         vec_mskv[0].get()},
        {"stflux(Temp)", vec_stflux[0].get(), Temp_comp, vec_mskr[0].get()},
        {"stflux(Salt)", vec_stflux[0].get(), Salt_comp, vec_mskr[0].get()},
        {"srflx",        vec_srflx[0].get(),  0,         vec_mskr[0].get()},
        {"lrflx",        vec_lrflx[0].get(),  0,         vec_mskr[0].get()},
        {"lhflx",        vec_lhflx[0].get(),  0,         vec_mskr[0].get()},
        {"shflx",        vec_shflx[0].get(),  0,         vec_mskr[0].get()},
    };
    amrex::Print() << "REMORA ApplyAtmosphericFluxes validation (wet cells only; srflx W/m2, "
                   << "others kinematic):\n";
    for (const auto& r : rows) {
        const WetRangeCheck e = CheckWetRange(*r.mf, r.comp, *r.mask);
        amrex::Print os;
        os << "  " << r.name << ": ";
        if (e.wet_cells == 0) {
            os << "no wet cells";
        } else if (!e.has_finite()) {
            os << "all " << e.wet_cells << " wet cells NaN";
        } else {
            os << "min=" << e.min_value << " max=" << e.max_value;
            if (e.nan_count > 0) { os << " (" << e.nan_count << " NaN)"; }
        }
        os << "\n";
    }
}
