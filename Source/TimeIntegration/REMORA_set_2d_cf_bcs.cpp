#include <iomanip>
#include <limits>
#include <REMORA.H>
#include <REMORA_PhysBCFunct.H>
#include <REMORA_BitwiseDiff.H>

using namespace amrex;

namespace {
    PhysBCFunctNoOp no_bc;

/** \brief On an interface face the set mask covers, the velocity that carries the parent's
 *         flux Dflux through the depth averaged across the face (zeta component know plus h),
 *         unless that depth is not positive. (di,dj) points across the face: (1,0) for u, (0,1)
 *         for v. */
struct SetCFFace
{
    Array4<Real> vel;
    Array4<Real const> Dflux;
    Array4<int const> cmask;
    Array4<Real const> zeta;
    Array4<Real const> h;
    Array4<Real const> msk;
    int set_mask, know, knew, di, dj;

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    void operator() (int i, int j, int) const noexcept
    {
        if (cmask(i,j,0) != set_mask) { return; }

        Real D = Real(0.5) * (h(i-di,j-dj,0,0) + zeta(i-di,j-dj,0,know) +
                              h(i   ,j   ,0,0) + zeta(i   ,j   ,0,know));
        if (D <= zero) { return; }

        // D is positive here. An optimized CPU build may evaluate this on faces that return
        // above too, with zeros loaded in place of their values. Flooring |D| keeps the division
        // valid there without turning a negative D into a tiny divisor that would overflow.
        vel(i,j,0,knew) = Dflux(i,j,0)
                        / amrex::max(amrex::Math::abs(D), std::numeric_limits<Real>::min())
                        * msk(i,j,0);
    }
};

/** \brief Replace each group of nr faces along the interface by their mean.
 *
 * ROMS gives every fine face under one parent face the same parent flux: get_persisted2d
 * copies DU_avg2 at the donor face picked by integer division of the fine index, and
 * put_refine2d and u2dbc_im scale it by the edge-length ratio. AMReX's face interpolator gives
 * the flux a linear variation along the interface instead. Both make the fine fluxes sum to
 * the parent's; they differ in how the total is shared out. That interpolation being
 * conservative, the group mean is the parent value, so averaging turns the linear profile back
 * into ROMS's constant one.
 *
 * Only groups lying wholly inside a box are touched, and only faces the set mask covers, so
 * faces the parent never wrote keep their zero.
 */
void group_average_faces (MultiFab& mf, const iMultiFab& mask, int set_mask, int tdir, int nr)
{
    if (nr <= 1) { return; }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();
        const auto& a = mf.array(mfi);
        const auto& m = mask.const_array(mfi);
        const int lo_t = bx.smallEnd(tdir);
        const int hi_t = bx.bigEnd(tdir);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            const int t  = (tdir == 0) ? i : j;
            const int t0 = amrex::coarsen(t, nr) * nr;
            // one thread per group, and only where the whole group is in this box
            if (t != t0 || t0 < lo_t || t0 + nr - 1 > hi_t) { return; }
            Real sum = Real(0.0);
            int  cnt = 0;
            for (int s = t0; s < t0 + nr; ++s) {
                const int si = (tdir == 0) ? s : i;
                const int sj = (tdir == 0) ? j : s;
                if (m(si,sj,k) != set_mask) { continue; }
                sum += a(si,sj,k); ++cnt;
            }
            if (cnt == 0) { return; }
            // cnt is positive here; the floor keeps the division valid where an optimized CPU
            // build evaluates it on groups that return above
            const Real avg = sum / Real(amrex::max(cnt, 1));
            for (int s = t0; s < t0 + nr; ++s) {
                const int si = (tdir == 0) ? s : i;
                const int sj = (tdir == 0) ? j : s;
                if (m(si,sj,k) != set_mask) { continue; }
                a(si,sj,k) = avg;
            }
        });
    }
}
}

/**
 * Store this level's barotropic mass flux per unit cell edge length, for a finer level to
 * interpolate.
 *
 * @param[in] lev            level of refinement
 * @param[in] dt_lev         baroclinic time step just taken at level
 */
void
REMORA::store_2d_flux (int lev, Real dt_lev)
{
    BL_PROFILE("REMORA::store_2d_flux()");
    Dubar_dt_old[lev] = Dubar_dt[lev];
    Dubar_dt[lev] = dt_lev;

    // The previous step's end-of-step value is this step's start-of-step value: DU_avg2 is
    // accumulated during a step and only meaningful once it is over.
    MultiFab::Copy(*vec_Dubar_old[lev], *vec_Dubar_new[lev], 0, 0, 1,
                   vec_Dubar_new[lev]->nGrowVect());
    MultiFab::Copy(*vec_Dvbar_old[lev], *vec_Dvbar_new[lev], 0, 0, 1,
                   vec_Dvbar_new[lev]->nGrowVect());

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*vec_Dubar_new[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Array4<Real const> const& on_u    = vec_metric_u[lev]->const_array(mfi,MetricU::on_u);
        Array4<Real const> const& DU_avg2 = vec_DU_avg2[lev]->const_array(mfi);
        Array4<Real      > const& Dubar   = vec_Dubar_new[lev]->array(mfi);

        Box ubx = mfi.grownnodaltilebox(0,IntVect(NGROW,NGROW,0));
        ubx.makeSlab(2,0);

        // DU_avg2 is the flux through a whole face, m^3/s. Dividing by on_u leaves D*ubar,
        // so a finer face can multiply its own edge length back in and the fine fluxes sum
        // to the coarse one. Passing ubar across, or the raw flux, loses that.
        ParallelFor(ubx, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            Dubar(i,j,0) = DU_avg2(i,j,0) / on_u(i,j,0);
        });
    }

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*vec_Dvbar_new[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Array4<Real const> const& om_v    = vec_metric_v[lev]->const_array(mfi,MetricV::om_v);
        Array4<Real const> const& DV_avg2 = vec_DV_avg2[lev]->const_array(mfi);
        Array4<Real      > const& Dvbar   = vec_Dvbar_new[lev]->array(mfi);

        Box vbx = mfi.grownnodaltilebox(1,IntVect(NGROW,NGROW,0));
        vbx.makeSlab(2,0);

        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            Dvbar(i,j,0) = DV_avg2(i,j,0) / om_v(i,j,0);
        });
    }

    // With no previous step's flux -- the first step, after the level was (re)made, or after a
    // restart from a checkpoint without it -- extrapolate rather than leave old at the zero it
    // was initialised with. Only remora.time_interp_flux and remora.cf_flux_trend read old.
    if (Dubar_fresh[lev]) {
        MultiFab::Copy(*vec_Dubar_old[lev], *vec_Dubar_new[lev], 0, 0, 1,
                       vec_Dubar_new[lev]->nGrowVect());
        MultiFab::Copy(*vec_Dvbar_old[lev], *vec_Dvbar_new[lev], 0, 0, 1,
                       vec_Dvbar_new[lev]->nGrowVect());
        Dubar_dt_old[lev] = dt_lev;
        Dubar_fresh[lev] = 0;
    }
}

/**
 * The parent's barotropic flux per unit edge length (Dubar, Dvbar), interpolated in time onto
 * this level's interface faces and, with cf_flux_pc, made piecewise constant along them; zero
 * on every other face.
 *
 * It depends only on the data the parent registered, which register_coarse_data replaces
 * (bumping cf_crse_gen), the time and the layout. The fast steps of one fine step all ask
 * for it at that step's t_old, so the result is kept per level and made again only when the
 * generation, the time or the layout changes. remora.cf_2d_fill_cache = 0 makes it on every
 * call, and 2 makes it afresh on every reuse as well and aborts if it differs.
 *
 * @param[in   ] lev    level of refinement
 * @param[in   ] time   simulation time to interpolate the parent's flux to
 * @param[inout] store  where the result is kept, per level
 * @return the u- and v-face fluxes, valid until the next call for this level and store
 */
std::pair<const MultiFab*, const MultiFab*>
REMORA::cf_interface_flux_at (int lev, Real time, Vector<CFInterfaceFlux>& store)
{
    if (int(store.size()) <= lev) { store.resize(lev+1); }
    CFInterfaceFlux& c = store[lev];
    const long gen = (int(cf_crse_gen.size()) >= lev) ? cf_crse_gen[lev-1] : -1;

    const MultiFab& du = *vec_Dubar_new[lev];
    const MultiFab& dv = *vec_Dvbar_new[lev];
    const bool same_layout = c.u && c.u->boxArray() == du.boxArray()
                          && c.u->DistributionMap() == du.DistributionMap()
                          && c.v->boxArray() == dv.boxArray()
                          && c.v->DistributionMap() == dv.DistributionMap();
    const long reg_u = FPr_Dubar[lev-1].RegCount();
    const long reg_v = FPr_Dvbar[lev-1].RegCount();

    auto form = [&] (MultiFab& Dubar_cf, MultiFab& Dvbar_cf)
    {
        Dubar_cf.setVal(zero);
        Dvbar_cf.setVal(zero);

        FPr_Dubar[lev-1].FillSet(Dubar_cf, time, no_bc, domain_bcs_type);
        FPr_Dvbar[lev-1].FillSet(Dvbar_cf, time, no_bc, domain_bcs_type);

        // an x-face varies along y across the interface, and a y-face along x
        if (cf_flux_pc) {
            const int set_mask = FPr_Dubar[lev-1].GetSetMaskVal();
            const IntVect rr = refRatio(lev-1);
            group_average_faces(Dubar_cf, *FPr_Dubar[lev-1].GetMask(), set_mask, 1, rr[1]);
            group_average_faces(Dvbar_cf, *FPr_Dvbar[lev-1].GetMask(), set_mask, 0, rr[0]);
        }
    };

    if (cf_2d_fill_cache > 0 && same_layout && gen >= 0 && c.gen == gen && c.time == time
        && c.reg_u == reg_u && c.reg_v == reg_v) {
        if (cf_2d_fill_cache == 2) {
            MultiFab fu(du.boxArray(), du.DistributionMap(), 1, du.nGrowVect());
            MultiFab fv(dv.boxArray(), dv.DistributionMap(), 1, dv.nGrowVect());
            form(fu, fv);
            const Long ndiff = count_bitwise_diff(fu, *c.u, 1, fu.nGrowVect())
                             + count_bitwise_diff(fv, *c.v, 1, fv.nGrowVect());
            if (ndiff > 0) {
                amrex::Abort("remora.cf_2d_fill_cache = 2: the kept interface flux of level "
                             + std::to_string(lev) + " differs from a fresh one in "
                             + std::to_string(ndiff) + " points");
            }
        }
        return {c.u.get(), c.v.get()};
    }

    BL_PROFILE("REMORA::cf_interface_flux_at()");
    // Forming the flux exchanges data between boxes, so it must not run inside a
    // BoxLocalLoops scope; callers there form it first, so that this call hits the cache
#ifdef AMREX_USE_GPU
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!Gpu::inNoSyncRegion(),
        "cf_interface_flux: the interface flux must be formed outside a BoxLocalLoops scope");
#endif
    if (!same_layout) {
        c.u = std::make_unique<MultiFab>(du.boxArray(), du.DistributionMap(), 1, du.nGrowVect());
        c.v = std::make_unique<MultiFab>(dv.boxArray(), dv.DistributionMap(), 1, dv.nGrowVect());
    }
    form(*c.u, *c.v);

    c.gen  = gen;
    c.reg_u = reg_u;
    c.reg_v = reg_v;
    c.time = time;
    return {c.u.get(), c.v.get()};
}

/**
 * The parent's barotropic flux on this level's interface faces at one fast step. Without
 * cf_flux_trend it is the same for all the fast steps of a step. With it, the flux is linear in
 * time, so it is formed at the two ends of the step and combined here, without communication.
 * frac exceeds 1 on the last fast steps, which run past the end of the step.
 *
 * @param[in] lev   level of refinement
 * @param[in] time  simulation time at the start of this level's step
 * @param[in] frac  time of the fast step, as a fraction of this level's step
 * @return the u- and v-face fluxes, valid until the next call for this level
 */
std::pair<const MultiFab*, const MultiFab*>
REMORA::cf_interface_flux (int lev, Real time, Real frac)
{
    const auto start = cf_interface_flux_at(lev, time, cf_iface_flux);
    if (!cf_flux_trend) { return start; }
    const auto end = cf_interface_flux_at(lev, t_new[lev], cf_iface_flux_end);

    if (int(cf_iface_flux_now.size()) <= lev) { cf_iface_flux_now.resize(lev+1); }
    CFInterfaceFlux& c = cf_iface_flux_now[lev];
    const CFInterfaceFlux& s = cf_iface_flux[lev];

    const bool same_layout = c.u && c.u->boxArray() == start.first->boxArray()
                          && c.u->DistributionMap() == start.first->DistributionMap();
    if (!same_layout) {
        c.u = std::make_unique<MultiFab>(start.first->boxArray(),
                                         start.first->DistributionMap(), 1, 0);
        c.v = std::make_unique<MultiFab>(start.second->boxArray(),
                                         start.second->DistributionMap(), 1, 0);
    } else if (cf_2d_fill_cache > 0 && c.gen == s.gen && c.reg_u == s.reg_u
               && c.reg_v == s.reg_v && c.time == time && c.frac == frac) {
        return {c.u.get(), c.v.get()};
    }

    MultiFab::LinComb(*c.u, one-frac, *start.first , 0, frac, *end.first , 0, 0, 1, 0);
    MultiFab::LinComb(*c.v, one-frac, *start.second, 0, frac, *end.second, 0, 0, 1, 0);
    c.gen   = s.gen;
    c.reg_u = s.reg_u;
    c.reg_v = s.reg_v;
    c.time  = time;
    c.frac  = frac;
    return {c.u.get(), c.v.get()};
}

/**
 * Centroid in time of the weights with which advance_2d averages the fast steps' fluxes into
 * DU_avg2, as a fraction of the baroclinic step: the average of a flux linear in time is its
 * value there. The weights are those of cff2_wt in advance_2d. A predictor averages the flux at
 * the start of its fast step, a corrector the one at the end.
 */
Real
REMORA::flux_avg2_centroid () const
{
    const Vector<Real>& w = vec_weight2;
    Real centroid = w[0];
    for (int m = 1; m <= nfast; ++m) {
        centroid += Real(m) * (Real(8.0)*w[m] - w[m+1]) / Real(12.0);
        if (m < nfast) { centroid += Real(m+1) * Real(5.0)/Real(12.0)*w[m]; }
    }
    return centroid / Real(ndtfast);
}

/**
 * Register this level's barotropic flux for the finer level as a linear function of time: its
 * average over the step just taken, plus the rate of change since the previous step's average
 * times the time from a reference point. The reference point is the mean over the finer level's
 * steps of the times their averages DU_avg2 represent, so the trend adds nothing to the
 * transport through the interface over the step.
 *
 * @param[in   ] lev       level of refinement
 * @param[in   ] time      simulation time at start of the step just taken
 * @param[in   ] dt_lev    baroclinic time step at level
 * @param[inout] patcher   fill patcher of the finer level to register with
 * @param[in   ] flux_old  flux per unit edge length averaged over the previous step
 * @param[in   ] flux_new  flux per unit edge length averaged over the step just taken
 */
void
REMORA::register_flux_trend (int lev, Real time, Real dt_lev, REMORAFillPatcher& patcher,
                             const MultiFab& flux_old, const MultiFab& flux_new)
{
    BL_PROFILE("REMORA::register_flux_trend()");
    const Real nsub     = Real(nsubsteps[lev+1]);
    const Real centroid = flux_avg2_centroid();
    const Real ref      = (Real(0.5) * (nsub - one) + centroid) / nsub;
    // Change over this step: the time between the two averages depends on both steps' lengths
    const Real change   = dt_lev / (centroid * dt_lev + (one - centroid) * Dubar_dt_old[lev]);
    const Real c_start  = -ref * change;
    const Real c_end    = (one - ref) * change;

    const IntVect ng = flux_new.nGrowVect();
    MultiFab flux_start(flux_new.boxArray(), flux_new.DistributionMap(), 1, ng);
    MultiFab flux_end  (flux_new.boxArray(), flux_new.DistributionMap(), 1, ng);
    MultiFab::LinComb(flux_start, one+c_start, flux_new, 0, -c_start, flux_old, 0, 0, 1, ng);
    MultiFab::LinComb(flux_end  , one+c_end  , flux_new, 0, -c_end  , flux_old, 0, 0, 1, ng);
    patcher.RegisterCoarseData({&flux_start, &flux_end}, {time, time + dt_lev});
}

/**
 * Set the normal barotropic velocity on this level's coarse-fine interface from the parent's
 * time-averaged mass flux, as ROMS does in put_refine2d (nesting.F):
 *
 *     ubar_f = Dubar_c / D_f,    D_f = 0.5*(h + zeta)_{i-1} + 0.5*(h + zeta)_i
 *
 * D comes from know; ROMS instead uses one time index for both sides: u2dbc_im.F's nested branch
 * builds D from zeta(kout) and writes ubar(kout), and put_refine2d uses indx1 for both. Since
 * the next half-step forms DUon = ubar(krhs)*D(krhs) with krhs equal to this knew, ROMS
 * recovers Dubar_parent exactly while this carries an extra D(knew)/D(know). Measured at most
 * 1.2e-07 on the step-1 Channel_Test interface velocity, against a 2.4e-03 artifact, with no
 * change to Dogbone volume drift or the Channel_Test blow-up.
 *
 * Momentum only. setup_step resets all three zeta components to Zt_avg1, so what a finer
 * level interpolates for the free surface is already the parent's fast-time average -- as in
 * ROMS, where set_zeta runs ahead of put_refine2d.
 *
 * @param[in] lev            level of refinement
 * @param[in] time           simulation time to interpolate the parent's flux to
 * @param[in] know           zeta time component to take the sea surface height from
 * @param[in] knew           ubar/vbar time component to set
 * @param[in] frac           time of component knew, as a fraction of this level's step
 */
void
REMORA::set_2d_cf_bcs (int lev, Real time, int know, int knew, Real frac)
{
    if (lev == 0 || cf_set_width < 0) { return; }

    BL_PROFILE("REMORA::set_2d_cf_bcs()");

    // Overwrites what the fill patchers just set from the parent's ubar, which would not
    // conserve mass. Every fast step: unlike a ROMS contact point on a physical perimeter,
    // these faces are interior and the barotropic solver rewrites them.
    const int set_mask = FPr_Dubar[lev-1].GetSetMaskVal();

    const auto [pu, pv] = cf_interface_flux(lev, time, frac);
    const MultiFab& Dubar_cf = *pu;
    const MultiFab& Dvbar_cf = *pv;

    // The masks carry no ghost cells, so the valid (tile) boxes are exactly the regions they
    // cover. On GPU one launch per box sets the u- and the v-faces.
    const bool both_in_one = Gpu::inLaunchRegion();
    if (both_in_one) {
        // Box b of ubar, vbar and the fields they read runs in the same launch, on box b's
        // stream
        AMREX_ASSERT(amrex::convert(vec_ubar[lev]->boxArray(), IntVect(0))
                         == amrex::convert(vec_vbar[lev]->boxArray(), IntVect(0))
                     && amrex::convert(vec_ubar[lev]->boxArray(), IntVect(0))
                         == vec_zeta[lev]->boxArray()
                     && vec_ubar[lev]->DistributionMap() == vec_vbar[lev]->DistributionMap()
                     && vec_ubar[lev]->DistributionMap() == vec_zeta[lev]->DistributionMap()
                     && Dubar_cf.DistributionMap() == vec_ubar[lev]->DistributionMap()
                     && Dvbar_cf.DistributionMap() == vec_vbar[lev]->DistributionMap());
        for (MFIter mfi(*vec_ubar[lev]); mfi.isValid(); ++mfi)
        {
            const int b = mfi.index();
            ParallelFor(vec_ubar[lev]->box(b), vec_vbar[lev]->box(b),
                        SetCFFace{vec_ubar[lev]->array(b), Dubar_cf.const_array(b),
                                  FPr_Dubar[lev-1].GetMask()->const_array(b),
                                  vec_zeta[lev]->const_array(b), vec_h[lev]->const_array(b),
                                  vec_msku[lev]->const_array(b), set_mask, know, knew, 1, 0},
                        SetCFFace{vec_vbar[lev]->array(b), Dvbar_cf.const_array(b),
                                  FPr_Dvbar[lev-1].GetMask()->const_array(b),
                                  vec_zeta[lev]->const_array(b), vec_h[lev]->const_array(b),
                                  vec_mskv[lev]->const_array(b), set_mask, know, knew, 0, 1});
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(*vec_ubar[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi )
        {
            ParallelFor(mfi.tilebox(),
                        SetCFFace{vec_ubar[lev]->array(mfi), Dubar_cf.const_array(mfi),
                                  FPr_Dubar[lev-1].GetMask()->const_array(mfi),
                                  vec_zeta[lev]->const_array(mfi), vec_h[lev]->const_array(mfi),
                                  vec_msku[lev]->const_array(mfi), set_mask, know, knew, 1, 0});
        }
    }

    // Diagnostic: the fine level is not written to NetCDF, so dump the imposed u-face values
    // here. The last block printed for a step is the one the step ends on.
    // one block per baroclinic step: only the first fast step, from cf_print_iface onward.
    // cf_print_iface = N lines up with ROMS child history record N.
    if (cf_print_iface >= 0 && istep[0] >= cf_print_iface) {
#ifdef AMREX_USE_GPU
        // Host loops over Array4s that live in device memory, so they would fault here.
        // Staging every fab through the pinned arena is not worth it for a diagnostic.
        static bool warned = false;
        if (!warned) {
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Warning("remora.cf_print_iface is host-only; ignored on a GPU build");
            }
            warned = true;
        }
#else
        const auto dx_p = geom[lev].CellSizeArray();
        const auto lo_p = geom[lev].ProbLoArray();
        for (MFIter mfi(*vec_ubar[lev]); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            auto const& ubar  = vec_ubar[lev]->const_array(mfi);
            auto const& cmask = FPr_Dubar[lev-1].GetMask()->const_array(mfi);
            const auto lo = lbound(bx); const auto hi = ubound(bx);
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    if (cmask(i,j,0) != set_mask) { continue; }
                    amrex::AllPrint() << "[IFACE] lev " << lev
                        << " t " << std::setprecision(12) << time
                        << " told0 " << t_old[0] << " tnew0 " << t_new[0]
                        << " i " << i << " j " << j
                        << " x " << lo_p[0] + i * dx_p[0]
                        << " y " << lo_p[1] + (j + Real(0.5)) * dx_p[1]
                        << " ubar " << std::setprecision(12) << ubar(i,j,0,knew) << "\n";
                }
            }
        }

        // The neighbourhood of the western interface at mid-channel: what the fine level
        // actually holds in and around its ghost region, which no output file carries.
        for (MFIter mfi(*vec_zeta[lev]); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const auto lo = lbound(bx); const auto hi = ubound(bx);
            auto const& zeta  = vec_zeta[lev]->const_array(mfi);
            auto const& ubar  = vec_ubar[lev]->const_array(mfi);
            auto const& cmask = FPr_Dubar[lev-1].GetMask()->const_array(mfi);
            const int jmid = (lo.y + hi.y) / 2;
            int iface = -1;
            for (int i = lo.x; i <= hi.x; ++i) {
                if (cmask(i,jmid,0) == set_mask) { iface = i; break; }
            }
            if (iface < 0) { continue; }
            for (int off = -3; off <= 3; ++off) {
                const int i = iface + off;
                amrex::AllPrint() << "[HALO] lev " << lev
                    << " t " << std::setprecision(12) << time
                    << " j " << jmid << " off " << off << " i " << i
                    << " x " << lo_p[0] + i * dx_p[0]
                    << " zeta_know " << zeta(i,jmid,0,know)
                    << " zeta_knew " << zeta(i,jmid,0,knew)
                    << " ubar_know " << ubar(i,jmid,0,know)
                    << " ubar_knew " << ubar(i,jmid,0,knew)
                    << " mask " << cmask(i,jmid,0) << "\n";
            }
            break;   // one box is enough for this diagnostic
        }
#endif
    }

    if (!both_in_one) {
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(*vec_vbar[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi )
        {
            ParallelFor(mfi.tilebox(),
                        SetCFFace{vec_vbar[lev]->array(mfi), Dvbar_cf.const_array(mfi),
                                  FPr_Dvbar[lev-1].GetMask()->const_array(mfi),
                                  vec_zeta[lev]->const_array(mfi), vec_h[lev]->const_array(mfi),
                                  vec_mskv[lev]->const_array(mfi), set_mask, know, knew, 0, 1});
        }
    }
}

/**
 * Impose the parent's barotropic mass flux directly on the coarse-fine interface faces.
 *
 * set_2d_cf_bcs writes a velocity, which the solver then turns back into a flux using its own
 * depth at a different time index, so the flux it actually carries is not the one imposed.
 * Writing the flux itself makes the transport exact whatever the depth does.
 *
 * @param[in]     lev       level of refinement
 * @param[in]     time      simulation time to interpolate the parent's flux to
 * @param[inout]  mf_DUon   barotropic u-flux
 * @param[inout]  mf_DVom   barotropic v-flux
 * @param[in]     frac      time of the fluxes, as a fraction of this level's step
 */
void
REMORA::set_2d_cf_flux (int lev, Real time, MultiFab& mf_DUon, MultiFab& mf_DVom, Real frac)
{
    if (lev == 0 || cf_set_width < 0) { return; }

    BL_PROFILE("REMORA::set_2d_cf_flux()");

    const int set_mask = FPr_Dubar[lev-1].GetSetMaskVal();

    const auto [pu, pv] = cf_interface_flux(lev, time, frac);
    const MultiFab& Dubar_cf = *pu;
    const MultiFab& Dvbar_cf = *pv;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(mf_DUon, TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Array4<Real      > const& DUon  = mf_DUon.array(mfi);
        Array4<Real const> const& Dubar = Dubar_cf.const_array(mfi);
        Array4<int  const> const& cmask = FPr_Dubar[lev-1].GetMask()->const_array(mfi);
        Array4<Real const> const& on_u  = vec_metric_u[lev]->const_array(mfi,MetricU::on_u);
        Array4<Real const> const& msku  = vec_msku[lev]->const_array(mfi);

        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            if (cmask(i,j,0) != set_mask) { return; }

            DUon(i,j,0) = Dubar(i,j,0) * on_u(i,j,0) * msku(i,j,0);
        });
    }

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(mf_DVom, TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Array4<Real      > const& DVom  = mf_DVom.array(mfi);
        Array4<Real const> const& Dvbar = Dvbar_cf.const_array(mfi);
        Array4<int  const> const& cmask = FPr_Dvbar[lev-1].GetMask()->const_array(mfi);
        Array4<Real const> const& om_v  = vec_metric_v[lev]->const_array(mfi,MetricV::om_v);
        Array4<Real const> const& mskv  = vec_mskv[lev]->const_array(mfi);

        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            if (cmask(i,j,0) != set_mask) { return; }

            DVom(i,j,0) = Dvbar(i,j,0) * om_v(i,j,0) * mskv(i,j,0);
        });
    }
}
