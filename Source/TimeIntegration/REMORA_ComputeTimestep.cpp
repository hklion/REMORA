#include <REMORA.H>

#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

using namespace amrex;

namespace {
/**
 * Barotropic Courant number sqrt(g h) * dtfast * sqrt(pm^2 + pn^2) above which a fixed time
 * step draws a warning. Measured, not derived, on the three-level Advection case under the
 * lockstep driver (Advection_3L_lockstep_plotint with fewer fast steps): over 40 steps its
 * finest level survived at 1.08 and 1.45 and failed from 1.74 up. The limit is not sharp, since
 * 1.97 survived while 1.74 failed, so the warning starts below the lowest failure seen.
 */
constexpr Real fast_step_courant_limit = Real(1.4);

/**
 * x with enough significant digits, three at least, that it reads as greater than limit
 */
std::string digits_above (Real x, Real limit)
{
    std::string str;
    for (int prec = 3; prec <= 17; ++prec) {
        std::ostringstream os;
        os << std::setprecision(prec) << x;
        str = os.str();
        if (std::stod(str) > limit) { break; }
    }
    return str;
}

/**
 * x rounded down to three significant digits, so that it does not exceed x as printed
 */
Real round_down_3_digits (Real x)
{
    if (x <= zero) { return x; }
    const Real scale = std::pow(Real(10), std::floor(std::log10(x)) - Real(2));
    return std::floor(x / scale) * scale;
}
}

/**
 * Report the per-level timestep hierarchy: nsubsteps[lev] baroclinic steps per parent step,
 * each subdivided ndtfast times. Must follow ComputeDt, since dt is seeded to
 * bogus_large_value.
 */
void
REMORA::print_timestep_hierarchy () const
{
    // No hierarchy to report, and estTimeStep's verbose output already covers dt. Nothing
    // else prints the derived values, and no test exercises estTimeStep -- every input sets
    // remora.fixed_dt -- so this is the practical check that dt and dtfast came out right.
    if (max_level == 0) { return; }

    amrex::Print() << "\n Timestep hierarchy"
                   << "  (remora.do_substep = " << do_substep
                   << ", remora.ndtfast = " << ndtfast
                   << ", nfast = " << nfast << ")\n"
                   << " ==================\n\n"
                   << "  Level  Ref ratio   Substeps  Fast steps      Slow dt      Fast dt\n"
                   << "                    per lev-1  per lev-0          (s)          (s)\n";

    // Running product of the substep counts: barotropic work per level-0 step.
    int cum_substeps = 1;

    for (int lev = 0; lev <= finest_level; ++lev)
    {
        cum_substeps *= nsubsteps[lev];

        std::ostringstream ratio;
        if (lev == 0) {
            ratio << "---";
        } else {
            ratio << ref_ratio[lev-1][0] << " x " << ref_ratio[lev-1][1];
        }

        amrex::Print() << "  " << std::setw(5) << lev
                       << "  " << std::setw(9) << ratio.str()
                       << "  " << std::setw(9) << nsubsteps[lev]
                       << "  " << std::setw(10) << cum_substeps * ndtfast
                       << "  " << std::setw(11) << std::fixed << std::setprecision(4) << dt[lev]
                       << "  " << std::setw(11) << std::fixed << std::setprecision(4)
                                               << dt[lev] / Real(ndtfast)
                       << "\n";
    }
    amrex::Print() << std::endl;
}

void
REMORA::ComputeDt ()
{
    Vector<Real> dt_tmp(finest_level+1);

    // estTimeStep reads w unless it returns the fixed dt straight away
    if (fixed_dt <= zero || verbose) {
        update_wvel();
    }

    for (int lev = 0; lev <= finest_level; ++lev)
    {
        dt_tmp[lev] = estTimeStep(lev);
    }

    ParallelDescriptor::ReduceRealMin(&dt_tmp[0], dt_tmp.size());

    Real dt_0 = dt_tmp[0];
    int n_factor = 1;
    for (int lev = 0; lev <= finest_level; ++lev) {
        dt_tmp[lev] = amrex::min(dt_tmp[lev], change_max*dt[lev]);
        n_factor *= nsubsteps[lev];
        dt_0 = amrex::min(dt_0, n_factor*dt_tmp[lev]);
    }

    // dt_0 is identical on every rank here, so this aborts collectively. The
    // bogus_large_value test is the load-bearing one: if no estimate replaces the
    // sentinel, it reaches this point intact, and the stop_time clamp below would
    // turn it into a single step covering the entire run. The change_max cap above
    // cannot catch it, since dt[] is itself seeded to bogus_large_value.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt_0 > zero && std::isfinite(dt_0) &&
                                     dt_0 < bogus_large_value,
                                     "REMORA::ComputeDt: computed a non-positive, "
                                     "non-finite, or unusably large level-0 dt");

    // Limit dt's by the value of stop_time.
    const Real stop_elapsed = elapsed_time(stop_time);
    const Real eps = Real(1.e-3)*dt_0;
    if (t_new[0] + dt_0 > stop_elapsed - eps) {
        dt_0 = stop_elapsed - t_new[0];
    }

    dt[0] = dt_0;
    for (int lev = 1; lev <= finest_level; ++lev) {
        dt[lev] = dt[lev-1] / nsubsteps[lev];
    }

    warn_unstable_fixed_dt();
}

/**
 * Warn when remora.fixed_dt gives some level a fast step that may be unstable: one whose
 * barotropic Courant number sqrt(g h) * dtfast * sqrt(pm^2 + pn^2) exceeds
 * fast_step_courant_limit. dtfast is dt_lev / ndtfast, where dt_lev is the step the level
 * takes: fixed_dt divided by the substep counts of the levels down to it, so under the lockstep
 * driver or remora.dt_ref_ratio = 1 every level takes the level-0 step. Each level is checked
 * once per layout, the first time ComputeDt sees it. The levels made at initialization are
 * checked before the first step; a level that a regrid inside a coarse step adds or remakes
 * takes that step first and is checked at the start of the next coarse step. A level is warned
 * about again only when its Courant number exceeds the largest already reported for it.
 * Only prints: the time step is not changed.
 */
void
REMORA::warn_unstable_fixed_dt ()
{
    if (fixed_dt <= zero) { return; }

    if (int(fixed_dt_checked_grids.size()) <= finest_level) {
        fixed_dt_checked_grids.resize(finest_level+1);
        fixed_dt_warned_courant.resize(finest_level+1, zero);
    }

    Real dt_lev = fixed_dt;
    for (int lev = 0; lev <= finest_level; ++lev) {
        if (lev > 0) { dt_lev /= nsubsteps[lev]; }

        // The same on every rank, so the reduction below is collective
        if (fixed_dt_checked_grids[lev] == grids[lev]) { continue; }
        fixed_dt_checked_grids[lev] = grids[lev];

        const Real inv_bt = max_gravity_wave_rate(lev);
        if (inv_bt <= zero) { continue; }

        // A level whose grids move at every regrid would otherwise repeat its warning
        const Real courant = dt_lev / Real(ndtfast) * inv_bt;
        if (courant <= fast_step_courant_limit || courant <= fixed_dt_warned_courant[lev]) {
            continue;
        }
        fixed_dt_warned_courant[lev] = courant;

        // Either change brings the level's Courant number to at most the limit; the fixed_dt is
        // rounded down so that the value printed does too. dt_lev / fixed_dt is the share of
        // the level-0 step this level takes.
        const int  ndtfast_needed = static_cast<int>(
            std::ceil(dt_lev * inv_bt / fast_step_courant_limit));
        const Real fixed_dt_max   = round_down_3_digits(
            fast_step_courant_limit * Real(ndtfast) / inv_bt * (fixed_dt / dt_lev));
        amrex::Print() << std::setprecision(3)
                       << "WARNING: remora.fixed_dt may be unstable: the fast step of "
                       << dt_lev / Real(ndtfast) << " s gives a barotropic Courant number of "
                       << digits_above(courant, fast_step_courant_limit) << " on level " << lev
                       << ", above " << fast_step_courant_limit << ". Fast steps past this have"
                       << " grown from roundoff until the run failed. Set remora.ndtfast to at"
                       << " least " << ndtfast_needed << ", or remora.fixed_dt to at most "
                       << fixed_dt_max << "." << std::endl;
    }
}

/**
 * The largest external gravity wave rate on a level, sqrt(g*|h|) * sqrt(pm^2 + pn^2), over
 * its wet cells (mskr > 0.5) and all ranks: the inverse of the gravity wave time step limit
 * before remora.cfl and remora.ndtfast are applied. It is the Courant quantity ROMS forms as
 * Cg_max in metrics.F. Zero for a level that is entirely land.
 *
 * @param[in] level    level of refinement
 */
Real
REMORA::max_gravity_wave_rate (int level) const
{
    BL_PROFILE("REMORA::max_gravity_wave_rate()");

    // g is a file-scope constexpr; hoist it into a local for the device lambda.
    const Real grav = solverChoice.g;

    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*vec_h[level], TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        const Box& bx = mfi.tilebox();

        Array4<Real const> const& h    = vec_h[level]->const_array(mfi);
        Array4<Real const> const& pm   = vec_pm[level]->const_array(mfi);
        Array4<Real const> const& pn   = vec_pn[level]->const_array(mfi);
        Array4<Real const> const& mskr = vec_mskr[level]->const_array(mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int) -> ReduceTuple
        {
            // Land contributes nothing: h there is a fill depth, not a real one.
            if (mskr(i,j,0) <= Real(0.5)) { return {zero}; }

            // Component 0 of vec_h is the bathymetry, positive down. Component 1 is not a
            // second copy of it -- stretch_transform overwrites it with the bottom z_w.
            const Real c = std::sqrt(grav * amrex::Math::abs(h(i,j,0,0)));
            return {c * std::sqrt(pm(i,j,0)*pm(i,j,0) + pn(i,j,0)*pn(i,j,0))};
        });
    }

    // A rank owning no boxes never calls eval and leaves its local maximum at
    // std::numeric_limits<Real>::lowest(); the MPI max repairs that.
    Real inv_bt = amrex::get<0>(reduce_data.value(reduce_op));
    ParallelDescriptor::ReduceRealMax(inv_bt);
    return inv_bt;
}

/**
 * Estimate the largest stable slow (baroclinic) timestep on a level.
 *
 * The estimate is the smaller of an advective limit and an external gravity wave limit,
 * each a maximum over the wet cells of the level:
 *
 *     dt_adv  = cfl / max( |u|*pm, |v|*pn, |w|/Hz )
 *     dt_grav = cfl * ndtfast / max( sqrt(g*|h|) * sqrt(pm^2 + pn^2) )
 *
 * The second is the Courant quantity ROMS forms as Cg_max in metrics.F. It is what keeps
 * the estimate finite for a run started from rest, where every velocity is zero and the
 * advective limit alone is undefined.
 *
 * pm and pn are the per-cell 1/dx and 1/dy metric terms rather than the geometry's
 * uniform cell size, so stretched and curvilinear grids give the right answer.
 *
 * @param[in] level    level of refinement
 */
Real
REMORA::estTimeStep(int level) const
{
    BL_PROFILE("REMORA::estTimeStep()");

    // A fixed dt needs no estimate; it is computed only to be reported alongside it.
    if (fixed_dt > zero && !verbose) {
        return fixed_dt;
    }

    // The barotropic mode is substepped ndtfast times per baroclinic step
    // (REMORA_Advance.cpp), so the slow step only has to resolve the external gravity
    // wave to within that ratio. ReadParameters guarantees ndtfast is positive.

    MultiFab ccvel(grids[level],dmap[level],3,0);

    average_face_to_cellcenter(ccvel,0,
        Array<const MultiFab*,3>{xvel_new[level], yvel_new[level], zvel_new[level]});

    // amrex::ReduceMax's FabArray overloads take at most three FabArrays and this needs
    // five, so drive ReduceOps directly. Unlike amrex::ReduceMax, ReduceOps::eval has no host
    // fallback in a GPU build, so no Gpu::LaunchSafeGuard is wanted here.
    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(ccvel, TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        // ccvel carries no ghost cells, so this is exactly its valid region -- the same
        // cells the advective estimate has always visited.
        const Box& bx = mfi.tilebox();

        Array4<Real const> const& u    = ccvel.const_array(mfi);
        Array4<Real const> const& Hz   = vec_Hz[level]->const_array(mfi);

        // pm, pn and mskr live on the z-slab BoxArray built box-for-box from grids[level]
        // with the same DistributionMapping, so they index off this same MFIter and are read
        // at k = 0.
        Array4<Real const> const& pm   = vec_pm[level]->const_array(mfi);
        Array4<Real const> const& pn   = vec_pn[level]->const_array(mfi);
        Array4<Real const> const& mskr = vec_mskr[level]->const_array(mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            // Land contributes nothing
            if (mskr(i,j,0) <= Real(0.5)) { return {zero}; }

            Real inv_adv = amrex::max(amrex::Math::abs(u(i,j,k,0)) * pm(i,j,0),
                                      amrex::Math::abs(u(i,j,k,1)) * pn(i,j,0));

            // Hz is the true thickness of this terrain-following layer; the geometry's
            // uniform dz is the thickness of a sigma level, not of a cell. The floor keeps
            // the division finite where Hz is zero, which optimized GCC builds evaluate
            // despite the guard; a positive Hz is never below it.
            const Real w_rate = amrex::Math::abs(u(i,j,k,2))
                              / amrex::max(Hz(i,j,k), std::numeric_limits<Real>::min());
            if (Hz(i,j,k) > zero) {
                inv_adv = amrex::max(inv_adv, w_rate);
            }
            return {inv_adv};
        });
    } // mfi

    // A rank owning no boxes never calls eval and leaves its local maximum at
    // std::numeric_limits<Real>::lowest(); the MPI max repairs that, and every test below
    // is against the reduced values, which are identical on every rank.
    Real inv_adv = amrex::get<0>(reduce_data.value(reduce_op));
    ParallelDescriptor::ReduceRealMax(inv_adv);
    const Real inv_bt = max_gravity_wave_rate(level);

    // Guard both divisions rather than letting them produce inf: inv_adv is zero for any
    // quiescent start, and inv_bt is zero for a level that is entirely land.
    const Real estdt_adv = (inv_adv > zero) ? cfl / inv_adv                : bogus_large_value;
    const Real estdt_bt  = (inv_bt  > zero) ? cfl * Real(ndtfast) / inv_bt : bogus_large_value;

    const Real estdt_lowM = amrex::min(estdt_adv, estdt_bt);

    if (verbose) {
        amrex::Print() << "Using cfl = " << cfl << std::endl;
        if (inv_adv > zero) {
            amrex::Print() << "  advective    limit at level " << level << ":  " << estdt_adv << std::endl;
        } else {
            amrex::Print() << "  advective    limit at level " << level << ":  none (velocity is zero)" << std::endl;
        }
        if (inv_bt > zero) {
            amrex::Print() << "  gravity wave limit at level " << level << ":  " << estdt_bt
                           << "  (ndtfast = " << ndtfast << ")" << std::endl;
        } else {
            amrex::Print() << "  gravity wave limit at level " << level << ":  none (no wet cell has a depth)" << std::endl;
        }
        if (fixed_dt > zero) {
            if (estdt_lowM < bogus_large_value) {
                amrex::Print() << "Slow  dt at level " << level << " would be:  " << estdt_lowM << std::endl;
            } else {
                amrex::Print() << "Slow  dt at level " << level << " would be undefined " << std::endl;
            }
            amrex::Print() << "Fixed dt at level " << level << "       is:  " << fixed_dt << std::endl;
        } else {
            amrex::Print() << "Slow  dt at level " << level << ":  " << estdt_lowM << std::endl;
        }
    }

    if (fixed_dt > zero) {
        return fixed_dt;
    }

    // Water at rest still carries gravity waves, so estdt_bt is finite for any level with
    // one wet cell of nonzero depth. Reaching here means there is no such cell; returning
    // the sentinel would let ComputeDt clamp dt to stop_time - t_new[0] and run the whole
    // simulation in a single step.
    if (estdt_lowM >= bogus_large_value) {
        amrex::Abort("REMORA::estTimeStep: cannot estimate a timestep at level " +
                     std::to_string(level) + ". No wet cell (mskr > 0.5) has a nonzero "
                     "depth, so neither the advective nor the gravity wave limit is "
                     "defined. Check the bathymetry and the land mask, or set "
                     "remora.fixed_dt");
    }

    return estdt_lowM;
}
