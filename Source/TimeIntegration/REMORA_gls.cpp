#include <REMORA.H>
#include <REMORA_GLS.H>
#include <limits>

using namespace amrex;

namespace {
/**
 * std::pow for the GLS exponents, which are run-time parameters and for the usual closures
 * are small multiples of 1/2 (k-epsilon: 1, -1, 3/2). Those are evaluated with sqrt,
 * multiplies and divides, which cost a few ns where a pow call costs ~17. pow(x,1) = x and
 * pow(x,0) = 1 are exact; for a positive finite x the others can differ from std::pow by
 * about an ulp. A zero or infinite x goes to std::pow, since the sqrt paths would not match
 * it there (sqrt(-0) is -0 and sqrt(-inf) is NaN).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real gls_pow (Real x, Real y) noexcept
{
    if (y == Real(1.0)) { return x; }
    if (y == Real(0.0)) { return Real(1.0); }
    if (y == Real(-1.0)) { return Real(1.0) / x; }
    if (!(std::abs(x) > Real(0.0) && std::abs(x) < std::numeric_limits<Real>::infinity())) {
        return std::pow(x, y);
    }
    if (y == Real(1.5)) { return x * std::sqrt(x); }
    if (y == Real(0.5)) { return std::sqrt(x); }
    if (y == Real(-0.5)) { return Real(1.0) / std::sqrt(x); }
    if (y == Real(-1.5)) { return Real(1.0) / (x * std::sqrt(x)); }
    if (y == Real(2.0)) { return x * x; }
    return std::pow(x, y);
}
}

/**
 * @param[in   ] lev            level to operate on
 * @param[inout] mf_gls         turbulent generic length scale
 * @param[inout] mf_tke         turbulent kinetic energy
 * @param[in   ] mf_W           vertical velocity
 * @param[in   ] mf_msku        land-sea mask on u points
 * @param[in   ] mf_mskv        land-sea mask on v points
 * @param[in   ] nstp           index of last time step in gls and tke MultiFabs
 * @param[in   ] nnew           index of time step to update in gls and tke MultiFabs
 * @param[in   ] iic            which time step we're on
 * @param[in   ] ntfirst        what is the first time step?
 * @param[in   ] N              number of vertical levels
 * @param[in   ] dt_lev         time step at this level
 */
void
REMORA::gls_prestep (int lev, MultiFab* mf_gls, MultiFab* mf_tke,
                     MultiFab& mf_W, MultiFab* mf_msku, MultiFab* mf_mskv,
                     const int nstp, const int nnew,
                     const int iic, const int ntfirst, const int N, const Real dt_lev)
{
    BL_PROFILE("REMORA::gls_prestep()");
    // temps: grad, gradL, XF, FX, FXL, EF, FE, FEL
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*mf_gls, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Array4<Real> const& gls = mf_gls->array(mfi);
        Array4<Real> const& tke = mf_tke->array(mfi);
        Array4<Real const> const& W = mf_W.const_array(mfi);

        Array4<Real const> const& Huon = vec_Huon[lev]->const_array(mfi);
        Array4<Real const> const& Hvom = vec_Hvom[lev]->const_array(mfi);
        Array4<Real const> const& Hz = vec_Hz[lev]->const_array(mfi);
        Array4<Real const> const& pm = vec_pm[lev]->const_array(mfi);
        Array4<Real const> const& pn = vec_pn[lev]->const_array(mfi);
        Array4<Real const> const& msku = mf_msku->const_array(mfi);
        Array4<Real const> const& mskv = mf_mskv->const_array(mfi);

        Box bx = mfi.tilebox();
        Box xbx = surroundingNodes(bx,0);
        Box ybx = surroundingNodes(bx,1);

        const Box& domain = geom[lev].Domain();
        const auto dlo = amrex::lbound(domain);
        const auto dhi = amrex::ubound(domain);

        GeometryData const& geomdata = geom[lev].data();
        bool is_periodic_in_x = geomdata.isPeriodic(0);
        bool is_periodic_in_y = geomdata.isPeriodic(1);

        // Every scratch cell read below is written first, so none is zero-filled
        FArrayBox fab_XF(xbx, 1, amrex::The_Async_Arena());
        FArrayBox fab_FX(xbx, 1, amrex::The_Async_Arena());
        FArrayBox fab_FXL(xbx, 1, amrex::The_Async_Arena());
        FArrayBox fab_EF(ybx, 1, amrex::The_Async_Arena());
        FArrayBox fab_FE(ybx, 1, amrex::The_Async_Arena());
        FArrayBox fab_FEL(ybx, 1, amrex::The_Async_Arena());
        FArrayBox fab_CF(convert(bx,IntVect(0,0,0)), 1, amrex::The_Async_Arena());
        FArrayBox fab_FC(convert(bx,IntVect(0,0,0)), 1, amrex::The_Async_Arena());
        FArrayBox fab_FCL(convert(bx,IntVect(0,0,0)), 1, amrex::The_Async_Arena());

        auto XF  = fab_XF.array();
        auto FX  = fab_FX.array();
        auto FXL = fab_FXL.array();
        auto EF  = fab_EF.array();
        auto FE  = fab_FE.array();
        auto FEL = fab_FEL.array();
        auto CF  = fab_CF.array();
        auto FC  = fab_FC.array();
        auto FCL = fab_FCL.array();

        ParallelFor(grow(xbx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            XF(i,j,k) = Real(0.5) * (Huon(i,j,k) + Huon(i,j,k-1));
            FX(i,j,k) = gls::upstream_flux(tke, msku, i,j,k,nstp, 0, XF(i,j,k),
                                          dlo.x, dhi.x, is_periodic_in_x);
            FXL(i,j,k) = gls::upstream_flux(gls, msku, i,j,k,nstp, 0, XF(i,j,k),
                                           dlo.x, dhi.x, is_periodic_in_x);
        });
        ParallelFor(grow(ybx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            EF(i,j,k) = Real(0.5) * (Hvom(i,j,k) + Hvom(i,j,k-1));
            FE(i,j,k) = gls::upstream_flux(tke, mskv, i,j,k,nstp, 1, EF(i,j,k),
                                          dlo.y, dhi.y, is_periodic_in_y);
            FEL(i,j,k) = gls::upstream_flux(gls, mskv, i,j,k,nstp, 1, EF(i,j,k),
                                           dlo.y, dhi.y, is_periodic_in_y);
        });

        Real gamma = one / Real(6.0);
        Real cff1, cff2, cff3;
        int indx;
        // Time step horizontal advection
        if (iic == ntfirst) {
            cff1 = one;
            cff2 = zero;
            cff3 = Real(0.5) * dt_lev;
            indx = nstp;
        } else {
            cff1 = Real(0.5) + gamma;
            cff2 = Real(0.5) - gamma;
            cff3 = (one - gamma) * dt_lev;
            indx = 1 - nstp;
        }

        // Will do a FillPatch after this, so don't need to do any ghost zones in x,y
        // Compute vertical advection
        ParallelFor(convert(bx,IntVect(0,0,0)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // CF and FC/FCL are on rho points
            CF(i,j,k) = Real(0.5) * (W(i,j,k+1) + W(i,j,k));
            if (k == 0) {
                Real cff1_vadv = one / Real(3.0);
                Real cff2_vadv = Real(5.0) / Real(6.0);
                Real cff3_vadv = one / Real(6.0);
                FC(i,j,k)  = CF(i,j,k) * (cff1_vadv * tke(i,j,0,nstp) +
                                          cff2_vadv * tke(i,j,1,nstp) -
                                          cff3_vadv * tke(i,j,2,nstp));
                FCL(i,j,k) = CF(i,j,k) * (cff1_vadv * gls(i,j,0,nstp) +
                                          cff2_vadv * gls(i,j,1,nstp) -
                                          cff3_vadv * gls(i,j,2,nstp));
            } else if (k == N) {
                Real cff1_vadv = one / Real(3.0);
                Real cff2_vadv = Real(5.0) / Real(6.0);
                Real cff3_vadv = one / Real(6.0);
                FC(i,j,k)  = CF(i,j,k) * (cff1_vadv * tke(i,j,k+1,  nstp) +
                                          cff2_vadv * tke(i,j,k  ,nstp)-
                                          cff3_vadv * tke(i,j,k-1,nstp));
                FCL(i,j,k) = CF(i,j,k) * (cff1_vadv * gls(i,j,k+1,nstp) +
                                          cff2_vadv * gls(i,j,k  ,nstp)-
                                          cff3_vadv * gls(i,j,k-1,nstp));
            } else {
                Real cff1_vadv = Real(7.0) / Real(12.0);
                Real cff2_vadv = one / Real(12.0);
                FC(i,j,k)  = CF(i,j,k) * (cff1_vadv * (tke(i,j,k  ,nstp) + tke(i,j,k+1,nstp)) -
                                          cff2_vadv * (tke(i,j,k-1,nstp) + tke(i,j,k+2,nstp)));
                FCL(i,j,k) = CF(i,j,k) * (cff1_vadv * (gls(i,j,k  ,nstp) + gls(i,j,k+1,nstp)) -
                                          cff2_vadv * (gls(i,j,k-1,nstp) + gls(i,j,k+2,nstp)));
            }
        });

        // Time-step horizontal and vertical advection in one pass. The vertical step uses the
        // same cff3 as the horizontal one, and every intermediate is rounded as when they
        // were stored between two passes.
        // update tke, gls from [xlo to xhi  ] by [ylo to yhi  ]
        // need XF/FX/FXL from  [xlo to xhi+1] by [ylo to yhi  ]
        // need EF/FE/FEL from  [xlo to xhi  ] by [ylo to yhi+1]
        ParallelFor(grow(bx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            Real cff = Real(0.5) * (Hz(i,j,k) + Hz(i,j,k-1));
            Real cff4 = cff3 * pm(i,j,0) * pn(i,j,0);
            Real Hz_half = cff - cff4 * (XF(i+1,j,k)-XF(i,j,k)+EF(i,j+1,k)-EF(i,j,k));
            Real tke_half = cff * (cff1*tke(i,j,k,nstp) + cff2*tke(i,j,k,indx)) -
                            cff4 * (FX(i+1,j,k)-FX(i,j,k)+FE(i,j+1,k)-FE(i,j,k));
            Real gls_half = cff * (cff1 * gls(i,j,k,nstp) + cff2 * gls(i,j,k,indx)) -
                            cff4 * (FXL(i+1,j,k)-FXL(i,j,k)+FEL(i,j+1,k)-FEL(i,j,k));
            tke(i,j,k,nnew) = cff * tke(i,j,k,nstp);
            gls(i,j,k,nnew) = cff * gls(i,j,k,nstp);

            // DO k=1,N-1
            Hz_half = Hz_half - cff4 * (CF(i,j,k)-CF(i,j,k-1));
            Real cff1_loc = one / Hz_half;
            tke(i,j,k,2) = cff1_loc * (tke_half - cff4 * (FC (i,j,k) - FC (i,j,k-1)));
            gls(i,j,k,2) = cff1_loc * (gls_half - cff4 * (FCL(i,j,k) - FCL(i,j,k-1)));
        });
    }

    if (lev == 0) {
        // At level 0 each FillPatch below is an exchange of one component followed by its
        // boundary conditions, which read and write only that component. So exchange all
        // components of both fields at once, then apply the conditions in the old order.
        amrex::FillBoundary(Vector<MultiFab*>{vec_tke[lev].get(), vec_gls[lev].get()},
                            geom[lev].periodicity());
        const MultiFab no_calc;
        for (int icomp=0; icomp<3; icomp++) {
            FillPatchBCs(lev, t_old[lev], *vec_tke[lev], tke_bc(), BdyVars::null, icomp, 1,
                         0, 0, zero, no_calc);
            FillPatchBCs(lev, t_old[lev], *vec_gls[lev], tke_bc(), BdyVars::null, icomp, 1,
                         0, 0, zero, no_calc);
        }
    } else {
        fill_gls_ghosts(lev, t_old[lev]);
    }
}

/**
 * Fill the ghost cells of tke and gls on a fine level from the level above. The two time
 * levels of the parent sit in the slots its own step count names, which need not be the
 * slots the fine level's step count names, so the parent's previous and latest slots are
 * passed explicitly. A subcycled level interpolates between them to its own time; in
 * lockstep the parent's latest state is already at that time. Both fine time levels get these
 * values, though only the latest one's ghost cells are read (by the horizontal advection in
 * gls_prestep). Slot 2, the predictor, comes from the parent's slot 2.
 *
 * @param[in   ] lev   fine level to fill
 * @param[in   ] time  time of the fine level's latest state
 */
void
REMORA::fill_gls_ghosts (int lev, Real time)
{
    BL_PROFILE("REMORA::fill_gls_ghosts()");
    AMREX_ASSERT(lev > 0);
    const int crse_latest = istep[lev-1] % 2;
    for (int f = 0; f < 2; ++f) {
        auto& vec   = (f == 0) ? vec_tke : vec_gls;
        auto& slots = (f == 0) ? vec_tke_slots : vec_gls_slots;
        // Views that last as long as the level data, as the coarse-data cache requires of
        // what it is given
        Vector<MultiFab*> crse_old(lev), crse_new(lev);
        crse_old[lev-1] = slots[lev-1][1-crse_latest].get();
        crse_new[lev-1] = slots[lev-1][crse_latest].get();
        for (int n = 0; n < 2; ++n) {
            MultiFab& fine = *slots[lev][n];
            Vector<MultiFab*> mfs(lev+1);
            mfs[lev-1] = crse_new[lev-1];
            mfs[lev]   = &fine;
            FillPatch(lev, time, fine, mfs, tke_bc(), BdyVars::null, 0, false, false,
                      0, 0, zero, MultiFab(), crse_old, crse_new);
        }
        FillPatch(lev, time, *vec[lev], GetVecOfPtrs(vec), tke_bc(), BdyVars::null, 2, false, false);
    }
}

/**
 * @param[in   ] lev            level to operate on
 * @param[inout] mf_gls         turbulent generic length scale
 * @param[inout] mf_tke         turbulent kinetic energy
 * @param[in   ] mf_W           vertical velocity
 * @param[inout] mf_Akv         vertical viscosity coefficient
 * @param[inout] mf_Akt         vertical diffusivity coefficients
 * @param[inout] mf_Akk         turbulent kinetic energy vertical diffusion coefficient
 * @param[inout] mf_Akp         turbulent length scale vertical diffusion coefficient
 * @param[in   ] mf_mskr        land-sea mask on rho points
 * @param[in   ] mf_msku        land-sea mask on u points
 * @param[in   ] mf_mskv        land-sea mask on v points
 * @param[in   ] nstp           index of last time step in gls and tke MultiFabs
 * @param[in   ] nnew           index of time step to update in gls and tke MultiFabs
 * @param[in   ] N              number of vertical levels
 * @param[in   ] dt_lev         time step at this level
 *
 * With remora.vert_adv_implicit, mf_W is only the explicit part of W, while the new Hz
 * balances the divergence of the whole of it. So tke and gls are also advected with the
 * implicit part (vec_Wi): first-order upwind, in the implicit vertical solve.
 */
void
REMORA::gls_corrector (int lev, MultiFab* mf_gls, MultiFab* mf_tke,
                       MultiFab& mf_W, MultiFab* mf_Akv, MultiFab* mf_Akt,
                       MultiFab* mf_Akk, MultiFab* mf_Akp,
                       MultiFab* mf_mskr,
                       MultiFab* mf_msku, MultiFab* mf_mskv,
                       const int nstp, const int nnew,
                       const int N, const Real dt_lev)
{
    BL_PROFILE("REMORA::gls_corrector()");
//-----------------------------------------------------------------------
//  Compute several constants.
//-----------------------------------------------------------------------
    bool Lmy25 = ((solverChoice.gls_p == zero) &&
                  (solverChoice.gls_n == one) &&
                  (solverChoice.gls_m == one)) ? true : false;

    Real L_sft = vonKar;
    Real gls_sigp_cb = solverChoice.gls_sigp;
    Real ogls_sigp = one/gls_sigp_cb;

    Real gls_c3m = solverChoice.gls_c3m;
    Real gls_c3p = solverChoice.gls_c3p;
    Real gls_cmu0 = solverChoice.gls_cmu0;

    Real gls_m = solverChoice.gls_m;
    Real gls_n = solverChoice.gls_n;
    Real gls_p = solverChoice.gls_p;

    Real gls_Gh0 = solverChoice.gls_Gh0;
    Real gls_Ghcri = solverChoice.gls_Ghcri;
    Real gls_Ghmin = solverChoice.gls_Ghmin;

    Real Akv_bak = solverChoice.Akv_bak;
    Real Akp_bak = solverChoice.Akp_bak;
    Real Akk_bak = solverChoice.Akk_bak;

    // Akt_bak has one entry per active tracer, so it has to reach the device as an array.
    // The stratification terms below are specifically the temperature ones, and use
    // Akt_bak[Temp_comp] to match the Akt component they are paired with.
    //
    // A GpuArray captured by value rather than a device allocation: NAT is a compile-time
    // constant, and a Gpu::DeviceVector here would be freed at function exit while the
    // kernels launched below could still be reading it -- arena frees are not stream
    // ordered.
    GpuArray<Real, NAT> Akt_bak{};
    for (int n = 0; n < NAT; ++n) {
        Akt_bak[n] = solverChoice.Akt_bak[n];
    }

    Real gls_c1 = solverChoice.gls_c1;
    Real gls_c2 = solverChoice.gls_c2;
    Real gls_E2 = solverChoice.gls_E2;
    Real gls_sigk = solverChoice.gls_sigk;
    auto gls_stability_type = solverChoice.gls_stability_type;

    Real sqrt2 = std::sqrt(two);
    Real cmu_fac1 = std::pow(solverChoice.gls_cmu0,(-solverChoice.gls_p/solverChoice.gls_n));
    Real cmu_fac2 = std::pow(solverChoice.gls_cmu0,(Real(3.0)+solverChoice.gls_p/solverChoice.gls_n));
    Real cmu_fac3 = one/std::pow(solverChoice.gls_cmu0,two);

    Real gls_fac2 = std::pow(solverChoice.gls_cmu0,solverChoice.gls_p)*solverChoice.gls_n*std::pow(vonKar,solverChoice.gls_n);
    Real gls_fac3 = std::pow(solverChoice.gls_cmu0,solverChoice.gls_p)*solverChoice.gls_n;
    Real gls_fac4 = std::pow(solverChoice.gls_cmu0,solverChoice.gls_p);
    Real gls_fac5 = std::pow(Real(0.56),Real(0.5)*solverChoice.gls_n)*std::pow(solverChoice.gls_cmu0,solverChoice.gls_p);
    Real gls_fac6 = Real(8.0)/std::pow(solverChoice.gls_cmu0,Real(6.0));
    const bool l_cap = solverChoice.gls_length_cap;
    // remora.gls_max_dt: nsub equal GLS sub-steps of dt_sub (see the loop below). A step that is
    // a whole multiple of gls_max_dt but for rounding takes that many, in either precision.
    int nsub = 1;
    if (solverChoice.gls_max_dt > Real(0.0)) {
        constexpr int nsub_max = 1000;
        const Real ratio = dt_lev / solverChoice.gls_max_dt;
        const Real shrink = Real(1.0) - Real(4.0) * std::numeric_limits<Real>::epsilon();
        const Real nsub_r = std::ceil(ratio * shrink);
        if (!(nsub_r <= Real(nsub_max))) {
            amrex::Abort("remora.gls_max_dt = " + std::to_string(solverChoice.gls_max_dt)
                         + " gives more than " + std::to_string(nsub_max)
                         + " GLS sub-steps in a step of " + std::to_string(dt_lev) + " s");
        }
        nsub = std::max(1, static_cast<int>(nsub_r));
    }
    const Real dt_sub = dt_lev / nsub;

    Real gls_exp1 = one/solverChoice.gls_n;
    Real tke_exp1 = solverChoice.gls_m/solverChoice.gls_n;
    Real tke_exp2 = Real(0.5)+solverChoice.gls_m/solverChoice.gls_n;
    Real tke_exp4 = solverChoice.gls_m+Real(0.5)*solverChoice.gls_n;

    Real cmu0_exp_p = std::pow(gls_cmu0, gls_p);
    Real gls_cmu0_cube = gls_cmu0 * gls_cmu0 * gls_cmu0;

    Real gls_s0, gls_s1, gls_s2, gls_s4, gls_s5, gls_s6;
    Real gls_b0, gls_b1, gls_b2, gls_b3, gls_b4, gls_b5;
    Real my_Sm2, my_Sh1, my_Sh2, my_Sm3, my_Sm4;

    // Compute parameters for Canuto et al. (2001) stability functions.
    // (Canuto, V.M., Cheng, H.Y., and Dubovikov, M.S., 2001: Ocean
    // turbulence. Part I: One-point closure model - momentum and
    // heat vertical diffusivities, JPO, 1413-1426).

    if (solverChoice.gls_stability_type == GLS_StabilityType::Canuto_A ||
        solverChoice.gls_stability_type == GLS_StabilityType::Canuto_B) {

        gls_s0=Real(3.0)/Real(2.0)*solverChoice.gls_L1*solverChoice.gls_L5*solverChoice.gls_L5;
        gls_s1=-solverChoice.gls_L4*(solverChoice.gls_L6+solverChoice.gls_L7)
                        +two*solverChoice.gls_L4*solverChoice.gls_L5*
                        (solverChoice.gls_L1-one/Real(3.0)*solverChoice.gls_L2-solverChoice.gls_L3)
                        +Real(3.0)/Real(2.0)*
                        solverChoice.gls_L1*solverChoice.gls_L5*solverChoice.gls_L8;
        gls_s2=Real(-3.0)/Real(8.0)*solverChoice.gls_L1
            *(solverChoice.gls_L6*solverChoice.gls_L6-solverChoice.gls_L7*solverChoice.gls_L7);
        gls_s4=two*solverChoice.gls_L5;
        gls_s5=two*solverChoice.gls_L4;
        gls_s6=two/Real(3.0)*solverChoice.gls_L5
            *(Real(3.0)*solverChoice.gls_L3*solverChoice.gls_L3-solverChoice.gls_L2*solverChoice.gls_L2)-
                    Real(0.5)*solverChoice.gls_L5*solverChoice.gls_L1*(Real(3.0)*solverChoice.gls_L3-solverChoice.gls_L2)+
                    Real(3.0)/Real(4.0)*solverChoice.gls_L1*(solverChoice.gls_L6-solverChoice.gls_L7);
        gls_b0=Real(3.0)*solverChoice.gls_L5*solverChoice.gls_L5;
        gls_b1=solverChoice.gls_L5*(Real(7.0)*solverChoice.gls_L4+Real(3.0)*solverChoice.gls_L8);
        gls_b2=solverChoice.gls_L5*solverChoice.gls_L5*(Real(3.0)*solverChoice.gls_L3*solverChoice.gls_L3-solverChoice.gls_L2*solverChoice.gls_L2)-
                    Real(3.0)/Real(4.0)*(solverChoice.gls_L6*solverChoice.gls_L6-solverChoice.gls_L7*solverChoice.gls_L7);
        gls_b3=solverChoice.gls_L4*(Real(4.0)*solverChoice.gls_L4+Real(3.0)*solverChoice.gls_L8);
        gls_b5=one/Real(4.0)*(solverChoice.gls_L2*solverChoice.gls_L2-Real(3.0)*solverChoice.gls_L3*solverChoice.gls_L3)*
                    (solverChoice.gls_L6*solverChoice.gls_L6-solverChoice.gls_L7*solverChoice.gls_L7);
        gls_b4=solverChoice.gls_L4*(solverChoice.gls_L2*solverChoice.gls_L6-Real(3.0)*solverChoice.gls_L3*solverChoice.gls_L7-
                    solverChoice.gls_L5*(solverChoice.gls_L2*solverChoice.gls_L2-solverChoice.gls_L3*solverChoice.gls_L3))+solverChoice.gls_L5*solverChoice.gls_L8*
                    (Real(3.0)*solverChoice.gls_L3*solverChoice.gls_L3-solverChoice.gls_L2*solverChoice.gls_L2);
        my_Sm2 = zero;
        my_Sm3 = zero;
        my_Sm4 = zero;
        my_Sh1 = zero;
        my_Sh2 = zero;
    } else {
        gls_s0 = zero;
        gls_s1 = zero;
        gls_s2 = zero;
        gls_s4 = zero;
        gls_s5 = zero;
        gls_s6 = zero;
        gls_b0 = zero;
        gls_b1 = zero;
        gls_b2 = zero;
        gls_b3 = zero;
        gls_b4 = zero;
        gls_b5 = zero;
        my_Sm2=Real(9.0)*solverChoice.my_A1*solverChoice.my_A2;
        my_Sm3=solverChoice.my_A1*(one-Real(3.0)*solverChoice.my_C1-Real(6.0)*solverChoice.my_A1/solverChoice.my_B1);
        my_Sm4=Real(18.0)*solverChoice.my_A1*solverChoice.my_A1+Real(9.0)*solverChoice.my_A1*solverChoice.my_A2;
        my_Sh1=solverChoice.my_A2*(one-Real(6.0)*solverChoice.my_A1/solverChoice.my_B1);
        my_Sh2=Real(3.0)*solverChoice.my_A2*(Real(6.0)*solverChoice.my_A1+solverChoice.my_B2);
    }

    Real Zos_min = std::max(solverChoice.Zos, Real(0.0001));
    Real Zos_eff = Zos_min;
    Real eps = Real(1.0e-10);

    const BoxArray&            ba = cons_old[lev]->boxArray();
    const DistributionMapping& dm = cons_old[lev]->DistributionMap();

    // Squared shear at w points before its horizontal averaging; level-wide because its
    // boundary values come from physbcs. The column scratch (dU, dV, CF) and the averaged
    // shear2/buoy2 are per-tile FArrayBoxes in the loops below.
    MultiFab mf_shear2_cached(ba,dm,1,IntVect(NGROW,NGROW,0));

    const Box& domain = geom[lev].Domain();
    const auto dlo = amrex::lbound(domain);
    const auto dhi = amrex::ubound(domain);

    GeometryData const& geomdata = geom[lev].data();
    bool is_periodic_in_x = geomdata.isPeriodic(0);
    bool is_periodic_in_y = geomdata.isPeriodic(1);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*mf_gls, TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Box   bx = mfi.tilebox();
        Box gbx1 = mfi.growntilebox(IntVect(NGROW-1,NGROW-1,0));

        Box bxD = bx;
        bxD.makeSlab(2,0);
        Box gbx1D = gbx1;
        gbx1D.makeSlab(2,0);

        Array4<Real> const& Hz = vec_Hz[lev]->array(mfi);
        Array4<Real> const& u = xvel_old[lev]->array(mfi);
        Array4<Real> const& v = yvel_old[lev]->array(mfi);

        FArrayBox fab_w(gbx1, 3, amrex::The_Async_Arena());
        auto dU = fab_w.array(0);
        auto dV = fab_w.array(1);
        auto CF = fab_w.array(2);
        auto shear2_cached = mf_shear2_cached.array(mfi);

        ParallelFor(gbx1D, [=] AMREX_GPU_DEVICE (int i, int j, int )
        {
            CF(i,j,0) = zero;
            dU(i,j,0) = zero;
            dV(i,j,0) = zero;
            for (int k=1; k<=N; k++) {
                Real cff = one / (two * Hz(i,j,k) + Hz(i,j,k-1)*(two - CF(i,j,k-1)));
                CF(i,j,k) = cff * Hz(i,j,k);
                dU(i,j,k)=cff*(Real(3.0)*(u(i  ,j,k)-u(i,  j,k-1)+
                                       u(i+1,j,k)-u(i+1,j,k-1))-Hz(i,j,k-1)*dU(i,j,k-1));
                dV(i,j,k)=cff*(Real(3.0)*(v(i,j  ,k)-v(i,j  ,k-1)+
                                       v(i,j+1,k)-v(i,j+1,k-1))-Hz(i,j,k-1)*dV(i,j,k-1));
            }
            dU(i,j,N+1) = zero;
            dV(i,j,N+1) = zero;
            for (int k=N; k>=1; k--) {
                dU(i,j,k) = dU(i,j,k) - CF(i,j,k) * dU(i,j,k+1);
                dV(i,j,k) = dV(i,j,k) - CF(i,j,k) * dV(i,j,k+1);
            }
            shear2_cached(i,j,0) = zero;
            for (int k=1; k<=N; k++) {
                shear2_cached(i,j,k) = dU(i,j,k) * dU(i,j,k) + dV(i,j,k) * dV(i,j,k);
            }
        });
    }

    // While potentially counterintuitive, this is what ROMS does for handling shear2 at all boundaries, even
    // periodic
    (*physbcs[lev])(mf_shear2_cached,*mf_mskr,0,1,mf_shear2_cached.nGrowVect(),t_new[lev],foextrap_bc());

    int ncomp_fab = 0;
    int tmp_buoy_comp  = ncomp_fab++;
    int tmp_shear_comp = ncomp_fab++;
    int FXK_comp = ncomp_fab++;
    int FXP_comp = ncomp_fab++;
    int FEK_comp = ncomp_fab++;
    int FEP_comp = ncomp_fab++;
    int FCK_comp = ncomp_fab++;
    int FCP_comp = ncomp_fab++;
    int BCK_comp = ncomp_fab++;
    int BCP_comp = ncomp_fab++;
    int CF_comp = ncomp_fab++;
    int shear2_comp = ncomp_fab++;
    int buoy2_comp = ncomp_fab++;
    int tke_o_comp = ncomp_fab++;
    int gls_o_comp = ncomp_fab++;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(*mf_gls, TilingIfNotGPU()); mfi.isValid(); ++mfi )
    {
        Box  bx = mfi.tilebox();
        Box xbx = surroundingNodes(bx,0);
        Box ybx = surroundingNodes(bx,1);
        Box gbx1 = grow(bx,IntVect(NGROW-1,NGROW-1,0));

        Box bx_rho = bx;
        bx_rho.convert(IntVect(0,0,0));
        Box bx_growloxy = growLo(growLo(grow(bx,IntVect(0,0,-1)),0,1),1,1);

        Box bxD = bx;
        bxD.makeSlab(2,0);
        Box gbx1D = gbx1;
        gbx1D.makeSlab(2,0);

        Array4<Real const> const& W = mf_W.const_array(mfi);
        const bool has_Wi = solverChoice.vert_adv_implicit;
        Array4<Real const> const Wi = has_Wi ? vec_Wi[lev]->const_array(mfi) : Array4<Real const>{};
        Array4<Real> const& Hz = vec_Hz[lev]->array(mfi);
        Array4<Real> const& pm = vec_pm[lev]->array(mfi);
        Array4<Real> const& pn = vec_pn[lev]->array(mfi);
        Array4<Real> const& Lscale = vec_Lscale[lev]->array(mfi);

        Array4<Real> const& Huon = vec_Huon[lev]->array(mfi);
        Array4<Real> const& Hvom = vec_Hvom[lev]->array(mfi);
        Array4<Real> const& z_w = vec_z_w[lev]->array(mfi);

        Array4<Real> const& tke = mf_tke->array(mfi);
        Array4<Real> const& gls = mf_gls->array(mfi);

        Array4<Real const> const& sustr = vec_sustr[lev]->const_array(mfi);
        Array4<Real const> const& svstr = vec_svstr[lev]->const_array(mfi);
        Array4<Real const> const& bustr = vec_bustr[lev]->const_array(mfi);
        Array4<Real const> const& bvstr = vec_bvstr[lev]->const_array(mfi);
        Array4<Real const> const& msku = mf_msku->const_array(mfi);
        Array4<Real const> const& mskv = mf_mskv->const_array(mfi);

        Array4<Real> const& ZoBot = vec_ZoBot[lev]->array(mfi);

        // Every scratch cell read below is written first, so the fab is not zero-filled
        FArrayBox fab(gbx1,ncomp_fab, amrex::The_Async_Arena());

        auto CF = fab.array(CF_comp);
        auto shear2 = fab.array(shear2_comp);
        auto shear2_cached = mf_shear2_cached.array(mfi);
        auto buoy2 = fab.array(buoy2_comp);
        Array4<Real> const& bvf = vec_bvf[lev]->array(mfi);

        auto tmp_buoy = fab.array(tmp_buoy_comp);
        auto tmp_shear = fab.array(tmp_shear_comp);
        auto FXK = fab.array(FXK_comp);
        auto FXP = fab.array(FXP_comp);
        auto FEK = fab.array(FEK_comp);
        auto FEP = fab.array(FEP_comp);
        auto FCK = fab.array(FCK_comp);
        auto FCP = fab.array(FCP_comp);
        auto BCK = fab.array(BCK_comp);
        auto BCP = fab.array(BCP_comp);

        auto Akt = mf_Akt->array(mfi);
        auto Akv = mf_Akv->array(mfi);
        auto Akp = mf_Akp->array(mfi);
        auto Akk = mf_Akk->array(mfi);

        ParallelFor(bx_growloxy, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            tmp_buoy(i,j,k)=Real(0.25) * (bvf(i,j,k) + bvf(i+1,j,k) + bvf(i,j+1,k)+bvf(i+1,j+1,k));
            tmp_shear(i,j,k)=Real(0.25) * (shear2_cached(i,j,k) + shear2_cached(i+1,j,k) + shear2_cached(i,j+1,k)+shear2_cached(i+1,j+1,k));
        });

        ParallelFor(grow(bx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            buoy2(i,j,k)=Real(0.25) * (tmp_buoy(i,j,k) + tmp_buoy(i-1,j,k) + tmp_buoy(i,j-1,k)+tmp_buoy(i-1,j-1,k));
            shear2(i,j,k)=Real(0.25) * (tmp_shear(i,j,k) + tmp_shear(i-1,j,k) + tmp_shear(i,j-1,k)+tmp_shear(i-1,j-1,k));
        });

        ParallelFor(grow(xbx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            const Real transport = Real(0.5) * (Huon(i,j,k) + Huon(i,j,k-1));
            FXK(i,j,k) = gls::upstream_flux(tke, msku, i,j,k,2, 0, transport,
                                           dlo.x, dhi.x, is_periodic_in_x);
            FXP(i,j,k) = gls::upstream_flux(gls, msku, i,j,k,2, 0, transport,
                                           dlo.x, dhi.x, is_periodic_in_x);
        });
        ParallelFor(grow(ybx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            const Real transport = Real(0.5) * (Hvom(i,j,k) + Hvom(i,j,k-1));
            FEK(i,j,k) = gls::upstream_flux(tke, mskv, i,j,k,2, 1, transport,
                                           dlo.y, dhi.y, is_periodic_in_y);
            FEP(i,j,k) = gls::upstream_flux(gls, mskv, i,j,k,2, 1, transport,
                                           dlo.y, dhi.y, is_periodic_in_y);
        });

        // Vertical advection
        ParallelFor(bxD, [=] AMREX_GPU_DEVICE (int i, int j, int )
        {
            Real cff1 = Real(7.0) / Real(12.0);
            Real cff2 = one / Real(12.0);
            for (int k=1; k<=N-1; k++) {
                Real cff = Real(0.5) * (W(i,j,k+1)+W(i,j,k));
                FCK(i,j,k) = cff * (cff1 * (tke(i,j,k  ,2)+tke(i,j,k+1,2))-
                                    cff2 * (tke(i,j,k-1,2)+tke(i,j,k+2,2)));
                FCP(i,j,k) = cff * (cff1 * (gls(i,j,k  ,2)+gls(i,j,k+1,2))-
                                    cff2 * (gls(i,j,k-1,2)+gls(i,j,k+2,2)));
            }
            cff1 = one/Real(3.0);
            cff2 = Real(5.0)/Real(6.0);
            Real cff3 = one / Real(6.0);
            Real cff = Real(0.5) * (W(i,j,0)+W(i,j,1));
            FCK(i,j,0) = cff * (cff1 * tke(i,j,0,2)+cff2 * tke(i,j,1,2)-cff3 * tke(i,j,2,2));
            FCP(i,j,0) = cff * (cff1 * gls(i,j,0,2)+cff2 * gls(i,j,1,2)-cff3 * gls(i,j,2,2));
            cff = Real(0.5) * (W(i,j,N+1)+W(i,j,N));
            FCK(i,j,N) = cff * (cff1 * tke(i,j,N+1,2)+cff2*tke(i,j,N,2)-cff3*tke(i,j,N-1,2));
            FCP(i,j,N) = cff * (cff1 * gls(i,j,N+1,2)+cff2*gls(i,j,N,2)-cff3*gls(i,j,N-1,2));
        });
        // Time-step horizontal, then vertical advection, in one pass (each intermediate is
        // rounded and limited as it was when stored between two passes)
        Real gls_Kmin = solverChoice.gls_Kmin;
        Real gls_Pmin = solverChoice.gls_Pmin;
        ParallelFor(grow(bx,IntVect(0,0,-1)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            const Real thickness = Real(0.5) * (Hz(i,j,k) + Hz(i,j,k-1));
            Real cff = dt_lev * pm(i,j,0) * pn(i,j,0);
            Real tke_new = tke(i,j,k,nnew) - cff * (FXK(i+1,j  ,k)-FXK(i,j,k)+
                                                    FEK(i  ,j+1,k)-FEK(i,j,k));
            tke_new = std::max(tke_new, thickness * gls_Kmin);
            tke_new = tke_new - cff*(FCK(i,j,k  )-FCK(i,j,k-1));
            tke(i,j,k,nnew) = std::max(tke_new, thickness * gls_Kmin);

            Real gls_new = gls(i,j,k,nnew) - cff * (FXP(i+1,j  ,k)-FXP(i,j,k)+
                                                    FEP(i  ,j+1,k)-FEP(i,j,k));
            gls_new = std::max(gls_new, thickness * gls_Pmin);
            gls_new = gls_new - cff*(FCP(i,j,k  )-FCP(i,j,k-1));
            gls(i,j,k,nnew) = std::max(gls_new, thickness * gls_Pmin);
        });

        // remora.gls_max_dt: production, dissipation and vertical diffusion of tke and gls, and
        // the mixing coefficients made from them, in nsub equal sub-steps of dt_sub, with this
        // step's shear and stratification (advection above stays one step). At long steps one
        // step of them can be far longer than the turbulence time scale k/eps, and GLS swings
        // between runaway mixing and a collapse to background. tke_o and gls_o are where each
        // sub-step starts: the old time level, then the last sub-step's result. The implicit
        // part of W (remora.vert_adv_implicit) goes in the first sub-step only, for the whole
        // step (see cwi_fac). With one sub-step nothing changes.
        auto const& tke_o = fab.array(tke_o_comp);
        auto const& gls_o = fab.array(gls_o_comp);
        for (int isub = 0; isub < nsub; ++isub) {
            const int nold = (isub == 0) ? nstp : nnew;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                tke_o(i,j,k) = tke(i,j,k,nold);
                gls_o(i,j,k) = gls(i,j,k,nold);
            });
            // The solve below takes tke and gls times the w-point layer thickness, as the advection
            // above leaves them, and returns them plain: weight a later sub-step's start again.
            if (isub > 0) {
                ParallelFor(grow(bx,2,-1), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    const Real cff_Hz = Real(0.5) * (Hz(i,j,k) + Hz(i,j,k-1));
                    tke(i,j,k,nnew) *= cff_Hz;
                    gls(i,j,k,nnew) *= cff_Hz;
                });
            }
            // Compute vertical mixing, turbulent production and turbulent
            // dissipation.
            //
            Real cff = -Real(0.5) * dt_sub;
            ParallelFor(convert(bx,IntVect(0,0,0)), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                if (k==0 or k==N) {
                    FCK(i,j,k) = zero;
                    FCP(i,j,k) = zero;
                } else {
                    FCK(i,j,k) = cff * (Akk(i,j,k) + Akk(i,j,k+1)) / Hz(i,j,k);
                    FCP(i,j,k) = cff * (Akp(i,j,k) + Akp(i,j,k+1)) / Hz(i,j,k);
                }
            });
            // Compute production and dissipation terms.
            ParallelFor(grow(bx,2,-1), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                // Compute shear and buoyant production of turbulent energy (m3/s3)
                // at W-points (ignore small negative values of buoyancy).
                Real strat2 = buoy2(i,j,k);
                Real gls_c3 = (strat2 > zero) ? gls_c3m : gls_c3p;
                Real Kprod = shear2(i,j,k) * (Akv(i,j,k)-Akv_bak) -
                             strat2 * (Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp]);
                Real Pprod = gls_c1 * shear2(i,j,k) * (Akv(i,j,k)-Akv_bak) -
                             gls_c3 * strat2 * (Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp]);

                // If negative production terms, then add buoyancy to dissipation terms
                // (BCK and BCP) below, using "cff1" and "cff2" as the on/off switch.
                Real cff1 = (Kprod < zero) ? zero : one;
                Real cff2 = (Pprod < zero) ? zero : one;
                Kprod = (Kprod < zero) ? Kprod + strat2*(Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp]) : Kprod;
                Pprod = (Pprod < zero) ? Pprod + gls_c3*strat2*(Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp]) : Pprod;
                // Time-step shear and buoyancy production terms.
                Real cff_Hz = Real(0.5) * (Hz(i,j,k) + Hz(i,j,k-1));
                tke(i,j,k,nnew) = tke(i,j,k,nnew)+dt_sub * cff_Hz * Kprod;
                gls(i,j,k,nnew) = gls(i,j,k,nnew)+dt_sub
                                    *cff_Hz*Pprod*gls_o(i,j,k) / std::max(tke_o(i,j,k),gls_Kmin);

                Real gls_exp_exp1 = gls_pow(gls_o(i,j,k),gls_exp1);
                Real gls_exp_mexp1 = one / (gls_exp_exp1);
                Real tke_exp_mexp1 = gls_pow(tke_o(i,j,k),-tke_exp1);
                Real tke_exp_exp2 = gls_pow(tke_o(i,j,k),tke_exp2);

                // Compute dissipation of turbulent energy (m3/s3).
                Real wall_fac = one;
                if (Lmy25) {
                    wall_fac=one+gls_E2/(vonKar*vonKar)*
                            gls_pow(gls_exp_exp1*cmu_fac1*
                             tke_exp_mexp1*
                             (one/ (z_w(i,j,k)-z_w(i,j,0))),2)+
                            Real(0.25)/(vonKar*vonKar)*
                            gls_pow(gls_exp_exp1*cmu_fac1*
                             tke_exp_mexp1*
                             (one/ (z_w(i,j,N+1)-z_w(i,j,k))),2);
                }
                BCK(i,j,k)=cff_Hz*(one+dt_sub*
                              gls_exp_mexp1*cmu_fac2*
                              tke_exp_exp2+
                              dt_sub*(one-cff1)*strat2*
                              (Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp])/
                              tke_o(i,j,k))-
                              FCK(i,j,k)-FCK(i,j,k-1);
                BCP(i,j,k)=cff_Hz*(one+dt_sub*gls_c2*wall_fac*
                              gls_exp_mexp1*cmu_fac2*
                              tke_exp_exp2+
                              dt_sub*(one-cff2)*gls_c3*strat2*
                              (Akt(i,j,k,Temp_comp)-Akt_bak[Temp_comp])/
                              tke_o(i,j,k))-
                              FCP(i,j,k)-FCP(i,j,k-1);
            });

            // Compute production and dissipation terms. The surface length-scale factors depend
            // on host constants only, so they are evaluated once here rather than per column.
            const Real pow_Lsft_Zos = gls_pow(L_sft*Zos_eff,gls_n);
            const Real pow_Lsft = gls_pow(L_sft,gls_n);
            ParallelFor(bxD, [=] AMREX_GPU_DEVICE (int i, int j, int )
            {
                Real Zob_min = std::max(ZoBot(i,j,0), Real(0.0001));
                //----------------------------------------------------------------------
                // Time-step dissipation and vertical diffusion terms implicitly.
                //----------------------------------------------------------------------
                //
                // Set Dirichlet surface and bottom boundary conditions. Compute
                // surface roughness from wind stress (Charnok) and set Craig and
                // Banner wave breaking surface flux, if appropriate.


                tke(i,j,N+1,nnew)=std::max(cmu_fac3*Real(0.5)*
                                         std::sqrt((sustr(i,j,0)+sustr(i+1,j,0))*(sustr(i,j,0)+sustr(i+1,j,0))+
                                              (svstr(i,j,0)+svstr(i,j+1,0))*(svstr(i,j,0)+svstr(i,j+1,0))),
                                         gls_Kmin);
                tke(i,j,0,nnew)=std::max(cmu_fac3*Real(0.5)*
                                     std::sqrt((bustr(i,j,0)+bustr(i+1,j,0))*(bustr(i,j,0)+bustr(i+1,j,0))+
                                          (bvstr(i,j,0)+bvstr(i,j+1,0))*(bvstr(i,j,0)+bvstr(i,j+1,0))),
                                            gls_Kmin);

                gls(i,j,N+1,nnew)=std::max(cmu0_exp_p*
                                        gls_pow(tke(i,j,N+1,nnew),gls_m)*
                                        pow_Lsft_Zos, gls_Pmin);
                Real cff_gls = gls_fac4*gls_pow(vonKar*Zob_min,gls_n);
                gls(i,j,0,nnew)=std::max(cff_gls*gls_pow(tke(i,j,0,nnew),(gls_m)), gls_Pmin);

                // remora.vert_adv_implicit: tke and gls sit at w-levels 1..N, and their vertical
                // fluxes at the rho-levels between them. The implicit part of W there, times
                // dt pm pn, is cwi(k) = dt pm pn (Wi(k) + Wi(k+1))/2 for rho-level k = 0..N.
                // Upwind, backward Euler: row k gains cwi(k)+ - cwi(k-1)- on the diagonal,
                // cwi(k)- on the upper and -cwi(k-1)+ on the lower diagonal. The terms that
                // reach the Dirichlet values at w-levels 0 and N+1 go to the right-hand side.
                // With remora.gls_max_dt these terms go in the first sub-step only, and use the
                // whole step dt_lev, not dt_sub: advection of tke and gls stays one step, like
                // the explicit part above, and one solve over the whole step keeps a uniform
                // tke or gls uniform against the change in thickness, which nsub solves of
                // dt_sub do not. In every sub-step with dt_lev, W would advect them nsub times.
                const bool Wi_now = has_Wi && isub == 0;
                const Real cwi_fac = Wi_now ? Real(0.5) * dt_lev * pm(i,j,0) * pn(i,j,0) : Real(0.0);
                auto cwi = [&] (int k) -> Real
                {
                    return Wi_now ? cwi_fac * (Wi(i,j,k) + Wi(i,j,k+1)) : Real(0.0);
                };
                auto dgW = [&] (int k) -> Real    // diagonal
                {
                    return amrex::max(cwi(k),Real(0.0)) - amrex::min(cwi(k-1),Real(0.0));
                };
                auto upW = [&] (int k) -> Real    // upper diagonal, k < N
                {
                    return amrex::min(cwi(k),Real(0.0));
                };
                auto loW = [&] (int k) -> Real    // lower diagonal, k > 1
                {
                    return -amrex::max(cwi(k-1),Real(0.0));
                };
                if (Wi_now) {
                    tke(i,j,N,nnew) -= amrex::min(cwi(N),Real(0.0)) * tke(i,j,N+1,nnew);
                    tke(i,j,1,nnew) += amrex::max(cwi(0),Real(0.0)) * tke(i,j,0  ,nnew);
                    gls(i,j,N,nnew) -= amrex::min(cwi(N),Real(0.0)) * gls(i,j,N+1,nnew);
                    gls(i,j,1,nnew) += amrex::max(cwi(0),Real(0.0)) * gls(i,j,0  ,nnew);
                }

                // Solve tri-diagonal system for turbulent kinetic energy.
                // Might be N instead of N-1?
                Real tke_fluxt = Real(0.0);
                Real tke_fluxb = Real(0.0);
                Real cff_BCK = one/(BCK(i,j,N)+dgW(N));
                CF(i,j,N)=cff_BCK*(FCK(i,j,N-1)+loW(N));
                tke(i,j,N,nnew)=cff_BCK*(tke(i,j,N,nnew)+tke_fluxt);
                for (int k=N-1;k>=1;k--) {
                    const Real up = FCK(i,j,k) + upW(k);
                    cff_BCK = one / (BCK(i,j,k)+dgW(k)-CF(i,j,k+1)*up);
                    CF(i,j,k) = cff_BCK * (FCK(i,j,k-1) + ((k > 1) ? loW(k) : Real(0.0)));
                    tke(i,j,k,nnew) = cff_BCK * (tke(i,j,k,nnew) - up * tke(i,j,k+1,nnew));
                }
                tke(i,j,1,nnew) = tke(i,j,1,nnew) - cff_BCK * tke_fluxb;
                tke(i,j,1,nnew) = std::max(tke(i,j,1,nnew),gls_Kmin);
                for (int k=2;k<=N;k++) {
                    tke(i,j,k,nnew) = tke(i,j,k,nnew) - CF(i,j,k) * tke(i,j,k-1,nnew);
                    tke(i,j,k,nnew) = std::max(tke(i,j,k,nnew), gls_Kmin);
                }

                // Solve tri-diagonal system for generic statistical field.
                Real cff_tke = Real(0.5) * (tke(i,j,N+1,nnew) + tke(i,j,N,nnew));
                Real gls_fluxt = dt_sub*gls_fac3*gls_pow(cff_tke,gls_m)*
                                 pow_Lsft*
                                 gls_pow(Zos_eff+Real(0.5)*Hz(i,j,N),gls_n-one)*
                                 Real(0.5)*(Akp(i,j,N+1)+Akp(i,j,N));
                cff_tke=Real(0.5)*(tke(i,j,0,nnew)+tke(i,j,1,nnew));
                Real gls_fluxb = dt_sub*gls_fac2*gls_pow(cff_tke,gls_m)*
                                  gls_pow(Real(0.5)*Hz(i,j,0)+Zob_min,gls_n-one)*
                                  Real(0.5)*(Akp(i,j,0)+Akp(i,j,1));
                Real cff_BCP = one / (BCP(i,j,N)+dgW(N));
                CF(i,j,N) = cff_BCP * (FCP(i,j,N-1)+loW(N));
                gls(i,j,N,nnew)=cff_BCP*(gls(i,j,N,nnew)-gls_fluxt);
                for (int k=N-1;k>=1;k--) {
                    const Real up = FCP(i,j,k) + upW(k);
                    cff_BCP = one / (BCP(i,j,k)+dgW(k)-CF(i,j,k+1)*up);
                    CF(i,j,k) = cff_BCP * (FCP(i,j,k-1) + ((k > 1) ? loW(k) : Real(0.0)));
                    gls(i,j,k,nnew) = cff_BCP * (gls(i,j,k,nnew) - up*gls(i,j,k+1,nnew));
                }
                gls(i,j,1,nnew) = gls(i,j,1,nnew)-cff_BCP*gls_fluxb;
                gls(i,j,1,nnew) = std::max(gls(i,j,1,nnew), gls_Pmin);
                for (int k=2; k<=N; k++) {
                    gls(i,j,k,nnew) = gls(i,j,k,nnew) - CF(i,j,k) * gls(i,j,k-1,nnew);
                    gls(i,j,k,nnew) = std::max(gls(i,j,k,nnew), gls_Pmin);
                }
            });

            // Compute vertical mixing coefficients (m2/s).
            // pow(tke,-tke_exp1) and pow(tke,gls_m) are one call when the exponents agree (gls_n = -1)
            const bool same_exp_m = (-tke_exp1 == gls_m);
            ParallelFor(grow(bx,2,-1), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                const Real tke_new = std::max(tke(i,j,k,nnew),gls_Kmin);
                tke(i,j,k,nnew) = tke_new;
                Real gls_new = std::max(gls(i,j,k,nnew),gls_Pmin);
                Real gls_comparison = gls_fac5 *
                                        gls_pow(tke_new,tke_exp4)*
                                        gls_pow(std::sqrt(std::max(Real(0.0),
                                              buoy2(i,j,k)))+eps,-gls_n);
                gls_new = (gls_n >= Real(0.0)) ? std::min(gls_new,gls_comparison) : std::max(gls_new,gls_comparison);
                const Real tke_pow_m = gls_pow(tke_new,gls_m);
                const Real tke_pow_mexp1 = same_exp_m ? tke_pow_m : gls_pow(tke_new,(-tke_exp1));
                Real Ls_lmt;
                Real Ls_unlmt=std::max(eps,
                                       gls_pow(gls_new,( gls_exp1))*cmu_fac1*
                                       tke_pow_mexp1);
                // Some problems are very sensitive to this condition (ultimate cause of
                // some discrepancies in BoundaryLayer test between CPU and GPU)
                Ls_lmt = (buoy2(i,j,k) > Real(0.0)) ? std::min(Ls_unlmt,
                                                    std::sqrt(Real(0.56)*tke_new/
                                                    (std::max(Real(0.0),buoy2(i,j,k))+eps))) : Ls_unlmt;
                //
                // L <= 0.4*Depth (ROMS gls_corstep.F). The Galperin limit above
                // applies only where buoy2 > 0; this bounds L everywhere else.
                if (l_cap) { Ls_lmt = std::min(Ls_lmt, Real(0.4) * (z_w(i,j,N+1) - z_w(i,j,0))); }
                //
                //  Recompute gls based on limited length scale
                //
                gls(i,j,k,nnew)=std::max(cmu0_exp_p*
                                               tke_pow_m*
                                               gls_pow(Ls_lmt,gls_n), gls_Pmin);

                //   Compute nondimensional stability functions for tracers (Sh) and
                //   momentum (Sm).
                Real Sh, Sm;
                Real Gh=std::min(gls_Gh0,-buoy2(i,j,k)*Ls_lmt*Ls_lmt/
                                (two*tke_new));
                Gh = gls::limit_Gh(Gh, gls_Gh0, gls_Ghcri, gls_Ghmin);

                if (gls_stability_type == GLS_StabilityType::Canuto_A ||
                    gls_stability_type == GLS_StabilityType::Canuto_B) {
                    //
                    //   Canuto stability: Compute shear number.
                    //
                    Real Gm=(gls_b0/gls_fac6-gls_b1*Gh+gls_b3*gls_fac6*(Gh*Gh))/
                                 (gls_b2-gls_b4*gls_fac6*Gh);
                    Gm=std::min(Gm,shear2(i,j,k)*Ls_lmt*Ls_lmt/
                                (two*tke_new));
                    /////Gm=std::min(Gm,(gls_s1*gls_fac6*Gh-gls_s0)/(gls_s2*gls_fac6));
                    //
                    //  Compute stability functions
                    //
                    Real stab_cff=gls_b0-gls_b1*gls_fac6*Gh+gls_b2*gls_fac6*Gm+
                        gls_b3*gls_fac6*gls_fac6*Gh*Gh-gls_b4*gls_fac6*gls_fac6*Gh*Gm+
                        gls_b5*gls_fac6*gls_fac6*Gm*Gm;
                    Sm=(gls_s0-gls_s1*gls_fac6*Gh+gls_s2*gls_fac6*Gm)/stab_cff;
                    Sh=(gls_s4-gls_s5*gls_fac6*Gh+gls_s6*gls_fac6*Gm)/stab_cff;
                    Sm=std::max(Sm,Real(0.0));
                    Sh=std::max(Sh,Real(0.0));

                    //
                    //  Relate Canuto stability to ROMS notation
                    //
                    Sm=Sm*sqrt2/(gls_cmu0_cube);
                    Sh=Sh*sqrt2/gls_cmu0_cube;
                } else if (gls_stability_type == GLS_StabilityType::Galperin) {
                    Real cff_galperin = one - my_Sh2*Gh;
                    Sh = my_Sh1 / cff_galperin;
                    Sm = (my_Sm3+Sh*Gh*my_Sm4)/(one-my_Sm2*Gh);
                } else {
                    Sh = zero;
                    Sm = zero;
                }

                //  Compute vertical mixing (m2/s) coefficients of momentum and
                //  tracers.  Average ql over the start and end of this sub-step (with
                //  one sub-step, the two time levels) rather than using the new Lscale
                //  and just averaging tke.

                Real ql=sqrt2*Real(0.5)*(Ls_lmt*std::sqrt(tke_new)+
                                      Lscale(i,j,k)*std::sqrt(tke_o(i,j,k)));
                Akv(i,j,k)=Akv_bak+Sm*ql;
                for (int n=0; n<NAT; n++) {
                    Akt(i,j,k,n)=Akt_bak[n]+Sh*ql;
                }

                //  Compute vertical mixing (m2/s) coefficients of turbulent kinetic
                //  energy and generic statistical field.

                Akk(i,j,k)=Akk_bak+Sm*ql/gls_sigk;
                Akp(i,j,k)=Akp_bak+Sm*ql*ogls_sigp;

                //  Save limited length scale.
                Lscale(i,j,k)=Ls_lmt;
            });

            // Uncomment to print where the cap binds. CPU reduction every step --
            // do not leave enabled on a GPU build.
            // {
            //     Real dmax = Real(0.0), dcap = Real(0.0);
            //     amrex::LoopOnCpu(grow(bx,2,-1), [&] (int i, int j, int k) noexcept {
            //         Real Ls_u = std::max(eps,
            //             std::pow(gls(i,j,k,nnew),gls_exp1)*cmu_fac1*
            //             std::pow(tke(i,j,k,nnew),-tke_exp1));
            //         dmax = std::max(dmax, Ls_u);
            //         dcap = std::max(dcap, Real(0.4)*(z_w(i,j,N+1)-z_w(i,j,0)));
            //     });
            //     amrex::Print() << "    [LSCALE] max uncapped L = " << dmax
            //                    << " m,  cap = " << dcap << " m\n";
            // }

            ParallelFor(bxD, [=] AMREX_GPU_DEVICE (int i, int j, int )
            {
                Real Zob_min = std::max(ZoBot(i,j,0), Real(0.0001));
                Akv(i,j,N+1)=Akv_bak+L_sft*Zos_eff*gls_cmu0*
                              std::sqrt(tke(i,j,N+1,nnew));
                Akv(i,j,0)=Akv_bak+vonKar*Zob_min*gls_cmu0*
                          std::sqrt(tke(i,j,0,nnew));

                Akk(i,j,N+1)=Akk_bak+Akv(i,j,N+1)/gls_sigk;
                Akk(i,j,0)=Akk_bak+Akv(i,j,0)/gls_sigk;
                Akp(i,j,N+1)=Akp_bak+Akv(i,j,N+1)*ogls_sigp;
                Akp(i,j,0)=Akp_bak+Akv(i,j,0)/gls_sigp_cb;

                for (int n=0; n<NAT; n++) {
                    Akt(i,j,N+1,n)  = Akt_bak[n];
                    Akt(i,j,0,n) = Akt_bak[n];
                }
            });
        } // isub
    }

    if (lev == 0) {
        // At level 0 these fills are exchanges followed, for tke, gls and Akt, by boundary
        // conditions that read and write only the component being filled: one batched
        // exchange, then the conditions in the old order.
        amrex::FillBoundary(Vector<MultiFab*>{mf_tke, mf_gls, mf_Akt, mf_Akv, mf_Akp, mf_Akk},
                            geom[lev].periodicity());
        const MultiFab no_calc;
        for (int icomp=0; icomp<3; icomp++) {
            FillPatchBCs(lev, t_old[lev], *mf_tke, tke_bc(), BdyVars::null, icomp, 1,
                         0, 0, zero, no_calc);
            FillPatchBCs(lev, t_old[lev], *mf_gls, tke_bc(), BdyVars::null, icomp, 1,
                         0, 0, zero, no_calc);
        }
        for (int icomp=0; icomp<NAT; icomp++) {
            FillPatchBCs(lev, t_old[lev], *mf_Akt, zvel_bc(), BdyVars::null, icomp, 1,
                         0, 0, zero, no_calc);
        }
    } else {
        fill_gls_ghosts(lev, t_new[lev]);
        for (int icomp=0; icomp<NAT; icomp++) {
            FillPatch(lev, t_old[lev], *mf_Akt, GetVecOfPtrs(vec_Akt), zvel_bc(), BdyVars::null, icomp, false, false);
        }
        FillPatchNoBC(lev, t_old[lev], *mf_Akv, GetVecOfPtrs(vec_Akv), BdyVars::null);
        FillPatchNoBC(lev, t_old[lev], *mf_Akp, GetVecOfPtrs(vec_Akp), BdyVars::null);
        FillPatchNoBC(lev, t_old[lev], *mf_Akk, GetVecOfPtrs(vec_Akk), BdyVars::null);
    }
}
