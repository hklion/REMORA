#include <REMORA.H>
#include <REMORA_KPP.H>
#include <REMORA_Shortwave.H>

using namespace amrex;

namespace {

/** Surface forcing of the KPP boundary layer in one column */
struct KPPSurfaceForcing {
    Real ustar; // friction velocity [m/s]
    Real Bo;    // turbulent buoyancy flux, without the shortwave [m2/s3]
    Real Bosol; // shortwave buoyancy flux [m2/s3]
};

/**
 * Friction velocity and surface buoyancy fluxes at a rho point, from the kinematic surface
 * stress, the kinematic surface tracer fluxes and the shortwave flux. The temperature flux
 * includes the shortwave, which is split off into Bosol.
 */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
KPPSurfaceForcing
kpp_surface_forcing (int i, int j,
                     Array4<Real const> const& sustr, Array4<Real const> const& svstr,
                     Array4<Real const> const& stflx, Array4<Real const> const& srflx,
                     Array4<Real const> const& alpha, Array4<Real const> const& beta,
                     Array4<Real const> const& mskr, Real g, Real Hscale2)
{
    const Real su = Real(0.5) * (sustr(i,j,0) + sustr(i+1,j,0));
    const Real sv = Real(0.5) * (svstr(i,j,0) + svstr(i,j+1,0));
    // srflx is in W/m2 and exists only with surface fluxes that include the shortwave
    const Real sw = srflx ? srflx(i,j,0) * Hscale2 : Real(0.0);
    KPPSurfaceForcing sf;
    sf.ustar = std::sqrt(std::sqrt(su * su + sv * sv)) * mskr(i,j,0);
    sf.Bo = g * (alpha(i,j,0) * (stflx(i,j,0,Temp_comp) - sw)
                 - beta(i,j,0) * stflx(i,j,0,Salt_comp));
    sf.Bosol = g * alpha(i,j,0) * sw;
    return sf;
}

} // namespace

/**
 * Depth of the KPP surface boundary layer: the shallowest depth where the bulk Richardson
 * number reaches lmd_Ric, limited by the Ekman and Monin-Obukhov depths under stable forcing.
 * Reads the depth of the previous step and replaces it. Corresponds to the first part of
 * lmd_skpp_tile in lmd_skpp.F, up to the Shapiro filter.
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_surface_layer_depth (int lev)
{
    BL_PROFILE("REMORA::kpp_surface_layer_depth()");

    using namespace kpp;
    const int N = Geom(lev).Domain().size()[2]-1;
    const bool splines = solverChoice.kpp_ri_splines;
    const Real g = solverChoice.g;
    const Real gorho0 = g / solverChoice.rho0;
    const Real Hscale2 = Real(1.0) / (solverChoice.rho0 * Cp);
    const JerlovCoefficients jc = jerlov_coefficients(solverChoice.jerlov_type);
    // Coefficient of the unresolved turbulent velocity shear in the bulk Richardson number
    const Real Vtc = lmd_Cv * std::sqrt(-lmd_betaT)
                   / (std::sqrt(lmd_cs * lmd_epsilon) * lmd_Ric * vonKar * vonKar);
    constexpr Real eps = Real(1.0e-10);
    const Real sixth = Real(1.0) / Real(6.0);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*cons_old[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real      > const& hsbl  = vec_hsbl[lev]->array(mfi);
        Array4<Real const> const& u     = xvel_old[lev]->const_array(mfi);
        Array4<Real const> const& v     = yvel_old[lev]->const_array(mfi);
        Array4<Real const> const& pden  = vec_pden[lev]->const_array(mfi);
        Array4<Real const> const& bvf   = vec_bvf[lev]->const_array(mfi);
        Array4<Real const> const& Hz    = vec_Hz[lev]->const_array(mfi);
        Array4<Real const> const& z_r   = vec_z_r[lev]->const_array(mfi);
        Array4<Real const> const& z_w   = vec_z_w[lev]->const_array(mfi);
        Array4<Real const> const& f     = vec_fcor[lev]->const_array(mfi);
        Array4<Real const> const& sustr = vec_sustr[lev]->const_array(mfi);
        Array4<Real const> const& svstr = vec_svstr[lev]->const_array(mfi);
        Array4<Real const> const& stflx = vec_stflx[lev]->const_array(mfi);
        Array4<Real const> const& srflx = vec_srflx[lev] ? vec_srflx[lev]->const_array(mfi)
                                                         : Array4<Real const>();
        Array4<Real const> const& alpha = vec_alpha[lev]->const_array(mfi);
        Array4<Real const> const& beta  = vec_beta[lev]->const_array(mfi);
        Array4<Real const> const& mskr  = vec_mskr[lev]->const_array(mfi);

        const Box bx = mfi.tilebox();
        const Box bx2d = makeSlab(bx, 2, 0);
        const Box wbx(IntVect(bx.smallEnd(0), bx.smallEnd(1), 0),
                      IntVect(bx.bigEnd(0), bx.bigEnd(1), N+1));

        // Vertical derivatives of potential density and velocity at w-levels, and the
        // critical function FC = Ritop - lmd_Ric*Ribot, whose sign change marks the depth
        FArrayBox fab_col(wbx, 4, The_Async_Arena());
        auto FC = fab_col.array(0);
        auto dR = fab_col.array(1);
        auto dU = fab_col.array(2);
        auto dV = fab_col.array(3);

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            const KPPSurfaceForcing sf = kpp_surface_forcing(i, j, sustr, svstr, stflx, srflx,
                                                             alpha, beta, mskr, g, Hscale2);
            const Real zsurf = z_w(i,j,N+1);

            if (splines) {
                // Conservative parabolic splines, with zero derivatives at the bottom and
                // surface
                FC(i,j,0) = Real(0.0);
                dR(i,j,0) = Real(0.0);
                dU(i,j,0) = Real(0.0);
                dV(i,j,0) = Real(0.0);
                for (int k = 1; k <= N; ++k) {
                    const Real cff = Real(1.0) / (Real(2.0) * Hz(i,j,k)
                                                  + Hz(i,j,k-1) * (Real(2.0) - FC(i,j,k-1)));
                    FC(i,j,k) = cff * Hz(i,j,k);
                    dR(i,j,k) = cff * (Real(6.0) * (pden(i,j,k) - pden(i,j,k-1))
                                       - Hz(i,j,k-1) * dR(i,j,k-1));
                    dU(i,j,k) = cff * (Real(3.0) * (u(i  ,j,k) - u(i  ,j,k-1)
                                                  + u(i+1,j,k) - u(i+1,j,k-1))
                                       - Hz(i,j,k-1) * dU(i,j,k-1));
                    dV(i,j,k) = cff * (Real(3.0) * (v(i,j  ,k) - v(i,j  ,k-1)
                                                  + v(i,j+1,k) - v(i,j+1,k-1))
                                       - Hz(i,j,k-1) * dV(i,j,k-1));
                }
                dR(i,j,N+1) = Real(0.0);
                dU(i,j,N+1) = Real(0.0);
                dV(i,j,N+1) = Real(0.0);
                for (int k = N; k >= 1; --k) {
                    dR(i,j,k) -= FC(i,j,k) * dR(i,j,k+1);
                    dU(i,j,k) -= FC(i,j,k) * dU(i,j,k+1);
                    dV(i,j,k) -= FC(i,j,k) * dV(i,j,k+1);
                }
            } else {
                for (int k = 1; k <= N; ++k) {
                    Real cff = Real(1.0) / (z_r(i,j,k) - z_r(i,j,k-1));
                    dR(i,j,k) = cff * (pden(i,j,k) - pden(i,j,k-1));
                    cff *= Real(0.5);
                    dU(i,j,k) = cff * (u(i,j,k) - u(i,j,k-1) + u(i+1,j,k) - u(i+1,j,k-1));
                    dV(i,j,k) = cff * (v(i,j,k) - v(i,j,k-1) + v(i,j+1,k) - v(i,j+1,k-1));
                }
                dR(i,j,0) = Real(0.0);
                dU(i,j,0) = Real(0.0);
                dV(i,j,0) = Real(0.0);
                dR(i,j,N+1) = Real(0.0);
                dU(i,j,N+1) = Real(0.0);
                dV(i,j,N+1) = Real(0.0);
            }

            // Reference values at the surface, from the reconstruction in the top cell
            const Real Rref = pden(i,j,N) + Hz(i,j,N) * (third * dR(i,j,N+1) + sixth * dR(i,j,N));
            const Real Uref = Real(0.5) * (u(i,j,N) + u(i+1,j,N))
                            + Hz(i,j,N) * (third * dU(i,j,N+1) + sixth * dU(i,j,N));
            const Real Vref = Real(0.5) * (v(i,j,N) + v(i,j+1,N))
                            + Hz(i,j,N) * (third * dV(i,j,N+1) + sixth * dV(i,j,N));

            // The surface layer extent from the depth of the previous step
            const Real sl_dpth = lmd_epsilon * (zsurf - hsbl(i,j,0));

            FC(i,j,N+1) = Real(0.0);
            for (int k = N; k >= 0; --k) {
                // Values at the bottom of cell k, at the depth of w-level k
                const Real depth = zsurf - z_w(i,j,k);
                const Real bflux = (sf.Bo + sf.Bosol
                                   * (Real(1.0) - jerlov_shortwave_fraction(depth, jc)))
                                 * mskr(i,j,0);
                const Real dist = (bflux < Real(0.0)) ? amrex::min(sl_dpth, depth) : depth;
                const Real ws = kpp_velocity_scales(dist, bflux, sf.ustar).ws;

                const Real Rk = pden(i,j,k) - Hz(i,j,k) * (third * dR(i,j,k) + sixth * dR(i,j,k+1));
                const Real Uk = Real(0.5) * (u(i,j,k) + u(i+1,j,k))
                              - Hz(i,j,k) * (third * dU(i,j,k) + sixth * dU(i,j,k+1));
                const Real Vk = Real(0.5) * (v(i,j,k) + v(i,j+1,k))
                              - Hz(i,j,k) * (third * dV(i,j,k) + sixth * dV(i,j,k+1));

                const Real Ritop = -gorho0 * (Rref - Rk) * depth;
                const Real Ribot = (Uref - Uk) * (Uref - Uk) + (Vref - Vk) * (Vref - Vk)
                                 + Vtc * depth * ws * std::sqrt(std::abs(bvf(i,j,k)));
                FC(i,j,k) = Ritop - lmd_Ric * Ribot;
            }

            // Interpolate linearly to the shallowest sign change, or take the depth of the
            // lowest interior w-level if there is none
            Real hbl = z_w(i,j,1);
            for (int k = N+1; k >= 2; --k) {
                if (FC(i,j,k-1) > Real(0.0)) {
                    hbl = (z_w(i,j,k) * FC(i,j,k-1) - z_w(i,j,k-1) * FC(i,j,k))
                        / (FC(i,j,k-1) - FC(i,j,k));
                    break;
                }
            }

            // Under stable forcing, no deeper than the Ekman and Monin-Obukhov depths
            const Real zgrid = (zsurf - hbl) * mskr(i,j,0);
            const Real bfsfc = (sf.Bo + sf.Bosol * (Real(1.0) - jerlov_shortwave_fraction(zgrid, jc)))
                             * mskr(i,j,0);
            if (sf.ustar > Real(0.0) && bfsfc > Real(0.0)) {
                const Real hekman = lmd_cekman * sf.ustar / amrex::max(std::abs(f(i,j,0)), eps);
                const Real hmonob = lmd_cmonob * sf.ustar * sf.ustar * sf.ustar
                                  / amrex::max(vonKar * bfsfc, eps);
                hbl = zsurf - amrex::min(hekman, amrex::min(hmonob, zsurf - hbl));
            }
            hbl = amrex::min(hbl, zsurf);
            hbl = amrex::max(hbl, z_w(i,j,0));
            hsbl(i,j,0) = hbl * mskr(i,j,0);
        });
    }
}

/**
 * Smooth the depth of the KPP surface boundary layer with a Shapiro filter: a 1-2-1 average in
 * y, then in x, over wet cells, then limit it to the water column again. Corresponds to
 * shapiro2d_tile in shapiro.F and the limits after it in lmd_skpp_tile (LMD_SHAPIRO).
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_shapiro_filter (int lev)
{
    BL_PROFILE("REMORA::kpp_shapiro_filter()");

    const int N = Geom(lev).Domain().size()[2]-1;

    // Zero-gradient ghost cells at physical edges, as ROMS's bc_r2d. The filter reads this
    // copy, so that no tile reads values another tile has already filtered.
    FillPatch(lev, t_old[lev], *vec_hsbl[lev], GetVecOfPtrs(vec_hsbl), foextrap_periodic_bc());
    MultiFab hsbl_unfiltered(vec_hsbl[lev]->boxArray(), vec_hsbl[lev]->DistributionMap(), 1,
                             IntVect(1,1,0));
    MultiFab::Copy(hsbl_unfiltered, *vec_hsbl[lev], 0, 0, 1, IntVect(1,1,0));

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*vec_hsbl[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real      > const& hsbl = vec_hsbl[lev]->array(mfi);
        Array4<Real const> const& A    = hsbl_unfiltered.const_array(mfi);
        Array4<Real const> const& m    = vec_mskr[lev]->const_array(mfi);
        Array4<Real const> const& z_w  = vec_z_w[lev]->const_array(mfi);

        const Box bx2d = mfi.tilebox();
        // The y pass covers one more cell on each side in x, which the x pass reads
        const Box xbx = grow(bx2d, 0, 1);
        FArrayBox fab_wrk(xbx, 1, The_Async_Arena());
        auto Awrk = fab_wrk.array();

        ParallelFor(xbx, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            Awrk(i,j,0) = A(i,j,0) + Real(0.25) * (A(i,j-1,0) * m(i,j-1,0) + A(i,j+1,0) * m(i,j+1,0)
                                                 - Real(2.0) * A(i,j,0) * m(i,j,0))
                                               * m(i,j-1,0) * m(i,j+1,0) * m(i,j,0);
        });
        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            Real h = Awrk(i,j,0) + Real(0.25) * (Awrk(i-1,j,0) * m(i-1,j,0)
                                               + Awrk(i+1,j,0) * m(i+1,j,0)
                                               - Real(2.0) * Awrk(i,j,0) * m(i,j,0))
                                             * m(i-1,j,0) * m(i+1,j,0) * m(i,j,0);
            h = amrex::min(h, z_w(i,j,N+1));
            h = amrex::max(h, z_w(i,j,0));
            hsbl(i,j,0) = h * m(i,j,0);
        });
    }
}

/**
 * Vertical viscosity Akv, diffusivities Akt and nonlocal transport ghats in the KPP surface
 * boundary layer. The coefficients follow the K-profile of Large et al. (1994), matched at the
 * base of the layer to the interior coefficients already in Akv and Akt. Corresponds to the
 * part of lmd_skpp_tile in lmd_skpp.F after the Shapiro filter.
 *
 * Two departures from ROMS: the nonlocal transport of salinity has the sign of that of
 * temperature, so that both carry the surface flux down, and the nonlocal transport is on or
 * off for the whole layer, as the buoyancy flux at its base decides, rather than at each level.
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_surface_layer_mixing (int lev)
{
    BL_PROFILE("REMORA::kpp_surface_layer_mixing()");

    using namespace kpp;
    const int N = Geom(lev).Domain().size()[2]-1;
    const bool nonlocal = solverChoice.kpp_nonlocal;
    const Real g = solverChoice.g;
    const Real Hscale2 = Real(1.0) / (solverChoice.rho0 * Cp);
    const JerlovCoefficients jc = jerlov_coefficients(solverChoice.jerlov_type);
    // Coefficient of the nonlocal transport
    const Real Cg = lmd_Cstar * vonKar * std::pow(lmd_cs * vonKar * lmd_epsilon, third);
    constexpr Real eps = Real(1.0e-10);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*cons_old[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real      > const& Akv   = vec_Akv[lev]->array(mfi);
        Array4<Real      > const& Akt   = vec_Akt[lev]->array(mfi);
        Array4<Real      > const& ghats = nonlocal ? vec_ghats[lev]->array(mfi) : Array4<Real>();
        Array4<Real const> const& hsbl  = vec_hsbl[lev]->const_array(mfi);
        Array4<Real const> const& z_w   = vec_z_w[lev]->const_array(mfi);
        Array4<Real const> const& sustr = vec_sustr[lev]->const_array(mfi);
        Array4<Real const> const& svstr = vec_svstr[lev]->const_array(mfi);
        Array4<Real const> const& bustr = vec_bustr[lev]->const_array(mfi);
        Array4<Real const> const& bvstr = vec_bvstr[lev]->const_array(mfi);
        Array4<Real const> const& stflx = vec_stflx[lev]->const_array(mfi);
        Array4<Real const> const& srflx = vec_srflx[lev] ? vec_srflx[lev]->const_array(mfi)
                                                         : Array4<Real const>();
        Array4<Real const> const& alpha = vec_alpha[lev]->const_array(mfi);
        Array4<Real const> const& beta  = vec_beta[lev]->const_array(mfi);
        Array4<Real const> const& mskr  = vec_mskr[lev]->const_array(mfi);

        const Box bx2d = makeSlab(mfi.tilebox(), 2, 0);

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            const KPPSurfaceForcing sf = kpp_surface_forcing(i, j, sustr, svstr, stflx, srflx,
                                                             alpha, beta, mskr, g, Hscale2);
            const Real m = mskr(i,j,0);
            const Real zsurf = z_w(i,j,N+1);
            const Real hbl = hsbl(i,j,0);
            const Real zbl = zsurf - hbl;

            // The w-level whose cell below holds the base of the layer: the levels above it
            // are in the layer, and it keeps its interior value
            int ksbl = 1;
            for (int k = N+1; k >= 2; --k) {
                if (z_w(i,j,k-1) < hbl) {
                    ksbl = k;
                    break;
                }
            }

            // Buoyancy flux and velocity scales at the base of the layer
            const Real bfsfc = (sf.Bo + sf.Bosol
                               * (Real(1.0) - jerlov_shortwave_fraction(zbl * m, jc))) * m;
            const Real sl_dpth = lmd_epsilon * zbl;
            const KPPVelocityScales wbl = kpp_velocity_scales(
                ((bfsfc > Real(0.0)) ? Real(1.0) : lmd_epsilon) * zbl, bfsfc, sf.ustar);

            // Shape functions G at the base of the layer and their derivatives, in terms of the
            // interior coefficients there, or of neutral bottom boundary layer similarity when
            // the layer reaches the bottom
            const Real ustar2 = sf.ustar * sf.ustar;
            const Real f1 = Real(5.0) * amrex::max(Real(0.0), bfsfc) * vonKar
                          / (ustar2 * ustar2 + eps);
            Real Gm1, Gt1, Gs1, dGm1dS, dGt1dS, dGs1dS;
            if (hbl > z_w(i,j,1)) {
                const int k = ksbl;
                const Real cff = Real(1.0) / (z_w(i,j,k) - z_w(i,j,k-1));
                const Real cff_dn = cff * (hbl - z_w(i,j,k-1));
                const Real cff_up = cff * (z_w(i,j,k) - hbl);

                Real K_bl = cff_dn * Akv(i,j,k) + cff_up * Akv(i,j,k-1);
                Real dK_bl = cff * (Akv(i,j,k) - Akv(i,j,k-1));
                Gm1 = K_bl / (zbl * wbl.wm + eps) * m;
                dGm1dS = amrex::min(Real(0.0), -dK_bl / (wbl.wm + eps) - K_bl * f1);

                K_bl = cff_dn * Akt(i,j,k,Temp_comp) + cff_up * Akt(i,j,k-1,Temp_comp);
                dK_bl = cff * (Akt(i,j,k,Temp_comp) - Akt(i,j,k-1,Temp_comp));
                Gt1 = K_bl / (zbl * wbl.ws + eps) * m;
                dGt1dS = amrex::min(Real(0.0), -dK_bl / (wbl.ws + eps) - K_bl * f1);

                K_bl = cff_dn * Akt(i,j,k,Salt_comp) + cff_up * Akt(i,j,k-1,Salt_comp);
                dK_bl = cff * (Akt(i,j,k,Salt_comp) - Akt(i,j,k-1,Salt_comp));
                Gs1 = K_bl / (zbl * wbl.ws + eps) * m;
                dGs1dS = amrex::min(Real(0.0), -dK_bl / (wbl.ws + eps) - K_bl * f1);
            } else {
                ksbl = 0;
                const Real bstr_u = Real(0.5) * (bustr(i,j,0) + bustr(i+1,j,0));
                const Real bstr_v = Real(0.5) * (bvstr(i,j,0) + bvstr(i,j+1,0));
                const Real ustarb = std::sqrt(std::sqrt(bstr_u * bstr_u + bstr_v * bstr_v)) * m;
                const Real dK_bl = vonKar * ustarb;
                const Real K_bl = dK_bl * (hbl - z_w(i,j,0));
                Gm1 = K_bl / (zbl * wbl.wm + eps) * m;
                dGm1dS = amrex::min(Real(0.0), -dK_bl / (wbl.wm + eps) - K_bl * f1);
                Gt1 = K_bl / (zbl * wbl.ws + eps) * m;
                dGt1dS = amrex::min(Real(0.0), -dK_bl / (wbl.ws + eps) - K_bl * f1);
                Gs1 = Gt1;
                dGs1dS = dGt1dS;
            }

            // The nonlocal transport per unit diffusivity, before the scaling with depth below
            const Real cg = (bfsfc < Real(0.0)) ? Cg : Real(0.0);
            const Real sw = srflx ? srflx(i,j,0) * Hscale2 : Real(0.0);

            if (nonlocal) {
                for (int n = 0; n < NAT; ++n) {
                    ghats(i,j,0,n) = Real(0.0);
                    ghats(i,j,N+1,n) = Real(0.0);
                }
            }

            for (int k = 1; k <= N; ++k) {
                if (k > ksbl) {
                    const Real depth = zsurf - z_w(i,j,k);
                    const Real swdk = jerlov_shortwave_fraction(depth, jc);
                    const Real bflux = (sf.Bo + sf.Bosol * (Real(1.0) - swdk)) * m;
                    const Real dist = (bflux < Real(0.0)) ? amrex::min(sl_dpth, depth) : depth;
                    const KPPVelocityScales w = kpp_velocity_scales(dist, bflux, sf.ustar);

                    // Cubic shape function of the fractional depth sigma in the layer
                    const Real sigma = depth / (zbl + eps) * m;
                    const Real a1 = sigma - Real(2.0);
                    const Real a2 = Real(3.0) - Real(2.0) * sigma;
                    const Real a3 = sigma - Real(1.0);
                    const Real Gm = a1 + a2 * Gm1 + a3 * dGm1dS;
                    const Real Gt = a1 + a2 * Gt1 + a3 * dGt1dS;
                    const Real Gs = a1 + a2 * Gs1 + a3 * dGs1dS;

                    Akv(i,j,k) = depth * w.wm * (Real(1.0) + sigma * Gm);
                    Akt(i,j,k,Temp_comp) = depth * w.ws * (Real(1.0) + sigma * Gt);
                    Akt(i,j,k,Salt_comp) = depth * w.ws * (Real(1.0) + sigma * Gs);

                    if (nonlocal) {
                        // The surface fluxes less the shortwave absorbed above this level,
                        // positive into the ocean
                        const Real cff = cg / (zbl * w.ws + eps);
                        ghats(i,j,k,Temp_comp) = -cff * (stflx(i,j,0,Temp_comp) - sw * swdk);
                        ghats(i,j,k,Salt_comp) = -cff * stflx(i,j,0,Salt_comp);
                    }
                } else if (nonlocal) {
                    ghats(i,j,k,Temp_comp) = Real(0.0);
                    ghats(i,j,k,Salt_comp) = Real(0.0);
                }
            }
        });
    }
}
