#include <REMORA.H>
#include <REMORA_KPP.H>
#include <REMORA_Shortwave.H>

using namespace amrex;

namespace {

/** Forcing of the KPP bottom boundary layer in one column */
struct KPPBottomForcing {
    Real ustar; // friction velocity of the bottom stress [m/s]
    Real Bo;    // turbulent buoyancy flux at the bottom [m2/s3]
    Real Bosol; // shortwave buoyancy flux at the surface [m2/s3]
};

/**
 * Friction velocity and buoyancy fluxes of the bottom boundary layer at a rho point, from the
 * kinematic bottom stress, the kinematic bottom tracer fluxes and the shortwave flux. As in
 * ROMS, the buoyancy fluxes use the expansion coefficients at the surface.
 */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
KPPBottomForcing
kpp_bottom_forcing (int i, int j,
                    Array4<Real const> const& bustr, Array4<Real const> const& bvstr,
                    Array4<Real const> const& btflx, Array4<Real const> const& srflx,
                    Array4<Real const> const& alpha, Array4<Real const> const& beta,
                    Array4<Real const> const& mskr, Real g, Real Hscale2)
{
    // srflx is in W/m2 and exists only with surface fluxes that include the shortwave
    const Real sw = srflx ? srflx(i,j,0) * Hscale2 : Real(0.0);
    KPPBottomForcing bf;
    bf.ustar = kpp_friction_velocity(i, j, bustr, bvstr, mskr);
    bf.Bo = g * (alpha(i,j,0) * btflx(i,j,0,Temp_comp) - beta(i,j,0) * btflx(i,j,0,Salt_comp));
    bf.Bosol = g * alpha(i,j,0) * sw;
    return bf;
}

} // namespace

/**
 * Height of the KPP bottom boundary layer: the lowest height where the bulk Richardson number,
 * referenced to the bottom, reaches lmd_Ric, limited by the Ekman depth. Reads the height of
 * the previous step and replaces it. Corresponds to the first part of lmd_bkpp_tile in
 * lmd_bkpp.F, up to the Shapiro filter.
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_bottom_layer_depth (int lev)
{
    BL_PROFILE("REMORA::kpp_bottom_layer_depth()");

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
        Array4<Real      > const& hbbl  = vec_hbbl[lev]->array(mfi);
        Array4<Real const> const& u     = xvel_old[lev]->const_array(mfi);
        Array4<Real const> const& v     = yvel_old[lev]->const_array(mfi);
        Array4<Real const> const& pden  = vec_pden[lev]->const_array(mfi);
        Array4<Real const> const& bvf   = vec_bvf[lev]->const_array(mfi);
        Array4<Real const> const& Hz    = vec_Hz[lev]->const_array(mfi);
        Array4<Real const> const& z_r   = vec_z_r[lev]->const_array(mfi);
        Array4<Real const> const& z_w   = vec_z_w[lev]->const_array(mfi);
        Array4<Real const> const& h     = vec_h[lev]->const_array(mfi);
        Array4<Real const> const& f     = vec_fcor[lev]->const_array(mfi);
        Array4<Real const> const& bustr = vec_bustr[lev]->const_array(mfi);
        Array4<Real const> const& bvstr = vec_bvstr[lev]->const_array(mfi);
        Array4<Real const> const& btflx = vec_btflx[lev]->const_array(mfi);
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
        // critical function FC = Ritop - lmd_Ric*Ribot, whose sign change marks the height
        FArrayBox fab_col(wbx, 4, The_Async_Arena());
        auto FC = fab_col.array(0);
        auto dR = fab_col.array(1);
        auto dU = fab_col.array(2);
        auto dV = fab_col.array(3);

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            const KPPBottomForcing bf = kpp_bottom_forcing(i, j, bustr, bvstr, btflx, srflx,
                                                           alpha, beta, mskr, g, Hscale2);
            const Real zsurf = z_w(i,j,N+1);
            const Real zbot = z_w(i,j,0);

            kpp_column_derivatives(i, j, N, splines, pden, u, v, Hz, z_r, FC, dR, dU, dV);

            // Reference values at the bottom, from the reconstruction in the bottom cell
            const Real Rref = pden(i,j,0) - Hz(i,j,0) * (third * dR(i,j,0) + sixth * dR(i,j,1));
            const Real Uref = Real(0.5) * (u(i,j,0) + u(i+1,j,0))
                            - Hz(i,j,0) * (third * dU(i,j,0) + sixth * dU(i,j,1));
            const Real Vref = Real(0.5) * (v(i,j,0) + v(i,j+1,0))
                            - Hz(i,j,0) * (third * dV(i,j,0) + sixth * dV(i,j,1));

            // The extent of the part of the layer next to the bottom, from the height of the
            // previous step
            const Real bl_dpth = lmd_epsilon * (hbbl(i,j,0) - zbot);

            // The sign change is looked for below the top cell only, so FC(N+1) is not needed
            FC(i,j,0) = Real(0.0);
            for (int k = 1; k <= N; ++k) {
                // Values at the top of cell k-1, at the height of w-level k
                const Real height = z_w(i,j,k) - zbot;
                const Real swdk = jerlov_shortwave_fraction(zsurf - z_w(i,j,k), jc);
                const Real bflux = (bf.Bo + bf.Bosol * (Real(1.0) - swdk)) * mskr(i,j,0);
                const Real dist = (bflux < Real(0.0)) ? amrex::min(bl_dpth, height) : height;
                const Real ws = kpp_velocity_scales(dist, bflux, bf.ustar).ws;

                const Real Rk = pden(i,j,k-1)
                              + Hz(i,j,k-1) * (third * dR(i,j,k) + sixth * dR(i,j,k-1));
                const Real Uk = Real(0.5) * (u(i,j,k-1) + u(i+1,j,k-1))
                              + Hz(i,j,k-1) * (third * dU(i,j,k) + sixth * dU(i,j,k-1));
                const Real Vk = Real(0.5) * (v(i,j,k-1) + v(i,j+1,k-1))
                              + Hz(i,j,k-1) * (third * dV(i,j,k) + sixth * dV(i,j,k-1));

                const Real Ritop = -gorho0 * (Rk - Rref) * height;
                const Real Ribot = (Uk - Uref) * (Uk - Uref) + (Vk - Vref) * (Vk - Vref)
                                 + Vtc * height * ws * std::sqrt(std::abs(bvf(i,j,k)));
                FC(i,j,k) = Ritop - lmd_Ric * Ribot;
            }

            // Interpolate linearly to the lowest sign change, or take the surface if there is
            // none
            Real hbl = zsurf;
            for (int k = 1; k <= N; ++k) {
                if (FC(i,j,k) > Real(0.0)) {
                    hbl = (z_w(i,j,k) * FC(i,j,k-1) - z_w(i,j,k-1) * FC(i,j,k))
                        / (FC(i,j,k-1) - FC(i,j,k));
                    break;
                }
            }

            // No higher than the Ekman depth above the bottom. ROMS describes this limit as one
            // for neutral and stable forcing, but applies it under any forcing.
            const Real hekman = lmd_cekman * bf.ustar / amrex::max(std::abs(f(i,j,0)), eps)
                              - h(i,j,0);
            hbl = amrex::min(hekman, hbl);
            hbl = amrex::min(hbl, zsurf);
            hbl = amrex::max(hbl, zbot);
            hbbl(i,j,0) = hbl * mskr(i,j,0);
        });
    }
}

/**
 * Vertical viscosity Akv and diffusivities Akt in the KPP bottom boundary layer. The
 * coefficients follow the K-profile of Large et al. (1994), with the height above the bottom in
 * place of the depth, matched at the top of the layer to the coefficients already in Akv and
 * Akt. Where the surface boundary layer also reaches, each coefficient is the larger of the two
 * layers' values. Corresponds to the part of lmd_bkpp_tile in lmd_bkpp.F after the Shapiro
 * filter.
 *
 * @param[in   ] lev  level to operate on
 */
void
REMORA::kpp_bottom_layer_mixing (int lev)
{
    BL_PROFILE("REMORA::kpp_bottom_layer_mixing()");

    using namespace kpp;
    const int N = Geom(lev).Domain().size()[2]-1;
    const bool surface_layer = solverChoice.kpp_surface_layer;
    const Real g = solverChoice.g;
    const Real Hscale2 = Real(1.0) / (solverChoice.rho0 * Cp);
    const JerlovCoefficients jc = jerlov_coefficients(solverChoice.jerlov_type);
    constexpr Real eps = Real(1.0e-10);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*cons_old[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real      > const& Akv   = vec_Akv[lev]->array(mfi);
        Array4<Real      > const& Akt   = vec_Akt[lev]->array(mfi);
        Array4<Real const> const& hbbl  = vec_hbbl[lev]->const_array(mfi);
        Array4<Real const> const& hsbl  = surface_layer ? vec_hsbl[lev]->const_array(mfi)
                                                        : Array4<Real const>();
        Array4<Real const> const& z_w   = vec_z_w[lev]->const_array(mfi);
        Array4<Real const> const& bustr = vec_bustr[lev]->const_array(mfi);
        Array4<Real const> const& bvstr = vec_bvstr[lev]->const_array(mfi);
        Array4<Real const> const& btflx = vec_btflx[lev]->const_array(mfi);
        Array4<Real const> const& srflx = vec_srflx[lev] ? vec_srflx[lev]->const_array(mfi)
                                                         : Array4<Real const>();
        Array4<Real const> const& alpha = vec_alpha[lev]->const_array(mfi);
        Array4<Real const> const& beta  = vec_beta[lev]->const_array(mfi);
        Array4<Real const> const& mskr  = vec_mskr[lev]->const_array(mfi);

        const Box bx2d = makeSlab(mfi.tilebox(), 2, 0);

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
        {
            const KPPBottomForcing bf = kpp_bottom_forcing(i, j, bustr, bvstr, btflx, srflx,
                                                           alpha, beta, mskr, g, Hscale2);
            const Real m = mskr(i,j,0);
            const Real zsurf = z_w(i,j,N+1);
            const Real zbot = z_w(i,j,0);
            const Real hbl = hbbl(i,j,0);
            const Real zbl = hbl - zbot;

            // The lowest w-level above the top of the layer
            int kbbl = N+1;
            for (int k = 1; k <= N+1; ++k) {
                if (z_w(i,j,k) > hbl) {
                    kbbl = k;
                    break;
                }
            }

            // The w-levels above ksbl are in the surface layer. Without a surface layer, ROMS
            // leaves ksbl at zero, so every level takes the larger of the two values.
            const int ksbl = surface_layer ? kpp_surface_layer_index(i, j, N, hsbl(i,j,0), z_w)
                                           : 0;

            // Buoyancy flux and velocity scales at the top of the layer
            const Real bfbot = (bf.Bo + bf.Bosol
                               * (Real(1.0) - jerlov_shortwave_fraction((zsurf - hbl) * m, jc)))
                             * m;
            const Real bl_dpth = lmd_epsilon * zbl;
            const KPPVelocityScales wbl = kpp_velocity_scales(
                ((bfbot > Real(0.0)) ? Real(1.0) : lmd_epsilon) * zbl, bfbot, bf.ustar);

            // Shape functions G at the top of the layer and their derivatives, in terms of the
            // coefficients there. The derivatives are with respect to the height above the
            // bottom, hence the sign of dK_bl.
            const Real ustar2 = bf.ustar * bf.ustar;
            const Real f1 = Real(5.0) * amrex::max(Real(0.0), bfbot) * vonKar
                          / (ustar2 * ustar2 + eps);
            const Real cff = Real(1.0) / (z_w(i,j,kbbl) - z_w(i,j,kbbl-1));
            const Real cff_dn = cff * (hbl - z_w(i,j,kbbl-1));
            const Real cff_up = cff * (z_w(i,j,kbbl) - hbl);

            Real K_bl = cff_dn * Akv(i,j,kbbl) + cff_up * Akv(i,j,kbbl-1);
            Real dK_bl = -cff * (Akv(i,j,kbbl) - Akv(i,j,kbbl-1));
            const Real Gm1 = K_bl / (zbl * wbl.wm + eps) * m;
            const Real dGm1dS = amrex::min(Real(0.0), K_bl * f1 - dK_bl / (wbl.wm + eps));

            K_bl = cff_dn * Akt(i,j,kbbl,Temp_comp) + cff_up * Akt(i,j,kbbl-1,Temp_comp);
            dK_bl = -cff * (Akt(i,j,kbbl,Temp_comp) - Akt(i,j,kbbl-1,Temp_comp));
            const Real Gt1 = K_bl / (zbl * wbl.ws + eps) * m;
            const Real dGt1dS = amrex::min(Real(0.0), K_bl * f1 - dK_bl / (wbl.ws + eps));

            K_bl = cff_dn * Akt(i,j,kbbl,Salt_comp) + cff_up * Akt(i,j,kbbl-1,Salt_comp);
            dK_bl = -cff * (Akt(i,j,kbbl,Salt_comp) - Akt(i,j,kbbl-1,Salt_comp));
            const Real Gs1 = K_bl / (zbl * wbl.ws + eps) * m;
            const Real dGs1dS = amrex::min(Real(0.0), K_bl * f1 - dK_bl / (wbl.ws + eps));

            for (int k = 1; k <= N; ++k) {
                if (z_w(i,j,k) < hbl) {
                    const Real height = z_w(i,j,k) - zbot;
                    const Real swdk = jerlov_shortwave_fraction(zsurf - z_w(i,j,k), jc);
                    const Real bflux = (bf.Bo + bf.Bosol * (Real(1.0) - swdk)) * m;
                    const Real dist = (bflux < Real(0.0)) ? amrex::min(bl_dpth, height) : height;
                    const KPPVelocityScales w = kpp_velocity_scales(dist, bflux, bf.ustar);

                    // Cubic shape function of the fractional height sigma in the layer
                    const Real sigma = height / (zbl + eps) * m;
                    const Real a1 = sigma - Real(2.0);
                    const Real a2 = Real(3.0) - Real(2.0) * sigma;
                    const Real a3 = sigma - Real(1.0);
                    const Real Gm = a1 + a2 * Gm1 + a3 * dGm1dS;
                    const Real Gt = a1 + a2 * Gt1 + a3 * dGt1dS;
                    const Real Gs = a1 + a2 * Gs1 + a3 * dGs1dS;

                    const Real akv      = height * w.wm * (Real(1.0) + sigma * Gm);
                    const Real akt_temp = height * w.ws * (Real(1.0) + sigma * Gt);
                    const Real akt_salt = height * w.ws * (Real(1.0) + sigma * Gs);
                    if (k > ksbl) {
                        Akv(i,j,k) = amrex::max(Akv(i,j,k), akv);
                        Akt(i,j,k,Temp_comp) = amrex::max(Akt(i,j,k,Temp_comp), akt_temp);
                        Akt(i,j,k,Salt_comp) = amrex::max(Akt(i,j,k,Salt_comp), akt_salt);
                    } else {
                        Akv(i,j,k) = akv;
                        Akt(i,j,k,Temp_comp) = akt_temp;
                        Akt(i,j,k,Salt_comp) = akt_salt;
                    }
                }
            }
        });
    }
}
