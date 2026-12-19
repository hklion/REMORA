#include <REMORA.H>

using namespace amrex;

namespace {

/** Average of a cell-centered field onto the u-face (IOFF = 1), the v-face (JOFF = 1), or
 *  its value at the cell center for tracers (both 0). */
template <int IOFF, int JOFF>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real face_avg (Array4<Real const> const& a, int i, int j, int k) noexcept
{
    if constexpr (IOFF == 0 && JOFF == 0) {
        return a(i,j,k);
    } else {
        return Real(0.5) * (a(i-IOFF,j-JOFF,k) + a(i,j,k));
    }
}

}

/**
 * Splits the vertical volume flux W into an explicit part We and an implicit part Wi,
 * We + Wi = W, as ucla-roms omega.F does (adaptive implicit vertical advection,
 * Shchepetkin 2015, Ocean Modelling 91). Where the explicit Courant number at a w-level,
 * vertical plus the larger horizontal outflow Courant number of the two cells it
 * separates, stays below cu_min = 0.6 cu_max, all of W is explicit. Above that the
 * explicit part levels off smoothly, and it never takes the combined Courant number past
 * cu_max; the rest goes to Wi, which implicit_vert_adv advects implicitly.
 *
 * W and We may be the same array: each level's W is read before its We is written.
 *
 * @param[in   ] bx2d    the columns (a slab at k = 0)
 * @param[in   ] W       vertical volume flux at the w-levels, zero at k = 0 and N+1
 * @param[  out] We      explicit part
 * @param[  out] Wi      implicit part
 * @param[in   ] Huon    u-volume flux
 * @param[in   ] Hvom    v-volume flux
 * @param[in   ] Hz      cell thickness
 * @param[in   ] pm      1/dx
 * @param[in   ] pn      1/dy
 * @param[in   ] mskr    land-sea mask at rho-points
 * @param[in   ] N       number of vertical levels
 * @param[in   ] dtau    time step the explicit part is taken with
 * @param[in   ] cu_max  largest combined Courant number for the explicit part
 */
void
REMORA::split_W (const Box& bx2d,
                 const Array4<Real const>& W,
                 const Array4<Real      >& We,
                 const Array4<Real      >& Wi,
                 const Array4<Real const>& Huon,
                 const Array4<Real const>& Hvom,
                 const Array4<Real const>& Hz,
                 const Array4<Real const>& pm,
                 const Array4<Real const>& pn,
                 const Array4<Real const>& mskr,
                 const int N, const Real dtau, const Real cu_max)
{
    BL_PROFILE("REMORA::split_W()");
    // ucla-roms omega.F: cu_min = 0.6, cu_max = 1
    const Real cmnx   = Real(0.6);
    const Real cutoff = Real(2.0) - cmnx;
    const Real r4cmx  = Real(0.25) / (one - cmnx);

    ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int )
    {
        const Real cx0 = dtau * pm(i,j,0) * pn(i,j,0);
        const Real msk = mskr(i,j,0);

        // Volume flux out of cell k through its four sides
        auto outflow = [&] (int k) -> Real
        {
            return amrex::max(Huon(i+1,j,k),Real(0.0)) - amrex::min(Huon(i,j,k),Real(0.0))
                 + amrex::max(Hvom(i,j+1,k),Real(0.0)) - amrex::min(Hvom(i,j,k),Real(0.0));
        };

        We(i,j,0) = zero;
        Wi(i,j,0) = zero;
        Real cx_lo = outflow(0);
        for (int k = 1; k <= N; ++k) {
            const Real cx_hi = outflow(k);
            const Real c2d = amrex::max(cx_lo, cx_hi);
            const Real dh  = amrex::min(Hz(i,j,k-1), Hz(i,j,k));
            const Real w   = W(i,j,k);

            // In units of thickness: cw/dh is the vertical Courant number
            const Real cw_max = cu_max * dh - c2d * cx0;
            Real we = zero;
            if (cw_max > zero) {
                const Real cw_min = cw_max * cmnx;
                const Real cw     = amrex::Math::abs(w) * cx0;
                if (cw < cw_min) {
                    we = w;
                } else {
                    const Real cw_max2 = cw_max * cw_max;
                    const Real cff = (cw < cutoff * cw_max)
                                   ? cw_max2 + r4cmx * (cw - cw_min) * (cw - cw_min)
                                   : cw_max * cw;
                    we = cw_max2 * w / cff;
                }
            }
            We(i,j,k) = msk * we;
            Wi(i,j,k) = msk * (w - we);
            cx_lo = cx_hi;
        }
        We(i,j,N+1) = zero;
        Wi(i,j,N+1) = zero;
    });
}

/**
 * Advects phi vertically with the implicit part Wi of the vertical volume flux: first-order
 * upwind, backward Euler, a tridiagonal solve in each column, as ucla-roms step3d_t.F and
 * step3d_uv.F do with their Wi. Solves
 *
 *   Hd(k) phi_new(k) + c (F(k+1) - F(k)) = Hd(k) phi(k),
 *   F(k) = max(Wi(k),0) phi_new(k-1) + min(Wi(k),0) phi_new(k),   c = dtau pm pn,
 *
 * with no flux through the bed and the surface. For a tracer, Hd is the thickness the
 * explicit update divided by (one made with the whole of W), so a uniform tracer stays
 * uniform. For u and v, Hd, Wi, pm and pn are averaged onto the face from its two columns.
 * rhs_uv_3d interpolates the explicit part of W onto the face with fourth-order weights
 * instead. The implicit part is upwinded to first order, so a higher-order average would not
 * raise the scheme's order, and the two-point one keeps each face's solve to its own two
 * columns. So on a face the two parts do not add up exactly to a fourth-order average of the
 * whole of W; they do where the split leaves all of W explicit.
 *
 * @param[in   ] phi_bx  box to update on
 * @param[in   ] ioff    x-direction offset: 1 for u, 0 otherwise
 * @param[in   ] joff    y-direction offset: 1 for v, 0 otherwise
 * @param[inout] phi     velocity (u or v) or tracer
 * @param[in   ] Hd      cell thickness for the solve, at rho-points
 * @param[in   ] Wi      implicit part of W, at rho-points
 * @param[in   ] pm      1/dx
 * @param[in   ] pn      1/dy
 * @param[in   ] nnew    component of phi to update
 * @param[in   ] N       number of vertical levels
 * @param[in   ] dtau    time step
 */
void
REMORA::implicit_vert_adv (const Box& phi_bx, const int ioff, const int joff,
                           const Array4<Real      >& phi,
                           const Array4<Real const>& Hd,
                           const Array4<Real const>& Wi,
                           const Array4<Real const>& pm,
                           const Array4<Real const>& pn,
                           const int nnew, const int N, const Real dtau)
{
    BL_PROFILE("REMORA::implicit_vert_adv()");
    AMREX_ASSERT(phi_bx.smallEnd(2) == 0 && phi_bx.bigEnd(2) == N);

    // Tile-private scratch: the eliminated upper diagonal
    FArrayBox fab(phi_bx, 1, The_Async_Arena());
    auto const& CF = fab.array();

    const Box bx2d = makeSlab(phi_bx,2,0);

    AMREX_ASSERT(ioff + joff <= 1);
    const int face = (ioff == 1) ? 1 : ((joff == 1) ? 2 : 0);

    // Forward elimination from the bed up; phi(k) is overwritten with the eliminated
    // right-hand side. One GPU thread per column walks the levels; on the CPU the level
    // loop is outermost.
    AnyCTO(TypeList<CompileTimeOptions<0,1,2>>{}, {face},
    [&] (auto const& f) { ParallelFor(bx2d, N+1, f); },
    [=] AMREX_GPU_DEVICE (int i, int j, int, int k, auto face_c)
    {
        constexpr int IO = (face_c.value == 1) ? 1 : 0;
        constexpr int JO = (face_c.value == 2) ? 1 : 0;
        const Real c   = dtau * face_avg<IO,JO>(pm,i,j,0) * face_avg<IO,JO>(pn,i,j,0);
        const Real wlo = (k == 0) ? zero : c * face_avg<IO,JO>(Wi,i,j,k  );
        const Real whi = (k == N) ? zero : c * face_avg<IO,JO>(Wi,i,j,k+1);
        const Real Hk  = face_avg<IO,JO>(Hd,i,j,k);

        const Real a  = -amrex::max(wlo, Real(0.0));                          // phi(k-1)
        const Real b  = Hk + amrex::max(whi, Real(0.0)) - amrex::min(wlo, Real(0.0)); // phi(k)
        const Real cu = amrex::min(whi, Real(0.0));                           // phi(k+1)

        const Real CFm1 = (k == 0) ? zero : CF(i,j,k-1);
        const Real DCm1 = (k == 0) ? zero : phi(i,j,k-1,nnew);

        const Real cff = one / (b - a * CFm1);
        CF(i,j,k) = cu * cff;
        phi(i,j,k,nnew) = cff * (Hk * phi(i,j,k,nnew) - a * DCm1);
    });

    // Back substitution from the top down
    ParallelFor(bx2d, N, [=] AMREX_GPU_DEVICE (int i, int j, int, int kk)
    {
        const int k = N - 1 - kk;
        phi(i,j,k,nnew) -= CF(i,j,k) * phi(i,j,k+1,nnew);
    });
}
