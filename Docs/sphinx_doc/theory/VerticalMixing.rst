
 .. role:: cpp(code)
    :language: c++

.. _sec:VerticalMixing:

Vertical Mixing Parametrizations
================================

These equations are as given in the `ROMS documentation`_

.. _`ROMS documentation`: https://www.myroms.org/wiki/Vertical_Mixing_Parameterizations

The type of vertical mixing parametrization can be chosen in the :ref:`inputs file<list-of-parameters-15>` with the ``remora.vertical_mixing_type`` option.

Analytic Mixing
---------------

By default, the vertical mixing coefficients :math:`K_v` and :math:`K_t` (``vec_Akv`` and ``vec_Akt`` in the code)
are defined as a custom function in ``init_analytic_vmix`` in the problem's ``prob.cpp`` file. This function can be defined to be a function of simulation variables, most commonly depth :math:`z_w`. It is re-evaluated at every time step.

Generic Length Scale (GLS)
--------------------------

The Generic Length Scale (GLS) model is a two-equation turbulence closure scheme which can be tuned to behave like many of the traditional schemes such as Mellor and Yamada 2.5. This class of schemes add additional prognostic equations for the turbulent kinetic energy :math:`k=\frac{q^2}{2}` and the product :math:`kl`, where :math:`l` is a length scale. The evolution equation for TKE is:

.. math::
    \frac{D}{Dt}\left(\frac{q^2}{2}\right)-\frac{\partial}{\partial z} \left[K_q \frac{\partial}{\partial z} \left(\frac{q^2}{2}\right)\right] = P_s + P_b + \epsilon

where :math:`P_s` is the shear production, :math:`P_b` is the buoyant production, and :math:`\epsilon` is the dissipation. In model coordinates, this evolution equation becomes:

.. math::
    \frac{\partial}{\partial t} \left(\frac{H_z q^2}{mn}\right) &+ \frac{\partial}{\partial \xi} \left(\frac{H_z u q^2}{n}\right) + \frac{\partial}{\partial \eta}\left(\frac{H_z v q^2}{m}\right) + \frac{\partial}{\partial s}\left(\frac{H_z \Omega q^2}{mn}\right) - \frac{\partial}{\partial s}\left(\frac{K_q}{mnH_z}\frac{\partial q^2}{\partial s}\right)\\
    &= \frac{2 H_z}{mn}\left(P_s + P_b + \epsilon\right).

The terms on the right-hand side are:

.. math::
    P_s &= K_v \left[\left(\frac{\partial u}{\partial z}\right)^2 + \left(\frac{\partial v}{\partial z}\right)^2\right]\\
    P_b &= -K_t N^2\\
    \epsilon &= \left(c_mu^0\right)^{3+p/n} k^{3/2+m/n} \psi^{-1/n}.


The parameter :math:`\psi` is used to extablished the turbulence length scale. Its evolution equation is:

.. math::
    \frac{D\psi}{Dt} = \frac{\partial}{\partial z} \left(K_{\psi} \frac{\partial\psi}{\partial z}\right) + \frac{\psi}{k} \left(c_1 P_s + c_3 P_b - c_2 \epsilon F_{\mathrm{wall}}\right).

The coefficients :math:`c_1` and :math:`c_2` are chosen to be consistent with observations of decaying homogeneous, isotropic turbulence. The other parameter :math:`c_3` has different values of stable (:math:`c_3^+`) and unstable (:math:`c_3^-`) stratification. Also,

.. math::
    \psi &= \left(c_{\mu}^0\right)^p k^m l^n\\
    l &= \left(c_{\mu}^0\right)^3 k^{3/2}\epsilon - 1

The indices :math:`p`, :math:`m`, and :math:`n` as well as coefficients are set in the :ref:`inputs file<list-of-parameters-gls>`. The default values correspond to the :math:`k-\epsilon` turbulence model.

The equations for :math:`q` and :math:`\psi` are evolved much like the model tracer equations, including an implicit solve for vertical operations. We use a predictor-corrector scheme in which the predictor step only computes advection. The mixing coefficients are calculated from :math:`q` and :math:`l`:

.. math::
    K_v &= q l S_m + K_{v,\mathrm{background}}\\
    K_t &= q l S_h + K_{t,\mathrm{background}}\\
    K_k &= q l S_m / \sigma_k + K_{k,\mathrm{background}}\\
    K_{\psi} &= q l S_m / \sigma_{\psi} + K_{\psi,\mathrm{background}}

The constants :math:`\sigma_k = K_v / K_k` and :math:`\sigma_{\psi} = K_v / K_{\psi}` are also set in the inputs file. The stability coefficients, :math:`S_m` and :math:`S_h` are calculated using either the Galperin, Canuto-A or Canuto-B schemes.

K-Profile Parameterization (KPP)
--------------------------------

.. warning::

   KPP is experimental. It has been compared with ROMS on a single level only.

``remora.vertical_mixing_type = kpp`` selects the K-profile parameterization of Large,
McWilliams and Doney (1994), as ROMS computes it in ``lmd_vmix.F``, ``lmd_skpp.F`` and
``lmd_bkpp.F``. At each interior w-level, :math:`K_v` and :math:`K_t` (temperature and salinity)
are first the sum of the interior contributions below. The surface and then the bottom boundary
layers replace them near the surface and the bottom, and convection is added last, as in ROMS.
Each contribution except internal wave breaking can be turned off in the
:ref:`inputs file<list-of-parameters-kpp>`. :math:`N^2` is the
squared buoyancy frequency. The constants are fixed, with the values of ROMS ``mod_scalars.F``.
At the bottom and the surface, :math:`K_v` and :math:`K_t` are zero, as in ROMS; the vertical
mixing does not use them there.

**Shear instability** depends on the gradient Richardson number
:math:`Ri = N^2 / (S^2 + 10^{-14})`, where :math:`S^2 = (\partial u/\partial z)^2 +
(\partial v/\partial z)^2`. With :math:`Ri_0 = 0.7` and :math:`\nu_0 = 10^{-3}` m\ :sup:`2`/s,

.. math::
    \nu_{sx} = \left[1 - \min\left(1, \frac{\max(Ri, 0)}{Ri_0}\right)^2\right]^3
               \frac{S^4}{S^4 + 1.6 \times 10^{-9}\,\mathrm{s}^{-4}},
    \qquad K_v, K_t \mathrel{+}= \nu_0 \nu_{sx}.

The last factor scales the mixing with the magnitude of the shear (Polzin, 1996). By default
:math:`S^2` is taken from a conservative parabolic spline reconstruction of :math:`u` and :math:`v`
in each column, with zero shear at the bottom and surface (``remora.kpp_ri_splines``). Otherwise it is a centered difference, and :math:`Ri` can be
smoothed horizontally, by averaging to cell corners and back, and vertically, by a 1-2-1
average.

**Internal wave breaking** (Gargett and Holloway, 1984) adds
:math:`10^{-6}/\sqrt{\max(N^2, 10^{-7})}` to :math:`K_v` and :math:`10^{-7}/\sqrt{\max(N^2,
10^{-7})}` to :math:`K_t`.

**Double diffusion** depends on the density ratio :math:`R_\rho = \alpha \Delta T / (\beta
\Delta S)`, where :math:`\Delta T` and :math:`\Delta S` are the differences across the w-level,
upper minus lower, and :math:`\alpha/\beta` is that of the cell below. Where salt fingers form
(:math:`R_\rho > 1`, :math:`\Delta S > 0`), with :math:`R_0 = 1.9` and :math:`\nu_f = 10^{-3}`
m\ :sup:`2`/s,

.. math::
    \nu_S = \nu_f \left[1 - \left(\frac{\min(R_\rho, R_0) - 1}{R_0 - 1}\right)^2\right]^3,
    \qquad \nu_T = 0.7\,\nu_S.

In diffusive convection (:math:`0 < R_\rho < 1`, :math:`\Delta S < 0`),

.. math::
    \nu_T = 1.5 \times 10^{-6} \times 0.909\,
            \exp\left[4.6 \exp\left(-0.54 \left(R_\rho^{-1} - 1\right)\right)\right],
    \qquad \nu_S = \begin{cases} 0.15\,R_\rho\,\nu_T & R_\rho < 0.5 \\
                                 (1.85\,R_\rho - 0.85)\,\nu_T & R_\rho \ge 0.5 \end{cases}

in m\ :sup:`2`/s. :math:`\nu_T` and :math:`\nu_S` are added to the temperature and salinity
diffusivities.

**Convection** adds, with :math:`N_c^2 = -2 \times 10^{-5}` s\ :sup:`-2` and
:math:`\nu_c = 0.01` m\ :sup:`2`/s,

.. math::
    \nu_c \left[1 - \min\left(1, 1 - \frac{\max(N^2, N_c^2)}{N_c^2}\right)^2\right]^3

to :math:`K_v` and :math:`K_t`: nothing in stable stratification, and :math:`\nu_c` where
:math:`N^2 \le N_c^2`.

Surface boundary layer
~~~~~~~~~~~~~~~~~~~~~~

With ``remora.kpp_surface_layer = true`` (the default), the mixing in a layer below the surface
follows the K-profile of Large et al. (1994). The surface forcing is the friction velocity
:math:`u_*`, from the surface stress averaged to the cell center, and the buoyancy fluxes

.. math::
    B_0 = g\left[\alpha (F_T - F_{sw}) - \beta F_S\right], \qquad B_{sw} = g \alpha F_{sw},

where :math:`F_T` and :math:`F_S` are the kinematic surface temperature and salinity fluxes
(positive into the ocean), :math:`F_{sw}` is the shortwave flux divided by :math:`\rho_0 C_p`,
and :math:`\alpha` and :math:`\beta` are the thermal expansion and saline contraction
coefficients at the surface. :math:`F_{sw}` is zero unless the surface fluxes include the
shortwave (bulk fluxes or coupling). The buoyancy flux at depth :math:`d` is
:math:`B_f(d) = B_0 + B_{sw}\,[1 - f_{sw}(d)]`, where :math:`f_{sw}` is the fraction of the
shortwave that reaches depth :math:`d` for the Jerlov water type ``remora.jerlov_type``.
Positive :math:`B_f` stabilizes the column.

The depth :math:`h` of the layer is the shallowest depth where the bulk Richardson number

.. math::
    Ri_b(d) = \frac{-(g/\rho_0)\,[\rho_r - \rho(d)]\,d}
                   {|\mathbf{u}_r - \mathbf{u}(d)|^2 + V_t^2(d)}

reaches :math:`Ri_c = 0.3`. The reference potential density :math:`\rho_r` and velocity
:math:`\mathbf{u}_r` are the surface values of the reconstruction in the top cell, and
:math:`V_t^2 = C_v \sqrt{-\beta_T}\, d\, w_s \sqrt{|N^2|} / (\sqrt{c_s \epsilon}\, Ri_c\,
\kappa^2)` stands for the unresolved turbulent shear, with :math:`C_v = 1.25`,
:math:`\beta_T = -0.2`, :math:`\epsilon = 0.1` and von Karman constant :math:`\kappa`. The
vertical derivatives of density and velocity come from the same splines or centered differences
as the shear of the interior mixing (``remora.kpp_ri_splines``). :math:`w_s` and :math:`w_m` are
the turbulent velocity scales of Large et al. (1994) for scalars and momentum. Under unstable
forcing they are evaluated no deeper than :math:`\epsilon h`, with :math:`h` from the previous
step (zero on the first step). A refined level created or changed by a regrid keeps :math:`h`
where it already had cells and interpolates it from the coarser level elsewhere. Under stable
forcing (:math:`u_* > 0`, :math:`B_f(h) > 0`), :math:`h` is at most the Ekman depth
:math:`0.7 u_*/|f|` and the Monin-Obukhov depth :math:`u_*^3/(\kappa B_f(h))`. :math:`h` is
limited to the water column. With ``remora.kpp_shapiro = true`` it is then smoothed horizontally
by a 1-2-1 average in y and then in x over wet cells.

In the layer, at fractional depth :math:`\sigma = d/h`,

.. math::
    K_v = d\, w_m(d) \left[1 + \sigma G_m(\sigma)\right], \qquad
    K_t = d\, w_s(d) \left[1 + \sigma G_t(\sigma)\right],

where each cubic shape function :math:`G` matches the value and slope of the interior coefficient
at :math:`h`. If :math:`h` reaches the bottom, the matching uses neutral bottom boundary layer
similarity with the bottom friction velocity instead.

With ``remora.kpp_nonlocal = true`` (the default) and destabilizing forcing at the base of the
layer (:math:`B_f(h) < 0`), the temperature and salinity equations also carry a nonlocal flux
:math:`-K_t \gamma` at each level in the layer, with

.. math::
    \gamma_T = -\frac{C_g\,[F_T - F_{sw} f_{sw}(d)]}{h\, w_s(d)}, \qquad
    \gamma_S = -\frac{C_g F_S}{h\, w_s(d)}, \qquad
    C_g = C_*\, \kappa\, (c_s \kappa \epsilon)^{1/3},

and :math:`C_* = 10`. The nonlocal flux carries the surface flux down into the layer. It is
applied in the explicit predictor of the tracers, as in ROMS, and not to passive tracers.

The depth of the layer is the 2D plotfile variable ``hsbl`` (the height of its base,
negative below the surface). Checkpoints store it, since each step starts from the depth of the
previous one.

Bottom boundary layer
~~~~~~~~~~~~~~~~~~~~~

With ``remora.kpp_bottom_layer = true`` (the default), a layer above the bottom follows the same
K-profile, with the height :math:`d` above the bottom in place of the depth. Its forcing is the
friction velocity :math:`u_*` of the bottom stress and the buoyancy flux
:math:`B_f(d) = B_0 + B_{sw}\,[1 - f_{sw}(z_s - z)]`, where :math:`B_0` is formed from the bottom
temperature and salinity fluxes as above, :math:`B_{sw}` is the surface shortwave buoyancy flux,
and :math:`z_s - z` is the depth below the surface. REMORA's bottom tracer fluxes are zero, so
:math:`B_f` is the buoyancy of the shortwave absorbed above that depth, which destabilizes only
where :math:`\alpha < 0`.

The height :math:`h` of the layer is the lowest height where the bulk Richardson number, with
the bottom values of the reconstruction in the bottom cell as reference, reaches
:math:`Ri_c`, or the whole water column if it never does. It is then at most the Ekman height
:math:`0.7 u_*/|f|`, under any forcing, and is limited to the water column and smoothed with
``remora.kpp_shapiro`` as the surface layer is. In the layer, :math:`K_v` and :math:`K_t` follow
the K-profile of the surface layer, matched to the coefficients at :math:`h`. Where the surface
layer also reaches, each coefficient is the larger of the two layers' values. There is no
nonlocal transport.

The height of the layer is the 2D plotfile variable ``hbbl`` (the height of its top, negative
below the surface). Checkpoints store it, and a regrid carries it over as it does ``hsbl``.

Differences from ROMS
~~~~~~~~~~~~~~~~~~~~~

REMORA fixes three suspected ROMS bugs:

- ROMS gives the nonlocal salinity flux the opposite sign of the temperature flux, so under
  convection it carries the surface salt flux upward. REMORA gives both the sign of Large et al.
  (1994), which carries the flux downward.
- The cubic shape functions must match the slope of the coefficient at the edge of the layer.
  Under stable forcing the velocity scale falls with distance from the boundary, which adds
  :math:`5 \max(B_f(h), 0)\, K / u_*^4` to the slope :math:`\partial G/\partial\sigma` at
  :math:`\sigma = 1`, as in CVMix. ROMS multiplies this term by :math:`\kappa`, and in the
  surface layer subtracts it, so its profiles do not match the slope there. REMORA uses the term
  that matches.
- ROMS filters :math:`h` in place, so a tile can read a neighbour's already filtered values.
  REMORA filters a copy, so the result does not depend on the tiling.

REMORA also differs from ROMS by design:

- ROMS switches the nonlocal flux on or off at each level by the sign of the buoyancy flux at
  that level, so it can jump inside the layer. REMORA switches it for the whole layer by the
  sign of :math:`B_f(h)`.
- In a periodic direction, the horizontal average of :math:`Ri` uses the columns across the
  periodic boundary, where ROMS copies :math:`Ri` from inside the domain at every domain edge.
- ROMS computes :math:`\alpha/\beta` only with the KPP boundary layers or bulk fluxes, so with
  interior mixing alone and no bulk fluxes its double diffusion has no effect. REMORA computes
  :math:`\alpha/\beta` whenever double diffusion is on.

These ROMS details are kept: convection is added after the matching to the interior; the
w-level just above the base of the surface layer keeps its interior value; the first step starts
from a surface layer of zero depth and a bottom layer whose top is at :math:`z = 0`; and the
buoyancy fluxes of the bottom layer use :math:`\alpha` and :math:`\beta` at the surface.

