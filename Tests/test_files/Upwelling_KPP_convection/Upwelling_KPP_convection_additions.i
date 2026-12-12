# KPP from a statically unstable column at rest: a negative Tcoef makes the warm upper water
# dense. Every interior w-level is then below the convection threshold, so after one step Akv
# and Akt are the internal wave and convective values at every interior level, and zero at
# the bottom and surface. Plotfiles average the two w-levels of each cell. The surface boundary
# layer is off, since the wind would otherwise set the coefficients near the surface.
remora.max_step = 1
remora.plot_int = 1
remora.plot_vars_3d = Akv Akt
remora.Tcoef = -1.7e-3
remora.vertical_mixing_type = kpp
remora.kpp_surface_layer = false
remora.Akv_bak = 0.0
remora.Akt_bak = 0.0
