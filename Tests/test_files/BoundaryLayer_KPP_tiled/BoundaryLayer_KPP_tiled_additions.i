remora.vertical_mixing_type = kpp
# The surface boundary layer replaces the interior coefficients where the shear mixes, so it
# is off to show the interior mixing.
remora.kpp_surface_layer = false
remora.kpp_ri_splines = false
remora.kpp_ri_horavg = true
remora.kpp_ri_veravg = true
remora.plot_vars_3d = salt temp x_velocity y_velocity z_velocity Akv Akt
