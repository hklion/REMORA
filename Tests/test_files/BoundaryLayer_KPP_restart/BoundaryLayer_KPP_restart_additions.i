# Cold air cools the surface, so the surface boundary layer depth of the previous step sets
# the extent of its surface layer, and a restart must carry it.
remora.vertical_mixing_type = kpp
remora.air_temperature = 5.0
remora.check_int = 5
remora.check_file = chk
remora.plot_file = plt
remora.plot_vars_3d = salt temp x_velocity y_velocity z_velocity Akv Akt
remora.plot_vars_2d = hsbl hbbl
