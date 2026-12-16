# A column at rest with uniform salinity 35, under cold, dry air: cooling drives convection and
# evaporation adds salt at the surface. The KPP nonlocal transport must carry that salt down, so
# salinity never falls below 35. With the sign it has in ROMS it carries salt up, and the bottom
# of the surface layer loses salt.
remora.prob_name = ParticleAdvectionFlat
remora.prob.uRef = 0.0
remora.use_coriolis = false
remora.n_cell = 8 8 40
remora.max_step = 4
remora.plot_int = 4
remora.plot_vars_3d = salt temp

# Thin cells at the surface and weak stratification, so that the surface layer spans several cells
remora.theta_s = 7.0
remora.theta_b = 0.1
remora.tcline = 10.0
remora.Tcoef = 1.0e-5
remora.vertical_mixing_type = kpp
remora.bulk_fluxes = true
remora.air_temperature = -20.0
remora.air_humidity = 0.776
remora.air_pressure = 1013.48
