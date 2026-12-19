# Start from a raised free surface and a temperature front in the west, and refine from there
# into the mouth of the channel. By 200 s water flows through the mouth, so the refined
# level's velocities, free surface and temperature all vary.
remora.prob.zeta_bump     = true
remora.prob.temp_west     = 5.0
remora.coastbox.in_box_lo =  600.   0.
remora.coastbox.in_box_hi = 3800. 750.
remora.max_step      = 100
remora.plot_int      = 100

remora.plotfile_type = netcdf
# Four layers and one tracer keep the stored copy small. The velocities, free surface, surface
# stresses and masks are always written.
remora.n_cell        = 42 15 4
amr.blocking_factor_z = 4
remora.plot_vars_3d  = temp
remora.check_int     = -1
# A name outside .gitignore's plt*, for the gold copy
remora.plot_file     = dogbone_ml
