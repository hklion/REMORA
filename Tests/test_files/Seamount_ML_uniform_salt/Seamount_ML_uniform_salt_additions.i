
# UNIFORM SALINITY UNDER TWO-WAY SUBCYCLED REFINEMENT
# Salinity starts uniform at S0 and does not enter the equation of state (Scoef = 0), so it
# must stay uniform. The patch's north edge crosses the seamount's flank, where the layers of
# the two levels lie at different depths, so each layer's advective flux through the interface
# differs between the levels even where the depth-integrated transports agree. Refluxing
# spreads the coarse correction over the column, as ROMS's correct_tracer does, and the
# salinity stays within 2e-7 of S0 over these 10 steps; applied layer by layer, the correction
# moves it by 2e-4 next to the patch.
remora.plot_int      = 10
amr.max_level        = 1
amr.ref_ratio_vect   = 3 3 1
amr.regrid_int       = -1
remora.do_substep    = 1
remora.coupling_type = "TwoWay"
remora.refinement_indicators = nest
remora.nest.max_level = 1
remora.nest.in_box_lo = 100000. 100000.
remora.nest.in_box_hi = 215000. 170000.
