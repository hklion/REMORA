# Every column is the same: a flat bottom, no flow and uniform surface cooling. The refined
# columns must stay equal to the coarse ones when a refined level appears (before step 4) and
# grows (before step 6); any difference would drive a flow. The levels share one time step,
# since the mixed layer depends on it.
remora.prob_name = ParticleAdvectionFlat
remora.prob.uRef = 0.0
remora.use_coriolis = false
remora.n_cell = 20 40 40
remora.max_step = 8
remora.plot_int = 8
remora.dt_ref_ratio = 1

# Thin cells at the surface and weak stratification, so that the surface layer spans several
# cells. Under cooling its depth depends on the depth of the previous step.
remora.theta_s = 7.0
remora.theta_b = 0.1
remora.tcline = 10.0
remora.Tcoef = 1.0e-5
remora.vertical_mixing_type = kpp
remora.bulk_fluxes = true
remora.air_temperature = -20.0
remora.air_humidity = 0.776
remora.air_pressure = 1013.48

amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.regrid_int = 1
amr.blocking_factor = 1
amr.n_error_buf = 0
remora.coupling_type = "TwoWay"
remora.refinement_indicators = small large
remora.small.max_level = 1
remora.small.in_box_lo = 10000. 20000. -150.
remora.small.in_box_hi = 20000. 40000. 0.
remora.small.start_time = 900
remora.large.max_level = 1
remora.large.in_box_lo = 10000. 20000. -150.
remora.large.in_box_hi = 30000. 60000. 0.
remora.large.start_time = 1500
