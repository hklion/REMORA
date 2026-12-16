# A uniform current over a flat bottom, turned by the Coriolis force and the wind. Every column
# is the same, so the vertical velocity is zero unless the refined patch disturbs the flow.
remora.prob_name = ParticleAdvectionFlat
remora.prob.uRef = 0.0
remora.prob.u_0 = 1.0
remora.n_cell = 20 40 16
remora.fixed_dt = 150.0
# The last step is cut to 20 s, so that the steps the trend is taken between differ in length
remora.max_step = 21
remora.stop_time = 3020.0
remora.plot_int = 21

amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.blocking_factor = 1
amr.n_error_buf = 0
amr.regrid_int = -1
remora.coupling_type = "TwoWay"
remora.refinement_indicators = box
remora.box.max_level = 1
remora.box.in_box_lo = 10000. 20000. -150.
remora.box.in_box_hi = 30000. 60000. 0.

remora.do_substep = 1
remora.cf_flux_trend = 1
