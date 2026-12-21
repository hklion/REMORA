
# A uniform current over a flat bottom, turned by the Coriolis force. Every column is the same,
# so the vertical velocity is zero unless the refined level disturbs the flow. The level is
# made at the start of level 0's second step, so the two levels' step counts differ in parity.
remora.prob_name = ParticleAdvectionFlat
remora.prob.uRef = 0.0
remora.prob.u_0 = 1.0
remora.n_cell = 20 40 16
remora.fixed_dt = 150.0
remora.max_step = 6
remora.plot_int = 6

amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.blocking_factor = 1
amr.n_error_buf = 0
amr.regrid_int = 1
remora.do_substep = 0
remora.refinement_indicators = box
remora.box.max_level = 1
remora.box.in_box_lo = 10000. 20000. -150.
remora.box.in_box_hi = 30000. 60000. 0.
remora.box.start_time = 150.
