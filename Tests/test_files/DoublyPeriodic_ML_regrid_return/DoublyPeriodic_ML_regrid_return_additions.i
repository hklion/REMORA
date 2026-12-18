
# A uniform current over a flat bottom, turned by the Coriolis force. Every column is the same,
# so the vertical velocity is zero unless the refined level disturbs the flow. The level is
# removed after its fourth step and made again two steps later, so its step count and its
# parent's are both even again when it returns.
remora.prob_name = ParticleAdvectionFlat
remora.prob.uRef = 0.0
remora.prob.u_0 = 1.0
remora.n_cell = 20 40 16
remora.fixed_dt = 150.0
remora.max_step = 10
remora.plot_int = 10

amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.blocking_factor = 1
amr.n_error_buf = 0
amr.regrid_int = 1
remora.do_substep = 0
remora.refinement_indicators = before after
remora.before.max_level = 1
remora.before.in_box_lo = 10000. 20000. -150.
remora.before.in_box_hi = 30000. 60000. 0.
remora.before.end_time = 450.
remora.after.max_level = 1
remora.after.in_box_lo = 10000. 20000. -150.
remora.after.in_box_hi = 30000. 60000. 0.
remora.after.start_time = 900.
