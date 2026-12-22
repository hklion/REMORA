
# BAROTROPIC TRANSPORT HANDED BACK TO THE PARENT (remora.cf_avgdown_bar_transport)
# A two-way, subcycled ratio-4 patch over the seamount's flank, with the bathymetry evaluated on
# level 1 and averaged down, so under the patch the parent's h is the mean of the fine h over
# each cell. There a parent face's depth is not the mean depth of the fine faces that tile it.
# remora.check_cf_avgdown, without the stencil, recomputes after every average-down the sum of
# the fine transports through each covered parent face and aborts unless the parent's ubar
# (vbar) times its own face length and depth matches it to check_cf_tol. Reaching the printed
# line, which it prints only once the fine level carries a transport, is the assertion. The
# ratio is even on purpose: the check, unlike the stencil's, needs no odd ratio.
remora.max_step      = 3
remora.plot_int      = 3
remora.check_cf_avgdown = 1
remora.cf_avgdown_stencil = 0
remora.cf_avgdown_bar_transport = 1
amr.regrid_int       = -1
remora.do_substep    = 1
remora.coupling_type = "TwoWay"
remora.refinement_indicators = nest
remora.nest.max_level = 1
remora.nest.in_box_lo = 100000. 100000.
remora.nest.in_box_hi = 215000. 170000.
