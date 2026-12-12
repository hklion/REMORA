
# FINE-TO-COARSE VELOCITY AVERAGE AT REFINEMENT RATIO 5
# ROMS's fine2coarse averages a coarse face over the fine faces within (ratio-1)/2 of its
# centre in both horizontal directions: 25 at ratio 5. remora.check_cf_avgdown recomputes that
# mean after every average-down and aborts unless the coarse velocity matches it. A half-width
# of 1 in the normal direction, right only at ratio 3, differs here by 2.6e-4 m/s after the
# first step, more than the largest value of the mean itself. Over three days on the same
# nest it let the jet along the patch edge reach 3.4 times ROMS's speed. The patch's
# north edge crosses the seamount's flank, so the fine velocity under it is not uniform after
# the first step.
remora.max_step      = 3
remora.plot_int      = 3
remora.check_cf_avgdown = 1
amr.max_level        = 1
amr.ref_ratio_vect   = 5 5 1
amr.regrid_int       = -1
remora.do_substep    = 1
remora.coupling_type = "TwoWay"
remora.refinement_indicators = nest
remora.nest.max_level = 1
remora.nest.in_box_lo = 100000. 100000.
remora.nest.in_box_hi = 215000. 170000.
