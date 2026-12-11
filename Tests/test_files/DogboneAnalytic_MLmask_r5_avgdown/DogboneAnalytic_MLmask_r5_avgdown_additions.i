
# FINE-TO-COARSE VELOCITY AVERAGE AT RATIO 5 WITH LAND UNDER THE STENCIL
# ROMS's fine2coarse averages a coarse face over the wet fine faces within (ratio-1)/2 of its
# centre in both horizontal directions, divided by their number. remora.check_cf_avgdown
# recomputes that after every average-down, for u, v, ubar and vbar, and aborts unless the
# coarse velocity matches it. The patch covers the coast, land included; the coast's y edge
# (mask_y_lo) lies inside a coarse cell, so the stencils along it and at the x ends of the
# channel are part land. A mean of the normal-direction row means, each over its own wet
# faces, is not the stencil mean there: it differs by 4e-3 relative after the first step.
# The bump in the free surface, inside the patch, makes the velocity nonzero from the start.
remora.check_cf_avgdown = 1
remora.do_substep    = 1
amr.ref_ratio_vect   = 5 5 1
remora.prob.zeta_bump = true
remora.prob.mask_x_lo = 400.
remora.prob.mask_x_hi = 2000.
remora.coastbox.in_box_lo = 200. 0.
remora.coastbox.in_box_hi = 2200. 750.
remora.coastbox.tag_land = true
