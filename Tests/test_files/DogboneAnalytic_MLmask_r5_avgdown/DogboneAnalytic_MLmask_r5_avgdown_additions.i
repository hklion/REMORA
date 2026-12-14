
# FINE-TO-COARSE VELOCITY AVERAGE AT RATIO 5 WITH LAND UNDER THE STENCIL
# ROMS's fine2coarse averages a coarse face over the wet fine faces within (ratio-1)/2 of its
# centre in both horizontal directions, divided by their number. remora.check_cf_avgdown
# recomputes that after every average-down, for u, v, ubar and vbar, and aborts unless the
# coarse velocity matches it; it measures 6e-16 relative here, against check_cf_tol's 1e-12.
# The patch covers a coast, land included. All four coast edges lie inside coarse cells and
# off the boundaries between stencils, so the rows of fine faces that make up a stencil have
# different numbers of wet faces, for x-faces and y-faces alike: there the stencil mean is
# not the plain mean of the row means. The bump in the free surface, inside the patch, makes
# the velocity nonzero from the start.
remora.check_cf_avgdown = 1
remora.do_substep    = 1
amr.ref_ratio_vect   = 5 5 1
remora.prob.zeta_bump = true
remora.prob.mask_x_lo = 440.
remora.prob.mask_x_hi = 1960.
remora.prob.mask_y_lo = 276.66666666666667
remora.prob.mask_y_hi = 473.33333333333333
remora.coastbox.in_box_lo = 200. 0.
remora.coastbox.in_box_hi = 2200. 750.
remora.coastbox.tag_land = true
