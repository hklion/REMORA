
# REFINED BOXES THAT CUT THROUGH PARENT CELLS
# The patch is 72 x 44 fine cells at ratio 4. Boxes of at most 30 cells split its 44 rows into
# two of 22, which is not a multiple of 4, so both cover half of the same row of parent cells.
remora.max_step      = 1
remora.plot_int      = -1
amr.max_level        = 1
amr.ref_ratio_vect   = 4 4 1
amr.regrid_int       = -1
amr.max_grid_size    = 30
remora.coupling_type = "TwoWay"
remora.refinement_indicators = nest
remora.nest.max_level = 1
remora.nest.in_box_lo = 100000. 100000.
remora.nest.in_box_hi = 215000. 170000.
