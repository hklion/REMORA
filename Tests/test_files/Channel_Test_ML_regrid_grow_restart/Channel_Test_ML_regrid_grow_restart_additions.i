remora.max_step = 8
remora.plot_int = 8
remora.check_int = 6
remora.n_cell = 20 60 10

# The regrid before step 7, the first thing a restart from step 6 does, enlarges level 1
remora.refinement_indicators = seam wider
remora.wider.max_level = 1
remora.wider.start_time = 2300.
remora.wider.in_box_lo = 0.          0. -50.
remora.wider.in_box_hi = 75000. 200000.   0.

amr.regrid_int = 2
amr.max_grid_size = 64
remora.do_substep = 1
