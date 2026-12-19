remora.max_step = 8
remora.plot_int = 8
remora.n_cell = 20 60 10

# Levels 1 and 2 are there for a while early in the run, are removed, and are made again by
# the regrid before step 7 on the same boxes ("again" is "seam", and "inner_again" is "inner")
amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
remora.refinement_indicators = seam inner again inner_again
remora.seam.end_time = 700.
remora.inner.max_level = 2
remora.inner.end_time = 700.
remora.inner.in_box_lo = 10000.  50000. -50.
remora.inner.in_box_hi = 30000. 100000.   0.
remora.again.max_level = 1
remora.again.start_time = 2300.
remora.again.in_box_lo = 0.          0. -50.
remora.again.in_box_hi = 50000. 150000.   0.
remora.inner_again.max_level = 2
remora.inner_again.start_time = 2300.
remora.inner_again.in_box_lo = 10000.  50000. -50.
remora.inner_again.in_box_hi = 30000. 100000.   0.

# A coarser level must not depend on when it had a finer one
remora.coupling_type = OneWay

amr.regrid_int = 2
amr.max_grid_size = 64

# A child takes its boundary flux and free surface from its parent, interpolated in time
remora.do_substep = 1
remora.time_interp_flux = true
