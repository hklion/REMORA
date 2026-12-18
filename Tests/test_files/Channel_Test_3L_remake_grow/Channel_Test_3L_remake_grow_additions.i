remora.max_step = 10
remora.plot_int = 10
remora.check_int = 5
remora.n_cell = 20 60 10

# A third level inside the second, so that a level that is itself a parent is remade too. The
# regrid before step 7 also extends level 2 to the wall at y = 0, and the new cells there are
# interpolated from level 1, which is remade in the same regrid.
amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
remora.refinement_indicators = seam inner wider
remora.inner.max_level = 2
remora.inner.in_box_lo = 10000.  50000. -50.
remora.inner.in_box_hi = 30000. 100000.   0.
remora.wider.max_level = 2
remora.wider.start_time = 2300.
remora.wider.in_box_lo = 10000.      0. -50.
remora.wider.in_box_hi = 30000. 100000.   0.

# The first regrid after the restart comes at step 6
amr.regrid_int = 2
amr.max_grid_size = 64

# A child takes its boundary flux and free surface from its parent, interpolated in time
remora.do_substep = 1
remora.time_interp_flux = true
