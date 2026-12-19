remora.max_step = 10
remora.plot_int = 10
remora.check_int = 5
remora.n_cell = 20 60 10

# A third level inside the second, so that a level that is itself a parent is remade too
amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
remora.refinement_indicators = seam inner
remora.inner.max_level = 2
remora.inner.in_box_lo = 10000.  50000. -50.
remora.inner.in_box_hi = 30000. 100000.   0.

# The first regrid after the restart comes at step 6
amr.regrid_int = 2
amr.max_grid_size = 64

# A child takes its boundary flux from its parent's step average plus its trend in time, which
# the parent's stored flux from its previous step sets
remora.do_substep = 1
remora.cf_flux_trend = 1
