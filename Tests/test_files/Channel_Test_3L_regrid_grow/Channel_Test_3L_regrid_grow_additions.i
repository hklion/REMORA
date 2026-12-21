remora.max_step = 7
remora.plot_int = 7
remora.n_cell = 20 60 10
# Where the level-2 cells get their previous salinity from shows most in the salinity
remora.plot_vars_3d = salt

# Level 1 stays. Level 2 covers the box "inner", and from the regrid before step 7 the larger
# box "wider" as well.
amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
remora.refinement_indicators = seam inner wider
remora.seam.in_box_hi = 75000. 200000.   0.
remora.inner.max_level = 2
remora.inner.in_box_lo = 20000.  60000. -50.
remora.inner.in_box_hi = 30000. 100000.   0.
remora.wider.max_level = 2
remora.wider.start_time = 2300.
remora.wider.in_box_lo = 20000.  60000. -50.
remora.wider.in_box_hi = 50000. 120000.   0.

amr.regrid_int = 2
amr.max_grid_size = 64
remora.dt_ref_ratio = 1
