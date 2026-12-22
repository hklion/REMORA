remora.max_step = 8
remora.plot_int = 8
remora.n_cell = 20 60 10
# Ghost values left over from the old patch change the salinity by far more than the old
# patch legitimately does
remora.plot_vars_3d = salt

# Level 1 starts in the box "near" or in the box "far", and the regrid before step 7 moves it
# to "moved". Both old boxes and the new one touch a wall. One coarse cell separates "near"
# from "moved", so the ghost cells of the old patch overlap the new one.
remora.refinement_indicators = near far moved
remora.near.max_level = 1
remora.near.end_time = 2300.
remora.near.in_box_lo = 0.          0. -50.
remora.near.in_box_hi = 45000. 100000.   0.
remora.far.max_level = 1
remora.far.end_time = 2300.
remora.far.in_box_lo = 0.     200000. -50.
remora.far.in_box_hi = 50000. 300000.   0.
remora.moved.max_level = 1
remora.moved.start_time = 2300.
remora.moved.in_box_lo = 50000.      0. -50.
remora.moved.in_box_hi = 75000. 100000.   0.

# Level 0 must not depend on where the patch was
remora.coupling_type = OneWay

amr.regrid_int = 2
amr.max_grid_size = 64
remora.dt_ref_ratio = 1
