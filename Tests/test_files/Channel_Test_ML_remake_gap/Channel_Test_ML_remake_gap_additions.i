remora.max_step = 10
remora.plot_int = 10
remora.check_int = 5
remora.n_cell = 20 60 10

# The patch stops one coarse cell short of its own periodic image, so the coarse-fine ghost
# cells at its two x ends are periodic images of each other
remora.seam.in_box_hi = 95000. 150000. 0.

# The first regrid after the restart comes at step 6
amr.regrid_int = 2
amr.max_grid_size = 64
remora.dt_ref_ratio = 1
