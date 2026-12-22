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

# No refluxing, as under the lockstep driver this test was written for. With refluxing, the
# answer here depends on the box layout in the last bit since AMReX #6360 gave the coarse-fine
# ghost faces across the periodic edge a slope; Channel_Test_3L_remake_subcycle and
# Channel_Test_3L_remake_trend check a remake with refluxing
remora.do_reflux = 0
