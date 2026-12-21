# Upwelling_GLS with 100 levels stretched toward the surface and the bottom, at 600 s steps, for
# one day. The channel is uniform along x, so 8 cells in x give the same answer as the 41 of the
# base case. Without sub-steps GLS overshoots from about step 60: at the end, tke peaks at
# 0.017 m2/s2 and the strongest along-channel flow is -0.445 m/s. A run at 150 s steps without
# sub-steps gives 6.1e-4 m2/s2 and -0.293 m/s; with 60 s sub-steps this run gives 2.1e-3 m2/s2
# and -0.287 m/s.
remora.n_cell   =    8    80   100
remora.prob_hi  = 8000. 80000.   0.
remora.theta_s  = 6.0
remora.theta_b  = 6.0
remora.fixed_dt = 600.0
remora.max_step = 144
remora.plot_int = 144
remora.plot_vars_3d = salt temp x_velocity y_velocity tke gls
remora.gls_max_dt = 60.0
