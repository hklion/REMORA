# A 10 m column with 16 levels under a 0.1 N/m2 wind in y, which DoublyPeriodic ramps up over its
# first 2 days. Every column is the same, with no Coriolis and the analytic Akv (about 1e-2 m2/s),
# so the column settles to a steady state where the bottom stress balances the wind. Linear drag
# rdrag = 1e-2 m/s at 1200 s steps: dt*rdrag/Hz = 19 in the bottom layer, where explicit drag grows
# without bound, and dt*rdrag/H = 1.2 for the depth mean, which the 2D step still drags explicitly.
remora.prob_lo     =    0.    0.  -10.
remora.prob_hi     = 8000. 8000.    0.
remora.n_cell      =    8     8    16
remora.use_coriolis = false
remora.prob.uRef   = 0.0
remora.rdrag       = 1.0e-2
remora.implicit_bdrag = true
remora.fixed_dt    = 1200.0
remora.stop_time   = 1.0e9
remora.max_step    = 288
remora.plot_int    = 288
remora.plot_vars_3d = x_velocity y_velocity
