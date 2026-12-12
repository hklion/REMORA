# The domain starts 50 km from the coast at x = 0, on a uniform grid. The bathymetry is
# h(x) = 14 + 25 (1 - exp(-pi x / 1e5)) - 8 exp(-((x + 500) / 15000)^2) at x = x_rho, so the
# initial volume, dx dy ny sum_i h(50000 + (i + 1/2) dx) with zeta = 0, is 18708829785.35 m^3
# only if x_rho starts at prob_lo; from 0 it would be 15182403564.37 m^3.
max_step = 0
remora.plot_int = -1
remora.v = 1
remora.sum_precision = 12

remora.grid_scale_type = "constant"
geometry.prob_lo = 50000.  0.    -47.5
geometry.prob_hi = 150000. 5000.  0.
