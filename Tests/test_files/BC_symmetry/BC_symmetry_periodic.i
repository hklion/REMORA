# BC_symmetry with periodic sides
FILE = BC_symmetry.i

remora.is_periodic = 1 1 0
remora.bc.xlo.type = "Periodic"
remora.bc.xhi.type = "Periodic"
remora.bc.ylo.type = "Periodic"
remora.bc.yhi.type = "Periodic"

remora.plot_file = plt_periodic
