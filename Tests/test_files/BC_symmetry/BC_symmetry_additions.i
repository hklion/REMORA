# A tracer bump centred in still water diffuses between symmetry boundaries. The bump is
# symmetric about both midlines, so the cells beyond each side hold the values they would hold
# if the side were periodic, as in BC_symmetry_periodic.i.
remora.prob.u_0   = 0.0
remora.prob.v_0   = 0.0

remora.horizontal_mixing_type = constant
remora.tnu2_scalar            = 100.0

remora.is_periodic = 0 0 0
remora.bc.xlo.type = "Symmetry"
remora.bc.xhi.type = "Symmetry"
remora.bc.ylo.type = "Symmetry"
remora.bc.yhi.type = "Symmetry"
