# Periodic in x, with a refined patch on the periodic edge. Along x the grid file's x_psi and
# lon_psi rise from the west edge to the east one, so the two edge nodes differ by a domain
# width. With amr.max_grid_size_y = 8, level 0 has two boxes whose shared face meets the
# periodic edge inside the patch, and the patch's corner coordinates are interpolated from the
# level-0 ghost cells there. They must be the same as with level 0 split along x only.
remora.is_periodic = 1 0 0
remora.bc.xlo.type = "periodic"
remora.bc.xhi.type = "periodic"

remora.max_step      = 0
remora.plot_int      = 1
remora.plotfile_type = netcdf
remora.plot_vars_3d  = temp
# A name outside .gitignore's plt*
remora.plot_file     = idmini_seam

amr.max_level        = 1
amr.ref_ratio_vect   = 2 2 1
amr.blocking_factor  = 2
amr.n_error_buf      = 0
remora.refinement_indicators = seam
remora.seam.max_level = 1
remora.seam.in_box_lo_indices_crse = 0  4
remora.seam.in_box_hi_indices_crse = 3 11
