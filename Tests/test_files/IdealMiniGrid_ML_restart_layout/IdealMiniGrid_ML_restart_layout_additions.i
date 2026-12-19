remora.max_step = 10
remora.plot_int = 10
remora.check_int = 5

# A static refined patch on the west boundary, regridded every two steps. The Flather
# conditions on ubar and vbar read the bathymetry and free surface on the patch.
amr.max_level      = 1
amr.ref_ratio_vect = 2 2 1
remora.refinement_indicators = box1
remora.box1.max_level = 1
remora.box1.in_box_lo_indices_crse = 0 4
remora.box1.in_box_hi_indices_crse = 3 11
amr.regrid_int = 2
amr.max_grid_size = 16
