
# REFINED BOXES THAT CUT THROUGH PARENT CELLS
# With AMReX's default the 44 fine rows are split after refining, into two boxes of 22. That is
# not a multiple of the ratio, 4, so both cover half of the same row of parent cells.
amr.no_box_split_dir = -1
