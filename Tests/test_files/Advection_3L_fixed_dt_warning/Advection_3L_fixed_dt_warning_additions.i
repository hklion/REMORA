# The lockstep deck with 10 fast steps per step, which give level 2 a barotropic Courant
# number of 4.34 (fast step 10 s, dx = dy = 125 m, 150 m deep). Level 2 appears at step 4,
# so it is checked at the start of step 5, before the barotropic mode has grown enough to
# fail (step 8).
remora.ndtfast  = 10
remora.max_step = 5
