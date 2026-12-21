# Advection_3L_fixed_dt with 15 fast steps per step, which give level 2 a barotropic Courant
# number of 2.89 (fast step 6.67 s, dx = dy = 125 m, 150 m deep). Level 2 appears at step 4,
# so it is checked at the start of step 5.
# 10, 20 and 25 fast steps instead stop the run with an invalid operation in level 2's first
# step (rhs_u_pgadv), with three levels at remora.dt_ref_ratio = 1, whether level 2 is made at
# startup or by a regrid; 15 and 40 do not.
remora.ndtfast  = 15
remora.max_step = 5
