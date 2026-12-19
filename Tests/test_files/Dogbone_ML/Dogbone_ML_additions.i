# Dogbone with a level refined by 3 where the flow is fast, as in DogboneAnalytic/inputs_ml
remora.prob_lo = 0. 0. -10.
remora.prob_hi = 8400. 750. 0.
amr.max_level = 1
amr.ref_ratio_vect = 3 3 1
remora.coupling_type = "TwoWay"
remora.refinement_indicators = velup veldown
remora.velup.field_name = x_velocity
remora.velup.max_level = 1
remora.velup.value_greater = 0.05
remora.veldown.field_name = x_velocity
remora.veldown.max_level = 1
remora.veldown.value_less = -0.05
