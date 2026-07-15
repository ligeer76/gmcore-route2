# ==============================================================================
# This file is part of GMCORE since 2019.
#
# GMCORE is a dynamical core for atmospheric model.
#
# GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY. You may contact authors for helping or cooperation.
# ==============================================================================

cmake_policy(SET CMP0076 NEW)

target_sources(gmcore PRIVATE
  latlon_block_mod.F90
  adv/adv_batch_mod.F90
  adv/adv_mod.F90
  adv/ffsl_mod.F90
  adv/limiter_mod.F90
  adv/ppm_mod.F90
  adv/tvd_mod.F90
  adv/upwind_mod.F90
  adv/weno_mod.F90
  damp/damp_mod.F90
  damp/div_damp_mod.F90
  damp/vor_damp_mod.F90
  damp/laplace_damp_mod.F90
  damp/smag_damp_mod.F90
  dynamics_types_mod.F90
  filter_mod.F90
  filter_types_mod.F90
  gmcore_mod.F90
  interp_mod.F90
  operators_mod.F90
  nh_mod.F90
  pgf/pgf_lin97_mod.F90
  pgf/pgf_ptb_mod.F90
  pgf/pgf_mod.F90
  pgf/pgf_swm_mod.F90
  time_schemes_mod.F90
  tracer_mod.F90
  tracer_types_mod.F90
  vert_coord/hybrid_coord_ecmwf_mod.F90
  vert_coord/hybrid_coord_mod.F90
  vert_coord/hybrid_coord_ncep_mod.F90
  vert_coord/hybrid_coord_test_mod.F90
  vert_coord/mars_vert_coord_mod.F90
  vert_coord/sigma_coord_mod.F90
  vert_coord/smooth_coord_mod.F90
  vert_coord/vert_coord_mod.F90
)
