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
  hybrid_coord_ecmwf_mod.F90
  hybrid_coord_mod.F90
  hybrid_coord_ncep_mod.F90
  hybrid_coord_test_mod.F90
  mars_vert_coord_mod.F90
  sigma_coord_mod.F90
  smooth_coord_mod.F90
  vert_coord_levels_mod.F90
  vert_coord_mod.F90
)
