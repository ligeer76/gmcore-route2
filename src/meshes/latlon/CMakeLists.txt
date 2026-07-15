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
  latlon_mesh_mod.F90
  latlon_halo_mod.F90
  latlon_field_types_mod.F90
  latlon_operators_mod.F90
  latlon_parallel_types_mod.F90
  latlon_parallel_zonal_mod.F90
  latlon_parallel_global_mod.F90
  latlon_parallel_mod.F90
  latlon_decomp_mod.F90
  latlon_interp_mod.F90
)
