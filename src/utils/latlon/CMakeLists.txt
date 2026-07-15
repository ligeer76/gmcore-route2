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
  latlon_process_mod.F90
  latlon_history_mod.F90
  latlon_initial_mod.F90
  latlon_restart_mod.F90
  latlon_regrid_mod.F90
)
