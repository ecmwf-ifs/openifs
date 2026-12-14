# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

ecbuild_info("[arpifs]")

if( NOT HAVE_MGRIDS )
  list( APPEND arpifs_exclude arpifs/mgrids/* )
endif()


# Meteo-France routines, needed here but excluded by OpenIFS
list( APPEND arpifs_mf_srcs
  aladin/nudging/nudglhprecip.F90
  aladin/adiab/espiau.F90
  aladin/adiab/espchornew.F90
  aladin/adiab/espfiltnew.F90
  aladin/c9xx/einter1.F90
  aladin/var/echgiau.F90
  aladin/var/ereadiau.F90
  aladin/var/efill_isotropic.F90
  coupling/external/spnud/espsc2r.F90
  coupling/external/spnud/espcplnew.F90 )

# Fall-out from phyex, needed here but excluded by OpenIFS
list( APPEND arpifs_phyex_srcs
  mpa/budgets/moddb_intbudget.F90
  mpa/chem/module/modi_ch_convect_linox.F90
  mpa/chem/module/modd_ch_m9.F90
  mpa/chem/module/modd_ch_aerosol.F90
  mpa/chem/module/modd_ch_const.F90
  mpa/chem/module/modd_salt.F90
  mpa/chem/module/modd_dust.F90
  mpa/chem/module/modd_csts_salt.F90
  mpa/chem/module/modd_csts_dust.F90
  mpa/chem/module/mode_salt_psd.F90
  mpa/chem/module/mode_dust_psd.F90
  mpa/chem/module/mode_aero_psd.F90
  mpa/conv/module/modi_shallow_convection_part1.F90
  mpa/conv/module/modi_shallow_convection_part2.F90
  mpa/conv/module/modi_shallow_convection_part2_select.F90
  mpa/chem/internals/ch_convect_scavenging.F90
  mpa/conv/externals/shallow_convection_part1.F90
  mpa/conv/externals/shallow_convection_part2.F90
  mpa/conv/externals/shallow_convection_part2_select.F90
  mpa/aux/aroini_conf.F90
  mse/dummy/fmlook_ll.F90
  mpa/micro/externals/aro_ccn.F90
  mpa/micro/externals/aro_aerosol.F90
  mpa/micro/externals/aroini_aerosols.F90
  mpa/chem/module/modd_nrt_aerosols.F90
  mpa/chem/module/modd_aerosol_prop.F90
  mpa/chem/module/modi_aerosol_process.F90
  mpa/chem/module/modi_aermr_nc.F90
  mpa/chem/internals/aerosol_process.F90
  mpa/chem/internals/aermr_nc.F90
  mpa/chem/internals/ini_aerosols_cams.F90 )


ecbuild_list_add_pattern(LIST arpifs.${PREC}_src GLOB

    arpifs/*
    ${arpifs_phyex_glob}

    # FIXME: circular dependency between arpifs & algor
    algor/external/minim/*
    algor/internal/minim/dbfgsl.F90
    algor/internal/minim/dd.F90
    algor/internal/minim/ddr.F90
    algor/internal/minim/dds.F90
    algor/internal/minim/ddsr.F90
    algor/internal/minim/dpseuclid.F90
    algor/internal/minim/dysave.F90
    algor/internal/minim/euclid.F90
    algor/internal/minim/m1qn3a.F90
    algor/internal/minim/m1qn3ar.F90
    algor/internal/minim/mlis0.F90
    algor/internal/minim/mlis0r.F90
    algor/internal/minim/n1cga.F90

    # FIXME[IFS-DDD]: circular dependency between arpifs & satrad
    ${satrad_ifs_srcs}

    # Circular dependency sources from wam. Defined in wam.cmake
    ${wam_ifs_srcs}

    # Meteo-France routines, which could also be handled as dummies
    ${arpifs_mf_srcs}

    # Fall-out from phyex
    ${arpifs_phyex_optional_srcs}
)

# Static arpifs source exclude list removed for OpenIFS minimisation.

# Selectively add back files that are required for forecast-only or
# OpenIFS-only but have been removed in the folder exclusions above

include(arpifs_fc_include)

list(APPEND arpifs_public_libs fc_only_intfb)

# Some #include dependencies need to be satisfied,
# even though the actual satrad routine is replaced with a dummy.
list(APPEND arpifs_private_includes  openifs/emos)


include(arpifs_oifs_include)

# Needs to be a public libn so that master can access openifs_intfb 
# which permits the dummies inclusion in master.F90
list(APPEND arpifs_public_libs openifs_intfb)



# Intel 18.* has problems compiling arpifs/oops/fields_io_mod, which is only used by OOPS.
# OOPS not being tested with Intel 18, we exclude the file for this compiler major version
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  if( CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 19)
    ecbuild_list_exclude_pattern(LIST ifs.${PREC}_src REGEX
      arpifs/oops/fields_io_mod*
      arpifs/control/cprep4.F90
    )
  endif()
endif()

if( FORECAST_ONLY )
# Static arpifs source exclude list removed for OpenIFS minimisation.
endif()

ecbuild_add_option(FEATURE SPLIT_LIBARPIFS
                   DESCRIPTION "Split libarpifs into multiple libraries for compile-time memory management"
                   DEFAULT ON
                   CONDITION CMAKE_Fortran_COMPILER_ID MATCHES "GNU" AND
                             CMAKE_GENERATOR STREQUAL "Ninja" AND
                             CMAKE_VERSION VERSION_GREATER_EQUAL "3.24")

if( HAVE_SPLIT_LIBARPIFS )
  include(split_libarpifs_macros)

  # Split out memory-hungry sources for building as separate libraries:
  split_libarpifs_configure_sources()
else()
  set(arpifs.${PREC}_lib arpifs.${PREC})
endif()

ecbuild_add_library(
  TARGET  ${arpifs.${PREC}_lib}
  SOURCES ${arpifs.${PREC}_src}

  DEFINITIONS ${IFS_DEFINITIONS}

  PUBLIC_INCLUDES
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/arpifs/common>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/arpifs/function>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/mse/interface>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/mse/externals>
    
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/mpa/micro/interface>
    
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/mpa/chem/interface>
    
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/mpa/budgets>

  PRIVATE_INCLUDES
    arpifs/namelist
    arpifs/ald_inc/namelist
    arpifs/ald_inc/function
    
    ${arpifs_phyex_private_includes}
    
    ifsaux/lfifa/src/fa/includes
    coupling/interface
    ${arpifs_private_includes}

  PUBLIC_LIBS arpifs_intfb surf.${PREC} trans.${PREC} etrans.${PREC} ecrad::ecrad.${prec}
    ${arpifs_public_libs}
    algor.${PREC} ${ECWAM_LIBRARIES} cmflood.${PREC} ${IFSAUX_LIBRARIES} fckit
    field_api_${prec}
    ${ECCODES_LIBRARIES} ${ATLAS_LIBRARIES}
    ${MULTIO_LIBRARIES} ${FDB_LIBRARIES}
    ${NEMOVAR_LIBRARIES}
    NetCDF::NetCDF_Fortran
    ecflow_lightf

  PRIVATE_LIBS
    field_api_${prec}
    ${arpifs_private_libs}
    ${LAPACK_LIBRARIES}
)

# Test to avoid the ARM64 vector expf SIGFPE in single-precision SUSRTAB.
# tested in OpenIFS
if( PREC STREQUAL "SP"
    AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
    AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64)$"
    AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU"
    AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL "14"
    AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "15" )
  set_property(SOURCE arpifs/phys_radi/susrtab.F90
    APPEND PROPERTY COMPILE_OPTIONS -fno-tree-loop-vectorize)
endif()

if( HAVE_MGRIDS )
  target_link_libraries( ${arpifs.${PREC}_lib} PUBLIC dwarf_mpdata.${PREC} dwarf_sladv.${PREC} )
endif()

set(arpifs_fypp_oifs_args -D WITH_OIFS)

fckit_target_preprocess_fypp( ${arpifs.${PREC}_lib}
  FYPP_ARGS -m os -m field_config -M ${CMAKE_CURRENT_SOURCE_DIR}/arpifs/scripts ${arpifs_fypp_oifs_args}
  DEPENDS
    ${CMAKE_CURRENT_SOURCE_DIR}/arpifs/module/field_config.yaml
    ${CMAKE_CURRENT_SOURCE_DIR}/arpifs/module/surface_fields_config.yaml
)

if(CMAKE_Fortran_COMPILER_ID MATCHES "Cray" AND CMAKE_GENERATOR STREQUAL "Ninja")
  add_custom_command(TARGET ${arpifs.${PREC}_lib} PRE_LINK
    COMMAND ${CMAKE_COMMAND} -D filename="${CMAKE_BINARY_DIR}/CMakeFiles/arpifs.${PREC}.rsp"
      -P ${PROJECT_SOURCE_DIR}/cmake/patch_arpifs_rsp.cmake
    COMMENT "Patching CMakeFiles/arpifs.${PREC}.rsp")
endif()

if( HAVE_SPLIT_LIBARPIFS )
  # Some files require excessive memory to compile with GNU; build the worst-
  # affected files in separate libraries and reduce parallelism on all.

  # Compile moderately memory-hungry files in a separate library (pool size 2).
  ecbuild_add_library(
    TARGET arpifs_large_mem.${PREC}
    SOURCES ${arpifs_${PREC}_large_mem}
    DEFINITIONS ${IFS_DEFINITIONS}
    PRIVATE_LIBS arpifs_intfb ${IFSAUX_LIBRARIES} ${arpifs.${PREC}_lib}
  )

  # Compile the most memory-intensive files in another library (pool size 1).
  # This source list may be empty, which skips this target.
  if(arpifs_${PREC}_largest_mem)
    ecbuild_add_library(
      TARGET arpifs_largest_mem.${PREC}
      SOURCES ${arpifs_${PREC}_largest_mem}
      DEFINITIONS ${IFS_DEFINITIONS}
      PRIVATE_LIBS arpifs_intfb ${IFSAUX_LIBRARIES} ${arpifs.${PREC}_lib}
    )
  endif()

  # Set up job pools, build ordering and cross-precision dependencies:
  split_libarpifs_configure_pools()

  # All dependencies see 'arpifs.${PREC}' regardless of what was built here:
  ecbuild_add_library(TARGET arpifs.${PREC} TYPE INTERFACE)

  # Link the split libraries into the arpifs.${PREC} INTERFACE library:
  split_libarpifs_link()
endif()  # HAVE_SPLIT_LIBARPIFS

ecbuild_add_executable( TARGET ifsMASTER.${PREC}
  DEFINITIONS ${IFS_DEFINITIONS}
  SOURCES arpifs/programs/master.F90
  INCLUDES ${FCKIT_INCLUDE_DIRS}
  LIBS arpifs.${PREC} ${BLACKLIST_LIBRARIES}
  LINKER_LANGUAGE Fortran
  CONDITION HAVE_MPI
 )

