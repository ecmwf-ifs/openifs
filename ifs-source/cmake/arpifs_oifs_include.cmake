# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

  # Selectively add back files that are required for OpenIFS-only 
  # but have been removed by arpifs_oifs_exclude.cmake
  list(APPEND arpifs.${PREC}_src
    arpifs/c9xx/val923.F90
    # phys_dmn (the rest of phys_dmn is excluded as per Annex 1 in the Arpege/IFS agreement)
    arpifs/phys_dmn/dprecips_xfu.F90
    arpifs/phys_dmn/suchet.F90
    arpifs/phys_dmn/sudwet.F90
    arpifs/phys_dmn/sudprecips.F90
    arpifs/phys_dmn/sudvisi.F90
    arpifs/phys_dmn/sunrtaer.F90
    arpifs/phys_dmn/suparar.F90
    arpifs/phys_dmn/suphmf.F90
    arpifs/phys_dmn/suphy0.F90
    arpifs/phys_dmn/suphy1.F90
    arpifs/phys_dmn/suphy2.F90
    arpifs/phys_dmn/suphy3.F90
    arpifs/phys_dmn/sutoph.F90
    # include non-hydro module to permit, based on 43r3
    arpifs/module/yomiopnh.F90
    arpifs/module/yomtnh.F90
    # Add in one ukca module that controls nmodes and pwetdiam
    # declaration in tm5
    arpifs/module/ukca_mode_setup.F90
    arpifs/module/ukca_constants.F90
  )

  # NEEDS TO BE IN ARPIFS as it is an include
  # Add the openifs "smart" dummies, which are built in arpifs, rather than
  # dummy to ensure consistent generation of fortran interface blocks, when
  # compared to the full build.
  ecbuild_list_add_pattern(LIST arpifs.${PREC}_src GLOB
    openifs/dummy_oifs_only/*
  )
