# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

ecbuild_info("[nemo]")

if(HAVE_NEMO)
  # Make sure NEMO's precision matches the IFS, unless overridden by specifying
  # NEMO_[SP/DP]_ENABLE_SINGLE_PRECISION

  if( NOT DEFINED OCEAN_PREC )
    if( HAVE_SINGLE_PRECISION )
       set( OCEAN_PREC SP)
    else()
       set( OCEAN_PREC DP)
    endif()
  endif()

  string( TOLOWER "${OCEAN_PREC}" ocean_prec  )

  ecbuild_find_package(nemo_${ocean_prec} REQUIRED)
  set( NEMOVAR_LIBRARIES ${NEMO_${OCEAN_PREC}_LIBRARIES} )
  set( NEMOGCMCOUP_LIBRARIES nemogcmcoup.${OCEAN_PREC} )

  # Finally, if we are using single precision for NEMO, add the
  # PARKIND1_SINGLE_NEMO preprocessor definition to set the ocean working
  # precision within the IFS coupling routines (JPRO)
  if( OCEAN_PREC MATCHES "SP" )
    list(APPEND IFS_DEFINITIONS PARKIND1_SINGLE_NEMO)
  endif()
endif()
