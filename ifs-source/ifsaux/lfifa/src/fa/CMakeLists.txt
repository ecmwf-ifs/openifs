# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction
# 
# (C) Copyright 1989- Meteo-France.
# 

# Sources
file(
  GLOB 
  fa_fortran_src
  api/*.F90
  module/*.F90
  grib_mf/*.F90
  util/*.F90
  fi_libc/*.F*
  lfa/*.F90
  )

file(GLOB fa_c_src
          util/*.c
          api/*.*c
          grib_mf/*.c
          fi_libc/*.c
               )
file(GLOB py_interface_src
    ${CMAKE_SOURCE_DIR}/src/py_interface/bitbuff.c
    ${CMAKE_SOURCE_DIR}/src/py_interface/ieee_is_nan.c
    ${CMAKE_SOURCE_DIR}/src/py_interface/nearestpow2.c
    ${CMAKE_SOURCE_DIR}/src/py_interface/compress.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/decompress.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/invertcol.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/LFI4py.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/modd_comppar.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/mode_searchgrp.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/LFA4py.F90
    ${CMAKE_SOURCE_DIR}/src/py_interface/FA4py.F90
)

if(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
    file(GLOB py_interface_src
        ${py_interface_src}
        ${CMAKE_SOURCE_DIR}/src/py_interface/init_gfortran.c
    )
endif()

# Library
foreach(PRECISION  ${precision_list})

find_library(PARKIND NAMES parkind_${PRECISION}  HINTS ${fiat_LIB_DIR})

ecbuild_add_library( TARGET     fa_${PRECISION}
                     LINKER_LANGUAGE 
                                Fortran 
                     SOURCES 
                                ${lfi_fortran_src} 
                                ${lfi_c_src}
                                ${lfa_src}
                                ${fa_fortran_src}
                                ${fa_c_src}  
                                ${py_interface_src}
                     PUBLIC_LIBS 
                                ${GRIBEX_LIB}
                                ${ECCODES_LIBRARIES}
                                ${FIAT_LIBS}
                                ${PARKIND}
                     PUBLIC_INCLUDES
                                $<BUILD_INTERFACE:${fiat_INCLUDE_DIR}/fiat>
                                $<BUILD_INTERFACE:${ECCODES_INCLUDE_DIR}>
                                ${fiat_MODULE_DIR}/fiat
                                ${fiat_MODULE_DIR}/parkind_${PRECISION}
    				                    ${CMAKE_CURRENT_SOURCE_DIR}/includes
		                  PRIVATE_INCLUDES 
		                            ${CMAKE_CURRENT_SOURCE_DIR}/api/internal
		                            ${CMAKE_CURRENT_SOURCE_DIR}/fi_libc/internal 
		                            ${CMAKE_SOURCE_DIR}/src/lfa/internal
		                            ${CMAKE_SOURCE_DIR}/src/lfi/lfi_alt/internal
		                  PUBLIC_DEFINITIONS
                                ${LFIFA_DEFINITIONS}
                      OUTPUT_NAME  fa_${PRECISION}
                    )

# RECOMPILE THE ENTIRE CODE WITH DIFFERENT OIPTIONS 
if(HAVE_SINGLE_PRECISION AND HAVE_DOUBLE_PRECISION)
ecbuild_info("both precisions are activated code will be erased between the two compilations")
        set_target_properties(fa_${PRECISION} PROPERTIES CLEAN_DIRECT_OUTPUT 1)
        set_target_properties(fa_${PRECISION} PROPERTIES EXCLUDE_FROM_ALL FALSE)
endif()

#set_target_properties(fa_${PRECISION} PROPERTIES INSTALL_RPATH "$ORIGIN")

install(TARGETS fa_${PRECISION}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    )
endforeach()

file(GLOB fa_includes ${CMAKE_CURRENT_SOURCE_DIR}/includes/*)  

install(
  FILES   ${fa_includes}
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)



