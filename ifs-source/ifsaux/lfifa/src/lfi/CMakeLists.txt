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

####################################
#     GENERATES LFI LIBRARY 	   #
####################################

# Sources
file(GLOB	lfi_c_src 
                        lfi_alt/*.c
                        
    )

file(GLOB       lfi_fortran_src 
                        lfi_hist/*.F90 
                        module/*.F90
                        lfi_alt/*.F90
                        
    )


set( lfi_fortran_src ${lfi_fortran_src} PARENT_SCOPE )
set( lfi_c_src ${lfi_c_src} PARENT_SCOPE )

# LIBRARY


if( HAVE_LFI)

foreach(PRECISION  ${precision_list} )


ecbuild_add_library( TARGET lfi_${PRECISION}
                     LINKER_LANGUAGE 
                                  Fortran 
                     SOURCES 
                                 ${lfi_fortran_src} ${lfi_c_src}
                     PUBLIC_LIBS 
                                ${FIAT_LIBS}
		             PUBLIC_INCLUDES
                                $<BUILD_INTERFACE:${fiat_INCLUDE_DIR}/fiat>
                                $<BUILD_INTERFACE:${fiat_MODULE_DIR}/fiat>
                                $<BUILD_INTERFACE:${fiat_MODULE_DIR}/parkind_${PRECISION}>
		     PRIVATE_INCLUDES 
                                ${CMAKE_CURRENT_SOURCE_DIR}/lfi_alt/internal
		     PUBLIC_DEFINITIONS
		               ${LFIFA_DEFINITIONS}
		   )


# lib properties 
#set_target_properties(lfi_${PRECISION}  PROPERTIES PUBLIC_HEADER "lfi_alt/internal/lfi_type.h") 

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}_${PRECISION})
install(TARGETS lfi_${PRECISION}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    )

 endforeach()

endif()
