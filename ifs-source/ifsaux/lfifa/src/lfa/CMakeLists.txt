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
#     GENERATES LFA LIBRARY 	   #
####################################

# Sources
set( lfa_src ${CMAKE_CURRENT_SOURCE_DIR}/lfa_R8I4.F90   PARENT_SCOPE)
# LIBRARY
if(HAVE_LFA)

foreach(PRECISION IN LISTS precision_list )
  ecbuild_add_library( TARGET lfa_${PRECISION}
                     LINKER_LANGUAGE 
                                 Fortran 
                     TYPE  MODULE
		             SOURCES 
                                 ${lfa_src}
                     PUBLIC_LIBS 
                                 ${FIAT_LIBS}
		            PUBLIC_INCLUDES
                                $<BUILD_INTERFACE:${fiat_INCLUDE_DIR}/fiat>
                                $<BUILD_INTERFACE:${fiat_MODULE_DIR}/fiat>
                                $<BUILD_INTERFACE:${fiat_MODULE_DIR}/parkind_${PRECISION}>
		            PRIVATE_INCLUDES 
                                ${CMAKE_CURRENT_SOURCE_DIR}/lfa/internal
		            PUBLIC_DEFINITIONS
		                        ${LFIFA_DEFINITIONS}
		   )

 install(TARGETS lfa_${PRECISION}
     LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
     )

  endforeach()

endif()
