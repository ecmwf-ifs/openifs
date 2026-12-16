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

cmake_minimum_required(VERSION 3.12.4 FATAL_ERROR)

find_package(ecbuild 3.7 REQUIRED HINTS ${CMAKE_SOURCE_DIR})

project(lfifa VERSION 1.0.0 LANGUAGES Fortran C )



ecbuild_add_option( FEATURE DOUBLE_PRECISION
                    DESCRIPTION "Compile on single precision"
		                DEFAULT ON )


ecbuild_add_option( FEATURE SINGLE_PRECISION
		                DESCRIPTION "Compile on single precision"
			            	DEFAULT OFF ) 

# get system architectures

if(CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(arch 64)
else()
    set(arch 32)
endif()
message(" architecture de ce systeme est :: ${arch}")


if(HAVE_DOUBLE_PRECISION)
list(APPEND precision_list dp) 
endif()

if(HAVE_SINGLE_PRECISION)
list(APPEND precision_list sp)
endif()
message("${precision_list}")

#set(PRECISION dp)
#####################################################################
#			ADD DEFINITIONS  
####################################################################
#FIXME: !!!
list(APPEND LFIFA_DEFINITIONS
 ADDRESS64 ## 
  LITTLE
  HIGHRES
  LITTLE_ENDIAN
  )

if(${CMAKE_SYSTEM_NAME} MATCHES "Linux")
  list(APPEND DEFINITIONS LINUX)
endif()

###################################################################
# 			    FLAGS
##################################################################
if(NOT DEFINED CMAKE_Fortran_FLAGS) 
  include(FALFI_Flags) ## 
endif()

##################################################################
# 		  LOAD PACKAGES AND LIBRARIES 
##################################################################
## ECCODES #
############

find_package(eccodes   REQUIRED)

#########
## fiat #
#########

ecbuild_find_package(fiat REQUIRED)
if(EXISTS ${fiat_BASE_DIR}/lib${arch} )
set_and_check(fiat_LIB_DIR "${fiat_BASE_DIR}/lib${arch}")
else()
set_and_check(fiat_LIB_DIR "${fiat_BASE_DIR}/lib")
endif()

set_and_check(fiat_INCLUDE_DIR "${fiat_BASE_DIR}/include")
set_and_check(fiat_MODULE_DIR "${fiat_BASE_DIR}/module")

set(FIAT_LIBS)
find_library(FIAT NAMES fiat HINTS ${fiat_LIB_DIR})
LIST(APPEND FIAT_LIBS "${FIAT}")

find_library(PARKIND NAMES parkind_${PRECISION}  HINTS ${fiat_LIB_DIR})
LIST(APPEND FIAT_LIBS "${PARKIND}")

###########
## GRIBEX #
###########

if(NOT DEFINED gribex_ROOT AND DEFINED ENV{gribex_ROOT})
	set(gribex_ROOT $ENV{gribex_ROOT})
endif()

find_library(GRIBEX_LIB NAMES gribex gribexR64 HINTS ${gribex_ROOT} PATH_SUFFIXES lib lib64 )

if(NOT GRIBEX_LIB)
ecbuild_critical(" ${CMAKE_PROJECT_NAME} FAILED to find REQUIRED library gribex
    Recommended variables that can help detection:
      - gribex_ROOT : the directory prefix where to start searching for gribex <prefix>/lib  <prefix>/lib64 ")
endif()
#############################################################################
#				src/
############################################################################

add_subdirectory(src)

#############################################################################
#                               TESTS
############################################################################
#if(HAVE_TESTS) 
#add_subdirectory(test)
#endif()

#############################################################################
#                            PRINT SUMMARY 
#############################################################################

ecbuild_print_summary()
