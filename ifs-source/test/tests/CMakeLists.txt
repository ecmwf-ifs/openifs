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

set( IFS_TEST_TIMEOUT -1 CACHE STRING "IFS test timeout limit (time in seconds, negative value for defaults)" )
if( NOT ${IFS_TEST_TIMEOUT} MATCHES ^-?[0-9]+$ )
  ecbuild_error("IFS_TEST_TIMEOUT should be an integer value")
endif()

# Set timeout property for IFS tests
if( IFS_TEST_TIMEOUT GREATER_EQUAL 0 )
  # Set local variable from cache variable
  set(IFS_TEST_TIMEOUT ${IFS_TEST_TIMEOUT})
else()
  # Use the provided defaults, based on build settings
  if( IFS_CHECK_BOUNDS )
    set(IFS_TEST_TIMEOUT $<IF:$<CONFIG:Bit>,300,1500>)
  else()
    set(IFS_TEST_TIMEOUT $<IF:$<CONFIG:Bit>,180,600>)
  endif()
endif()

# Path to the ifsdata directory on disk.
set (STATIC_DATA_PATH "${DATA_CACHE_DIR}/ifsdata")

set (COMPO_DATA_PATH "${DATA_CACHE_DIR}/compo_data")

add_subdirectory(t21)
add_subdirectory(t42)

if( HAVE_IFS_TEST_T95 )
  add_subdirectory(t95)
endif()

if( ENABLE_SCMEC )
  add_subdirectory(scm)
endif()

if( ifsbench_FOUND )
  add_subdirectory(ifsbench)
endif()
