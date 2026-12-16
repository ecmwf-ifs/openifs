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

# Path to the ifsbench inidata directories.
set( IFSBENCH_TL159_DATA "${DATA_CACHE_DIR}/tl159_ifsbench" )
set( IFSBENCH_TCO399_DATA "${DATA_CACHE_DIR}/tco399_ifsbench" )

include( add_ifsbench_test )

list(APPEND EXP_FILES
  tl159.yml
  tco399.yml
)

foreach(EXP_FILE ${EXP_FILES})
  add_ifsbench_test(
    FILEPATH "${CMAKE_CURRENT_SOURCE_DIR}/${EXP_FILE}"
    PRECISION "${IFS_PRECISION}"
    IS_LARGE true
    LABELS "IFSBENCH;LARGE"
  )
endforeach()

include( add_ifsbench_runner )
add_ifsbench_runner(
  FILEPATH from_yaml.py
  DO_CONFIGURE true
)
