# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

### Create alias library

add_library(trans.${PREC} ALIAS trans_${prec})
add_library(etrans.${PREC} ALIAS etrans_${prec})

### Build ecTrans-dependent programs that have not yet been dealt with

foreach( program IN ITEMS gpscalar_cos gpwind_cos rgrid )

  if( NOT TARGET ${program} )
    ecbuild_add_executable(TARGET ${program}
      SOURCES trans/programs/${program}.F90
      LIBS trans.${PREC} ifsaux.${PREC} eccodes_f90
      LINKER_LANGUAGE Fortran)
  endif()

endforeach()
