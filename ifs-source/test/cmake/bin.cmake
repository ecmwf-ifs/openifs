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

# Install executable and other supporting scripts to the build for use in tests
ecbuild_info( "- [bin]" )

set( _bin_files
  add_o3.bash
  bootstrap
  ifs-check-bitid
  ifs-check-cvg
  ifs-check-tracers
  ifs-clean
  ifs-debug
  ifs-grep-norms.pl
  ifs-run
  make_blocklist
  blcomp
  set_launcher.bash
  storage.py )

if( NOT HAVE_OPENIFS_ONLY )
  list( APPEND _bin_files
    ifsobs_convert_ascii_CCMA.sh
    ifsobs_convert_ascii_ECMA.sh
    ifsobs_convert_ascii_CCMA_empty.sh
    ifsobs_reformat_ascii.py
    mklinks )
endif()

foreach( file IN LISTS _bin_files )
  configure_file( bin/${file} ${IFSTEST_BINARY_DIR}/${file} COPYONLY )
endforeach()

unset( _bin_files )
