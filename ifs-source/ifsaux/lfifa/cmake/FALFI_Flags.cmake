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

# Flags Fortran , C  FLAGS
# À Revoir tout ces flags la !!!!!!!!!! I am no expert 

if( CMAKE_Fortran_COMPILER_ID MATCHES Intel )

 set(Fortran_DEFAULT_FLOAT_32 "-real-size 32")
 set(Fortran_DEFAULT_FLOAT_64 "-real-size 64")
 set(Fortran_DEFAULT_INT_32   "-integer-size 32")
 set(Fortran_DEFAULT_INT_64   "-integer-size 64")


 elseif( CMAKE_Fortran_COMPILER_ID MATCHES GNU ) 

   #######################################
   #        <LANG> FLAGS   	         #
   #######################################

  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fdefault-real-8 -fdefault-double-8 -fallow-argument-mismatch") 
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}  -fconvert=swap -fno-second-underscore -fbacktrace -m64 -fopenmp -ffree-line-length-none -fno-sign-zero -fpic -fno-range-check -g -pipe")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -c -m64 -fopenmp -fpic -g -pipe")

  #######################################
  #	<LANG> REALEASE FLAGS 	        #
  #######################################

  set(CMAKE_Fortran_FLAGS_RELEASE "-g -O2")
  set(CMAKE_C_FLAGS_RELEASE "-g -m64")

  #######################################
  #       <LANG> DEBUG FLAGS 	        #
  #######################################

  set(CMAKE_Fortran_FLAGS_DEBUG "-g -O0")
  set(CMAKE_C_FLAGS_DEBUG "-g -O0 -m64")

endif()

