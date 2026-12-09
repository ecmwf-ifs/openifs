! (C) Copyright 2011- ECMWF.
! (C) Copyright 2011- Meteo-France.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
!
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.

!> Handle model configuration for the IFS model

MODULE TYPE_SPARKY_MOD

USE PARKIND1                      , ONLY : JPIM,JPRB
USE TYPE_GEOMETRY, ONLY : GEOMETRY

IMPLICIT NONE

TYPE, PUBLIC :: SPARKY_TYPE
!!  PRIVATE
  LOGICAL                               :: LSPARKY=.FALSE. ! As seen by OOPS
  INTEGER(KIND=JPIM)                    :: MOBJECT_ID=0 ! Object identifier
  CHARACTER(LEN=17)                     :: COBJECT_ID='' ! Object identifier string
  REAL(KIND=JPRB)                       :: TSTEP
  TYPE(GEOMETRY), POINTER :: GEOM => NULL()
  !-------

  CONTAINS

  FINAL :: SPARKY_FINAL

END TYPE SPARKY_TYPE

!------------------------------------------------------------------------
CONTAINS

SUBROUTINE SPARKY_FINAL(THIS)
  TYPE(SPARKY_TYPE) :: THIS
  ! If we don't add this, we may get a internal compiler error
END SUBROUTINE SPARKY_FINAL

END MODULE TYPE_SPARKY_MOD
