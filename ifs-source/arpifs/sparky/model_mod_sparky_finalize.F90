! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction
! 
! (C) Copyright 1989- Meteo-France.
! 

SUBMODULE (SPARKY_MOD) MODEL_MOD_SPARKY_FINALIZE
IMPLICIT NONE

CONTAINS

MODULE SUBROUTINE SPARKY_FINALIZE(SELF)

USE PARKIND1        , ONLY : JPRB, JPIM
USE YOMHOOK         , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN          , ONLY : NULNAM, NULOUT
IMPLICIT NONE

#include "abor1.intfb.h"

TYPE(SPARKY_TYPE)       , INTENT(INOUT) :: SELF

CHARACTER (LEN=35) :: CLINE = '----------------------------------'
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SPARKY_MOD:SPARKY_FINALIZE',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) '---- Finalize SPARKY --',CLINE

IF (LHOOK) CALL DR_HOOK('SPARKY_MOD:SPARKY_FINALIZE',1,ZHOOK_HANDLE)

END SUBROUTINE SPARKY_FINALIZE


END SUBMODULE
