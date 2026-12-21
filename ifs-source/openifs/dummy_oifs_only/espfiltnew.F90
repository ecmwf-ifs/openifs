! (C) Copyright 2011- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE ESPFILTNEW(YDGEOMETRY,YDEDYN,YDDYNA,KSTA,KEND,KLEVOFF,PSPVOR,PSPDIV,PSPSPD)
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM ,JPRB
USE YEMDYN , ONLY : TEDYN
USE YOMDYNA , ONLY : TDYNA
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TEDYN) ,INTENT(INOUT) :: YDEDYN
TYPE(TDYNA) ,INTENT(INOUT) :: YDDYNA
INTEGER(KIND=JPIM),INTENT(IN) :: KSTA
INTEGER(KIND=JPIM),INTENT(IN) :: KEND
INTEGER(KIND=JPIM),INTENT(IN) :: KLEVOFF
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSPVOR(:,:)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSPDIV(:,:)
REAL(KIND=JPRB) ,INTENT(INOUT) :: PSPSPD(:,:)
call abor1("ESPFILTNEW should never be called with this build configuration - EXITING")
END SUBROUTINE ESPFILTNEW
