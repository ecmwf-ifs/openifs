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

SUBROUTINE CPEULDYN_VERDER (YDGEOMETRY, YGFL, KST, KPROF, PDGFDE, YDVARS)

!**** *CPEULDYN_VERDER*

!     Author.
!     -------
!      Florian Suzat *METEO-FRANCE*
!      Original : 28-11-2022

USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : DR_HOOK, LHOOK, JPHOOK
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE FIELD_VARIABLES_MOD, ONLY : FIELD_VARIABLES

IMPLICIT NONE

TYPE(GEOMETRY)         ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_GFLD)        ,INTENT(IN)    :: YGFL
INTEGER(KIND=JPIM)     ,INTENT(IN)    :: KST
INTEGER(KIND=JPIM)     ,INTENT(IN)    :: KPROF
REAL(KIND=JPRB)        ,INTENT(OUT)   :: PDGFDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NUMFLDS)
TYPE(FIELD_VARIABLES)  ,INTENT(INOUT) :: YDVARS

#include "verder.intfb.h"

INTEGER (KIND=JPIM) :: JGFL

REAL (KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CPEULDYN_VERDER',0,ZHOOK_HANDLE)

! * One first computes [dX/d eta]_l (in array ZDGFDE):

DO JGFL = 1, SIZE (YDVARS%GFL_PTR)
  IF(YDVARS%GFL_PTR (JGFL)%YCOMP%LADV) THEN
    CALL VERDER(YDGEOMETRY%YRDIM%NPROMA,KST,KPROF,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRVERT_GEOM%YRVFE%RDERI,&
     & YDVARS%GFL_PTR (JGFL)%T0,PDGFDE(:,:,YDVARS%GFL_PTR (JGFL)%YCOMP%MP))
  ENDIF
ENDDO  

IF (LHOOK) CALL DR_HOOK('CPEULDYN_VERDER',1,ZHOOK_HANDLE)
END SUBROUTINE CPEULDYN_VERDER
