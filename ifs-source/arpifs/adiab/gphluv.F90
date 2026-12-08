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

SUBROUTINE GPHLUV(YDDIMV,KPROMA,KST,KEND,PU,PV,PUVH)

!**** *GPHLUV* - wind components calculation in half-levels

USE YOMDIMV   , ONLY : TDIMV
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE INTDYN_MOD, ONLY : YYTHW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV)        ,INTENT(IN)     :: YDDIMV
INTEGER(KIND=JPIM) ,INTENT(IN)     :: KPROMA 
INTEGER(KIND=JPIM) ,INTENT(IN)     :: KST 
INTEGER(KIND=JPIM) ,INTENT(IN)     :: KEND 
REAL(KIND=JPRB)    ,INTENT(IN)     :: PU(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)    ,INTENT(IN)     :: PV(KPROMA,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)    ,INTENT(INOUT)  :: PUVH(KPROMA,0:YDDIMV%NFLEVG,YYTHW%NDIM) 

#include "gphluv_expl.intfb.h"

!     ------------------------------------------------------------------

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPHLUV',0,ZHOOK_HANDLE)

CALL GPHLUV_EXPL (YDDIMV,KPROMA,KST,KEND,PU,PV,PUVH(:,:,YYTHW%M_WWI),&
                & PUVH(:,:,YYTHW%M_UH),PUVH(:,:,YYTHW%M_VH))

IF (LHOOK) CALL DR_HOOK('GPHLUV',1,ZHOOK_HANDLE)

END SUBROUTINE GPHLUV
