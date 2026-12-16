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

SUBROUTINE GPHPRE(KPROMA,KFLEV,K1,K2,YDVAB,YDCVER,PRESH,PXYB,PRESF,LHSET,LDELP,LALPHA,LRTGR,LRPP)

!**** *GPHPRE* - Computes half and full level pressure
!                Modern version of former GPPRE.
!                Modern version of former GPPREH+GPXYB+GPPREF

!     Purpose.
!     --------
!           Computes pressures at half and full model levels.

!**   Interface.
!     ----------
!        *CALL* *GPHPRE(...)

!        Explicit arguments :
!        --------------------

!          KPROMA    : horizontal dimensioning                                (in)
!          KFLEV     : vertical dimensioning                                  (in)
!          KSTART    : start of work                                          (in)
!          KPROF     : depth of work                                          (in)
!          YDVAB     : contains information about hybrid vertical coordinate  (in)
!          PRESH     : half level pressure                                    (inout)
!          PXYB      : contains pressure depth, "delta", "alpha"              (opt out)
!          PRESF     : full level pressure                                    (opt out)
!          LDELP,LALPHA,... : activation keys for partial computations        (opt in)

!        Implicit arguments :  NONE.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. YESSAD (Sep 2011) after GPPRE, GPPREH, GPXYB and GPPREF.

!     Modifications.
!     --------------
!   K. Yessad (Dec 2016): Prune obsolete options.
!   K. Yessad (Mar 2017): Introduce NDLNPR=2 for NHQE model.
!   H Petithomme (Dec 2020): add options, use of pointers, group VFE tests
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : DR_HOOK, JPHOOK, LHOOK
USE YOMVERT   , ONLY : TOPPRES, TVAB
USE INTDYN_MOD, ONLY : YYTXYB
USE YOMCST    , ONLY : YRCST
USE YOMCVER   , ONLY : TCVER

IMPLICIT NONE

INTEGER(KIND=JPIM) ,INTENT(IN)                       :: KPROMA,KFLEV,K1,K2
TYPE(TVAB)         ,INTENT(IN)                       :: YDVAB
TYPE(TCVER)        ,INTENT(IN)                       :: YDCVER
REAL(KIND=JPRB)    ,INTENT(INOUT)                    :: PRESH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)    ,INTENT(OUT)   ,OPTIONAL ,TARGET  :: PXYB(KPROMA,KFLEV,YYTXYB%NDIM)
REAL(KIND=JPRB)    ,INTENT(OUT)   ,OPTIONAL ,TARGET  :: PRESF(KPROMA,KFLEV)
LOGICAL            ,INTENT(IN)    ,OPTIONAL          :: LHSET,LDELP,LALPHA,LRTGR,LRPP

#include "gphpre_expl.intfb.h"

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPHPRE',0,ZHOOK_HANDLE)

IF (PRESENT (PXYB)) THEN
  CALL GPHPRE_EXPL (YDCVER, TOPPRES, YRCST,KPROMA,KFLEV,K1,K2,YDVAB,PRESH,PRESF,&
                  & LHSET,LDELP,LALPHA,LRTGR,LRPP,&
                  & PXYB (:,:,YYTXYB%M_DELP ), PXYB (:,:,YYTXYB%M_LNPR ), PXYB (:,:,YYTXYB%M_RDELP), &
                  & PXYB (:,:,YYTXYB%M_ALPH ), PXYB (:,:,YYTXYB%M_RTGR ), PXYB (:,:,YYTXYB%M_RPRE ), &
                  & PXYB (:,:,YYTXYB%M_RPP  ))
ELSE
  CALL GPHPRE_EXPL (YDCVER,TOPPRES,YRCST,KPROMA,KFLEV,K1,K2,YDVAB,PRESH,&
                  & PRESF,LHSET,LDELP,LALPHA,LRTGR,LRPP)
ENDIF


IF (LHOOK) CALL DR_HOOK('GPHPRE',1,ZHOOK_HANDLE)
END SUBROUTINE GPHPRE

