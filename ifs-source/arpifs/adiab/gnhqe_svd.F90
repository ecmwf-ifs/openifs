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

SUBROUTINE GNHQE_SVD(&
 ! ----- INPUT ---------------------------------------------------------------
 & YDGEOMETRY,KPROMA,KSTART,KEND,&
 & PSP,PQ,PL,PI,PR,PS,PG,&
 & PSVD_IN,&
 ! ----- OUTPUT --------------------------------------------------------------
 & PSVD_OUT,&
 ! ----- OPTIONAL INPUT ------------------------------------------------------
 & PPIH)

! -----
! REMARKS:
!  - The structure of this routine must remain consistent with the one of CPG_GP.
!  - nhqe d5 is recovered from the nhee d5 prognostic variable 
! -----

! GNHQE_SVD - Diagnose NHQE d5

! Purpose
! -------
!   Diagnose NHQE d5 variable from NHEE d5 variable

! Interface
! ---------
! * INPUT:
!   YDGEOMETRY   : structure containing all geometry.
!   KPROMA       : length of work
!   KSTART       : start of work
!   KEND         : end of work
!   PSP          : ln(prehyds)
!   PQ           : specific humidity q
!   PL           : specific mass of liquid ql
!   PR           : specific mass of rain qr
!   PS           : specific mass of snow qs
!   PG           : specific mass of graupel qg
! * 
!   PSVD_IN      : intermediate d5 variable 

! * INOUT:
!   PSVD_OUT     : NHQE d5 vertical divergence prognostic variable


! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   02-Dec-2022 F. Voitus (Météo-France)

! Modifications
! -------------
!   
! End Modifications
!---------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE INTDYN_MOD   , ONLY : YYTXYB

! -----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),    INTENT(IN)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)       :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)       :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)       :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSP    (KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PQ     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PL     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PI     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PR     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PS     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PG     (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)       :: PSVD_IN  (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)      :: PSVD_OUT (KPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,TARGET,INTENT(IN) :: PPIH(KPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
 
! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF

REAL(KIND=JPRB),CONTIGUOUS,POINTER :: ZPIS(:),ZPIH(:,:) ! pressure prehyd and prehyds
REAL(KIND=JPRB) :: ZXYB(KPROMA, YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)  ! contains "delta", "alpha"
REAL(KIND=JPRB),TARGET :: ZPIH0(KPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) ! prehyd at half levels
REAL(KIND=JPRB) :: ZPIF  (KPROMA, YDGEOMETRY%YRDIMV%NFLEVG)  ! prehyd at full levels
REAL(KIND=JPRB) :: ZKAP(KPROMA, YDGEOMETRY%YRDIMV%NFLEVG)    ! kappa = R/cp

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

!#include "abor1.intfb.h"
#include "gphpre.intfb.h"
#include "gprcp_qlirsg.intfb.h"
#include "gpskapi.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHQE_SVD',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVERT_GEOM%YRVAB,YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

! -----------------------------------------------------------------------------

! -----
! computation of pressures
! -----

! half level pressure
IF (PRESENT(PPIH)) THEN
  ! prehyd and prehyds already computed, only compute derivatives
  ZPIH => PPIH(:,:)
  ZPIS => PPIH(:,NFLEVG)
ELSE
  ! convert ln(prehyds) to prehyds (same for derivatives)
  ZPIH => ZPIH0(:,:)
  ZPIS => ZPIH0(:,NFLEVG)

  DO JROF=KSTART,KEND
    ZPIS(JROF)=EXP(PSP(JROF))
  ENDDO
ENDIF

CALL GPHPRE(KPROMA,NFLEVG,KSTART,KEND,YDVAB,YDCVER,ZPIH,PXYB=ZXYB,PRESF=ZPIF,&
 & LHSET=PRESENT(PPIH),LRTGR=.FALSE.,LRPP=.FALSE.)

! -----
! computation of moist kappa
! -----
CALL GPRCP_QLIRSG(KPROMA,KSTART,KEND,NFLEVG,&
 & PQ=PQ,PQI=PI,PQL=PL,PQR=PR,PQS=PS,PQG=PG,PKAP=ZKAP)

!-------
!* integral inversion 
!------
CALL GPSKAPI(YDGEOMETRY, NFLEVG, KPROMA, KSTART, KEND,&
 & ZXYB(1,1,YYTXYB%M_DELP), ZXYB(1,1,YYTXYB%M_LNPR),&
 & ZXYB(1,1,YYTXYB%M_ALPH), ZXYB(1,1,YYTXYB%M_RDELP),&
 & ZKAP, PSVD_IN, PSVD_OUT)


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHQE_SVD',1,ZHOOK_HANDLE)

END SUBROUTINE GNHQE_SVD
