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

SUBROUTINE SUNHHYBMAT(YDCST,YDGEOMETRY,YDDYN,YDDYNA)

!**** *SUNHHYBMAT*  Initialize vertical structure matrix

!     Purpose.
!     --------
!           Initialize vertical structure matrix used for NHEE model semi-implicit scheme.
!           Unknown in Helmholtz equation is assumed to be horizontal divergence. 

!**   Interface.
!     ----------
!        *CALL* *SUNHEEBMAT_NEW

!     Explicit arguments :
!     --------------------
!      * INPUT:
!        YDGEOMETRY   : structure containing geometry

!      * INOUT:
!        YDDYN        : structure containing dynamics

!        Implicit arguments :
!        --------------------
!           Matrix YDDYN%SIB
!           Matrices YDDYN%SIFAC and YDDYN%SIFACI

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation (IDSI)

!     Author.
!     -------
!        K. YESSAD & F. VOITUS (after SUNHBMAT and SUNHQEBMAT).
!        Original : january 2018

!     Modifications.
!     -------------- 
!        J. Vivoda and P. Smolikova (Aug-2023): Blended NH/HYD system.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDYN       , ONLY : TDYN
USE YOMDYNA      , ONLY : TDYNA
USE YOMCST       , ONLY : TCST

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE SIGAM_MOD , ONLY : SIGAM_SP_OPENMP
USE SITNU_MOD , ONLY : SITNU_SP_OPENMP
USE SISEVE_MOD, ONLY : SISEVE_SP_OPENMP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)        ,INTENT(IN)     :: YDCST
TYPE(GEOMETRY)    ,INTENT(IN)     :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(INOUT)  :: YDDYN
TYPE(TDYNA)       ,INTENT(INOUT)  :: YDDYNA

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZID(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIE(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIC(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZT(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSP(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZERO(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIB_HYD(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIB_ADD(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ1(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ2(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ3(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTC(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ1C(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ2C(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZC2,ZH2,ZBT2,ZCOEF

INTEGER(KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "minv_caller.h"

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUNHHYBMAT',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & RBTS2=>YDDYN%RBTS2,SITIME=>YDDYN%SITIME, &
 & SIB=>YDDYN%SIB,SIFAC=>YDDYN%SIFAC,SIFACI=>YDDYN%SIFACI,SITR=>YDDYN%SITR)

!      ----------------------------------------------------------------

!*       1.    INITIALIZE.
!              -----------

! * ZID contains the identity matrix "I":
DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    ZID(JLON,JLEV)=1.0_JPRB-MIN(ABS(REAL(JLON-JLEV,JPRB)),1.0_JPRB)
  ENDDO
ENDDO

! * Compute the constants C**2, H**2:
ZC2=YDCST%RD*SITR*YDCST%RCPD/YDCST%RCVD
ZH2=((YDCST%RD*SITR)/YDCST%RG)**2

! * Compute ZBT2 = (1+epsilon_uncentering)**2 * BETADT**2 * TSTEP**2:
ZBT2=(RBTS2*SITIME)**2

!      ---------------------------------------------------------------

!*       2.    COMPUTES THE MATRIX.
!              --------------------

! * 2.1  Computes hydrostatic part of SIB (cf. SUSI)

CALL SITNU_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,NFLEVG,NFLEVG,ZID,ZT,ZSP)
CALL SIGAM_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,NFLEVG,NFLEVG,ZSIB_HYD,ZT,ZSP)

! * 2.2  Computes SIFAC and SIFACI

ZIE = ZID
ZIC = ZID

DO JLEV=1,NFLEVG
  ZIE(JLEV, JLEV) = YDDYN%RNHHY_DELTA_LI(JLEV)
  ZIC(JLEV, JLEV) = YDDYN%RNHHY_CHI_LI(JLEV)
ENDDO

! * Apply the "Laplacian" operator LLstarstar to ZIE.
CALL SISEVE_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,NFLEVG,NFLEVG,ZIE,SIFAC)

! * Multiply by
! "-(1+epsilon_uncentering)**2 beta**2 (Delta t)**2 C**2 (1/H**2)"
! then add the identity matrix:
ZCOEF=ZBT2*ZC2/ZH2
DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    SIFAC(JLON,JLEV)=ZID(JLON,JLEV)-ZCOEF*SIFAC(JLON,JLEV)
  ENDDO
ENDDO

! * Inverts matrix SIFAC:
CALL MINV_CALLER(.TRUE.,NFLEVG,SIFAC,SIFACI)

! * 2.3  Computes "anhydrostatic fully-elastic" part of SIB

! * compute ZT=tau*ZIE
CALL SITNU_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,NFLEVG,NFLEVG,ZIE,ZT,ZSP)

! * compute ZZ1 = C**2 * ZIE - Cpdry * [tau*ZIE]
DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    ZZ1(JLON,JLEV)=ZC2*ZIE(JLON,JLEV)-YDCST%RCPD*ZT(JLON,JLEV)
  ENDDO
ENDDO

! * compute ZZ2 = SIFACI * ZZ1
CALL MXMAOP(SIFACI,1,NFLEVG,ZZ1,1,NFLEVG,ZZ2,1,NFLEVG,NFLEVG,NFLEVG,NFLEVG)
ZZ2C = ZZ2

CALL SITNU_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,NFLEVG,NFLEVG,ZIC,ZTC,ZSP)
DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    ZZ1C(JLON,JLEV)=ZC2*ZIC(JLON,JLEV)-YDCST%RCPD*ZTC(JLON,JLEV)
  ENDDO
ENDDO
CALL MXMAOP(SIFACI,1,NFLEVG,ZZ1C,1,NFLEVG,ZZ2C,1,NFLEVG,NFLEVG,NFLEVG,NFLEVG)

! * compute ZZ3 = gamma*ZZ2
ZZERO(1:NFLEVG)=0.0_JPRB
CALL SIGAM_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,NFLEVG,NFLEVG,ZZ3,ZZ2C,ZZERO)

! Compute ZSIB_ADD = ZZ2 - [SITR/C**2] * ZZ3
DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    ZSIB_ADD(JLON,JLEV)=ZZ2(JLON,JLEV)-(SITR/ZC2)*ZZ3(JLON,JLEV)
  ENDDO
ENDDO

!      ----------------------------------------------------------------

!*       3.    STORAGE OF MATRIX.
!              ------------------

DO JLEV=1,NFLEVG
  DO JLON=1,NFLEVG
    SIB(JLON,JLEV)=ZSIB_HYD(JLON,JLEV)+ZSIB_ADD(JLON,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUNHHYBMAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUNHHYBMAT
