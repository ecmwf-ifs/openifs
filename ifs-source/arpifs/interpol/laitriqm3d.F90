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

!option! -O extendreorder
SUBROUTINE LAITRIQM3D(YDVETA,KSLB1,KPROMA,KST,KEND,KFLEV, &
 & KFLDN,KFLDX,KQM,PDLAT,PCLA,PDLO,PCLO,KL0,PVINTW,PDVER,PXSL,PXF)

! Purpose :
! -------
!   LAITRIQM3D - semi-Lagrangian scheme: tri-dimensional 32-point
!   interpolations with 3d quasi-monotonic limiters built in.
!   KQM=2 is the standard 3D Bermejo & Staniforth qiasi-monotone SL limiter (QMSL). 
!   This is equivavalent with calling LAITRI(KQM=0) and then LAQMLITER().
!   Differs form the standard limiter KQM=2 in laitri as it is 3d
!   limiter applied only once at the end of all 1-d interpolations.
!   

!    

! Interface :
! ---------
!   INPUT:
!     YDVETA - defining the vertical coordinate: eta
!     KSLB1   - horizontal dimension for grid-point quantities
!     KPROMA  - horizontal dimension for interpolation point quantities
!     KST     - first element of arrays where computations are performed
!     KEND   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     KQM     - type of limiter
!               2: standard Bermejo-Staniforth
!               3: Bermejo-Staniforth + conservative adjustment similar to ILMC Sorensen et al, in the vertical
!               4: like Bermejo & Staniforth limiter but use linear interpolant to limit which is qm by definition
!     PDLAT   - distance for horizontal linear interpolations in latitude
!     PCLA    - weights for horizontal cubic interpolations in latitude
!     PDLO    - distances for horizontal linear interpolations
!               in longitude (latitude rows 0, 1, 2, 3)
!     PCLO    - weights for horizontal cubic interpolations in longitude 
!               (latitude rows 1, 2)
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     PVINTW  - weights for cubic vertical interpolation
!     PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!     PXSL    - quantity to be interpolated
!   OUTPUT:
!     PXF     - interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   cubic interpolation with embedded 3D quasi-monotone limiter. Two oprions are available:
!     - LQM3D limiter contained in LAQMLIMITER() but coded in a more efficient way
!     - LQML3D limiter i.e. use the linear interpolant when a new min/max generated    

! Reference :
! ---------

! Author :
! ------
! Michail Diamantakis

! Modifications :
! -------------
! Original : Feb-2016
! O. Marsden April 2017 : remove dependency on YOM_YGFL by passing in LDQM3DCONS as argument
! M. Diamantakis May 2024: Restructuring of IQM options and improvement of LQM3DCONS - now KQM=3
! End modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMVERT  , ONLY : TVETA

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVETA)       ,INTENT(IN)  :: YDVETA
INTEGER(KIND=JPIM),INTENT(IN)  :: KSLB1 
INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)  :: KST 
INTEGER(KIND=JPIM),INTENT(IN)  :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)  :: KQM
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLAT(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCLA(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLO(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCLO(KPROMA,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(IN)  :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PVINTW(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDVER(KPROMA,KFLEV)
REAL(KIND=JPRB),TARGET,INTENT(IN)  :: PXSL(KSLB1*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(OUT) :: PXF(KPROMA,KFLEV)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, IL1,IL2,IL3
REAL(KIND=JPRB) :: ZX,Z01,Z10,Z11,Z12,Z20,Z21,Z22,Z31
REAL(KIND=JPRB) :: ZSURPL(KPROMA)
REAL(KIND=JPRB) :: ZMIN, ZMAX, ZDMIN, ZDMAX, ZXF
REAL(KIND=JPRB) :: ZINF, ZINFLO1, ZINFLO2, ZSUP, ZSUPLO1, ZSUPLO2 
REAL(KIND=JPRB) :: Z0(KPROMA), Z1(KPROMA), Z2(KPROMA), Z3(KPROMA)
REAL(KIND=JPRB) :: ZN1(KPROMA), ZX1(KPROMA), ZN2(KPROMA), ZX2(KPROMA)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITRIQM3D',0,ZHOOK_HANDLE)

! 1. Interpolations
!    --------------

IL1=KSLB1
IL2=IL1+KSLB1
IL3=IL2+KSLB1

! 8 point quasi-monotone correction with vertical adjustment to improve conservation
IF (KQM==3) THEN
  ZSURPL(:)=0.0_JPRB
ENDIF

! 32-point interpolations
DO JLEV=1,KFLEV
  ! interpolations on levels 0 and 3 (linear)
  !DIR$ IVDEP
  !NEC$ IVDEP
  DO JROF=KST,KEND
    ZX = PXSL(KL0(JROF,JLEV,1)+1)
    Z11 = ZX+PDLO(JROF,JLEV,1)*(PXSL(KL0(JROF,JLEV,1)+2)-ZX)

    ZX = PXSL(KL0(JROF,JLEV,2)+1)
    Z12 = ZX+PDLO(JROF,JLEV,2)*(PXSL(KL0(JROF,JLEV,2)+2)-ZX)

    Z0(JROF) = Z11+PDLAT(JROF,JLEV)*(Z12-Z11)

    ZX = PXSL(IL3+KL0(JROF,JLEV,1)+1)
    Z21 = ZX+PDLO(JROF,JLEV,1)*(PXSL(IL3+KL0(JROF,JLEV,1)+2)-ZX)

    ZX = PXSL(IL3+KL0(JROF,JLEV,2)+1)
    Z22 = ZX+PDLO(JROF,JLEV,2)*(PXSL(IL3+KL0(JROF,JLEV,2)+2)-ZX)

    Z3(JROF) = Z21+PDLAT(JROF,JLEV)*(Z22-Z21)
  ENDDO

  ! interpolations on levels 1 and 2 (cubic)
  !DIR$ IVDEP
  !NEC$ IVDEP
  DO JROF=KST,KEND
    ! level 1
    ZX = PXSL(IL1+KL0(JROF,JLEV,0)+1)
    Z01 = ZX+PDLO(JROF,JLEV,0)*(PXSL(IL1+KL0(JROF,JLEV,0)+2)-ZX)

    ZX = PXSL(IL1+KL0(JROF,JLEV,1))
    Z11 = PXSL(IL1+KL0(JROF,JLEV,1)+1)
    Z12 = PXSL(IL1+KL0(JROF,JLEV,1)+2)
    Z10 = ZX+PCLO(JROF,JLEV,1,1)*(Z11-ZX)+PCLO(JROF,JLEV,2,1)*(Z12-ZX)+&
      &PCLO(JROF,JLEV,3,1)*(PXSL(IL1+KL0(JROF,JLEV,1)+3)-ZX)

    ZX = PXSL(IL1+KL0(JROF,JLEV,2))
    Z21 = PXSL(IL1+KL0(JROF,JLEV,2)+1)
    Z22 = PXSL(IL1+KL0(JROF,JLEV,2)+2)
    Z20 = ZX+PCLO(JROF,JLEV,1,2)*(Z21-ZX)+PCLO(JROF,JLEV,2,2)*(Z22-ZX)+&
      &PCLO(JROF,JLEV,3,2)*(PXSL(IL1+KL0(JROF,JLEV,2)+3)-ZX)

    ZX = PXSL(IL1+KL0(JROF,JLEV,3)+1)
    Z31 = ZX+PDLO(JROF,JLEV,3)*(PXSL(IL1+KL0(JROF,JLEV,3)+2)-ZX)

    Z1(JROF) = Z01+PCLA(JROF,JLEV,1)*(Z10-Z01)+PCLA(JROF,JLEV,2)*(Z20-Z01)+&
      &PCLA(JROF,JLEV,3)*(Z31-Z01)

    ZN1(JROF) = MIN(Z11,Z12,Z21,Z22)
    ZX1(JROF) = MAX(Z11,Z12,Z21,Z22)

    ! level 2
    Z01 = PXSL(IL2+KL0(JROF,JLEV,0)+1)
    Z01 = Z01+PDLO(JROF,JLEV,0)*(PXSL(IL2+KL0(JROF,JLEV,0)+2)-Z01)

    Z10 = PXSL(IL2+KL0(JROF,JLEV,1))
    Z11 = PXSL(IL2+KL0(JROF,JLEV,1)+1)
    Z12 = PXSL(IL2+KL0(JROF,JLEV,1)+2)
    Z10 = Z10+PCLO(JROF,JLEV,1,1)*(Z11-Z10)+PCLO(JROF,JLEV,2,1)*(Z12-Z10)+&
      &PCLO(JROF,JLEV,3,1)*(PXSL(IL2+KL0(JROF,JLEV,1)+3)-Z10)

    Z20 = PXSL(IL2+KL0(JROF,JLEV,2))
    Z21 = PXSL(IL2+KL0(JROF,JLEV,2)+1)
    Z22 = PXSL(IL2+KL0(JROF,JLEV,2)+2)
    Z20 = Z20+PCLO(JROF,JLEV,1,2)*(Z21-Z20)+PCLO(JROF,JLEV,2,2)*(Z22-Z20)+&
      &PCLO(JROF,JLEV,3,2)*(PXSL(IL2+KL0(JROF,JLEV,2)+3)-Z20)

    Z31 = PXSL(IL2+KL0(JROF,JLEV,3)+1)
    Z31 = Z31+PDLO(JROF,JLEV,3)*(PXSL(IL2+KL0(JROF,JLEV,3)+2)-Z31)

    Z2(JROF) = Z01+PCLA(JROF,JLEV,1)*(Z10-Z01)+PCLA(JROF,JLEV,2)*(Z20-Z01)+&
      &PCLA(JROF,JLEV,3)*(Z31-Z01)

    ZN2(JROF) = MIN(Z11,Z12,Z21,Z22)
    ZX2(JROF) = MAX(Z11,Z12,Z21,Z22)
  ENDDO

  !DIR$ IVDEP
  !CDIR NODEP
  DO JROF=KST,KEND
    PXF(JROF,JLEV) = Z0(JROF)+PVINTW(JROF,JLEV,1)*(Z1(JROF)-Z0(JROF))+&
      &PVINTW(JROF,JLEV,2)*(Z2(JROF)-Z0(JROF))+PVINTW(JROF,JLEV,3)*(Z3(JROF)-Z0(JROF))
  ENDDO

  IF (KQM==2) THEN
    DO JROF=KST,KEND
      ZMIN = MIN(ZN1(JROF),ZN2(JROF))
      ZMAX = MAX(ZX1(JROF),ZX2(JROF))

      ! limit
      PXF(JROF,JLEV)=MAX(ZMIN,MIN(ZMAX,PXF(JROF,JLEV)))
    ENDDO
  ELSEIF (KQM==3) THEN
    DO JROF=KST,KEND
      ZMIN = MIN(ZN1(JROF),ZN2(JROF))
      ZMAX = MAX(ZX1(JROF),ZX2(JROF))

      ZXF=PXF(JROF,JLEV)+ZSURPL(JROF)
      PXF(JROF,JLEV)=MAX(ZMIN,MIN(ZMAX,ZXF))
    ! ZDMAX=MAX(ZXF,ZMAX) - ZMAX
      IF (ZXF < ZMAX) THEN
        ZDMAX= 0._JPRB
      ELSE
        ZDMAX= ZXF - ZMAX
      ENDIF
    ! ZDMIN=MIN(ZXF,ZMIN) - ZMIN
      IF (ZXF > ZMIN) THEN
        ZDMIN= 0._JPRB
      ELSE
        ZDMIN= ZXF - ZMIN
      ENDIF
      IF(ABS(ZDMAX) >= ABS(ZDMIN)) THEN 
        ZSURPL(JROF)=ZDMAX*YDVETA%VETA_LAITRIQM3D(JLEV)
      ELSE
        ZSURPL(JROF)=ZDMIN*YDVETA%VETA_LAITRIQM3D(JLEV)
      ENDIF
    ENDDO
  ELSEIF (KQM==4) THEN
    DO JROF=KST,KEND
      ZMIN = MIN(ZN1(JROF),ZN2(JROF))
      ZMAX = MAX(ZX1(JROF),ZX2(JROF))
      ! limit
      IF (PXF(JROF,JLEV)>ZMAX.OR.PXF(JROF,JLEV)<ZMIN) THEN
         !     Linear interpolation.
         Z11 = PXSL(IL1+KL0(JROF,JLEV,1)+1)
         Z21 = PXSL(IL1+KL0(JROF,JLEV,2)+1)
         Z12 = PXSL(IL2+KL0(JROF,JLEV,1)+1)
         Z22 = PXSL(IL2+KL0(JROF,JLEV,2)+1)
         ZSUPLO1 = Z11+PDLO(JROF,JLEV,1)*(PXSL(IL1+KL0(JROF,JLEV,1)+2)-Z11)
         ZSUPLO2 = Z21+PDLO(JROF,JLEV,2)*(PXSL(IL1+KL0(JROF,JLEV,2)+2)-Z21)
         ZINFLO1 = Z12+PDLO(JROF,JLEV,1)*(PXSL(IL2+KL0(JROF,JLEV,1)+2)-Z12)
         ZINFLO2 = Z22+PDLO(JROF,JLEV,2)*(PXSL(IL2+KL0(JROF,JLEV,2)+2)-Z22)
         ZSUP = ZSUPLO1+PDLAT(JROF,JLEV)*(ZSUPLO2-ZSUPLO1)
         ZINF = ZINFLO1+PDLAT(JROF,JLEV)*(ZINFLO2-ZINFLO1)
         PXF(JROF,JLEV) = ZSUP+PDVER(JROF,JLEV)*(ZINF-ZSUP)
      ENDIF
    ENDDO
  ENDIF
  
ENDDO

IF (LHOOK) CALL DR_HOOK('LAITRIQM3D',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRIQM3D

