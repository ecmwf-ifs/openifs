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

SUBROUTINE SUHSLMER(YDGEOMETRY,KGLN,KGLX,LDEQMER,PSLHDEPSH,YDHSLMER)

!**** *SUHSLMER*  Sets-up quantities involved in interpolator:
!                 intermediate quantities to compute horizontal meridian weights.
!                 (currently RIPI,RSLD,RSLDW,R3DTW)

!     Purpose.
!     -------

!     Interface.
!     ---------
!        *CALL*  *SUHSLMER*

!        Explicit arguments :
!        ------------------
!         KGLN    : lower latitude   (in)
!         KGLX    : upper latitude   (in)
!         LDEQMER : T if regular meridian spacing (like for plane geometry)  (in)

!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     ------
!        Mats Hamrud  * ECMWF * (91-01-15) in SUHSLMER.
!        K. Yessad (Jun 2012) from SUHSLMER code.

!     Modifications.
!     -------------
!      K. Yessad (July 2014): Move some variables.
!      F. Vana  30-Oct-2019: More precision to LSLHDQUAD
!      H Petithomme (May 2023): cleaning and fix printings
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMHSLMER,     ONLY : THSLMER
USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK

USE YOMLUN_IFSAUX,ONLY: NULOUT

! arp/ifs dependencies to be solved later
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX
LOGICAL           ,INTENT(IN)    :: LDEQMER
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLHDEPSH
TYPE(THSLMER)     ,INTENT(INOUT) :: YDHSLMER
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGLGLO, IU, JGL
LOGICAL :: LLP
REAL(KIND=JPRD) :: ZD1, ZD2, ZD3, ZD4, ZD5, ZD6, Z2E

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUHSLMER',0,ZHOOK_HANDLE)
!    -------------------------------------------------------------------

! Allocations:
ALLOCATE(YDHSLMER%RIPI(KGLN:KGLX,3))
ALLOCATE(YDHSLMER%RSLD(KGLN:KGLX,3))
ALLOCATE(YDHSLMER%RSLDW(3,3,KGLN:KGLX))
ALLOCATE(YDHSLMER%R3DTW(3,3,KGLN:KGLX))

ASSOCIATE(YDCSGLEG=>YDGEOMETRY%YRCSGLEG)
ASSOCIATE(NDGLG=>YDGEOMETRY%YRDIM%NDGLG,   R3DTW=>YDHSLMER%R3DTW, RIPI=>YDHSLMER%RIPI, RSLD=>YDHSLMER%RSLD,   &
& RSLDW=>YDHSLMER%RSLDW,   NFRSTLOFF=>YDGEOMETRY%YRMP%NFRSTLOFF)

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IF (LLP) THEN
  WRITE(IU,9) 'RIPI     ',SIZE(RIPI),SHAPE(RIPI)
  WRITE(IU,9) 'RSLD     ',SIZE(RSLD),SHAPE(RSLD)
  WRITE(IU,9) 'RSLDW    ',SIZE(RSLDW),SHAPE(RSLDW)
  WRITE(IU,9) 'R3DTW    ',SIZE(R3DTW),SHAPE(R3DTW)
ENDIF

Z2E = 2._JPRD*PSLHDEPSH

! set-up:
IF(LDEQMER) THEN

  ! Meridian spacing is regular.

  DO JGL= KGLN,KGLX
    IGLGLO=JGL+NFRSTLOFF
    ! * RIPI arrays
    RIPI(JGL,1)=-1.0_JPRD
    RIPI(JGL,2)= 1.0_JPRD
    RIPI(JGL,3)=-1.0_JPRD

    ! * RSLD arrays
    RSLD(JGL,1)= 0.25_JPRB
    RSLD(JGL,2)= 0.25_JPRB
    RSLD(JGL,3)=-0.25_JPRB

    ! remark: different from CUBICSLD(...,Z2E)
    RSLDW(1,1,JGL)=1.0_JPRB-2.0_JPRB*PSLHDEPSH
    RSLDW(1,2,JGL)=PSLHDEPSH
    RSLDW(1,3,JGL)=0.0_JPRB
    RSLDW(2,1,JGL)=PSLHDEPSH
    RSLDW(2,2,JGL)=1.0_JPRB-2.0_JPRB*PSLHDEPSH
    RSLDW(2,3,JGL)=0.0_JPRB
    RSLDW(3,1,JGL)=0.0_JPRB
    RSLDW(3,2,JGL)=PSLHDEPSH
    RSLDW(3,3,JGL)=1.0_JPRB

    ! R3DTW = RSLDW with PSLHDEPSH=.5
    R3DTW(1,1,JGL)=0.0_JPRB
    R3DTW(1,2,JGL)=0.5_JPRB
    R3DTW(1,3,JGL)=0.0_JPRB
    R3DTW(2,1,JGL)=0.5_JPRB
    R3DTW(2,2,JGL)=0.0_JPRB
    R3DTW(2,3,JGL)=0.0_JPRB
    R3DTW(3,1,JGL)=0.0_JPRB
    R3DTW(3,2,JGL)=0.5_JPRB
    R3DTW(3,3,JGL)=1.0_JPRB
  ENDDO ! JGL

ELSE

  ! Meridian spacing is irregular and meridian coordinate is computational space latitude.
  DO JGL= KGLN,KGLX
    IGLGLO=JGL+NFRSTLOFF

    IF(IGLGLO >= 0.AND.IGLGLO <= NDGLG) THEN
      ! assumes that ndgsag <= -1 and ndgeng >= ndglg+2

      ! * RIPI arrays
      ZD1=REAL(YDCSGLEG%RLATIG(IGLGLO-1),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO),JPRD)
      ZD2=REAL(YDCSGLEG%RLATIG(IGLGLO-1),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO+1),JPRD)
      ZD3=REAL(YDCSGLEG%RLATIG(IGLGLO-1),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO+2),JPRD)
      ZD4=REAL(YDCSGLEG%RLATIG(IGLGLO  ),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO+1),JPRD)
      ZD5=REAL(YDCSGLEG%RLATIG(IGLGLO  ),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO+2),JPRD)
      ZD6=REAL(YDCSGLEG%RLATIG(IGLGLO+1),JPRD)-REAL(YDCSGLEG%RLATIG(IGLGLO+2),JPRD)

      CALL CUBICLAGRANGEREGNODE(RIPI(JGL,:),ZD1,ZD2,ZD3,ZD4,ZD5,ZD6)

      CALL CUBICLAGRANGE(RSLD(JGL,:),ZD1,ZD2,ZD4,ZD5,ZD6)

      CALL CUBICSLD(RSLDW(:,:,JGL),ZD1,ZD2,ZD4,ZD5,ZD6,Z2E)

      CALL CUBICSLD(R3DTW(:,:,JGL),ZD1,ZD2,ZD4,ZD5,ZD6,1._JPRD)
    ENDIF ! IGLGLO
  ENDDO ! JGL

ENDIF ! LDEQMER

IF (LLP) THEN
  WRITE(NULOUT,"('RIPI(:,1):'/,10(X,G20.13))") RIPI(:,1)
  WRITE(NULOUT,"('RIPI(:,2):'/,10(X,G20.13))") RIPI(:,2)
  WRITE(NULOUT,"('RIPI(:,3):'/,10(X,G20.13))") RIPI(:,3)
  WRITE(NULOUT,"('RSLD(:,1):'/,10(X,G20.13))") RSLD(:,1)
  WRITE(NULOUT,"('RSLD(:,2):'/,10(X,G20.13))") RSLD(:,2)
  WRITE(NULOUT,"('RSLD(:,3):'/,10(X,G20.13))") RSLD(:,3)
  WRITE(NULOUT,"('RSLDW(1,1,:):'/,10(X,G20.13))") RSLDW(1,1,:)
  WRITE(NULOUT,"('RSLDW(2,1,:):'/,10(X,G20.13))") RSLDW(2,1,:)
  WRITE(NULOUT,"('RSLDW(3,1,:):'/,10(X,G20.13))") RSLDW(3,1,:)
  WRITE(NULOUT,"('RSLDW(1,2,:):'/,10(X,G20.13))") RSLDW(1,2,:)
  WRITE(NULOUT,"('RSLDW(2,2,:):'/,10(X,G20.13))") RSLDW(2,2,:)
  WRITE(NULOUT,"('RSLDW(3,2,:):'/,10(X,G20.13))") RSLDW(3,2,:)
  WRITE(NULOUT,"('RSLDW(1,3,:):'/,10(X,G20.13))") RSLDW(1,3,:)
  WRITE(NULOUT,"('RSLDW(2,3,:):'/,10(X,G20.13))") RSLDW(2,3,:)
  WRITE(NULOUT,"('RSLDW(3,3,:):'/,10(X,G20.13))") RSLDW(3,3,:)
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!    -------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUHSLMER',1,ZHOOK_HANDLE)
CONTAINS
  SUBROUTINE CUBICLAGRANGEREGNODE(PC,D01,D02,D03,D12,D13,D23)
    REAL(KIND=JPRD),INTENT(IN) :: D01,D02,D03,D12,D13,D23
    REAL(KIND=JPRD),INTENT(OUT) :: PC(:)

    PC(1) = -1/(D01*D12*D13)
    PC(2) = 1/(D02*D12*D23)
    PC(3) = -1/(D03*D13*D23)
  END SUBROUTINE CUBICLAGRANGEREGNODE

  SUBROUTINE CUBICLAGRANGE(PC,D01,D02,D12,D13,D23)
    REAL(KIND=JPRD),INTENT(IN) :: D01,D02,D12,D13,D23
    REAL(KIND=JPRB),INTENT(OUT) :: PC(:)

    REAL(KIND=JPRD) :: ZZ

    ZZ = D01*D02+D13*D23
    PC(1)=(D02-D23)*D12/ZZ
    PC(2)=(D13-D01)*D12/ZZ
    PC(3)=-D12**2/ZZ
  END SUBROUTINE CUBICLAGRANGE

  SUBROUTINE CUBICSLD(PC,D01,D02,D12,D13,D23,ZEPS)
    REAL(KIND=JPRD),INTENT(IN) :: D01,D02,D12,D13,D23,ZEPS
    REAL(KIND=JPRB),INTENT(OUT) :: PC(3,3)

    PC(1,1) = 1-ZEPS*D12/D01
    PC(1,2) = ZEPS*D12/D13
    PC(1,3) = 0
    PC(2,1) = ZEPS*D12/D02
    PC(2,2) = 1-ZEPS*D12/D23
    PC(2,3) = 0
    PC(3,1) = 0
    PC(3,2) = ZEPS*D12**2/(D13*D23)
    PC(3,3) = 1
  END SUBROUTINE CUBICSLD
END SUBROUTINE SUHSLMER
