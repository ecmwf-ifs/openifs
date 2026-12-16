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

SUBROUTINE SI_MXPTCONEW(KM,KSMAX,KFLEV,KFLSUR,PF,PALPHA,PDENIM,&
 & PEPSI,PIN,POU)  

!**** *SI_MXPTCO* - Complex multiplication by a penta-diagonal matrix
!                   the only non-zero diagonals of which are:
!                   - the main diagonal.
!                   - the lower second diagonal.
!                   - the upper second diagonal.

!     Purpose.
!     --------
!       This routine is called in the SI scheme (NH model)
!       Y(n) = K0(n) * X(n) + KM2(n) * X(n-2) + KP2(n) * X(n+2)

!       1/ The complex (diagonal) coefficients K0, KM2, KP2
!          are computed from input values.
!       2/ The matrix multiplication itself is done.


!**   Interface.
!     ----------
!        *CALL* *SI_MXPTCO(...)

!        Explicit arguments :
!        --------------------
!         KM          - Zonal wavenumber                            (input)
!         KSMAX       - Truncation limit                            (input)
!         KFLEV       - Number of levels                            (input)
!         KFLSUR      - Surdimension corresponding to KFLEV         (input)
!         PF          - Help constant (2*OMEGA*BETA*DT)             (input)
!         PALPHA      - Help array                                  (input)
!         PDENIM      - Help array                                  (input)
!         PEPSI       - Help array                                  (input)
!         PIN         - known vector.                               (input)
!         POU         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP)

!     Modifications.
!     --------------
!        Oct. 2012, G. Mozdzynski: OMP optimisations and remove LDVECHOR 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PF
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPHA(KM:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDENIM(KM:KSMAX+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEPSI(KM:KSMAX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(2,KM:KSMAX,KFLSUR) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POU(2,KM:KSMAX,KFLSUR) 

!      ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JN

REAL(KIND=JPRB) :: ZN, ZNDEN2, ZNM1, ZNP1, ZNP2, ZF2

REAL(KIND=JPRB) :: ZALPHA(KM-1:KSMAX+1)
REAL(KIND=JPRB) :: ZDENIM(KM-1:KSMAX+1)
REAL(KIND=JPRB) :: ZEPSI(KM:KSMAX+1)

REAL(KIND=JPRB) :: ZREK0(KM:KSMAX)
REAL(KIND=JPRB) :: ZIMK0(KM:KSMAX)
REAL(KIND=JPRB) :: ZREKM2(KM:KSMAX)
REAL(KIND=JPRB) :: ZIMKM2(KM:KSMAX)
REAL(KIND=JPRB) :: ZREKP2(KM:KSMAX)
REAL(KIND=JPRB) :: ZIMKP2(KM:KSMAX)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SI_MXPTCONEW',0,ZHOOK_HANDLE)

!      ----------------------------------------------------------------

!*       1.    COMPUTE COEFFICIENTS K0, KM2, KP2.
!              ----------------------------------

ZF2=PF*PF

ZALPHA(KM-1)=0.0_JPRB
ZALPHA(KM:KSMAX+1)=PALPHA(KM:KSMAX+1)

ZDENIM(KM-1)=0.0_JPRB
ZDENIM(KM:KSMAX+1)=PDENIM(KM:KSMAX+1)

ZEPSI(KM:KSMAX)=PEPSI(KM:KSMAX)
ZEPSI(KSMAX+1)=0.0_JPRB

ZREK0(:)=0.0_JPRB
ZIMK0(:)=0.0_JPRB
ZREKM2(:)=0.0_JPRB
ZIMKM2(:)=0.0_JPRB
ZREKP2(:)=0.0_JPRB
ZIMKP2(:)=0.0_JPRB

! * Real part and imaginary part of K0:

DO JN=KM,KSMAX
  ZN=REAL(JN,JPRB)
  ZNDEN2=MAX(1._JPRB,ZN*ZN)
  ZNM1=REAL(JN-1,JPRB)
  ZNP1=REAL(JN+1,JPRB)
  ZNP2=REAL(JN+2,JPRB)
  ZREK0(JN)=ZF2* &
   & (ZDENIM(JN-1)*ZEPSI(JN)*ZEPSI(JN)*ZNM1*ZNP1/ZNDEN2 &
   & + ZDENIM(JN+1)*ZEPSI(JN+1)*ZEPSI(JN+1)*ZN*ZNP2/(ZNP1*ZNP1) )
  ZIMK0(JN)= - ZALPHA(JN) + ZF2* &
   & (ZALPHA(JN-1)*ZDENIM(JN-1)*ZEPSI(JN)*ZEPSI(JN)*ZNM1*ZNP1/ZNDEN2 &
   & + ZALPHA(JN+1)*ZDENIM(JN+1)*ZEPSI(JN+1)*ZEPSI(JN+1)*ZN*ZNP2/(ZNP1*ZNP1) )
ENDDO

! * Real part and imaginary part of KM2:
DO JN=KM+2,KSMAX
  ZNM1=REAL(JN-1,JPRB)
  ZNP1=REAL(JN+1,JPRB)
  ZREKM2(JN)=ZF2*ZDENIM(JN-1)*ZEPSI(JN)*ZEPSI(JN-1)*ZNP1/ZNM1
  ZIMKM2(JN)=ZALPHA(JN-1)*ZREKM2(JN)
ENDDO

! * Real part and imaginary part of KP2:
DO JN=KM,KSMAX-2
  ZN=REAL(JN,JPRB)
  ZNP2=REAL(JN+2,JPRB)
  ZREKP2(JN)=ZF2*ZDENIM(JN+1)*ZEPSI(JN+1)*ZEPSI(JN+2)*ZN/ZNP2
  ZIMKP2(JN)=ZALPHA(JN+1)*ZREKP2(JN)
ENDDO

!       ----------------------------------------------------------------

!*       2.    MATRIX MULTIPLICATION
!              ---------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JLEV)
DO JLEV=1,KFLSUR
  DO JN=KM,KSMAX
    POU(1:2,JN,JLEV)=0.0_JPRB
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! Vectorisation on JN:

! * Add main diagonal terms:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JLEV)
DO JLEV=1,KFLEV
  DO JN=KM,KSMAX
    POU(1,JN,JLEV)=POU(1,JN,JLEV) &
     & +ZREK0(JN)*PIN(1,JN,JLEV)-ZIMK0(JN)*PIN(2,JN,JLEV)
    POU(2,JN,JLEV)=POU(2,JN,JLEV) &
     & +ZIMK0(JN)*PIN(1,JN,JLEV)+ZREK0(JN)*PIN(2,JN,JLEV)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! * Add lower non-zero diagonal terms:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JLEV)
DO JLEV=1,KFLEV
  DO JN=KM+2,KSMAX
    POU(1,JN,JLEV)=POU(1,JN,JLEV) &
     & +ZREKM2(JN)*PIN(1,JN-2,JLEV)-ZIMKM2(JN)*PIN(2,JN-2,JLEV)
    POU(2,JN,JLEV)=POU(2,JN,JLEV) &
     & +ZIMKM2(JN)*PIN(1,JN-2,JLEV)+ZREKM2(JN)*PIN(2,JN-2,JLEV)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

  ! * Add upper non-zero diagonal terms:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JLEV)
DO JLEV=1,KFLEV
  DO JN=KM,KSMAX-2
    POU(1,JN,JLEV)=POU(1,JN,JLEV) &
     & +ZREKP2(JN)*PIN(1,JN+2,JLEV)-ZIMKP2(JN)*PIN(2,JN+2,JLEV)
    POU(2,JN,JLEV)=POU(2,JN,JLEV) &
     & +ZIMKP2(JN)*PIN(1,JN+2,JLEV)+ZREKP2(JN)*PIN(2,JN+2,JLEV)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

! * Reset to zero the imaginary part of POU for KM=0:
IF (KM == 0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JN,JLEV)
  DO JLEV=1,KFLEV
    DO JN=0,KSMAX
      POU(2,JN,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!       ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SI_MXPTCONEW',1,ZHOOK_HANDLE)
END SUBROUTINE SI_MXPTCONEW

