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
SUBROUTINE LAITRI(KSLB1,KPROMA,KST,KEND,KFLEV,KFLDN,KFLDX,KQM,CDTYPE,PDLAT,PCLA,&
 & PDLO,PCLO,KL0,PVINTW,PXSL,PXF,PDETAH)

! Purpose :
! -------
!   LAITRI - semi-Lagrangian scheme: tri-dimensional 32-point
!   interpolations (with optional quasi-monotonic treatment). Type of high
!   order interpolator fully controlled by weights, low order
!   interpolator always linear.

! Interface :
! ---------
!   INPUT:
!     KSLB1  - horizontal dimension for grid-point quantities
!     KPROMA  - horizontal dimension for interpolation point quantities
!     KST     - first element of arrays where computations are performed
!     KEND   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     KQM     - index of monotonicity
!              -2: Bermejo, Staniforth MWR 1992, Vol. 20, with conservative adjustment in the vertical for tracers
!              -1: Bermejo, Staniforth MWR 1992, Vol. 20.
!               0: not monotonous interpolation
!               1: horizontally quasi-monotonous interpolation
!               2: quasi-monotonous interpolation
!               3: vertically quasi-monotonous interpolation
!     PDLAT   - distance for horizontal linear interpolations in latitude
!     PCLA    - weights for horizontal cubic interpolations in latitude
!     PDLO    - distances for horizontal linear interpolations
!               in longitude (latitude rows 0, 1, 2, 3)
!     PCLO    - weights for horizontal cubic interpolations in longitude 
!               (latitude rows 1, 2)
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     PVINTW  - weights for cubic vertical interpolation
!     PXSL    - quantity to be interpolated
!     PDETAH (OPTIONAL) - VDETAH (vertical coordinate related par)
!   OUTPUT:
!     PXF     - interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   See documentation.

! Reference :
! ---------

! Author :
! ------
!   ??-Feb-1992 K. Yessad, after the subroutine LAGINT3 written by
!   Maurice Imbard, Alain Craplet and Michel Rochas,
!   Meteo-France, CNRM/GMAP.

! Modifications :
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning.
!   30-Jun-2008 J. Masek   High order interpolator fully driven by weights,
!     computation of all weights moved to (E)LASCAW.
!   03-Sep-2008 K. Yessad  Merge QM with not-QM version.
!   R. El Khatib 07-08-2009 Optimisation directive for NEC
!   09-Nov-2009 F. Vana Split to scalar and vector alternatives.
!   26-Jan-2010 R. El Khatib Fix optimisation directives for NEC
!   08-Sep-2014 R. El Khatib Cleaning + use vector code if not rs6k
!   K. Yessad (July 2014): Move some variables.
!   23-Jun-2014 J. Hague: Select "Vector" alternative  for Cray
!   F. Vana   21-Nov-2017: option KQM = 3 (useful for trajectory research in NL)
!   F. Vana    1-Jun-2020: option KQM = -1 (inlined LAQMLIMITER)
!   H Petithomme (Dec 2020): optimisation for scalar code
!   R. El Khatib 23-Feb-2023 Portability fix for NEC Sx-Aurora : remove an elemental attribute and
!                            re-instate compiler directives
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,JPIB,JPRB  
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK, JPHOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KQM
CHARACTER(LEN=*),INTENT(IN)      :: CDTYPE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMA,KFLEV,3,2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KSLB1*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXF(KPROMA,KFLEV)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PDETAH(0:KFLEV)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIB) :: IV0L1, IV0L2, IV1L0, IV1L1, IV1L2, IV1L3, &
 & IV2L0, IV2L1, IV2L2, IV2L3, IV3L1, IV3L2
INTEGER(KIND=JPIM) :: JLEV,JROF
LOGICAL :: LQMH,LQMV,LQM0
REAL(KIND=JPRB) :: ZZF111, ZZF112, ZZF121, ZZF122
REAL(KIND=JPRB) :: ZZF211, ZZF212, ZZF221, ZZF222
REAL(KIND=JPRB) :: ZZ0, ZZ1, ZZ2, ZZ3
REAL(KIND=JPRB) :: ZZ01, ZZ02, ZZ10, ZZ11, ZZ12, ZZ13
REAL(KIND=JPRB) :: ZZ20, ZZ21, ZZ22, ZZ23, ZZ31, ZZ32
REAL(KIND=JPRB) :: ZF111, ZF112, ZF121, ZF122
REAL(KIND=JPRB) :: ZF211, ZF212, ZF221, ZF222
REAL(KIND=JPRB) :: ZX, Z0, Z1, Z2, Z3
REAL(KIND=JPRB) :: ZMIN, ZMAX, ZDMIN, ZDMAX
REAL(KIND=JPRB) :: Z01(KPROMA), Z02(KPROMA)
REAL(KIND=JPRB) :: Z10(KPROMA), Z11(KPROMA), Z12(KPROMA), Z13(KPROMA)
REAL(KIND=JPRB) :: Z20(KPROMA), Z21(KPROMA), Z22(KPROMA), Z23(KPROMA)
REAL(KIND=JPRB) :: Z31(KPROMA), Z32(KPROMA)

! Bermejo & Staniforth fixer
REAL(KIND=JPRB) :: ZF(8),ZXF
REAL(KIND=JPRB) :: ZSURPL(KPROMA)
REAL(KIND=JPRB) :: ZRVETA(KFLEV)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "lainterpol.func.h"
#include "abor1.intfb.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAITRI',0,ZHOOK_HANDLE)

! LQM options:
! - LQMV: px values bound to 2 central pxsl values in vertical interp
! - LQMH: px values bound to 2 central pxsl values in horizontal (lat/long) interps
! - LQM0: px values bound to 0 at lowest, after all 3 unlimited interps

LQMH = KQM == 1.OR.KQM == 2
LQMV = KQM == 2.OR.KQM == 3
LQM0 = KQM >= 4

! offsets for getting values on interpolation stencil
IV0L1=1
IV0L2=2
IV1L0=  KSLB1
IV1L1=1+KSLB1
IV1L2=2+KSLB1
IV1L3=3+KSLB1
IV2L0=IV1L0+KSLB1
IV2L1=IV1L1+KSLB1
IV2L2=IV1L2+KSLB1
IV2L3=IV1L3+KSLB1
IV3L1=IV2L1+KSLB1
IV3L2=IV2L2+KSLB1

IF (CDTYPE=='SCALAR') THEN
  ! 32-point interpolations
  DO JLEV=1,KFLEV
    ! optim: prefetch helps only when precisely targeted
#ifdef __INTEL_COMPILER
    DO JROF=KST,KEND,4
      ! Uniques prefetches for the loops to L2
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,1)),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,2)),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,1)+IV3L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,2)+IV3L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,0)+IV1L1),2)
      !CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,1)+IV1L1),2)
      !CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,2)+IV1L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,3)+IV1L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,0)+IV2L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,1)+IV2L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,2)+IV2L1),2)
      CALL MM_PREFETCH(PXSL(KL0(JROF,JLEV,3)+IV2L1),2)
    ENDDO
#endif

    ! First loop
    ! interpolations in longitude
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ! interpolations in longitude, stencil level 0
      ZX=PXSL(KL0(JROF,JLEV,1)+IV0L1)
      Z10(JROF)=ZX+PDLO(JROF,JLEV,1)*(PXSL(KL0(JROF,JLEV,1)+IV0L2)-ZX)
      ZX=PXSL(KL0(JROF,JLEV,2)+IV0L1)
      Z20(JROF)=ZX+PDLO(JROF,JLEV,2)*(PXSL(KL0(JROF,JLEV,2)+IV0L2)-ZX)
      ! interpolations in longitude, stencil level 1
      ZX=PXSL(KL0(JROF,JLEV,0)+IV1L1)
      Z01(JROF)=ZX+PDLO(JROF,JLEV,0)*(PXSL(KL0(JROF,JLEV,0)+IV1L2)-ZX)
    ENDDO
    ! Second loop
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ZX=PXSL(KL0(JROF,JLEV,1)+IV1L0)
      ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
      ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
      Z11(JROF)=ZX &
        & +PCLO(JROF,JLEV,1,1)*(ZF111-ZX) &
        & +PCLO(JROF,JLEV,2,1)*(ZF211-ZX) &
        & +PCLO(JROF,JLEV,3,1)*(PXSL(KL0(JROF,JLEV,1)+IV1L3)-ZX)
      IF (LQMH) THEN
        ! bound Z11:
        ZMIN=FMINJ(ZF111,ZF211)
        ZMAX=FMAXJ(ZF111,ZF211)
        Z11(JROF)=FMAXJ(ZMIN,FMINJ(ZMAX,Z11(JROF)))
      ENDIF
    ENDDO
    ! Third loop
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
       ZX=PXSL(KL0(JROF,JLEV,2)+IV1L0)
       ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
       ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
       Z21(JROF)=ZX &
        & +PCLO(JROF,JLEV,1,2)*(ZF121-ZX) &
        & +PCLO(JROF,JLEV,2,2)*(ZF221-ZX) &
        & +PCLO(JROF,JLEV,3,2)*(PXSL(KL0(JROF,JLEV,2)+IV1L3)-ZX)
       IF (LQMH) THEN
         ! bound Z21:
         ZMIN=FMINJ(ZF121,ZF221)
         ZMAX=FMAXJ(ZF121,ZF221)
         Z21(JROF)=FMAXJ(ZMIN,FMINJ(ZMAX,Z21(JROF)))
       ENDIF
    ENDDO
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ZX=PXSL(KL0(JROF,JLEV,3)+IV1L1)
      Z31(JROF)=ZX+PDLO(JROF,JLEV,3)*(PXSL(KL0(JROF,JLEV,3)+IV1L2)-ZX)
      ! interpolations in longitude, stencil level 2
      ZX=PXSL(KL0(JROF,JLEV,0)+IV2L1)
      Z02(JROF)=ZX+PDLO(JROF,JLEV,0)*(PXSL(KL0(JROF,JLEV,0)+IV2L2)-ZX)
    ENDDO
    ! Fifth loop
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ZX=PXSL(KL0(JROF,JLEV,1)+IV2L0)
      ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
      ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
      Z12(JROF)=ZX &
       & +PCLO(JROF,JLEV,1,1)*(ZF112-ZX) &
       & +PCLO(JROF,JLEV,2,1)*(ZF212-ZX) &
       & +PCLO(JROF,JLEV,3,1)*(PXSL(KL0(JROF,JLEV,1)+IV2L3)-ZX)
      IF (LQMH) THEN
        ! bound Z12:
        ZMIN=FMINJ(ZF112,ZF212)
        ZMAX=FMAXJ(ZF112,ZF212)
        Z12(JROF)=FMAXJ(ZMIN,FMINJ(ZMAX,Z12(JROF)))
      ENDIF
    ENDDO
    ! Sixth loop
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ZX=PXSL(KL0(JROF,JLEV,2)+IV2L0)
      ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
      ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)
      Z22(JROF)=ZX &
       & +PCLO(JROF,JLEV,1,2)*(ZF122-ZX) &
       & +PCLO(JROF,JLEV,2,2)*(ZF222-ZX) &
       & +PCLO(JROF,JLEV,3,2)*(PXSL(KL0(JROF,JLEV,2)+IV2L3)-ZX)
      IF (LQMH) THEN
        ! bound Z22:
        ZMIN=FMINJ(ZF122,ZF222)
        ZMAX=FMAXJ(ZF122,ZF222)
        Z22(JROF)=FMAXJ(ZMIN,FMINJ(ZMAX,Z22(JROF)))
      ENDIF
    ENDDO
    ! Seventh loop
    !DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ZX=PXSL(KL0(JROF,JLEV,3)+IV2L1)
      Z32(JROF)=ZX+PDLO(JROF,JLEV,3)*(PXSL(KL0(JROF,JLEV,3)+IV2L2)-ZX)
      ! interpolations in longitude, stencil level 3
      ZX=PXSL(KL0(JROF,JLEV,1)+IV3L1)
      Z13(JROF)=ZX+PDLO(JROF,JLEV,1)*(PXSL(KL0(JROF,JLEV,1)+IV3L2)-ZX)
      ZX=PXSL(KL0(JROF,JLEV,2)+IV3L1)
      Z23(JROF)=ZX+PDLO(JROF,JLEV,2)*(PXSL(KL0(JROF,JLEV,2)+IV3L2)-ZX)
    ENDDO
    ! Eighth loop
    DO JROF=KST,KEND
      ! interpolations in latitude, stencil levels 0, 1, 2, 3
      Z0=Z10(JROF)+PDLAT(JROF,JLEV)*(Z20(JROF)-Z10(JROF))
      Z1=Z01(JROF)+PCLA(JROF,JLEV,1)*(Z11(JROF)-Z01(JROF)) &
       & +PCLA(JROF,JLEV,2)*(Z21(JROF)-Z01(JROF)) &
       & +PCLA(JROF,JLEV,3)*(Z31(JROF)-Z01(JROF))
      Z2=Z02(JROF)+PCLA(JROF,JLEV,1)*(Z12(JROF)-Z02(JROF)) &
       & +PCLA(JROF,JLEV,2)*(Z22(JROF)-Z02(JROF)) &
       & +PCLA(JROF,JLEV,3)*(Z32(JROF)-Z02(JROF))
      Z3=Z13(JROF)+PDLAT(JROF,JLEV)*(Z23(JROF)-Z13(JROF))
      IF (LQMH) THEN
        ! bound Z1:
        ZMIN=FMINJ(Z11(JROF),Z21(JROF))
        ZMAX=FMAXJ(Z11(JROF),Z21(JROF))
        Z1=FMAXJ(ZMIN,FMINJ(ZMAX,Z1))
        ! bound Z2:
        ZMIN=FMINJ(Z12(JROF),Z22(JROF))
        ZMAX=FMAXJ(Z12(JROF),Z22(JROF))
        Z2=FMAXJ(ZMIN,FMINJ(ZMAX,Z2))
      ENDIF
      ! final interpolation in vertical
      PXF(JROF,JLEV)=Z0 &
       & +PVINTW(JROF,JLEV,1)*(Z1-Z0) &
       & +PVINTW(JROF,JLEV,2)*(Z2-Z0) &
       & +PVINTW(JROF,JLEV,3)*(Z3-Z0)
      IF (LQMV) THEN
        ! bound PXF:
        ZMIN=FMINJ(Z1,Z2)
        ZMAX=FMAXJ(Z1,Z2)
        PXF(JROF,JLEV)=FMAXJ(ZMIN,FMINJ(ZMAX,PXF(JROF,JLEV)))
      ENDIF
    ENDDO

    IF (LQM0) THEN
      DO JROF=KST,KEND
        PXF(JROF,JLEV) = FMAXJ(PXF(JROF,JLEV),0._JPRB)
      ENDDO
    ENDIF
  ENDDO
ELSEIF (CDTYPE == 'VECTOR') THEN
  ! Warning: Always make sure that compiler is moving
  !          the IF (KQM) blocks outside the loops.

  ! 32-point interpolations
  DO JLEV=1,KFLEV
    ! interpolations in longitude
!CDIR NODEP
!cdir gthreorder
!NEC$ ivdep
!NEC$ gather_reorder
!DIR$ PREFERVECTOR
    DO JROF=KST,KEND
      ! interpolations in longitude, stencil level 0
      ZZ10=PXSL(KL0(JROF,JLEV,1)+IV0L1)+PDLO(JROF,JLEV,1) &
       & *(PXSL(KL0(JROF,JLEV,1)+IV0L2)-PXSL(KL0(JROF,JLEV,1)+IV0L1))
      ZZ20=PXSL(KL0(JROF,JLEV,2)+IV0L1)+PDLO(JROF,JLEV,2) &
       & *(PXSL(KL0(JROF,JLEV,2)+IV0L2)-PXSL(KL0(JROF,JLEV,2)+IV0L1))
      ! interpolations in longitude, stencil level 1
      ZZ01=PXSL(KL0(JROF,JLEV,0)+IV1L1)+PDLO(JROF,JLEV,0) &
       & *(PXSL(KL0(JROF,JLEV,0)+IV1L2)-PXSL(KL0(JROF,JLEV,0)+IV1L1))
      ZZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1)
      ZZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2)
      ZZ11=PXSL(KL0(JROF,JLEV,1)+IV1L0) &
       & +PCLO(JROF,JLEV,1,1)*(ZZF111-PXSL(KL0(JROF,JLEV,1)+IV1L0)) &
       & +PCLO(JROF,JLEV,2,1)*(ZZF211-PXSL(KL0(JROF,JLEV,1)+IV1L0)) &
       & +PCLO(JROF,JLEV,3,1)* &
       & (PXSL(KL0(JROF,JLEV,1)+IV1L3)-PXSL(KL0(JROF,JLEV,1)+IV1L0))
      ZZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1)
      ZZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2)
      ZZ21=PXSL(KL0(JROF,JLEV,2)+IV1L0) &
       & +PCLO(JROF,JLEV,1,2)*(ZZF121-PXSL(KL0(JROF,JLEV,2)+IV1L0)) &
       & +PCLO(JROF,JLEV,2,2)*(ZZF221-PXSL(KL0(JROF,JLEV,2)+IV1L0)) &
       & +PCLO(JROF,JLEV,3,2)* &
       & (PXSL(KL0(JROF,JLEV,2)+IV1L3)-PXSL(KL0(JROF,JLEV,2)+IV1L0))
      ZZ31=PXSL(KL0(JROF,JLEV,3)+IV1L1)+PDLO(JROF,JLEV,3) &
       & *(PXSL(KL0(JROF,JLEV,3)+IV1L2)-PXSL(KL0(JROF,JLEV,3)+IV1L1))
      ! interpolations in longitude, stencil level 2
      ZZ02=PXSL(KL0(JROF,JLEV,0)+IV2L1)+PDLO(JROF,JLEV,0) &
       & *(PXSL(KL0(JROF,JLEV,0)+IV2L2)-PXSL(KL0(JROF,JLEV,0)+IV2L1))
      ZZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1)
      ZZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2)
      ZZ12=PXSL(KL0(JROF,JLEV,1)+IV2L0) &
       & +PCLO(JROF,JLEV,1,1)*(ZZF112-PXSL(KL0(JROF,JLEV,1)+IV2L0)) &
       & +PCLO(JROF,JLEV,2,1)*(ZZF212-PXSL(KL0(JROF,JLEV,1)+IV2L0)) &
       & +PCLO(JROF,JLEV,3,1)* &
       & (PXSL(KL0(JROF,JLEV,1)+IV2L3)-PXSL(KL0(JROF,JLEV,1)+IV2L0))
      ZZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1)
      ZZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2)
      ZZ22=PXSL(KL0(JROF,JLEV,2)+IV2L0) &
       & +PCLO(JROF,JLEV,1,2)*(ZZF122-PXSL(KL0(JROF,JLEV,2)+IV2L0)) &
       & +PCLO(JROF,JLEV,2,2)*(ZZF222-PXSL(KL0(JROF,JLEV,2)+IV2L0)) &
       & +PCLO(JROF,JLEV,3,2)* &
       & (PXSL(KL0(JROF,JLEV,2)+IV2L3)-PXSL(KL0(JROF,JLEV,2)+IV2L0))
      ZZ32=PXSL(KL0(JROF,JLEV,3)+IV2L1)+PDLO(JROF,JLEV,3) &
       & *(PXSL(KL0(JROF,JLEV,3)+IV2L2)-PXSL(KL0(JROF,JLEV,3)+IV2L1))
      ! interpolations in longitude, stencil level 3
      ZZ13=PXSL(KL0(JROF,JLEV,1)+IV3L1)+PDLO(JROF,JLEV,1) &
       & *(PXSL(KL0(JROF,JLEV,1)+IV3L2)-PXSL(KL0(JROF,JLEV,1)+IV3L1))
      ZZ23=PXSL(KL0(JROF,JLEV,2)+IV3L1)+PDLO(JROF,JLEV,2) &
       & *(PXSL(KL0(JROF,JLEV,2)+IV3L2)-PXSL(KL0(JROF,JLEV,2)+IV3L1))

      IF (LQMH) THEN
        ! bound ZZ11
        ZMIN=FMINJ(ZZF111,ZZF211)
        ZMAX=FMAXJ(ZZF111,ZZF211)
        ZZ11=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ11))
        ! bound ZZ21
        ZMIN=FMINJ(ZZF121,ZZF221)
        ZMAX=FMAXJ(ZZF121,ZZF221)
        ZZ21=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ21))
        ! bound ZZ12
        ZMIN=FMINJ(ZZF112,ZZF212)
        ZMAX=FMAXJ(ZZF112,ZZF212)
        ZZ12=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ12))
        ! bound ZZ22
        ZMIN=FMINJ(ZZF122,ZZF222)
        ZMAX=FMAXJ(ZZF122,ZZF222)
        ZZ22=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ22))
      ENDIF
  
      ! interpolations in latitude, stencil levels 0, 1, 2, 3
      ZZ0=ZZ10+PDLAT(JROF,JLEV)*(ZZ20-ZZ10)
      ZZ1=ZZ01+PCLA(JROF,JLEV,1)*(ZZ11-ZZ01) &
       & +PCLA(JROF,JLEV,2)*(ZZ21-ZZ01) &
       & +PCLA(JROF,JLEV,3)*(ZZ31-ZZ01)
      ZZ2=ZZ02+PCLA(JROF,JLEV,1)*(ZZ12-ZZ02) &
       & +PCLA(JROF,JLEV,2)*(ZZ22-ZZ02) &
       & +PCLA(JROF,JLEV,3)*(ZZ32-ZZ02)
      ZZ3=ZZ13+PDLAT(JROF,JLEV)*(ZZ23-ZZ13)
      IF (LQMH) THEN
        ! bound Z1:
        ZMIN=FMINJ(ZZ11,ZZ21)
        ZMAX=FMAXJ(ZZ11,ZZ21)
        ZZ1=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ1))
        ! bound Z2:
        ZMIN=FMINJ(ZZ12,ZZ22)
        ZMAX=FMAXJ(ZZ12,ZZ22)
        ZZ2=FMAXJ(ZMIN,FMINJ(ZMAX,ZZ2))
      ENDIF
      ! final interpolation in vertical
      PXF(JROF,JLEV)=ZZ0 &
       & +PVINTW(JROF,JLEV,1)*(ZZ1-ZZ0) &
       & +PVINTW(JROF,JLEV,2)*(ZZ2-ZZ0) &
       & +PVINTW(JROF,JLEV,3)*(ZZ3-ZZ0)  
      IF (LQMV) THEN
        ! bound PXF:
        ZMIN=FMINJ(ZZ1,ZZ2)
        ZMAX=FMAXJ(ZZ1,ZZ2)
        PXF(JROF,JLEV)=FMAXJ(ZMIN,FMINJ(ZMAX,PXF(JROF,JLEV)))
      ENDIF
    ENDDO

    IF (LQM0) THEN
      DO JROF=KST,KEND
        PXF(JROF,JLEV) = FMAXJ(PXF(JROF,JLEV),0._JPRB)
      ENDDO
    ENDIF
  ENDDO
ELSE
  CALL ABOR1 ('LAITRI: UNEXPECTED CDTYPE')
ENDIF

! 8 point quasi-monotone correction (Bermejo & Staniforth) with conservation

! Setup
IF (KQM == -2) THEN
  ! Consistency check with conservative adjustment  %TADY
  IF (PRESENT(PDETAH)) THEN
     ZRVETA(KFLEV)=1.0_JPRB
     DO JLEV=1,KFLEV-1
       ZRVETA(JLEV)=(PDETAH(JLEV)-PDETAH(JLEV-1))/(PDETAH(JLEV+1)-PDETAH(JLEV))
     ENDDO
  ELSE
    CALL ABOR1(' LAITRI : MISSING ARGUMENT PDETAH')
  ENDIF

  ! Initialization
  ZSURPL(KST:KEND)=0.0_JPRB
ENDIF

! Limiter
IF (KQM <= -1) THEN
  DO JLEV=1,KFLEV
    DO JROF=KST,KEND
      ! get surounding point values
      ZF(1)=PXSL(KL0(JROF,JLEV,1)+IV1L1) ! level above d.p. NW point
      ZF(2)=PXSL(KL0(JROF,JLEV,1)+IV1L2) ! level above d.p. NE point
      ZF(3)=PXSL(KL0(JROF,JLEV,2)+IV1L1) ! level above d.p. SW point
      ZF(4)=PXSL(KL0(JROF,JLEV,2)+IV1L2) ! level above d.p. SE point
      ZF(5)=PXSL(KL0(JROF,JLEV,1)+IV2L1) ! level below d.p. NW point
      ZF(6)=PXSL(KL0(JROF,JLEV,1)+IV2L2) ! level below d.p. NE point
      ZF(7)=PXSL(KL0(JROF,JLEV,2)+IV2L1) ! level below d.p. SW point
      ZF(8)=PXSL(KL0(JROF,JLEV,2)+IV2L2) ! level below d.p. SE point

      ! compute local min/max
      ZMIN=MINVAL(ZF(1:8))
      ZMAX=MAXVAL(ZF(1:8))

      ! limit and store the surplus
      IF (KQM==-2) THEN
        ZXF =PXF(JROF,JLEV) +ZSURPL(JROF)
      ELSE
        ZXF =PXF(JROF,JLEV)
      ENDIF
      PXF(JROF,JLEV)=FMAXJ(ZMIN,FMINJ(ZMAX,ZXF))

      IF (KQM==-2) THEN
        ZDMAX = 0._JPRB
        ZDMIN = 0._JPRB
        IF (ZXF > ZMAX) THEN
          ZDMAX = ZXF - ZMAX
        ENDIF
        IF (ZXF < ZMIN) THEN
          ZDMIN = ZXF - ZMIN
        ENDIF
        IF (ZDMAX >= ABS(ZDMIN)) THEN 
          ZSURPL(JROF)=ZDMAX*ZRVETA(JLEV)           
        ELSE
          ZSURPL(JROF)=ZDMIN*ZRVETA(JLEV)           
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('LAITRI',1,ZHOOK_HANDLE)
END SUBROUTINE LAITRI
