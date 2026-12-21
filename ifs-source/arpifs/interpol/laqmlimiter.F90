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

SUBROUTINE LAQMLIMITER(YDVETA,LDQM3DCONS,KSLB1,KPROMA,KST,KEND,KFLEV, &
 &                   KFLDN,KFLDX,KL0,PXSL,PXF)

! Purpose :
! -------
!   LAQMLIMITER - "aposteriori" quasi-monotone limiter for cubic-lagrange interpolation: 
!            Limits pre-computed PXF by surounding gp values. Final value never
!            exceeds min/max of surounding values and is contained in the interval
!            defined by the linear, cubic interpolated values. 
!            An option exists to distributed in excess/deficit in the vertical
!            improving thus mass conservation which resembles a vertical version of the ILMC limiter
!            by Sorensen et al, GMD 2013
!

! Interface :
! ---------
!   INPUT:
!     YDVETA - defining the vertical coordinate: eta
!     LDQM3DCONS - Bermejo & Staniforth quasi-monotone limiter + ILMC in the vertical
!     KSLB1  - horizontal dimension for grid-point quantities
!     KPROMA  - horizontal dimension for interpolation point quantities
!     KST     - first element of arrays where computations are performed
!     KEND   - depth of work
!     KFLEV   - vertical dimension
!     KFLDN   - number of the first field
!     KFLDX   - number of the last field
!     KL0     - indices of the four western points of the 16 point
!               interpolation grid
!     PXSL    - quantity to be quasi-monotically limited 
!   OUTPUT:
!     PXF     - final limited interpolated variable

! Externals :
! ---------
!   None.

! Method :
! ------
!   Based on Bermejo, Staniforth MWR 1992, Vol. 20.

! Reference :
! ---------

! Author :
! ------
!   -Feb-2014 M. Diamantakis

! Modifications :
! -------------
! O. Marsden April 2017 : remove dependency on YOM_YGFL by passing in LDQM3DCONS as argument
! F. Vana   27-May-2020 : Simplified & use of precomputed (SP safe) RDETAR array
! M. Diamantakis May 2024: Improvement of LQM3DCONS options to bring it closer to ILMC limiter.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB     ,JPIB
USE YOMVERT  , ONLY : TVETA
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK, JPHOOK
!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVETA)       ,INTENT(IN)    :: YDVETA
LOGICAL           ,INTENT(IN)    :: LDQM3DCONS
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KSLB1*(KFLDX-KFLDN+1))
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXF(KPROMA,KFLEV)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIB) :: IV1L1, IV1L2, IV2L1, IV2L2
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZRVETA
REAL(KIND=JPRB) :: ZF111, ZF112, ZF121, ZF122
REAL(KIND=JPRB) :: ZF211, ZF212, ZF221, ZF222
REAL(KIND=JPRB) :: ZMIN, ZMAX, ZDMAX, ZDMIN, ZXF
REAL(KIND=JPRB) :: ZSURPL(KPROMA)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAQMLIMITER',0,ZHOOK_HANDLE)
!------------------------------------------------------------------------------

! offsets for getting values on interpolation stencil
!------------------------------------------------------------------------------
!  At LEV k=0,1,2,3, latitude line m:
!    KL0(,,m)+IVkL0: western-most from d.p. lev k point
!    KL0(,,m)+IVkL1: nearest western from d.p. NE lev k point
!    KL0(,,m)+IVkL2: nearest eastern from d.p. SW lev k point
!    KL0(,,m)+IVkL3: eastern-most from d.p. lev k point
!------------------------------------------------------------------------------
IV1L1=1+KSLB1
IV1L2=2+KSLB1
IV2L1=IV1L1+KSLB1
IV2L2=IV1L2+KSLB1
!------------------------------------------------------------------------------
! 8 point quasi-monotone correction (Bermejo & Staniforth)
!   with conservation (when activated)
!------------------------------------------------------------------------------
IF (LDQM3DCONS ) THEN    
  ZSURPL(:)=0.0_JPRB
ENDIF

DO JLEV=1,KFLEV
  IF (JLEV==KFLEV) THEN
    ZRVETA=1.0_JPRB
  ELSE
    ZRVETA=(YDVETA%VETAH(JLEV)-YDVETA%VETAH(JLEV-1))/(YDVETA%VETAH(JLEV+1)-YDVETA%VETAH(JLEV))
  ENDIF
  DO JROF=KST,KEND
! compute surounding point values
    ZF111=PXSL(KL0(JROF,JLEV,1)+IV1L1) ! level above d.p. NW point
    ZF211=PXSL(KL0(JROF,JLEV,1)+IV1L2) ! level above d.p. NE point
    ZF121=PXSL(KL0(JROF,JLEV,2)+IV1L1) ! level above d.p. SW point
    ZF221=PXSL(KL0(JROF,JLEV,2)+IV1L2) ! level above d.p. SE point
    ZF112=PXSL(KL0(JROF,JLEV,1)+IV2L1) ! level below d.p. NW point
    ZF212=PXSL(KL0(JROF,JLEV,1)+IV2L2) ! level below d.p. NE point
    ZF122=PXSL(KL0(JROF,JLEV,2)+IV2L1) ! level below d.p. SW point
    ZF222=PXSL(KL0(JROF,JLEV,2)+IV2L2) ! level below d.p. SE point
! compute local min/max
    ZMIN=MIN(ZF111,ZF211,ZF121,ZF221,ZF112,ZF212,ZF122,ZF222)
    ZMAX=MAX(ZF111,ZF211,ZF121,ZF221,ZF112,ZF212,ZF122,ZF222)
! limit & store surplus
    ZXF=PXF(JROF,JLEV)
    IF (LDQM3DCONS ) ZXF=ZXF+ZSURPL(JROF)
    PXF(JROF,JLEV)=MAX(ZMIN,MIN(ZMAX,ZXF))
    IF (LDQM3DCONS ) THEN    
       ZDMAX=MAX(ZXF,ZMAX) - ZMAX
       ZDMIN=MIN(ZXF,ZMIN) - ZMIN
       IF(ABS(ZDMAX) >= ABS(ZDMIN)) THEN 
          ZSURPL(JROF)=ZDMAX*ZRVETA
       ELSE
          ZSURPL(JROF)=ZDMIN*ZRVETA
       ENDIF
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('LAQMLIMITER',1,ZHOOK_HANDLE)

END SUBROUTINE LAQMLIMITER

