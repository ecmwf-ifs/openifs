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

SUBROUTINE GPPSIMRX(KPROMA,KSTART,KPROF,KFLEV,PHSIMR,PSIMR,PGEO,POROG,PSIMRX)

USE PARKIND1, ONLY : JPIM,  JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST  , ONLY : RG

!**** *GPPRECHOT*  - Compute Maximum of Simulated Reflectivities -

!     PURPOSE.
!     --------
!        Compute maximum of reflectivities under a height of PHSIMR (m) 
!**   INTERFACE.
!     ----------
!       *CALL* *GPPSIMRX*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        KPROMA    : Horizontal dimension
!        KSTART    : start of work
!        KPROF     : depth of work
!        KFLEV     : number of vertical levels
!        PHSIMR    : upper bound of height
!        PPRESF    : pressure (KRPOMA,KFLEV)
!        PSIMR     : simulated reflectivies   (KRPOMA,KFLEV)
!        PGEO      : geopotential  (KRPOMA,KFLEV)
!        POROG     : orography (m) (KPROMA)
!            OUTPUT:
!        PSIMRX    : max. of reflectivities (KRPOMA)

!        IMPLICIT ARGUMENTS
!        --------------------
!           NONE

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
   
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Olivier Jaron

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 11-10-22
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KPROMA,KSTART,KPROF,KFLEV
REAL(KIND=JPRB),INTENT(IN)    :: PHSIMR
REAL(KIND=JPRB),INTENT(IN)    :: PSIMR(KPROMA,KFLEV), PGEO(KPROMA,KFLEV)
REAL(KIND=JPRB),INTENT(IN)    :: POROG(KPROMA)
REAL(KIND=JPRB),INTENT(OUT)   :: PSIMRX(KPROMA)

!     ------------------------------------------------------------------

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JROF,JLEV
INTEGER(KIND=JPIM) :: ISUM(KPROMA), ILEV(KPROMA)
REAL(KIND=JPRB) :: ZGEOHISM, ZCRIT, ZD, ZD1, ZD2
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPPSIMRX',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
! Init.
ZGEOHISM=RG*PHSIMR
DO JROF=KSTART,KPROF
  PSIMRX(JROF)=PSIMR(JROF,KFLEV)
ENDDO
ISUM(KSTART:KPROF)=1_JPIM
ILEV(KSTART:KPROF)=KFLEV

! Max of reflect. beneaf ZGEOHISM
DO JROF=KSTART,KPROF
  DO JLEV=KFLEV-1,1,-1
    ZCRIT=MAX(0._JPRB,SIGN(1._JPRB,POROG(JROF)+ZGEOHISM-PGEO(JROF,JLEV)))
    PSIMRX(JROF)=MAX(PSIMRX(JROF), PSIMR(JROF,JLEV) * ZCRIT)
    ISUM(JROF)=INT(ZCRIT)
    ILEV(JROF)=KFLEV-MAX(INT(ZCRIT)*(KFLEV-JLEV), KFLEV-ILEV(JROF))
  ENDDO
  IF (SUM(ISUM) == 0_JPIM) EXIT
ENDDO

! Interpolation and max.
DO JROF=KSTART,KPROF
  IF (ILEV(JROF)==1) CYCLE
  ZD=PGEO(JROF,ILEV(JROF)-1)-PGEO(JROF,ILEV(JROF))
  ZD1=(POROG(JROF)+ZGEOHISM)-PGEO(JROF,ILEV(JROF))
  ZD2=PGEO(JROF,ILEV(JROF)-1)-(POROG(JROF)+ZGEOHISM)
  PSIMRX(JROF)=MAX(PSIMRX(JROF),PSIMR(JROF,ILEV(JROF))*ZD2/ZD + PSIMR(JROF,ILEV(JROF)-1)*ZD1/ZD)
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPPSIMRX',1,ZHOOK_HANDLE)
END SUBROUTINE  GPPSIMRX
