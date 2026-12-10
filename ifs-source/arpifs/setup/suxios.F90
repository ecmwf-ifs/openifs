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

SUBROUTINE SUXIOS(YDGEOMETRY)

!**** *SUXIOS*  - INITIALIZATION FOR XIOS

!     PURPOSE.
!     --------
!
!        SEND Arpege FIXED FIELDS to XIOS (HYBRID COORDINATE ARRAYS AP AND B)
!
!**   INTERFACE.
!     ----------
!       *CALL* *SUXIOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     AUTHOR.
!     -------
!      D. Saint-Martin
!      ORIGINAL : 2016-12

!     MODIFICATIONS.
!     --------------
!     2018-01, R. Roehrig : Envoi de ahp, bh, ahp_bnds et bh_bnds
!     2018-02, D. St-Martin : Add L_XIOS_INVERT_LEVELS
!     2019-04, S. Séénsi : update Xios names rotuine
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK

USE GEOMETRY_MOD, ONLY : GEOMETRY

USE YOMXIOS, ONLY : LXIOS
#ifdef WXIOS
USE MODD_XIAS, ONLY : LXIAS_INVERT_LEVELS
#endif

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY

INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZZVAH, ZZVBH
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:) :: ZVAH, ZVBH
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZVA, ZVB
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:) :: ZVAHB, ZVBHB

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "xsend.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUXIOS',0,ZHOOK_HANDLE)

ASSOCIATE(&
        & YDVAB=>YDGEOMETRY%YRVERT_GEOM%YRVAB, &
        & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

#ifndef WXIOS
   CALL ABOR1('SUXIOSB : cannot setup : Code was compiled without XIOS support (i.e. CPP flag WXIOS) ')
#else

IF (LXIOS) THEN

  ALLOCATE(ZZVAH(0:NFLEVG))
  ALLOCATE(ZZVBH(0:NFLEVG))
  ALLOCATE(ZVAH(2,NFLEVG))
  ALLOCATE(ZVBH(2,NFLEVG))
  ALLOCATE(ZVA(NFLEVG))
  ALLOCATE(ZVB(NFLEVG))
  ALLOCATE(ZVAHB(2,0:NFLEVG))
  ALLOCATE(ZVBHB(2,0:NFLEVG))

  IF (LXIAS_INVERT_LEVELS) THEN
    ZZVAH(:) = YDVAB%VAH(NFLEVG:0:-1)
    ZZVBH(:) = YDVAB%VBH(NFLEVG:0:-1)
  ELSE
    ZZVAH(:) = YDVAB%VAH(:)
    ZZVBH(:) = YDVAB%VBH(:)
  ENDIF

  DO JLEV = 1, NFLEVG
    ZVA(JLEV) = 0.5_JPRB*(ZZVAH(JLEV-1)+ZZVAH(JLEV))
    ZVAH(1, JLEV) = ZZVAH(JLEV-1)
    ZVAH(2, JLEV) = ZZVAH(JLEV)
    ZVB(JLEV) = 0.5_JPRB*(ZZVBH(JLEV-1)+ZZVBH(JLEV))
    ZVBH(1, JLEV) = ZZVBH(JLEV-1)
    ZVBH(2, JLEV) = ZZVBH(JLEV)
  ENDDO

  CALL XSEND('ap'     ,PFULL =ZVA)
  CALL XSEND('ap_bnds',PFULL2=ZVAH)
  CALL XSEND('b'      ,PFULL =ZVB )
  CALL XSEND('b_bnds' ,PFULL2=ZVBH)

  DO JLEV = 0, NFLEVG
    ZVAHB(1, JLEV) = ZZVAH(JLEV)
    ZVAHB(2, JLEV) = ZZVAH(JLEV)
    ZVBHB(1, JLEV) = ZZVBH(JLEV)
    ZVBHB(2, JLEV) = ZZVBH(JLEV)
  ENDDO

  CALL XSEND('ahp'     ,PFULL =ZZVAH(0:NFLEVG))
  CALL XSEND('ahp_bnds',PFULL2=ZVAHB)
  CALL XSEND('bh'      ,PFULL =ZZVBH(0:NFLEVG))
  CALL XSEND('bh_bnds' ,PFULL2=ZVBHB)

  DEALLOCATE(ZZVAH, ZZVBH)
  DEALLOCATE(ZVAH, ZVBH)
  DEALLOCATE(ZVA, ZVB)
  DEALLOCATE(ZVAHB, ZVBHB)

ENDIF
#endif

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUXIOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUXIOS
