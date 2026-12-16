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

#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CALL_SL(YDGEO, YDMODEL, YDFIELDS, YDVARS, YDSL, KVSEPC, KVSEPL, PB1,&
& PB2, PWRL9, KL0, PLSCAW, KLEVG_LSLPHY, PUP9, PVP9, PTP9, PGFLP9, PSPPTCLEARP9, KLH0, PRSCAW, PSCO, PCCO, &
& PLSCAWH, PRSCAWH)

!**** *CALL_SL* - Semi-Lagrangian Interpolation

!     Purpose.
!     --------
!           Semi-Lagrangian Interpolation

!**   Interface.
!     ----------
!        *CALL* *CALL_SL*

!        Explicit arguments :
!        --------------------
!        INPUT:

!        INPUT/OUTPUT:
!          YDSL        - SL_STRUCT definition
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp)
!          KVSEPL      - vertical separation (used in SL adjoint, linear intrp)
!          PB1         - SLBUF1-buffer for interpolations.
!          PB2         - SLBUF2-buf to communicate info from non lag to lag dyn.

!        OUTPUT:
!          KL0         - indices of the four western points of the 16 point
!                        interpolation grid
!          PLSCAW     -  linear weights (distances) for interpolations.
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LSLPHY=.T. only).
!          PGFLP9      - Interpolated quantity at O in unified_treatment
!                        grid-point fields
!          PSPPTCLEARP9- Interpolated clear sky radiation tendecy of T at O

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by GP_MODEL.

!     Author.
!     -------
!        Deborah Salmond 

! Modifications
! -------------
!   K. Yessad 07-02-2007: Splitting alti/surf for (gw) in NH+LGWADV.
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   Modified 28-Aug-2007 F. Vana: removing 4 points splines arrays
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   26-Aug-2008 J. Masek and F. Vana   New dataflow for SLHD interpolators.
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad Dec 2008: merge SLCOMM+SLCOMM1 -> SLCOMM.
!   K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!   K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   G. Mozdzynski (Aug 2011): support higher order interpolation
!   M. Diamantakis (June 2012): add code for quasi-monotone mass fixer 
!   G. Mozdzynski (May 2012): further cleaning
!   M. Diamantakis (Feb 2013): simplify mass fixers to avoid extra arg PCUB
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   R. El Khatib 27-Jul-2016 interface to eslextpol
!   K. Yessad (March 2017): simplify level numbering in interpolator.
!   F. Vana July 2018: RK4 scheme for trajectory research.
!   F. Vana  24-10-2018: Better control of SLPHYS interpolation
!   F. Vana 20-Feb-2019: quintic ivertical interpolation for RHS
!   R. El Khatib 22-May-2019 NGPTOT_CAP
!   M. Diamantakis Feb 2021: code for cartesian geometry option LSLDP_XYZ for departure point iterations
!   R. El Khatib 27-Oct-2021 optimize memory allocations for NH.
!   F. Vana and S. Lang January 2023: SPPT updated to new seq. physics order
!   R. El Khatib 13-Jul-2023 Protect bounds violations 
! End Modifications
!     ------------------------------------------------------------------

USE TYPE_MODEL             , ONLY : MODEL
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE YOMGFL                 , ONLY : TGFL
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : DR_HOOK, JPHOOK, LHOOK
USE YOMCT0                 , ONLY : LRPLANE
USE YOMMP0                 , ONLY : LSLDEBUG, NPROC, LSYNC_CALSL
USE YOMMASK                , ONLY : NFIXSFLD
USE EINT_MOD               , ONLY : SL_STRUCT
USE FIELD_VARIABLES_MOD    , ONLY : FIELD_VARIABLES
USE FIELDS_MOD             , ONLY : FIELDS
USE MPL_MODULE             , ONLY : MPL_BARRIER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)        ,INTENT(IN)             :: YDGEO
TYPE(MODEL)           ,INTENT(INOUT)          :: YDMODEL
TYPE(FIELDS)          ,INTENT(INOUT) ,TARGET  :: YDFIELDS
TYPE(FIELD_VARIABLES) ,INTENT(INOUT)          :: YDVARS
TYPE(SL_STRUCT)       ,INTENT(INOUT)          :: YDSL
INTEGER(KIND=JPIM)    ,INTENT(INOUT)          :: KVSEPC(YDGEO%YRDIM%NGPBLKS)
INTEGER(KIND=JPIM)    ,INTENT(INOUT)          :: KVSEPL(YDGEO%YRDIM%NGPBLKS)
INTEGER(KIND=JPIM)    ,INTENT(OUT)            :: KL0(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,0:3,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(INOUT)          :: PB1(YDSL%NASLB1,YDMODEL%YRML_DYN%YRPTRSLB1%NFLDSLB1,1)
REAL(KIND=JPRB)       ,INTENT(INOUT)          :: PB2(YDGEO%YRDIM%NPROMA,YDMODEL%YRML_DYN%YRPTRSLB2%NFLDSLB2,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(IN)             :: PWRL9(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDGEO%YRDIM%NGPBLKS)
INTEGER(KIND=JPIM)    ,INTENT(IN)             :: KLEVG_LSLPHY
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PUP9  (YDGEO%YRDIM%NPROMA,KLEVG_LSLPHY,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PVP9  (YDGEO%YRDIM%NPROMA,KLEVG_LSLPHY,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PTP9  (YDGEO%YRDIM%NPROMA,KLEVG_LSLPHY,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PGFLP9(YDGEO%YRDIM%NPROMA,KLEVG_LSLPHY,YDMODEL%YRML_GCONF%YGFL%NDIMSLP,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PSPPTCLEARP9(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)       ,INTENT(OUT)            :: PLSCAW(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTLSCAW%NDIM,YDGEO%YRDIM%NGPBLKS)
! * Indices for interpolation of full-level data.
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0 (YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,0:3,YDGEO%YRDIM%NGPBLKS)
! * Interpolation weights and indices for interpolation of layer quantities
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTRSCAW%NDIM,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSCO(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTSCO%NDIM,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO(YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTCCO%NDIM,YDGEO%YRDIM%NGPBLKS)
! * Interpolation weights and indices for interp. of interlayer quantities
! (neither in nor out : just allocated/deallocated before for a better computational performance.
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAWH(YDGEO%YRDIM%NPROMNH,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTLSCAWH%NDIM,YDGEO%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAWH(YDGEO%YRDIM%NPROMNH,YDGEO%YRDIMV%NFLEVG,YDMODEL%YRML_DYN%YYTRSCAWH%NDIM,YDGEO%YRDIM%NGPBLKS)

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JSTGLO, IST, IEND, IBL

LOGICAL :: LLINC, LLSLPHY, LLDIAB, LLEXCLUDE
INTEGER(KIND=JPIM) :: IDUMARR(2)

!                                                       for interp. grid.
! * Indices for interpolation of half-level (interface) data.
INTEGER(KIND=JPIM) :: IL0H(YDGEO%YRDIM%NPROMNH,YDGEO%YRDIMV%NFLEVG,0:3,YDGEO%YRDIM%NGPBLKS)

! * interpolated quantities arrays.
REAL(KIND=JPRB) :: ZUF (YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDGEO%YRDIM%NGPBLKS)       ! cf. PUF in LAPINEA.
REAL(KIND=JPRB) :: ZVF (YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDGEO%YRDIM%NGPBLKS)       ! cf. PVF in LAPINEA.

! WENO indicator for the boundary
INTEGER(KIND=JPIM) :: INOWENO (YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG,YDGEO%YRDIM%NGPBLKS)

#include "eslextpol.intfb.h"
#include "lapinea_drv.intfb.h"
#include "lapineb_drv.intfb.h"
#include "slcomm.intfb.h"
#include "slcomm2a.intfb.h"
#include "slextpol.intfb.h"
#include "check_sl_struct.intfb.h"

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CALL_SL',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIMV=>YDGEO%YRDIMV, YDDYN=>YDMODEL%YRML_DYN%YRDYN, YDDYNA=>YDMODEL%YRML_DYN%YRDYNA, &
& YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, YDPTRSLB1=>YDMODEL%YRML_DYN%YRPTRSLB1, YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NFLSUL=>YDDIMV%NFLSUL, NSITER=>YDDYN%NSITER, NCURRENT_ITER=>YDDYN%NCURRENT_ITER, &
& LSLDP_RK=>YDDYN%LSLDP_RK, LAGPHY=>YDEPHY%LAGPHY, LEPHYS=>YDEPHY%LEPHYS, LSLPHY=>YDEPHY%LSLPHY, &
& LMPHYS=>YDPHY%LMPHYS, MSLB1UR0=>YDPTRSLB1%MSLB1UR0, MSLB1WR0=>YDPTRSLB1%MSLB1WR0, MSLB1WR00=>YDPTRSLB1%MSLB1WR00, &
& NFLDSLB1=>YDPTRSLB1%NFLDSLB1, RPARSL1=>YDPTRSLB1%RPARSL1)


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ---------------------------

! * Lagged physics is called.
LLDIAB = (LMPHYS.OR.LEPHYS) .AND. LAGPHY
LLSLPHY= LSLPHY.AND.LLDIAB
LLINC=.FALSE.
LLEXCLUDE=.TRUE.

!     ------------------------------------------------------------------

!*       2.    FIRST PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ---------------------------------------------------

IF( .NOT.(YDDYNA%LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  CALL GSTATS(8,2)
  CALL GSTATS(51,0)

  IF (NPROC > 1) THEN

    IF(YDSL%LSLONDEM)THEN
      YDSL%LSLONDEM_ACTIVE=.TRUE.
      NFIXSFLD(1)=MSLB1UR0
      IF (LSLDP_RK) THEN
        NFIXSFLD(2)=MSLB1WR00+NFLEVG+NFLSUL
      ELSE
        NFIXSFLD(2)=MSLB1WR0+NFLEVG+NFLSUL
      ENDIF
    ENDIF

    IF (YDSL%LSLONDEM_ACTIVE) THEN
      CALL SLCOMM(YDSL,NFIXSFLD,NFLDSLB1,LLINC,1,PB1(:,:,1))
    ELSE
      CALL SLCOMM(YDSL,IDUMARR,NFLDSLB1,LLINC,0,PB1(:,:,1))
    ENDIF

  ENDIF

  IF (YDSL%LSLONDEM_ACTIVE) THEN
    YDSL%MASK_SL2=0
    IF (.NOT.LRPLANE) THEN
      CALL SLEXTPOL(YDGEO%YRDIM,YDSL,NFLDSLB1,NFIXSFLD,3,RPARSL1,PB1(:,:,1),KMASK2=YDSL%MASK_SL2)  
      IF( LSLDEBUG) CALL CHECK_SL_STRUCT(YDSL,'SLEXTPOL')
    ELSE
      CALL ESLEXTPOL(YDGEO,YDSL,NFLDSLB1,NFIXSFLD,3,PB1(:,:,1),KMASK2=YDSL%MASK_SL2)  
      IF (LSLDEBUG) THEN
        CALL ABOR1('CALL_SL: call to CHECK_SL_STRUCT not ready for plane geometry')
      ENDIF
    ENDIF
  ELSE
    IF (.NOT.LRPLANE) THEN
      CALL SLEXTPOL(YDGEO%YRDIM,YDSL,NFLDSLB1,IDUMARR,1,RPARSL1,PB1(:,:,1))  
      IF( LSLDEBUG) CALL CHECK_SL_STRUCT(YDSL,'SLEXTPOL')
    ELSE
      CALL ESLEXTPOL(YDGEO,YDSL,NFLDSLB1,IDUMARR,1,PB1(:,:,1))  
      IF (LSLDEBUG) THEN
        CALL ABOR1('CALL_SL: call to CHECK_SL_STRUCT not ready for plane geometry')
      ENDIF
    ENDIF
  ENDIF

  CALL GSTATS(51,1)
  CALL GSTATS(37,0)


!     ------------------------------------------------------------------

!*       3.    SL-TRAJECTORY RESEARCH, WEIGHTS AND INTERP. GRID CALCULATION.
!              -------------------------------------------------------------

    CALL LAPINEA_DRV (YDGEO, YDMODEL, YDFIELDS, YDVARS, YDSL, KVSEPC, KVSEPL, PB1, PB2, &
  & PWRL9, KL0, PLSCAW, KLH0, PRSCAW, PSCO, PCCO, PLSCAWH, PRSCAWH, IL0H, ZUF, ZVF, INOWENO)



!     ------------------------------------------------------------------

!*       4.    SECOND PART OF PROCESSOR COMMUNICATIONS WHEN NEEDED.
!              ----------------------------------------------------

  IF(NPROC > 1 .AND. YDSL%LSLONDEM_ACTIVE) THEN
    LLINC=.FALSE.
    CALL GSTATS(37,2)
    CALL GSTATS(89,0)

    CALL SLCOMM2A(YDGEO%YRDIM,YDSL,NFIXSFLD,LLEXCLUDE,YDSL%MASK_SL2,&
   & NFLDSLB1,LLINC,PB1(:,:,1))

    CALL GSTATS(89,1)
    CALL GSTATS(37,3)

    IF (.NOT.LRPLANE) THEN
      CALL SLEXTPOL(YDGEO%YRDIM,YDSL,NFLDSLB1,NFIXSFLD,2,RPARSL1,PB1(:,:,1))  
      IF( LSLDEBUG) CALL CHECK_SL_STRUCT(YDSL,'SLEXTPOL')
    ELSE
      CALL ESLEXTPOL(YDGEO,YDSL,NFLDSLB1,NFIXSFLD,2,PB1(:,:,1))  
      IF (LSLDEBUG) THEN
        CALL ABOR1('CALL_SL: call to CHECK_SL_STRUCT not ready for plane geometry')
      ENDIF
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    INTERPOLATIONS.
!              ---------------

CALL LAPINEB_DRV(YDGEO, YDMODEL, YDFIELDS, YDVARS, YDSL, LLSLPHY, PB1, PB2, PWRL9, KL0, PLSCAW, &
& KLEVG_LSLPHY, PUP9, PVP9, PTP9, PGFLP9, PSPPTCLEARP9, KLH0, PRSCAW, PSCO, PCCO,  PLSCAWH, PRSCAWH, IL0H, ZUF, ZVF, INOWENO)


!     ------------------------------------------------------------------

!*       6.    FINAL ACTIONS AND DEALLOCATIONS.
!              ---------------------------------

! Synchronize - removes load imbalancing
IF (LSYNC_CALSL) THEN
   CALL GSTATS(37,2)
   CALL MPL_BARRIER(CDSTRING='CALL_SL')
   CALL GSTATS(37,3)
ENDIF

IF( .NOT.(YDDYNA%LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN
  CALL GSTATS(37,1)
  CALL GSTATS(8,3)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('CALL_SL',1,ZHOOK_HANDLE)

END SUBROUTINE CALL_SL

