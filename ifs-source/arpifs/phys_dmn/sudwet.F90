! (C) Copyright 1989- Meteo-France.

SUBROUTINE SUDWET(YDPHY,YDARPHY,KULOUT)

!**** *SUDWET*   - Initialize structure YDWET controlling
!                  constants

!     Purpose.
!     --------
!           Initialize YDWET, the structure that contains the parameters
!           for the diagnostic of accreted precipitation.

!**   Interface.
!     ----------
!        *CALL* *SUDWET(...)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        STRUCTURE YDWET

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ALARO

!     Author.
!     -------
!      A.Simon (SHMU,OMSZ).
!      Original : 2023-01-09

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK,    JPHOOK
USE YOMLUN   , ONLY : NULNAM
USE YOMPHY   , ONLY : TPHY
USE YOMARPHY , ONLY : TARPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TPHY) , INTENT(INOUT), TARGET :: YDPHY
TYPE(TARPHY), INTENT(INOUT), TARGET :: YDARPHY
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) , POINTER ::  HWET
REAL(KIND=JPRB) , POINTER ::  WBETA
REAL(KIND=JPRB) , POINTER ::  WRHOA
REAL(KIND=JPRB) , POINTER ::  WRHOB
REAL(KIND=JPRB) , POINTER ::  WDIAMWIRE
REAL(KIND=JPRB) , POINTER ::  WURA
REAL(KIND=JPRB) , POINTER ::  WURB
REAL(KIND=JPRB) , POINTER ::  WFALLSN
REAL(KIND=JPRB) , POINTER ::  WTTA
REAL(KIND=JPRB) , POINTER ::  WTWB
REAL(KIND=JPRB) , POINTER ::  WTWA
REAL(KIND=JPRB) , POINTER ::  WTWDRYB
REAL(KIND=JPRB) , POINTER ::  WUUDRY
REAL(KIND=JPRB) , POINTER ::  WFALLICE
REAL(KIND=JPRB) , POINTER ::  WTWAICE
REAL(KIND=JPRB) , POINTER ::  WTWBICE
REAL(KIND=JPRB) , POINTER ::  WBETAICE

#include "posnam.intfb.h"
#include "namdwet.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDWET',0,ZHOOK_HANDLE)
!Associate for variables not in the include namelists nor allocated in the
!routine 
ASSOCIATE(YDWET=>YDPHY%YRDWET, LMPA=>YDARPHY%LMPA)
!     ------------------------------------------------------------------
!include namelists variables, or variables allocated in the routine

HWET   => YDWET%HWET
WBETA => YDWET%WBETA
WRHOA => YDWET%WRHOA
WRHOB => YDWET%WRHOB
WDIAMWIRE => YDWET%WDIAMWIRE
WURA => YDWET%WURA
WURB => YDWET%WURB
WFALLSN=>YDWET%WFALLSN
WTTA=>YDWET%WTTA
WTWB=>YDWET%WTWB
WTWA=>YDWET%WTWA
WTWDRYB=>YDWET%WTWDRYB
WUUDRY=>YDWET%WUUDRY
WFALLICE=>YDWET%WFALLICE
WTWAICE=>YDWET%WTWAICE
WTWBICE=>YDWET%WTWBICE
WBETAICE=>YDWET%WBETAICE


!*       1.    Set default values.
!              -------------------

!        1.1 Set implicit default values

! Wet snow and ice parameterization coefficients
IF (LMPA) THEN  !AROME
  WBETA=-0.6_JPRB         ! beta factor coeff. in wet snow accretion
  WRHOA=200._JPRB         ! accreted wet snow density in calm weather
  WRHOB=40._JPRB          ! accreted wet snow density coeff.
  WDIAMWIRE=0.031_JPRB    ! wire diameter (m) for wet snow and FZRA
  HWET=20.0_JPRB          ! height of wet snow or ice accretion (m)
  WURA=7.5_JPRB           ! upper boundary for wire rotation (m/s)
  WURB=3.5_JPRB           ! lower boundary for wire rotation (m/s) 
  WFALLSN=1.7_JPRB        ! fall speed of snowflakes (m/s)
  WTTA=275.15_JPRB        ! upper T boundary for wet-snow (2 deg. C)
  WTWB=272.95_JPRB        ! bottom TW boundary for wet-snow (-0.2 deg. C)
  WTWA=274.35_JPRB        ! upper TW boundary for wet-snow (1.2 deg. C)
  WTWDRYB=271.15_JPRB     ! bottom TW boundary for dry-snow (-2 deg. C)
  WUUDRY=2._JPRB          ! Maximum wind speed for dry-snow accretion (m/s)
  WFALLICE=5._JPRB        ! Fall speed of rain in average (m/s)
  WTWAICE=273.15_JPRB     ! Upper boundary for FZRA (0 deg. C)
  WTWBICE=263.15_JPRB     ! Lower boundary for FZRA (-10 deg. C)
  WBETAICE=1._JPRB        ! Effectiveness of FZRA accretion
ELSE         !ARPEGE
  WBETA=-0.6_JPRB         ! beta factor coeff. in wet snow accretion
  WRHOA=200._JPRB         ! accreted wet snow density in calm weather
  WRHOB=40._JPRB          ! accreted wet snow density coeff.
  WDIAMWIRE=0.031_JPRB    ! wire diameter (m) for wet snow and FZRA
  HWET= 20.0_JPRB         ! height of wet snow or ice accretion 
  WURA=7.5_JPRB           ! upper boundary for wire rotation
  WURB=3.5_JPRB           ! lower boundary for wire rotation 
  WFALLSN=1.7_JPRB        ! fall speed of snowflakes (m/s)
  WTTA=275.15_JPRB        ! upper T boundary for wet-snow (2 deg. C)
  WTWB=272.95_JPRB        ! bottom TW boundary for wet-snow (-0.2 deg. C)
  WTWA=274.35_JPRB        ! upper TW boundary for wet-snow (1.2 deg. C)
  WTWDRYB=271.15_JPRB     ! bottom TW boundary for dry-snow (-2 deg. C)
  WUUDRY=2._JPRB          ! Maximum wind speed for dry-snow accretion (m/s)
  WFALLICE=5._JPRB        ! Fall speed of rain in average (m/s)
  WTWAICE=273.15_JPRB     ! Upper boundary for FZRA (0 deg. C)
  WTWBICE=263.15_JPRB     ! Lower boundary for FZRA (-10 deg. C)
  WBETAICE=1._JPRB        ! Effectiveness of FZRA accretion
ENDIF



!*       2.    Modify default values.
!              ----------------------

CALL POSNAM(NULNAM,'NAMDWET')
READ(NULNAM,NAMDWET)

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' STRUCTURE YDWET '')')
WRITE(UNIT=KULOUT,FMT='('' HWET = '',E10.4 &
 & ,'' WBETA = '',E10.4,'' WRHOA = '',E10.4,'' WRHOB = '',E10.4 &
 & ,'' WDIAMWIRE = '',E10.4,'' WURA = '',E10.4,'' WURB = '',E10.4 &
 & ,'' WFALLSN = '',E10.4,'' WTTA = '',E10.4,'' WTWB = '',E10.4 &
 & ,'' WTWA = '',E10.4,'' WTWDRYB = '',E10.4,'' WUUDRY = '',E10.4 &
 & ,'' WFALLICE = '',E10.4,'' WTWAICE = '',E10.4,'' WTWBICE = '',E10.4 &
 & ,'' WBETAICE = '',E10.4 &
 & )')&
 & HWET,WBETA,WRHOA,WRHOB,WDIAMWIRE,WURA,WURB,WFALLSN,WTTA,WTWB,WTWA,&
 & WTWDRYB,WUUDRY,WFALLICE,WTWAICE,WTWBICE,WBETAICE

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUDWET',1,ZHOOK_HANDLE)
END SUBROUTINE SUDWET
