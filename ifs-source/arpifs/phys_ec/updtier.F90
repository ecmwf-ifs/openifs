! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE UPDTIER(YDMODEL,YDDYNA,YDRIP,KSTEP,KRADFR,PTSTEP)

!**** *UPDTIER* - UPDATE TIME FOR ECMWF FULL RADIATION COMPUTATIONS

!     Purpose.
!     --------
!     UPDATE TIME OF THE MODEL + 1/2 TIME BETWEEN 2 FULL RADIATION STEPS

!**   Interface.
!     ----------
!        *CALL* *UPDTIER(...)      from *ECRADFR*

!        Explicit arguments :
!        --------------------
!        KSTEP : TIME STEP INDEX
!        KRADFR: FREQUENCY OF FULL RADIATION COMPUTATIONS
!        PTSTEP: TIME STEP LENGTH

!        Implicit arguments :
!        --------------------
!        YOERIP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Jacques Morcrette             *ECMWF*
!      Original : 93-02-22

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      P Bechtold 18/05/2012   Introduce invariant RDAYI for ZWSOVRM
!                              otherwise SW wrong for small planet
!      N.Semane+P.Bechtold 04-10-2012 replace RDAYI by RDAY consistently with utility/updtim.F90
!      K. Yessad (July 2014): Move some variables.
!      R Hogan       Dec 2014  Correct time by half a timestep
!      R. El Khatib 08-Jul-2022 Contribution to the encapsulation of YOMCST and YOETHF
!      2022-08-25 J.M. Piriou: for some variables, double precision JPRD required for simple precision runs.
!      2022-09-02 J.M. Piriou: precise Sun and Moon positions for Sun eclipses prediction (NSOLE /= 0).
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE YOMDYNA    , ONLY : TDYNA
USE PARKIND1  , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMRIP0   , ONLY : NSSSSS, RTIMST
USE YOMRIP    , ONLY : TRIP
USE YOMCST    , ONLY : YDCST=>YRCST ! allows use of included functions. REK.
USE YOMDYNCORE, ONLY : LAPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE(TDYNA)       ,INTENT(IN)    :: YDDYNA
TYPE(TRIP)        ,INTENT(INOUT) :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRADFR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISTADD, ISTASS, ITIME, IZT, ISEC

REAL(KIND=JPRB) :: ZDECLIM, ZEQTIMM,&
 & ZHGMT, ZI0, ZSOVRM, ZSTATI, &
 & ZWSOVRM  

! warning double precision JPRD required for simple precision runs.
REAL(KIND=JPRD) :: ZTHETOZ, ZTIMTR, ZANGOZC, ZTETA

LOGICAL :: LLUPDA
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suecozo.intfb.h"

#include "fctast.func.h"
#include "fcttim.func.h"
#include "fcttrm.func.h"
#include "smpos_celequ.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPDTIER',0,ZHOOK_HANDLE)
ASSOCIATE(YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY)
ASSOCIATE(LCENTREDTIMESZA=>YDMODEL%YRML_PHY_RAD%YRERAD%LCENTREDTIMESZA, LPERPET=>YDMODEL%YRML_PHY_RAD%YRERAD%LPERPET, &
 & NHINCSOL=>YDMODEL%YRML_PHY_RAD%YRERAD%NHINCSOL, &
 & RSOLINC=>YDMODEL%YRML_PHY_RAD%YRERDI%RSOLINC, &
 & RCODECM=>YDMODEL%YRML_PHY_RAD%YRERIP%RCODECM, RSIDECM=>YDMODEL%YRML_PHY_RAD%YRERIP%RSIDECM, RCOVSRM=>YDMODEL%YRML_PHY_RAD%YRERIP%RCOVSRM, &
 & RSIVSRM=>YDMODEL%YRML_PHY_RAD%YRERIP%RSIVSRM, &
 & RPI=>YDCST%RPI, RDAY=>YDCST%RDAY, REA=>YDCST%REA, REPSM=>YDCST%REPSM, RI0=>YDCST%RI0, &
 & RCPV=>YDCST%RCPV, RETV=>YDCST%RETV, RCW=>YDCST%RCW, RCS=>YDCST%RCS, RTT=>YDCST%RTT, &
 & RLVTT=>YDCST%RLVTT, RLSTT=>YDCST%RLSTT, RALPW=>YDCST%RALPW, RBETW=>YDCST%RBETW, &
 & RGAMW=>YDCST%RGAMW, RALPS=>YDCST%RALPS, RBETS=>YDCST%RBETS, RGAMS=>YDCST%RGAMS, &
 & RALPD=>YDCST%RALPD, RBETD=>YDCST%RBETD, RGAMD=>YDCST%RGAMD, RV=>YDCST%RV, &
 & RTIMTR=>YDRIP%RTIMTR,NSOLE=>YDPHY%NSOLE,RDEASO=>YDRIP%RDEASO, RDECLI=>YDRIP%RDECLI, &
 & REQTIM=>YDRIP%REQTIM)
!     ------------------------------------------------------------------

!          1.  TIME EQUATION
!              -------------

ITIME=NINT(PTSTEP)
IF (YDDYNA%LTWOTL) THEN
  ! In the two-level timestepping scheme, the solar zenith angle
  ! should be computed at a time half-way between the current and
  ! future timestep, hence the 0.5 here.  IZT is the number of seconds
  ! since the start of the forecast.
  IZT=NINT(PTSTEP*(REAL(KSTEP,JPRB)+0.5_JPRB))
ELSE
  IZT=ITIME*KSTEP
ENDIF
IZT=ITIME*KSTEP

!--
IF (LPERPET) THEN
  ISEC=IZT/NINT(RDAY)
  IZT=IZT-ISEC*NINT(RDAY)
ENDIF
!--


IF (LCENTREDTIMESZA) THEN
  ! IZT is the number of seconds into the forecast and is already half
  ! a model timestep ahead.  For radiation every timestep (KRADFR=1),
  ! we don't want to modify this, hence the -1 below.
  ZSTATI=REAL(IZT,JPRB)+0.5_JPRB*(KRADFR-1)*ITIME
ELSE
  ! The older scheme adds half a radiation timestep to a time that
  ! is already half a model timestep ahead.
  ZSTATI=REAL(IZT,JPRB)+0.5_JPRB*KRADFR*ITIME
ENDIF
ISTADD=IZT/NINT(RDAY)
ISTASS=MOD(IZT,NINT(RDAY))
ZTIMTR=RTIMST+ZSTATI
ZHGMT=REAL(MOD(NINT(ZSTATI)+NSSSSS,NINT(RDAY)),JPRB)

ZTETA=RTETA(ZTIMTR)

IF(NSOLE /= 0) THEN

  ! Precise Sun and Moon positions (RWSOVR, RSOVR, REQTIM, RDECLI, RTMOLT, RDECLU)
  ! for eclipses purpose.
  LLUPDA=.FALSE.
  CALL SMPOS_CELEQU(YDMODEL,LLUPDA,ZTIMTR,ZSTATI,ZHGMT,ZDECLIM,ZEQTIMM)
ELSEIF( LAPE ) THEN

  ! Aquaplanet experiment.
  ZDECLIM=RDSAQUA(ZTETA)
  ZEQTIMM=RETAQUA(ZTETA)
ELSE

  ! Non-aquaplanet standard case.
  ZDECLIM=RDS(ZTETA)
  ZEQTIMM=RET(ZTETA)
ENDIF
ZSOVRM =ZEQTIMM+ZHGMT
ZWSOVRM=ZSOVRM*2.0_JPRB*RPI/RDAY

IF (NHINCSOL /= 0) THEN
  ZI0=RSOLINC
ELSE
  ZI0=RI0
ENDIF

RCODECM=COS(ZDECLIM)
RSIDECM=SIN(ZDECLIM)

RCOVSRM=COS(ZWSOVRM)
RSIVSRM=SIN(ZWSOVRM)
ZTHETOZ=RTETA(RTIMTR)
ZANGOZC=REL(ZTHETOZ)-1.7535_JPRD
!ZCOTHOZ=COS(ZANGOZC)
!ZSITHOZ=SIN(ZANGOZC)

!     ------------------------------------------------------------------

!          2.  COMPUTES TIME-DEPENDENT PARAMETERS FOR OZONE CLIMATOLOGY
!              --------------------------------------------------------

CALL SUECOZO (ZANGOZC,YDRIP%YREOZOC)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPDTIER',1,ZHOOK_HANDLE)
END SUBROUTINE UPDTIER
