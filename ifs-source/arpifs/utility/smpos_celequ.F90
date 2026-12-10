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

SUBROUTINE SMPOS_CELEQU(YDMODEL,LDUPDA,PTIMTR,PSTATI,PHGMT,PDECLI,PEQTIM)

!**** *SMPOS_CELEQU*  - Sun and Moon POSitions - CELestial EQuatorial coordinates.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SMPOS_CELEQU(...)

!        Explicit arguments :
!        --------------------

! Input:
! LDUPDA : T if UPDate the Astronomical values (RECLI, RWSOVR, etc).
! PTIMTR : absolute time of the model in seconds since 2000-01-01 12 UTC.
! PSTATI : integration time (in seconds).
! PHGMT  : UTC time in seconds (between 0. and 86400.).

! Output:
! PDECLI : Sun declination.
! PEQTIM : Time equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        "Introduction aux ephemerides et phenomenes astronomiques", IMCCE 2021.

!     Author.
!     -------
!        2022-04-13 J.M. Piriou.

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST             , ONLY : RPI, RDAY
USE YOMRIP0            , ONLY : NSSSSS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL

LOGICAL,         INTENT(IN)  :: LDUPDA
REAL(KIND=JPRD), INTENT(IN)  :: PTIMTR ! warning double precision JPRD required for simple precision runs.
REAL(KIND=JPRB), INTENT(IN)  :: PSTATI
REAL(KIND=JPRB), INTENT(IN)  :: PHGMT
REAL(KIND=JPRB), INTENT(OUT) :: PDECLI
REAL(KIND=JPRB), INTENT(OUT) :: PEQTIM

INTEGER(KIND=JPIM) :: ISOLE,IAA,IMM,IJJ,IASTRE

REAL(KIND=JPRB) :: ZASCENSION_DROITE_LUNE,ZDECLINAISON_LUNE,ZDISTANCE_LUNE
REAL(KIND=JPRB) :: ZASCENSION_DROITE_SOLEIL,ZDECLINAISON_SOLEIL,ZDISTANCE_SOLEIL
REAL(KIND=JPRB) :: ZWSOVR,ZSOVR

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-------------------------------------------------

#include "abor1.intfb.h"
#include "smpos_tcheby.intfb.h"

#include "fcttim.func.h"

IF (LHOOK) CALL DR_HOOK('SMPOS_CELEQU',0,ZHOOK_HANDLE)

ASSOCIATE(YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY,YDRIP=>YDMODEL%YRML_GCONF%YRRIP)
ASSOCIATE(NSOLE=>YDPHY%NSOLE,RSOVR=>YDRIP%RSOVR, &
 & RWSOVR=>YDRIP%RWSOVR,RDECLI=>YDRIP%RDECLI, &
 & RTMOLT=>YDRIP%RTMOLT,RDECLU=>YDRIP%RDECLU, &
 & RDEASO=>YDRIP%RDEASO, &
 & REQTIM=>YDRIP%REQTIM, &
 & RHGMT=>YDRIP%RHGMT, &
 & RLUNDI=>YDRIP%RLUNDI,RJUSMP=>YDRIP%RJUSMP)


! RJUSMP : JUlian date used for SUn and MOon computations.
IF(NSOLE == 1 .OR. NSOLE == -1) THEN

  ! RJUSMP is the current julian date in days.
  RJUSMP=2451545.0_JPRD+PTIMTR/86400._JPRD
ELSEIF(NSOLE == 0) THEN
  
  ! Error.
  CALL ABOR1('smpos_celequ: ABOR1 CALLED NSOLE=0 inside !')
ELSE

  !-------------------------------------------------
  ! NSOLE=AAAAMMDD or -AAAAMMDD.
  !-------------------------------------------------
  ISOLE=ABS(NSOLE)
  IAA=NCCAA(ISOLE)
  IMM=NMM(ISOLE)
  IJJ=NDD(ISOLE)
  
  ! RJUDAT (JPRD-precision) is the julian date from IAA-IMM-IJJ 00 UTC.
  ! NSSSSS is the number of seconds since 00 UTC, of the analysis.
  RJUSMP=RJUDAT(IAA,IMM,IJJ)+(REAL(NSSSSS,KIND=JPRD)+REAL(PSTATI,KIND=JPRD))/86400._JPRD
ENDIF

!-------------------------------------------------
! Sun and Moon positions computed in celestial equatorial coordinates,
! and then converted into terrestrial equatorial coordinates.
! Both actions are done by SMPOS_TCHEBY.
!-------------------------------------------------

IF(LDUPDA) THEN
  
  !-------------------------------------------------
  ! The update of astronomical values is done on global variables.
  !-------------------------------------------------

  ! Sun position.
  IASTRE=1
  CALL SMPOS_TCHEBY(YDMODEL,RJUSMP,IASTRE,ZASCENSION_DROITE_SOLEIL,ZDECLINAISON_SOLEIL,ZDISTANCE_SOLEIL)
  RWSOVR=MODULO(RPI-ZASCENSION_DROITE_SOLEIL,2._JPRB*RPI)
  RDECLI=ZDECLINAISON_SOLEIL
  RDEASO=ZDISTANCE_SOLEIL
  
  ! True solar time and time equation.
  RSOVR=RWSOVR/(2.0_JPRB*RPI)*RDAY
  REQTIM=RSOVR-RHGMT
  
  ! Moon position.
  IASTRE=2
  CALL SMPOS_TCHEBY(YDMODEL,RJUSMP,IASTRE,ZASCENSION_DROITE_LUNE,ZDECLINAISON_LUNE,ZDISTANCE_LUNE)
  RTMOLT=MODULO(RPI-ZASCENSION_DROITE_LUNE,2._JPRB*RPI)
  RDECLU=ZDECLINAISON_LUNE
  RLUNDI=ZDISTANCE_LUNE
ELSE
  
  !-------------------------------------------------
  ! The update of astronomical values is done on dummy arguments.
  !-------------------------------------------------

  ! Sun position.
  IASTRE=1
  CALL SMPOS_TCHEBY(YDMODEL,RJUSMP,IASTRE,ZASCENSION_DROITE_SOLEIL,ZDECLINAISON_SOLEIL,ZDISTANCE_SOLEIL)
  PDECLI=ZDECLINAISON_SOLEIL
  ZWSOVR=MODULO(RPI-ZASCENSION_DROITE_SOLEIL,2._JPRB*RPI)
  
  ! True solar time and time equation.
  ZSOVR=ZWSOVR/(2.0_JPRB*RPI)*RDAY
  PEQTIM=ZSOVR-PHGMT
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SMPOS_CELEQU',1,ZHOOK_HANDLE)
END SUBROUTINE SMPOS_CELEQU
