! (C) Copyright 1989- Meteo-France.

SUBROUTINE SUNRTAER(YDML_PHY_MF,KULOUT)

!**** *SUNRTAER*   - Initialize parameters use with nrt Aerosols

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUNRTAER(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMNRTAER

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        D. Martin-Perez

!     Modifications.
!     --------------
!        Original : 19-Oct-2020
! End Modifications
!-------------------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK   ,JPHOOK
USE YOMNRTAER ,ONLY : TNRTAER
USE YOMLUN    ,ONLY : NULNAM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(INOUT),TARGET :: YDML_PHY_MF
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT

!     ------------------------------------------------------------------

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!BVUNOREADNAMELIST #include "posnam.intfb.h"

LOGICAL , POINTER ::  LCAMS_NRT
LOGICAL , POINTER ::  LMOCA_NRT

LOGICAL , POINTER ::  LAEIFN
LOGICAL , POINTER ::  LAERDRDEP
LOGICAL , POINTER ::  LAERSSEM
LOGICAL , POINTER ::  LAECCN2CLDR

REAL(KIND=JPRB) , POINTER :: SSMINLO
REAL(KIND=JPRB) , POINTER :: SSMINUP
REAL(KIND=JPRB) , POINTER :: SSMAX
REAL(KIND=JPRB) , POINTER :: SSHEIGHT
REAL(KIND=JPRB) , POINTER :: SSFACVV
REAL(KIND=JPRB) , POINTER :: SSFACSS

REAL(KIND=JPRB) , POINTER :: RPANMIN
REAL(KIND=JPRB) , POINTER :: RCCNMIN
REAL(KIND=JPRB) , POINTER :: RCLDROPMIN
REAL(KIND=JPRB) , POINTER :: RIFNMINSIZE

!BVUNOREADNAMELIST #include "namnrtaer.nam.h"
#include "abor1.intfb.h"




!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUNRTAER',0,ZHOOK_HANDLE)
!Associate for variables not in the include namelists nor allocated in the routine
ASSOCIATE(YDNRTAER=>YDML_PHY_MF%YRNRTAER)

!include namelists variables, or variables allocated in the routine
LCAMS_NRT => YDNRTAER%LCAMS_NRT
LMOCA_NRT => YDNRTAER%LMOCA_NRT

LAEIFN => YDNRTAER%LAEIFN
LAERDRDEP => YDNRTAER%LAERDRDEP
LAERSSEM => YDNRTAER%LAERSSEM
LAECCN2CLDR => YDNRTAER%LAECCN2CLDR

SSMINLO => YDNRTAER%SSMINLO
SSMINUP => YDNRTAER%SSMINUP
SSMAX => YDNRTAER%SSMAX
SSHEIGHT => YDNRTAER%SSHEIGHT
SSFACVV => YDNRTAER%SSFACVV
SSFACSS => YDNRTAER%SSFACSS

RPANMIN => YDNRTAER%RPANMIN
RCCNMIN => YDNRTAER%RCCNMIN
RCLDROPMIN => YDNRTAER%RCLDROPMIN
RIFNMINSIZE => YDNRTAER%RIFNMINSIZE

!     ------------------------------------------------------------------

!         1. Set implicit default values for YOMNRTAER

LCAMS_NRT=.FALSE. !Switch for nrt aerosols from CAMS
LMOCA_NRT=.FALSE. !Switch for nrt aerosols from MOCAGE (Not implemented yet)

LAERDRDEP=.FALSE.      !Switch for aerosol dry deposition
LAERSSEM=.FALSE.       !Switch for Sea salt emission
LAEIFN=.FALSE.         !Switch for ice forming nuclei activation
LAECCN2CLDR=.FALSE.    !Switch for conversion of CCN to cloud droplet

SSMINLO=5.0E-4_JPRB    !In cloud supersaturation for CCN calculation near the surface
SSMINUP=8.0E-4_JPRB    !In cloud supersaturation for CCN calculation at upper levels
SSMAX=1.0E-2_JPRB      !Maximum supersaturation
SSHEIGHT=100.0_JPRB    !Limit height for minimum SS
SSFACVV=1.0_JPRB       !SS factor dependence with vertical velocity
SSFACSS=1.0_JPRB       !SS factor dependence with coarse sea salt.

RPANMIN=1.0E6_JPRB     !Minimum particle number concentration 1 cm-3
RCCNMIN=10.0E6_JPRB    !Minimum CCN concentration 10 cm-3
RCLDROPMIN=10.0E6_JPRB !Minimum cloud droplet number concentration inside cloud 10 cm-3
RIFNMINSIZE=0.01_JPRB  !Minimum IFN size (0.01 micrometers)

!      2.read namelist for parametrisations and consistency checks

!BVUNOREADNAMELIST CALL POSNAM(NULNAM,'NAMNRTAER')
!BVUNOREADNAMELIST READ (NULNAM,NAMNRTAER)

IF ( LCAMS_NRT.AND.LMOCA_NRT ) THEN
   WRITE(*,*) 'ABORT: LCAMS_NRT and LMOCA_NRT can not be TRUE at the same time.'
   CALL ABORT
ENDIF

! Initialized aerosol variables
IF (LCAMS_NRT) THEN

   CALL ABOR1('SUNRTAER: LCAMS_NRT is not supported in OpenIFS')
ENDIF

IF (LMOCA_NRT) THEN
   WRITE(*,*) 'ABORT: LMOCA_NRT can not be TRUE, not implemented yet.'
   CALL ABORT
ENDIF

!         4. Write in kulout
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMNRTAER. Variables for Near Real Time aerososl '')')

WRITE(UNIT=KULOUT,FMT='('' LCAMS_NRT ='',L5)') LCAMS_NRT
WRITE(UNIT=KULOUT,FMT='('' LAEIFN = '',L5,'' LAERDRDEP ='',L5)')&
 & LAEIFN, LAERDRDEP
WRITE(UNIT=KULOUT,FMT='('' LAERSSEM = '',L5)') LAERSSEM
WRITE(UNIT=KULOUT,FMT='(''Minimum and maximum Supersaturation  :'')')
WRITE(UNIT=KULOUT,FMT='('' SSMINLO = '',E12.5,'' SSMINUP = '',E12.5)')&
 & SSMINLO,SSMINUP
WRITE(UNIT=KULOUT,FMT='('' SSHEIGHT = '',E12.5)') SSHEIGHT
WRITE(UNIT=KULOUT,FMT='('' SSMAX = '',E12.5)') SSMAX
WRITE(UNIT=KULOUT,FMT='('' SSFACVV = '',E12.5,'' SSFACSS = '',E12.5)')&
 & SSFACVV,SSFACSS
WRITE(UNIT=KULOUT,FMT='(''Minimum particle, CCN and cloud droplet number concentration :'')')
WRITE(UNIT=KULOUT,FMT='('' RPANMIN = '',E12.5,'' RCCNMIN= '',E12.5,&
 & '' RCLDROPMIN = '',E12.5,'' RIFNMINSIZE = '',E12.5)')&
 & RPANMIN,RCCNMIN,RCLDROPMIN,RIFNMINSIZE
WRITE(UNIT=KULOUT,FMT='(''Conversion CCN to CDNC  :'')')
WRITE(UNIT=KULOUT,FMT='('' LAECCN2CLDR = '',L5)') LAECCN2CLDR


! -----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUNRTAER',1,ZHOOK_HANDLE)
END SUBROUTINE SUNRTAER
