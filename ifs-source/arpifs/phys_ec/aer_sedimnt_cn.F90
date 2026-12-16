! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE AER_SEDIMNT_CN &
 !---input
 & ( KIDIA , KFDIA   , KLON, KLEV, PSEDIMV, &
 &   PTSPHY, PT      , PDZ, PAP , PAPH, PVERVEL, &
 !---prognostic fields
 &   PAERO , PTAERI , &
 !---output
 &   PTAERO, PFLUXAER )  

!**** *AER_SEDIMNT_CN* -  ROUTINE FOR PARAMETRIZATION OF AEROSOL SEDIMENTATION WITH CRANK NICOLSON ALGORIHM


!**   INTERFACE.
!     ----------
!          *AER_SEDIMNT_CN* IS CALLED FROM *AER_PHY2*.

! INPUTS:
! -------
! PTSPHY                : TIMESTEP                  (s)
! PAP     (KLON,KLEV)   : LEVEL PRESSURE            (Pa)
! PAPH    (KLON,KLEV+1) : HALF-LEVEL PRESSURE       (Pa)
! PT      (KLON,KLEV)   : LEVEL TEMPERATURE         (K)
! PDZ     (KLON,KLEV)   : THICKNESS OF LAYER        (m)
! PTAERI   (KLON,KLEV)  : INPUT TENDENCY            (xx kg-1 s-1)
! PVERVEL (KLON,KLEV)   : VERTICAL VELOCITY         (Pa s-1)
! PSEDIMV (KLON,KLEV)   : SEDIMENTATION VELOCITY    (m s-1)
! PAERO    (KLON,KLEV)  : CONCENTRATION OF TRACERS  (xx kg-1)

! OUTPUTS:
! --------
! PTAERO (KLON,KLEV)   : TENDENCY                  (xx kg-1 s-1)
! PFLUXAER(KLON)        : SURFACE FLUX              (xx m-2 s-1)

!     EXTERNALS.
!     ----------
!          *AER_THOMAS*
!
!     AUTHOR.
!     -------
!          Original S.Remy, 20240904
!


!     MODIFICATIONS.
!     -------------

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOMCST    ,ONLY : RG, RD

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

!---input fields
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEDIMV(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDZ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTAERI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVERVEL(KLON,KLEV)

!---output fields
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLUXAER(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAERO(KLON,KLEV) 

!---local fields
REAL(KIND=JPRB) :: ZAERI(KLON,KLEV), ZAERO(KLON,KLEV), ZKK, ZRHO, ZTAERO(KLON,KLEV)
REAL(KIND=JPRB) :: ZAA(KLEV,KLEV), ZA(KLEV),ZCC(KLEV),ZB(2:KLEV),ZC(KLEV-1)

INTEGER(KIND=JPIM) :: JK, JL,JJ

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "aer_thomas.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SEDIMNT_CN',0,ZHOOK_HANDLE)
!- PAERO     in unit of xx kg-1 (mixing ratio)
!- ZAERONW   in unit of xx kg-1
!- ZSOLAERS, ZSOLAERB in xx kg-1  as m s-2/DeltaP xx m-2 = m s-2/(kg m-1 s-2) xx m-2
!- ZSEDFLX   in unit of xx m-2
!- ZWAIR     in unit of m s-1  = -RD *PVERVEL*PT / (RG*PAP)       vertical speed
!- PVERVEL   in unit of Pa s-1                                    vertical velocity
!- ZRHO      in unit of kg m-3


!--constants
ZKK= -RD/RG    ! in J kg-1 K-1 m-1 s2


!--initialisations of variables carried out from one layer to the next layer
!--actually not needed if (JK>1) test is on
DO JL=KIDIA,KFDIA 
  ZAERI(JL,:) = PAERO(JL,:) + PTSPHY * PTAERI(JL,:)
  ZAERO(JL,:) = ZAERI(JL,:)
  ZAA(:,:)=0._JPRB
  DO JK=2, KLEV-1
    ZAA(JK,JK)=1.0_JPRB
    ZAA(JK,JK-1)=PSEDIMV(JL,JK-1)*PTSPHY/(4._JPRB*PDZ(JL,JK))
    ZAA(JK,JK+1)=-PSEDIMV(JL,JK+1)*PTSPHY/(4._JPRB*PDZ(JL,JK))
  ENDDO
  ZAA(KLEV,KLEV)=1._JPRB
  ZAA(1,1)=1._JPRB
  DO JK=1, KLEV
    ZA(JK)=ZAA(JK,JK)
  ENDDO
  JJ=1
  DO JK=2, KLEV
    ZB(JK)=ZAA(JK,JJ)
    JJ=JJ+1
  ENDDO
  ZB(2)=0._JPRB
  JJ=2
  DO JK=1, KLEV-1
    ZC(JK)=ZAA(JK,JJ)
    JJ=JJ+1
  ENDDO
  ZC(KLEV-1)=0._JPRB

  ZCC(1)=ZAERI(JL,1)
  ZCC(KLEV)=ZAERI(JL,KLEV)
  DO JK=2, KLEV-1
    ZCC(JK)=ZAERI(JL,JK)+PSEDIMV(JL,JK-1)*ZAERI(JL,JK-1)*PTSPHY/(4._JPRB*PDZ(JL,JK-1)) &
            & -PSEDIMV(JL,JK-1)*ZAERI(JL,JK+1)*PTSPHY/(4._JPRB*PDZ(JL,JK+1))
  ENDDO

  CALL AER_THOMAS(KLEV,ZA,ZB,ZC,ZCC,ZAERO(JL,1:KLEV))

!---tendency in unit of xx kg-1 s-1
  DO JK=1, KLEV
    ZTAERO(JL,JK)=(ZAERO(JL,JK)-ZAERI(JL,JK))/PTSPHY

!-NB: tendencies from sedimentation is added to original tendencies
    PTAERO(JL,JK)=ZTAERO(JL,JK)+PTAERI(JL,JK)
  ENDDO
ENDDO

!---sedimentation flux to the surface
!---ZAERONWM1 now contains the surface concentration at the new timestep
!---PFLUXAER in unit of xx m-2 s-1 
DO JL=KIDIA,KFDIA 
  ZRHO=PAP(JL,KLEV)/(RD*PT(JL,KLEV))

!  ZWAIR=ZKK*PT(JL,KLEV)*PSEDIMV(JL,KLEV)/PAP(JL,KLEV)
!  PFLUXAER(JL)=ZRHO*ZAERONWM1(JL)*ZWAIR

  PFLUXAER(JL)=ZRHO*ZAERO(JL,KLEV)*PSEDIMV(JL,KLEV)
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SEDIMNT_CN',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SEDIMNT_CN

