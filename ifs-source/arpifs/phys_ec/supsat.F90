! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

#ifdef RS6K
@PROCESS HOT(NOVECTOR) NOSTRICT
#endif
SUBROUTINE SUPSAT( YDMODEL,KIDIA, KFDIA, KLON, KLEV, &
 & PT, PQ, PA, PRSF1, PRS1, PCENT, PCENQ, PCENA, &
 & PTENT, PTENQ, PTENA, PTENCLD)


!**** *SUPSAT * - remove supersaturation 

!**   Interface.
!     ----------
!        *CALL* *SUPSAT*

! INPUT:

! KIDIA      : START OF HORIZONTAL LOOP
! KFDIA      : END   OF HORIZONTAL LOOP
! KLON       : HORIZONTAL DIMENSION
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION

! PT         : TEMPERATURE AT TIME t
! PQ         : HUMIDITY AT TIME t
! PA         : CLOUD FRACTION AT TIME t

! PRSF1      : PROVISIONAL T+DT PRESSURE ON FULL LEVELS
! PRS1       : PROVISIONAL T+DT PRESSURE ON HALF LEVELS

! (note: the updated total cloud liquid water and ice are computed in CLOUDSC !)

! input cumulated tendencies
! PCENT      : TENDENCY OF TEMPERATURE.
! PCENQ      : TENDENCY OF HUMIDITY
! PCENA      : TENDENCY OF CLOUD FRACTION

! input/output tendencies solving the supersaturation  
! PTENT      : TENDENCY OF TEMPERATURE.
! PTENQ      : TENDENCY OF HUMIDITY
! PTENA      : TENDENCY OF CLOUD FRACTION
! PTENCLD    : TENDENCY OF CLOUD/PRECIP

!-----------------------------------------------------------------------
!
!     Method. See documentation.
!   
!     Original
!     --------
!      F. Vana (c) ECMWF  20-Feb-2023
!      after SLTEND

!     Modifications.
!     --------------

!-----------------------------------------------------------------------

USE TYPE_MODEL, ONLY : MODEL
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOECLDP   , ONLY : NCLDQL, NCLDQI, NCLV

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSF1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRS1(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCENA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENCLD(KLON,KLEV,NCLV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JK, JL

! Controls T-dependence for liquid/ice production (1=mixedphase, 2=homogfrz)
INTEGER(KIND=JPIM) :: IFTLIQICE 

! required for supersaturation adjustments
REAL(KIND=JPRB) :: ZT_UPD(KLON)     ! Updated temperature for supersat check
REAL(KIND=JPRB) :: ZQ_UPD(KLON)     ! Updated humidity for supersat check
REAL(KIND=JPRB) :: ZA_UPD(KLON)     ! Updated cloud fraction for supersat check
REAL(KIND=JPRB) :: ZT_ADJ(KLON)     ! Supersat check temperature change
REAL(KIND=JPRB) :: ZQ_ADJ(KLON)     ! Supersat check humidity change
REAL(KIND=JPRB) :: ZA_ADJ(KLON)     ! Supersat check cloud fraction change
REAL(KIND=JPRB) :: ZL_ADJ(KLON)     ! Supersat check cloud water change
REAL(KIND=JPRB) :: ZI_ADJ(KLON)     ! Supersat check cloud ice change

REAL(KIND=JPRB) :: ZRTSPHY          ! Reciprocal of timestep

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cloud_supersatcheck.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPSAT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
ASSOCIATE(YDECLDP=>YDMODEL%YRML_PHY_EC%YRECLDP,&
 & YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2)
ASSOCIATE(NCLDTOP=>YDECLDP%NCLDTOP, TSPHY=>YDPHY2%TSPHY)
!     ------------------------------------------------------------------

ZRTSPHY  = 1.0_JPRB/TSPHY

!------------------------------------------------------------------------------- 
!
!    Perform adjustment for any supersaturation in the new state
!    Only need T,Q,A (temperature, humidity and cloud fraction)
!
!------------------------------------------------------------------------------- 

DO JK=NCLDTOP,KLEV

  DO JL=KIDIA,KFDIA
    ZT_UPD(JL) = PT(JL,JK) + TSPHY*(PCENT(JL,JK)+PTENT(JL,JK))
    ZQ_UPD(JL) = PQ(JL,JK) + TSPHY*(PCENQ(JL,JK)+PTENQ(JL,JK))
    ZA_UPD(JL) = PA(JL,JK) + TSPHY*(PCENA(JL,JK)+PTENA(JL,JK))
  ENDDO ! on JL
  
  ! Saturation adjustment step if there is any supersaturation above the defined limit
!  IFTLIQICE = 1  ! Distribute liquid and ice according to mixed phase function
  IFTLIQICE = 3  ! Distribute liquid and ice according to tanh mixed phase function
  CALL CLOUD_SUPERSATCHECK(YDECLDP, KIDIA, KFDIA, KLON, KLEV, IFTLIQICE, &
                         & TSPHY, ZT_UPD, ZQ_UPD, ZA_UPD, &
                         & PRSF1(KIDIA:KFDIA,JK), PRS1(KIDIA:KFDIA,KLEV+1), &
                         & ZT_ADJ, ZQ_ADJ, ZA_ADJ, ZL_ADJ, ZI_ADJ)

  DO JL=KIDIA,KFDIA
    ! Update the tendencies to remove any supersaturation above defined limit
    PTENT(JL,JK) = PTENT(JL,JK) + ZT_ADJ(JL)*ZRTSPHY
    PTENQ(JL,JK) = PTENQ(JL,JK) + ZQ_ADJ(JL)*ZRTSPHY
    PTENA(JL,JK) = PTENA(JL,JK) + ZA_ADJ(JL)*ZRTSPHY
    PTENCLD(JL,JK,NCLDQL) = PTENCLD(JL,JK,NCLDQL) + ZL_ADJ(JL)*ZRTSPHY
    PTENCLD(JL,JK,NCLDQI) = PTENCLD(JL,JK,NCLDQI) + ZI_ADJ(JL)*ZRTSPHY
  ENDDO       

ENDDO ! on JK


!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUPSAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUPSAT
