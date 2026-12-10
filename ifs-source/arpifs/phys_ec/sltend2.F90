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
SUBROUTINE SLTEND2( YDMODEL,KIDIA, KFDIA, KLON, KLEV, &
 & PDYNO3, PCENO3, PTENO3, PPHTENGFL, PGFLSLP)


!**** *SLTEND2 * - compute sl tendency of ozone for next time step and the 
!                  updates of the current profile. 
!     PURPOSE.
!     --------
!               second order physics, computing the total dynamical and physical 
!               tendencies and the contribution of te physical tendencies
!               to be used in the next time step as part of the first guess
!               and as part of the final profile.

!**   Interface.
!     ----------
!        *CALL* *SLTEND2*

! INPUT:

! KIDIA      : START OF HORIZONTAL LOOP
! KFDIA      : END   OF HORIZONTAL LOOP
! KLON       : HORIZONTAL DIMENSION
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION

! time level (t+1)-(t)
! PDYNO3     : EUL. DYNAMICAL TENDENCY OF OZONE MIXING RATIO (ECMWF PROG. OZONE)

! (note: the updated total cloud liquid water and ice are computed in CLOUDSC !)

! time level (t) at departure point
! PPHTENGFL    : PHYSICAL TENDENCY OF GFL FIELDS with LPHY=T

! UPDATED:

! input : arriv. point only at time level (t+1),
! PCENO3     : TENDENCY OF OZONE MIXING RATIO (ECMWF PROG. OZONE)

! output: complete arriv. + departure point tendencies including the dynamical tendencies
! PTENO3     : TENDENCY OF OZONE MIXING RATIO (ECMWF PROG. OZONE)

!-----------------------------------------------------------------------
!     Method. See documentation.
!   
!       This subroutine returns the following difference of slow physics tendencies for a field X:
!              PTENX=0.5*[-(dX^(+)/dt)_slowPhys+(dX^(-)/dt)_slowphys|D] where D denotes interpolation
!                                                                       to the departure point.
!       The above quantity is added in total (cummulative) tendency PCENX when update_state() which is 
!       called immediately after to return the required tendency when LSLPHY=T:
!              PTENX+PCENX=(dX^(+)/dt)_fastPhys + 0.5*[(dX^(+)/dt)_slowPhys + (dX^(-)/dt)_slowphys|D]   
!
!     -------
!     ORIGINAL 14-Feb-2023 Filip Vana (c) ECMWF
!           after SLTEND

!     Modifications.
!     --------------

!-----------------------------------------------------------------------

USE TYPE_MODEL, ONLY : MODEL
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST    , ONLY : RG, RD
USE YOMCT3    , ONLY : NSTEP
USE YOECLDP   , ONLY : NCLDQL, NCLDQR, NCLDQI, NCLDQS, NCLV

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDYNO3(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCENO3(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENO3(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPHTENGFL(KLON,KLEV,YDMODEL%YRML_GCONF%YGFL%NDIMSLP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLSLP(KLON,KLEV,YDMODEL%YRML_GCONF%YGFL%NDIMSLP) 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB) :: ZRTSPHY          ! Reciprocal of timestep
REAL(KIND=JPRB) :: ZSLPHY           ! Switch for SLPHY to turn off on first timestep

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SLTEND2',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
ASSOCIATE(YGFL=>YDMODEL%YRML_GCONF%YGFL,YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YDSLPHY=>YDMODEL%YRML_PHY_G%YRSLPHY,YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,&
 & YDDYNA=>YDMODEL%YRML_DYN%YRDYNA,YDDYN=>YDMODEL%YRML_DYN%YRDYN)
ASSOCIATE(YO3=>YGFL%YO3, LPC_SPHY=>YDDYNA%LPC_SPHY, &
 & NCURRENT_ITER=>YDDYN%NCURRENT_ITER, NSITER=>YDDYN%NSITER, &
 & NSTART=>YDRIP%NSTART, RSLWX=>YDSLPHY%RSLWX, &
 & TSPHY=>YDPHY2%TSPHY)
!     ------------------------------------------------------------------

ZRTSPHY  = 1.0_JPRB/TSPHY

ZSLPHY = 1.0_JPRB
! If this is the first timestep then deactivate SLPHY averaging as no prev timestep
IF (NSTEP == NSTART) THEN
  ZSLPHY = 0.0_JPRB
ENDIF

!--------------------------------------------------------------------------------
!
! Semi-lagrangian averaging of physics tendencies
!
! Note: Here we assume this is only called when YO3%LPHY=true

!------------------------------------------------------------------------------- 
!
! 1. Save part of the "slow" physics tendencies (i.e. excluding the dynamics and 
!    vdf - representing the fast processes here) from this time step (t) for the next
!    time step (t+1)
!
!------------------------------------------------------------------------------- 

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PGFLSLP(JL,JK,YO3%MPSLP) = PCENO3(JL,JK)-PDYNO3(JL,JK)
  ENDDO
ENDDO

!------------------------------------------------------------------------------- 
!
! 2. Create additional tendencies due to the averaging of this and previous time steps
!
!------------------------------------------------------------------------------- 

IF (LPC_SPHY.AND.(NCURRENT_ITER < NSITER).AND.NSTEP /= NSTART) THEN
  ! Special case: Copy slow physics from previous time step
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENO3(JL,JK) =  ZRTSPHY*PPHTENGFL(JL,JK,YO3%MPSLP)
    ENDDO
  ENDDO
ELSE
  ! SLAVEPP averaging
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTENO3(JL,JK) =  (1._JPRB-RSLWX(JK)) &
         & *(-ZSLPHY*PGFLSLP(JL,JK,YO3%MPSLP) + ZRTSPHY*PPHTENGFL(JL,JK,YO3%MPSLP))
    ENDDO
  ENDDO
ENDIF

!------------------------------------------------------------------------------- 
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SLTEND2',1,ZHOOK_HANDLE)
END SUBROUTINE SLTEND2
