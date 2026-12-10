! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE CONVECTION_LAYER(YDSURF, YDMODEL, &
 ! Input quantities
  & KDIM, STATE, TENDENCY_CML, TENDENCY_DYN, PTENDENCY_VD9, PAUX, PPERT, &
 ! Input/Output quantities
  & LLKEYS, PDIAG, AUXL, PERTL, FLUX, PSURF, GEMSL, &
 ! Output tendencies
  & TENDENCY_LOC)

!**** *CONVECTION_LAYER* - Layer routine calling full convection scheme

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! state    : Derived variable for model state
! tendency_cml : D. V. for stored model tendencies from processes before 
! tendency_dyn : Dynamics tendencies
! PAUX     : Derived variables for general auxiliary quantities
! PPERT    : Derived variable for incoming perturbations etc... 
! PTENDENCY_VD9 : tendencies from previous timestep vertical diffusion

!     ==== Input/output ====
! LLKEYS       : Derived variable with keys
! PDIAG        : Derived variable for diagnostic quantities
! AUXL         : Derived variables for local auxiliary quantities
! PERTL        : Derived variables for local perturbartions
! FLUX         : Derived variable for fluxes
! PSURF        : Derived variables for general surface quantities
! GEMSL        : Derived variables for local GEMS quantities

!    ==== Output tendencies from convection ====
! tendency_loc :  Output process tendencies


!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!      Original : 2012-11-22  F. VANA (c) ECMWF

!     MODIFICATIONS.
!     M. Leutbecher & S.-J. Lock (Jan 2016) Introduced SPP scheme (LSPP)
!     P. Lopez (8 Dec 2020) Added separate fields for lightning parameterization.
!     M. Leutbecher (Oct 2020) SPP abstraction
!     F. Vana       (Jan 2023): new seq. physics order
!     F. Vana  08-Aug-2024: 2D structure to be passed between timesteps
!     --------------

!-----------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK, JPHOOK

USE YOMPHYDER ,ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
   & AUX_DIAG_TYPE, AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, &
   & KEYS_LOCAL_TYPE, PERTURB_LOCAL_TYPE, FLUX_TYPE, GEMS_LOCAL_TYPE, &
   & PERTURB_TYPE, TEND_VD_TYPE
USE YOMDYNCORE, ONLY : RPLDARE, RPLRG
USE YOMCT3             , ONLY : NSTEP

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(MODEL) ,INTENT(INOUT) :: YDMODEL
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_CML
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_DYN
TYPE (TEND_VD_TYPE)            , INTENT (IN)   :: PTENDENCY_VD9
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (PERTURB_TYPE)            , INTENT (IN)   :: PPERT
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY_LOC
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JARP, JL
REAL(KIND=JPRB)    :: ZGP2DSPP(KDIM%KLON, YDMODEL%YRML_GCONF%YRSPP_CONFIG%SM%NRFTOTAL)  !SPP pattern

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "cucalln.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CONVECTION_LAYER',0,ZHOOK_HANDLE)
ASSOCIATE(YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2,YDRIP=>YDMODEL%YRML_GCONF%YRRIP,&
 & YDSPP_CONFIG=>YDMODEL%YRML_GCONF%YRSPP_CONFIG, &
 & YDSLPHY=>YDMODEL%YRML_PHY_G%YRSLPHY)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY,NSTART=>YDRIP%NSTART,YSD_VN=>YDSURF%YSD_VN,&
  & MFUB_SC=>YDSLPHY%MFUB_SC)
!     ------------------------------------------------------------------

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL CUCALLN

DO JARP=1, YDSPP_CONFIG%SM%NRFTOTAL
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZGP2DSPP(JL,JARP)=PPERT%PGP2DSPP(JL,1,JARP)
  ENDDO
ENDDO

! Read Index for identification of StCu regime from previous timestep
IF( NSTEP /= NSTART) THEN
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PDIAG%ZMFUB_SC(JL)=PTENDENCY_VD9%D2(JL,MFUB_SC)
  ENDDO
ENDIF

CALL CUCALLN &
  & (RPLDARE, RPLRG, YDMODEL%YRML_PHY_EC%YRTHF,YDMODEL%YRCST,YDMODEL, &
  & KDIM%KIDIA  , KDIM%KFDIA , KDIM%KLON  , KDIM%KSMAX  , KDIM%KLEV, &
  & LLKEYS%LLLAND, &
  & TSPHY,YDMODEL%YRML_PHY_G%YRVDF%RVDIFTS,&
  & STATE%T    , STATE%Q   , STATE%U   , STATE%V,   AUXL%ZLISUM,&
  & PAUX%PVERVEL, FLUX%PDIFTQ, FLUX%PDIFTS,  PAUX%PAPRS,&
  & PAUX%PRSF1  , PAUX%PRS1  , PAUX%PGEOM1, PAUX%PGEOMH, PAUX%PGAW,&
  & PERTL%ZCUCONVCA, ZGP2DSPP, &
  & TENDENCY_CML, TENDENCY_LOC, TENDENCY_DYN, PTENDENCY_VD9%D3,& 
  & PSURF%PSD_VN(:,YSD_VN%YACPR%MP),&
  & AUXL%ITOPC  , AUXL%IBASC , PDIAG%ITYPE, &
  & PDIAG%ICBOT , PDIAG%ICTOP, AUXL%IBOTSC, LLKEYS%LLCUM , LLKEYS%LLSC,&
  & PDIAG%ICBOT_LIG , PDIAG%ICTOP_LIG, LLKEYS%LLCUM_LIG,&
  & LLKEYS%LLSHCV,&
  & AUXL%ZLCRIT_AER,&
  & PDIAG%ZLU   , PDIAG%ZLUDE, PDIAG%ZLUDELI, PDIAG%ZSNDE, PDIAG%PMFU , PDIAG%PMFD,&
  & FLUX%PDIFCQ , FLUX%PDIFCS, FLUX%PFHPCL, FLUX%PFHPCN,&
  & FLUX%PFPLCL , FLUX%PFPLCN, FLUX%PFPLCLO,FLUX%PFPLCNO,  PDIAG%ZLRAIN,PDIAG%PRSUD,& 
  & FLUX%PSTRCU, FLUX%PSTRCV, FLUX%PFCCQL, FLUX%PFCCQN,&
  & PDIAG%PMFUDE_RATE ,    PDIAG%PMFDDE_RATE ,   PDIAG%PCAPE,  PERTL%ZWMEAN, PDIAG%PVDISCU, PERTL%ZDISSCU,&
  & GEMSL%ITRAC  , GEMSL%ZCEN  , GEMSL%ZTENC, GEMSL%ZSCAV, GEMSL%ZSCAV0, PDIAG%ZMFUB_SC )

! Make sure those are reset before VDIFF computation.
FLUX%PDIFTQ=0._JPRB
FLUX%PDIFTS=0._JPRB

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CONVECTION_LAYER',1,ZHOOK_HANDLE)
END SUBROUTINE CONVECTION_LAYER
