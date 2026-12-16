! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE TURBULENCE_LAYER0(YDSURF, YDMODEL, &
 ! Input quantities
  & KDIM, PAUX, STATE, TENDENCY, TENDENCY_DYN, PRAD, PPERT, &
 ! Input/Output quantities
  & AUXL, GEMSL, PSURF, SURFL, FLUX, PDIAG, PERTL, LLKEYS, PDDHS,  &
 ! Output tendencies
  & TENDENCY_LOC)

!**** *TURBULENCE_LAYER0* - Layer routine calling turbulence scheme
!        Used during initial timestep to substitude missing memory

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!
!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KDIM     : Derived variable for dimensions
! PAUX     : Derived variables for general auxiliary quantities
! state    : Derived variable for model state
! tendency : D. V. for model tendencies (entering convection) from processes before 
! PRAD     : Derived variable for radiative quantites
! PPERT    : Derived variable for incoming perturbations etc... 

!     ==== Input/output ====
! AUXL     : Derived variable for local auxiliary quantities
! GEMSL    : Derived variable for local GEMS quantities
! PSURF    : Derived variable for general surface quantities
! SURFL    : Derived variable for local surface quantities
! FLUX     : Derived variable for fluxes
! PDIAG    : Derived variable for diagnostics quantities
! PERTL    : Derived variable for local perturbation to physics
! LLKEYS   : Derived variable for local keys
! PDDHS    : Derived variable for surface DDH quantities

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
!      Original : Dec-2022  F. VANA (c) ECMWF
!      after turbulence_layer

!     MODIFICATIONS.
!     I. Bastak Duran 23-10-2024  TKE scheme extension
!     --------------

!-----------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMPHYDER    , ONLY : DIMENSION_TYPE, STATE_TYPE, AUX_TYPE, &
   &                      AUX_DIAG_LOCAL_TYPE, SURF_AND_MORE_TYPE, SURF_AND_MORE_LOCAL_TYPE, &
   &                      FLUX_TYPE, GEMS_LOCAL_TYPE, AUX_DIAG_TYPE,PERTURB_LOCAL_TYPE, &
   &                      KEYS_LOCAL_TYPE, DDH_SURF_TYPE, AUX_RAD_TYPE, PERTURB_TYPE
USE YOECLDP      , ONLY : NCLDQI, NCLDQL
USE YOMCTESSELDIM, ONLY : IKVTYPES,IKDHVCO2S,IKDHFCO2S,IKDHVVEGS,IKDHFVEGS,IKDHVBVOCS
USE YOMCST       , ONLY : RCPD

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE(MODEL) ,INTENT(INOUT) :: YDMODEL
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (AUX_TYPE)                , INTENT (IN)   :: PAUX
TYPE (STATE_TYPE)              , INTENT (IN)   :: STATE
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY
TYPE (STATE_TYPE)              , INTENT (IN)   :: TENDENCY_DYN
TYPE (AUX_RAD_TYPE)            , INTENT (IN)   :: PRAD
TYPE (PERTURB_TYPE)            , INTENT (IN)   :: PPERT
TYPE (AUX_DIAG_LOCAL_TYPE)     , INTENT(INOUT) :: AUXL
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL
TYPE (SURF_AND_MORE_TYPE)      , INTENT(INOUT) :: PSURF
TYPE (SURF_AND_MORE_LOCAL_TYPE), INTENT(INOUT) :: SURFL
TYPE (FLUX_TYPE)               , INTENT(INOUT) :: FLUX
TYPE (AUX_DIAG_TYPE)           , INTENT(INOUT) :: PDIAG
TYPE (PERTURB_LOCAL_TYPE)      , INTENT(INOUT) :: PERTL
TYPE (KEYS_LOCAL_TYPE)         , INTENT(INOUT) :: LLKEYS
TYPE (DDH_SURF_TYPE)           , INTENT(INOUT) :: PDDHS
TYPE (STATE_TYPE)              , INTENT(INOUT) :: TENDENCY_LOC
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JL, JRF, JTILE, JJ, IDIAG
CHARACTER(LEN=1)  :: CLCONF
REAL(KIND=JPRB) :: ZRCPD
REAL(KIND=JPRB) :: ZR0VT(KDIM%KLON), ZEVAPMU(KDIM%KLON)
REAL(KIND=JPRB) :: ZAN(KDIM%KLON)                                    !CTESSEL
REAL(KIND=JPRB) :: ZRD(KDIM%KLON)                                    !CTESSEL
REAL(KIND=JPRB) :: ZRSOIL_STR(KDIM%KLON)                             !CTESSEL
REAL(KIND=JPRB) :: ZDHCO2S(KDIM%KLON,IKVTYPES,IKDHVCO2S+IKDHFCO2S)   !CTESSEL
REAL(KIND=JPRB) :: ZDHBVOCS(KDIM%KLON,IKVTYPES,IKDHVBVOCS)           !CTESSEL
REAL(KIND=JPRB) :: ZGP2DSPP(KDIM%KLON, YDMODEL%YRML_GCONF%YRSPP_CONFIG%SM%NRFTOTAL) !SPP pattern
REAL(KIND=JPRB) :: ZSTRDU(KDIM%KLON,0:KDIM%KLEV),ZSTRDV(KDIM%KLON,0:KDIM%KLEV)

REAL(KIND=JPRB) :: ZCFLX(KDIM%KLON,GEMSL%ITRAC) 
REAL(KIND=JPRB) :: ZDDVLC(KDIM%KLON,GEMSL%ITRAC)
REAL(KIND=JPRB) :: ZZ0M(KDIM%KLON) 
REAL(KIND=JPRB) :: ZZ0H(KDIM%KLON) 
REAL(KIND=JPRB) :: ZSSRFLTI(KDIM%KLON,KDIM%KTILES) 
REAL(KIND=JPRB) :: ZTENC(KDIM%KLON,KDIM%KLEV,GEMSL%ITRAC)
REAL(KIND=JPRB) :: ZTSKE1(KDIM%KLON) 
REAL(KIND=JPRB) :: ZUSTRTI(KDIM%KLON,KDIM%KTILES) 
REAL(KIND=JPRB) :: ZVSTRTI(KDIM%KLON,KDIM%KTILES) 
REAL(KIND=JPRB) :: ZAHFSTI(KDIM%KLON,KDIM%KTILES) 
REAL(KIND=JPRB) :: ZEVAPTI(KDIM%KLON,KDIM%KTILES) 
REAL(KIND=JPRB) :: ZTSKTI(KDIM%KLON,KDIM%KTILES)  
REAL(KIND=JPRB) :: ZANDAYVT(KDIM%KLON,IKVTYPES)
REAL(KIND=JPRB) :: ZANFMVT(KDIM%KLON,IKVTYPES) 
REAL(KIND=JPRB) :: ZTOFDU(KDIM%KLON) 
REAL(KIND=JPRB) :: ZTOFDV(KDIM%KLON)
REAL(KIND=JPRB) :: ZI10FG(KDIM%KLON)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: ZEXDIAG(:,:)

!-----------------------------------------------------------------------

#include "vdfouter.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TURBULENCE_LAYER0',0,ZHOOK_HANDLE)
ASSOCIATE(YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDMCC=>YDMODEL%YRML_AOC%YRMCC, &
 & YDPHY2=>YDMODEL%YRML_PHY_MF%YRPHY2, &
 & YDSPP_CONFIG=>YDMODEL%YRML_GCONF%YRSPP_CONFIG)
ASSOCIATE(LBUD23=>YDEPHY%LBUD23, LPPTILES=>YDEPHY%LPPTILES,&
 & LNEMOSICOUP=>YDMCC%LNEMOSICOUP, &
 & YSD_VD=>YDSURF%YSD_VD, YSD_VF=>YDSURF%YSD_VF, YSD_WS=>YDSURF%YSD_WS, &
 & YSP_RR=>YDSURF%YSP_RR, YSP_SB=>YDSURF%YSP_SB, YSP_SG=>YDSURF%YSP_SG, &
 & YSP_SL=>YDSURF%YSP_SL, TSPHY=>YDPHY2%TSPHY)
!     ------------------------------------------------------------------

!*         0.     SETUP OF LOCAL ARRAYS

CLCONF='F'  !  Not needed. It just has to be anything else from 'T', so why not 'F' :-)

ZRCPD=1.0_JPRB/RCPD

!   Create space for diagnostic array (for possible pp of canopy resitances)
!   Put LAT/LON in field 1 an 2, just in case that it is needed in SURF for debugging.  
IDIAG=12
ALLOCATE( ZEXDIAG(KDIM%KLON,IDIAG) )
DO JL=KDIM%KIDIA,KDIM%KFDIA
  ZEXDIAG(JL,11)=PAUX%PGELAT(JL) ! Latitude
  ZEXDIAG(JL,12)=PAUX%PGELAM(JL) ! Longitude
ENDDO

!   Stochastic variable with 0. mean and sd 1. (for the moment set to 0; 
!   has to be in the argument list and provided by CALLPAR)

DO JRF=1, YDSPP_CONFIG%SM%NRFTOTAL
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    ZGP2DSPP(JL,JRF)=PPERT%PGP2DSPP(JL,1,JRF)
  ENDDO
ENDDO

!*         1.     UNROLL THE DERIVED STRUCTURES AND CALL VDFMAINS

IF (GEMSL%ITRAC > 0) THEN
  ZCFLX  =GEMSL%ZCFLX
  ZDDVLC =GEMSL%ZDDVLC
  ZTENC  =GEMSL%ZTENC
ENDIF
ZZ0M   =GEMSL%ZAZ0M
ZZ0H   =GEMSL%ZAZ0H
ZSSRFLTI=SURFL%ZFRSOTI
ZTSKE1 =PSURF%PTLE1
ZUSTRTI =PSURF%PUSTRTI
ZVSTRTI =PSURF%PVSTRTI
ZAHFSTI =PSURF%PAHFSTI
ZEVAPTI =PSURF%PEVAPTI
ZTSKTI  =PSURF%PTSKTI
ZANDAYVT=SURFL%ZANDAYVT
ZANFMVT =SURFL%ZANFMVT
ZTOFDU  =FLUX%PTOFDU 
ZTOFDV  =FLUX%PTOFDV

  CALL VDFOUTER (YDMODEL, CLCONF,&
    & KDIM%KIDIA  , KDIM%KFDIA  , KDIM%KLON   , KDIM%KLEV   , KDIM%KLEVS  , KDIM%KTILES , IKVTYPES, IDIAG, &
    & GEMSL%ITRAC  , GEMSL%ICHEM, GEMSL%IAERO, KDIM%KLEVSN , KDIM%KLEVI  , KDIM%KDHVTLS, KDIM%KDHFTLS, KDIM%KDHVTSS, KDIM%KDHFTSS, &
    & KDIM%KDHVTTS, KDIM%KDHFTTS, KDIM%KDHVTIS, KDIM%KDHFTIS, &
    & IKDHVCO2S,IKDHFCO2S,IKDHVBVOCS,IKDHVVEGS,IKDHFVEGS, &
    & PDIAG%ITYPE, PDIAG%ICBOT , PDIAG%ICTOP,&
    & TSPHY  , LLKEYS%LLLAND, PSURF%ITVL   , PSURF%ICO2TYP, PSURF%ITVH  , PSURF%PCVL  , PSURF%PCVH   , PSURF%PCUR, &
    & PSURF%PLAIL  , PSURF%PLAIH  , PSURF%PLAILP  , PSURF%PLAIHP  , PSURF%PAVGPAR, PSURF%PSD_VF(:,YSD_VF%YISOP_EP%MP), &
    & PSURF%PSD_VF(:,YSD_VF%YFWET%MP) , PSURF%PSP_SG(:,:,YSP_SG%YF%MP9), &
    & PSURF%PSP_SG(:,:,YSP_SG%YR%MP9), PAUX%PMU0 , SURFL%ZHSDFOR, &
    !  & ZR0VT  , &
    & state%u     , state%v     , state%T     , state%q     , state%tke ,&
    & state%cld(:,:,NCLDQL) , state%cld(:,:,NCLDQI) , state%a , GEMSL%ZCEN , &
    & PAUX%PRS1  , PAUX%PRSF1 , PAUX%PGEOM1 , PAUX%PGEOMH , PAUX%PGELAT , PSURF%PSP_RR(:,YSP_RR%YT%MP9) , &
    & PSURF%PSP_SB(:,:,YSP_SB%YT%MP9) , PSURF%PSP_SB(:,:,YSP_SB%YQ%MP9)   , &
    & FLUX%PFRSO(:,KDIM%KLEV)   , FLUX%PFRTH(:,KDIM%KLEV)   , PSURF%PEMIS  , PRAD%PHRLW  , PRAD%PHRSW  , &
    & PSURF%PSP_SG(:,:,YSP_SG%YT%MP9)  , PSURF%PSP_SB(:,:,YSP_SB%YTL%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLICD%MP9) , PSURF%PSP_SL(:,YSP_SL%YLICT%MP9) , &
    & PSURF%PSP_SL(:,YSP_SL%YLMLT%MP9) , &
    & PSURF%PSD_VF(:,YSD_VF%YCIL%MP), &
    & PSURF%PSD_VF(:,YSD_VF%YSST%MP)   , PSURF%ISOTY  , SURFL%ZFRTI  , SURFL%ZALBTI , &
    & PSURF%PSD_VD(:,YSD_VD%YALB%MP), SURFL%ZALBD  , &
    & PAUX%PGELAM, &
    & PSURF%PSD_VF(:,YSD_VF%YAERLTS%MP),PSURF%PSD_VF(:,YSD_VF%YAERSCC%MP),&
    & GEMSL%ZAERMAP, GEMSL%ZAERFLX, GEMSL%ZAERLIF,  GEMSL%ZAERSRC, &
    & PSURF%PSD_VF(:,YSD_VF%YDSF%MP), PSURF%PSD_VF(:,YSD_VF%YDSZ%MP), &
    & SURFL%ZHSDFOR, PSURF%PSD_VF(:,YSD_VF%YLSM%MP), SURFL%ZWLMX, &
    & PSURF%PSD_WS(:,YSD_WS%YCHAR%MP)  , PSURF%PSD_WS(:,YSD_WS%YCHARHQ%MP), &
    & PSURF%PSD_VF(:,YSD_VF%YUCUR%MP)  , PSURF%PSD_VF(:,YSD_VF%YVCUR%MP), &
    & PSURF%PSD_WS(:,YSD_WS%YUSTOKES%MP),PSURF%PSD_WS(:,YSD_WS%YVSTOKES%MP), &
    & AUXL%ZTSKRAD, GEMSL%ZCFLX , GEMSL%ZDDVLC,  GEMSL%ZAERDDP, AUXL%ZSOTEU , AUXL%ZSOTEV , AUXL%ZSOBETA, &
    & SURFL%ZTHKICE, SURFL%ZSNTICE, ZGP2DSPP, &
    & LNEMOSICOUP, LLKEYS%LLSICE, &
    & PSURF%PSD_S2, PSURF%PSD_S3, &
    ! OUTPUT
    & ZZ0M  , ZZ0H  , &
    & PDIAG%PVDIS  , PDIAG%PVDISG, PERTL%ZDISSGW, FLUX%PFTLHEV, FLUX%PFTLHSB, FLUX%PFWSB  , &
    & PSURF%PSD_VD(:,YSD_VD%Y10U%MP)  , PSURF%PSD_VD(:,YSD_VD%Y10V%MP )  , PSURF%PSD_VD(:,YSD_VD%Y2T%MP)  , &
    & PSURF%PSD_VD(:,YSD_VD%Y2D%MP)  , PSURF%PSD_VD(:,YSD_VD%Y2SH%MP) , PDIAG%ZINV  , &
    & PSURF%PSD_VD(:,YSD_VD%YBLH%MP) , PDIAG%ZEIS, PDIAG%ZMFUB_SC, &
    & PSURF%PSD_VD(:,YSD_VD%Y10NU%MP) , PSURF%PSD_VD(:,YSD_VD%Y10NV%MP) , PSURF%PSD_VD(:,YSD_VD%YZUST%MP) , &
    & ZSSRFLTI, SURFL%ZEVAPSNW , ZEVAPMU , ZEXDIAG, ZI10FG  , PSURF%PSD_VD(:,YSD_VD%Y10FGCV%MP), PDIAG%IPBLTYPE, &
    ! Input tendencies
    & tendency%T, tendency%q, tendency%cld(:,:,NCLDQL), tendency%cld(:,:,NCLDQI), &
    & tendency%a, tendency%u, tendency%v, tendency%tke, tendency_dyn%tke, &
    ! OUTPUT TENDENDCIES
    & tendency_loc%T, tendency_loc%q, tendency_loc%cld(:,:,NCLDQL), tendency_loc%cld(:,:,NCLDQI), &
    & tendency_loc%a, tendency_loc%u, tendency_loc%v, tendency_loc%tke,&
    & ZTENC  , ZTSKE1  , &
    ! UPDATED FIELDS FOR TILES
    & ZUSTRTI, ZVSTRTI, ZAHFSTI, ZEVAPTI, ZTSKTI , &
    & SURFL%ZAHFTRTI, &
    !-UPDATED FIELDS FOR VEGETATION TYPES
    & ZANDAYVT,ZANFMVT,&
    ! FLUX OUTPUTS
    & FLUX%PDIFTS , FLUX%PDIFTQ , FLUX%PDIFTL , FLUX%PDIFTI , FLUX%PSTRTU , FLUX%PSTRTV , ZTOFDU , ZTOFDV , &
    & ZSTRDU , ZSTRDV , PDIAG%PKH_VDF, PDIAG%PKM_VDF, PDIAG%ZRI, &
    & ZAN    , PSURF%PSD_VD(:,YSD_VD%YIGPP%MP)    , ZRD    , ZRSOIL_STR    , &
    & PSURF%PSD_VD(:,YSD_VD%YIREC%MP), PSURF%PSD_VD(:,YSD_VD%YINEE%MP), PSURF%PSD_VD(:,YSD_VD%YICH4%MP), GEMSL%ZCFLXO, & 
    & GEMSL%ZBVOCFLUX, &
    ! DDH OUTPUTS
    & PDDHS%PDHTLS , PDDHS%PDHTSS , PDDHS%PDHTTS , PDDHS%PDHTIS, &
    & ZDHCO2S, ZDHBVOCS, SURFL%ZDHVEGS, &
    ! BFAS ADJUSTMENT COEFFICIENTS FOR CTESSEL CO2 VEGETATION FLUXES
    & PCGPP=PSURF%PSD_VF(:,YSD_VF%YCGPP%MP),PCREC=PSURF%PSD_VF(:,YSD_VF%YCREC%MP))

! key for shallow convection (always on)
DO JL=KDIM%KIDIA,KDIM%KFDIA
  LLKEYS%LLSHCV(JL) = .TRUE.
ENDDO

! Zero local tendencies
tendency_loc%T=0._JPRB
tendency_loc%q=0._JPRB
tendency_loc%cld(:,:,NCLDQL)=0._JPRB
tendency_loc%cld(:,:,NCLDQI)=0._JPRB
tendency_loc%a=0._JPRB
tendency_loc%u=0._JPRB
tendency_loc%v=0._JPRB
tendency_loc%tke=0._JPRB

! Release memory
DEALLOCATE (ZEXDIAG)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TURBULENCE_LAYER0',1,ZHOOK_HANDLE)
END SUBROUTINE TURBULENCE_LAYER0
