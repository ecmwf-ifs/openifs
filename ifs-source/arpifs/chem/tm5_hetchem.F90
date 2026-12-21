! (C) Copyright 2009- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE TM5_HETCHEM(YDCHEM,YDCOMPO,YDEAERSNK,YDEAERSRC,YDEAERATM,YGFL, &
                     & KIDIA, KFDIA,  KLON, KL, KLEV, KAEROC, KMODES, PTP, PRSF1, &
                     & PQP, PAP, PIP, PLP, PCLOUD_REFF, PHO2, &
                     & PNH4,PNO3_A, PSO4, PWETDIAM, PWETVOL,PND, &
                     & PAEROP,PSAD_AER,PSAD_CLD,PSAD_ICE, &
                     & PRR_HET)
 

!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!   evaluation of heterogeneous reaction rates 
!
!
!
!**   INTERFACE.
!     ----------
!          *TM5_hetchem* IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KL    :  Current level
! KLEV  :  Number of Levels
! KAEROC : dimension of aerosol field
! KMODES : number of GLOMAP modes in arrays
! PQP     (KLON,KLEV)         :  SPECIFIC HUMIDITY            (kg/kg)
! PTP     (KLON,KLEV)         :  TEMPERATURE                  (K)
! PAP     (KLON,KLEV)         :  CLOUD FRACTION               0..1  
! PIP     (KLON,KLEV)         :  ICWC                         (kg/kg)
! PLP     (KLON,KLEV)         :  LCWC                         (kg/kg)
! PRSF1(KLON,KLEV)             : FULL-LEVEL PRESSURE          (Pa)

! PAEROP(KLON,KLEV,KAEROC)  : Aerosol concentrations  (kg/kg)
!
!
! OUTPUTS:
! -------
! PRR_HET  (KLON,NREAC_HET)      : reaction rates
! PSAD_AER,PSAD_CLD,PSAD_ICE: surface area density for aerosol, cloud and ice, for diagnostics purposes
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        Vincent Huijnen / Jason Williams   *KNMI*
!        
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2018-09-25 extracted from tm5_calrates.F90



USE PARKIND1        , ONLY : JPIM     ,JPRB, JPRD
USE YOMHOOK         , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOM_YGFL        , ONLY : TYPE_GFLD
USE YOMCST          , ONLY : RPI  , RMD , RD, RNAVO
USE TM5_CHEM_MODULE , ONLY : NREAC_HET, XMH2O, XMAIR, &
                          & KN2O5_L, KN2O5_I, KN2O5_AER, &
                          & KHO2_L,  KHO2_I,  KHO2_AER , &
                          & KNO3_I,  KNO3_AER , &
                          & KH2O2_HET,  KHONO_HET

USE YOEAERATM       , ONLY : TEAERATM, YREAERATM
USE YOEAERSRC       , ONLY : TEAERSRC
USE YOEAERSNK       , ONLY : TEAERSNK
USE YOMCHEM         , ONLY : TCHEM
USE YOMCOMPO        , ONLY : TCOMPO


USE UKCA_MODE_SETUP, ONLY: NMODES, SIGMAG, MODE

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TCHEM),       INTENT(IN)    :: YDCHEM
TYPE(TCOMPO),      INTENT(IN)    :: YDCOMPO
TYPE(TEAERSNK),    INTENT(IN)    :: YDEAERSNK
TYPE(TEAERSRC),    INTENT(IN)    :: YDEAERSRC
TYPE(TEAERATM),    INTENT(IN)    :: YDEAERATM
TYPE(TYPE_GFLD),   INTENT(IN)    :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA, KLON, KL, KLEV, KAEROC, KMODES
REAL(KIND=JPRB),   INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),   INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),   INTENT(IN)    :: PQP(KLON,KLEV)
REAL(KIND=JPRB),   INTENT(IN)    :: PAP(KLON,KLEV)
REAL(KIND=JPRB),   INTENT(IN)    :: PIP(KLON,KLEV)
REAL(KIND=JPRB),   INTENT(IN)    :: PLP(KLON,KLEV)
REAL(KIND=JPRB),   INTENT(IN)    :: PCLOUD_REFF(KLON,KLEV)    
REAL(KIND=JPRB),   INTENT(IN)    :: PHO2(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PNH4(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PNO3_A(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PSO4(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PWETDIAM(KLON,KLEV,KMODES)
REAL(KIND=JPRB),   INTENT(IN)    :: PWETVOL(KLON,KLEV,KMODES)
REAL(KIND=JPRB),   INTENT(IN)    :: PND(KLON,KLEV,KMODES)

REAL(KIND=JPRB),   INTENT(IN)    :: PAEROP(KLON,KLEV,KAEROC)
REAL(KIND=JPRB),   INTENT(INOUT) :: PSAD_AER(KLON,KLEV), PSAD_CLD(KLON,KLEV), PSAD_ICE(KLON,KLEV)

REAL(KIND=JPRB),   INTENT(OUT)   :: PRR_HET(KLON,NREAC_HET)    

! * LOCAL 

INTEGER(KIND=JPIM)            :: JAER,ITYP,IBIN
INTEGER(KIND=JPIM)            :: IRH, JTAB

! * cloud and aerosol chemistry of n2o5, ho2 and no3
REAL(KIND=JPRB)               :: ZKT_LIQ_N2O5, ZKT_ICE_N2O5, ZKT_AER_N2O5
REAL(KIND=JPRB)               :: ZKT_LIQ_HO2,ZKT_ICE_HO2, ZKT_AER_HO2
REAL(KIND=JPRB)               :: ZKT_AER_NO3, ZKT_ICE_NO3 
REAL(KIND=JPRB)               :: ZKT_AER_H2O2, ZKT_ICE_H2O2, ZKT_AER_HONO, ZKT_ICE_HONO
REAL(KIND=JPRB)               :: ZRHO_AER, ZRH,ZWV, ZTR, ZR_EFF, ZM_AER, ZRHO_P, ZVFRAC

REAL(KIND=JPRB), PARAMETER    :: ZR_NO3_A=0.2E-4_JPRB ! cm (guess value for nitrate particles. Assume also for ammonia)

! Specifics related to HO2 heterogeneous chemistry (Thornton et al., JGR 2008)
REAL(KIND=JPRB):: ZDG, ZM_CLD,ZM_ICE,ZSAD_CLOUD,ZSAD_ICE,ZR_ICE,ZRHO
REAL(KIND=JPRD):: ZCONC_HO2, ZNUM, ZK_EFF
REAL(KIND=JPRD):: ZDENOM
REAL(KIND=JPRB):: ZHPL_FIX=3.16227E-6_JPRB ! is rain water ph=5.5 H+ 
REAL(KIND=JPRB), PARAMETER :: ZK_EQ  = 2.1E-5_JPRB 
REAL(KIND=JPRB), PARAMETER :: ZHNRYA=4.0E3_JPRB ! Hanson et al., 1992
REAL(KIND=JPRB), PARAMETER :: ZHNRYB=5900.0_JPRB ! Hanson et al., 1992
REAL(KIND=JPRB)            :: ZH_HO2 ! Henry constant for  HO2
REAL(KIND=JPRB)            :: ZH_EFF      ! Effective HO2 henry constant
REAL(KIND=JPRB), PARAMETER :: ZK1A=2.4E9_JPRB, ZK1B=-2.36E3_JPRB    ! Reaction rate constants
REAL(KIND=JPRB), PARAMETER :: ZK2A=1.6E10_JPRB, ZK2B=-1.51E3_JPRB   ! for aq. phase HO2 ractions
REAL(KIND=JPRB)            :: ZK1, ZK2
!REAL(KIND=JPRB), PARAMETER :: ZALPH_HO2I  = 1./ 0.5       ! Inverse of Alpha
REAL(KIND=JPRB), PARAMETER :: ZALPH_HO2I  = 1._JPRB/ 0.05_JPRB   ! Inverse of Alpha. Reduced value according to Whalley

! tracer masses
REAL(KIND=JPRB), PARAMETER    :: ZM_HO2    = (1.0_JPRB+2.0_JPRB*16.0_JPRB)/6.02E23_JPRB *1.0E-3_JPRB ! HO2 mass, kg/molec
REAL(KIND=JPRB), PARAMETER    :: ZM_N2O5   = (2.0_JPRB*14._JPRB+5.0_JPRB*16._JPRB)/6.02E23_JPRB *1.0E-3_JPRB ! N2O5 mass, kg/molec
REAL(KIND=JPRB), PARAMETER    :: ZM_NO3    = (14._JPRB+3.0_JPRB*16._JPRB)/6.02E23_JPRB *1.0E-3_JPRB          ! NO3 mass, kg/molec
!REAL(KIND=JPRB), PARAMETER    :: ZM_HNO3   = (1.0_JPRB+14._JPRB+3.0_JPRB*16._JPRB)/6.02E23_JPRB *1.0E-3_JPRB ! HNO3 mass, kg/molec
REAL(KIND=JPRB), PARAMETER    :: ZM_H2O2   = (2.0_JPRB+2*16._JPRB)/6.02E23_JPRB *1.0E-3_JPRB                 ! H2O2 mass, kg/molec
REAL(KIND=JPRB), PARAMETER    :: ZM_HONO   = (1.0_JPRB+14._JPRB+2.0_JPRB*16._JPRB)/6.02E23_JPRB *1.0E-3_JPRB ! HONO mass, kg/molec



! Assumed uptake coefficients.
REAL(KIND=JPRB)                 :: ZG_HO2_L    ! Thornton 
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_HA = 0.1     ! default setting for HO2 uptake on aerosol: Ha et al., GMD 2021; 
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_I=0.025_JPRB ! cooper & abbatt, 1996.
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_DD=0.03_JPRB  ! IUPAC M2 V.A2.2
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_SO4=0.05_JPRB ! IUPAC VI.A4.2 HET_SL_2
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_SS=0.1_JPRB ! IUOAC VI.A4.02 HET_SALTS_2
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_OM=0.0004_JPRB ! IUPAC HET_Org_ID
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_BC=0.001 ! Assumed
REAL(KIND=JPRB), PARAMETER      :: ZG_HO2_NO3A=0.005 ! same assumption as for NO3
REAL(KIND=JPRB)                 :: ZG_HO2


!gamma values for N2O5 uptake 
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_I=0.02_JPRB  ! 
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_SS=0.02_JPRB ! valid for both HNO3 and ClNO2 production
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_DD=0.01_JPRB ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_OM=0.02_JPRB
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_BC=0.01_JPRB ! Tang et al., ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_SO4=0.02_JPRB ! e.g. Macintyre and Evans, ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_N2O5_NO3A=0.002_JPRB ! Factor 10 lower than SO4, see Zhang, Jacob et al., ACP 2012
REAL(KIND=JPRB)               :: ZG_N2O5_L, ZG_N2O5


! gamma values for NO3 uptake
REAL(KIND=JPRB)               :: ZG_NO3
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_I = 0.004_JPRB    ! IUPAC V.A1.9 HI9
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_DD = 0.012        ! IUPAC V.A2.5 MD5
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_SS = 0.05         ! IUPAC V.A4.7 HET_SL_7
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_SO4 = 0.0016_JPRB ! maximum value suggested in IUPAC HET_SL_6
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_NO3A = 0.005_JPRB ! IUPAC_HET_O_11
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_BC = 0.0001_JPRB
REAL(KIND=JPRB), PARAMETER    :: ZG_NO3_OM = 0.0001_JPRB

! gamma values for H2O2 uptake
REAL(KIND=JPRB)               :: ZG_H2O2
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_I=0.02_JPRB ! IUPAC V.A1.5 HI5
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_SS=0.002 ! Test
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_DD=0.0006 ! Pradhan ACP 2010
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_OM=0.0001 ! Assumed
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_BC=0.0001 ! Assumed
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_SO4=0.001 ! assumed
REAL(KIND=JPRB), PARAMETER    :: ZG_H2O2_NO3A=0.0001 ! Factor 10 lower than SO4, see Zhang, Jacob et al., ACP 2012

! gamma values for HONO uptake
REAL(KIND=JPRB)               :: ZG_HONO
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_I=0.0001_JPRB ! IUPAC V.A1.11 HI11
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_SS=0.002    !
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_DD=0.00016 ! IUPAC VI.A4.7
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_OM=0.0001
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_BC=0.0001 ! 
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_SO4=0.002 ! assumed
REAL(KIND=JPRB), PARAMETER    :: ZG_HONO_NO3A=0.002 ! Factor 10 lower than SO4, see Zhang, Jacob et al., ACP 2012

! Coefficients when using GLOMAP aerosol, specified per mode
! MODE_NAMES=(/'nuc_sol','ait_sol','acc_sol','cor_sol','ait_ins','acc_ins','cor_ins'/)
REAL(KIND=JPRB),DIMENSION(7), PARAMETER    :: ZG_N2O5_MODE= &
  &         (/0.02     ,  0.02    , 0.02    , 0.02    , 0.01    , 0.01    , 0.01     /)
REAL(KIND=JPRB),DIMENSION(7), PARAMETER    :: ZG_NO3_MODE= &
  &         (/0.01     ,  0.01    , 0.01    , 0.01    , 0.00    , 0.00    , 0.00     /)


REAL(KIND=JPRD)               :: ZC_THERMAL_NO3, ZC_THERMAL_N2O5, ZC_THERMAL_HO2, ZC_THERMAL_H2O2, ZC_THERMAL_HONO

REAL(KIND=JPRB)               :: ZSAD_AER,ZSAD_AERT

! * Reduced efficiency of heterogeneous chemistry on clouds due to subgrid scale effects
REAL(KIND=JPRB)               :: ZCC, ZSGS_MIX_HO2,ZSGS_MIX_N2O5
! Ratio of ambient HO2 concenrtations outside / inside cloud
!REAL(KIND=JPRB), PARAMETER    :: ZHO2_Ratio = 10.0 


! * help variables
REAL(KIND=JPRB)      :: ZTEMP

REAL(KIND=JPRB)      :: ZR_CLOUD
REAL(KIND=JPRB)      :: ZAIRD, ZDIAMW


REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JL, JMODE


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "abor1.intfb.h"


IF (LHOOK) CALL DR_HOOK('TM5_HETCHEM',0,ZHOOK_HANDLE )
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, YCHEM=>YGFL%YCHEM, &
 & RRHTAB=>YDEAERSNK%RRHTAB, RSSGROWTH_RHTAB=>YDEAERSNK%RSSGROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDEAERSNK%RSSDENS_RHTAB, &
 & RRHO_DD=>YDEAERSNK%RRHO_DD, RRHO_SS=>YDEAERSNK%RRHO_SS, &
 & RRHO_SO4=>YDEAERSNK%RRHO_SO4, &
 & RRHO_ASH=>YDEAERSNK%RRHO_ASH, &
 & RRHO_SOA=>YDEAERSNK%RRHO_SOA, &
 & RRHO_OM=>YDEAERSNK%RRHO_OM, &
 & RRHO_BC=>YDEAERSNK%RRHO_BC, &
 & RRHO_NI=>YDEAERSNK%RRHO_NI, &
 & RRHO_AM=>YDEAERSNK%RRHO_AM, &
 & RMMD_DD=>YDEAERSNK%RMMD_DD, RMMD_SS=>YDEAERSNK%RMMD_SS, &
 & RMMD_SO4=>YDEAERSNK%RMMD_SO4, &
 & RMMD_ASH=>YDEAERSNK%RMMD_ASH, &
 & RMMD_SOA=>YDEAERSNK%RMMD_SOA, &
 & RMMD_OM=>YDEAERSNK%RMMD_OM, &
 & RMMD_BC=>YDEAERSNK%RMMD_BC, &
 & RMMD_NI=>YDEAERSNK%RMMD_NI, &
 & RMMD_AM=>YDEAERSNK%RMMD_AM, &
 & RRHO_WAT=>YDEAERSNK%RHO_WAT, &
 & RSO4GROWTH_RHTAB=>YDEAERSNK%RSO4GROWTH_RHTAB,             &
 & RNI1GROWTH_RHTAB=>YDEAERSNK%RNI1GROWTH_RHTAB,             &
 & RNI2GROWTH_RHTAB=>YDEAERSNK%RNI2GROWTH_RHTAB,             &
 & RAMGROWTH_RHTAB=>YDEAERSNK%RAMGROWTH_RHTAB,             &
 & ROMGROWTH_RHTAB=>YDEAERSNK%ROMGROWTH_RHTAB,             &
 & RSOAAGROWTH_RHTAB=>YDEAERSNK%RSOAAGROWTH_RHTAB,             &
 & RSOABGROWTH_RHTAB=>YDEAERSNK%RSOABGROWTH_RHTAB,             &
 & NTYPAER=>YDEAERATM%NTYPAER, &
 & YAERO_DESC=>YREAERATM%YAERO_DESC, &
 & RSS_DRY_DIAFAC=>YDEAERATM%RSS_DRY_DIAFAC, &
 & RSS_DRY_MASSFAC=>YDEAERATM%RSS_DRY_MASSFAC,AERO_SCHEME=>YDCOMPO%AERO_SCHEME )





! Introduce check on NMODES
IF (TRIM(AERO_SCHEME)=="glomap") THEN
  IF (NMODES /= 7_JPIM) THEN
    CALL ABOR1("GLOMAP NMODES not equal to 7 - please check and modify ZG_N2O5_MODE")
  ENDIF
  IF (KMODES /= NMODES) THEN
    CALL ABOR1("GLOMAP KMODES not equal to NMODES")
  ENDIF
ENDIF


!0.0 Initialization of output rate to zero:

PRR_HET(KIDIA:KFDIA,1:NREAC_HET)=0._JPRB

!1.0 calculate heterogeneous removal constants of n2o5, ho2 and no3
!*   via kt=(r/Dg + 4/vgamma)^{-1} * A [cm2/cm3]
!*   on liquid and ice cloud and aerosol
!*   to be included in gas phase chemistry

DO JL = KIDIA,KFDIA
 
    ZR_CLOUD = 0._JPRB
    ZR_ICE = 0._JPRB
    !* 5.1 Liquid / Ice Cloud uptake

    IF(PCLOUD_REFF(JL,KL)>=9.0_JPRB) ZR_CLOUD = (PCLOUD_REFF(JL,KL)-2.0_JPRB)/1E4_JPRB
    IF(PCLOUD_REFF(JL,KL)>=6.0_JPRB  .AND. PCLOUD_REFF(JL,KL)<9.0_JPRB) THEN
      ZR_CLOUD=(PCLOUD_REFF(JL,KL)-1.0_JPRB)/1E4_JPRB
    ENDIF
    IF(PCLOUD_REFF(JL,KL) < 6.0_JPRB) ZR_CLOUD = (PCLOUD_REFF(JL,KL)-0.25_JPRB)/1E4_JPRB

    ZTEMP=PTP(JL,KL)
    ! air density (kg/m3)
    ZRHO = PRSF1(JL,KL)/(RD*ZTEMP)
! added - is this correct?  
    ZAIRD = 7.24291E16_JPRB*PRSF1(JL,KL)/ZTEMP
    ZSAD_ICE = 0._JPRB

    ! default ice particle radius [cm]
    ZR_ICE=5.E-3_JPRB 
    IF(PIP(JL,KL)>1.0E-10_JPRB .AND. PAP(JL,KL) > 1E-2_JPRB ) THEN
      !  [kg/kg] -> [gr/m3]
      ZM_ICE=PIP(JL,KL)*ZRHO * 1E3_JPRB / PAP(JL,KL)
 
      ! in-cloud ICE SAD: units cm2/cm-3
      ZSAD_ICE=1.0E-4_JPRB*ZM_ICE**0.9_JPRB

      ! calculate the ZR_ICE using the relationship of Fu (1996)
      ZR_ICE=(0.8179_JPRB)*((ZM_ICE*1E-6_JPRB)/ZSAD_ICE)
  
      ! Maximize radius...
      ZR_ICE = MIN(ZR_ICE,1._JPRB)

      ! the value adopted in von Kuhlmann and Lawrence is too low
      ! VH 7 August 2023: actually, the ice SAD appears on the high side
      !    i.e. higher than Huijnen et al. (ACPD 2014) or Ha et al., (GMD 2021)
      !    Therefore, comment out the scaling by factor 10. 
      ! ZSAD_ICE=10_JPRB*ZSAD_ICE

      ! VH increase again the SAD-ICE, to test increase loss efficiencies.
      ! The factor 3 is following eqn 3 in Ha et al. GMD 14, 3813-3841, 2021.
      ZSAD_ICE=3_JPRB*ZSAD_ICE
    ENDIF


    ! kg/kg -> g/cm^3
    ZM_CLD = 0._JPRB
    IF (PAP(JL,KL) > 1E-2_JPRB)  ZM_CLD=PLP(JL,KL)*ZRHO * 1E-3_JPRB / PAP(JL,KL)

    ! cloud SAD  [cm^2/cm^3] in cloudy part only
    ZSAD_CLOUD=3.0_JPRB * ZM_CLD / ( RRHO_WAT*1.E-3_JPRB * ZR_CLOUD ) 

    ! The surface area density for ice particles in now linked to
    ! the IWC by the parameterization of Heymsfield and McFarquar (1996)
    ! and the effective radii from Fu (1996)
    ZDG=0.1E5_JPRB/PRSF1(JL,KL)     !simple approximation for diffusion coeff. [cm2/s]
    ZG_N2O5_L = 2.7E-5_JPRB*EXP(1800._JPRB/ZTEMP)
    ZC_THERMAL_N2O5 = SQRT (8_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_N2O5 ) )  * 1E2_JPRB ! m/s -> cm/sec
    ZC_THERMAL_HO2  = SQRT (8_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_HO2  ) )  * 1E2_JPRB ! m/s -> cm/sec
    ZC_THERMAL_NO3  = SQRT (8.0_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_NO3))   * 1.0E2_JPRB ! m/s -> cm/sec
    !ZC_THERMAL_HNO3  = SQRT (8.0_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_HNO3)) * 1.0E2_JPRB ! m/s -> cm/sec 
    ZC_THERMAL_H2O2 = SQRT (8.0_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_H2O2))  * 1.0E2_JPRB ! m/s -> cm/sec
    ZC_THERMAL_HONO = SQRT (8.0_JPRB*1.38E-23_JPRB *ZTEMP /(RPI* ZM_HONO))  * 1.0E2_JPRB ! m/s -> cm/sec 
        
    ZKT_LIQ_N2O5 =1._JPRB/(ZR_CLOUD/ZDG  + 4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_L))
    ZKT_ICE_N2O5 =1._JPRB/(ZR_ICE/ZDG    + 4._JPRB/(ZC_THERMAL_N2O5* ZG_N2O5_I))
    ZKT_ICE_NO3  = 1.0_JPRB/(ZR_ICE/ZDG    + 4.0_JPRB/(ZC_THERMAL_NO3*ZG_NO3_I))
    !VH ZKT_ICE_HNO3 = 1.0_JPRB/(ZR_ICE/ZDG    + 4.0_JPRB/(ZC_THERMAL_HNO3*ZG_HNO3_I))
    ZKT_ICE_H2O2 = 1.0_JPRB/(ZR_ICE/ZDG    + 4.0_JPRB/(ZC_THERMAL_H2O2*ZG_H2O2_I))
    ZKT_ICE_HONO = 1.0_JPRB/(ZR_ICE/ZDG    + 4.0_JPRB/(ZC_THERMAL_HONO*ZG_HONO_I))
        
    ! Scaling factor accounting for subgrid-scale mixing within time step.
    ! ZSGS_MIX=0 if CC=0, and 1 if CC=1; ZSGS_MIX is lower than CC for 0<CC<1 ,reducing the effective reaction rate

    ZCC = MIN(0.99_JPRB,PAP(JL,KL))

! Sub grid scale effects for HO2 and N2O5 - switched off i, i.e. set to 1.0 
  ! ZSGS_MIX for HO2: inspired by Cariolle (JGR paper)
  ! ZSGS_MIX_HO2=ZCC * (1._JPRB - EXP(-0.1_JPRB/(1._JPRB-ZCC)))
    ZSGS_MIX_HO2=0.0_JPRB
    IF (ZCC > 1E-2_JPRB) THEN
!      ZSGS_MIX_HO2 = ZCC / ((1.-ZCC)*ZHO2_Ratio+ZCC)
!     no sub scale effect 
!VH       ZSGS_MIX_HO2 = 1.0_JPRB
      ZSGS_MIX_HO2 = ZCC
    ENDIF


!    No sub scale effect   
    ZSGS_MIX_N2O5=ZCC
    ! Compute N2O5 reaction on cloud and ice:
    PRR_HET(JL,KN2O5_L)=(ZKT_LIQ_N2O5*ZSAD_CLOUD)* ZSGS_MIX_N2O5  ! Apply SGS scaling
    PRR_HET(JL,KN2O5_I)=(ZKT_ICE_N2O5*ZSAD_ICE)  * ZSGS_MIX_N2O5
    ! Effective Henry's constant for HO2, enhanced by H+
    ZTR=(1.0_JPRB/ZTEMP-1.0_JPRB/298.0_JPRB)
    ZH_HO2=ZHNRYA*EXP(ZHNRYB * ZTR)  
    ZH_EFF=ZH_HO2*(1._JPRB+ZK_EQ/ZHPL_FIX)
    
    ! Effective reaction rate defining partitioning between HO2(aq) and O2-(aq)
    ZK1 = ZK1A* EXP(ZK1B/ZTEMP)
    ZK2 = ZK2A* EXP(ZK2B/ZTEMP)
    ZNUM  = ZK1 + ZK_EQ/ZHPL_FIX * ZK2
    ZDENOM= ( 1_JPRB +  ZK_EQ / ZHPL_FIX)**2_JPIM
    ZK_EFF =ZNUM/ZDENOM 
    
    ! Now compute eq. 7 from Thornton et al.
    ! For stability purposes introduce lower bound of concentration of 1. 
    ZCONC_HO2 = MAX(PHO2(JL) / 33._JPRB *ZAIRD*RMD ,1.0_JPRB)
    ZNUM = 3._JPRB * ZC_THERMAL_HO2 * RNAVO
    ZDENOM = 8000._JPRB * (ZH_EFF *8.314E-2_JPRB*ZTEMP)**2_JPIM * ZK_EFF * ZCONC_HO2 *ZR_CLOUD
    ZG_HO2_L=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
    ZG_HO2_L=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2_L))


    ! Apply HO2 uptake on cloud & ice
    ZKT_LIQ_HO2=1._JPRB/(ZR_CLOUD/ZDG+4._JPRB/(ZC_THERMAL_HO2*ZG_HO2_L))
    ZKT_ICE_HO2=1._JPRB/((ZR_ICE/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2_I)))
    PRR_HET(JL,KHO2_L)=(ZKT_LIQ_HO2*ZSAD_CLOUD) * ZSGS_MIX_HO2
    PRR_HET(JL,KHO2_I)=(ZKT_ICE_HO2*ZSAD_ICE) * ZSGS_MIX_HO2
    !
    ! JEW : Additional Ice Reactions
    ! 
    PRR_HET(JL,KNO3_I)= (ZKT_ICE_NO3*ZSAD_ICE) * ZCC
    ! PRR_HET(JL,KHNO3_I)= (ZKT_ICE_HNO3*ZSAD_ICE) * ZCC 
    PRR_HET(JL,KH2O2_HET)=(ZKT_ICE_H2O2*ZSAD_ICE) * ZCC 
    PRR_HET(JL,KHONO_HET)=(ZKT_ICE_HONO*ZSAD_ICE) * ZCC                      
            

    ! export cloud surface area
    PSAD_CLD(JL,KL)=ZSAD_CLOUD
    ! export ice SAD...
    PSAD_ICE(JL,KL)=ZSAD_ICE


    !* 5.2 uptake on aerosol

    PRR_HET(JL,KN2O5_AER) = 0._JPRB
    PRR_HET(JL,KHO2_AER) = 0._JPRB
    PRR_HET(JL,KNO3_AER) = 0._JPRB
    ZSAD_AERT=0.

    ! relative humidity
    ZTR = 1._JPRB - 373.15_JPRB/ZTEMP
    ZWV = EXP((((-.1299_JPRB*ZTR-.6445_JPRB)*ZTR-1.976_JPRB)*ZTR+13.3185_JPRB)*ZTR)
    ZRH = PQP(JL,KL)*PRSF1(JL,KL)*XMAIR /(XMH2O* 1013.25_JPRB*ZWV)
    ZRH = MAX(MIN(ZRH,99.9_JPRB),0.01_JPRB)   !limit rh between 0-100%

    ! Get table index...
    DO JTAB=1,12
      IF (ZRH > RRHTAB(JTAB)) THEN
        IRH = JTAB
      ENDIF
    ENDDO
    
    IF ( YDCHEM%LCHEM_AEROI .AND. TRIM(AERO_SCHEME)=="aer" ) THEN
            
      DO JAER=1,KAEROC

        ! Baseline values
        ZVFRAC=1.0_JPRB
        ZRHO_AER=RRHO_SO4*1.E-3_JPRB

        ! initialize gamma values
        ZG_NO3=0.0
        ZG_N2O5=0.0
        ZG_HO2=0.0
        ZG_H2O2=0.0
        ZG_HONO=0.0

        !kg/kg->g/cm^3 baseline value, if no trace-gas specific modification
        ZM_AER=PAEROP(JL,KL,JAER)*ZRHO * 1E-3_JPRB

        ITYP=YAERO_DESC(JAER)%NTYP
        IBIN=YAERO_DESC(JAER)%NBIN
        IF (ITYP==1 ) THEN
          ! Sea salt...
          ! kg/kg -> g/cm^3 ... specific for sea salt
          ZM_AER=PAEROP(JL,KL,JAER)*RSS_DRY_MASSFAC*ZRHO * 1E-3_JPRB
          ! effective wet particle radius
          ZR_EFF=RMMD_SS(IBIN)*1E-4_JPRB*RSS_DRY_DIAFAC * RSSGROWTH_RHTAB(IRH)
          ! Aerosol density
          ZRHO_AER=RRHO_SS(IBIN)*1E-3_JPRB
          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0_JPRB / RSSGROWTH_RHTAB(IRH)**3_JPIM
          ! Gamma values..
          IF(ZRH < 50._JPRB) THEN ! only apply to wet sea-salt
             ZG_N2O5=0.0
             ZG_NO3=0.0
             ZG_HO2=0.0
             ZG_H2O2=0.0
             ZG_HONO=0.0  
           ELSE
             ZG_N2O5=ZG_N2O5_SS
             ZG_NO3=ZG_NO3_SS
             ZG_HO2=ZG_HO2_SS
             ZG_H2O2=ZG_H2O2_SS
             ZG_HONO=ZG_HONO_SS
          ENDIF
        ELSEIF (ITYP==2) THEN
          ! Dust... (independent to RH)
          ZR_EFF=RMMD_DD(IBIN)*1.E-4_JPRB
          ! Aerosol density
          ZRHO_AER=RRHO_DD(IBIN)*1E-3_JPRB
          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0_JPRB 
          ! Gamma values..
          IF (ZRH < 50._JPRB) THEN 
            ! switch off for dry dust
            ZG_NO3=0.0
            ZG_N2O5=0.0
            ZG_HO2=0.0
            ZG_H2O2=0.0
            ZG_HONO=0.0
          ELSE
            ZG_N2O5=ZG_N2O5_DD
            ZG_NO3=ZG_NO3_DD
            ZG_HO2=ZG_HO2_DD
            ZG_H2O2=ZG_H2O2_DD
            ZG_HONO=ZG_HONO_DD
          ENDIF
        ELSEIF (ITYP==3) THEN
          ! POM
          ZR_EFF=RMMD_OM*1.E-4_JPRB * ROMGROWTH_RHTAB(IRH)
          ! Aerosol density
          ZRHO_AER=RRHO_OM*1.E-3_JPRB
          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0_JPRB / ROMGROWTH_RHTAB(IRH)**3_JPIM
          ! Gamma values..
          IF (IBIN == 1) THEN
            ! High reaction on hydrophylic ; NO3 same as N2O5
           IF(ZRH < 50._JPRB) THEN
            ZG_N2O5=0.0
            ZG_NO3=0.0
            ZG_HO2=0.0
            ZG_H2O2=0.0
            ZG_HONO=0.0
           ELSE
            ZG_N2O5=ZG_N2O5_OM
            ZG_NO3=ZG_N2O5_OM
            ZG_HO2=ZG_HO2_OM
            ZG_H2O2=ZG_H2O2_OM
            ZG_HONO=ZG_HONO_OM
           ENDIF
          ELSE
            ! For now hydrophobic reaction on OM not included
            CYCLE
            ! un future consider some reaction
            ! ZG_NO3 =0.0001
            ! ZG_N2O5=0.0001
          ENDIF

        ELSEIF (ITYP==4) THEN
          ! Black Carbon... (only hydrophylic...)

          ! Volume fraction dry over full aerosol particle
          ZR_EFF=RRHO_BC*1.E-4_JPRB
          ! Aerosol density
          ZRHO_AER=RRHO_BC*1.E-3_JPRB
          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0_JPRB
          ! Gamma values..
          IF (IBIN == 1) THEN
            ! reaction on hydrophylic ; NO3 same as N2O5
            IF(ZRH < 50._JPRB) THEN
             ZG_N2O5=0.0
             ZG_NO3=0.0
             ZG_HO2=0.0
             ZG_H2O2=0.0
             ZG_HONO=0.0
            ELSE
             ZG_N2O5=ZG_N2O5_BC
             ZG_NO3=ZG_NO3_BC
             ZG_HO2=ZG_HO2_BC
             ZG_H2O2=ZG_H2O2_BC
             ZG_HONO=ZG_HONO_BC
            ENDIF
          ELSE
            ! So far hydrophobic BC not included
            CYCLE
            ! In future consider reaction on hydrophobic
            ! ZG_NO3 =0.0001
            ! ZG_N2O5=0.0001
          ENDIF

        ELSEIF (ITYP==5) THEN
          ! Sulphate

          ! Volume fraction dry over full aerosol particle
          ZR_EFF=RMMD_SO4 *  1.E-4_JPRB*RSO4GROWTH_RHTAB(IRH)
          ! Aerosol density
          ZRHO_AER=RRHO_SO4*1.E-3_JPRB
          ! Volume fraction dry over full aerosol particle
          ZVFRAC = 1.0_JPRB / RSO4GROWTH_RHTAB(IRH)**3_JPIM
          ! Gamma values..
          ZG_N2O5=ZG_N2O5_SO4
          ZG_NO3=ZG_NO3_SO4
          ZG_HO2=ZG_HO2_SO4
          ZG_H2O2=ZG_H2O2_SO4
          ZG_HONO=ZG_HONO_SO4
        ELSEIF ( ITYP==6 .OR. ITYP==7) THEN
          ! Nitrate or Ammonium
          IF (ITYP == 6 .AND. IBIN ==1) THEN
            ! fine mode nitrate
            ! Volume fraction dry over full aerosol particle
            ZR_EFF=RMMD_NI(IBIN) * 1.E-4_JPRB * RNI1GROWTH_RHTAB(IRH)
            ! Aerosol density
            ZRHO_AER=RRHO_NI(IBIN)*1.E-3_JPRB
            ! Volume fraction dry over full aerosol particle
            ZVFRAC = 1.0_JPRB / RNI1GROWTH_RHTAB(IRH)**3_JPIM
          ENDIF
          IF (ITYP == 6 .AND. IBIN ==2) THEN
            ! coarse mode nitrate
            ! Volume fraction dry over full aerosol particle
            ZR_EFF=RMMD_NI(IBIN) * 1.E-4_JPRB * RNI2GROWTH_RHTAB(IRH)
            ! Aerosol density
            ZRHO_AER=RRHO_NI(IBIN)*1.E-3_JPRB
            ! Volume fraction dry over full aerosol particle
            ZVFRAC = 1.0_JPRB / RNI2GROWTH_RHTAB(IRH)**3_JPIM
          ENDIF
          IF (ITYP == 7) THEN
            ! Ammonium
            ! Volume fraction dry over full aerosol particle
            ZR_EFF=RMMD_AM * 1.E-4_JPRB * RAMGROWTH_RHTAB(IRH)
            ! Aerosol density
            ZRHO_AER=RRHO_AM*1.E-3_JPRB
            ! Volume fraction dry over full aerosol particle
            ZVFRAC = 1.0_JPRB / RAMGROWTH_RHTAB(IRH)**3_JPIM
          ENDIF
          ! Gamma values..
          ZG_N2O5=ZG_N2O5_NO3A
          ZG_NO3=ZG_NO3_NO3A
          ZG_HO2=ZG_HO2_NO3A
          ZG_H2O2=ZG_H2O2_NO3A
          ZG_HONO=ZG_HONO_NO3A
        ELSEIF (ITYP==8) THEN
          ! Secondary organic aerosol

          ! Volume fraction dry over full aerosol particle
          IF (IBIN==1) THEN
            ! Biogenic SOA
            ZR_EFF=RMMD_SOA*1.E-4_JPRB * RSOABGROWTH_RHTAB(IRH)
            ! Aerosol density
            ZRHO_AER=RRHO_SOA*1.E-3_JPRB

            ! Volume fraction dry over full aerosol particle
            ZVFRAC = 1.0_JPRB / RSOABGROWTH_RHTAB(IRH)**3_JPIM
          ELSE
             ! Anthropogenic SOA
            ZR_EFF=RMMD_SOA*1.E-4_JPRB * RSOAAGROWTH_RHTAB(IRH)
            ! Aerosol density
            ZRHO_AER=RRHO_SOA*1.E-3_JPRB

            ! Volume fraction dry over full aerosol particle
            ZVFRAC = 1.0_JPRB / RSOAAGROWTH_RHTAB(IRH)**3_JPIM
          ENDIF
          ! Gamma values..
          ZG_N2O5=ZG_N2O5_OM
          ZG_NO3=ZG_NO3_OM
          ZG_HO2=ZG_HO2_OM
          ZG_H2O2=ZG_H2O2_OM
          ZG_HONO=ZG_HONO_OM
        ENDIF

        ! particle density (combination of dry aerosol + water)
        ZRHO_P = RRHO_WAT*1.E-3_JPRB*(1.0_JPRB-ZVFRAC) + ZVFRAC*ZRHO_AER 
        !aerosol SAD (cm^2/cm^3)
        ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
        ! accumulate total SAD
        ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

        ! NO3
        IF(ZG_NO3 > 0.0) THEN
         ZKT_AER_NO3=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0E4_JPRB*ZG_NO3)))
         PRR_HET(JL,KNO3_AER) = PRR_HET(JL,KNO3_AER) + ZKT_AER_NO3*ZSAD_AER
        ENDIF

        ! N2O5
        IF(ZG_N2O5 > 0.0) THEN
         ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5)))
         PRR_HET(JL,KN2O5_AER) = PRR_HET(JL,KN2O5_AER) + ZKT_AER_N2O5*ZSAD_AER
        ENDIF
        
        ! H2O2
        IF(ZG_H2O2 > 0.0) THEN
         ZKT_AER_H2O2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_H2O2*ZG_H2O2)))
         PRR_HET(JL,KH2O2_HET) = PRR_HET(JL,KH2O2_HET) + ZKT_AER_H2O2*ZSAD_AER
        ENDIF
        
        ! HONO
        IF(ZG_HONO > 0.0) THEN
         ZKT_AER_HONO=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HONO*ZG_HONO)))
         PRR_HET(JL,KHONO_HET) = PRR_HET(JL,KHONO_HET) + ZKT_AER_HONO*ZSAD_AER
        ENDIF

        ! HO2
        IF (ITYP == 2) THEN
          ! Bedjanian et al., ACPD 2013, suggest an inverse dependency on RH...
          ! with lower uptake with higher RH. This is not accounted for here.
          ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2_DD)))
        ELSE
          ! Following Thornton et al.
        !  ZDENOM = 8000._JPRB * (ZH_EFF *8.314E-2_JPRB*ZTEMP)**2_JPIM * ZK_EFF * ZCONC_HO2 *ZR_EFF
        !  ZG_HO2=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
        !  !VH IF(ZG_HO2 > 0.0) THEN
        !   ZG_HO2=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2))
        !   ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2)))
        ! Follow recommmendation by Ha et al., (GMD 2021)
          ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2_HA)))
          !VH ENDIF
        ENDIF
        PRR_HET(JL,KHO2_AER) = PRR_HET(JL,KHO2_AER) + ZKT_AER_HO2*ZSAD_AER
      ENDDO

      ! Output total aerosol SAD...
      PSAD_AER(JL,KL)=ZSAD_AERT




    ELSEIF ( YDCHEM%LCHEM_AEROI .AND. TRIM(AERO_SCHEME)=="glomap" ) THEN
      ! Alternative computation, in case of glomap aerosol scheme

      DO JMODE = 1,KMODES
        IF (MODE(JMODE)) THEN
          IF (PND(JL,KL,JMODE) > 1E-10_JPRB .AND. PWETDIAM(JL,KL,JMODE) > 1E-12_JPRB ) THEN 
            ! Median wet diameter (m -> cm)
            ZDIAMW=PWETDIAM(JL,KL,JMODE)*1E2_JPRB ! *EXP((-(SIGMAG(JMODE))**2_JPIM)/2._JPRB)
            ! SAD = pi*N * D^2*exp(2 sigma_g) (cm2/cm3)
            ZSAD_AER=(RPI*PND(JL,KL,JMODE) * ZDIAMW**2_JPIM ) ! EXP(2*(SIGMAG(JMODE))**2)
            !
            ZR_EFF=ZDIAMW*0.5_JPRB

           ! alternative.. leads to too high SAD?!
           ! SAD = pi*N * D^2*exp(2 sigma_g) (cm2/cm3)
           ! i.e. conversion from 'mean' to 'median'
           !ZDIAMW=PWETDIAM(JL,KL,JMODE)*1E2_JPRB  *EXP((-(SIGMAG(JMODE))**2_JPIM)/2._JPRB)
           !ZSAD_AER=(RPI*PND(JL,KL,JMODE) * ZDIAMW**2_JPIM ) * EXP(2*(SIGMAG(JMODE))**2_JPIM)

            ! accumulate total SAD
            ZSAD_AERT=ZSAD_AERT+ZSAD_AER 

            !N2O5...
            ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_MODE(JMODE))))
            PRR_HET(JL,KN2O5_AER) = PRR_HET(JL,KN2O5_AER) + ZKT_AER_N2O5*ZSAD_AER

            ! HO2... 
            ! Following Thornton et al.
            ! ZCONC_HO2 = MAX(PHO2(JL) / 33._JPRB *ZAIRD*RMD ,0._JPRB)
            ! ZNUM = 3. * ZC_THERMAL_HO2 * RNAVO
            ZDENOM = 8000._JPRB * (ZH_EFF *8.314E-2_JPRB*ZTEMP)**2_JPIM * ZK_EFF * ZCONC_HO2 *ZR_EFF
            ZG_HO2=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
            ZG_HO2=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2))
            ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2)))
            PRR_HET(JL,KHO2_AER) = PRR_HET(JL,KHO2_AER) + ZKT_AER_HO2*ZSAD_AER

            IF (ZG_NO3_MODE(JMODE) > 0._JPRB) THEN
              ZKT_AER_NO3=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0E4_JPRB*ZG_NO3_MODE(JMODE))))
              PRR_HET(JL,KNO3_AER) = PRR_HET(JL,KNO3_AER) + ZKT_AER_NO3*ZSAD_AER
            ENDIF
          ENDIF ! PND > 0
        ENDIF
      ENDDO

      !  additionally NO3_A and NH4 aerosol... 
      !  Conform that these chemistry tracers are used in GLOMAP. 
      ! kg/kg -> g/cm^3 
      ZM_AER=(PNO3_A(JL)+PNH4(JL))*ZRHO * 1E-3_JPRB

      ! Volume fraction dry over full aerosol particle. Assume similar to SO4...
      ZR_EFF=ZR_NO3_A * RNI1GROWTH_RHTAB(IRH)
      ZVFRAC = 1.0/ RNI1GROWTH_RHTAB(IRH)**3_JPIM
      ZRHO_P = RRHO_WAT*1.E-3_JPRB*(1.0-ZVFRAC) + ZVFRAC*RRHO_NI(1)*1.E-3_JPRB

      ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
      ZSAD_AERT=ZSAD_AERT+ZSAD_AER

    
      ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_NO3A)))

      ! Apply pozzoli et al. 2008:
      ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_Liao)))
      PRR_HET(JL,KN2O5_AER) = PRR_HET(JL,KN2O5_AER) + ZKT_AER_N2O5*ZSAD_AER

      ZDENOM = 8000._JPRB * (ZH_EFF *8.314E-2_JPRB*ZTEMP)**2_JPIM * ZK_EFF * ZCONC_HO2 *ZR_EFF
      ZG_HO2=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
      ZG_HO2=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2))
      ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2)))

      PRR_HET(JL,KHO2_AER) = PRR_HET(JL,KHO2_AER) + ZKT_AER_HO2*ZSAD_AER
      !VH ENDIF

      ZG_NO3=0.01
      ZKT_AER_NO3=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_NO3*ZG_NO3)))
      PRR_HET(JL,KNO3_AER) = PRR_HET(JL,KNO3_AER) + ZKT_AER_NO3*ZSAD_AER
   
      ! Output total aerosol SAD...
      PSAD_AER(JL,KL)=ZSAD_AERT




    ELSE ! LCHEM_AEROI false 
 
      !include chemical SO4 for heterogeneous reactions, as well as NO3 and NH4:
      ! kg/kg -> g/cm^3 
       ZM_AER=(PSO4(JL)+PNO3_A(JL)+PNH4(JL))*ZRHO * 1E-3_JPRB

      ! Volume fraction dry over full aerosol particle.
      ZR_EFF=ZR_NO3_A * RNI1GROWTH_RHTAB(IRH)
      ZVFRAC = 1.0/ RNI1GROWTH_RHTAB(IRH)**3_JPIM
      ZRHO_P = 1.E-3_JPRB*RRHO_WAT*(1.0-ZVFRAC) + ZVFRAC*RRHO_NI(1)*1.E-3_JPRB


      ZSAD_AER=3.0_JPRB * ZM_AER / ( ZRHO_P * ZR_EFF ) 
      ZSAD_AERT=ZSAD_AERT+ZSAD_AER
    
      ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_N2O5*ZG_N2O5_NO3A)))

      ! Apply pozzoli et al. 2008:
      ! ZKT_AER_N2O5=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(2.4e4_JPRB*Zg_n2o5_Liao)))
      PRR_HET(JL,KN2O5_AER) = PRR_HET(JL,KN2O5_AER) + ZKT_AER_N2O5*ZSAD_AER

      ZDENOM = 8000._JPRB * (ZH_EFF *8.314E-2_JPRB*ZTEMP)**2_JPIM * ZK_EFF * ZCONC_HO2 *ZR_EFF
      ZG_HO2=1._JPRB/( ZALPH_HO2I + ZNUM/ZDENOM  )
      ZG_HO2=MAX(1E-10_JPRB,MIN(1._JPRB,ZG_HO2))
      ZKT_AER_HO2=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(ZC_THERMAL_HO2*ZG_HO2)))

      PRR_HET(JL,KHO2_AER) = PRR_HET(JL,KHO2_AER) + ZKT_AER_HO2*ZSAD_AER
      !VH ENDIF

      ZG_NO3=0.01
      ZKT_AER_NO3=1._JPRB/((ZR_EFF/ZDG)+(4._JPRB/(3.0E4_JPRB*ZG_NO3)))
      PRR_HET(JL,KNO3_AER) = PRR_HET(JL,KNO3_AER) + ZKT_AER_NO3*ZSAD_AER
   
      ! Output total aerosol SAD...
      PSAD_AER(JL,KL)=ZSAD_AERT

    ENDIF


ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_HETCHEM',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_HETCHEM

