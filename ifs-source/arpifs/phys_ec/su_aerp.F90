! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE SU_AERP(YDEAERATM,YDML_PHY_AER,YDCOMPO)

!**** *SU_AERP*   - INITIALIZE MODULES YOEAERSRC, YOEAERSNK

!     PURPOSE.
!     --------
!           INITIALIZE YOEAERSRC AND YOEAERSNK, THE MODULES THAT CONTAINS 
!           COEFFICIENTS NEEDED TO RUN THE PROGNOSTIC AEROSOLS

!**   INTERFACE.
!     ----------
!        *CALL* *SU_AERP

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        YOEAERSRC, YOEAERSNK, YOEAERATM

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
!        JEAN-JACQUES MORCRETTE *ECMWF*
!        from O.BOUCHER (LOA, 1998-03) 

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2004-05-10
!        JJMorcrette 20070222 9bins for SS and DU for testing
!        SRémy       20160308 Update of conversion rates for SO2 to SO4
!        SRémy       20160621 dry matter SS, update of RHO, RMMD
!        SRémy       20160916 Add nitrates
!        SRémy       20170420 Wet deposition fraction for SS increased (0.2 -> 0.9)
!        SRémy       20171113 Add SOA
!        SRémy       20230403 Use Gong03 for SS aerosol emissions
!        P. Nabat    202309   Add TACTIC aerosol properties
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_AEROSOL_MOD , ONLY : MODEL_PHYSICS_AEROSOL_TYPE
USE PARKIND1                  , ONLY : JPRB , JPIM
USE YOMHOOK                   , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOEAEROP                  ,ONLY :  CORRALF_DD, CORRASY_DD, CORROMG_DD



USE YOEAERATM , ONLY : TEAERATM
USE YOMCOMPO  , ONLY : TCOMPO

IMPLICIT NONE


!*       0.5   LOCAL VARIABLES
!              ---------------

TYPE(TEAERATM)                  ,INTENT(INOUT) :: YDEAERATM
TYPE(MODEL_PHYSICS_AEROSOL_TYPE),INTENT(INOUT) :: YDML_PHY_AER
TYPE(TCOMPO)                    ,INTENT(INOUT) :: YDCOMPO
INTEGER(KIND=JPIM) :: IDU, ISS

!-- sea-salt (3 or 9 bins)
REAL(KIND=JPRB) :: ZSSFLX3(3)
REAL(KIND=JPRB) :: ZSSFLX9(9)
REAL(KIND=JPRB) :: ZMMD_SS3(3)
REAL(KIND=JPRB) :: ZMMD_SS9(9)

!-- desert dust (3 or 9 bins)
REAL(KIND=JPRB) :: ZMMD_DD3(3),ZRHO_DD3(3)
REAL(KIND=JPRB) :: ZMMD_DD6(6),ZRHO_DD6(6)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU_AERP',0,ZHOOK_HANDLE)
ASSOCIATE(RGRATE=>YDEAERATM%RGRATE, &
 & AERO_SCHEME=>YDCOMPO%AERO_SCHEME, &
 & LAERNITRATE=>YDCOMPO%LAERNITRATE, &
 & LAERSOA=>YDCOMPO%LAERSOA, &
 & LSEASALT_RH80=>YDEAERATM%LSEASALT_RH80, &
 & LAERDUST_NEWBIN=>YDEAERATM%LAERDUST_NEWBIN, &
 & RFRAER=>YDML_PHY_AER%YREAERSNK%RFRAER, &
 & RMMD_STRATSULF_BACK=>YDML_PHY_AER%YREAERSNK%RMMD_STRATSULF_BACK, &
 & RMMD_STRATSULF_VOLC=>YDML_PHY_AER%YREAERSNK%RMMD_STRATSULF_VOLC, &
 & RSIGMA_STRATSULF_VOLC=>YDML_PHY_AER%YREAERSNK%RSIGMA_STRATSULF_VOLC, &
 & RRHO_STRATSULF=>YDML_PHY_AER%YREAERSNK%RRHO_STRATSULF, &
 & RHO_ICE=>YDML_PHY_AER%YREAERSNK%RHO_ICE, RHO_WAT=>YDML_PHY_AER%YREAERSNK%RHO_WAT, &
 & RMMD_DD=>YDML_PHY_AER%YREAERSNK%RMMD_DD, &
 & RMMD_NI=>YDML_PHY_AER%YREAERSNK%RMMD_NI, &
 & RMMD_AM=>YDML_PHY_AER%YREAERSNK%RMMD_AM, &
 & RMMD_SS=>YDML_PHY_AER%YREAERSNK%RMMD_SS, &
 & RMMD_SOA=>YDML_PHY_AER%YREAERSNK%RMMD_SOA, &
 & RMMD_SO4=>YDML_PHY_AER%YREAERSNK%RMMD_SO4, &
 & RMMD_OM=>YDML_PHY_AER%YREAERSNK%RMMD_OM, &
 & RMMD_BC=>YDML_PHY_AER%YREAERSNK%RMMD_BC, &
 & RMMD_ASH=>YDML_PHY_AER%YREAERSNK%RMMD_ASH, &
 & RRHO_DD=>YDML_PHY_AER%YREAERSNK%RRHO_DD, &
 & RRHO_NI=>YDML_PHY_AER%YREAERSNK%RRHO_NI, &
 & RRHO_AM=>YDML_PHY_AER%YREAERSNK%RRHO_AM, &
 & RRHO_SS=>YDML_PHY_AER%YREAERSNK%RRHO_SS, &
 & RRHO_SOA=>YDML_PHY_AER%YREAERSNK%RRHO_SOA, &
 & RRHO_SO4=>YDML_PHY_AER%YREAERSNK%RRHO_SO4, &
 & RRHO_OM=>YDML_PHY_AER%YREAERSNK%RRHO_OM, &
 & RRHO_BC=>YDML_PHY_AER%YREAERSNK%RRHO_BC, &
 & RRHO_ASH=>YDML_PHY_AER%YREAERSNK%RRHO_ASH, &
 & NDDUST=>YDML_PHY_AER%YREAERSRC%NDDUST, &
 & RPCENT_SOIL=>YDML_PHY_AER%YREAERSRC%RPCENT_SOIL, &
 & RMMD_SOIL=>YDML_PHY_AER%YREAERSRC%RMMD_SOIL, &
 & RSIGMA_SOIL=>YDML_PHY_AER%YREAERSRC%RSIGMA_SOIL, &
 & RZ0SAL=>YDML_PHY_AER%YREAERSRC%RZ0SAL, &
 & RCV_KOK=>YDML_PHY_AER%YREAERSRC%RCV_KOK, &
 & RLAMBDA_KOK=>YDML_PHY_AER%YREAERSRC%RLAMBDA_KOK, &
 & RSIGMAS_KOK=>YDML_PHY_AER%YREAERSRC%RSIGMAS_KOK, &
 & RDS_KOK=>YDML_PHY_AER%YREAERSRC%RDS_KOK, &
 & RAEROSIZE_DD=>YDML_PHY_AER%YREAERSRC%RAEROSIZE_DD, &
 & RTRSIZE_DD=>YDML_PHY_AER%YREAERSRC%RTRSIZE_DD, &
 & REPSDD=>YDML_PHY_AER%YREAERSRC%REPSDD, &
 & ISIZE_DD=>YDML_PHY_AER%YREAERSRC%ISIZE_DD, &
 & INATS_DD=>YDML_PHY_AER%YREAERSRC% INATS_DD, &
 & INSOIL_DD=>YDML_PHY_AER%YREAERSRC% INSOIL_DD, &
 & INSOILMODE_DD=>YDML_PHY_AER%YREAERSRC%INSOILMODE_DD, &
 & ROMGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%ROMGROWTH_RHTAB, &
 & RDDGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RDDGROWTH_RHTAB, &
 & RSOAAGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSOAAGROWTH_RHTAB, &
 & RSOABGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSOABGROWTH_RHTAB, &
 & RNI1GROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RNI1GROWTH_RHTAB, &
 & RNI2GROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RNI2GROWTH_RHTAB, &
 & RRHTAB=>YDML_PHY_AER%YREAERSNK%RRHTAB, &
 & RRHTAB15=>YDML_PHY_AER%YREAERSNK%RRHTAB15, &
 & RSSGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSGROWTH_RHTAB, &
 & RSSGROWTH_RHTAB15=>YDML_PHY_AER%YREAERSNK%RSSGROWTH_RHTAB15, &
 & RAMGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RAMGROWTH_RHTAB, &
 & RSO4GROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSO4GROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSDENS_RHTAB, &
 & RSSDENS_RHTAB15=>YDML_PHY_AER%YREAERSNK%RSSDENS_RHTAB15, &
 & RHAMAKER=>YDML_PHY_AER%YREAERSNK%RHAMAKER, &
 & RSO2CV1=>YDML_PHY_AER%YREAERSNK%RSO2CV1, &
 & RSO2CV2=>YDML_PHY_AER%YREAERSNK%RSO2CV2, RSUCV1=>YDML_PHY_AER%YREAERSNK%RSUCV1, &
 & RSUCV2=>YDML_PHY_AER%YREAERSNK%RSUCV2, &
 & RVSO2CV1=>YDML_PHY_AER%YREAERSNK%RVSO2CV1, RVSO2CV2=>YDML_PHY_AER%YREAERSNK%RVSO2CV2, &
 & R_R=>YDML_PHY_AER%YREAERSNK%R_R, &
 & R_S=>YDML_PHY_AER%YREAERSNK%R_S, &
 & NTYPAER=>YDEAERATM%NTYPAER, &
 & RSSFLX=>YDML_PHY_AER%YREAERSRC%RSSFLX)

!-- For the ECMWF model, the following tables when dimensioned to 12 
!   can refer to 12 values of RH
!      (RHTAB, RHHO_SS)
!   or to 12 types/bins of aerosols with the following mapping: NTYPAER
!     1       1- 3  sea-salt  0.03 - 0.5 -  5  - 20 microns
!     2       4- 6  dust      0.03 - 0.5 - 0.9 - 20 microns
!     3       7- 8  POM    hydrophilic, hydrophobic
!     4       9-10  BC     hydrophilic, hydrophobic
!     5      11-12  SO4/SO2 including sulfate prognostic stratospheric aerosols
!     (SO4 is 11)
!     6      13-14  Nitrate fine and coarse
!     7      15     Ammonium
!     8      16     fly ash
!     9      17-18   volcanic SO2/SO4
!      (RVDPOCE, RVDSIC, RVDPLND, RVDPLIC)
!      (RVSEDOCE)

!-- parameters are:
! RFRxx       efficiency for in-cloud scavenging
! RALPHAR, S  efficiency for below-cloud scavenging
! RVDPyy      speed relevant to dry deposition
! RVSEDzz     speed relevant to sedimentation



!*      0.    INITIALISATION
!             --------------

RSSFLX(:)  = 0._JPRB

RRHO_DD(:) = 0._JPRB
RRHO_SS(:) = 0._JPRB
RRHO_NI(:) = 0._JPRB

RRHO_OM = 0._JPRB
RRHO_AM = 0._JPRB
RRHO_BC = 0._JPRB
RRHO_SOA = 0._JPRB
RRHO_SO4 = 0._JPRB
RRHO_ASH = 0._JPRB

RMMD_NI(:) = (/0._JPRB,0._JPRB/)
RMMD_OM = 0._JPRB
RMMD_AM = 0._JPRB
RMMD_BC = 0._JPRB
RMMD_SOA = 0._JPRB
RMMD_SO4 = 0._JPRB
RMMD_ASH = 0._JPRB
RMMD_STRATSULF_BACK=0.6_JPRB
RMMD_STRATSULF_VOLC=0.6_JPRB
RSIGMA_STRATSULF_VOLC=1.6_JPRB
RRHO_STRATSULF=1730._JPRB

!*      1.    PARAMETERS RELATED TO AEROSOL TYPES
!             -----------------------------------

! NMAXTAER is now PARAMETER in YOEAERATM


!*      2.    PARAMETERS RELATED TO SOURCES/SINKS
!             -----------------------------------

!- Rules of thummb for potential adjustment:
! *  FRxx efficiency parameter for in-cloud scavenging 
!         the greater, the more efficient (via an negative exponential)
! *  ALPHAR, ALPHAS efficiency for below-cloud scavenging
!         the greater, the more efficient (directly proportional)
! *  VSED sedimentation coefficient
!         the greater, the larger the sedimentation flux
! *  VDEP dry deposition 
!         the greater, the larger the loss in the lowermost layer

R_R = 0.001_JPRB
R_S = 0.001_JPRB

RFRAER = 0.5_JPRB

! Concrete-concrete-air, Kim et al 2010, "Source term models for fine particle resuspension from indoor surface"
RHAMAKER=5.E-20_JPRB

!*      2.1   SEA SALT
!             -------- 
!-- parameters related to SEA SALT: 12 relates to 12 values of relative humidity

RRHTAB = (/ 0._JPRB, 10._JPRB, 20._JPRB, 30._JPRB, 40._JPRB, 50._JPRB &
       & , 60._JPRB, 70._JPRB, 80._JPRB, 85._JPRB, 90._JPRB, 95._JPRB /)

! Version with 15 values of relative humidity
RRHTAB15 = (/ 0._JPRB, 10._JPRB, 20._JPRB, 30._JPRB, 40._JPRB, 50._JPRB, &
          & 60._JPRB, 65._JPRB, 70._JPRB, 75._JPRB, 80._JPRB, 85._JPRB, 90._JPRB,&
          & 95._JPRB, 97._JPRB /)

! SS hygroscopic growth (Tang et al 1997)

RSSGROWTH_RHTAB = (/ 1._JPRB, 1._JPRB, 1._JPRB, 1._JPRB, 1.442_JPRB, 1.555_JPRB,  &
                   & 1.666_JPRB, 1.799_JPRB, 1.988_JPRB, 2.131_JPRB, 2.361_JPRB, 2.876_JPRB/)
RSSDENS_RHTAB = (/2160._JPRB ,2160._JPRB ,2160._JPRB,  2160._JPRB,  1451.6_JPRB, 1367.9_JPRB, &
          &       1302.9_JPRB,1243.2_JPRB,1182.7_JPRB, 1149.5_JPRB,1111.6_JPRB, 1063.1_JPRB/)

! Versions with 15 humidities
RSSGROWTH_RHTAB15 = (/ 1.000_JPRB, 1.030_JPRB, 1.066_JPRB, 1.107_JPRB, 1.157_JPRB, 1.218_JPRB, &
            & 1.298_JPRB, 1.349_JPRB, 1.409_JPRB, 1.485_JPRB, 1.582_JPRB, 1.717_JPRB, &
            & 1.928_JPRB, 2.349_JPRB, 2.717_JPRB /)
RSSDENS_RHTAB15 = (/2160.0_JPRB, 2060.1_JPRB, 1958.5_JPRB, 1855.1_JPRB, 1749.5_JPRB, 1641.3_JPRB, &
            & 1529.9_JPRB, 1472.8_JPRB, 1414.4_JPRB, 1354.6_JPRB, 1293.0_JPRB, 1229.1_JPRB, &
            & 1162.0_JPRB, 1089.6_JPRB, 1057.9_JPRB /)

!* Growth factors corresponding to RH table as given in RRHTAB
! Modifications to account for three ammonium sulphate salts, polar organic compounds,
! and measured growth factors of WSOC following
! S.L. Clegg, et al., Atmospheric Environment 214 (2019) 116760
! considering here (b) (NH4)3H(SO4)2; (c) NH4HSO4;
! (d) polar organic compounds assuming a fully liquid mixture at all RH
!     and two types of high molecular weight water soluble organic compounds (WSOC)

RSO4GROWTH_RHTAB = &
         & (/1.00_JPRB,1.00_JPRB,1.00_JPRB,1.00_JPRB,1.169_JPRB,1.220_JPRB,&
         & 1.282_JPRB,1.363_JPRB,1.485_JPRB,1.581_JPRB,1.732_JPRB,2.085_JPRB/)
ROMGROWTH_RHTAB =  & ! (d) polar organic compounds assuming a fully liquid mixture at all RH, Fig.5
         & (/1.00_JPRB,1.00_JPRB,1.05_JPRB,1.150_JPRB,1.120_JPRB,1.1300_JPRB,&
         & 1.1400_JPRB,1.1500_JPRB,1.1800_JPRB,1.200_JPRB,1.2500_JPRB,1.400_JPRB/)
RDDGROWTH_RHTAB =  & 
        & (/1.00_JPRB,1.008_JPRB,1.016_JPRB,1.024_JPRB,1.032_JPRB,1.038_JPRB,&
         & 1.046_JPRB,1.054_JPRB,1.062_JPRB,1.066_JPRB,1.07_JPRB,1.074_JPRB/)
RNI1GROWTH_RHTAB =  &
        & (/1.00_JPRB,1.00_JPRB,1.00_JPRB,1.00_JPRB,1.0_JPRB,1.05_JPRB,&
        & 1.1_JPRB,1.150_JPRB,1.26_JPRB,1.400_JPRB,1.600_JPRB,1.900_JPRB/)
RNI2GROWTH_RHTAB =  &
        & (/1.00_JPRB,1.00_JPRB,1.03_JPRB,1.05_JPRB,1.08_JPRB,1.1_JPRB,&
        & 1.15_JPRB,1.2_JPRB,1.37_JPRB,1.500_JPRB,1.7900_JPRB,2.00_JPRB/)
RAMGROWTH_RHTAB =  & ! (b) (NH4)3H(SO4)2 (letovicite), Fig.5
        & (/1.00_JPRB,1.00_JPRB,1.00_JPRB,1.00_JPRB,1.00_JPRB,1.00_JPRB,&
        & 1.00_JPRB,1.31_JPRB,1.43_JPRB,1.57_JPRB,1.8_JPRB,1.9_JPRB/)
RSOAAGROWTH_RHTAB =  & ! measured growth factors of WSOC material, Fig.5 (assuming for anthropogenic)
         & (/1.00_JPRB,1.00_JPRB,1.05_JPRB,1.10_JPRB,1.115_JPRB,1.12_JPRB,&
         & 1.125_JPRB,1.13_JPRB,1.145_JPRB,1.155_JPRB,1.17_JPRB,1.18_JPRB/)
RSOABGROWTH_RHTAB =  & ! measured growth factors of WSOC material, S6, Fig.8 (assuming for biogenic)
                       ! (1:1 mixture of inorganic solutes and WSOC material)
         & (/1.00_JPRB,1.00_JPRB,1.05_JPRB,1.10_JPRB,1.15_JPRB,1.2_JPRB,&
         & 1.21_JPRB,1.24_JPRB,1.129_JPRB,1.135_JPRB,1.46_JPRB,1.47_JPRB/)

RRHO_AM=1760._JPRB  ! kg/m^3
RRHO_NI=(/1730._JPRB,2260._JPRB/)  ! kg/m^3
RRHO_OM=1800._JPRB  ! kg/m^3
RRHO_BC=1000._JPRB  ! kg/m^3
RRHO_SO4=1760._JPRB  ! kg/m^3
RRHO_SOA=1800._JPRB  ! kg/m^3
RRHO_ASH=2700._JPRB  ! kg/m^3

RHO_WAT = 1000._JPRB
RHO_ICE = 917._JPRB

RMMD_NI(:) = (/0.352_JPRB,2.58_JPRB/)
RMMD_OM = 0.312_JPRB
RMMD_AM = 0.352_JPRB
RMMD_BC = 0.288_JPRB
RMMD_SOA = 0.312_JPRB
RMMD_SO4 = 0.352_JPRB
RMMD_ASH = 1.41_JPRB

!-- PARAMETERS DEPENDENT ON NUMBER OF BINS
!   -------------------------------------- 

!N.B. Fluxes of sea salt for each size bin are given in mg m-2 s-1 at wind 
!     speed of 1 m s-1 at 10m height (at 80% RH) in OB's seasalt.F
!     RSSFLX also in mg m-2 s-1       
! SR 06/2019: updated value
!ZSSFLX3  = (/ 1.63663536E-08_JPRB, 0.9768556E-06_JPRB, 2.02305813E-06_JPRB /)
!SR 04/2023: Gong03
!ZSSFLX3  = (/ 1.74037E-08_JPRB, 0.4608E-06_JPRB, 1.6992E-06_JPRB /)
ZSSFLX3  = (/ 1.21837E-08_JPRB, 0.32256E-06_JPRB, 1.18944E-06_JPRB /)


! Bin size
IF (TRIM(AERO_SCHEME) == "tactic") THEN
   ZMMD_SS3 = (/ 0.15_JPRB, 1.90_JPRB, 19.10_JPRB /)
ELSE
   ZMMD_SS3 = (/ 0.68_JPRB, 2.58_JPRB, 12.92_JPRB /)
ENDIF


!N.B. Fluxes of sea salt for each size bin are given in mg m-2 s-1 at wind 
!     speed of 1 m s-1 at 10m height (at 80% RH) in OB's seasalt.F
!     RSSFLX also in mg m-2 s-1       
ZSSFLX9 = (/ 1.36417419E-10_JPRB, 3.46521922E-10_JPRB, 7.53073937E-10_JPRB, 3.62362051E-09_JPRB, &
  &          1.62356013E-08_JPRB, 8.62133902E-08_JPRB, 3.12909776E-07_JPRB, 2.46328341E-07_JPRB, &
  &          2.58577359E-07_JPRB /)
!-- empirically adjusted
ZMMD_SS9 = (/  0.042_JPRB, 0.081_JPRB, 0.170_JPRB, 0.353_JPRB, 0.792_JPRB, &
  &            1.711_JPRB, 3.543_JPRB, 7.951_JPRB,17.122_JPRB /)


!-- empirically adjusted
ZMMD_SS9 = (/  0.042_JPRB, 0.081_JPRB, 0.170_JPRB, 0.353_JPRB, 0.792_JPRB, &
  &            1.711_JPRB, 3.543_JPRB, 7.951_JPRB,17.122_JPRB /)

ISS=NTYPAER(1)

IF (ISS == 9) THEN
  RSSFLX(1:9)  = ZSSFLX9(1:9)
  RMMD_SS(1:9) = ZMMD_SS9(1:9)
ELSE
  RSSFLX(1:3)  = ZSSFLX3(1:3)
  RMMD_SS(1:3) = ZMMD_SS3(1:3)
ENDIF

IF (TRIM(AERO_SCHEME) == "tactic") THEN
   RRHO_SS(1:ISS) = RSSDENS_RHTAB(1)
ELSE
IF (LSEASALT_RH80) THEN
  RRHO_SS(1:ISS) = RSSDENS_RHTAB(9)
ELSE
  RRHO_SS(1:ISS) = RSSDENS_RHTAB(1)
  RMMD_SS(1:ISS) = RMMD_SS(1:ISS) / RSSGROWTH_RHTAB(9)
ENDIF
ENDIF


!*      2.2   DESERT DUST
!             ----------- 

!-- ECMWF 3 bins of desert dust

ZMMD_DD3(1:3) = (/ 0.51_JPRB, 1.41_JPRB, 5.06_JPRB /)

!- parameters related to DESERT DUST  (ECMWF 3 bins)
!  bins are 0.03 - 0.55 -  0.9  - 20 microns

IF (TRIM(AERO_SCHEME) == "tactic") THEN
   ! Version with 3 bins
     !- parameters related to DESERT DUST  (ECMWF 3 bins)
     !  bins are 0.03 - 1 -  2.5  - 20 microns

     ZMMD_DD3(1:3) = (/  0.20_JPRB,  1.67_JPRB,   11.6_JPRB /)
     ZRHO_DD3(1:3) = (/ 2600._JPRB, 2600._JPRB, 2600._JPRB /)
     RTRSIZE_DD(1:4) = (/0.01_JPRB, 1.0_JPRB, 2.5_JPRB, 20.0_JPRB/)
     RTRSIZE_DD(5:10) = 0.0_JPRB

! Parameters of Marticorena scheme
   IF (NDDUST==2) THEN
     RMMD_SOIL(:,1)  = (/ 690.0_JPRB , 210.0_JPRB , 10.0_JPRB /)
     RMMD_SOIL(:,2)  = (/ 690.0_JPRB , 210.0_JPRB ,  0.0_JPRB /)
     RMMD_SOIL(:,3)  = (/ 690.0_JPRB , 210.0_JPRB ,  0.0_JPRB /)
     RMMD_SOIL(:,4)  = (/ 520.0_JPRB , 100.0_JPRB ,  5.0_JPRB /)
     RMMD_SOIL(:,5)  = (/ 520.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,6)  = (/ 520.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,7)  = (/ 210.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,8)  = (/ 210.0_JPRB ,  50.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,9)  = (/ 125.0_JPRB ,  50.0_JPRB ,  1.0_JPRB /)
     RMMD_SOIL(:,10) = (/ 100.0_JPRB ,  10.0_JPRB ,  1.0_JPRB /)
     RMMD_SOIL(:,11) = (/ 100.0_JPRB ,  10.0_JPRB ,  0.5_JPRB /)
     RMMD_SOIL(:,12) = (/ 100.0_JPRB ,  10.0_JPRB ,  0.5_JPRB /)
     RSIGMA_SOIL(:,1)  = (/1.6_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,2)  = (/1.6_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,3)  = (/1.6_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,4)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,5)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,6)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,7)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,8)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,9)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,10) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,11) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,12) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RPCENT_SOIL(:,1)  = (/1.0_JPRB , 0.00_JPRB , 0.00_JPRB /)
     RPCENT_SOIL(:,2)  = (/0.90_JPRB , 0.10_JPRB , 0.00_JPRB /)
     RPCENT_SOIL(:,3)  = (/0.80_JPRB , 0.20_JPRB , 0.00_JPRB /)
     RPCENT_SOIL(:,4)  = (/0.50_JPRB , 0.35_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,5)  = (/0.45_JPRB , 0.40_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,6)  = (/0.35_JPRB , 0.50_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,7)  = (/0.30_JPRB , 0.50_JPRB , 0.20_JPRB /)
     RPCENT_SOIL(:,8)  = (/0.30_JPRB , 0.50_JPRB , 0.20_JPRB /)
     RPCENT_SOIL(:,9)  = (/0.20_JPRB , 0.50_JPRB , 0.30_JPRB /)
     RPCENT_SOIL(:,10) = (/0.65_JPRB , 0.00_JPRB , 0.35_JPRB /)
     RPCENT_SOIL(:,11) = (/0.60_JPRB , 0.00_JPRB , 0.40_JPRB /)
     RPCENT_SOIL(:,12) = (/0.50_JPRB , 0.00_JPRB , 0.50_JPRB /)
   ELSEIF (NDDUST==4 .OR. NDDUST==5) THEN
     RMMD_SOIL(:,1)  = (/1000.0_JPRB , 100.0_JPRB , 10.0_JPRB /)
     RMMD_SOIL(:,2)  = (/ 690.0_JPRB , 100.0_JPRB , 10.0_JPRB /)
     RMMD_SOIL(:,3)  = (/ 520.0_JPRB , 100.0_JPRB ,  5.0_JPRB /)
     RMMD_SOIL(:,4)  = (/ 520.0_JPRB , 100.0_JPRB ,  5.0_JPRB /)
     RMMD_SOIL(:,5)  = (/ 520.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,6)  = (/ 520.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,7)  = (/ 210.0_JPRB ,  75.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,8)  = (/ 210.0_JPRB ,  50.0_JPRB ,  2.5_JPRB /)
     RMMD_SOIL(:,9)  = (/ 125.0_JPRB ,  50.0_JPRB ,  1.0_JPRB /)
     RMMD_SOIL(:,10) = (/ 100.0_JPRB ,  10.0_JPRB ,  1.0_JPRB /)
     RMMD_SOIL(:,11) = (/ 100.0_JPRB ,  10.0_JPRB ,  0.5_JPRB /)
     RMMD_SOIL(:,12) = (/ 100.0_JPRB ,  10.0_JPRB ,  0.5_JPRB /)
     RSIGMA_SOIL(:,1)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,2)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,3)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,4)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,5)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,6)  = (/1.6_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,7)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,8)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,9)  = (/1.7_JPRB , 1.7_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,10) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,11) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RSIGMA_SOIL(:,12) = (/1.8_JPRB , 1.8_JPRB , 1.8_JPRB /)
     RPCENT_SOIL(:,1)  = (/0.90_JPRB , 0.10_JPRB , 0.00_JPRB /)
     RPCENT_SOIL(:,2)  = (/0.60_JPRB , 0.30_JPRB , 0.10_JPRB /)
     RPCENT_SOIL(:,3)  = (/0.60_JPRB , 0.30_JPRB , 0.10_JPRB /)
     RPCENT_SOIL(:,4)  = (/0.50_JPRB , 0.35_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,5)  = (/0.45_JPRB , 0.40_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,6)  = (/0.35_JPRB , 0.50_JPRB , 0.15_JPRB /)
     RPCENT_SOIL(:,7)  = (/0.30_JPRB , 0.50_JPRB , 0.20_JPRB /)
     RPCENT_SOIL(:,8)  = (/0.30_JPRB , 0.50_JPRB , 0.20_JPRB /)
     RPCENT_SOIL(:,9)  = (/0.20_JPRB , 0.50_JPRB , 0.30_JPRB /)
     RPCENT_SOIL(:,10) = (/0.65_JPRB , 0.00_JPRB , 0.35_JPRB /)
     RPCENT_SOIL(:,11) = (/0.60_JPRB , 0.00_JPRB , 0.40_JPRB /)
     RPCENT_SOIL(:,12) = (/0.50_JPRB , 0.00_JPRB , 0.50_JPRB /)

   ENDIF
 
   RAEROSIZE_DD = (/1.0E-08_JPRB ,2.0E-08_JPRB , 4.0E-08_JPRB ,   &
            & 8.0E-08_JPRB , 1.6E-07_JPRB , 3.2E-07_JPRB , &
            & 6.4E-07_JPRB , 1.28E-06_JPRB ,      &
            & 2.56E-06_JPRB , 5.12E-06_JPRB , 10.24E-06_JPRB ,      &
            & 20.48E-06_JPRB ,  40.96E-06_JPRB /)

   RZ0SAL = 3.E-5_JPRB  ! en m
   REPSDD = 1.0E-7_JPRB
   ! Kok (2011) distribution parameters
   RCV_KOK = 12.62_JPRB
   RLAMBDA_KOK = 12.0_JPRB
   RDS_KOK = 3.4_JPRB
   RSIGMAS_KOK = 3.0_JPRB

   ! Dimensions for dust emission
   ISIZE_DD = 12
   INATS_DD = 12
   INSOIL_DD = 152
   INSOILMODE_DD = 3

ELSE
ZRHO_DD3(1:3) = (/ 2600._JPRB, 2600._JPRB, 2600._JPRB /)

!-- ECMWF 6 bins of desert dust
!  bins are 0.03 - 0.55 - 0.9 - 2.50 - 5.00 - 10.00 - 20.00 microns
ZMMD_DD6 = (/  0.504_JPRB, 1.400_JPRB, 3.144_JPRB, 6.69_JPRB, 12.56_JPRB, &
  &            23.844_JPRB /)
ZRHO_DD6 = (/  2600._JPRB, 2600._JPRB, 2600._JPRB, 2600._JPRB, 2600._JPRB, &
  &            2600._JPRB /)
ENDIF

IDU=NTYPAER(2)

IF (IDU == 6) THEN
  RRHO_DD(1:6) = ZRHO_DD6(1:6)
  RMMD_DD(1:6) = ZMMD_DD6(1:6)
ELSE
  RRHO_DD(1:3) = ZRHO_DD3(1:3)
  RMMD_DD(1:3) = ZMMD_DD3(1:3)
ENDIF

! Asphericity correct

CORRALF_DD(:,1) =  (/1.034_JPRB, 1.044_JPRB, 1.061_JPRB, 1.072_JPRB, 1.081_JPRB, &
                  & 1.075_JPRB, 1.063_JPRB, 1.049_JPRB,1.042_JPRB,1.005_JPRB,0.999_JPRB, &
                  & 0.979_JPRB, 0.976_JPRB, 0.975_JPRB, 0.973_JPRB, 0.972_JPRB,0.968_JPRB, 0.953_JPRB, &
                  & 0.980_JPRB, 1._JPRB, 0.974_JPRB/)

CORROMG_DD(:,1) =  (/1.006_JPRB, 1.007_JPRB, 1.009_JPRB, 1.007_JPRB, 1.006_JPRB, &
                  & 1.004_JPRB, 1.002_JPRB, 1.002_JPRB,1.0_JPRB,1.0_JPRB,0.999_JPRB, &
                  & 0.999_JPRB, 0.999_JPRB, 0.999_JPRB, 0.999_JPRB, 0.999_JPRB,0.999_JPRB, 0.999_JPRB, &
                  & 0.999_JPRB, 1._JPRB, 0.999_JPRB/)

CORRASY_DD(:,1) =  (/1.019_JPRB, 1.027_JPRB, 1.041_JPRB, 1.049_JPRB, 1.058_JPRB, &
                  & 1.056_JPRB, 1.049_JPRB, 1.043_JPRB,1.037_JPRB,1.021_JPRB,1.019_JPRB, &
                  & 1.009_JPRB, 1.007_JPRB, 1.006_JPRB, 1.006_JPRB, 1.005_JPRB,1.007_JPRB, 0.989_JPRB, &
                  & 0.971_JPRB, 1._JPRB, 1.006_JPRB/)

CORRALF_DD(:,2) =  (/1.052_JPRB, 1.051_JPRB, 1.052_JPRB, 1.045_JPRB, 1.018_JPRB, &
                  & 1.004_JPRB, 1.005_JPRB, 1.023_JPRB,1.043_JPRB,1.1699_JPRB,1.184_JPRB, &
                  & 1.152_JPRB, 1.110_JPRB, 1.108_JPRB, 1.037_JPRB, 1.020_JPRB,0.990_JPRB, 0.979_JPRB, &
                  & 0.972_JPRB, 1._JPRB, 1.087_JPRB/)

CORROMG_DD(:,2) =  (/1.001_JPRB, 1.0_JPRB, 1.001_JPRB, 1.0_JPRB, 0.997_JPRB, &
                  & 0.996_JPRB, 0.998_JPRB, 1.001_JPRB,1.004_JPRB,1.011_JPRB,1.011_JPRB, &
                  & 1.005_JPRB, 1.004_JPRB, 1.004_JPRB, 1.001_JPRB, 1.001_JPRB,0.999_JPRB, 0.999_JPRB, &
                  & 0.999_JPRB, 1._JPRB, 1.003_JPRB/)

CORRASY_DD(:,2) =  (/0.999_JPRB, 0.995_JPRB, 0.990_JPRB, 0.985_JPRB, 0.970_JPRB, &
                  & 0.962_JPRB, 0.965_JPRB, 0.877_JPRB,0.994_JPRB,1.108_JPRB,1.121_JPRB, &
                  & 1.092_JPRB, 1.074_JPRB, 1.072_JPRB, 1.029_JPRB, 1.025_JPRB,1.014_JPRB, 1.011_JPRB, &
                  & 1.009_JPRB, 1._JPRB, 1.060_JPRB/)

CORRALF_DD(:,3) =  (/1.055_JPRB, 1.054_JPRB, 1.052_JPRB, 1.051_JPRB, 1.055_JPRB, &
                  & 1.059_JPRB, 1.060_JPRB, 1.059_JPRB,1.058_JPRB,1.046_JPRB,1.044_JPRB, &
                  & 1.046_JPRB, 1.051_JPRB, 1.052_JPRB, 1.065_JPRB, 1.069_JPRB,1.075_JPRB, 1.067_JPRB, &
                  & 1.052_JPRB, 1._JPRB, 1.056_JPRB/)

CORROMG_DD(:,3) =  (/1.009_JPRB, 1.008_JPRB, 1.006_JPRB, 1.005_JPRB, 1.003_JPRB, &
                 & 1.003_JPRB, 1.003_JPRB, 1.0_JPRB,0.999_JPRB,0.997_JPRB,0.996_JPRB, &
                 & 0.998_JPRB, 0.999_JPRB, 0.999_JPRB, 1.001_JPRB, 1.002_JPRB,1.003_JPRB, 1.003_JPRB, &
                 & 1.004_JPRB, 1._JPRB, 1.000_JPRB/)

CORRASY_DD(:,3) =  (/1.001_JPRB, 1.002_JPRB, 1.002_JPRB, 1.003_JPRB, 1.003_JPRB, &
                  & 1.002_JPRB, 1.002_JPRB, 0.999_JPRB,0.996_JPRB,0.988_JPRB,0.987_JPRB, &
                  & 0.987_JPRB, 0.988_JPRB, 0.989_JPRB, 0.999_JPRB, 1.002_JPRB,1.011_JPRB, 1.021_JPRB, &
                  & 1.024_JPRB, 1._JPRB, 0.992_JPRB/)



IF (NTYPAER(1) /= 9 .AND. NTYPAER(2) /= 9) THEN

!*      2.3   OTHER AEROSOLS (to be improved later!)
!             --------------
!- parameters related to other aerosol types

!- sulfate (SO4 / SO2)
!-- coefficients describing the transfer from SO2 to SO4 as function of latitude
! -- GEMS original from LMD model, as in Huneeus et al., 2009, $3.1, eq.3, p.215
!  RSO2CV1 = 8.0_JPRB
!  RSO2CV2 = 5.0_JPRB
! -- adjusted     
!  RSO2CV1 = 7.5_JPRB
!  RSO2CV2 = 7.0_JPRB    
! -- from Météo-France
  RSO2CV1 = 4.0_JPRB
  RSO2CV2 = 3.5_JPRB    

!- volcanic sulfate (SO4 / SO2)  NB: EVERYTHING IS AS OF 20130729 SIMILAR TO TROP.SO2/SO4
!-- coefficients describing the transfer from SO2 to SO4 as function of latitude
! -- GEMS original from LMD model, as in Huneeus et al., 2009, $3.1, eq.3, p.215
! NB: the coefficients for the transfer from volcanic SO2 to SO4 are THE SAME as above
  RVSO2CV1 = 8.0_JPRB
  RVSO2CV2 = 5.0_JPRB

! -- adjusted     
!  RVSO2CV1 = 7.5_JPRB
!  RVSO2CV2 = 7.0_JPRB    



ENDIF


!*      3.    PARAMETERS RELATED TO TRANSPORT WITHIN THE FREE ATMOSPHERE
!             ----------------------------------------------------------

!-- related to conversion between -phobic and -philic
RGRATE = 7.1E-05_JPRB

!     ----------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU_AERP',1,ZHOOK_HANDLE)
END SUBROUTINE SU_AERP

