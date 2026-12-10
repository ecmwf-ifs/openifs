! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE AER_DUST_TACTIC &
  &( YDEAERATM, YDEAERSRC, YDEAERSNK, &
  &  KIDIA, KFDIA, KLON, KTILES,  &
  &  PFRTI, PLSM , PSNS, PAERDEP, PAERSCC, PZ0M, PWIND, PRHOS, PWS1, &
  &  PFLXDUST)

!*** * AER_DUST_TACTIC* - SOURCE TERMS FOR DUST AEROSOLS

!**   INTERFACE.
!     ----------
!          *AER_DUST_TACTIC* IS CALLED FROM *AER_SRC*.

!     AUTHOR.
!     -------
!        Original version
!        P. Nabat August 2023

!     SOURCE.
!     -------
!        This function aims at computing dust emissions for the TACTIC aerosol
!        scheme (CNRM)

!     MODIFICATIONS.
!-----------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST    , ONLY : RPI, RG
USE YOEAERSNK , ONLY : TEAERSNK
USE YOEAERATM , ONLY : TEAERATM
USE YOEAERSRC , ONLY : TEAERSRC
IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

TYPE(TEAERATM)    ,INTENT(IN)    :: YDEAERATM
TYPE(TEAERSNK)    ,INTENT(IN)    :: YDEAERSNK
TYPE(TEAERSRC)    ,INTENT(IN)    :: YDEAERSRC
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES

REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERDEP(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERSCC(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ0M(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWIND(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRHOS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWS1(KLON)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLXDUST(KLON,YDEAERATM%NTYPAER(2))

!-----------------------------------------------------------------------

!*       0.5   LOCAL VARIABLES
!              ---------------
INTEGER(KIND=JPIM) :: JAER, JL, JS , JN, JNT, JNM
REAL(KIND=JPRB), PARAMETER :: ZRVONKAR = 0.4_JPRB

REAL(KIND=JPRB) :: ZSTOTAL , ZXK , ZXL , ZXM , ZXN, ZRWI, ZTOTV
REAL(KIND=JPRB) :: ZCOEF, ZDUSTSRC, ZALPHAPROP, ZUTMIN
REAL(KIND=JPRB) :: ZRE, ZKK, ZDELDP, ZUTH, ZFDP1, ZFDP2, ZDDP, ZTMP, ZZ0M
REAL(KIND=JPRB) :: ZRWPWP, ZRWSAT
REAL(KIND=JPRB) :: ZCLAY, ZSAND, ZSILT
REAL(KIND=JPRB) :: ZSWETN, ZSWETN2

REAL(KIND=JPRB), DIMENSION(KLON) :: ZFW, ZFEFF, ZUSTAR, ZSWI1

REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE :: ZZ0S
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE :: ZSREL
REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE :: ZSS, ZDP_ARRAY
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZRSFROWSUB
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZRSFROWT
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE :: ZUSTARTS, ZUSTART,ZFEFFS
REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE :: ZFRAC
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE :: ZFSOIL, ZFTEX

LOGICAL :: LLDUST(KLON), LLDDACT(KLON)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_DUST_TACTIC',0,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
ASSOCIATE( &
 & LDUST_SFXSOIL=>YDEAERSRC%LDUST_SFXSOIL, &
 & NDDUST=>YDEAERSRC%NDDUST, &
 & NTYPAER=>YDEAERATM%NTYPAER, &
 & RCOEFDUST=>YDEAERSRC%RCOEFDUST, &
 & RPCENT_SOIL=>YDEAERSRC%RPCENT_SOIL, &
 & RMMD_SOIL=>YDEAERSRC%RMMD_SOIL, &
 & RSIGMA_SOIL=>YDEAERSRC%RSIGMA_SOIL, &
 & RZ0SAL=>YDEAERSRC%RZ0SAL, &
 & RCV_KOK=>YDEAERSRC%RCV_KOK, &
 & RLAMBDA_KOK=>YDEAERSRC%RLAMBDA_KOK, &
 & RSIGMAS_KOK=>YDEAERSRC%RSIGMAS_KOK, &
 & RDS_KOK=>YDEAERSRC%RDS_KOK, &
 & RAEROSIZE_DD=>YDEAERSRC%RAEROSIZE_DD, &
 & RTRSIZE_DD=>YDEAERSRC%RTRSIZE_DD, &
 & RRHO_DD=>YDEAERSNK%RRHO_DD, &
 & REPSDD=>YDEAERSRC%REPSDD, &
 & ISIZE_DD=>YDEAERSRC%ISIZE_DD, &
 & INATS_DD=>YDEAERSRC% INATS_DD, &
 & INSOIL_DD=>YDEAERSRC% INSOIL_DD, &
 & INSOILMODE_DD=>YDEAERSRC%INSOILMODE_DD)

!-----------------------------------------------------------------------

!*       0.1   INITIALIZATIONS
!              --------------------------

ZRWPWP=0.1715_JPRB ! valeur recalculée
ZRWSAT=0.47225_JPRB ! valeur recalculée (voir main/sur/module/cptave_mod.F90)
ZSWI1(KIDIA:KFDIA) = 0._JPRB  ! valeur bidon à remplacer par ce qui vient de SURFEX

! Allocate memory
 ALLOCATE(ZZ0S(INSOIL_DD))
 ALLOCATE(ZSREL(INATS_DD,INSOIL_DD))
 ALLOCATE(ZSS(INSOIL_DD))
 ALLOCATE(ZDP_ARRAY(INSOIL_DD))
 ALLOCATE(ZRSFROWSUB(INATS_DD,ISIZE_DD,KLON))
 ALLOCATE(ZRSFROWT(INATS_DD,KLON,NTYPAER(2)))
 ALLOCATE(ZUSTARTS(KLON,INSOIL_DD))
 ALLOCATE(ZUSTART(KLON,INSOIL_DD))
 ALLOCATE(ZFEFFS(KLON,INSOIL_DD))
 ALLOCATE(ZFRAC(ISIZE_DD))
 ALLOCATE(ZFSOIL(INATS_DD,KLON))
 ALLOCATE(ZFTEX(INATS_DD,KLON))

PFLXDUST(KIDIA:KFDIA,:) = 0.0_JPRB
ZFSOIL(:,:) = 0.0_JPRB

!-----------------------------------------------------------------------

!*       0.1   SOIL PROPERTIES
!              --------------------------

IF (NDDUST == 2 ) THEN ! case P. Nabat formulation (CMIP6 version)

  !-----------------------------------------------------------------------------------------
  ! -------------- Definition of soil textures
  !
  ! CLAY : CLAY >= 0.40 SILT < 0.40 SAND < 0.45
  ! SANDY CLAY : CLAY >= 0.36 SAND >= 0.45
  ! SILTY CLAY : CLAY >= 0.40 SILT >= 0.40
  ! SILT : SILT >= 0.8 CLAY < 0.12
  ! SAND : SAND >= 0.3*CLAY + 0.87
  ! SANDY CLAY LOAM : CLAY >= 0.28  CLAY < 0.36 SAND >= 0.45 | CLAY >= 0.20 CLAY < 0.28 SILT < 0.28
  ! SILTY CLAY LOAM : CLAY >= 0.28 CLAY < 0.40 SAND < 0.20
  ! CLAY LOAM : CLAY >= 0.28 CLAY < 0.40 SAND >= 0.20 SAND < 0.45
  ! SILT LOAM : SILT >= 0.8 CLAY >= 0.12 | SILT >= 0.5 SILT < 0.8 CLAY < 0.28
  ! LOAMY SAND : SAND >= CLAY + 0.7 SAND < 0.3*CLAY + 0.87
  ! SANDY LOAM : SAND >= 0.52  CLAY < 0.20 | SAND >= (0.5 - CLAY)  CLAY < 0.07
  ! LOAM : CLAY >= 0.20 CLAY < 0.28 SILT >= 0.28 SILT < 0.5 | SAND >= (0.5 - CLAY)  CLAY < 0.20

  ZFTEX(:,:) = 0.0_JPRB

  DO JL=KIDIA,KFDIA
  !
    ZSAND=PAERDEP(JL)/100
    ZCLAY=PAERSCC(JL)/100
    ZSILT = 1.0_JPRB - ZCLAY - ZSAND

    IF (ZSILT <= 0._JPRB) THEN
      ZSILT = 0.0_JPRB
    ENDIF
    !
    !tous les cas CLAY >= 0.28 sont traités
    IF ( ZCLAY >= 0.28_JPRB ) THEN
      IF ( ZSAND >= 0.45_JPRB ) THEN
        IF (ZCLAY >= 0.36_JPRB ) THEN     ! Sandy Clay
          ZFTEX(9,JL)=1.0_JPRB
        ELSE                              ! Sandy Clay Loam
          ZFTEX(6,JL)=1.0_JPRB
        ENDIF
      ELSEIF ( ZCLAY >= 0.40_JPRB ) THEN
        IF ( ZSILT >= 0.40_JPRB ) THEN    ! Silty Clay
          ZFTEX(10,JL)=1.0_JPRB
        ELSE                              ! Clay
          ZFTEX(11,JL)=1.0_JPRB
        ENDIF
      ELSEIF (ZSAND >= 0.20_JPRB ) THEN   ! Clay Loam
        ZFTEX(8,JL)=1.0_JPRB
      ELSE                                ! Silty Clay Loam
        ZFTEX(7,JL)=1.0_JPRB
      ENDIF
    ENDIF
  ! les cas ZSILT >= 0.5 .AND. PCLAY < 0.28 sont traités
  ! les cas ZSILT < 0.5 .AND. PCLAY >= 0.20 sont traités
  ! ne sont pas traités les cas PCLAY < 0.20 .AND. ZSILT < 0.5 => SAND >= 0.3
    IF ( ZSILT >= 0.8_JPRB .AND. ZCLAY < 0.12_JPRB ) THEN ! Silt
      ZFTEX(12,JL)=1.0_JPRB
    ELSEIF ( ZCLAY < 0.28_JPRB ) THEN    ! ( clay est forcément < 0.28 )
      IF ( ZSILT >= 0.5_JPRB ) THEN      ! Silt Loam
        ZFTEX(4,JL)=1.0_JPRB
      ELSEIF ( ZCLAY >= 0.20_JPRB ) THEN
        IF ( ZSILT >= 0.28_JPRB ) THEN   ! Loam
          ZFTEX(5,JL)=1.0_JPRB
        ELSE                           ! Sandy Clay Loam
          ZFTEX(6,JL)=1.0_JPRB
        ENDIF
      ENDIF
    ENDIF
  ! les cas SAND >= 0.87 sont traités: silt < 0.13, clay < 0.1 => entrent dans les cas non encore traités
  ! les cas SAND >= 0.7 => CLAY < 0.15 , SILT < 0.3 sont traités ) => ""
  ! les cas SAND >=0.52 .AND. CLAY < 0.20 sont traités SILT < 0.48 => ""
  ! les cas restants considèrement pclay < 0.20, sand >= 0.5 - pclay => sand >=  0.3
  ! => clay + sand >= 0.5 => silt < 0.5
    IF ( ZSAND >= (0.3_JPRB*ZCLAY + 0.87_JPRB) ) THEN   ! Sand
      ZFTEX(1,JL)=1.0_JPRB
    ELSEIF ( ZSAND >= (ZCLAY + 0.7_JPRB) ) THEN    ! Loamy Sand
      ZFTEX(2,JL)=1.0_JPRB
    ELSEIF ( ZSAND >= 0.52_JPRB .AND. ZCLAY < 0.20_JPRB ) THEN ! Sandy Loam
      ZFTEX(3,JL)=1.0_JPRB
    ELSEIF ( ZSAND >= (0.5_JPRB - ZCLAY) ) THEN
      IF ( ZCLAY < 0.07_JPRB ) THEN                   ! Sandy Loam
        ZFTEX(3,JL)=1.0_JPRB
      ELSEIF ( ZCLAY < 0.20_JPRB ) THEN               ! Loam
        ZFTEX(5,JL)=1.0_JPRB
      ENDIF
    ENDIF
  !
  ENDDO

ENDIF  ! NDDUST==2

IF (NDDUST == 4 .OR. NDDUST == 5) THEN ! case P. Nabat formulation (CAMS43 version)

  ZFTEX(:,:) = 0.0_JPRB

  DO JL=KIDIA,KFDIA
    !
    ZSAND=PAERDEP(JL) / 100._JPRB
    ZCLAY=PAERSCC(JL) / 100._JPRB
    ZSILT = 1.0_JPRB - ZCLAY - ZSAND

    IF (ZSILT <= 0._JPRB) THEN
      ZSILT = 0.0_JPRB
    ENDIF
  !

    IF (ZSILT + 1.5_JPRB*ZCLAY < 0.15_JPRB) THEN                                                      ! Sand
      ZFTEX(1,JL)=1.0_JPRB
    ELSEIF (ZSILT + 2._JPRB*ZCLAY < 0.30_JPRB) THEN                                                   ! Loamy sand
      ZFTEX(2,JL)=1.0_JPRB
    ELSEIF ((ZCLAY>=0.07_JPRB .AND. ZCLAY<0.20_JPRB .AND. ZSAND>0.52_JPRB .AND. ZSILT+2._JPRB*ZCLAY>=0.30_JPRB) &
    &  .OR. (ZCLAY< 0.07_JPRB .AND. ZSILT<0.50_JPRB .AND. ZSILT+2._JPRB*ZCLAY>=0.30_JPRB)) THEN       ! Sandy Loam
      ZFTEX(3,JL)=1.0_JPRB
    ELSEIF ((ZSILT>=0.50_JPRB .AND. ZCLAY>=0.12_JPRB .AND. ZCLAY<0.27_JPRB) .OR. &
    &       (ZSILT>=0.50_JPRB .AND. ZSILT<0.80_JPRB  .AND. ZCLAY<0.12_JPRB)) THEN                     ! Silt Loam
      ZFTEX(4,JL)=1.0_JPRB
    ELSEIF (ZSILT>=0.80_JPRB .AND. ZCLAY<0.12_JPRB) THEN                                              ! Silt
      ZFTEX(5,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.07_JPRB .AND. ZCLAY<0.27_JPRB .AND. ZSILT>=0.28_JPRB .AND. ZSILT<0.50_JPRB .AND. ZSAND<=0.52_JPRB) THEN ! Loam
      ZFTEX(6,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.20_JPRB .AND. ZCLAY<0.35_JPRB .AND. ZSILT<0.28_JPRB .AND. ZSAND>0.45_JPRB) THEN  ! Sandy Clay Loam
      ZFTEX(7,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.27_JPRB .AND. ZCLAY<0.40_JPRB .AND. ZSAND<=0.20_JPRB) THEN                       ! Silty Clay Loam
      ZFTEX(8,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.27_JPRB .AND. ZCLAY<0.40_JPRB .AND. ZSAND>0.20_JPRB .AND. ZSAND<=0.45_JPRB) THEN ! Clay Loam
      ZFTEX(9,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.35_JPRB .AND. ZSAND>0.45_JPRB) THEN                                              ! Sandy Clay
      ZFTEX(10,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.40_JPRB .AND. ZSILT>=0.40_JPRB) THEN                                             ! Silty Clay
      ZFTEX(11,JL)=1.0_JPRB
    ELSEIF (ZCLAY>=0.40_JPRB .AND. ZSAND<=0.45_JPRB .AND. ZSILT<0.40_JPRB) THEN                       ! Clay
      ZFTEX(12,JL)=1.0_JPRB
    ENDIF
  ENDDO

ENDIF  !NDDUST=4 OR 5



!-----------------------------------------------------------------------

!*       1.0  DUST EMISSIONS FROM CMIP6
!              --------------------------
  
IF (NDDUST == 2 ) THEN 
  
   ! Calculation of ZDP_ARRAY
   ZDP_ARRAY(1)=0.0001_JPRB  !cm
   DO JS=2,INSOIL_DD
     ZDP_ARRAY(JS) = ZDP_ARRAY(JS-1)*EXP(0.0460517018598807_JPRB)
   ENDDO
  
   ! Emission distribution (Kok, 2011)
   ZTOTV = 0.0_JPRB
   DO JN=1,ISIZE_DD
     ZRWI = (RAEROSIZE_DD(JN)+RAEROSIZE_DD(JN+1))/2.0_JPRB*1.E6_JPRB
     ZFRAC(JN) = ZRWI/RCV_KOK*(1+ERF(LOG(ZRWI/RDS_KOK)/SQRT(2.0_JPRB)/LOG(RSIGMAS_KOK)))*EXP(-(ZRWI/RLAMBDA_KOK)**3) !Kok (2011)
     ZTOTV = ZTOTV + ZFRAC(JN)
   ENDDO
  
   DO JN=1,ISIZE_DD
     ZFRAC(JN) = ZFRAC(JN)/ZTOTV
     if ( ZFRAC(JN) < 1.E-9_JPRB ) ZFRAC(JN) = 0.0_JPRB
   ENDDO
  
   !-- PRELIMINARY FOR TESTING
  
   !-- surface source of dust is assumed if fraction of bare soil is > 0.1 and/or UVis albedo > 0.11
   !                                        10m wind > threshold = f(soil wetness, particle radius)
   !                                        no snow, and below the wilting point (0.171)
   DO JL=KIDIA,KFDIA
     LLDUST(JL)=.TRUE.
  
     !-------------------------------------------------------------------
     ! ---  MB95 - Modifications by P.Nabat (10/2013)
  
     !      IF (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.90_JPRB &
     !      Sensibilite test adopted
     IF (LDUST_SFXSOIL) THEN
       LLDDACT(JL)= (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.70_JPRB &
       &   .AND. ZSWI1(JL) <= 0.5_JPRB )
     ELSE
       LLDDACT(JL)= (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.70_JPRB &
       &   .AND. PWS1(JL) <= 2._JPRB * ZRWPWP )
         !.AND. PHSDFOR(JL) <= 50._JPRB
     ENDIF
  
     ! ZFEFF = correction factor for the effect of surface roughness
     IF (LLDDACT(JL)) THEN
       ZFEFF(JL)=1._JPRB - (LOG(MIN(0.5E-4_JPRB,PZ0M(JL))/RZ0SAL)/LOG(0.35_JPRB*(0.001_JPRB/RZ0SAL)**0.8_JPRB))
  
       ! ZFW = factor for the effect of soil moisture
       IF (LDUST_SFXSOIL) THEN
         ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, ZSWI1(JL) ) )
       ELSE
         ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, (PWS1(JL)-ZRWPWP)/(ZRWSAT-ZRWPWP) ) )
       ENDIF
       ZSWETN2 = 0.0015_JPRB*PAERSCC(JL)**2 + 0.17_JPRB*PAERSCC(JL)
       IF (ZSWETN <= ZSWETN2) THEN
         ZFW(JL) = 1._JPRB
       ELSE
         ZFW(JL) = (1._JPRB + 1.21_JPRB*(ZSWETN-ZSWETN2)**0.68_JPRB)**0.5_JPRB   ! Fecan et al., 1999
       ENDIF
     ENDIF
   ENDDO
  
   ! ZUSTARTS = ideal minimum threshold friction velocity
   DO JS = 1,INSOIL_DD
     ZRE = 1331.647_JPRB*ZDP_ARRAY(JS)**1.561228_JPRB+0.38194_JPRB
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         ZKK = SQRT(2*RG*RRHO_DD(1)*100*ZDP_ARRAY(JS)/PRHOS(JL)*(1+0.006_JPRB/(RRHO_DD(1)*RG*(2*100*ZDP_ARRAY(JS))**2.5_JPRB)))
         IF (ZRE > 10) THEN
           ZUSTARTS(JL,JS)=0.129_JPRB*ZKK*(1-0.0858_JPRB*exp(-0.0617_JPRB*(ZRE-10)))
         ELSE
           ZUSTARTS(JL,JS)=0.129_JPRB*ZKK/(1.928_JPRB*(ZRE**0.092_JPRB)-1)**0.5_JPRB
         ENDIF
         ZUSTART(JL,JS) = ZUSTARTS(JL,JS)/ZFEFF(JL)*ZFW(JL)
       ENDIF
     ENDDO
   ENDDO
  
   ! Determination of zsrel
   DO JNT = 1 , INATS_DD
     ZSS(:) = 0.0_JPRB
     ZSTOTAL = 0.0_JPRB
     DO JS = 1 , INSOIL_DD          !soil size segregatoin no
       DO JNM = 1 , INSOILMODE_DD       !soil mode = 3
         IF ( (RPCENT_SOIL(JNM,JNT) > REPSDD) .AND. (RSIGMA_SOIL(JNM,JNT)/=0.0) ) then
           ZXK = RPCENT_SOIL(JNM,JNT)/(SQRT(2*RPI)*LOG(RSIGMA_SOIL(JNM,JNT)))
           ZXL = ((LOG(ZDP_ARRAY(JS))-LOG(RMMD_SOIL(JNM,JNT)*1.E-4_JPRB))**2)/(2.0_JPRB*(LOG(RSIGMA_SOIL(JNM,JNT)))**2)
           ZXM = ZXK*EXP(-ZXL)
         ELSE
           ZXM = 0.0_JPRB
         ENDIF
         ZXN = RRHO_DD(1)*(2.0_JPRB/3.0_JPRB)*(ZDP_ARRAY(JS)/2.0_JPRB)
         ZDELDP = 0.0460517018598807_JPRB        ! zdp_array(2)-zdp_array(1) zss(nsoil)
         ZSS(JS) = ZSS(JS) + (ZXM*ZDELDP/ZXN)
       ENDDO
       ZSTOTAL = ZSTOTAL + ZSS(JS)
     ENDDO
     DO JS = 1 , INSOIL_DD
       IF (ZSTOTAL > 0.0_JPRB) THEN
         ZSREL(JNT,JS) = ZSS(JS)/ZSTOTAL
       ENDIF
     ENDDO
   ENDDO                    ! soil types
  
   ! Saltation flux (Marticorena and Bergametti, 1995)
   DO JL=KIDIA,KFDIA
     IF (LLDDACT(JL)) THEN
       ZUTMIN = (15._JPRB/(100._JPRB*ZRVONKAR*ZFEFF(JL)))*LOG(10._JPRB/PZ0M(JL))
       IF ( PWIND(JL) >= ZUTMIN )  THEN
         ZUSTAR(JL) = 100._JPRB*PWIND(JL) + 0.3_JPRB*(PWIND(JL)-ZUTMIN)**2
       ELSE
         ZUSTAR(JL) = 100._JPRB*PWIND(JL)
       ENDIF
     ENDIF
   ENDDO
  
   DO JS=1,INSOIL_DD
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         IF (ZUSTAR(JL) /= 0._JPRB) THEN
           ZUTH = ZUSTART(JL,JS)/ZUSTAR(JL)
         ELSE
           ZUTH = 0._JPRB
         ENDIF
         ZFDP1 = ZUSTAR(JL)**3 * MAX(0.0_JPRB,(1.0_JPRB-ZUTH**2))
         ZFDP2 = (1._JPRB+ZUTH)*(1.0E-5_JPRB)*PRHOS(JL)/RG
         IF (PAERSCC(JL) <= 17.0_JPRB) THEN  !before correction in Eastern Africa: 20.0
           ZALPHAPROP = RCOEFDUST*1.0E-6_JPRB*10**(0.134_JPRB*PAERSCC(JL)-6.0_JPRB)
         ELSE
           !ZALPHAPROP = RCOEFDUST*1.0E-6*10**(-0.1*PAERSCC(JL)-1.2)
           ZALPHAPROP = RCOEFDUST*1.0E-6_JPRB*10**(-0.09_JPRB*PAERSCC(JL)-2.19_JPRB)
         ENDIF
  
         DO JNT=1,INATS_DD
           ZFSOIL(JNT,JL) = ZFSOIL(JNT,JL) + ZALPHAPROP*ZSREL(JNT,JS)*ZFDP1*ZFDP2
         ENDDO
       ENDIF
     ENDDO
   ENDDO
  
   ! Calculate vertical fluxes
   ZRSFROWT(:,KIDIA:KFDIA,:) = 0.0_JPRB
   DO JAER=1,NTYPAER(2)
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         DO JN=1,ISIZE_DD
           DO JNT=1,INATS_DD
             ZRSFROWSUB(JNT,JN,JL) = ZFSOIL(JNT,JL)*ZFRAC(JN)
             ZRWI = (RAEROSIZE_DD(JN)+RAEROSIZE_DD(JN+1))/2.0_JPRB*1.E6_JPRB
             IF (ZRWI >= RTRSIZE_DD(JAER) .AND. ZRWI < RTRSIZE_DD(JAER+1)) THEN
               ZRSFROWT(JNT,JL,JAER) = ZRSFROWT(JNT,JL,JAER) + ZRSFROWSUB(JNT,JN,JL)
             ENDIF
           ENDDO
         ENDDO
       ENDIF
     ENDDO ! JL
  
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         DO JNT=1,INATS_DD
           PFLXDUST(JL,JAER) = PFLXDUST(JL,JAER) + ZRSFROWT(JNT,JL,JAER)*ZFTEX(JNT,JL)*PFRTI(JL,8)*(1._JPRB-PSNS(JL))*PLSM(JL)
         ENDDO
       ENDIF
     ENDDO
  
   ENDDO ! enddo NTYPAER(2)
  
ENDIF ! case NDDUST == 2
  
!-----------------------------------------------------------------------

!*       2.0  UPDATED DUST EMISSIONS (developed in CAMS43)
!              --------------------------

IF (NDDUST == 4 .OR. NDDUST == 5 ) THEN 
  
   ! Calculation of ZDP_ARRAY
   ZDELDP = 0.0460517018598807_JPRB        ! zdp_array(2)-zdp_array(1) zss(nsoil)dln(Dp)
   ZDP_ARRAY(1)=0.0001_JPRB  ! in cm
   DO JS=2,INSOIL_DD
        ZDP_ARRAY(JS) = ZDP_ARRAY(JS-1)*exp(ZDELDP)
   ENDDO
  
   ! Determination of ZSREL=dSrel in MB95
   ! equations 29-30-31 in MB95
   ! ZSS=dS(Dp)
   DO JNT = 1 , INATS_DD
     ZSS(:) = 0.0_JPRB
     ZSTOTAL = 0.0_JPRB
     DO JS = 1 , INSOIL_DD          !soil size segregation
       DO JNM = 1 , INSOILMODE_DD       !soil mode = 3
         IF ( RPCENT_SOIL(JNM,JNT)>0 .AND. RSIGMA_SOIL(JNM,JNT)>0 ) THEN
           ZXK = RPCENT_SOIL(JNM,JNT)/(sqrt(2*RPI)*LOG(RSIGMA_SOIL(JNM,JNT)))
           ZXL =((LOG(ZDP_ARRAY(JS))-LOG(RMMD_SOIL(JNM,JNT)*1.E-4_JPRB))**2)/(2.0_JPRB*(LOG(RSIGMA_SOIL(JNM,JNT)))**2)
           ZXM = ZXK*EXP(-ZXL)
         ELSE
           ZXM = 0.0_JPRB
         ENDIF
         ZXN = 2.0_JPRB*RPI*(ZDP_ARRAY(JS)*1.E4_JPRB)**2
         ZSS(JS) = ZSS(JS) + (ZXM*ZDELDP*ZXN)
       ENDDO
       ZDDP=((EXP(ZDELDP))**(JS-1))*(EXP(ZDELDP)-1)*ZDP_ARRAY(1)
       ZSTOTAL = ZSTOTAL + ZSS(JS)*ZDDP
     ENDDO
     DO JS = 1 , INSOIL_DD
       IF (ZSTOTAL > 0.0_JPRB ) THEN
         ZSREL(JNT,JS) = ZSS(JS)/ZSTOTAL
       ENDIF
     ENDDO
   ENDDO                    ! soil types   
  
   ! Emission distribution (Kok, 2011)
   ZTOTV = 0.0_JPRB
   DO JN=1,ISIZE_DD
     ZRWI = (RAEROSIZE_DD(JN)+RAEROSIZE_DD(JN+1))/2.0_JPRB*1.E6_JPRB
     ZFRAC(JN) = ZRWI/RCV_KOK*(1+ERF(LOG(ZRWI/RDS_KOK)/SQRT(2.0_JPRB)/LOG(RSIGMAS_KOK)))*EXP(-(ZRWI/RLAMBDA_KOK)**3)
     ZTOTV = ZTOTV + ZFRAC(JN)
   ENDDO
  
   DO JN=1,ISIZE_DD
     ZFRAC(JN) = ZFRAC(JN)/ZTOTV
   ENDDO
  
   !-- PRELIMINARY FOR TESTING
  
   !-- surface source of dust is assumed if fraction of bare soil is > 0.1
   !   and/or UVis albedo > 0.11, 10m wind > threshold = f(soil wetness, particle radius)
   !   no snow, and below the wilting point (0.171)

   DO JL=KIDIA,KFDIA

      LLDUST(JL)=.TRUE.

      !-------------------------------------------------------------------
      ! ---  MB95 - Modifications by P.Nabat (10/2013)
  
      IF (LDUST_SFXSOIL) THEN
          LLDDACT(JL)= (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.70_JPRB &
           & .AND. ZSWI1(JL) <= 0.5_JPRB .AND. PWIND(JL) > 0._JPRB)
      ELSE
          LLDDACT(JL)= (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.70_JPRB &
           & .AND. PWS1(JL) <= 2._JPRB * ZRWPWP  .AND. PWIND(JL) > 0._JPRB)
            !.AND. PHSDFOR(JL) <= 50._JPRB
      ENDIF
   ENDDO
  
   IF (NDDUST == 5) THEN
      DO JS=1,INSOIL_DD
        ! Calculation of Z0s : roughness length of smooth erodible surfaces
        ! Equ (18) in Marticorena et al. (1997)
        ZZ0S(JS) = (ZDP_ARRAY(JS)*1.E-2_JPRB)/30._JPRB
        DO JL=KIDIA,KFDIA
          IF (LLDDACT(JL)) THEN
            ! ZFEFFS = correction factor for the effect of surface roughness
            ! Equ (3) in Zakey et al. (2006)
            ! Equ (20) in Marticorena and Bergametti (1995)
            ! Equ (2) in Laurent et al. (2008)
            ! Equ (4) in Menut et al. (2013) with error in units (Z0s should be in m)
            !ZFEFFS(JL,JS)=MIN(1.0,MAX(0.001,1-(LOG(PZ0M(JL)/(200.*ZZ0S(JS)))/LOG(0.35*(0.1/ZZ0S(JS))**0.8))))
            ZFEFFS(JL,JS)=MIN(1.0_JPRB,MAX(0.001_JPRB,1._JPRB-(LOG(PZ0M(JL)/(100._JPRB*ZZ0S(JS)))/LOG(0.35_JPRB*(0.1_JPRB/ZZ0S(JS))**0.8_JPRB))))
          ENDIF
        ENDDO
      ENDDO
   ELSE   ! NDDUST==4
      DO JL=KIDIA,KFDIA
        ! ZFEFF = correction factor for the effect of surface roughness
        IF (LLDDACT(JL)) THEN
          ZFEFF(JL)=MIN(1.0_JPRB,MAX(0.001_JPRB,1._JPRB-(LOG(0.0002_JPRB/RZ0SAL)/LOG(0.35_JPRB*(0.1_JPRB/RZ0SAL)**0.8_JPRB))))
        ENDIF
      ENDDO
   ENDIF  ! NDDUST 4/5

   DO JL=KIDIA,KFDIA
      IF (LLDDACT(JL)) THEN
        ! ZFW = factor for the effect of soil moisture = Wetu*T/DryU*T
        ! ZSWETN=w "total soil moisture" in Fecan et al. (1999)
        ! w="prognostic surface volumetric soil moisture calculated by BATS in Zakey et al.(2006)
        IF (LDUST_SFXSOIL) THEN
          ZSWETN = MAX(0.001_JPRB, 100*(ZSWI1(JL)*(ZRWSAT-ZRWPWP)+ZRWPWP) )
        ELSE
          ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, 100*PWS1(JL) ) )
        ENDIF
        ! ZSWETN2=w' in Fecan et al. (1999) : empirical equation (14/15)
        ! w'=residual soil moisture (Laurent et al. 2008)
        ZSWETN2 = 0.0014_JPRB*PAERSCC(JL)**2+0.17_JPRB*PAERSCC(JL)   ! 0.0015 in Zakey et al. (2006) ?
        IF (ZSWETN <= ZSWETN2) THEN
          ZFW(JL)=1._JPRB
        ELSE
          ZFW(JL)=(1._JPRB+1.21_JPRB*(ZSWETN-ZSWETN2)**0.68_JPRB)**0.5_JPRB   ! Fecan et al.(1999) equ (15)
        ENDIF
      ENDIF
   ENDDO
  
   ! Calculation of ZUSTARTS = ideal minimum threshold friction velocity
   !   and ZUSTART = threshold wind friction velocity
   DO JS = 1,INSOIL_DD
     ! Marticorena and Bergametti (1995) :
     ! ZRE= Reynolds number (equation 5)
     ZRE = 1331.647_JPRB*ZDP_ARRAY(JS)**1.561228_JPRB+0.38194_JPRB    ! With ZDP_ARRAY in cm
  
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         ! Marticorena and Bergametti (1995), ZKK=K in equation (4)
         ZKK = (RRHO_DD(1)/PRHOS(JL) * RG * ZDP_ARRAY(JS)*1.E-2_JPRB * & ! RRHO_DD and PRHOS in kg.m-3
             & (1._JPRB + 0.006_JPRB/(0.001_JPRB * RRHO_DD(1) * 100._JPRB*RG * (ZDP_ARRAY(JS))**2.5_JPRB)))**0.5_JPRB  !Put RG in cm.s-2 ???
         IF (ZRE > 10._JPRB) THEN
           ! MB95 equation (7)
           ZUSTARTS(JL,JS)=0.129_JPRB*ZKK*(1._JPRB-0.0858_JPRB*EXP(-0.0617_JPRB*(ZRE-10._JPRB)))
         ELSE
           ! MB95 equation (6)
           ZUSTARTS(JL,JS)=0.129_JPRB*ZKK/((1.928_JPRB*(ZRE**0.092_JPRB)-1._JPRB)**0.5_JPRB)
         ENDIF
         ! MB95 equation (10/17/21)
         ! Zakey et al. (2006) equ (1)
         ! Laurent et al. (2008) equ (1)
         ! Menut et al. (2013) equ (3)
         IF (NDDUST == 4) THEN
           ZUSTART(JL,JS) = ZUSTARTS(JL,JS)/ZFEFF(JL)*ZFW(JL)
         ELSE
           ZUSTART(JL,JS) = ZUSTARTS(JL,JS)/ZFEFFS(JL,JS)*ZFW(JL)
         ENDIF
       ENDIF
     ENDDO
   ENDDO
  
   DO JL=KIDIA,KFDIA
    IF (LLDDACT(JL)) THEN
        ZUSTAR(JL) = PWIND(JL)*ZRVONKAR/LOG(10._JPRB/PZ0M(JL))
    ENDIF
   ENDDO
  
   DO JS=1,INSOIL_DD
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL) .AND. ZUSTAR(JL)>ZUSTART(JL,JS)) THEN
         ZUTH = ZUSTART(JL,JS)/ZUSTAR(JL)
         ZFDP1 = ZUSTAR(JL)**3._JPRB * MAX(0._JPRB,(1.0_JPRB-ZUTH**2._JPRB))
         ZFDP2 = (1._JPRB+ZUTH)*PRHOS(JL)/RG
  
         ! Conversion from horizontal to vertical flux (sandblasting)
         ! Gilette (1979) - equ (47) in MB95       
         IF (PAERSCC(JL) <= 20.0_JPRB) THEN  !before correction in Eastern Africa: 20.0
           ZALPHAPROP = RCOEFDUST*10._JPRB**(0.134_JPRB*PAERSCC(JL)-6.0_JPRB)
         ELSEIF (PAERSCC(JL) <= 45.0_JPRB) THEN
           ZALPHAPROP = RCOEFDUST*10._JPRB**(-0.067_JPRB*PAERSCC(JL)-3.0_JPRB)
         ELSE
           ZALPHAPROP = 10._JPRB**(-0.018_JPRB*PAERSCC(JL)-5.18_JPRB)
         ENDIF
  
         IF (PAERDEP(JL) > 0._JPRB) THEN
           DO JNT=1,INATS_DD
             ZFSOIL(JNT,JL) = ZFSOIL(JNT,JL) + ZALPHAPROP * ZSREL(JNT,JS) * ZFDP1 * ZFDP2 * &
                            & ((EXP(ZDELDP))**(JS-1))*(EXP(ZDELDP)-1._JPRB)*ZDP_ARRAY(1)
           ENDDO
         ENDIF
       ENDIF
     ENDDO
   ENDDO

   ! Calculate vertical fluxes (Kok distribution)
   ZRSFROWT(:,:,:) = 0.0_JPRB

   DO JAER=1,NTYPAER(2)
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         DO JN=1,ISIZE_DD
           DO JNT=1,INATS_DD
             ZRSFROWSUB(JNT,JN,JL) = ZFSOIL(JNT,JL)*ZFRAC(JN)
             ZRWI = (RAEROSIZE_DD(JN)+RAEROSIZE_DD(JN+1))/2.0_JPRB*1.E6_JPRB
             IF (ZRWI >= RTRSIZE_DD(JAER) .AND. ZRWI < RTRSIZE_DD(JAER+1)) THEN
               ZRSFROWT(JNT,JL,JAER) = ZRSFROWT(JNT,JL,JAER) + ZRSFROWSUB(JNT,JN,JL)
             ENDIF
           ENDDO
         ENDDO
       ENDIF
     ENDDO
  
     DO JL=KIDIA,KFDIA
       IF (LLDDACT(JL)) THEN
         DO JNT=1,INATS_DD
           PFLXDUST(JL,JAER) = PFLXDUST(JL,JAER) + &
             & ZRSFROWT(JNT,JL,JAER)*ZFTEX(JNT,JL)*PFRTI(JL,8)*(1._JPRB-PSNS(JL))*PLSM(JL)*ZDUSTSRC
         ENDDO
       ENDIF
     ENDDO
   ENDDO ! enddo NTYPEAER(2)
ENDIF ! case NDDUST == 2 or 4

!-----------------------------------------------------------------------

!*       3.0  ENDING
!              --------------------------

  ! Deallocate memory
    DEALLOCATE(ZZ0S)
    DEALLOCATE(ZSREL)
    DEALLOCATE(ZSS)
    DEALLOCATE(ZDP_ARRAY)
    DEALLOCATE(ZRSFROWSUB)
    DEALLOCATE(ZRSFROWT)
    DEALLOCATE(ZUSTARTS)
    DEALLOCATE(ZUSTART)
    DEALLOCATE(ZFEFFS)
    DEALLOCATE(ZFRAC)
    DEALLOCATE(ZFSOIL)
    DEALLOCATE(ZFTEX)

!-----------------------------------------------------------------------Z
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_DUST_TACTIC',1,ZHOOK_HANDLE)
END SUBROUTINE AER_DUST_TACTIC

