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

MODULE FUEL_MOD
CONTAINS
SUBROUTINE FUEL(SELF,KIDIA,KFDIA,KIBL,PSTVL,PSTVH,PSLAIL,PSLAIH,PSCVL,PSCVH,PSLLFL,PSLWFL,PSDFFL,PSDWFL,PSNEE)

!     PURPOSE
!     -------
!     THIS ROUTINE CALCULATES LIVE/DEAD LEAF/WOOD FUEL LOAD

!     INTERFACE.
!     ----------
!     CALLLED FROM *sparky_core_mod*

!     METHOD.
!     1. Fuel total is updated using CAMS PSNEE with BFAS correction 
!     2. Then split between low and high vegetation according to PFT mass density and cover
!     3. Then split between leaf/wood live/dead based on literature and LAI

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     Original    J. McNorton      JUL 2024

!     MODIFICATIONS
!     -------------
!==============================================================================

! Modules used : 
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
!USE YOMCST           , ONLY : RPI
!USE YOMLUN           , ONLY : NULNAM, NULOUT
USE TYPE_SPARKY_MOD, ONLY : SPARKY_TYPE
IMPLICIT NONE

TYPE(SPARKY_TYPE)  ,           INTENT(INOUT) :: SELF

! Arrays
INTEGER(KIND=JPIM) :: JL
INTEGER(KIND=JPIM) ,           INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM) ,           INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM) ,           INTENT(IN)    :: KIBL

REAL(KIND=JPRB), INTENT(IN)    :: PSTVL(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSTVH(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSLAIL(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSLAIH(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSCVL(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSCVH(:)
REAL(KIND=JPRB), INTENT(IN)    :: PSNEE(:)

REAL(KIND=JPRB), INTENT(INOUT) :: PSLLFL(:)     ! LIVE LEAF FUEL LOAD (KG M-2)
REAL(KIND=JPRB), INTENT(INOUT) :: PSLWFL(:)     ! LIVE WOOD FUEL LOAD (KG M-2)
REAL(KIND=JPRB), INTENT(INOUT) :: PSDFFL(:)     ! DEAD FOLIAGE FUEL LOAD (KG M-2)
REAL(KIND=JPRB), INTENT(INOUT) :: PSDWFL(:)     ! DEAD WOOD FUEL LOAD (KG M-2)

! Local Arrays

REAL(KIND=JPRB) :: ZFD(19) ! VEGETATION SPECIFIC MASS DENSITY
REAL(KIND=JPRB) :: ZLMA(19)! VEGETATION SPECIFIC LEAF MASS DENSITY
!REAL(KIND=JPRB) :: ZLDR(20)! VEGETATION SPECIFIC LIVE-DEAD RATIO (This is used in offline training only currently)
REAL(KIND=JPRB) :: ZLAC(19)! VEGETATION SPECIFIC ALPHA COEFFICIENT (Harper et al., 2018 - JULES parameterisation)
REAL(KIND=JPRB) :: ZMSC(19)! VEGETATION SPECIFIC STATIC WOOD COEFFICIENT
REAL(KIND=JPRB) :: ZDFF(19)! VEGETATION SPECIFIC FRACTION OF DEAD FOLIAGE (REMAINING IS WOOD)

! 0. Not Considered (PSTVL/PSTVH =/= 0, so this value is not used)
! 1. Crops (L)
! 2. Short Grass (L)
! 3. Ev. PSNEEdleleaf (H)
! 4. De. PSNEEdleleaf (H)
! 5. De. Broadleaf (H)
! 6. Ev. Broadleaf (H)
! 7. Tall Grass / Mixed Crop (L)
! 8. Desert (L)
! 9. Tundra (L)
!10. Irrigated Crops (L)
!11. Sparse Vegetation (L)
!12. Ice Caps (-)
!13. Bogs/Marshes (L)
!14. Inland Water (-)
!15. Ocean (-)
!16. Ev. Shrubs (L)
!17. De. Shrubs (L)
!18. Broadleaf Savannah (H)
!19. Interrupted Forest (H)
!20. Water/Land Mix (NOT USED)

INTEGER(KIND=JPIM) :: ITYL, ITYH ! VEGETATION TYPE
REAL(KIND=JPRB)    :: ZTFL,ZLFL, ZHFL ! TOTAL/LOW/HIGH MASS
REAL(KIND=JPRB)    :: ZLLL,ZLWL,ZHLL,ZHWL,ZLDF,ZLDW,ZHDF,ZHDW
REAL(KIND=JPRB)    :: ZNC ! NORMALISED SCALING FACTOR FOR COVER

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FUEL_MOD:FUEL',0,ZHOOK_HANDLE)

ASSOCIATE(YDGEM=>SELF%GEOM%YRGEM,YDDIM=>SELF%GEOM%YRDIM,YDGSGEOM=>SELF%GEOM%YRGSGEOM(KIBL),YDSTEP=>SELF%TSTEP)

! 0. SETUP VARIABLES (PFT(0) is nothing)

!ZFD is the mass density based on regressing the PSCVL/PSCVH 
!of the PSTVL/PSTVH with the AGB, it serves as an approximation 
!of the mass density for a given vegetation type.
ZFD=(/4.42_JPRB,1.55_JPRB,101.03_JPRB,76.98_JPRB,146.38_JPRB, &
    & 300.01_JPRB,7.54_JPRB,0.01_JPRB,9.56_JPRB,2.47_JPRB,1.18_JPRB, &
    & 0.01_JPRB,3.60_JPRB,0.01_JPRB,0.01_JPRB,63.87_JPRB,63.87_JPRB, &
    & 122.08_JPRB,122.08_JPRB/)

!ZLMA is the leaf mass density in (Kg m-2 lai-1)
ZLMA=(/0.1370_JPRB,0.0495_JPRB,0.2263_JPRB,0.1006_JPRB,0.0823_JPRB, &
     & 0.1039_JPRB,0.1370_JPRB,0.1370_JPRB,0.0495_JPRB,0.1370_JPRB, &
     & 0.1370_JPRB,0.1370_JPRB,0.1370_JPRB,0.1370_JPRB,0.1370_JPRB, &
     & 0.1515_JPRB,0.0709_JPRB,0.0823_JPRB,0.0823_JPRB/)

!ZLAC is the alpha coefficient taken from Harper et al., 2018 
!estimates per PFT.
ZLAC=(/0.005_JPRB,0.005_JPRB,0.65_JPRB,0.80_JPRB,0.78_JPRB,0.845_JPRB, &
     & 0.005_JPRB,0.005_JPRB,0.005_JPRB,0.005_JPRB,0.005_JPRB, &
     & 0.005_JPRB,0.005_JPRB,0.005_JPRB,0.005_JPRB,0.13_JPRB,0.13_JPRB, &
     & 0.78_JPRB,0.78_JPRB/)

!ZMSC is the static component of the wood load per vegetation 
! type and is a function of total mass calculated offline as 
! the residual from total live - leaf and wood mass as a func. of LAI
ZMSC=(/0.62833981_JPRB, 0.58869273_JPRB, 0.46880262_JPRB, 0.33528824_JPRB, &
    &  0.47032268_JPRB, 0.41006731_JPRB, 0.48550652_JPRB,0.0_JPRB, 0.01_JPRB, &
    &  0.6960738_JPRB, 0.5855936_JPRB, 0.01_JPRB, 0.27677251_JPRB, 0.01_JPRB, &
    & 0.01_JPRB, 0.35474094_JPRB, 0.5985808_JPRB,0.43414621_JPRB, 0.01_JPRB/)

!ZLDR is the ratio of living to dead mass averaged over all times for 
!a given vegetation type, the estimates are taken form multiple 
!literature sources, see McNorton & Di Giuseppe, 2024
!ZLDR=(/0.01_JPRB,0.85_JPRB,0.85_JPRB,0.65_JPRB,0.55_JPRB,0.60_JPRB,
!0.85_JPRB,0.60_JPRB,0.50_JPRB,0.75_JPRB,0.85_JPRB,0.65_JPRB,0.01_JPRB,
!0.65_JPRB,0.01_JPRB,0.01_JPRB,0.70_JPRB,0.65_JPRB,0.60_JPRB,0.60_JPRB,0.50_JPRB/)

!ZDFF is the fraction of the total dead mass that is foliage, it is fixed in time and is PFT specific based on NFDRS 2016 values
ZDFF=(/1.0_JPRB,1.0_JPRB,0.45_JPRB,0.6_JPRB,0.9_JPRB,0.1_JPRB,1.0_JPRB, &
     & 0.5_JPRB,0.5_JPRB,1.0_JPRB,0.5_JPRB,0.5_JPRB,0.5_JPRB,0.5_JPRB, &
     & 0.5_JPRB,0.5_JPRB,0.9_JPRB,0.9_JPRB,0.9_JPRB/)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!! 1. Fuel total is updated using CAMS PSNEE with BFAS correction !!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

DO JL=KIDIA,KFDIA
  IF ((PSCVL(JL) + PSCVH(JL)) > 0.001_JPRB .AND. PSTVL(JL) > 0) THEN

   ITYL = NINT(PSTVL(JL))
   ITYH = NINT(PSTVH(JL))
   ZNC  = 1.0_JPRB/(PSCVH(JL)+PSCVL(JL))

   ZTFL = PSLLFL(JL) + PSLWFL(JL) + PSDFFL(JL) + PSDWFL(JL)
   ZTFL = MAX(0.0_JPRB,ZTFL + (PSNEE(JL)*YDSTEP/2.0_JPRB)) ! PSNEE in kg CO2 m-2, assume total flux 50% carbon

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 2. Split between low and high vegetation according to PFT mass density and cover
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ZLFL = ZTFL * ( (ZFD(ITYL)*PSCVL(JL)*ZNC) / (ZFD(ITYL)*PSCVL(JL)*ZNC + ZFD(ITYH)*PSCVH(JL)*ZNC) )
   ZHFL = ZTFL * ( (ZFD(ITYH)*PSCVH(JL)*ZNC) / (ZFD(ITYL)*PSCVL(JL)*ZNC + ZFD(ITYH)*PSCVH(JL)*ZNC) )

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 3. Then split between leaf/wood live/dead based on literature and LAI
! Computed for low and high vegetation seperately then added.
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ZLLL = MIN(ZLFL, ZLMA(ITYL)*PSCVL(JL)*ZNC*PSLAIL(JL)) ! Live Low Leaf Load
   ZHLL = MIN(ZHFL, ZLMA(ITYH)*PSCVH(JL)*ZNC*PSLAIH(JL)) ! Live High Leaf Load

   ZLWL = MIN(ZLFL - ZLLL, (ZLAC(ITYL)*PSCVL(JL)*ZNC*PSLAIL(JL)**1.667 + ZMSC(ITYL)*ZLFL)) ! Live Low Wood Load
   ZHWL = MIN(ZHFL - ZHLL, (ZLAC(ITYH)*PSCVH(JL)*ZNC*PSLAIH(JL)**1.667 + ZMSC(ITYH)*ZHFL)) ! Live High Wood Load

   ZLDF = MAX(0.0_JPRB,ZDFF(ITYL)*(ZLFL-(ZLLL + ZLWL))) ! Dead Low Foliage Load
   ZHDF = MAX(0.0_JPRB,ZDFF(ITYH)*(ZHFL-(ZHLL + ZHWL))) ! Dead High Foliage Load

   ZLDW = MAX(0.0_JPRB,ZLFL - (ZLLL + ZLWL + ZLDF)) ! Dead Low Wood Load
   ZHDW = MAX(0.0_JPRB,ZHFL - (ZHLL + ZHWL + ZHDF)) ! Dead High Wood Load

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! 4. Aggregate Low and High back to totals
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PSLLFL(JL) = ZLLL+ZHLL
   PSLWFL(JL) = ZLWL+ZHWL
   PSDFFL(JL) = ZLDF+ZHDF
   PSDWFL(JL) = ZLDW+ZHDW


!   IF ( (YDGSGEOM%GELAT(JL)/RPI*180. > 29.0_JPRB) .AND. (YDGSGEOM%GELAT(JL)/RPI*180. < 31.0_JPRB) &
!   & .AND. (YDGSGEOM%GELAM(JL)/RPI*180. > 1.0_JPRB) .AND. (YDGSGEOM%GELAM(JL)/RPI*180. < 3.0_JPRB)) THEN
!    WRITE(NULOUT,'(A,3F12.6)') 'LAT-LON',YDGSGEOM%GELAT(JL)/RPI * 180.,YDGSGEOM%GELAM(JL)/RPI * 180.
!    WRITE(NULOUT,'(A,3E19.12)') 'PSNEE ', PSNEE(JL)*YDSTEP/2.0_JPRB
!    WRITE(NULOUT,'(A,3F12.6)') 'HIGH/LOW LAI',PSLAIH(JL),PSLAIL(JL)
!    WRITE(NULOUT,'(A,3F12.6)') 'LIVE LEAF',PSLLFL(JL)
!    WRITE(NULOUT,'(A,3F12.6)') 'LIVE WOOD',PSLWFL(JL)
!    WRITE(NULOUT,'(A,3F12.6)') 'DEAD FOLIAGE',PSDFFL(JL)
!    WRITE(NULOUT,'(A,3F12.6)') 'DEAD WOOD',PSDWFL(JL)
!   ENDIF

  ENDIF
ENDDO

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('FUEL_MOD:FUEL',1,ZHOOK_HANDLE)
END SUBROUTINE FUEL
END MODULE FUEL_MOD
