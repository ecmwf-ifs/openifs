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

MODULE YOMOZO
!     -----------------------------------------------
!     *YOMOZO* - STORAGE OF LINEAR OZONE COEFFICIENTS
!     -----------------------------------------------
! Modifications
!   2024-06-21  T. Stockdale   Complete rewrite for IFS

USE PARKIND1  ,ONLY : JPRB, JPIM

IMPLICIT NONE

SAVE

! Type to store linear ozone coefficients
TYPE :: TOZO

!  ARRAYS TO READ TIME_VARYING OZONE COEFFICIENTS FROM NETCDF
!  These arrays allocated and populated with type procedures

!  Global arrays, various time values at input resolution 
  REAL(KIND=JPRB),ALLOCATABLE:: TOZC_MON1(:,:,:)  ! lat,lev,coeff
  REAL(KIND=JPRB),ALLOCATABLE:: TOZC_MON2(:,:,:)  ! lat,lev,coeff
  REAL(KIND=JPRB),ALLOCATABLE:: TOZC     (:,:,:)  ! lat,lev,coeff
  ! Corresponding mean pressures, optional, only allocated if provided in file
  REAL(KIND=JPRB),ALLOCATABLE:: PRESSURE_MON1(:,:) ! lat,lev
  REAL(KIND=JPRB),ALLOCATABLE:: PRESSURE_MON2(:,:) ! lat,lev
  REAL(KIND=JPRB),ALLOCATABLE:: PRESSURE     (:,:) ! lat,lev

! Year and month of the currently stored months
  INTEGER(KIND=JPIM) :: YEAR1, YEAR2, MON1, MON2
! Long-term variability represented by "epochs" (integer years)
  INTEGER(KIND=JPIM), ALLOCATABLE :: EPOCH(:)

  CHARACTER(LEN=128), ALLOCATABLE :: VAR_NAME(:)
  CHARACTER(LEN=512) :: FILE_NAME

  INTEGER(KIND=JPIM):: NLAT=0, NLEV=0, NMON=0, NOZC=0, NEPOCH=0
! Latitude start and increment of input grid, in radians
  REAL(KIND=JPRB) :: LAT1 = 0.0_JPRB, DLAT = 0.0_JPRB

  LOGICAL :: IS_INITIALISED = .FALSE.

!  Global array, single time value at model resolution, used by old ECMWF input format only
!  Allocated in setup/suallo.F90, first dimension is nlevels*ncoeffs
  REAL(KIND=JPRB),ALLOCATABLE:: TOZ2DG(:,:)  ! lev*coeff,lat

!  GRID POINT ARRAYS FOR OZONE: DM-LOCAL VERSIONS (preserved for Arpege)
!  These are allocated directly in climate/updcli.F90, not by a module procedure

!     THE FIELDS FOR OZONE PARAMETERIZATION MAY BE STORED IN A FULL 3D BUFFER
!     OR ONLY IN A LATITUDExLEVEL ARRAY (VALID ONLY IF NSTTYP = 1 )

  REAL(KIND=JPRB),ALLOCATABLE:: TOZ2DL(:,:)
  REAL(KIND=JPRB),ALLOCATABLE:: TOZ3DBL(:,:)

!     TEECL2: EQUIVALENT CHLORINE CONTENT**2
  REAL(KIND=JPRB) ::  TEECL2

CONTAINS

PROCEDURE :: SETUP => SETUP
PROCEDURE :: SU_OZOREAD
PROCEDURE :: UPDATE
PROCEDURE :: LOAD_MONTH
FINAL     :: FINALIZE_OZO

END TYPE TOZO

CONTAINS

SUBROUTINE SETUP(SELF,YDGEOMETRY,YDEPHY)

USE YOMLUN       , ONLY : NULOUT
USE YOMHOOK,       ONLY : LHOOK, DR_HOOK, JPHOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOEPHY   , ONLY : TEPHY

IMPLICIT NONE

CLASS(TOZO),    INTENT(INOUT):: SELF
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
TYPE(TEPHY)    ,INTENT(INOUT)   :: YDEPHY   ! CO3CHEMFILE is updated

CHARACTER(LEN=512) :: CLFILENAME, CLDIRECTORY
CHARACTER(LEN=32)  :: CLSUFFIX
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('YOMOZO:SETUP',0,ZHOOK_HANDLE)
ASSOCIATE(LO3CH_HLO=>YDEPHY%LO3CH_HLO,CO3CHEMFILE=>YDEPHY%CO3CHEMFILE, &
 &  CO3CHEM=>YDEPHY%CO3CHEM,NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

! If prefixed by "/" treat as absolute path, otherwise read from $DATA/ifsdata
! If 'unset', create from CO3CHEM and model vertical resolution (not available in su0phy)

IF (CO3CHEMFILE(1:1) /= "." .AND. CO3CHEMFILE(1:1) /= "/") THEN
  ! Default filename depends on vertical resolution, not available in
  ! su0phy.F90, so must be built here
  IF(CO3CHEMFILE=='unset') THEN
    IF(NFLEVG<100) THEN
      WRITE(CLSUFFIX,FMT='(''_L'',I2.2,''.nc'')') NFLEVG
    ELSE
      WRITE(CLSUFFIX,FMT='(''_L'',I3.3,''.nc'')') NFLEVG
    ENDIF
    CO3CHEMFILE='o3chem_'//CO3CHEM//TRIM(CLSUFFIX)
  ENDIF
  ! Prefix file name by the data directory name from the "DATA"
  ! environment variable, if present
  CALL GET_ENVIRONMENT_VARIABLE("DATA",CLDIRECTORY)
  IF (CLDIRECTORY /= " ") THEN
    CLFILENAME = TRIM(CLDIRECTORY) // "/ifsdata/" // TRIM(CO3CHEMFILE)
  ELSE
    CLFILENAME = TRIM(CO3CHEMFILE)
  ENDIF
ELSE
  ! File name starts with "." or "/": treat as an absolute path
  CLFILENAME = TRIM(CO3CHEMFILE)
ENDIF

IF(LO3CH_HLO) THEN
  SELF%NOZC=7
  ALLOCATE(SELF%VAR_NAME(SELF%NOZC))
  SELF%VAR_NAME(1)='mean_ozone'
  SELF%VAR_NAME(2)='mean_ozone_production_rate'
  SELF%VAR_NAME(3)='mean_ozone_relaxation_timescale'
  SELF%VAR_NAME(4)='mean_temperature'
  SELF%VAR_NAME(5)='ozone_production_rate_sensitivity_to_temperature'
  SELF%VAR_NAME(6)='mean_TCO'
  SELF%VAR_NAME(7)='ozone_production_rate_sensitivity_to_TCO'
ELSE
  CALL ABOR1('NOZOFORMAT=1 only available for HLO')
ENDIF

! Read ozone coefficient file and allocate arrays
CALL SU_OZOREAD(SELF,CLFILENAME)

SELF%IS_INITIALISED = .TRUE.

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('YOMOZO:SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP


SUBROUTINE FINALIZE_OZO(SELF)

TYPE(TOZO),      INTENT(INOUT) :: SELF

! Arrays initialised by procedure
IF(SELF%IS_INITIALISED) THEN
  DEALLOCATE(SELF%TOZC_MON1)
  DEALLOCATE(SELF%TOZC_MON2)
  DEALLOCATE(SELF%TOZC     )
  IF(ALLOCATED(SELF%PRESSURE_MON1)) DEALLOCATE(SELF%PRESSURE_MON1)
  IF(ALLOCATED(SELF%PRESSURE_MON2)) DEALLOCATE(SELF%PRESSURE_MON2)
  IF(ALLOCATED(SELF%PRESSURE     )) DEALLOCATE(SELF%PRESSURE     )
  DEALLOCATE(SELF%VAR_NAME)
  IF(ALLOCATED(SELF%EPOCH)) DEALLOCATE(SELF%EPOCH)
  SELF%IS_INITIALISED=.FALSE.
ENDIF

! Arrays which may or may not have been allocated elsewhere
IF(ALLOCATED(SELF%TOZ2DG)) DEALLOCATE(SELF%TOZ2DG)
IF(ALLOCATED(SELF%TOZ2DL)) DEALLOCATE(SELF%TOZ2DL)
IF(ALLOCATED(SELF%TOZ3DBL)) DEALLOCATE(SELF%TOZ3DBL)

END SUBROUTINE FINALIZE_OZO


SUBROUTINE SU_OZOREAD(SELF,CDFILENAME)

USE YOMLUN       , ONLY : NULOUT
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE EASY_NETCDF_READ_MPI, ONLY : NETCDF_FILE
USE YOMCST              , ONLY : RPI

IMPLICIT NONE

CLASS(TOZO),      INTENT(INOUT) :: SELF
CHARACTER(LEN=*), INTENT(IN)    :: CDFILENAME

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! The NetCDF file containing the input ozone data
TYPE(NETCDF_FILE)  :: FILE

! Local variables to read the netcdf file
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZLAT
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZLEVEL

IF (LHOOK) CALL DR_HOOK('YOMOZO:SU_OZOREAD',0,ZHOOK_HANDLE)

! Save for future reads
  SELF%FILE_NAME = CDFILENAME

  CALL FILE%OPEN(TRIM(CDFILENAME), IVERBOSE=4)

! Read latitudes and levels
  CALL FILE%GET('latitude', ZLAT)
  SELF%NLAT = SIZE(ZLAT)
  SELF%LAT1 = ZLAT(1) * RPI / 180.0_JPRB
  SELF%DLAT = (ZLAT(2)-ZLAT(1)) * RPI / 180.0_JPRB
  CALL FILE%GET('level', ZLEVEL)
  SELF%NLEV = SIZE(ZLEVEL)
  SELF%NMON=12
  IF (FILE%EXISTS('epoch')) THEN
    CALL FILE%GET('epoch', SELF%EPOCH)
    SELF%NEPOCH=SIZE(SELF%EPOCH)
  ENDIF

  CALL FILE%CLOSE()

  ! Allocate the input and time interpolation arrays
  ALLOCATE(SELF%TOZC_MON1(SELF%NLAT,SELF%NLEV,SELF%NOZC))
  ALLOCATE(SELF%TOZC_MON2(SELF%NLAT,SELF%NLEV,SELF%NOZC))
  ALLOCATE(SELF%TOZC(SELF%NLAT,SELF%NLEV,SELF%NOZC))
  IF (FILE%EXISTS('pressure')) THEN
    ALLOCATE(SELF%PRESSURE_MON1(SELF%NLAT,SELF%NLEV))
    ALLOCATE(SELF%PRESSURE_MON2(SELF%NLAT,SELF%NLEV))
    ALLOCATE(SELF%PRESSURE(SELF%NLAT,SELF%NLEV))
  ENDIF

  ! Currently no year/month is loaded
  SELF%YEAR1 = -1
  SELF%YEAR2 = -1
  SELF%MON1  = -1
  SELF%MON2  = -1

IF (LHOOK) CALL DR_HOOK('YOMOZO:SU_OZOREAD',1,ZHOOK_HANDLE)

END SUBROUTINE SU_OZOREAD


SUBROUTINE UPDATE(SELF,KYEAR,PMONTH)

  USE YOMLUN,  ONLY : NULOUT
  USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK

  IMPLICIT NONE

  CLASS(TOZO)  ,      INTENT(INOUT) :: SELF
  INTEGER(KIND=JPIM), INTENT(IN)    :: KYEAR
  REAL(KIND=JPRB),    INTENT(IN)    :: PMONTH

  ! Local variables
  ! Indices to first and second month, and corresponding years, in interpolation
  INTEGER(KIND=JPIM) :: IM1, IM2, IY1, IY2
  REAL(KIND=JPRB)    :: ZWEIGHT, ZW1, ZW2

  INTEGER(KIND=JPIM) :: JA,JL,JCH,JLEV,KLAT1,KLAT2

  REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

  IF (LHOOK) CALL DR_HOOK('YOMOZO:UPDATE',0,ZHOOK_HANDLE)

  ! Weight is the decimal part of PMONTH
  ZWEIGHT = PMONTH - INT(PMONTH)

  ! Fold indices into the range 1-12, modulo function needed for pmonth<1.0
  IM1 = MODULO(INT(PMONTH)-1, 12)+1
  IM2 = MODULO(INT(PMONTH),   12)+1

  IY1 = KYEAR
  IY2 = KYEAR
  IF (PMONTH < 1.0_JPRB) THEN
    IY1 = KYEAR-1
  ELSEIF (PMONTH >= 12.0_JPRB) THEN
    IY2 = KYEAR+1
  ENDIF

  WRITE(NULOUT,'(A,I4,A,F10.7,A)') 'YOMOZO: Updating linear ozone coefficients to year=', &
         &  KYEAR, ', month=', PMONTH, ' (Jan15=1.0)'
  
  IF (SELF%MON1 /= IM1 .OR. SELF%YEAR1 /= IY1) THEN
    ! First month in interpolation needs updating - first see if we
    ! can copy over second month
    IF (SELF%MON2 == IM1 .AND. SELF%YEAR2 == IY1) THEN
      WRITE(NULOUT,'(A,I4,A,I2,A)') 'YOMOZO: Copying ozone data for year=', IY1, ', month=', IM1, &
           & ' from second to first interpolation point'
      SELF%TOZC_MON1 = SELF%TOZC_MON2
      SELF%YEAR1 = IY1
      SELF%MON1  = IM1
      IF(ALLOCATED(SELF%PRESSURE)) SELF%PRESSURE_MON1 = SELF%PRESSURE_MON2
    ELSE
      IF(ALLOCATED(SELF%PRESSURE_MON1)) THEN
        CALL SELF%LOAD_MONTH(IY1, IM1, SELF%TOZC_MON1, PPRESSURE_MON=SELF%PRESSURE_MON1)
      ELSE
        CALL SELF%LOAD_MONTH(IY1, IM1, SELF%TOZC_MON1)
      ENDIF
      SELF%YEAR1 = IY1
      SELF%MON1  = IM1
    ENDIF
  ENDIF
  IF (SELF%MON2 /= IM2 .OR. SELF%YEAR2 /= IY2) THEN
    ! Second month in interpolation needs updating
    IF(ALLOCATED(SELF%PRESSURE_MON2)) THEN
      CALL SELF%LOAD_MONTH(IY2, IM2, SELF%TOZC_MON2, PPRESSURE_MON=SELF%PRESSURE_MON2)
    ELSE
      CALL SELF%LOAD_MONTH(IY2, IM2, SELF%TOZC_MON2)
    ENDIF
    SELF%YEAR2 = IY2
    SELF%MON2  = IM2
  ENDIF

  SELF%TOZC = (1.0_JPRB - ZWEIGHT) * SELF%TOZC_MON1 &
       &    +             ZWEIGHT  * SELF%TOZC_MON2
  IF(ALLOCATED(SELF%PRESSURE)) THEN
    SELF%PRESSURE = (1.0_JPRB - ZWEIGHT) * SELF%PRESSURE_MON1 &
         &        +             ZWEIGHT  * SELF%PRESSURE_MON2
  ENDIF


IF (LHOOK) CALL DR_HOOK('YOMOZO:UPDATE',1,ZHOOK_HANDLE)

END SUBROUTINE UPDATE


! Load a month snapshot of ozone coefficients from file
SUBROUTINE LOAD_MONTH(SELF, KYEAR, KMON, POZC_MON, PPRESSURE_MON)

  USE YOMLUN,  ONLY : NULOUT
  USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
  USE EASY_NETCDF_READ_MPI, ONLY : NETCDF_FILE

  IMPLICIT NONE

  ! Arguments
  CLASS(TOZO),      INTENT(INOUT) :: SELF
  INTEGER(KIND=JPIM), INTENT(IN)    :: KYEAR, KMON

  ! Ozone coefficients, dimensioned lat,lev,species
  REAL(KIND=JPRB),    INTENT(OUT)   :: POZC_MON(:,:,:)
  ! Pressure (Pa), dimensioned lat,lev, only if available
  REAL(KIND=JPRB),    INTENT(OUT), OPTIONAL   :: PPRESSURE_MON(:,:)

  ! Local variables
  TYPE(NETCDF_FILE)  :: FILE

  REAL(KIND=JPRB)    :: ZWEIGHT

  ! Indices to first and second epoch for interpolation (IY2=0 if no
  ! interpolation)
  INTEGER(KIND=JPIM) :: IY1, IY2

  REAL(KIND=JPRB), ALLOCATABLE :: ZTEMP_ARR1(:,:), ZTEMP_ARR2(:,:)

  ! Loop indices for epoch and coefficient
  INTEGER(KIND=JPIM) :: JY, JA

  REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YOMOZO:LOAD_MONTH',0,ZHOOK_HANDLE)

  CALL FILE%OPEN(TRIM(SELF%FILE_NAME), IVERBOSE=4)

  ! For epoch-varying ozone we need to find the year indices and weight
  IF (ALLOCATED(SELF%EPOCH)) THEN
    IY1 = 0
    IY2 = 0
    ZWEIGHT = 1.0_JPRB
    DO JY = 1,SIZE(SELF%EPOCH)-1
      IF (KYEAR <= SELF%EPOCH(JY)) THEN
        ! Found an exact year: "<=" rather than "==" because if
        ! requested year is before the first one in the file we clamp
        ! at the first year
        IY1 = JY
        EXIT
      ELSEIF (KYEAR < SELF%EPOCH(JY+1)) THEN
        ! Year falls between two in the file: interpolate
        IY1 = JY
        IY2 = JY+1
        ZWEIGHT = (REAL(SELF%EPOCH(JY+1),JPRB) - REAL(KYEAR,JPRB)) &
             &   /(REAL(SELF%EPOCH(JY+1),JPRB) - REAL(SELF%EPOCH(JY),JPRB))
        EXIT
      ENDIF
    ENDDO
    IF (IY1 == 0) THEN
      ! Year not yet found so must be the last one
      IY1 = SIZE(SELF%EPOCH)
    ENDIF

    DO JA = 1,SELF%NOZC
      IF (IY2 == 0) THEN
        ! Exact year required
        CALL FILE%GET(TRIM(SELF%VAR_NAME(JA)), ZTEMP_ARR1, KMON, IY1)
        POZC_MON(:,:,JA) = ZTEMP_ARR1(:,:)
      ELSE
        ! Interpolate between two years
        CALL FILE%GET(TRIM(SELF%VAR_NAME(JA)), ZTEMP_ARR1, KMON, IY1)
        CALL FILE%GET(TRIM(SELF%VAR_NAME(JA)), ZTEMP_ARR2, KMON, IY2)
        POZC_MON(:,:,JA) = ZWEIGHT  * ZTEMP_ARR1 &
           &   + (1.0_JPRB-ZWEIGHT) * ZTEMP_ARR2
      ENDIF
    ENDDO
  ! If no epoch, just read monthly value
  ELSE
    DO JA = 1,SELF%NOZC
      CALL FILE%GET(TRIM(SELF%VAR_NAME(JA)), ZTEMP_ARR1, KMON)
      POZC_MON(:,:,JA) = ZTEMP_ARR1(:,:)
    ENDDO
  ENDIF

  IF(PRESENT(PPRESSURE_MON)) THEN
    CALL FILE%GET('pressure', ZTEMP_ARR1, KMON)
    PPRESSURE_MON(:,:) = ZTEMP_ARR1(:,:)
  ENDIF

  CALL FILE%CLOSE()

  IF (LHOOK) CALL DR_HOOK('YOMOZO:LOAD_MONTH',1,ZHOOK_HANDLE)

END SUBROUTINE LOAD_MONTH


END MODULE YOMOZO
