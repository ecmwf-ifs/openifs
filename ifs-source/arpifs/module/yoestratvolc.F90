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

MODULE YOESTRATVOLC

USE PARKIND1,ONLY : JPIM,JPRB

IMPLICIT NONE

!     ---------------------------------------------------------------------
!*    ** *YOESTRATVOLC* - STRATOSPHERIC VOLCANIC AEROSOL ZONAL MEAN DATA
!     ---------------------------------------------------------------------

!  Hard coded values for old GISS input data
INTEGER(KIND=JPIM), PARAMETER :: ISHIST=1850, IEHIST=2100, INLAT=24

! RAERV  : REAL   : VOLCANIC OPTICAL THICKNESS 
! RLATV  : REAL   : REFERENCE LATITUDES, stored in type for convenience
! RPRESSUREV: REAL: Reference pressure of input levels (1:size+1)
! RTAEVO : REAL   : TIME-INTERPOLATED STRATOS.VOLCANIC OPTICAL THICKNESS
! IVLAT  : Number of latitudes in volcanic data arrays
! IVLEV  : Number of vertical levels in volcanic data arrays
! LVOLCDATA : LOGICAL   : .TRUE.  READ STRATOS.VOLCANIC OPTICAL THICKNESS FROM FILE
! CVOLCDATA : CHARACTER : FILENAME FOR STRATOS.VOLCANIC OPTICAL THICKNESS DATA
! NVOLCFORMAT : INTEGER : FORMAT FOR CVOLCDATA FILE (1: GISS-style 1D data, 2: GloSSAC-style 2D data)

TYPE :: TESTRATVOLC
REAL(KIND=JPRB), POINTER, DIMENSION(:,:,:,:) :: RAERV  => NULL()
REAL(KIND=JPRB), POINTER, DIMENSION(:)       :: RLATV  => NULL()
REAL(KIND=JPRB), POINTER, DIMENSION(:)       :: RPRESSUREV  => NULL()
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:) :: RTAEVO
INTEGER(KIND=JPIM) :: ISYEAR=ISHIST, IEYEAR=IEHIST
INTEGER(KIND=JPIM) :: IVLAT
INTEGER(KIND=JPIM) :: IVLEV

LOGICAL               :: LVOLCDATA
CHARACTER (LEN = 260) :: CVOLCDATA
INTEGER(KIND=JPIM)    :: NVOLCFORMAT

LOGICAL :: IS_INITIALISED = .FALSE.

CONTAINS 

PROCEDURE :: SETUP => SETUP_VOLC
FINAL     :: FINALIZE_VOLC

END TYPE TESTRATVOLC

!! storage arrays declared as global, to save on memory / initialisation costs
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:,:), TARGET, PRIVATE :: RAERV_STORAGE
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:),       TARGET, PRIVATE :: RLATV_STORAGE
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:),       TARGET, PRIVATE :: RPRESSUREV_STORAGE
INTEGER(KIND=JPIM) :: SMART_VOLC_POINTER_COPIES = 0

! REPAER : REAL   : SECURITY PARAMETER FOR VOLCANIC AEROSOL
REAL(KIND=JPRB)      , SAVE :: REPAER



CONTAINS

SUBROUTINE SETUP_VOLC(SELF, LCALL_SUECVOLC)
  USE YOMLUN, ONLY : NULOUT
  !------------
  CLASS(TESTRATVOLC), INTENT(INOUT) :: SELF
  LOGICAL, INTENT(IN)               :: LCALL_SUECVOLC
  !------------
#include "abor1.intfb.h"
  !------------

!! check whether the main storage arrays have already been initialised
IF (SMART_VOLC_POINTER_COPIES > 0) THEN
    SMART_VOLC_POINTER_COPIES = SMART_VOLC_POINTER_COPIES + 1 !! this is used to be able to deallocate cleanly only if number reaches 0
  
    !! point derived_type pointers to main storage arrays
    SELF%RAERV  => RAERV_STORAGE
    SELF%RLATV  => RLATV_STORAGE
    SELF%RPRESSUREV  => RPRESSUREV_STORAGE

    !! parts of the data structure which are replicated for each instance
    SELF%IVLAT=SIZE(SELF%RLATV)
    SELF%IVLEV=SIZE(SELF%RPRESSUREV)-1
    IF(SELF%NVOLCFORMAT==1) THEN
      ALLOCATE(SELF%RTAEVO(46,1))
    ELSE
      ALLOCATE(SELF%RTAEVO(SELF%IVLAT,SELF%IVLEV))
    ENDIF

ELSE
  
  IF (ANY( (/ ALLOCATED(RAERV_STORAGE ), ALLOCATED(RLATV_STORAGE) /) ) ) THEN
    CALL ABOR1('Global storage arrays for VOLC type have already been allocated!')
  ENDIF

! FOR NVOLCFORMAT=1, define arrays now
  IF(SELF%NVOLCFORMAT==1) THEN
    SELF%IVLAT=INLAT
    SELF%IVLEV=1
    ALLOCATE(RAERV_STORAGE(SELF%IVLAT,1,ISHIST:IEHIST,12))
    ALLOCATE(RLATV_STORAGE(SELF%IVLAT))
    ALLOCATE(RPRESSUREV_STORAGE(SELF%IVLEV+1))
    !! point derived_type pointers to main storage arrays
    SELF%RAERV  => RAERV_STORAGE
    SELF%RLATV  => RLATV_STORAGE
    SELF%RPRESSUREV  => RPRESSUREV_STORAGE
    ALLOCATE(SELF%RTAEVO(46,1))
  ENDIF

! For NVOLCFORMAT=2, allocation of arrays takes place when data are read, because only then are array sizes known
  CALL SUECVOLC(SELF)
    
  !! this is the first time the storage arrays are being set up, so set to 1
  SMART_VOLC_POINTER_COPIES = 1 !! this is used to be able to deallocate cleanly only if number reaches 0

ENDIF

SELF%IS_INITIALISED = .TRUE.

END SUBROUTINE SETUP_VOLC

SUBROUTINE FINALIZE_VOLC(SELF)
  USE YOMLUN, ONLY : NULOUT
  !------------
  TYPE(TESTRATVOLC), INTENT(INOUT) :: SELF
  !------------
  INTEGER(KIND=JPIM) :: I_PTR_CNT

#include "abor1.intfb.h" 

!! if self has not been initialized, it should not count in the smart pointer references
IF (SELF%IS_INITIALISED) THEN 

  I_PTR_CNT = SMART_VOLC_POINTER_COPIES

  !! check whether the main storage arrays are referenced by more than one derived type
  IF (I_PTR_CNT > 1) THEN
    SMART_VOLC_POINTER_COPIES = SMART_VOLC_POINTER_COPIES - 1 !! this is used to be able to deallocate cleanly only if number reaches 0
  
  ELSEIF (I_PTR_CNT == 1) THEN
  
    WRITE(NULOUT,*) 'Last reference to VOLC storage arrays being destroyed, so deallocating main storage'
  
    DEALLOCATE(RAERV_STORAGE)
    DEALLOCATE(RLATV_STORAGE)
    DEALLOCATE(RPRESSUREV_STORAGE)

    SMART_VOLC_POINTER_COPIES = 0

  ELSEIF (I_PTR_CNT <= 0) THEN
  
    CALL ABOR1('Trying to deallocate VOLC storage arrays that have already been deallocated')

  ENDIF

  DEALLOCATE(SELF%RTAEVO)

  SELF%RAERV  => NULL()
  SELF%RLATV  => NULL()
  SELF%RPRESSUREV  => NULL()
  SELF%IS_INITIALISED = .FALSE.

ENDIF

END SUBROUTINE FINALIZE_VOLC

!==========================================================================================


#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!pgi$r opt=0 
SUBROUTINE SUECVOLC(YDESTRATVOLC)
!DEC$ NOOPTIMIZE

!**** *SUECVOLC* - DEFINES ZONAL MEAN VOLCANIC AEROSOL DATASET VALUES


! Adapted from SUECAEC, written by J.-J. MORCRETTE 1998-12-21
!
!     MODIFICATIONS.
!     --------------
!      JJ.Morcrette 20080206 revision handling GISS volcanic aerosols
!      H.Hersbach  08-11-2010 Option for reading GISS volcanic aerosols from file
!      F. Vana     05-Mar-2015  Support for single precision
!      C. Roberts 2017-02-30, added support for perpetual forcing (NCMIPFIXYR)
!      O. Marsden 2018-01-30 Split the update out from the setup, new UPDECAEC routine
!      T. Stockdale 2022-12-07  Introduce NVOLCFORMAT and support for netcdf input
!-----------------------------------------------------------------------

USE PARKIND1     , ONLY : JPRD, JPIM, JPRB
USE YOMLUN       , ONLY : NULOUT, FOPEN
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE EASY_NETCDF_READ_MPI, ONLY : NETCDF_FILE

IMPLICIT NONE

TYPE(TESTRATVOLC), INTENT(INOUT) :: YDESTRATVOLC

!     -----------------------------------------------------------------

INTEGER(KIND=JPIM) :: JI, JL, JK
INTEGER(KIND=JPIM) :: ILMO(12)

INTEGER(KIND=JPIM) :: IU, INLEV, IYEAR, ILAT, IDUM
REAL(KIND=JPRB)    :: Z_GRID, ZINT, ZLAT, ZRES, ZRESM, ZRESP, ZTIMI, ZXTIME
REAL(KIND=JPRB)    :: ZW1, ZW2
REAL(KIND=JPRD)    :: ZAERV_D(12), ZLATV_D(INLAT)
CHARACTER(LEN=1000):: CLINE
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! The NetCDF file containing the input climatology
TYPE(NETCDF_FILE)  :: FILE

! Local variables to read the netcdf file
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZLATITUDE
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:) :: ZPRESS
INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:) :: IYMARR
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:) :: ZTEMP_ARR

! Other local variables
INTEGER(KIND=JPIM) :: IYMTOT,IY1,IY2,IMON,JY,JM,ICOUNT,JLEV,JLAT

#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "fcttim.func.h"      
#include "su_aerv.intfb.h"
#include "gphpre.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOESTRATVOLC:SUECVOLC',0,ZHOOK_HANDLE)

INLEV=0

IF(TRIM(YDESTRATVOLC%CVOLCDATA)=="") YDESTRATVOLC%LVOLCDATA=.FALSE.

IF (YDESTRATVOLC%LVOLCDATA) THEN
SELECT CASE(YDESTRATVOLC%NVOLCFORMAT)
CASE(1)
!- Read stratospheric AOD from file in the following GISS ascii format:
!
!    Optical Thickness in <xx1>to<yy1> km Level
!    Year/Lat Jan   Feb   Mar   Apr   May   Jun   Jul   Aug   Sep   Oct   Nov   Dec 
!    <year1> <lat1>  <optical thickness, Jan> ... <optical thickness, Dec> 
!            <lat2>  <optical thickness, Jan> ... <optical thickness, Dec>
!             .....
!            <lat24> <optical thickness, Jan> ... <optical thickness, Dec>
!    <year2> <lat1>  <optical thickness, Jan> ... <optical thickness, Dec> 
!             .....
!    Optical Thickness in <xx2>to<yy2> km Level
!             .....

   CALL FOPEN(KUNIT=IU,CDFILE=TRIM(YDESTRATVOLC%CVOLCDATA),CDFORM='FORMATTED',CDTEXT="SUECVOLC VOLCANIC HISTORY FILE")

   ILAT=1
   DO IDUM=1,100*INLAT*(IEHIST-ISHIST+1)  ! Dummy counter up to 100 levels to prevent endless loop
     READ(IU,'(A1000)',END=999)CLINE
     IF (INDEX(CLINE,"Optical")/=0) THEN
        INLEV=INLEV+1
        WRITE(NULOUT,'(A,I2,":",X,A)')"SUECVOLC: INLEV=",INLEV,TRIM(CLINE)
        CYCLE
     ENDIF
     IF (INDEX(CLINE,"Year")   /=0) CYCLE

     IF (ILAT==1) THEN
        READ(CLINE,*)IYEAR,ZLATV_D(ILAT),ZAERV_D(1:12)
        ! These lines can only extend the initial range from the starting point of 1850 to 2100, and if
        ! this happens we will be writing out-of-bounds to the data array. So disable.
        ! YDESTRATVOLC%ISYEAR=MIN(YDESTRATVOLC%ISYEAR,IYEAR)
        ! YDESTRATVOLC%IEYEAR=MAX(YDESTRATVOLC%IEYEAR,IYEAR)
     ELSE
        READ(CLINE,*)      ZLATV_D(ILAT),ZAERV_D(1:12)
     ENDIF
     YDESTRATVOLC%RLATV(ILAT) = REAL(ZLATV_D(ILAT),JPRB)

!    - Sum all vertical levels to get total optical thickness
!    - In future one might wish to retain level-dependent info
!    - Include safety check on range of years
     IF((IYEAR>=ISHIST).AND.(IYEAR<=IEHIST)) THEN
       YDESTRATVOLC%RAERV(ILAT,1,IYEAR,1:12)=YDESTRATVOLC%RAERV(ILAT,1,IYEAR,1:12)+REAL(ZAERV_D(1:12),JPRB)
     ENDIF  

     ILAT=MOD(ILAT,INLAT)+1
   ENDDO
   CALL ABOR1('SUECVOLC: AEROSOL OPTICAL DEPTHS FILE TOO LONG')
999  CONTINUE
   CLOSE (IU)

!  - Write out some statistics
   DO IYEAR=YDESTRATVOLC%ISYEAR,YDESTRATVOLC%IEYEAR
     WRITE(NULOUT,*)"SUECVOLC: AVERAGE VOLCANIC OPTICAL DEPTH FOR YEAR ",&
     &               IYEAR,":, ",SUM(YDESTRATVOLC%RAERV(1:INLAT,1,IYEAR,1:12))/(INLAT*12)
   ENDDO

CASE(2)
!- Read vertically-resolved volcanic aerosol data from netcdf file

  CALL FILE%OPEN(TRIM(YDESTRATVOLC%CVOLCDATA), IVERBOSE=4)

! Read latitudes and levels
  CALL FILE%GET("latitude", ZLATITUDE)
  YDESTRATVOLC%IVLAT = SIZE(ZLATITUDE)
  CALL FILE%GET("pressure", ZPRESS)
  YDESTRATVOLC%IVLEV = SIZE(ZPRESS)
  CALL FILE%GET("time", IYMARR)
  IYMTOT=SIZE(IYMARR)
  CALL FILE%GET("extinction", ZTEMP_ARR)

! Set time range (only complete calendar years supported so far)
! At the moment we allocate and use all available years, It will be more memory efficient to read in only the years we need. We
! should implement this. (Full dataset is 20Mb per task, small but not negligible, eg 0.25-0.5% of memory)

  IY1=IYMARR(1)/100
  IY2=IYMARR(IYMTOT)/100
  IMON=IYMARR(1)-IY1*100
  IF(IMON/=1) CALL ABOR1('SUECVOLC: invalid data in CVOLCDATA file, must start with MON=1')
  IMON=IYMARR(IYMTOT)-100*IY2
  IF(IMON/=12) CALL ABOR1('SUECVOLC: invalid data in CVOLCDATA file, must end with MON=12')
  YDESTRATVOLC%ISYEAR=IYMARR(1)/100
  YDESTRATVOLC%IEYEAR=IYMARR(IYMTOT)/100
  
! Allocate storage arrays and set pointers
  ALLOCATE(RAERV_STORAGE(YDESTRATVOLC%IVLAT,YDESTRATVOLC%IVLEV,IY1:IY2,12))
  ALLOCATE(RLATV_STORAGE(YDESTRATVOLC%IVLAT))
  ALLOCATE(RPRESSUREV_STORAGE(YDESTRATVOLC%IVLEV+1))
!! point derived_type pointers to main storage arrays
  YDESTRATVOLC%RAERV  => RAERV_STORAGE
  YDESTRATVOLC%RLATV  => RLATV_STORAGE
  YDESTRATVOLC%RPRESSUREV  => RPRESSUREV_STORAGE

! Set data arrays

  DO JLAT=1,YDESTRATVOLC%IVLAT
    RLATV_STORAGE(JLAT)=ZLATITUDE(JLAT)
  ENDDO
  DO JLEV=1,YDESTRATVOLC%IVLEV
    RPRESSUREV_STORAGE(JLEV)=ZPRESS(JLEV)
  ENDDO
  RPRESSUREV_STORAGE(YDESTRATVOLC%IVLEV+1)=202650.0_JPRB  ! 2*MSLP for use in interpolation

  ICOUNT=0
  DO JY=IY1,IY2
    DO JM=1,12
      ICOUNT=ICOUNT+1
      DO JLEV=1,YDESTRATVOLC%IVLEV
        DO JLAT=1,YDESTRATVOLC%IVLAT
          RAERV_STORAGE(JLAT,JLEV,JY,JM)=ZTEMP_ARR(JLAT,JLEV,ICOUNT)
        ENDDO
      ENDDO
    ENDDO
  ENDDO

! Allocate real-time array to contain time-varying field
  ALLOCATE(YDESTRATVOLC%RTAEVO(YDESTRATVOLC%IVLAT,YDESTRATVOLC%IVLEV))

  CALL FILE%CLOSE()

  INLEV=YDESTRATVOLC%IVLEV  ! local diagnostic output below

END SELECT
ELSE
!- Use hard-coded Volcanic GISS data; runs from 1957 only, not latest available set

  CALL ABOR1('SUECVOLC: hard-coded GISS data no longer available, must provide filename')

ENDIF

WRITE(NULOUT,'(A,I3,2I6)')"SUECVOLC: INLEV,ISYEAR,IEYEAR=",INLEV,YDESTRATVOLC%ISYEAR,YDESTRATVOLC%IEYEAR


IF (LHOOK) CALL DR_HOOK('YOESTRATVOLC:SUECVOLC',1,ZHOOK_HANDLE)


END SUBROUTINE SUECVOLC


END MODULE YOESTRATVOLC

