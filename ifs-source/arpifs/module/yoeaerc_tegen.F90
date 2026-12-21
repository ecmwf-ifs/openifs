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

MODULE YOEAERC_TEGEN

USE PARKIND1,ONLY : JPIM,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    ** *YOEAERC* - TEGEN/GISS AEROSOL CLIMATOLOGY
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: NFDECSO4DIM=185 , NLDECSO4DIM=210


TYPE :: TEAERC_TEGEN
REAL(KIND=JPRB) :: REPAER = -HUGE(1._JPRB)
REAL(KIND=JPRB), POINTER, DIMENSION(:,:,:) :: RAERBC => NULL(), RAEROR => NULL(), RAERSD => NULL()
REAL(KIND=JPRB), POINTER, DIMENSION(:,:,:) :: RAERSS => NULL(), RAERSU => NULL()
REAL(KIND=JPRB) :: RTAEBC(72,46), RTAEOR(72,46), RTAESD(72,46)
REAL(KIND=JPRB) :: RTAESS(72,46), RTAESU(72,46)

LOGICAL :: IS_INITIALISED = .FALSE.

CONTAINS 

PROCEDURE :: SETUP => SETUP_TEGEN
FINAL     :: FINALIZE_TEGEN

END TYPE TEAERC_TEGEN

!! storage arrays declared as global, to save on memory / initialisation costs
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:), TARGET, PRIVATE :: RAERBC_STORAGE, RAEROR_STORAGE, RAERSD_STORAGE
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:,:), TARGET, PRIVATE :: RAERSS_STORAGE, RAERSU_STORAGE
INTEGER(KIND=JPIM) :: SMART_TEGEN_POINTER_COPIES = 0

!     ----------------------------------------------------------------------------
!*    ** *YOEAERC* - HISTORICAL TROPOSPHERIC SO4 DATA (TOTAL BURDEN IN G/M^2)
!     ----------------------------------------------------------------------------

!TYPE(REGLATLON_FIELD) ::  RAERSO4  !! moved to YOMRIP, because has time-varying values
CHARACTER(LEN=260)    :: CLISTSO4,FILESO4(NFDECSO4DIM:NLDECSO4DIM)


!        * E.C.M.W.F. PHYSICS PACKAGE *

!     J.-J. MORCRETTE       E.C.M.W.F.      98/12/21

!  NAME     TYPE    PURPOSE
!  ----  :  ----  : ---------------------------------------------------
! -- for Tegen et al. 1997 climatology
! RAERBC : REAL   : OPTICAL THICKNESS BLACK CARBON TYPE AEROSOL
! RAEROR : REAL   : OPTICAL THICKNESS ORGANIC TYPE AEROSOL
! RAERSD : REAL   : OPTICAL THICKNESS SOIL-DUST TYPE AEROSOL
! RAERSS : REAL   : OPTICAL THICKNESS SEA-SALT TYPE AEROSOL
! RAERSU : REAL   : OPTICAL THICKNESS SULFATE-TYPE AEROSOL
! RAERV  : REAL   : VOLCANIC OPTICAL THICKNESS 
! RTAEBC : REAL   : TIME-INTERPOLATED BLACK CARBON OPTICAL THICKNESS
! RTAEOR : REAL   : TIME-INTERPOLATED ORGANIC OPTICAL THICKNESS
! RTAESD : REAL   : TIME-INTERPOLATED SOIL-DUST OPTICAL THICKNESS
! RTAESS : REAL   : TIME-INTERPOLATED SEA-SALT OPTICAL THICKNESS
! RTAESU : REAL   : TIME-INTERPOLATED SULFATE CARBON OPTICAL THICKNESS
! REPAER : REAL   : SECURITY PARAMETER FOR AEROSOLS
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

CONTAINS

SUBROUTINE SETUP_TEGEN(SELF)
  USE YOMLUN, ONLY : NULOUT
  !------------
  CLASS(TEAERC_TEGEN), INTENT(INOUT) :: SELF
  !------------
#include "suecaebc.intfb.h"
#include "suecaeor.intfb.h"
#include "suecaesd.intfb.h"
#include "suecaess.intfb.h"
#include "suecaesu.intfb.h"
  !------------

!! check whether the main storage arrays have already been initialised
  IF (SMART_TEGEN_POINTER_COPIES > 0) THEN
    !! this is used to be able to deallocate cleanly only if number reaches 0
    SMART_TEGEN_POINTER_COPIES = SMART_TEGEN_POINTER_COPIES + 1
  
    !! point derived_type pointers to main storage arrays
    SELF%RAERBC => RAERBC_STORAGE 
    SELF%RAEROR => RAEROR_STORAGE
    SELF%RAERSD => RAERSD_STORAGE
    SELF%RAERSS => RAERSS_STORAGE
    SELF%RAERSU => RAERSU_STORAGE

  ELSE
  
    IF (ANY( (/ ALLOCATED(RAERBC_STORAGE), ALLOCATED(RAEROR_STORAGE), ALLOCATED(RAERSD_STORAGE), &
 &              ALLOCATED(RAERSS_STORAGE), ALLOCATED(RAERSU_STORAGE)  /) ) ) THEN
      CALL ABOR1('Global storage arrays for TEGEN type have already been allocated!')
    ENDIF

    ALLOCATE(RAERBC_STORAGE(72,46,12))
    ALLOCATE(RAEROR_STORAGE(72,46,12))
    ALLOCATE(RAERSD_STORAGE(72,46,12))
    ALLOCATE(RAERSS_STORAGE(72,46,12))
    ALLOCATE(RAERSU_STORAGE(72,46,12))
   
    !! point derived_type pointers to main storage arrays
    SELF%RAERBC => RAERBC_STORAGE 
    SELF%RAEROR => RAEROR_STORAGE
    SELF%RAERSD => RAERSD_STORAGE
    SELF%RAERSS => RAERSS_STORAGE
    SELF%RAERSU => RAERSU_STORAGE

    CALL SUECAEBC(RAERBC_STORAGE)
    CALL SUECAEOR(RAEROR_STORAGE)
    CALL SUECAESD(RAERSD_STORAGE)
    CALL SUECAESS(RAERSS_STORAGE)
    CALL SUECAESU(RAERSU_STORAGE)

!-- security for aerosol optical thickness
    SELF%REPAER=1.E-12_JPRB
    
    !! this is the first time the storage arrays are being set up, so set to 1
    SMART_TEGEN_POINTER_COPIES = 1 !! this is used to be able to deallocate cleanly only if number reaches 0

  ENDIF

  SELF%IS_INITIALISED = .TRUE.

END SUBROUTINE SETUP_TEGEN

SUBROUTINE FINALIZE_TEGEN(SELF)
  USE YOMLUN, ONLY : NULOUT
  !------------
  TYPE(TEAERC_TEGEN), INTENT(INOUT) :: SELF
  !------------
  INTEGER(KIND=JPIM) :: I_PTR_CNT

!! if self has not been initialized, it should not count in the smart pointer references
IF (SELF%IS_INITIALISED) THEN 

  I_PTR_CNT = SMART_TEGEN_POINTER_COPIES

  !! check whether the main storage arrays are referenced by more than one derived type
  IF (I_PTR_CNT > 1) THEN
    SMART_TEGEN_POINTER_COPIES = SMART_TEGEN_POINTER_COPIES - 1 !! this is used to be able to deallocate cleanly only if number reaches 0
  
  ELSEIF (I_PTR_CNT == 1) THEN
  
    WRITE(NULOUT,*) 'Last reference to tegen storage arrays being destroyed, so deallocating main storage'
  
    DEALLOCATE(RAERBC_STORAGE)
    DEALLOCATE(RAEROR_STORAGE)
    DEALLOCATE(RAERSD_STORAGE)
    DEALLOCATE(RAERSS_STORAGE)
    DEALLOCATE(RAERSU_STORAGE)

    SMART_TEGEN_POINTER_COPIES = 0

  ELSEIF (I_PTR_CNT <= 0) THEN
  
    CALL ABOR1('Trying to deallocate tegen storage arrays that have already been deallocated')

  ENDIF

  SELF%RAERBC => NULL()
  SELF%RAEROR => NULL()
  SELF%RAERSD => NULL()
  SELF%RAERSS => NULL()
  SELF%RAERSU => NULL()

  SELF%IS_INITIALISED = .FALSE.

ENDIF

END SUBROUTINE FINALIZE_TEGEN

END MODULE YOEAERC_TEGEN

