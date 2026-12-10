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

MODULE YOAIOP

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

!     --------------------------------------------------------------------
!*    *YOAIOP* - reading aerosol inherent optical properties from file
!     L. Rontu 15 July 2018
!     --------------------------------------------------------------------

TYPE TAIOP

INTEGER(KIND=JPIM) :: NAEROMR, NWAVSW, NWAVLW, NRELHU

REAL(KIND=JPRB), ALLOCATABLE :: RSWAME(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWAME(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWAAS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWAAS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWASS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWASS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWWL(:), RLWWL(:), RSUNFR(:), RRH(:), RLWWEI(:)

END TYPE TAIOP

!     --------------------------------------------------------------------

END MODULE YOAIOP
