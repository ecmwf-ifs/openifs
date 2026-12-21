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

MODULE YOMDWET

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

TYPE TDWET
!*
!     ------------------------------------------------------------------
!     COEFFICIENTS FOR PARAMETERIZATION OF WET SNOW AND ICE ACCRETION 
!    
REAL(KIND=JPRB) :: WBETA
REAL(KIND=JPRB) :: WRHOA
REAL(KIND=JPRB) :: WRHOB
REAL(KIND=JPRB) :: WDIAMWIRE 
REAL(KIND=JPRB) :: HWET
REAL(KIND=JPRB) :: WURA
REAL(KIND=JPRB) :: WURB
REAL(KIND=JPRB) :: WFALLSN
REAL(KIND=JPRB) :: WTTA
REAL(KIND=JPRB) :: WTWB
REAL(KIND=JPRB) :: WTWA
REAL(KIND=JPRB) :: WTWDRYB
REAL(KIND=JPRB) :: WUUDRY
REAL(KIND=JPRB) :: WFALLICE
REAL(KIND=JPRB) :: WTWAICE
REAL(KIND=JPRB) :: WTWBICE
REAL(KIND=JPRB) :: WBETAICE

END TYPE TDWET

!     ------------------------------------------------------------------
END MODULE YOMDWET
