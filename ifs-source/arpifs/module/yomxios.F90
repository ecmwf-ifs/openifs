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

MODULE YOMXIOS

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Variables related to Xios I/O system handling

!     LXIOS               : Does Arpege/IFS use Xios for its own outputs
!
!     original : S.Sénési - 04/2019
!
!     ------------------------------------------------------------------

LOGICAL         :: LXIOS

END MODULE YOMXIOS
