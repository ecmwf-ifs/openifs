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

REAL(KIND=JPRB) :: PD
REAL(KIND=JPRB) :: FSLO1
REAL(KIND=JPRB) :: FSLO2
REAL(KIND=JPRB) :: FSLO3
REAL(KIND=JPRB) :: FSLO4

REAL(KIND=JPRB),PARAMETER :: Z10_R=1.0_JPRB/10._JPRB

FSLO1(PD)=(4._JPRB-3._JPRB*PD)*Z10_R
FSLO2(PD)=(3._JPRB-PD)*Z10_R
FSLO3(PD)=(2.0_JPRB+PD)*Z10_R
FSLO4(PD)=(1.0_JPRB+3._JPRB*PD)*Z10_R

