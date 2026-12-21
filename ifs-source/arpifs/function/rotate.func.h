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

! 2D wind rotation functions

! Input:
!  X: initial value to add to the (output) rotated value
!  U/V: classical 2D wind components (may it be related to geographical or computational
!   sphere
!  P/Q: 1st and 2nd components of the "p/q" rotation matrix

! frotu/v: u and v rotation function (ie giving components of "p/q * u/v")
! funrotu/v: u and v back rotation function (ie giving components of ["p/q * u/v"]^-1)
! frotuadd/vadd: u and v rotation function with addition to an initial value
! funrotuadd/vadd: u and v back rotation function with addition to an initial value

! "add" versions only exist for reproducibility reasons
!  indeed: (un)rotuadd/vadd = X+(un)rotu/v

REAL(KIND=JPRB) :: X,U,V,P,Q
REAL(KIND=JPRB) :: FROTU,FROTV,FUNROTU,FUNROTV,FROTUADD,FROTVADD,FUNROTUADD,FUNROTVADD

FROTU(U,V,P,Q) = U*P-V*Q
FROTV(U,V,P,Q) = U*Q+V*P
FUNROTU(U,V,P,Q) = U*P+V*Q
FUNROTV(U,V,P,Q) = V*P-U*Q
FROTUADD(X,U,V,P,Q) = X+U*P-V*Q
FROTVADD(X,U,V,P,Q) = X+U*Q+V*P
FUNROTUADD(X,U,V,P,Q) = X+U*P+V*Q
FUNROTVADD(X,U,V,P,Q) = X-U*Q+V*P
