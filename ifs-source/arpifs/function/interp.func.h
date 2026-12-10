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

! interpolation functions used in SL code

! fdweight: linear interpolation between 2 points, Lagrange or Newton's form
! fcweight: cubic interpolation between 4 points, reduced Lagrange form
! fcliplow/high: value-limiting function using the 2 inner-most interpolating values
!  also known as "QM" option (or Quasi-Monotonous 1D limiter)
! fcliphigh4/low4:value-limiting function using 4 interpolating values (aligned in 1D
!  or 2+2 in 2D)
! fcliphigh8/low8:value-limiting function using 8 interpolating values (inner-most cube)
!  also known as "3D QM" option (Quasi-Monotonous 3D limiter)
!  fcliphigh8/low8 = cliphigh4/low4 used twice

! Input:
!  X0/X1/X2/X3: 2 (X1/X2) or 4 (X0/X1/X2/X3) ordered interpolating values
!  X1/X2 (clip functions)
!  PD: weight for linear interpolation
!  PC1/PC2/PC3: weights for reduced cubic Lagrange interpolation

REAL(KIND=JPRB) :: X,PD,PC1,PC2,PC3,X0,X1,X2,X3
REAL(KIND=JPRB) :: FDWEIGHT,FCWEIGHT,FCLIPHIGH,FCLIPLOW!,FCLIPHIGH4,FCLIPLOW4

FDWEIGHT(PD,X1,X2) = X1+PD*(X2-X1)
FCWEIGHT(PC1,PC2,PC3,X0,X1,X2,X3) = X0+PC1*(X1-X0)+PC2*(X2-X0)+PC3*(X3-X0)
FCLIPHIGH(X,X1,X2) = MIN(MAX(X1,X2),X)
FCLIPLOW(X,X1,X2) = MAX(MIN(X1,X2),X)
!FCLIPHIGH4(X,X0,X1,X2,X3) = MIN(MAX(X0,X1,X2,X3),X)
!FCLIPLOW4(X,X0,X1,X2,X3) = MAX(MIN(X0,X1,X2,X3),X)
