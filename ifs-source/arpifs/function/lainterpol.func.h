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


REAL(KIND=JPRB) :: X_FMINMAXJ, Y_FMINMAXJ, FMAXJ, FMINJ
#ifdef RS6K
FMAXJ(X_FMINMAXJ,Y_FMINMAXJ)=FSEL(X_FMINMAXJ-Y_FMINMAXJ,X_FMINMAXJ,Y_FMINMAXJ)
FMINJ(X_FMINMAXJ,Y_FMINMAXJ)=FSEL(X_FMINMAXJ-Y_FMINMAXJ,Y_FMINMAXJ,X_FMINMAXJ)
#else
FMAXJ(X_FMINMAXJ,Y_FMINMAXJ)=MAX(X_FMINMAXJ,Y_FMINMAXJ)
FMINJ(X_FMINMAXJ,Y_FMINMAXJ)=MIN(X_FMINMAXJ,Y_FMINMAXJ)
#endif

