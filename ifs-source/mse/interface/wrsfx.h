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

INTERFACE
SUBROUTINE WRSFX(YDRIP,YDGEOMETRY,YDFACTX,CDFIC,CDCONF)
USE PARKIND1, ONLY : JPRB
USE FACTX_MOD, ONLY : FACTX, FREEFACTX, FAON, FAOFF, OPENWRFACTX
USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
TYPE (FACTX), INTENT (INOUT) :: YDFACTX
TYPE (TRIP),    INTENT (INOUT) :: YDRIP
CHARACTER(LEN=*),INTENT(IN)     :: CDFIC
CHARACTER(LEN=*),INTENT (IN)    :: CDCONF
END SUBROUTINE WRSFX
END INTERFACE
