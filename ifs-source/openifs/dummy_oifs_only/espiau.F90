! (C) Copyright 2011- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE ESPIAU(YDMP,YGFL,YDSP)
USE YOMMP , ONLY : TMP
USE YOM_YGFL , ONLY : TYPE_GFLD
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
TYPE(TMP) , INTENT(IN) :: YDMP
TYPE(TYPE_GFLD),INTENT(INOUT):: YGFL
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
call abor1("ESPIAU should never be called with this build configuration - EXITING")
END SUBROUTINE ESPIAU
