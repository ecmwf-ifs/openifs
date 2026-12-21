! (C) Copyright 2011- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE ECHGIAU(YDGEOMETRY,YDGFL,YDEPHLI,YDML_GCONF,YDML_LBC,YDDYN,YDDYNA,YDSP)
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOEPHLI , ONLY : TEPHLI
USE YOMDYN , ONLY : TDYN
USE YOMDYNA , ONLY : TDYNA
USE YEMLBC_MODEL , ONLY : TELBC_MODEL
USE YOMGFL , ONLY : TGFL
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD
TYPE(GEOMETRY) , INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TDYN) , INTENT(INOUT) :: YDDYN
TYPE(TDYNA) , INTENT(INOUT) :: YDDYNA
TYPE(TEPHLI) , INTENT(INOUT) :: YDEPHLI
TYPE(MODEL_GENERAL_CONF_TYPE), INTENT(INOUT) :: YDML_GCONF
TYPE(TELBC_MODEL) , INTENT(IN) :: YDML_LBC
TYPE(SPECTRAL_FIELD) , INTENT(INOUT) :: YDSP
call abor1("ECHGIAU should never be called with this build configuration - EXITING")
END SUBROUTINE ECHGIAU
