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

SUBROUTINE CPG_END_SPR (YDVARS, YDDYNA, YDCPG_BNDS, YDCPG_OPTS)

!**** *CPG_END_SPR*

!     Author.
!     -------
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 28-11-2022

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : DR_HOOK, LHOOK, JPHOOK

USE FIELD_VARIABLES_MOD, ONLY : FIELD_VARIABLES
USE CPG_OPTS_TYPE_MOD, ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE
USE YOMDYNA, ONLY : TDYNA


IMPLICIT NONE

TYPE(FIELD_VARIABLES)  ,INTENT(INOUT) :: YDVARS
TYPE(TDYNA),            INTENT(IN)    :: YDDYNA
TYPE(CPG_BNDS_TYPE),    INTENT(IN)    :: YDCPG_BNDS
TYPE(CPG_OPTS_TYPE),    INTENT(IN)    :: YDCPG_OPTS

REAL (KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CPG_END_SPR',0,ZHOOK_HANDLE)

!*    4.    SURFACE PRESSURE AND ITS DERIVATIVES.
!           -------------------------------------

IF (YDDYNA%LTWOTL) THEN
  YDVARS%SP%T9  (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA) = YDVARS%SP%T0 (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA)
  YDVARS%SP%DL9 (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA) = YDVARS%SP%DL (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA)
  YDVARS%SP%DM9 (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA) = YDVARS%SP%DM (YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA)
ENDIF

IF (LHOOK) CALL DR_HOOK('CPG_END_SPR',1,ZHOOK_HANDLE)

END SUBROUTINE CPG_END_SPR
