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

SUBROUTINE CPG_DIA_FLU_XIOS (YDCPG_OPTS,YDMF_PHYS_OUT)

!****-------------------------------------------------------------------
!**** *CPG_DIA_FLU_XIOS* - I/O  processing from CPG_DIA_FLU
!****-------------------------------------------------------------------
!     Purpose.   Process outputs using the XIOS server
!     --------   

USE YOMHOOK                 , ONLY : DR_HOOK, LHOOK, JPHOOK

USE CPG_OPTS_TYPE_MOD       , ONLY : CPG_OPTS_TYPE
USE MF_PHYS_TYPE_MOD        , ONLY : MF_PHYS_OUT_TYPE
USE YOMXIOS                 , ONLY : LXIOS

IMPLICIT NONE

TYPE(CPG_OPTS_TYPE)     ,INTENT(IN)     :: YDCPG_OPTS
TYPE(MF_PHYS_OUT_TYPE)  ,INTENT(IN)     :: YDMF_PHYS_OUT

#include "xsend.intfb.h"

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CPG_DIA_FLU_XIOS', 0, ZHOOK_HANDLE)

!     ------------------------------------------------------------------

! Output some diagnostics with XIAS
IF (LXIOS) THEN
   !
   !   All sky radiation
   !
   CALL XSEND('rst',YDMF_PHYS_OUT%FRSO(:,0,1))
   CALL XSEND('rlut',-1.*YDMF_PHYS_OUT%FRTH(:,0,1))
   CALL XSEND('rsdt',YDMF_PHYS_OUT%FRSOPT(:))
   CALL XSEND('rss' ,YDMF_PHYS_OUT%FRSO(:,YDCPG_OPTS%KFLEVG,1))
   CALL XSEND('rsds' ,YDMF_PHYS_OUT%FRSODS(:))
   CALL XSEND('rls' ,YDMF_PHYS_OUT%FRTH(:,YDCPG_OPTS%KFLEVG,1))
   CALL XSEND('rlds' ,YDMF_PHYS_OUT%FRTHDS(:))

   !
   !   Clear sky radiation
   !
   CALL XSEND('rstcs ',YDMF_PHYS_OUT%FRSOC(:,0))
   CALL XSEND('rsscs' ,YDMF_PHYS_OUT%FRSOC(:,1))
   CALL XSEND('rlutcs',-1.*YDMF_PHYS_OUT%FRTHC(:,0))
   CALL XSEND('rlscs' ,YDMF_PHYS_OUT%FRTHC(:,1))
   !
   !  Cloud cover
   !
   !CALL XSEND('clt' ,YDMF_PHYS_OUT%CLCT(:))
   CALL XSEND('clth',YDMF_PHYS_OUT%CLCH(:))
   CALL XSEND('cltm',YDMF_PHYS_OUT%CLCM(:))
   CALL XSEND('cltl',YDMF_PHYS_OUT%CLCL(:))
   CALL XSEND('cltc',YDMF_PHYS_OUT%CLCC(:))
   !
ENDIF

IF (LHOOK) CALL DR_HOOK('CPG_DIA_FLU_XIOS', 1, ZHOOK_HANDLE)

END SUBROUTINE CPG_DIA_FLU_XIOS



