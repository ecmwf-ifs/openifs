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

SUBROUTINE CPCLS_ASSIM(YDMODEL,YDCPG_OPTS, YDCPG_BNDS, &
 & YDMF_PHYS_SURF, YDMF_PHYS_OUT, &
 & PXUCLS, PXVCLS, PXNUCLS, PXNVCLS )

!**** *CPCLS_ASSIM* - INTERFACE FOR CLS FIELDS

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL FLUXES IN CLS ARRAYS

!**   Interface.
!     ----------
!        *CALL* *CPCLS_ASSIM*

!        Explicit arguments :
!        --------------------

!       NPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KST to KND             - NB OF POINTS                         (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS             (INPUT)

!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      F. Taillefer
!      Original : 06/2016  from cpxfu

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE CPG_OPTS_TYPE_MOD, ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE
USE MF_PHYS_TYPE_MOD   , ONLY : MF_PHYS_OUT_TYPE
USE MF_PHYS_SURFACE_TYPE_MOD,ONLY : MF_PHYS_SURF_TYPE
USE TYPE_MODEL         , ONLY : MODEL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)       ,INTENT(IN) :: YDMODEL
TYPE(CPG_OPTS_TYPE),INTENT(IN)   :: YDCPG_OPTS
TYPE(CPG_BNDS_TYPE),INTENT(IN)   :: YDCPG_BNDS
TYPE(MF_PHYS_SURF_TYPE),INTENT(IN) :: YDMF_PHYS_SURF
TYPE(MF_PHYS_OUT_TYPE),INTENT(IN):: YDMF_PHYS_OUT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXUCLS(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXVCLS(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXNUCLS(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXNVCLS(YDCPG_OPTS%KLON) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLS_ASSIM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

DO JROF = YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
  YDMF_PHYS_SURF%GSP_CL%PUCLS_T1(JROF)=PXUCLS(JROF)
  YDMF_PHYS_SURF%GSP_CL%PVCLS_T1(JROF)=PXVCLS(JROF)
  YDMF_PHYS_SURF%GSP_CL%PNUCLS_T1(JROF)=PXNUCLS(JROF)
  YDMF_PHYS_SURF%GSP_CL%PNVCLS_T1(JROF)=PXNVCLS(JROF)
  YDMF_PHYS_SURF%GSP_CL%PTCLS_T1(JROF)=YDMF_PHYS_OUT%TCLS(JROF)
  YDMF_PHYS_SURF%GSP_CL%PHUCLS_T1(JROF)=MAX(0.0_JPRB,MIN(1.0_JPRB,YDMF_PHYS_OUT%RHCLS(JROF)))
  IF (YDMODEL%YRML_PHY_G%YRDPHY%LDIRSICMOD) THEN
    YDMF_PHYS_OUT%SIC(JROF)=MAX(0.0_JPRB,MIN(1.0_JPRB,YDMF_PHYS_OUT%SIC(JROF)))
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLS_ASSIM',1,ZHOOK_HANDLE)

END SUBROUTINE CPCLS_ASSIM
