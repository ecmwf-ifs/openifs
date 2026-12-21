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

SUBROUTINE SUEDRD(YDCAT)

! Purpose :
! -------
!    To setup the user type "TYPES_FPCAT" for the post-processing of individual CAT/MTW indices
!    and the final combinaison of indices to compute diagnostic EDR.

! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------
!    Fullpos technical & users guide.

! Author :
! ------
!    Olivier Jaron *METEO-FRANCE*

! Modifications :
! -------------
! Original : 2019-08-01
! Move print part to PRINT_EDRD

!-----------------------------------------------------------------------------

USE TYPES_FPCAT, ONLY : ALL_FPCAT_TYPES, SUCATIND
USE YOMHOOK    , ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1   , ONLY : JPRB

IMPLICIT NONE
TYPE(ALL_FPCAT_TYPES), INTENT(INOUT) :: YDCAT
LOGICAL :: LLT,LLF
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUEDRD',0,ZHOOK_HANDLE)
LLT=.TRUE.
LLF=.FALSE.

! ------------
! SETUP
! ------------
CALL SUCATIND(YDCAT%DFR, 'Def/Ri', LLF, &
    & PDELTA=(/2.35163717253_JPRB,2.23517296052_JPRB,1.00094636815_JPRB/), &
    & PRATIO=(/0.223277549752_JPRB,0.213033895181_JPRB,0.157519690395_JPRB/) , &
    & LDCOMB=(/LLT,LLF,LLF/)  )
CALL SUCATIND(YDCAT%EDR, 'EDR', LLF, &
    & PDELTA=(/-0.475573069676_JPRB,-0.305349522203_JPRB,-0.794018002766_JPRB/), &
    & PRATIO=(/0.116116504969_JPRB,0.122061332051_JPRB,0.143149857397_JPRB/) , &
    & LDCOMB=(/LLF,LLF,LLT/)  )
CALL SUCATIND(YDCAT%TKE, 'TKE', LLF, &
    & PDELTA=(/-1.03487570956_JPRB,-1.05311036477_JPRB,-1.45280290972_JPRB/), &
    & PRATIO=(/0.131655726795_JPRB,0.106064342474_JPRB,0.292271551348_JPRB/) , &
    & LDCOMB=(/LLT,LLT,LLT/)  )
CALL SUCATIND(YDCAT%INVRITW, '1/RITW', LLF, &
    & PDELTA=(/-1.60996064358_JPRB,-1.65123315647_JPRB,-1.83605932933_JPRB/), &
    & PRATIO=(/0.342009871582_JPRB,0.288248526425_JPRB,0.148823807769_JPRB/) , &
    & LDCOMB=(/LLT,LLF,LLF/)  )
CALL SUCATIND(YDCAT%VVSQ, 'SQVV', LLF, &
    & PDELTA=(/-1.33091926488_JPRB,-1.4719180236_JPRB,-1.37426201147_JPRB/), &
    & PRATIO=(/0.236510730915_JPRB,0.251288250253_JPRB,0.207641539387_JPRB/) , &
    & LDCOMB=(/LLT,LLT,LLF/)  )
CALL SUCATIND(YDCAT%WND, 'FF', LLF, &
    & PDELTA=(/-6.37740258318_JPRB,-5.33099570917_JPRB,-4.16707385062_JPRB/), &
    & PRATIO=(/1.19963148918_JPRB,1.10378909_JPRB,0.904855366681_JPRB/) , &
    & LDCOMB=(/LLF,LLF,LLT/)  )
CALL SUCATIND(YDCAT%DUT, 'Dutton', LLF, &
    & PDELTA=(/-4.25109589636_JPRB,-3.8060204266_JPRB,-2.83877204459_JPRB/), &
    & PRATIO=(/0.593663634293_JPRB,0.538202071898_JPRB,0.202734000606_JPRB/) , &
    & LDCOMB=(/LLT,LLF,LLF/)  )

CALL SUCATIND(YDCAT%EDRDC, 'EDRDC', LLT, &
    & PDELTA=(/1.43351368634_JPRB,0.955070867915_JPRB,1.39415096046_JPRB/), &
    & PRATIO=(/1.80310818439_JPRB,1.60048290663_JPRB,1.56254898122_JPRB/) , &
    & LDCOMB=(/LLF,LLF,LLF/)  )

CALL SUCATIND(YDCAT%TI1, 'CAT.TI1', LLF)

! 2D Fields
CALL SUCATIND(YDCAT%DS, 'DS', LLF)
CALL SUCATIND(YDCAT%TI1H, 'CAT.TI1.H', LLF)
CALL SUCATIND(YDCAT%TI1M, 'CAT.TI1.M', LLF)
CALL SUCATIND(YDCAT%EDRDCH, 'EDRDCH', LLF)
CALL SUCATIND(YDCAT%EDRDCM, 'EDRDCM', LLF)
CALL SUCATIND(YDCAT%EDRDCL, 'EDRDCL', LLF)

! Global key controlling conversion of individual indices into EDR unit
YDCAT%LCONVEDRALL=.TRUE.

IF (LHOOK) CALL DR_HOOK('SUEDRD',1,ZHOOK_HANDLE)


END SUBROUTINE SUEDRD
