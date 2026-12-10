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

SUBROUTINE PRINT_EDRD(YDFPEDRD)

! Purpose :
! -------
!    Print user setup of  type "TYPES_FPCAT" for the post-processing of individual CAT/MTW indices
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
! 05-April-2022 from SUEDRD

!-----------------------------------------------------------------------------

USE TYPES_FPCAT, ONLY : ALL_FPCAT_TYPES, PRINT_CONFIG_EDRD
USE YOMHOOK    , ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1   , ONLY : JPRB
USE YOMLUN     , ONLY : NULOUT
USE YOMMP0     , ONLY : NPRINTLEV

IMPLICIT NONE
TYPE(ALL_FPCAT_TYPES), INTENT(IN) :: YDFPEDRD
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PRINT_EDRD',0,ZHOOK_HANDLE)
IF (NPRINTLEV>0)  THEN
  ! -------
  ! PRINT CONFIG
  ! --------

  WRITE(NULOUT,FMT='(''ALL_FPCAT_TYPES STRUCTURE: LCONVEDRALL='', L2,1X,''PRESH='',F9.0, &
    & ''PRESM='',F9.0, ''PRESL='',F9.0,'' PDELTA='', F9.0, ''LPSMORI='', L2,1X, ''LPVMEAN='', L2, &
    & 1X, ''LPFINDIF='', L2,1X, '' PPTHLDBVF='', F9.0, '' PPTHLDR='', F9.0 , '' PHLLX='', F9.0)') &
    & YDFPEDRD%LCONVEDRALL, YDFPEDRD%PPRESH, YDFPEDRD%PPRESM, YDFPEDRD%PPRESL, YDFPEDRD%PPDELTA, YDFPEDRD%LPSMORI, YDFPEDRD%LPVMEAN, &
    & YDFPEDRD%LPFINDIF, YDFPEDRD%PPTHLDBVF, YDFPEDRD%PPTHLDRI, YDFPEDRD%PHLLX
  WRITE(NULOUT, FMT ='(1X,''CAT and MTW combinaison configuration for EDRD computation'')')
  WRITE(NULOUT, FMT ='(''CAT_NAME : '',''TFP_NAME'',9X,''|'',5X,''DELTA for conv.'',9X,''|'',4X,''RATIO for conv.'',&
    & 10X, ''| LCOMB'','' | LEDR'')')
  WRITE(NULOUT, FMT ='(28X,2(''|'',3X,''HIGH'',6X,''MED'',6X, ''LOW '',3X),''|'','' H M L '',''|'')')
  ! 3D diagnostics
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%BR1     ,'BR1         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%BR1R    ,'BR1R        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%BR2     ,'BR2         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DUT     ,'DUT         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%LAZ     ,'LAZ         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TI1     ,'TI1         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TI2     ,'TI2         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%CP      ,'CP          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%RI      ,'RI          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%INVRI   ,'INVRI       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%INVRIM  ,'INVRIM      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%HS      ,'HS          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%HSR     ,'HSR         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDL     ,'EDL         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%LRT     ,'LRT         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DF      ,'DF          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DFR     ,'DFR         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%INVRITW ,'INVRITW     ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DVR     ,'DVR         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%AGI     ,'AGI         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%F2D     ,'F2D         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%F2DR    ,'F2DR        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%NG1     ,'NG1         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%NG2     ,'NG2         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%NG1R    ,'NG1R        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%NG2R    ,'NG2R        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TKER    ,'TKER        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TG      ,'TG          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TGR     ,'TGR         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%IAW     ,'IAW         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%IAWR    ,'IAWR        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%SV      ,'SV          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%BV      ,'BV          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%BVM     ,'BVM         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%III     ,'III         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%VORSQ   ,'VORSQ       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%VORSQR  ,'VORSQR      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%VVSQRI  ,'VVSQRI      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%VVSQ    ,'VVSQ        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%WND     ,'WND         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDR     ,'EDR         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TKE     ,'TKE         ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%VVSQMW  ,'VVSQMW      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%F2DMW   ,'F2DMW       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%WNDMW   ,'WNDMW       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DVRMW   ,'DVRMW       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%NG1MW   ,'NG1MW       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%IAWMW   ,'IAWMW       ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DFMW    ,'DFMW        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDRDC   ,'EDRDC       ')
  ! 2D diagnostics
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%DS      ,'DS          ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TI1H    ,'TI1H        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TI1H    ,'TI1H        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%TI1M    ,'TI1M        ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDRDCH  ,'EDRDCH      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDRDCM  ,'EDRDCM      ')
  CALL PRINT_CONFIG_EDRD(YDFPEDRD%EDRDCL  ,'EDRDCL      ')
ENDIF
IF (LHOOK) CALL DR_HOOK('PRINT_EDRD',1,ZHOOK_HANDLE)


END SUBROUTINE PRINT_EDRD
