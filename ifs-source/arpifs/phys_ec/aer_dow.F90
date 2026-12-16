! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE AER_DOW(IYYYY,IMM,IDD,IDOW)

  !**   * AER_DOW *  

  !     S Remy HYGEOS  
  !     MODIFIED BY
  !     xxx, date, comment

  !     PURPOSE
  !     -------
  !     Calculates day of week Day of Week (0-6, Sunday to Saturday)  

  !     INTERFACE
  !     ---------
  !     AER_DOW is called by compo_apply_emissions

  !     PARAMETER     DESCRIPTION                                   UNITS
  !     ---------     -----------                                   -----
  !     INPUT PARAMETERS (INTEGER):

  !     *IYYY*       Year 
  !     *IMM*        Month  
  !     *IDD*        Day  


  !     OUTPUT (INTEGER )
  !     IDOW         Day of Week (0 Sunday, 6 Saturday)


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK
IMPLICIT NONE

  ! input parameters:
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: IYYYY,IMM,IDD
INTEGER(KIND=JPIM)  ,INTENT(OUT)   :: IDOW

REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('AER_DOW',0,ZHOOK_HANDLE)

IDOW = MOD((13*(IMM+10-(IMM+10)/13*12)-1)/5+IDD+77               &
           &+5*(IYYYY+(IMM-14)/12-(IYYYY+(IMM-14)/12)/100*100)/4 &
           &+(IYYYY+(IMM-14)/12)/400-(IYYYY+(IMM-14)/12)/100*2,7)

IF (LHOOK) CALL DR_HOOK('AER_DOW',1,ZHOOK_HANDLE)
END SUBROUTINE AER_DOW
