! (C) Copyright 2009- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE BASCOE_TROPOLOSS(YGFL,PY0,PY,PDT)

!**   DESCRIPTION 
!     ----------
!
!   Part of BASCOE/TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!   Simple solver based on Euler Backward for trace gases defined in stratospheric chemistry
!   but not active in tropospheric chemistry
!--------------------------------------------------------------------------
!
!
!
!**   INTERFACE.
!     ----------
!          *bascoe_tropoloss* IS CALLED FROM *CHEM_bascoetm5*.

! INPUTS:
! -------
! PDT   :  Time step in seconds 
! PY0(NCHEM)        : initial volume ratios OF TRACERS           (mol/mol)
!
!
! OUTPUTS:
! -------
! PY (NCHEM)        : final   volume ratios OF TRACERS           (mol/mol)
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!
!     MODIFICATIONS.
!     --------------
!      V. Huijnen : 2024-08-26 



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE BASCOETM5_TRACERS, ONLY :  ICH3, ICH3O, IHCO, IO, IO1D, IN, IBR, ICL, IH, &
    &  IOCLO, ICL2, ICLO


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TYPE_GFLD),INTENT(IN)    :: YGFL
REAL(KIND=JPRB),INTENT(IN)    :: PDT
REAL(KIND=JPRB),INTENT(IN)    :: PY0(YGFL%NCHEM)   ! initial concentrations
REAL(KIND=JPRB),INTENT(INOUT) :: PY(YGFL%NCHEM)    ! final concentrations

! * LOCAL 
REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

! Rate for radon: ~ 1 day
REAL(KIND=JPRB), PARAMETER ::  ZRR_DAY=1.157E-5_JPRB 
! Rate for ~ 10 day 
REAL(KIND=JPRB), PARAMETER ::  ZRR_TENDAY=1.157E-6_JPRB 
REAL(KIND=JPRB)            :: ZTSCALI

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOLOSS',0,ZHOOK_HANDLE )

     !* Computation of denomenator, only once:
     ZTSCALI =  1._JPRB/(1._JPRB+ZRR_DAY*PDT)
     PY(ICH3)=PY0(ICH3)*ZTSCALI
     PY(ICH3O)=PY0(ICH3O)*ZTSCALI
     PY(IHCO)=PY0(IHCO)*ZTSCALI
     PY(IO)=PY0(IO)*ZTSCALI
     PY(IO1D)=PY0(IO1D)*ZTSCALI
     PY(IN)=PY0(IN)*ZTSCALI
     PY(IBR)=PY0(IBR)*ZTSCALI
     PY(ICL)=PY0(ICL)*ZTSCALI
     PY(IH)=PY0(IH)*ZTSCALI

     ZTSCALI =  1._JPRB/(1._JPRB+ZRR_TENDAY*PDT)
     PY(IOCLO)=PY0(IOCLO)*ZTSCALI
     PY(ICL2)=PY0(ICL2)*ZTSCALI
     PY(ICLO)=PY0(ICLO)*ZTSCALI
    
     
IF (LHOOK) CALL DR_HOOK('BASCOE_TROPOLOSS',1,ZHOOK_HANDLE )
END SUBROUTINE BASCOE_TROPOLOSS
