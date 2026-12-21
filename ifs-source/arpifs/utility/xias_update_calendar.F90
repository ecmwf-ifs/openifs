!SFX_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!SFX_LIC This is part of the SURFEX software governed by the CeCILL-C licence
!SFX_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!SFX_LIC for details. version 1.
SUBROUTINE XIAS_UPDATE_CALENDAR(KSTEP)
!!
!!
!!     PURPOSE
!!     --------
!!
!!     Wrap XIOS_UPDATE_CALENDAR while updating MODD_XIAS::NTIMESTEP, which
!!     is used by xias_send_block     
!!
!!     Accounts for a shift of 1 between host model (e.g. Arpege) and Xios timestep 
!!     indices
!!
!!
!!     IMPLICIT ARGUMENTS :
!!     -------------------- 
!!
!!
!!     EXTERNAL
!!     --------
!!
!!     XIOS LIBRARY
!!
!!
!!     REFERENCE
!!     ---------
!!
!!     XIOS Reference guide - Yann Meurdesoif - 10/10/2014 - 
!!     svn co -r 515 http://forge.ipsl.jussieu.fr/ioserver/svn/XIOS/branchs/xios-1.0 <dir> ; cd <dir>/doc ; ....
!!
!!     AUTHOR
!!     ------
!!
!!     S.Sénési, CNRM
!!
!!     MODIFICATION
!!     --------------
!!
!!     Original    04/2019  
!!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPIM, JPRB

#ifdef WXIOS
USE MODD_XIAS, ONLY : LXIAS, NTIMESTEP

USE XIOS, ONLY : XIOS_UPDATE_CALENDAR
#endif

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTEP

!-----------------------------------------------------------------------

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('UPDATE_CALENDAR',0,ZHOOK_HANDLE)

#ifdef WXIOS
IF (LXIAS) THEN
!$OMP SINGLE
  NTIMESTEP=KSTEP+1
  CALL XIOS_UPDATE_CALENDAR(NTIMESTEP)
!$OMP END SINGLE
ENDIF
#endif

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('UPDATE_CALENDAR',1,ZHOOK_HANDLE)
END SUBROUTINE XIAS_UPDATE_CALENDAR
