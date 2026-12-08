!SFX_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!SFX_LIC This is part of the SURFEX software governed by the CeCILL-C licence
!SFX_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!SFX_LIC for details. version 1.
MODULE MODE_XIAS_FIELD_IS_ACTIVE

USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1 , ONLY : JPRB
!
#ifdef WXIOS
USE MODD_XIAS, ONLY : LXIAS
USE XIOS,      ONLY : XIOS_FIELD_IS_ACTIVE
#endif
!
IMPLICIT NONE
!
 CONTAINS


FUNCTION XIAS_FIELD_IS_ACTIVE(CDTAG)
LOGICAL :: XIAS_FIELD_IS_ACTIVE
!!
!!
!!     PURPOSE 
!!     --------
!!  
!!     To know if a field is requested by Xios config settings for the 
!!     current timestep . This to save on computation for some fields 
!!     (either for the init phase or every timestep)
!!     This is simply a wrap up to simlarly named XIos function
!!
!!     AUTHOR
!!     ------
!!
!!     S.Sénési, CNRM
!!
!!     MODIFICATION
!!     --------------
!!
!!     Original    04/2016
!!     02/2017 : add arg OFORRUN
!!     11/2017 : remove OFORRUN and use 2nd arg of XIOS_FIELD_IS_ACTIVE (D. St-Martin) 
!!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!   Arguments
!
CHARACTER(LEN=*), INTENT(IN)          :: CDTAG   ! Field name
!
!  Local variables
!
LOGICAL                 :: LL_AT_CURR_TSTEP
!
REAL(KIND=JPHOOK)          :: ZHOOK_HANDLE
!
IF (LHOOK) CALL DR_HOOK('MODE_XIAS_FIELD_IS_ACTIVE:XIAS_FIELD_IS_ACTIVE',0,ZHOOK_HANDLE)
!
#ifdef WXIOS
XIAS_FIELD_IS_ACTIVE=.FALSE.
!
LL_AT_CURR_TSTEP=.TRUE.
!
IF (LXIAS) THEN
!$OMP SINGLE
   XIAS_FIELD_IS_ACTIVE=XIOS_FIELD_IS_ACTIVE(CDTAG,LL_AT_CURR_TSTEP)
!$OMP END SINGLE
ENDIF
!
#endif
IF (LHOOK) CALL DR_HOOK('MODE_XIAS_FIELD_IS_ACTIVE:XIAS_FIELD_IS_ACTIVE',1,ZHOOK_HANDLE)
RETURN

!
END FUNCTION XIAS_FIELD_IS_ACTIVE 

END MODULE MODE_XIAS_FIELD_IS_ACTIVE
