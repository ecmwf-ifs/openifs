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

SUBROUTINE LAVABO_EXPL_LPHY (YDGEOMETRY, KST, KPROF, YDCPG_SL1)

USE PARKIND1         , ONLY : JPIM, JPRB
USE GEOMETRY_MOD     , ONLY : GEOMETRY
USE YOMHOOK          , ONLY : LHOOK, JPHOOK, DR_HOOK
USE CPG_SL1_TYPE_MOD , ONLY : CPG_SL1B_TYPE

IMPLICIT NONE

TYPE(GEOMETRY)     ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KST
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KPROF
TYPE(CPG_SL1B_TYPE),INTENT(INOUT) :: YDCPG_SL1

INTEGER (KIND=JPIM) :: JGFL
INTEGER (KIND=JPIM) :: JLEV0, JLEV1

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('LAVABO_EXPL_LPHY',0,ZHOOK_HANDLE)

JLEV0 = 0
JLEV1 = YDGEOMETRY%YRDIMV%NFLEVG+1

DO JGFL = 1, SIZE (YDCPG_SL1%GFL)
  IF (YDCPG_SL1%GFL (JGFL)%YCOMP%LPHY) THEN
    YDCPG_SL1%GFL (JGFL)%P_P (KST:KPROF,JLEV0)=0.0_JPRB
    YDCPG_SL1%GFL (JGFL)%P_P (KST:KPROF,JLEV1)=0.0_JPRB
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('LAVABO_EXPL_LPHY',1,ZHOOK_HANDLE)

END SUBROUTINE LAVABO_EXPL_LPHY
