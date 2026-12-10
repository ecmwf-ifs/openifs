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

SUBROUTINE SPCSIDG_PART0NEW (YDGEOMETRY, YDDYN, YDRIP, KSTA, KEND, PSDIV,&
     & PSPDIVG,KM,KOFF,PLAPDI,PLAPIN)

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDYN       , ONLY : TDYN
USE YOMRIP       , ONLY : TRIP
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMMP0       , ONLY : MYSETV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KM
REAL(KIND=JPRB),   INTENT(INOUT) :: PSDIV  (KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),   INTENT(IN)    :: PSPDIVG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
REAL(KIND=JPRB),   INTENT(IN)    :: PLAPDI(:)
REAL(KIND=JPRB),   INTENT(IN)    :: PLAPIN(:)


INTEGER(KIND=JPIM) :: JSP, JLEV
REAL (KIND=JPRB) :: ZBDT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCSIDG_PART0NEW',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,RBTS2=>YDDYN%RBTS2, TDT=>YDRIP%TDT)

!             Inversion of two tridiagonal systems (Helmholtz equation)
!                --> (SIMI*DIVprim(t+dt)).

!             Reorganisation of divergence

ZBDT=RBTS2*TDT

IF (KM > 0) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      PSDIV(JSP,JLEV)=PLAPIN(KOFF+JSP)*PSPDIVG(JSP,JLEV)-ZBDT*PSDIV(JSP,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      PSDIV(JSP,JLEV)=PSPDIVG(JSP,JLEV)-ZBDT*PLAPDI(KOFF+JSP)*PSDIV(JSP,JLEV)  
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('SPCSIDG_PART0NEW',1,ZHOOK_HANDLE)
END SUBROUTINE SPCSIDG_PART0NEW

