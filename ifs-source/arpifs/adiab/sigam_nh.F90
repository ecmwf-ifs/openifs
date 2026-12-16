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

SUBROUTINE SIGAM_NH(YDCST,YDGEOMETRY,YDDYN,KLEV,KLON,PDH,PPD,KNLON,KFLEVG,LDSIPRA)

!**** *SIGAM_NH* - Solve non-hydrostatic operator in semi-implicit

!     Purpose.
!     --------
!           Operator gamma to compute p.

!**   Interface.
!     ----------
!        *CALL* *SIGAM_NH(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PDH   : DIVERGENCE          (output)
!        PPD   : PRESSURE DEPARTURE  (input)
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED
!        KFLEVG: NUMBER OF ELEMENTS IN A VERTICAL COLUMN

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Fabrice Voitus
!      Original : 13-07-21

!     Modifications.
!     --------------
!      Modified :
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST       , ONLY : TCST
USE YOMDYN       , ONLY : TDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)        ,INTENT(IN)    :: YDCST
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
LOGICAL           ,INTENT(IN)    :: LDSIPRA
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDH(1+(KFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPD(1+(KFLEVG-1)*KLEV+(KNLON-1)*KLON)  

!     ------------------------------------------------------------------

CHARACTER(LEN=4) :: CLOPER
REAL(KIND=JPRB) :: ZSPHI(KNLON,0:KFLEVG+1)
REAL(KIND=JPRB) :: ZOUT(KNLON,0:KFLEVG)
REAL(KIND=JPRB) :: ZSPHIX(0:KFLEVG,KNLON)
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZDETAH
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIGAM_NH',0,ZHOOK_HANDLE)
ASSOCIATE(YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA,YDVFE=>YDGEOMETRY%YRVERT_GEOM%YRVFE,YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER)
ASSOCIATE(SIALPH=>YDDYN%SIALPH, SILNPR=>YDDYN%SILNPR, SIALPH_NH=>YDDYN%SIALPH_NH, SILNPR_NH=>YDDYN%SILNPR_NH)
!     ------------------------------------------------------------------

!*       1.    SUM GEOPOTENTIAL, COMPUTES P AND PUT IT IN PD.
!              ----------------------------------------------


CLOPER='IBOT'
IF (YDCVER%LVFE_COMPATIBLE) CLOPER='INTG'

IF (LDSIPRA) THEN  
  IF(YDCVER%LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,KFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSPHI(JLON,JLEV)=-YDCST%RD*PPD(IDT)*(SILNPR_NH(JLEV) &
         & +YDCST%RKAPPA*(SILNPR(JLEV)-SILNPR_NH(JLEV)))*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

    ZSPHI(1:KNLON,0)=0.0_JPRB
    ZSPHI(1:KNLON,KFLEVG+1)=0.0_JPRB
    CALL VERDISINT(YDVFE,YDCVER,CLOPER,'11',KNLON,1,KNLON,KFLEVG,ZSPHI,ZOUT,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,KFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PDH(IDT)=ZOUT(JLON,JLEV-1) 
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

  ELSE

#ifndef __NEC__
!$OMP PARALLEL PRIVATE(JLON,JLEV,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      ZSPHIX(KFLEVG,JLON)=0.0_JPRB
      DO JLEV=KFLEVG,1,-1
#else
!NEC_PL: move initialization out of OMP loop  
    DO JLON=1,KNLON
      ZSPHIX(KFLEVG,JLON)=0.0_JPRB
    ENDDO
! Warning : loop interchange to eliminate dependency on ZSPHIX is not compatible
! with open-mp parallelization of the outer loop. REK.
    DO JLEV=KFLEVG,1,-1
      DO JLON=1,KNLON
#endif
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSPHIX(JLEV-1,JLON)=ZSPHIX(JLEV,JLON)+ &
         & YDCST%RD*PPD(IDT)*(SILNPR_NH(JLEV)+ &
         & YDCST%RKAPPA*(SILNPR(JLEV)-SILNPR_NH(JLEV)))
        PDH(IDT)=ZSPHIX(JLEV,JLON)+ &
         & YDCST%RD*PPD(IDT)*(SIALPH_NH(JLEV)+ &
         & YDCST%RKAPPA*(SIALPH(JLEV)-SIALPH_NH(JLEV)))
      ENDDO
    ENDDO
#ifndef __NEC__
!$OMP END DO
!$OMP END PARALLEL
#endif
  ENDIF

ELSE

  IF(YDCVER%LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLON,JLEV,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,KFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSPHI(JLON,JLEV)=-YDCST%RD*PPD(IDT)*SILNPR_NH(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

    ZSPHI(1:KNLON,0)=0.0_JPRB
    ZSPHI(1:KNLON,KFLEVG+1)=0.0_JPRB
    CALL VERDISINT(YDVFE,YDCVER,CLOPER,'11',KNLON,1,KNLON,KFLEVG,ZSPHI,ZOUT,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)

!$OMP PARALLEL PRIVATE(JLON,JLEV,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,KFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PDH(IDT)=ZOUT(JLON,JLEV-1)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

  ELSE

#ifndef __NEC__
!$OMP PARALLEL PRIVATE(JLON,JLEV,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      ZSPHIX(KFLEVG,JLON)=0.0_JPRB
      DO JLEV=KFLEVG,1,-1
#else
!NEC_PL: move initialization out of OMP loop  
    DO JLON=1,KNLON
      ZSPHIX(KFLEVG,JLON)=0.0_JPRB
    ENDDO
! Warning : loop interchange to eliminate dependency on ZSPHIX is not compatible
! with open-mp parallelization of the outer loop. REK.
    DO JLEV=KFLEVG,1,-1
      DO JLON=1,KNLON
#endif
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSPHIX(JLEV-1,JLON)=ZSPHIX(JLEV,JLON)+YDCST%RD*PPD(IDT)*SILNPR_NH(JLEV)
        PDH(IDT)=ZSPHIX(JLEV,JLON)+YDCST%RD*PPD(IDT)*SIALPH_NH(JLEV)
      ENDDO
    ENDDO
#ifndef __NEC__
!$OMP END DO
!$OMP END PARALLEL
#endif

  ENDIF

ENDIF
!      -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SIGAM_NH',1,ZHOOK_HANDLE)
END SUBROUTINE SIGAM_NH
