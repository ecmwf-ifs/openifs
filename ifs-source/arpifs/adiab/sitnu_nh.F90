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

SUBROUTINE SITNU_NH(YDCST,YDGEOMETRY,YDDYN,KLEV,KLON,PD,PT,KNLON,LDSIPRA)

!**** *SITNU_NH*   - Temperature equation for NH semi-implicit.

!     Purpose.
!     --------
!           Evaluate operators (Tau_nh - Tau_hyd) in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNU_NH(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE
!        PT    : TEMPERATURE
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Fabrice Voitus  *Météo-France*
!      Original : 15 May 2021

!     Modifications.
!     --------------
!     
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)
LOGICAL           ,INTENT(IN)    :: LDSIPRA  

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSDIV_NH(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZOUT(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZOUT_NH(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSDIVX(0:YDGEOMETRY%YRDIMV%NFLEVG,KNLON)
REAL(KIND=JPRB) :: ZSDIVX_NH(0:YDGEOMETRY%YRDIMV%NFLEVG,KNLON)

INTEGER(KIND=JPIM) :: IDT, JLEV, JLON

REAL(KIND=JPRB)  :: ZREC,ZREC_NH
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SITNU_NH',0,ZHOOK_HANDLE)
ASSOCIATE( YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA,YDVFE=>YDGEOMETRY%YRVERT_GEOM%YRVFE,YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER) 
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & SIALPH=>YDDYN%SIALPH, SIALPH_NH=>YDDYN%SIALPH_NH, &
 & SIDELP=>YDDYN%SIDELP, SIDELP_NH=>YDDYN%SIDELP_NH, SILNPR=>YDDYN%SILNPR, &
 & SILNPR_NH=>YDDYN%SILNPR_NH, SIRDEL=>YDDYN%SIRDEL, SIRDEL_NH=>YDDYN%SIRDEL_NH, &
 & SITLAF=>YDDYN%SITLAF, SITLAF_NH=>YDDYN%SITLAF_NH, SITR=>YDDYN%SITR, &
 & YDDIMV=>YDGEOMETRY%YRDIMV)
!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE AND COMPUTES TEMPERATURE.
!              ----------------------------------------

IF (LDSIPRA) THEN
 
  IF(YDCVER%LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,NFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSDIV(JLON,JLEV)=PD(IDT)*SIDELP(JLEV)*YDVETA%VFE_RDETAH(JLEV)
        ZSDIV_NH(JLON,JLEV)=PD(IDT)*SIDELP_NH(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

    IF (KNLON>=1) THEN
!DEC$ IVDEP
      ZSDIV(1:KNLON,0)=0.0_JPRB
      ZSDIV(1:KNLON,NFLEVG+1)=0.0_JPRB
      ZSDIV_NH(1:KNLON,0)=0.0_JPRB
      ZSDIV_NH(1:KNLON,NFLEVG+1)=0.0_JPRB
      CALL VERDISINT(YDVFE,YDCVER,'ITOP','11',KNLON,1,KNLON,NFLEVG,ZSDIV,ZOUT,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)
      CALL VERDISINT(YDVFE,YDCVER,'ITOP','11',KNLON,1,KNLON,NFLEVG,ZSDIV_NH,ZOUT_NH,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)
    ENDIF

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT,ZREC,ZREC_NH)
!$OMP DO SCHEDULE(STATIC) 
    DO JLON=1,KNLON
      DO JLEV=1,NFLEVG
        ZREC=1.0_JPRB/SITLAF(JLEV)
        ZREC_NH=1.0_JPRB/SITLAF_NH(JLEV)
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PT(IDT)=YDCST%RKAPPA*SITR*(ZREC_NH*ZOUT_NH(JLON,JLEV-1)-ZREC*ZOUT(JLON,JLEV-1))
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

  ELSE

#ifndef __NEC__
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      ZSDIVX(0,JLON)=0.0_JPRB
      ZSDIVX_NH(0,JLON)=0.0_JPRB
      DO JLEV=1,NFLEVG
#else
!NEC_PL: move initialization out of OMP loop
    DO JLON=1,KNLON
       ZSDIVX(0,JLON)=0.0_JPRB
       ZSDIVX_NH(0,JLON)=0.0_JPRB
    ENDDO
! Warning : loop interchange to eliminate dependency on ZSPHIX is not compatible
! with open-mp parallelization of the outer loop. REK.
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
#endif
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSDIVX(JLEV,JLON)=ZSDIVX(JLEV-1,JLON)+PD(IDT)*SIDELP(JLEV)
        ZSDIVX_NH(JLEV,JLON)=ZSDIVX_NH(JLEV-1,JLON)+PD(IDT)*SIDELP_NH(JLEV)
        PT(IDT)=YDCST%RKAPPA*SITR*( &
         & (SIRDEL_NH(JLEV)*SILNPR_NH(JLEV)-SIRDEL(JLEV)*SILNPR(JLEV))*ZSDIVX_NH(JLEV-1,JLON)&
         & +SIRDEL(JLEV)*SILNPR(JLEV)*(ZSDIVX_NH(JLEV-1,JLON)-ZSDIVX(JLEV-1,JLON))&
         & +(SIALPH_NH(JLEV)-SIALPH(JLEV))*PD(IDT))  
      ENDDO
    ENDDO
#ifndef __NEC__
!$OMP END DO
!$OMP END PARALLEL
#endif
  ENDIF

ELSE

  IF(YDCVER%LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,NFLEVG
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSDIV_NH(JLON,JLEV)=PD(IDT)*SIDELP_NH(JLEV)*YDVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

    IF (KNLON>=1) THEN
!DEC$ IVDEP
      ZSDIV_NH(1:KNLON,0)=0.0_JPRB
      ZSDIV_NH(1:KNLON,NFLEVG+1)=0.0_JPRB
      CALL VERDISINT(YDVFE,YDCVER,'ITOP','11',KNLON,1,KNLON,NFLEVG,ZSDIV_NH,ZOUT_NH,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)
    ENDIF

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT,ZREC_NH)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      DO JLEV=1,NFLEVG
        ZREC_NH=1.0_JPRB/SITLAF_NH(JLEV)
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        PT(IDT)=YDCST%RKAPPA*SITR*ZREC_NH*ZOUT_NH(JLON,JLEV-1)
      ENDDO
    ENDDO
!$OMP END DO
!$OMP END PARALLEL

  ELSE

#ifndef __NEC__
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
    DO JLON=1,KNLON
      ZSDIVX_NH(0,JLON)=0.0_JPRB
      DO JLEV=1,NFLEVG
#else
!NEC_PL: move initialization out of OMP loop
    DO JLON=1,KNLON
      ZSDIVX_NH(0,JLON)=0.0_JPRB
    ENDDO
! Warning : loop interchange to eliminate dependency on ZSPHIX is not compatible
! with open-mp parallelization of the outer loop. REK.
    DO JLEV=1,NFLEVG
      DO JLON=1,KNLON
#endif
        IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
        ZSDIVX_NH(JLEV,JLON)=ZSDIVX_NH(JLEV-1,JLON)+PD(IDT)*SIDELP_NH(JLEV)
        PT(IDT)=YDCST%RKAPPA*SITR*(SIRDEL_NH(JLEV)*SILNPR_NH(JLEV)*ZSDIVX_NH(JLEV-1,JLON)&
         & +SIALPH_NH(JLEV)*PD(IDT))
      ENDDO
    ENDDO
#ifndef __NEC__
!$OMP END DO
!$OMP END PARALLEL
#endif

  ENDIF

ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SITNU_NH',1,ZHOOK_HANDLE)
END SUBROUTINE SITNU_NH
