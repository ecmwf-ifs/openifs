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

SUBROUTINE SITNU(YDCST,YDGEOMETRY,YDDYN,KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNU*   - Continuity equation for semi-implicit.

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNU(...)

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
!        PSP   : SURFACE PRESSURE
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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified : 09-Oct-2007 by K. YESSAD: possibility to have a specific
!                 value of LVERTFE in the SI NH linear model.
!      F. Vana + NEC 28-Apr-2009: OpenMP + optimization
!      P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!      G. Mozdzynski Oct 2012: OpenMP optimization
!      K. Yessad (Dec 2016): Prune obsolete options.
!      J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!      R.Brozkova + NEC: Mar 2021: Optimization for vector (NEC)
!      R. El Khatib 28-Feb-2023 Bugfixes for open-mp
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSP(KNLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZOUT(KNLON,YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSDIVX(KNLON)
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZPP,ZRTCP
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SITNU',0,ZHOOK_HANDLE)
ASSOCIATE( YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA, YDVFE=>YDGEOMETRY%YRVERT_GEOM%YRVFE,YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER) 
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & SIALPH=>YDDYN%SIALPH, &
 & SIDELP=>YDDYN%SIDELP, SILNPR=>YDDYN%SILNPR, SIRDEL=>YDDYN%SIRDEL, &
 & SIRPRN=>YDDYN%SIRPRN, SITLAF=>YDDYN%SITLAF, SITR=>YDDYN%SITR, &
 & YDDIMV=>YDGEOMETRY%YRDIMV)
!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE AND COMPUTES TEMPERATURE.
!              ----------------------------------------

ZRTCP = YDCST%RKAPPA*SITR

IF(YDCVER%LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC) 
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZSDIV(JLON,JLEV)=PD(IDT)*SIDELP(JLEV)*YDVETA%VFE_RDETAH(JLEV)
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL

  IF (KNLON>=1) THEN
!DEC$ IVDEP
    ZSDIV(1:KNLON,0)=0.0_JPRB
    ZSDIV(1:KNLON,NFLEVG+1)=0.0_JPRB
    CALL VERDISINT(YDVFE,YDCVER,'ITOP','11',KNLON,1,KNLON,NFLEVG,ZSDIV,ZOUT,KCHUNK=YDGEOMETRY%YRDIM%NPROMA)
  ENDIF

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT,ZPP)
!$OMP DO SCHEDULE(STATIC) 
  DO JLEV=1,NFLEVG
    ZPP = 1._JPRB/SITLAF(JLEV)

    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PT(IDT)=ZRTCP*ZOUT(JLON,JLEV)*ZPP
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
  DO JLON=1,KNLON
    PSP(JLON)=ZOUT(JLON,NFLEVG+1)*SIRPRN
  ENDDO

ELSE

#ifndef __NEC__
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
!$OMP DO SCHEDULE(STATIC)
  DO JLON=1,KNLON
    ZSDIVX(JLON)=0.0_JPRB
    DO JLEV=1,NFLEVG
      ZPP = SIRDEL(JLEV)*SILNPR(JLEV)
#else
!NEC_PL: move initialization out of OMP loop
  DO JLON=1,KNLON
    ZSDIVX(JLON)=0.0_JPRB
  ENDDO
! Warning : loop interchange to eliminate dependency on ZSPHIX is not compatible
! with open-mp parallelization of the outer loop. REK.
  DO JLEV=1,NFLEVG
    ZPP = SIRDEL(JLEV)*SILNPR(JLEV)

    DO JLON=1,KNLON
#endif
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PT(IDT)=ZRTCP*(ZPP*ZSDIVX(JLON)+SIALPH(JLEV)*PD(IDT))
      ZSDIVX(JLON)=ZSDIVX(JLON)+PD(IDT)*SIDELP(JLEV)
    ENDDO
  ENDDO
#ifndef __NEC__
!$OMP END DO
!$OMP END PARALLEL
#endif
  DO JLON=1,KNLON
    PSP(JLON)=ZSDIVX(JLON)*SIRPRN
  ENDDO

ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SITNU',1,ZHOOK_HANDLE)
END SUBROUTINE SITNU
