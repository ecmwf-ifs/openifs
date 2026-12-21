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

SUBROUTINE STORE_TRAJ_MASSFIX(YDGEOMETRY,YDMODEL,YDGMV, &
   &  PGMVT1S,PGFLT1,PTRAJECSL)

!     Purpose.
!     --------
!       Store T1 quantities for mass fixer

!     Author.
!     -------
!        F. Vana 
!        26-July-2024,  (c) ECMWF


!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE TYPE_MODEL   , ONLY : MODEL
USE YOMGMV       , ONLY : TGMV
USE YOMTRAJ      , ONLY : TRAJ_SLAG_TYPE, LPRTTRAJ
USE YOMLUN       , ONLY : NULOUT

IMPLICIT NONE
!-----------------------------------------------------------------------

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(MODEL)       ,INTENT(IN)    :: YDMODEL
TYPE(TGMV)        ,INTENT(IN)    :: YDGMV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA, &
   &         YDGMV%YT1%NDIMS,YDGEOMETRY%YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT1 (YDGEOMETRY%YRDIM%NPROMA, &
   &   YDGEOMETRY%YRDIMV%NFLEVG,YDMODEL%YRML_GCONF%YGFL%NDIM1, &
   &YDGEOMETRY%YRDIM%NGPBLKS)
TYPE(TRAJ_SLAG_TYPE),INTENT(INOUT) :: PTRAJECSL(YDGEOMETRY%YRDIM%NGPBLKS)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IST,  IEND, IBL, JKGLO, JFIX, JGFL, JROF, JLEV

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_MASSFIX',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV, &
  & YDGEM=>YDGEOMETRY%YRGEM,YGFL=>YDMODEL%YRML_GCONF%YGFL)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
  & NGPTOT=>YDGEM%NGPTOT,NFLEVG=>YDDIMV%NFLEVG, &
  & YT1=>YDGMV%YT1,YCOMP=>YGFL%YCOMP,NMFIXFLDS=>YGFL%NMFIXFLDS, &
  & NFLDSFIX=>YGFL%NFLDSFIX)


!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(JKGLO,IST,IEND,IBL,JROF,JLEV,JFIX,JGFL)
DO JKGLO=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  DO JROF=IST,IEND
    PTRAJECSL(IBL)%PSPT15(JROF)=PGMVT1S(JROF,YT1%MSP,IBL)
  ENDDO

  DO JFIX=1,NFLDSFIX
    JGFL=NMFIXFLDS(JFIX)
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PTRAJECSL(IBL)%PGFLT15(JROF,JLEV,JFIX)= &
          & PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1,IBL)
      ENDDO
    ENDDO
  ENDDO
  IF (LPRTTRAJ.AND.PTRAJECSL(IBL)%LASTCHUNK) &
   & WRITE (NULOUT,*) 'GREPTRAJ STORE TRAJ_SLAG in STORE_TRAJ_MASSFIX'

ENDDO
!$OMP END PARALLEL DO

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('STORE_TRAJ_MASSFIX',1,ZHOOK_HANDLE)
END SUBROUTINE STORE_TRAJ_MASSFIX
