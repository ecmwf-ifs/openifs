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

SUBROUTINE GPRCP_PGFL(KPROMA,KST,KPROF,KFLEV,PCP,PR,PKAP,PGFL,KGFLTYP)

!**** *GPRCP_PGFL* - Computes Cp, R and R/Cp from Q

!     Purpose.
!     --------
!        Computes Cp, R and R/Cp from Q

!**   Interface.
!     ----------
!        *CALL* *GPRCP_PGFL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA               - dimensioning.
!          KSTART               - start of work.
!          KPROF                - depth of work.
!          KFLEV                - number of layers.
!          PQ(KPROMA,KFLEV)     - specific humidity.
!          PQI(KPROMA,KFLEV)    - ice.
!          PQL(KPROMA,KFLEV)    - liquid water.
!          PQR(KPROMA,KFLEV)    - rain.
!          PQS(KPROMA,KFLEV)    - snow.
!          PQG(KPROMA,KFLEV)    - graupel.

!        OUTPUT:
!          PCP(KPROMA,KFLEV)    - CP
!          PR(KPROMA,KFLEV)     - R
!          PKAP(KPROMA,KFLEV)   - KAPPA

!        Implicit arguments :  Physical constants from YOMCST
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-02-04

!     Modifications.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Seity  04-02-13 (Rain, Snow and Graupel)
!      M.Hamrud  15-Jan-2006  Revised GPRCP
!      K. Yessad (Jan 2011): more compact rewriting.
!      R. El Khatib 28-Aug-2014 Optimizations :
!       - compute R or CP only if required
!       - loop collapsing whenever possible, through pure array syntax
!      A. Geer      01-Oct-2015    For independence of observation operator in OOPS, 
!                                  allow calls without YGFL initialised. Removal
!                                  of all YGFL references will have to wait.
!      H Petithomme (Dec 2020): general rewrite for optimization
!      R. El Khatib 04-Aug-2023 : rewrite for simplification after PM's refactoring (incl. workaround for NEC)
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : DR_HOOK, LHOOK, JPHOOK
USE YOMCST   , ONLY : RCPD, RD
USE YOM_YGFL , ONLY : TYPE_GFLD, YGFL

IMPLICIT NONE

INTEGER(KIND=JPIM)             ,INTENT(IN)                                :: KPROMA,KST,KPROF
INTEGER(KIND=JPIM)             ,INTENT(IN)                                :: KFLEV
REAL(KIND=JPRB)                ,INTENT(OUT)   ,OPTIONAL          ,TARGET  :: PCP(KPROMA,KFLEV)
REAL(KIND=JPRB)                ,INTENT(OUT)   ,OPTIONAL          ,TARGET  :: PR(KPROMA,KFLEV)
REAL(KIND=JPRB)                ,INTENT(OUT)   ,OPTIONAL                   :: PKAP(KPROMA,KFLEV)
REAL(KIND=JPRB)                ,INTENT(IN)    ,OPTIONAL                   :: PGFL(KPROMA,KFLEV,YGFL%NDIM)
INTEGER(KIND=JPIM)             ,INTENT(IN)    ,OPTIONAL                   :: KGFLTYP

INTEGER(KIND=JPIM) :: IGFLTYP,JL,JF,NACT,NF,IPT(YGFL%NUMFLDS),IPF(YGFL%NUMFLDS)
REAL(KIND=JPRB),TARGET :: ZCP0(KPROMA,KFLEV),ZR0(KPROMA,KFLEV)
REAL(KIND=JPRB),CONTIGUOUS,POINTER :: ZCP(:,:),ZR(:,:)
REAL(KIND=JPRB) :: YR(YGFL%NUMFLDS),YCP(YGFL%NUMFLDS),YF(YGFL%NUMFLDS)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!    --------------------------------------------------------------------------------------

#include "abor1.intfb.h"

!    --------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK("GPRCP_PGFL",0,ZHOOK_HANDLE)

ASSOCIATE(YCOMP=>YGFL%YCOMP)

IF (PRESENT(PR)) THEN
  ZR => PR(:,:)
ELSEIF (PRESENT(PKAP)) THEN
  ZR => ZR0(:,:)
ELSE
  ZR => NULL()
ENDIF

IF (PRESENT(PCP)) THEN
  ZCP => PCP(:,:)
ELSEIF (PRESENT(PKAP)) THEN
  ZCP => ZCP0(:,:)
ELSE
  ZCP => NULL()
ENDIF

IGFLTYP = 0
IF (PRESENT(KGFLTYP)) IGFLTYP = KGFLTYP

IF (ALL(IGFLTYP /= (/0,1,5,9,101/))) CALL ABOR1("unknown value for igfltyp")

NACT = 0
DO JF=1,YGFL%NUMFLDS
  IF (.NOT.YCOMP(JF)%LTHERMACT) CYCLE

  NACT = NACT+1

  SELECT CASE (IGFLTYP)
  CASE(0)
    IPT(NACT) = YCOMP(JF)%MP
  CASE(1)
    IPT(NACT) = YCOMP(JF)%MP1
  CASE(5)
    IPT(NACT) = YCOMP(JF)%MP5
  CASE(9)
    IPT(NACT) = YCOMP(JF)%MP9_PH
  CASE(101)
    IPT(NACT) = YCOMP(JF)%MP_SL1
  END SELECT

  YR(NACT) = YCOMP(JF)%R
  YCP(NACT) = YCOMP(JF)%RCP
ENDDO

IF (ASSOCIATED(ZR)) THEN
  ! optim: compact nact to non zero contributions (ie yr(i)-rd /= 0)
  NF = 0
  DO JF=1,NACT
    IF (YR(JF) == RD) CYCLE

    NF = NF+1
    IPF(NF) = IPT(JF)
    YF(NF) = YR(JF)-RD
  ENDDO

  ! note: mind the brackets on PGFL, in order to add RD at last (precise computes)
  ! optim: explicit treatment of cases 0, 1, 2 and 3 (fewer loops)
  IF (NF == 0) THEN
    ZR(KST:KPROF,1:KFLEV) = RD
  ELSE IF (NF == 1) THEN
    ZR(KST:KPROF,1:KFLEV) = RD+YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))
  ELSE IF (NF == 2) THEN
    ZR(KST:KPROF,1:KFLEV) = RD+(YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))+&
      &YF(2)*PGFL(KST:KPROF,1:KFLEV,IPF(2)))
  ELSE IF (NF == 3) THEN
    ZR(KST:KPROF,1:KFLEV) = RD+(YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))+&
      &YF(2)*PGFL(KST:KPROF,1:KFLEV,IPF(2))+YF(3)*PGFL(KST:KPROF,1:KFLEV,IPF(3)))
  ELSE
    DO JL=1,KFLEV
      ZR(KST:KPROF,JL) = YF(1)*PGFL(KST:KPROF,JL,IPF(1))+&
        &YF(2)*PGFL(KST:KPROF,JL,IPF(2))+YF(3)*PGFL(KST:KPROF,JL,IPF(3))

      DO JF=4,NF-1
        ZR(KST:KPROF,JL) = ZR(KST:KPROF,JL)+YF(JF)*PGFL(KST:KPROF,JL,IPF(JF))
      ENDDO

      ZR(KST:KPROF,JL) = RD+(ZR(KST:KPROF,JL)+YF(NF)*PGFL(KST:KPROF,JL,IPF(NF)))
    ENDDO
  ENDIF
ENDIF

IF (ASSOCIATED(ZCP)) THEN
  ! optim: compact nact to non zero contributions (ie ycp(i)-rcpd /= 0)
  NF = 0
  DO JF=1,NACT
    IF (YCP(JF) == RCPD) CYCLE

    NF = NF+1
    IPF(NF) = IPT(JF)
    YF(NF) = YCP(JF)-RCPD
  ENDDO

  ! note: mind the brackets on PGFL, in order to add RCPD at last (precise computes)
  ! optim: explicit treatment of cases 0, 1, 2 and 3 (fewer loops)
  IF (NF == 0) THEN
    ZCP(KST:KPROF,1:KFLEV) = RCPD
  ELSE IF (NF == 1) THEN
    ZCP(KST:KPROF,1:KFLEV) = RCPD+YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))
  ELSE IF (NF == 2) THEN
    ZCP(KST:KPROF,1:KFLEV) = RCPD+(YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))+&
      &YF(2)*PGFL(KST:KPROF,1:KFLEV,IPF(2)))
  ELSE IF (NF == 3) THEN
    ZCP(KST:KPROF,1:KFLEV) = RCPD+(YF(1)*PGFL(KST:KPROF,1:KFLEV,IPF(1))+&
      &YF(2)*PGFL(KST:KPROF,1:KFLEV,IPF(2))+YF(3)*PGFL(KST:KPROF,1:KFLEV,IPF(3)))
  ELSE
    DO JL=1,KFLEV
      ZCP(KST:KPROF,JL) = YF(1)*PGFL(KST:KPROF,JL,IPF(1))+&
        &YF(2)*PGFL(KST:KPROF,JL,IPF(2))+YF(3)*PGFL(KST:KPROF,JL,IPF(3))

      DO JF=4,NF-1
        ZCP(KST:KPROF,JL) = ZCP(KST:KPROF,JL)+YF(JF)*PGFL(KST:KPROF,JL,IPF(JF))
      ENDDO

      ZCP(KST:KPROF,JL) = RCPD+(ZCP(KST:KPROF,JL)+YF(NF)*PGFL(KST:KPROF,JL,IPF(NF)))
    ENDDO
  ENDIF
ENDIF

IF (PRESENT(PKAP)) PKAP(KST:KPROF,1:KFLEV)=ZR(KST:KPROF,1:KFLEV)/ZCP(KST:KPROF,1:KFLEV)

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK("GPRCP_PGFL",1,ZHOOK_HANDLE)
END SUBROUTINE GPRCP_PGFL
