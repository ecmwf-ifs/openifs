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

SUBROUTINE TROPLEV (KPROMA,KSTART,KPROF,KFLEV,KTROPTYPE,PT,PQ,PRESF,KLTROP)

!      TROPLEV - Calculate model level closest to the tropopause.
!                Original code by Adrian Simmons.

!     Arguments :
!     -----------
!     Input:
!       KPROMA              - horizontal dimension
!       KSTART              - start of work
!       KPROF               - depth of work
!       KFLEV               - number of model levels
!       KTROPTYPE           - if 1, calculate stability based tropopause
!                           - if 2, calculate humidity based tropopause
!                           - if 3, calculate tropopause layer lower boundary
!                           - if 4, calculate WMO based tropopause
!       PT(KPROMA,KFLEV)    - temperature on full model levels
!       PQ(KPROMA,KFLEV)    - humidity on full model levels
!       PRESF(KPROMA,KFLEV) - model full level pressures

!     Input/Output:
!       KLTROP(KPROMA)      - tropopause model levels

!     Author:  Adrian Simmons   *ECMWF*
!     -------

!     Method:  last verification and derivation by A. Simmons & P. Bechtold 26/03/2021
!              use Theta coordinates, but do not start comput from bottom and use test on given T gradient (WMO Def),
!              and use given buoyancy frequency N criterion and start computation from stratosphere
!              d ln theta = d ln T - K d ln P =>  P/theta dtheta/dp = P/T dT/dp - K
!              with 1/theta dtheta/dp = 1/theta dtheta/dz dz/dp = R T/P 1/g N^2

!     Modifications:
!     --------------
!     Noureddine Semane and Anna Agusti-Panareda 16-05-25 Add KTROPTYPE
!     E.Holm       05-10-20   Moved code here from symtransin and jgnr/i/ad.
!     E.Holm       07-12-14   Alternative humidity tropopause definition
!     E.Holm       12-11-01   Move logical for humidity tropopause to call
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST   , ONLY : RD, RG, RKAPPA
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)       :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)       :: KSTART
INTEGER(KIND=JPIM),INTENT(IN)       :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)       :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)       :: KTROPTYPE
REAL(KIND=JPRB)   ,INTENT(IN)       :: PT(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PQ(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)       :: PRESF(KPROMA,KFLEV)
INTEGER(KIND=JPIM),INTENT(OUT)      :: KLTROP(KPROMA)

REAL (KIND=JPRB)                    :: ZPMK, ZPM, ZA, ZB, ZTM, ZDTDP, ZDTDZ, ZSTAB, ZP600M
REAL(KIND=JPRB)                     :: ZAG, ZBG, ZPTPH
REAL (KIND=JPRB)                    :: ZPM0, ZPMK0, ZDTDZ0
REAL(KIND=JPRB)                     :: ZP2KM, ZASUM, ZAQUER
REAL(KIND=JPRB)                     :: ZPMK2, ZPM2, ZA2, ZB2, ZTM2, ZDTDP2, ZDTDZ2, ZLAYER
INTEGER (KIND=JPIM)                 :: JLEV, JJLEV, ICOUNT, JROF, ILEVM2


REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TROPLEV',0,ZHOOK_HANDLE)

ILEVM2=KFLEV-2

IF (KTROPTYPE==4) THEN
   
! COMPUTE TROPOPAUSE HEIGHT FROM WMO DEFINITION
! ---------------------------------------------
   ! Initialise WMO-tropopause level to stability-tropopause level
  DO JROF=KSTART,KPROF
    KLTROP(JROF)=ILEVM2
  ENDDO
  DO JLEV=1,ILEVM2
    DO JROF=KSTART,KPROF
      IF (PRESF(JROF,JLEV)>=7.E3_JPRB .AND. PRESF(JROF,JLEV)<=5.E4_JPRB) THEN
        ZSTAB =  PRESF(JROF,JLEV+1)*(   PT(JROF,JLEV+2)-   PT(JROF,JLEV))&
              &  /(PT(JROF,JLEV+1)*(PRESF(JROF,JLEV+2)-PRESF(JROF,JLEV)))&
              &+ RD*PT(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)
        IF (KLTROP(JROF)==ILEVM2 .AND. ZSTAB>RKAPPA) THEN
          KLTROP(JROF)=JLEV
        ENDIF
      ELSEIF (PRESF(JROF,JLEV)>5.E4_JPRB .AND. KLTROP(JROF)==ILEVM2)THEN
        KLTROP(JROF)=JLEV-1
      ENDIF
    ENDDO
  ENDDO
  DO JROF=KSTART,KPROF
    DO JLEV=KFLEV,2,-1

   ! dt/dz
      ZPMK= 0.5_JPRB * (PRESF(JROF,JLEV-1)**RKAPPA+PRESF(JROF,JLEV)**RKAPPA)
      ZPM = ZPMK**(1.0_JPRB/RKAPPA)
      ZA = (PT(JROF,JLEV-1)-PT(JROF,JLEV))/(PRESF(JROF,JLEV-1)**RKAPPA-PRESF(JROF,JLEV)**RKAPPA)
      ZB = PT(JROF,JLEV)-(ZA*PRESF(JROF,JLEV)**RKAPPA)
      ZTM = ZA * ZPMK + ZB
      ZDTDP = ZA * RKAPPA * (ZPM**(RKAPPA-1.0_JPRB))
      ZDTDZ = -RG*ZDTDP*ZPM/(RD*ZTM)

   ! dt/dz valid?
      IF (JLEV == KFLEV)  GO TO 999     ! no, start level, initialize first
      IF (ZDTDZ <= -2.E-3_JPRB) GO TO 999     ! no, dt/dz < -2 K/km
      IF (ZPM > 5.E4_JPRB)    GO TO 999     ! no, too low

   ! zdtdz is valid, calculate tropopause pressure
      IF (ZDTDZ0 < -2.E-3_JPRB) THEN
        ZAG = (ZDTDZ-ZDTDZ0) / (ZPMK-ZPMK0)
        ZBG = ZDTDZ0 - (ZAG * ZPMK0)
        ZPTPH = EXP(LOG((-2.E-3_JPRB-ZBG)/ZAG)/RKAPPA)
      ELSE
        ZPTPH = ZPM
      ENDIF

      IF (ZPTPH < 7.E3_JPRB) GO TO 999
      IF (ZPTPH > 5.E4_JPRB) GO TO 999

   !  averaged dt/dz over the next 2 km of altitude
      ZP2KM = ZPTPH - 2.E3_JPRB*RG*ZPM/(RD*ZTM)            ! p at zptph + 2km
      ZASUM = 0.0_JPRB                                   ! dtdz above
      ICOUNT = 0                                   ! number of levels above

   ! test until apm < zp2km
      DO JJLEV=JLEV,2,-1

        ZPMK2 = 0.5_JPRB * (PRESF(JROF,JJLEV-1)**RKAPPA+PRESF(JROF,JJLEV)**RKAPPA)    ! p mean ^RKAPPApa
        ZPM2 = ZPMK2**(1/RKAPPA)                      ! p mean
        IF (ZPM2 > ZPTPH) GO TO 110                ! doesn't happen
        IF (ZPM2 < ZP2KM) GO TO 888                ! ptropo is valid

        ZA2 = (PT(JROF,JJLEV-1)-PT(JROF,JJLEV))                     ! a
        ZA2 = ZA2/(PRESF(JROF,JJLEV-1)**RKAPPA-PRESF(JROF,JJLEV)**RKAPPA)
        ZB2 = PT(JROF,JJLEV)-(ZA2*PRESF(JROF,JJLEV)**RKAPPA)               ! b
        ZTM2 = ZA2 * ZPMK2 + ZB2                     ! T mean
        ZDTDP2 = ZA2 * RKAPPA * (ZPM2**(RKAPPA-1))        ! dt/dp
        ZDTDZ2 = -RG*ZDTDP2*ZPM2/(RD*ZTM2)
        ZASUM = ZASUM+ZDTDZ2
        ICOUNT = ICOUNT+1
        ZAQUER = ZASUM/FLOAT(ICOUNT)               ! dt/dz mean

   ! averaged dt/dz over the next 2 km of altitude valid?
        IF (ZAQUER <= -2.E-3_JPRB) GO TO 999 ! no, averaged dt/dz over the next 2 km < -2 K/km

110 CONTINUE
      ENDDO                           ! test next level

888 CONTINUE                        ! zptph is valid
      KLTROP(JROF)=JLEV
      EXIT

999 CONTINUE                        ! continue search at next higher level
      ZPM0 = ZPM
      ZPMK0 = ZPMK
      ZDTDZ0  = ZDTDZ

    ENDDO
  ENDDO

ELSE

   
! COMPUTE TROPOPAUSE HEIGHT FROM STABILITY AND HUMIDITY DEFINITIONS
! ----------------------------------------------------------------
  DO JROF=KSTART,KPROF
    KLTROP(JROF)=ILEVM2
  ENDDO
  DO JLEV=1,ILEVM2
    DO JROF=KSTART,KPROF
      IF (PRESF(JROF,JLEV)>=7.E3_JPRB .AND. PRESF(JROF,JLEV)<=5.E4_JPRB) THEN
        IF (KTROPTYPE==1) THEN
!*          1. Stability tropopause
          ZSTAB =  PRESF(JROF,JLEV+1)*(   PT(JROF,JLEV+2)-   PT(JROF,JLEV))&
                &  /(PT(JROF,JLEV+1)*(PRESF(JROF,JLEV+2)-PRESF(JROF,JLEV)))&
                &+ RD*PT(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)
          IF (KLTROP(JROF)==ILEVM2 .AND. ZSTAB>RKAPPA) THEN
            KLTROP(JROF)=JLEV
          ENDIF
        ELSEIF (KTROPTYPE==2) THEN
!*           2. Humidity tropopause
          IF (KLTROP(JROF)==ILEVM2 .AND. PQ(JROF,JLEV)  >3.E-6_JPRB &
             &                     .AND. PQ(JROF,JLEV+2)>5.E-6_JPRB) THEN
            KLTROP(JROF)=JLEV
          ENDIF
         
        ELSEIF (KTROPTYPE==3) THEN 
          
!*           3. Stability/Humidity tropopause
          ZSTAB =  PRESF(JROF,JLEV+1)*(   PT(JROF,JLEV+2)-   PT(JROF,JLEV))&
                &  /(PT(JROF,JLEV+1)*(PRESF(JROF,JLEV+2)-PRESF(JROF,JLEV)))&
                &+ RD*PT(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)

          IF (KLTROP(JROF)==ILEVM2 .AND. PQ(JROF,JLEV)  > 3.E-6_JPRB .AND.  ZSTAB>RKAPPA) THEN
          ! Interpolation of temperature and pressure at half levels done consistently with WMO method (KTROPTYPE=4)
            ZA = (PT(JROF,JLEV+1)-PT(JROF,JLEV))/(PRESF(JROF,JLEV+1)**RKAPPA-PRESF(JROF,JLEV)**RKAPPA)
            ZB = PT(JROF,JLEV)-(ZA*PRESF(JROF,JLEV)**RKAPPA)
            ZTM= 0.5_JPRB * (PRESF(JROF,JLEV+1)**RKAPPA+PRESF(JROF,JLEV)**RKAPPA) * ZA + ZB
            ZPM= (0.5_JPRB * (PRESF(JROF,JLEV+1)**RKAPPA+PRESF(JROF,JLEV)**RKAPPA))**(1.0_JPRB/RKAPPA)            
            ZLAYER =6.E2_JPRB            
            ZP600M = ZPM + ZLAYER*RG*ZPM/(RD*ZTM)

            ! Check the humidity level is larger than  5.E-6 kg/kg at least 600m below
            ! which corresponds to approx. 2 model levels at L137 for consistency with KTROPTYPE=2.
            ! Testing could be done to increase the 600m threshold, as long as it is within tropopause layer
            JJLEV=JLEV            
            DO WHILE ( JJLEV <= ILEVM2 .AND. ZPM <= ZP600M )
              ZPM = (0.5_JPRB * (PRESF(JROF,JJLEV+2)**RKAPPA+PRESF(JROF,JJLEV+1)**RKAPPA))**(1/RKAPPA)
              JJLEV = JJLEV +1
            ENDDO
            IF (PQ(JROF,JJLEV)  > 5.E-6_JPRB) THEN
              KLTROP(JROF)=JLEV
            ENDIF
          ENDIF

        ELSE
          CALL ABOR1('TROPLEV : KTROPTYPE NOT WELL DEFINED') 
        ENDIF ! KTROPTYPE
       
      ELSEIF (PRESF(JROF,JLEV)>5.E4_JPRB .AND. KLTROP(JROF)==ILEVM2) THEN
        KLTROP(JROF)=JLEV-1
      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TROPLEV',1,ZHOOK_HANDLE)
END SUBROUTINE TROPLEV
