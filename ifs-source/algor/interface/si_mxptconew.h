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

INTERFACE
SUBROUTINE SI_MXPTCONEW(KM,KSMAX,KFLEV,KFLSUR,PF,PALPHA,PDENIM,&
 & PEPSI,PIN,POU) 
USE PARKIND1 ,ONLY : JPIM ,JPRB
INTEGER(KIND=JPIM),INTENT(IN) :: KM
INTEGER(KIND=JPIM),INTENT(IN) :: KSMAX
INTEGER(KIND=JPIM),INTENT(IN) :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN) :: KFLSUR
REAL(KIND=JPRB) ,INTENT(IN) :: PF
REAL(KIND=JPRB) ,INTENT(IN) :: PALPHA(KM:KSMAX+1)
REAL(KIND=JPRB) ,INTENT(IN) :: PDENIM(KM:KSMAX+1)
REAL(KIND=JPRB) ,INTENT(IN) :: PEPSI(KM:KSMAX)
REAL(KIND=JPRB) ,INTENT(IN) :: PIN(KFLSUR,2,KM:KSMAX)
REAL(KIND=JPRB) ,INTENT(OUT) :: POU(KFLSUR,2,KM:KSMAX)
END SUBROUTINE SI_MXPTCONEW
END INTERFACE
