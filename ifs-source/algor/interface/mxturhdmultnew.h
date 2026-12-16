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
SUBROUTINE MXTURHDMULTNEW(KLX,KLXS,KVX,KVXS,II,KSTA,KT1,KT2,&
   &PA,PB,PC,PY,PBUFF,PM1,PM2)
USE PARKIND1 ,ONLY : JPIM ,JPRB
INTEGER(KIND=JPIM),INTENT(IN)    :: KLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLXS
INTEGER(KIND=JPIM),INTENT(IN)    :: KVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVXS
INTEGER(KIND=JPIM),INTENT(IN)    :: II
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KT1
INTEGER(KIND=JPIM),INTENT(IN)    :: KT2
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KVX,KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB(KVX,KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC(KVX,KLXS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PY(KVXS,2*KLXS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUFF(KVXS,2*KLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PM1(2*KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PM2(2*KLXS)
END SUBROUTINE MXTURHDMULTNEW
END INTERFACE
