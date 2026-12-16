! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE CMFCOUPLE(YDGEOMETRY,YDFIELDS,YDMODEL)

!**** *CMFCOUPLE*  - Coupled IFS with CaMa-flood model

!     Purpose.
!     --------
!     Coupled IFS with CaMa-Flood

!**   Interface.
!     ----------
!        *CALL* *CMFCOUPLE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CNT4.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Iria Ayan-Miguez
!      Original : Apr-2022

! Modifications
! -------------

! End Modifications
!      ----------------------------------------------------------------

USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE TYPE_MODEL    , ONLY : MODEL
USE PARKIND1      , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN        , ONLY : NULOUT
USE YOMCT3        , ONLY : NSTEP
USE YOMMP0        , ONLY : MYPROC, NPROC, MY_REGION_NS, MY_REGION_EW, NPRCIDS, NPROC_CMF
USE MPL_MODULE    
USE YOS_CMF_INPUT , ONLY : DT, ZBUFFO, ZBUFFI, ZACC0, ZACC1, ISTEPADV
USE CMF_CTRL_FORCING_MOD,     ONLY: CMF_FORCING_PUT,CMF_FORCING_COM  
USE CMF_DRV_ADVANCE_MOD, ONLY: CMF_DRV_ADVANCE 
USE CMF_DRV_CONTROL_MOD, ONLY: CMF_DRV_END 

#ifdef UseMPI_CMF
USE YOS_CMF_MAP, ONLY : REGIONALL, MPI_COMM_CAMA
#endif

!      ----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN) :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(IN) :: YDFIELDS
TYPE(MODEL)         ,INTENT(IN) :: YDMODEL

REAL(KIND=JPRB), ALLOCATABLE :: ZBUFF(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUFFAUX(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZINST(:,:)

INTEGER(KIND=JPIM) :: JSTGLO, JROC, IBL, IEND, JL, INR, KNR 
INTEGER(KIND=JPIM) :: IREQ_RECV(NPROC-1)

INTEGER(KIND=JPIM) :: IREQ_SEND, ISETA, ISETB, ISETV,ISETW, ISETA1, ISETB1, ISETW1, ISETV1

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "abor1.intfb.h"
#include "pe2set.intfb.h"
#include "trgplat.intfb.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CMFCOUPLE',0,ZHOOK_HANDLE)

ASSOCIATE(YDSURF=>YDFIELDS%YRSURF,  &
 & YDDIM=>YDGEOMETRY%YRDIM, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG,NGPTOTMX=>YDGEM%NGPTOTMX,NGPTOTL=>YDGEM%NGPTOTL, &
 & LRESET_ACC_FLUX=>YDEPHY%LRESET_ACC_FLUX, &
 & NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP, TSTEP=>YDRIP%TSTEP, &
 & LECMF1WAY=>YDEPHY%LECMF1WAY, NCMF2LAKEC=>YDEPHY%NCMF2LAKEC, TCOUPFREQ=>YDEPHY%TCOUPFREQ, &
 & SD_VD=>YDSURF%SD_VD, YSD_VD=>YDSURF%YSD_VD)
!      ----------------------------------------------------------------

 IF (NSTEP == NSTART) THEN
   ISTEPADV=INT(TCOUPFREQ*3600/DT,JPIM)
   ALLOCATE(ZBUFFO(NGPTOTG,1,3))
   ALLOCATE(ZBUFFI(NGPTOTG,1,3))
   ALLOCATE(ZACC0(3,NGPTOT))
   ALLOCATE(ZACC1(3,NGPTOT))

   ZBUFFO(:,:,:)=0._JPRB
   ZBUFFI(:,:,:)=0._JPRB
   ZACC0(:,:)=0._JPRB
   ZACC1(:,:)=0._JPRB
 ENDIF

 ALLOCATE(ZINST(3,NGPTOT))

 !$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JSTGLO,IEND,IBL,JL)
 DO JSTGLO=1,NGPTOT,NPROMA
   IEND = MIN(NPROMA,NGPTOT-JSTGLO+1)
   IBL=(JSTGLO-1)/NPROMA+1
   DO JL=1,IEND
     IF (LRESET_ACC_FLUX) THEN 
       ZINST(1,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YSRO%MP, IBL) 
       ZINST(2,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YSSRO%MP, IBL)
       ZINST(3,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YPEV%MP, IBL) 
     ELSE
       ZINST(1,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YSRO%MP, IBL) - ZACC0(1,JSTGLO-1+JL)
       ZINST(2,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YSSRO%MP, IBL) - ZACC0(2,JSTGLO-1+JL)
       ZINST(3,JSTGLO-1+JL) = SD_VD(JL, YSD_VD%YPEV%MP, IBL) - ZACC0(3,JSTGLO-1+JL)
     ENDIF
     ZACC0(1,JSTGLO-1+JL)  = SD_VD(JL, YSD_VD%YSRO%MP, IBL)
     ZACC0(2,JSTGLO-1+JL)  = SD_VD(JL, YSD_VD%YSSRO%MP, IBL)
     ZACC0(3,JSTGLO-1+JL)  = SD_VD(JL, YSD_VD%YPEV%MP, IBL)
 
   ENDDO
 ENDDO
 !$OMP END PARALLEL DO

 ZACC1(:,:) = ZACC1(:,:) + ZINST(:,:)

 !Coupling
 IF ( MOD(NSTEP*TSTEP,TCOUPFREQ*3600) == 0 .AND. NSTEP /= NSTART ) THEN 

   IF (MYPROC == 1) THEN
     ALLOCATE(ZBUFF(3,NGPTOTG)) !Global array
     ALLOCATE(ZBUFFAUX(3,NGPTOTMX,NPROC-1)) !Buffer array
     DO INR=1,NPROC-1
       JROC=INR+1
       CALL PE2SET(JROC, ISETA1, ISETB1, ISETW1, ISETV1)

       CALL MPL_RECV(PBUF=ZBUFFAUX(:,1:NGPTOTL(ISETA1,ISETB1),INR), &
           & KSOURCE=NPRCIDS(JROC), &
           & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQ_RECV(INR), &
           & KTAG=1,CDSTRING='CMFCOUPLE: NON-BLOCKING IRECV' )
     ENDDO
   
     CALL TRGPLAT(YDGEOMETRY, MY_REGION_NS, MY_REGION_EW, PBUFFAUX=ZACC1, PBUFF=ZBUFF)

     DO INR=1, NPROC-1
       CALL MPL_WAITANY(KREQUEST=IREQ_RECV(1:NPROC-1),KINDEX=KNR,&
          & CDSTRING='CMFCOUPLE: WAIT FOR ANY RECEIVES')
       CALL PE2SET(KNR+1, ISETA, ISETB, ISETW, ISETV)

       CALL TRGPLAT(YDGEOMETRY,ISETA, ISETB, PBUFFAUX=ZBUFFAUX(:,:,KNR),PBUFF=ZBUFF)

     ENDDO

     DO JL=1, 3
       ZBUFFO(:,1,JL) = ZBUFF(JL,:)*0.001_JPRB !m of water
     ENDDO
     IF (ALLOCATED (ZBUFF) ) DEALLOCATE( ZBUFF )
     IF (ALLOCATED (ZBUFFAUX) ) DEALLOCATE( ZBUFFAUX )

   ELSE
     CALL MPL_SEND(ZACC1(:,1:NGPTOT), KDEST=1, &
        & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQ_SEND, &
        & KTAG=1,CDSTRING='CMFCOUPLE: NON-BLOCKING ISEND' )

     CALL MPL_WAIT(KREQUEST=IREQ_SEND,CDSTRING='CMFCOUPLE: WAIT FOR ISENDS')

   ENDIF

   IF (MYPROC <= MIN(NPROC, NPROC_CMF)) THEN

#ifdef UseMPI_CMF
     CALL MPL_BROADCAST(ZBUFFO(:,:,:), KROOT=1, KTAG=100, KCOMM=MPI_COMM_CAMA, CDSTRING='CMFCOUPLE: ZBUFFO')
#endif
     WRITE(NULOUT,*)' CMF_COUPLING: CALLING DRV_PUT & DRV_ADVANCE:',ISTEPADV, NSTEP, TSTEP

    !*  - Must be MYPROC== 1 only, and data is global
     CALL CMF_FORCING_PUT(ZBUFFO(:,:,:))

    !*  Advance model 
    !   -------------
     CALL CMF_DRV_ADVANCE(ISTEPADV)

    !* Get data from Cama-Flood 
    !  -------------------
     IF(NCMF2LAKEC /= 0) THEN
       CALL CMF_FORCING_COM(ZBUFFI(:,:,:))
     ENDIF

     IF (NCMF2LAKEC /= 0) THEN
       WRITE(NULOUT,*) "NCMF2LAKEC can only be 0 but it is",NCMF2LAKEC
       IF (NCMF2LAKEC==1 .OR. NCMF2LAKEC==2) THEN 
         WRITE(NULOUT,*) "CaMa-Flood 2-way coupling is not available"
       ENDIF
       CALL ABOR1('NCMF2LAKEC can only be 0')
     ENDIF
 
   ENDIF 

   CALL MPL_BARRIER()  

  !Reset fluxes
   ZBUFFO(:,:,:) = 0._JPRB  
   ZACC1(:,:) = 0._JPRB
   WRITE(NULOUT,*) "Reset CaMa-Flood flux"

 ENDIF ! End Cama-IFS coupling condition 

 IF (ALLOCATED(ZINST)) DEALLOCATE(ZINST)

 ! Finalize Cama_flood and close files

 IF (NSTEP == NSTOP) THEN
   IF (ALLOCATED (ZBUFFO) ) DEALLOCATE( ZBUFFO )
   IF (ALLOCATED (ZBUFFI) ) DEALLOCATE( ZBUFFI ) 
   IF (ALLOCATED (ZACC0) ) DEALLOCATE( ZACC0 )
   IF (ALLOCATED (ZACC1) ) DEALLOCATE( ZACC1 )
   !* Close Cama-flood output files 
   IF (MYPROC .LE. MIN(NPROC,NPROC_CMF))THEN
     CALL CMF_DRV_END()
   ENDIF 
 ENDIF 
!      ----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CMFCOUPLE',1,ZHOOK_HANDLE)
END SUBROUTINE CMFCOUPLE
