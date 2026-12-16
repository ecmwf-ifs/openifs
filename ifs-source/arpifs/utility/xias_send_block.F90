!SFX_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!SFX_LIC This is part of the SURFEX software governed by the CeCILL-C licence
!SFX_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!SFX_LIC for details. version 1.
SUBROUTINE XIAS_SEND_BLOCK(CDTAG,PFIELD,PFIELD2,PFIELD3)
!!
!!
!!     PURPOSE 
!!     --------
!!
!!     Front-end to XIOS for client models with one dimension for the horizontal 
!!     grid
!!
!!     It copes with client models which process fields by 'blocks'
!!     over the first dimension, and wish to send them by blocks too,
!!     a set of blocks being provided, duly ordered, between two
!!     calendar updates
!!
!!     It gathers field blocks and send them to XIOS, using
!!     xios_send_field, as soon as the field is complete (i.e. enough
!!     blocks have been received, compared to a MODD_XIAS variable)
!!
!!     METHOD :
!!     -------------------- 
!!     
!!     For each new field name received, create an entry in buffer
!!     array and records full MPI-task field size (as known by
!!     Xios). 
!!
!!     For all field names, add the block to the buffer and, if field
!!     is complete, send it to Xios and clears the buffer
!!
!!     EXTERNAL
!!     --------
!!
!!     XIOS LIBRARY
!!
!!
!!     REFERENCE
!!     ---------
!!
!!     XIOS Reference guide - Yann Meurdesoif - 10/10/2014 - 
!!     svn co --r 515 http://forge.ipsl.jussieu.fr/ioserver/svn/XIOS/branchs/xios-1.0 <dir> 
!!     cd <dir>/doc ; ....
!!
!!     AUTHOR
!!     ------
!!
!!     S.Sénési, CNRM
!!
!!     MODIFICATION
!!     --------------
!!
!!     Original    01/2016
!!     02/2017 : add arg OFORRUN
!!     07/2017 D. St-Martin : bugfix for OSIACTIVE (initialization)
!!     11/2017 D. St-Martin : remove OSIACTIVE and OFORRUN
!!     01/2018 D. St-Martin : bugfix for 'once' XIOS field
!!     02/2018 D. St-Martin : check which 3D variables to be sent in inverse order
!!     04/2019 S. Sénési    : simplify a lot 
!!                                - discard field auto-declaration
!!                                - less redundant code between the various field shapes
!!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPIM, JPRB
#ifdef WXIOS
USE MODI_ABOR1_SFX
!
USE MODD_XIAS, ONLY : LXIAS, NBLOCK , NTIMESTEP, LXIAS_INVERT_LEVELS
USE YOMMP0, ONLY : MYPROC
! NBLOCK dans arpege : YOMDIM:NGPBLKS
!
USE XIOS 
#endif
!
!
IMPLICIT NONE
!
! A basic type for handling fields and their buffer
!
TYPE BUF_t
   CHARACTER(LEN=100) :: CLNAME   ! Field name , as for XIOS
   INTEGER(KIND=JPIM) :: ISIZEMAX ! Expected size of the complete field
                                  ! for the whole of the MPI task
   INTEGER(KIND=JPIM) :: ISIZE    ! Current usable size (ie. over received blocks)
   INTEGER(KIND=JPIM) :: INDIM    ! Number of dimensions 
   INTEGER(KIND=JPIM) :: ILEV     ! Size of 2nd dim  (from first call)
   INTEGER(KIND=JPIM) :: ILEV2    ! Size of 3rd dim (from first call)
   LOGICAL            :: L3DLEV   ! .TRUE. if 2nd dim is a vertical dimension
   INTEGER(KIND=JPIM) :: IBLOCK   ! Number of blocks received for current timestep
   INTEGER(KIND=JPIM) :: IFREQ    ! Field's sampling frequency (in timesteps)
   INTEGER(KIND=JPIM) :: IOFFSET  ! Field's sampling offset    (in timesteps)
   REAL(KIND=JPRB), ALLOCATABLE, DIMENSION (:,:,:) :: ZFIELD ! Accumulate received blocks
END TYPE BUF_t
!
!
!   Arguments
!
CHARACTER(LEN=*), INTENT(IN)               :: CDTAG      ! Field name
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:)    :: PFIELD  ! Field data block
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:,:)  :: PFIELD2 ! (or) 2d field data block
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:,:,:):: PFIELD3 ! (or) 3d field data block
!
!  Local variables
!
#ifdef WXIOS
!
INTEGER(KIND=JPIM)             :: ISIZE=1000         ! Initial number of managed field entries 
INTEGER(KIND=JPIM), PARAMETER  :: INCR=100           ! Increment in field entries number when reallocating
INTEGER(KIND=JPIM), PARAMETER  :: IMAXSIZE=10000     ! Max number of field entries
!
TYPE(BUF_t), POINTER                   :: YLF        ! Current buffer entry
TYPE(BUF_t), ALLOCATABLE, TARGET, SAVE :: YLFIELDS(:)! Array of buffer entries
TYPE(BUF_t), ALLOCATABLE               :: YLTEMP(:)  ! id - temporary
! 
INTEGER(KIND=JPIM)      :: I, IL, IEMPTY, IDIM, ITAKE, ILEV, INFIELDS
INTEGER(KIND=JPIM)      :: INSIZE     ! New size of current field, after receiving new block
CHARACTER(LEN=100)      :: CLTAG      ! Field name
CHARACTER(LEN=3)        :: CLSUFFIX   ! Suffix for a Dr Hook label
CHARACTER(LEN=300)      :: CLDOMAIN
CHARACTER(LEN=300)      :: CLGRID
CHARACTER(LEN=300)      :: CLCOMMENT
INTEGER                 :: IFREQOP 
LOGICAL                 :: LLISDEF, LWORK
LOGICAL, SAVE           :: LALLOCATED=.FALSE.
TYPE(XIOS_DURATION)     :: YLFREQ_OP, YLFREQ_OFFSET, YLDUR
INTEGER(KIND=JPIM)      :: ITSS,IFREQOPS, IOFFSETS ! timestep, freq_op and offest values in seconds
TYPE(XIOS_DATE)         :: YLDATE,YLDAT2
CHARACTER(1000)         :: YDUMMY
LOGICAL                 :: L_AT_CURR_TSTEP
!
#endif
!
REAL(KIND=JPHOOK)          :: ZHOOK_HANDLE
REAL(KIND=JPHOOK)          :: ZHOOK_HANDLE2
!
!
IF (LHOOK) CALL DR_HOOK('XIAS_SEND_BLOCK',0,ZHOOK_HANDLE)
!
#ifdef WXIOS
IF (.NOT. LXIAS) THEN
   IF (LHOOK) CALL DR_HOOK('XIAS_SEND_BLOCK',1,ZHOOK_HANDLE)
   RETURN
ENDIF
!
!
CLTAG=TRIM(CDTAG)
!
L_AT_CURR_TSTEP=.TRUE.
!
IF (.NOT. XIOS_FIELD_IS_ACTIVE(CLTAG,L_AT_CURR_TSTEP)) THEN
   IF (LHOOK) CALL DR_HOOK('XIAS_SEND_BLOCK',1,ZHOOK_HANDLE)
   RETURN
ENDIF
!
!$OMP SINGLE
!
!
IF ( .NOT. LALLOCATED) THEN 
   ALLOCATE(YLFIELDS(ISIZE))
   YLFIELDS(:)%CLNAME=''
   YLFIELDS(:)%ILEV=0
   LALLOCATED=.TRUE.
ENDIF
!
!   Search if field is known - a simple loop on the table -
!   probably not much quick ...
!
IL=0
DO I=1,ISIZE
   IF (YLFIELDS(I)%CLNAME == CLTAG) THEN 
      IL=I
      EXIT
   ENDIF
ENDDO
!
IF(IL/=0)THEN
  LWORK=(YLFIELDS(IL)%ILEV==0)
ELSE
  LWORK=.FALSE.
ENDIF
!
! If no block was ever received
IF (IL==0.OR.LWORK) THEN
   !
   ! Field is not yet fully recorded -> ask XIOS if field is known,  and what's its size
   !
   IF (.NOT. XIOS_IS_VALID_FIELD(CLTAG)) THEN
      CALL ABOR1_SFX("XIAS_SEND_BLOCK: FIELD "//TRIM(CLTAG)//&
           &" WASN'T DECLARED TO XIOS IN XML CONFIG FILE")
   ENDIF
   IF ( IL==0 ) THEN 
      !
      ! Find an empty location (index IEMPTY) to record the new field
      !
      IEMPTY=0
      DO I=1,ISIZE
         IF (TRIM(YLFIELDS(I)%CLNAME) == '') THEN 
            IEMPTY=I
            EXIT
         ENDIF
      ENDDO
      IF ( IEMPTY == 0 ) THEN
         ! The fields table is full. Allocate a new one and copy the content
         IF (ISIZE > IMAXSIZE) THEN 
            CALL ABOR1_SFX("XIAS_SEND_BLOCK: MAX BUFFER ENTRIES NUMBER WAS REACHED")
         ENDIF
         ALLOCATE(YLTEMP(ISIZE))
         YLTEMP=YLFIELDS
         DEALLOCATE(YLFIELDS)
         ALLOCATE(YLFIELDS(ISIZE+INCR))
         YLFIELDS(1:ISIZE)=YLTEMP(1:ISIZE)
         DEALLOCATE(YLTEMP)
         YLFIELDS(ISIZE+1:ISIZE+INCR)%CLNAME=''
         YLFIELDS(ISIZE+1:ISIZE+INCR)%ILEV=0
         IEMPTY=ISIZE+1
         ISIZE=ISIZE+INCR
      ENDIF
   ELSE
      IEMPTY=IL
   ENDIF
   !
   ! Record the new field attributes (not its data)
   !
   YLF => YLFIELDS(IEMPTY)
   YLF%CLNAME   =TRIM(CLTAG)
   YLF%L3DLEV = .FALSE.   
   CALL XIOS_IS_DEFINED_FIELD_ATTR(TRIM(CLTAG), grid_ref=LLISDEF)
   ! Logic below should be improved as soon as Xios will allow to query
   ! grid sub-objects, for finding domain id
   IF (LLISDEF)  THEN 
      CALL XIOS_GET_FIELD_ATTR(CLTAG, grid_ref=CLGRID)
      IF (CLGRID(1:4)=='FULL') THEN 
         CLDOMAIN='FULL'
      ELSEIF (CLGRID(1:3)=='SEA') THEN 
         CLDOMAIN='SEA'
      ELSEIF (CLGRID(1:5)=='WATER') THEN 
         CLDOMAIN='WATER'
      ELSEIF (CLGRID(1:6)=='NATURE') THEN 
         CLDOMAIN='NATURE'
      ELSEIF (CLGRID(1:4)=='TOWN') THEN 
         CLDOMAIN='TOWN'
      ELSE
         CALL ABOR1_SFX('XIAS_SEND_BLOCK : GRID '//TRIM(CLGRID)//' FOR FIELD '&
              &//TRIM(CLTAG)//' DOESN T HAVE A VALID PREFIX')
      ENDIF
   ELSE
      CALL ABOR1_SFX('XIAS_SEND_BLOCK : FIELD '//TRIM(CLTAG)//' HAS NO GRID')
   ENDIF

   CALL XIOS_GET_DOMAIN_ATTR(CLDOMAIN, data_ni=IDIM)
   YLF%ISIZEMAX =IDIM
   !
   IF (ALLOCATED(YLF%ZFIELD))THEN
      IF ((YLF%ILEV==0) .AND. (NTIMESTEP==1) .AND. (YLF%IBLOCK==0))  THEN
         DEALLOCATE(YLF%ZFIELD)
      ENDIF
   ENDIF
   !
   INFIELDS=0
   IF (PRESENT(PFIELD)) THEN
      YLF%ILEV=1  ; YLF%ILEV2=1  ; YLF%INDIM=1 ; INFIELDS=INFIELDS+1
   ENDIF
   IF (PRESENT(PFIELD2)) THEN
      YLF%ILEV=SIZE(PFIELD2,2)  ; YLF%ILEV2=1  ; YLF%INDIM=2 ; INFIELDS=INFIELDS+1
      IF (YLF%ILEV == 0) THEN
         ! CALL ABOR1_SFX('XIAS_SEND_BLOCK : CANNOT USE A ZERO-SIZE 2nd DIMENSION FOR FIELD '//CLTAG)
      ENDIF
   ENDIF
   IF (PRESENT(PFIELD3)) THEN
      YLF%ILEV=SIZE(PFIELD3,2)  ; YLF%ILEV2=SIZE(PFIELD3,3)  ; YLF%INDIM=3 ; INFIELDS=INFIELDS+1
      IF (YLF%ILEV == 0) THEN
         ! CALL ABOR1_SFX('XIAS_SEND_BLOCK : CANNOT USE A ZERO-SIZE 2nd DIMENSION FOR FIELD '//CLTAG)
      ENDIF
      IF (YLF%ILEV2 == 0) THEN
         ! CALL ABOR1_SFX('XIAS_SEND_BLOCK : CANNOT USE A ZERO-SIZE 3rd DIMENSION FOR FIELD '//CLTAG)
      ENDIF
   ENDIF
   !
   IF (INFIELDS == 1 ) THEN
      ALLOCATE(YLF%ZFIELD(YLF%ISIZEMAX,YLF%ILEV,YLF%ILEV2))
      YLF%ISIZE    =0
      YLF%IBLOCK   =0
   ELSE
      CALL ABOR1_SFX('XIAS_SEND_BLOCK : TOO FEW OR TOO MANY PFIELDx ARGS FOR '//CLTAG)
   ENDIF

   ! Determine if a dimension of the field is klev or klev_half, for triggering inversion
   ! This is adhoc, but should be removed once Xios filter 'inverses_axis' will 
   ! correctlty invert also coordinate values and bounds
   IF (INDEX(CLGRID, "klev") > 0) THEN
      YLF%L3DLEV = .TRUE.
   ENDIF

   !
   ! Convert timestep to seconds
   !
   CALL XIOS_GET_START_DATE(YLDATE)
   ITSS=XIOS_DATE_CONVERT_TO_SECONDS(YLDATE+XIOS_TIMESTEP) - XIOS_DATE_CONVERT_TO_SECONDS(YLDATE)
   !
   ! Compute IFREQ :the number of timesteps corresponding to field's freq_op
   !
   YLF%IFREQ=1
   CALL XIOS_IS_DEFINED_FIELD_ATTR(CLTAG, freq_op=LLISDEF)
   IF (LLISDEF) THEN 
      CALL XIOS_GET_FIELD_ATTR(CLTAG,freq_op=YLFREQ_OP)
      ! Convert freq_op to seconds
      IFREQOPS=XIOS_DATE_CONVERT_TO_SECONDS(YLDATE+YLFREQ_OP) - XIOS_DATE_CONVERT_TO_SECONDS(YLDATE)
      ! And then to timesteps
      YLF%IFREQ=INT(IFREQOPS/ITSS)
   ENDIF
   ! 
   ! Compute IOFFSET :the sampling offset (in number of timesteps)
   !
   YLF%IOFFSET=0 
   CALL XIOS_IS_DEFINED_FIELD_ATTR(CLTAG, freq_offset=LLISDEF)
   IF (LLISDEF) THEN 
      CALL XIOS_GET_FIELD_ATTR(CLTAG,freq_offset=YLFREQ_OFFSET)
      ! Convert offset to seconds
      IOFFSETS=XIOS_DATE_CONVERT_TO_SECONDS(YLDATE+YLFREQ_OFFSET) - XIOS_DATE_CONVERT_TO_SECONDS(YLDATE)
      ! And then to timesteps
      YLF%IOFFSET=INT(IOFFSETS/ITSS)
   ENDIF
!
ELSE
!
   YLF => YLFIELDS(IL)
!
ENDIF
!
!  NO XIAS_SEND_FIELD AT NTIMESTEP=0 (SEND NOT TAKEN INTO ACCOUNT BY XIOS)
!  => BUGFIX FIELD WITH OPERATION='ONCE' BECAUSE FIELD IS NOT SEND LATER)
!
IF (NTIMESTEP /= 0 .AND. MOD(NTIMESTEP,YLF%IFREQ)==YLF%IOFFSET)   THEN
   !
   !  Get size of new data
   !
   IF (YLF%INDIM ==1 ) THEN
      ITAKE=SIZE(PFIELD)   ; CLSUFFIX='2D_'
   ENDIF
   IF (YLF%INDIM ==2 ) THEN
      ITAKE=SIZE(PFIELD2,1); CLSUFFIX='3D_'
   ENDIF
   IF (YLF%INDIM ==3 ) THEN
      ITAKE=SIZE(PFIELD3,1); CLSUFFIX='4D_'
   ENDIF
   YLF%IBLOCK=YLF%IBLOCK+1
   INSIZE=YLF%ISIZE + ITAKE
   !
   !  On last block, put a ceiling on new data size w.r.t. all-blocks size
   !
   IF (INSIZE > YLF%ISIZEMAX) THEN 
      IF (YLF%IBLOCK .NE. NBLOCK) THEN
         write(0,*) "overflow for"//trim(cltag),YLF%IBLOCK,NBLOCK,INSIZE,YLF%ISIZEMAX
         call flush(0)
         CALL ABOR1_SFX("XIAS_SEND_BLOCK: FIELD "//TRIM(CLTAG)//&
              " OVERFLOWS - CHECK ITS DECLARATION TO XIOS (MAYBE TWO INCONSISTENT DECLARATIONS ?)")
      ENDIF
      INSIZE=YLF%ISIZEMAX
      ITAKE=INSIZE-YLF%ISIZE
   ENDIF
   !
   ! Add the block data to the field buffer 
   !
   IF (YLF%INDIM ==1 ) YLF%ZFIELD(YLF%ISIZE+1:INSIZE,1,1)=PFIELD(1:ITAKE)
   IF (YLF%INDIM ==2 ) YLF%ZFIELD(YLF%ISIZE+1:INSIZE,:,1)=PFIELD2(1:ITAKE,:)
   IF (YLF%INDIM ==3 ) YLF%ZFIELD(YLF%ISIZE+1:INSIZE,:,:)=PFIELD3(1:ITAKE,:,:)
   YLF%ISIZE=INSIZE
   !
   ! Send the field if it is complete (include case NBLOCK==0)
   !
   IF (YLF%IBLOCK==NBLOCK) THEN
      !call SFX_XIOS_PRINT("block - Sending "//trim(clsuffix)//trim(cltag),NTIMESTEP)
      IF (LHOOK) CALL DR_HOOK('XIAS_SEND_FIELD_'//CLSUFFIX,0,ZHOOK_HANDLE2)
      IF (YLF%INDIM ==1 ) THEN
         CALL XIOS_SEND_FIELD(CLTAG,YLF%ZFIELD(:,1,1))
      ELSEIF (LXIAS_INVERT_LEVELS  .AND. YLF%L3DLEV ) THEN
         IF (YLF%INDIM ==2 ) THEN
            CALL XIOS_SEND_FIELD(CLTAG,YLF%ZFIELD(:,YLF%ILEV:1:-1,1))
         ELSEIF (YLF%INDIM ==3 ) THEN
            CALL XIOS_SEND_FIELD(CLTAG,YLF%ZFIELD(:,YLF%ILEV:1:-1,:))
         ENDIF
      ELSE
         IF (YLF%INDIM ==2 ) THEN
            CALL XIOS_SEND_FIELD(CLTAG,YLF%ZFIELD(:,:,1))
         ELSEIF (YLF%INDIM ==3 ) THEN
            CALL XIOS_SEND_FIELD(CLTAG,YLF%ZFIELD(:,:,:))
         ENDIF
      ENDIF
      IF (LHOOK) CALL DR_HOOK('XIAS_SEND_FIELD_'//CLSUFFIX,1,ZHOOK_HANDLE2)
      YLF%IBLOCK=0
      YLF%ISIZE=0
      !DEALLOCATE(YLF%ZFIELD)  -> No : rather keep it for next timestep
   ENDIF
ENDIF
!
!$OMP END SINGLE
#endif
IF (LHOOK) CALL DR_HOOK('XIAS_SEND_BLOCK',1,ZHOOK_HANDLE)
END SUBROUTINE XIAS_SEND_BLOCK
