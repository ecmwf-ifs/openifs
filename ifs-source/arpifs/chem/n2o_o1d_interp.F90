! (C) Copyright 2009- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE N2O_O1D_INTERP(YGFL,PJ_VAL,PRSF1,PO1D_MMR)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** Surface boundary conditions for CH4 as a function of latitude
!*** Note: currently no seasonal cycle nor annual changes are implemented
!
!--------------------------------------------------------------------------
!
!
!**   INTERFACE.
!     ----------
!          *N2O_O1D_INTERP  IS CALLED FROM *CHEM_N2O*.

! INPUTS:
! -------
! PJ_VAL              : N2O and O3 Photolysis rate           
! PRSF1               : Midlevel pressure
!
!
! OUTPUTS:
! -------
! PTENCH4 (KLON)   : O1D_MMR based on full-BASCOE simulation
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2015-05-01



USE PARKIND1 , ONLY : JPIM, JPRB
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TYPE_GFLD),INTENT(IN)  :: YGFL
REAL(KIND=JPRB),INTENT(IN)  :: PJ_VAL(2)       ! N2O and O3_O1D photolysis 
REAL(KIND=JPRB),INTENT(IN)  :: PRSF1           ! Pressure
REAL(KIND=JPRB),INTENT(OUT) :: PO1D_MMR       ! Conc

! * LOCAL 
REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM), PARAMETER :: J_NJN2O = 10
INTEGER(KIND=JPIM), PARAMETER :: J_NJO3  = 10
INTEGER(KIND=JPIM), PARAMETER :: J_NPRES = 13
REAL(KIND=JPRB),PARAMETER, DIMENSION(J_NPRES,J_NJN2O)  :: ZO1D_PARAM_2D=RESHAPE((/&
& 2.962E-17_JPRB, 1.863E-17_JPRB, 1.576E-17_JPRB, 1.338E-17_JPRB, 1.264E-17_JPRB, 1.230E-17_JPRB, 1.14804E-17_JPRB, 9.819E-18_JPRB, 5.953E-18_JPRB, 3.421E-18_JPRB , 2.28E-19_JPRB, &
& 1.62E-20_JPRB, 4.75E-21_JPRB ,&
& 2.405E-15_JPRB, 1.501E-15_JPRB, 1.105E-15_JPRB, 8.104E-16_JPRB, 6.325E-16_JPRB, 4.724E-16_JPRB, 2.63643E-16_JPRB, 1.559E-16_JPRB, 7.529E-17_JPRB, 2.304E-17_JPRB, 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 4.121E-15_JPRB, 3.004E-15_JPRB, 2.205E-15_JPRB, 1.574E-15_JPRB, 1.204E-15_JPRB, 8.253E-16_JPRB, 5.19943E-16_JPRB, 2.977E-16_JPRB, 1.395E-16_JPRB, 0.0_JPRB , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 5.957E-15_JPRB, 4.711E-15_JPRB, 3.496E-15_JPRB, 2.529E-15_JPRB, 1.848E-15_JPRB, 1.337E-15_JPRB, 8.27981E-16_JPRB, 4.916E-16_JPRB, 0.00000_JPRB, 0.000_JPRB , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 7.893E-15_JPRB, 6.596E-15_JPRB, 5.072E-15_JPRB, 3.721E-15_JPRB, 2.679E-15_JPRB, 1.989E-15_JPRB, 1.26876E-15_JPRB, 7.304E-16_JPRB, 0.00000_JPRB, 0.000_JPRB , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 9.711E-15_JPRB, 8.556E-15_JPRB, 6.862E-15_JPRB, 5.035E-15_JPRB, 3.792E-15_JPRB, 2.874E-15_JPRB, 1.89136E-15_JPRB, 0.00000_JPRB  , 0.00000_JPRB, 0.000_JPRB , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 1.126E-14_JPRB, 1.008E-14_JPRB, 8.384E-15_JPRB, 6.545E-15_JPRB, 5.122E-15_JPRB, 3.999E-15_JPRB, 2.43533E-15_JPRB, 0.00000_JPRB  , 0.00000_JPRB, 0.000_JPRB , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 1.252E-14_JPRB, 1.128E-14_JPRB, 9.639E-15_JPRB, 7.886E-15_JPRB, 6.467E-15_JPRB, 5.058E-15_JPRB,  0.00000_JPRB, 0.00000_JPRB , 0.00000_JPRB , 0.00000_JPRB  , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 1.319E-14_JPRB, 1.212E-14_JPRB, 1.054E-14_JPRB, 8.956E-15_JPRB, 7.424E-15_JPRB,   0.00000_JPRB,  0.00000_JPRB, 0.00000_JPRB , 0.00000_JPRB , 0.00000_JPRB  , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB ,&
& 1.293E-14_JPRB, 1.276E-14_JPRB, 1.120E-14_JPRB, 9.402E-15_JPRB, 0.000_JPRB    ,   0.00000_JPRB,  0.00000_JPRB, 0.00000_JPRB , 0.00000_JPRB , 0.00000_JPRB  , 0.0_JPRB, 0.0_JPRB, 0.0_JPRB /),&
& (/J_NPRES,J_NJN2O/))

REAL(KIND=JPRB),PARAMETER, DIMENSION(J_NPRES,J_NJO3)  :: ZO3_O1D_PARAM_2D=RESHAPE((/&
&  2.767E-17_JPRB, 1.786E-17_JPRB, 1.667E-17_JPRB, 1.719E-17_JPRB, 2.054E-17_JPRB, 2.662E-17_JPRB, 3.721E-17_JPRB, 3.898E-17_JPRB, 2.828E-17_JPRB, 4.311E-18_JPRB, 2.28176E-19_JPRB, &
&  1.62E-20_JPRB,  4.75100E-21_JPRB ,&
&  2.338E-15_JPRB, 1.581E-15_JPRB, 1.334E-15_JPRB, 1.202E-15_JPRB, 1.212E-15_JPRB, 9.647E-16_JPRB, 7.995E-16_JPRB, 5.434E-16_JPRB,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  4.323E-15_JPRB, 3.280E-15_JPRB, 2.837E-15_JPRB, 2.605E-15_JPRB, 2.330E-15_JPRB, 2.122E-15_JPRB, 1.721E-15_JPRB, 0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  5.815E-15_JPRB, 4.786E-15_JPRB, 4.265E-15_JPRB, 3.920E-15_JPRB, 3.516E-15_JPRB, 3.202E-15_JPRB, 2.361E-15_JPRB, 0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  7.061E-15_JPRB, 6.205E-15_JPRB, 5.633E-15_JPRB, 5.106E-15_JPRB, 4.649E-15_JPRB, 4.172E-15_JPRB, 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  8.195E-15_JPRB, 7.534E-15_JPRB, 6.966E-15_JPRB, 6.254E-15_JPRB, 5.693E-15_JPRB, 5.012E-15_JPRB, 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  9.192E-15_JPRB, 8.765E-15_JPRB, 8.094E-15_JPRB, 7.332E-15_JPRB, 6.664E-15_JPRB, 5.360E-15_JPRB, 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  1.024E-14_JPRB, 9.941E-15_JPRB, 9.210E-15_JPRB, 8.334E-15_JPRB, 7.386E-15_JPRB, 0.000_JPRB    , 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  1.150E-14_JPRB, 1.127E-14_JPRB, 1.041E-14_JPRB, 9.144E-15_JPRB, 0.000_JPRB    , 0.000_JPRB    , 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB ,&
&  1.241E-14_JPRB, 1.253E-14_JPRB, 1.121E-14_JPRB, 0.000_JPRB    , 0.000_JPRB    , 0.000_JPRB    , 0.00000_JPRB,   0.00000_JPRB  ,0.0_JPRB, 0.00_JPRB,0.00_JPRB, 0.00000_JPRB,  0.00000_JPRB/),&
&  (/J_NPRES,J_NJO3/))
  
! use either J_N2O or J_O3_O1D as proxy for O1D
INTEGER(KIND=JPIM), PARAMETER :: IMODE = 2

REAL(KIND=JPRB),PARAMETER,DIMENSION(J_NJN2O) :: ZJN2O_PARAM=(/&
& 0.00000_JPRB, 6.50000E-08_JPRB, 1.30000E-07_JPRB, 1.95000E-07_JPRB, 2.60000E-07_JPRB, 3.25000E-07_JPRB, 3.90000E-07_JPRB, 4.55000E-07_JPRB, 5.20000E-07_JPRB, 5.850E-07_JPRB /)
REAL(KIND=JPRB),PARAMETER,DIMENSION(J_NJO3) :: ZJO3_PARAM=(/ & 
& 0.0_JPRB ,  0.0008_JPRB ,  0.0016_JPRB  , 0.0024_JPRB  , 0.0032_JPRB,  0.004_JPRB  , 0.0048_JPRB ,  0.0056_JPRB ,  0.0064_JPRB ,  0.0072_JPRB /)
      
REAL(KIND=JPRB),PARAMETER,DIMENSION(J_NPRES) :: ZPRES_PARAM=(/&
& 10.0_JPRB, 30.0_JPRB,  50.0_JPRB,  80.0_JPRB,  120.0_JPRB,  180.0_JPRB,  300.0_JPRB,  500.0_JPRB,  1000.0_JPRB,  2000.0_JPRB, 5000.0_JPRB, 1E4_JPRB, 1.2E5_JPRB /)



! * counters
INTEGER(KIND=JPIM) :: JLEV,JLEVM,JN2O,JN2OM,JO3,JO3M
REAL(KIND=JPRB)    :: ZPFRAC,ZJFRAC

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('N2O_O1D_INTERP',0,ZHOOK_HANDLE )

ASSOCIATE(YCHEM=>YGFL%YCHEM)
!-----------------------------------------------------------------------
!  Prepare pressure interpolations: find the index jlev to use in O1D table
!-----------------------------------------------------------------------
      JLEV = 1
      DO WHILE( ZPRES_PARAM(JLEV) < PRSF1 )
         JLEV = JLEV + 1
      ENDDO
!-----------------------------------------------------------------------
!  Find interpolation weights
!-----------------------------------------------------------------------
      JLEVM=JLEV-1
      IF (JLEVM == 0 ) THEN 
        ZPFRAC = 1.0_JPRB
        JLEVM = 1
      ELSE
        ZPFRAC=(PRSF1-ZPRES_PARAM(JLEVM)) / (ZPRES_PARAM(JLEV)-ZPRES_PARAM(JLEVM))
      ENDIF

    IF (IMODE == 1) THEN
!-----------------------------------------------------------------------
!  Prepare J N2O interpolations: find the index jN2O to use in O1D table
!-----------------------------------------------------------------------
      JN2O = 1
      DO WHILE( ZJN2O_PARAM(JN2O) < PJ_VAL(1) .AND. JN2O < J_NJN2O )
         JN2O = JN2O + 1
      ENDDO

!-----------------------------------------------------------------------
!  Find interpolation weights
!-----------------------------------------------------------------------

      JN2OM=JN2O-1
      IF (JN2OM == 0 ) THEN 
        ZJFRAC = 1.0_JPRB
        JN2OM = 1
      ELSE
        ZJFRAC=(PJ_VAL(1)-ZJN2O_PARAM(JN2OM)) / (ZJN2O_PARAM(JN2O)-ZJN2O_PARAM(JN2OM))
      ENDIF


!-----------------------------------------------------------------------
!  Bilinear horizontal interp.
!-----------------------------------------------------------------------
      PO1D_MMR =      (1._JPRB-ZPFRAC) * (1._JPRB-ZJFRAC) * ZO1D_PARAM_2D(JLEVM,JN2OM)&
     &              +     ZPFRAC  * (1._JPRB-ZJFRAC) * ZO1D_PARAM_2D(JLEV ,JN2OM)&
     &              + (1._JPRB-ZPFRAC) *     ZJFRAC  * ZO1D_PARAM_2D(JLEVM,JN2O )&
     &              +     ZPFRAC  *     ZJFRAC  * ZO1D_PARAM_2D(JLEV ,JN2O )

    ELSEIF (IMODE == 2) THEN
    
!-----------------------------------------------------------------------
!  Prepare J O3 interpolations: find the index jN2O to use in O1D table
!-----------------------------------------------------------------------
      JO3 = 1
      DO WHILE( ZJO3_PARAM(JO3) < PJ_VAL(2) .AND. JO3 < J_NJO3 )
         JO3 = JO3 + 1
      ENDDO

!-----------------------------------------------------------------------
!  Find interpolation weights
!-----------------------------------------------------------------------

      JO3M=JO3-1
      IF (JO3M == 0 ) THEN 
        ZJFRAC = 1.0_JPRB
        JO3M = 1
      ELSE
        ZJFRAC=(PJ_VAL(2)-ZJO3_PARAM(JO3M)) / (ZJO3_PARAM(JO3)-ZJO3_PARAM(JO3M))
      ENDIF


!-----------------------------------------------------------------------
!  Bilinear horizontal interp.
!-----------------------------------------------------------------------
      PO1D_MMR =      (1._JPRB-ZPFRAC) * (1._JPRB-ZJFRAC) * ZO3_O1D_PARAM_2D(JLEVM,JO3M)&
     &              +     ZPFRAC  * (1._JPRB-ZJFRAC) * ZO3_O1D_PARAM_2D(JLEV ,JO3M)&
     &              + (1._JPRB-ZPFRAC) *     ZJFRAC  * ZO3_O1D_PARAM_2D(JLEVM,JO3 )&
     &              +     ZPFRAC  *     ZJFRAC  * ZO3_O1D_PARAM_2D(JLEV ,JO3 )

    ENDIF




END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('N2O_O1D_INTERP',1,ZHOOK_HANDLE )
END SUBROUTINE N2O_O1D_INTERP

