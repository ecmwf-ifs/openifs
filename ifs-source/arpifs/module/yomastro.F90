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

MODULE YOMASTRO

USE PARKIND1, ONLY : JPIM, JPRD
USE YOMLUN,   ONLY : NULOUT
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

SAVE

! ----------------------------------------------------------------------
! ASTRONOMICAL QUANTITIES FOR SOLAR ECLIPSE COMPUTATIONS.
!
! Author: Philippe Lopez, ECMWF, April 2024.
! ----------------------------------------------------------------------
!
!**** VSOP87 coefficients are used for computing orbital variables of a given celestial body.
! The full version of VSOP87 described in Bretagnon and Francou (1988) is used here.
! According to VSOP87, a given orbital variable V[k] is computed as
!
!          V[k] = sum_j( sum_i(A[i,j,k] * cos(B[i,j,k] + C[i,j,k] * tau)) * tau**j )
!
! where tau is the dynamical time difference from the J2000 reference epoch [in decimal centuries].
! Here, three variables are considered:
!     L = Sun's ecliptic longitude; B = Sun's ecliptic latitude; R = Sun's distance to Earth.
!
! NVSOP87_PARAM -  Number of astronomical variables included in VSOP87 file (currently 3).
! LVSOP87_PARAM -  Switch for selecting which variable(s) (e.g., L, B, R) will actually be used [k].
! NVALS_VSOP87  -  Array of numbers of (A,B,C) triplets contained in VSOP87 coefficient files [j,k].
! RA_VSOP87     -  Array of A terms in VSOP87 coefficient files [i,j,k].
! RB_VSOP87     -  Array of B terms in VSOP87 coefficient files [i,j,k].
! RC_VSOP87     -  Array of C terms in VSOP87 coefficient files [i,j,k].
!
!
!**** The ELP-MPPO2 method of Chapront and Francou (2003) is used for computing Moon orbital parameters. 
!
! NMAX1_ELPM002 - Number of Main Problem coefficients used in ELP-MPPO2 solutions (for Moon).
! NMAX1_ELPM002 - Number of Perturbation coefficients used in ELP-MPPO2 solutions (for Moon).
!
! Note: Subroutines are based on Chapront & Francou's original Fortran 77 code, with 
!       some slight modifications. 
!
!
!**** Other Sun, Moon and Earth-related output variables and constants:
! 
! LON_ME       -  Sub-lunar point geographic longitude [deg].
! LAT_ME       -  Sub-lunar point geographic latitude  [deg].
! LON_SE       -  Sub-solar point geographic longitude [deg].
! LAT_SE       -  Sub-solar point geographic latitude  [deg].
! DIST_EM      -  Earth-Moon distance [km].
! DIST_ES      -  Earth-Sun distance  [km].
! DIST_MS      -  Moon-Sun distance   [km].
! RSUN_MEAN    -  Sun's mean radius   [km].
! RMOON_MEAN   -  Moon's mean radius  [km].
!
! -------------------------------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: NVSOP87_PARAM = 3
INTEGER(KIND=JPIM), PARAMETER :: NMAX1_ELPM002 = 2645, NMAX2_ELPM002 = 33256

TYPE :: TASTRO

! VSPO87 variables.
LOGICAL, DIMENSION(NVSOP87_PARAM) :: LVSOP87_PARAM
INTEGER(KIND=JPIM), DIMENSION(6,NVSOP87_PARAM) :: NVALS_VSOP87
REAL(KIND=JPRD), DIMENSION(854,6,NVSOP87_PARAM) :: RA_VSOP87, RB_VSOP87, RC_VSOP87
REAL(KIND=JPRD), DIMENSION(NVSOP87_PARAM) :: SCALING_VSOP87

! ELP-MPP02 variables.
INTEGER(KIND=JPIM) :: KCOR    ! (Correction_method for constants: 0=LLR or 1=DE405)
INTEGER(KIND=JPIM) :: NMPB(3,3), NPER(3,0:3,3)
REAL(KIND=JPRD) :: DELNU, DELE, DELG, DELNP, DELEP, DTASM, AM
REAL(KIND=JPRD) :: P1, P2, P3, P4, P5, Q1, Q2, Q3, Q4, Q5
REAL(KIND=JPRD) :: W(3,0:4)
REAL(KIND=JPRD) :: ZETA(0:4)
REAL(KIND=JPRD) :: DEL(4,0:4) 
REAL(KIND=JPRD) :: P(8,0:4)
REAL(KIND=JPRD) :: CMPB(NMAX1_ELPM002), FMPB(0:4,NMAX1_ELPM002)
REAL(KIND=JPRD) :: CPER(NMAX2_ELPM002), FPER(0:4,NMAX2_ELPM002)
REAL(KIND=JPRD) :: XYZ(6)
REAL(KIND=JPRD) :: LBR(3)
LOGICAL :: LCOMPUTE_XYZ

! Output astronomical variables.
REAL(KIND=JPRD) :: LON_ME
REAL(KIND=JPRD) :: LAT_ME
REAL(KIND=JPRD) :: LON_SE
REAL(KIND=JPRD) :: LAT_SE
REAL(KIND=JPRD) :: DIST_EM
REAL(KIND=JPRD) :: DIST_ES
REAL(KIND=JPRD) :: DIST_MS
REAL(KIND=JPRD) :: RSUN_MEAN
REAL(KIND=JPRD) :: RMOON_MEAN

CONTAINS
  PROCEDURE :: READ_VSOP87
  PROCEDURE :: INIT_ELPMPP02
  PROCEDURE :: READ_ELPMPP02
  PROCEDURE :: EVAL_ELPMPP02

END TYPE TASTRO

!*******
CONTAINS
!*******

!=============================================================================

SUBROUTINE READ_VSOP87(SELF, CDVERSION)

!-----------------------------------------------------------------------------
! Input:
!
!  CDVERSION : Version ('A','B','C','D' or 'E') of VSOP87 file to be used.
!              Version D is used here to get Sun's longitude, latitude and 
!              distance to Earth w.r.t. the mean ecliptic and equinox of date.
!
! Outputs:
!   
!  Coefficients for computation of rectangular or spherical coordinates
!  (stored in YASTRO).
!  Actual computations are currently done in subroutine COMPUTE_ASTRONOMY.
!
! Reference:
!
!  See Bretagnon and Francou (1988).
!
!-----------------------------------------------------------------------------

IMPLICIT NONE

CLASS(TASTRO), INTENT(INOUT) :: SELF
CHARACTER*1,   INTENT(IN)    :: CDVERSION

!-------------------------------------------------------------

INTEGER(KIND=JPIM) :: I, II, J, IK, IUNIT, JNLINES, JSTAT

REAL(KIND=JPRD), PARAMETER :: RPI = 2.0_JPRD * ASIN(1.0_JPRD)
REAL(KIND=JPHOOK)  :: ZASTRO_UNIT, Z180PI

CHARACTER :: CLFILE_VSOP87*200, CLVAR*1, CLVAR_PREV*1

LOGICAL :: LLPRINT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOMASTRO:READ_VSOP87',0,ZHOOK_HANDLE)

LLPRINT = .TRUE.

ZASTRO_UNIT = 149597870.7_JPRD  ! 1 astronomical unit in km.
Z180PI = 180._JPRD / RPI

! Read VSOP87 coefficients from file (only done at the first time step of the forecast).

! Decide which astronomical variables will be used from the input VSOP87 file.
! Here, three variables (L, B, R) are available to compute Sun's position:
!   L = Ecliptic longitude; B = Ecliptic latitude; R = Distance to Earth.
SELF%LVSOP87_PARAM = (/.TRUE., .TRUE., .TRUE./)

! Initializations.
SELF%NVALS_VSOP87(:,:) = 0
SELF%RA_VSOP87(:,:,:) = 0.0_JPRD
SELF%RB_VSOP87(:,:,:) = 0.0_JPRD
SELF%RC_VSOP87(:,:,:) = 0.0_JPRD

WRITE(NULOUT,*)

SELECT CASE (CDVERSION)
  CASE ("A","C","E")
    SELF%SCALING_VSOP87(1:3) = ZASTRO_UNIT
  CASE ("B","D")
    SELF%SCALING_VSOP87(1:2) = Z180PI
    SELF%SCALING_VSOP87(3)   = ZASTRO_UNIT
  CASE DEFAULT
    CALL ABOR1('Error: YOMASTRO%READ_VSOP87: Unknown VSOP87 version: '//CDVERSION)
END SELECT  

CLFILE_VSOP87 = 'VSOP87'//CDVERSION//'_coeffs_earth.dat'
WRITE(NULOUT,'(A)') 'Reading coefficients (version '//CDVERSION//') from '//CLFILE_VSOP87
IUNIT = 10
CLVAR_PREV = 'X'
IK = 0
OPEN(IUNIT,FILE=CLFILE_VSOP87,FORM='FORMATTED')
DO
  READ(IUNIT,*,IOSTAT=JSTAT) CLVAR, J, JNLINES
  IF (JSTAT /= 0) EXIT 
  J = J + 1
  IF (CLVAR /= CLVAR_PREV) IK = IK + 1
  SELF%NVALS_VSOP87(J,IK) = JNLINES
  DO I = 1, JNLINES
    READ(IUNIT,*,IOSTAT=JSTAT) II, SELF%RA_VSOP87(I,J,IK), SELF%RB_VSOP87(I,J,IK), SELF%RC_VSOP87(I,J,IK)
    IF (JSTAT /= 0) EXIT 
  ENDDO
  CLVAR_PREV = CLVAR
ENDDO
CLOSE(IUNIT)

IF (LLPRINT) THEN
  WRITE(NULOUT,'(A,3(1X,L1))')    '  LVSOP87_PARAM =', SELF%LVSOP87_PARAM
  WRITE(NULOUT,'(A,2(1X,I4))')    '  Min/Max NVALS_VSOP87 =', MINVAL(SELF%NVALS_VSOP87), MAXVAL(SELF%NVALS_VSOP87)
  WRITE(NULOUT,'(A,2(1X,F15.0))') '  Min/Max RA_VSOP87 =', MINVAL(SELF%RA_VSOP87), MAXVAL(SELF%RA_VSOP87)
  WRITE(NULOUT,'(A,2(1X,F15.7))') '  Min/Max RB_VSOP87 =', MINVAL(SELF%RB_VSOP87), MAXVAL(SELF%RB_VSOP87)
  WRITE(NULOUT,'(A,2(1X,F15.7))') '  Min/Max RC_VSOP87 =', MINVAL(SELF%RC_VSOP87), MAXVAL(SELF%RC_VSOP87)
ENDIF

IF (LHOOK) CALL DR_HOOK('YOMASTRO:READ_VSOP87',1,ZHOOK_HANDLE)
END SUBROUTINE READ_VSOP87

!=======================================================================

SUBROUTINE INIT_ELPMPP02(SELF)

!-----------------------------------------------------------------------
!
!     Ref: JCGF0206
!
! --- OBJECT -----------------------------------------------------------
!
!     Initialization of the constants and parameters used for the 
!     evaluation of the ELP/MPP02 series.
!
! --- INPUT ------------------------------------------------------------
!
!     kcor  : Index of correction method for constants (integer).
!
! --- OUTPUT -----------------------------------------------------------
!
!     Set of constants of ELPMPP02 solution (TASTRO derived type).
!
! --- REMARKS ----------------------------------------------------------
!
!     The nominal values of some constants have to be corrected.
!     There are 2 sets of corrections. The corresponding choice is 
!     marked by the parameter 'kcor' (used in INITIAL).
!     kcor=0, the constants are fitted to LLR observations provided 
!             from 1970 to 2001; it is the default value;
!     kcor=1, the constants are fitted to DE405 ephemeris over one 
!             century (1950-1960); the lunar angles W1, W2, W3 receive 
!             also additive corrections to the secular coefficients.
! 
! --- NOTATIONS --------------------------------------------------------
!
!     Moon elements (polynomials coefficients until order 4):
!     w(1,0:4)  : mean longitude of the Moon                        (W1)
!     w(2,0:4)  : mean longitude of the lunar perigee               (W2)
!     w(3,0:4)  : mean longitude of the lunar ascending node        (W3)
!     zeta(0:4) : mean longitude of the Moon + precession        (W1+pt)
!                 p is the precession rate and t is the time
!
!     Earth-Moon (EMB) elements (polynomials coefficients until order 4):
!     eart(0:4) : mean longitude of EMB                             (Te)
!     peri(0:4) : mean longitude of the perihelion of EMB          (Pip)
!
!     Delaunay arguments (polynomials coefficients until order 4):
!     del(1,0:4): D  =  W1 - Te + 180 degrees                        (D)
!     del(2,0:4): F  =  W1 - W3                                      (F)
!     del(3,0:4): l  =  W1 - W2   mean anomaly of the Moon           (l)
!     del(4,0:4): l' =  Te - Pip  mean anomaly of EMB               (l')
!
!     Planetary arguments (mean longitudes at J2000 and mean motions):
!     p(1,0:1)  : mean longitude of Mercury
!     p(2,0:1)  : mean longitude of Venus
!     p(3,0:1)  : mean longitude of EMB (eart(0:1))
!     p(4,0:1)  : mean longitude of Mars 
!     p(5,0:1)  : mean longitude of Jupiter
!     p(6,0:1)  : mean longitude of Saturn
!     p(7,0:1)  : mean longitude of Uranus
!     p(8,0:1)  : mean longitude elpmpp02.txtof Neptune
!
!     Moon constants:
!     nu        : mean motion of the Moon (W1(1,1))                 (Nu)
!     g         : half coefficient of sin(F) in latitude         (Gamma)
!     e         : half coefficient of sin(l) in longitude            (E)
!     np        : mean motion of EMB (eart(1))                      (n')
!     ep        : eccentricity of EMB                               (e')
!     alpha     : Ratio of the semi-major axis (Moon / EMB)
!     am        : Ratio of the mean motions (EMB / Moon)
!     dtasm     : (2*alpha) / (3*am)     
!
!     Corrections to the constants Nu, Gamma, E, n', e':
!     delnu     : to the mean motion of the Moon 
!     delg      : to the half coefficient of sin(F) in latitude
!     dele      : to the half coefficient of sin(l) in longitude
!     delnp     : to the mean motion of EMB 
!     delep     : to the eccentricity of EMB
!
!     Precession of the longitude of the ascending node of the mean 
!     ecliptic of date on fixed ecliptic J2000:
!     pi(i=1,5) : sine coefficients
!     qi(i=1,5) : cosine coefficients
!
! --- Declarations -----------------------------------------------------

IMPLICIT NONE

CLASS(TASTRO), INTENT(INOUT) :: SELF

!-------------------------------------------------------------

INTEGER(KIND=JPIM) :: I, J, JK

REAL(KIND=JPRD), PARAMETER :: RPI = 2.0_JPRD * ASIN(1.0_JPRD)
REAL(KIND=JPRD), PARAMETER :: RAD = 648000._JPRD / RPI, RDEG = RPI / 180._JPRD

REAL(KIND=JPRD) :: ZDPREC, ZALPHA, ZXA
REAL(KIND=JPRD) :: ZDW1_0, ZDW2_0, ZDW3_0, ZDEART_0, ZDPERI, ZDW1_1, ZDGAM
REAL(KIND=JPRD) :: ZDE, ZDEART_1, ZDEP, ZDW2_1, ZDW3_1, ZDW1_2
REAL(KIND=JPRD) :: ZX2, ZX3, ZY2, ZY3
REAL(KIND=JPRD) :: ZD21, ZD22, ZD23, ZD24, ZD25, ZD31, ZD32, ZD33, ZD34, ZD35
REAL(KIND=JPRD) :: ZCW2_1, ZCW3_1 

REAL(KIND=JPRD) :: ZEART(0:4), ZPERI(0:4)
REAL(KIND=JPRD) :: ZBP(5,2)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

DATA ZBP/+0.311079095D00, -0.4482398D-2, &
     &   -0.110248500D-2, +0.1056062D-2, +0.50928D-4, &
     &   -0.103837907D00, +0.6682870D-3, &
     &   -0.129807200D-2, -0.1780280D-3, -0.37342D-4/

! --- Function for the conversion : sexagesimal degrees -> radians.

INTEGER(KIND=JPIM) :: IDEG, IMIN
REAL(KIND=JPRD)    :: ZSEC
REAL(KIND=JPRD)    :: DMS
DMS(IDEG,IMIN,ZSEC) = (REAL(IDEG,JPRD) + REAL(IMIN,JPRD) / 60._JPRD + ZSEC / 3600._JPRD) * RDEG

!==========================================================================================

IF (LHOOK) CALL DR_HOOK('YOMASTRO:INIT_ELPMPP02',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(A)') 'Initializing ELP-MPP02 constants'

! Whether to compute XYZ rectangular coordinates (or LBR spherical coordinates only).
SELF%LCOMPUTE_XYZ = .FALSE.

! --- Value of the correction to the constant of precession ------------

ZDPREC = -0.29965_JPRD   !***** IAU 2000A

! --- Constants for the evaluation of the partial derivatives ----------

SELF%AM = 0.074801329_JPRD
ZALPHA = 0.002571881_JPRD
SELF%DTASM = (2._JPRD * ZALPHA) / (3._JPRD * SELF%AM)
ZXA = (2._JPRD * ZALPHA) / 3._JPRD

! --- Corrections to constants -----------------------------------------

JK = SELF%KCOR
IF (JK /= 1) JK = 0

!     Values of the corrections to the constants fitted to LLR.
!     Fit 13-05-02 (2 iterations) except Phi and eps w2_1 et w3_1

IF (JK == 0) THEN

   ZDW1_0   = -0.10525_JPRD
   ZDW2_0   =  0.16826_JPRD
   ZDW3_0   = -0.10760_JPRD
   ZDEART_0 = -0.04012_JPRD
   ZDPERI   = -0.04854_JPRD
   ZDW1_1   = -0.32311_JPRD
   ZDGAM    =  0.00069_JPRD
   ZDE      = +0.00005_JPRD
   ZDEART_1 =  0.01442_JPRD
   ZDEP     =  0.00226_JPRD
   ZDW2_1   =  0.08017_JPRD
   ZDW3_1   = -0.04317_JPRD
   ZDW1_2   = -0.03794_JPRD

ELSE

!     Values of the corrections to the constants fitted to DE405
!     over the time interval (1950-2060)

   ZDW1_0   = -0.07008_JPRD
   ZDW2_0   =  0.20794_JPRD
   ZDW3_0   = -0.07215_JPRD
   ZDEART_0 = -0.00033_JPRD
   ZDPERI   = -0.00749_JPRD
   ZDW1_1   = -0.35106_JPRD
   ZDGAM    =  0.00085_JPRD
   ZDE      = -0.00006_JPRD
   ZDEART_1 =  0.00732_JPRD
   ZDEP     =  0.00224_JPRD
   ZDW2_1   =  0.08017_JPRD
   ZDW3_1   = -0.04317_JPRD
   ZDW1_2   = -0.03743_JPRD

ENDIF

! --- Fundamental arguments (Moon and EMB) -----------------------------

SELF%W(1,0) = DMS(218,18,59.95571_JPRD + ZDW1_0)       !***** ELP
SELF%W(1,1) = (1732559343.73604_JPRD + ZDW1_1) / RAD   !***** ELP
SELF%W(1,2) = (-6.8084_JPRD + ZDW1_2) / RAD            !***** DE405
SELF%W(1,3) = 0.66040E-2_JPRD / RAD                    !***** ELP
SELF%W(1,4) = -0.31690E-4_JPRD / RAD                   !***** ELP

SELF%W(2,0) = DMS( 83,21,11.67475_JPRD + ZDW2_0)       !***** ELP
SELF%W(2,1) = (14643420.3171_JPRD + ZDW2_1) / RAD      !***** DE405
SELF%W(2,2) = -38.2631_JPRD / RAD                      !***** DE405
SELF%W(2,3) = -0.45047E-1_JPRD / RAD                   !***** ELP
SELF%W(2,4) = 0.21301E-3_JPRD / RAD                    !***** ELP

SELF%W(3,0) = DMS(125, 2,40.39816_JPRD + ZDW3_0)       !***** ELP
SELF%W(3,1) = (-6967919.5383_JPRD + ZDW3_1) / RAD      !***** DE405
SELF%W(3,2) =  6.3590_JPRD / RAD                       !***** DE405
SELF%W(3,3) =  0.76250E-2_JPRD / RAD                   !***** ELP
SELF%W(3,4) = -0.35860E-4_JPRD / RAD                   !***** ELP

ZEART(0) = DMS(100,27,59.13885_JPRD + ZDEART_0)        !***** VSOP2000
ZEART(1) = (129597742.29300_JPRD + ZDEART_1) / RAD     !***** VSOP2000
ZEART(2) = -0.020200_JPRD  / RAD                       !***** ELP
ZEART(3) = 0.90000E-5_JPRD / RAD                       !***** ELP
ZEART(4) = 0.15000E-6_JPRD / RAD                       !***** ELP

ZPERI(0) = DMS(102,56,14.45766_JPRD + ZDPERI)          !***** VSOP2000
ZPERI(1) = 1161.24342_JPRD / RAD                       !***** VSOP2000
ZPERI(2) = 0.529265_JPRD / RAD                         !***** VSOP2000
ZPERI(3) = -0.11814E-3_JPRD / RAD                      !***** VSOP2000
ZPERI(4) = 0.11379E-4_JPRD / RAD                       !***** VSOP2000

! --- Corrections to the secular terms of Moon angles ------------------

IF (SELF%KCOR == 1) THEN
   SELF%W(1,3) = SELF%W(1,3) - 0.00018865_JPRD / RAD
   SELF%W(1,4) = SELF%W(1,4) - 0.00001024_JPRD / RAD
   SELF%W(2,2) = SELF%W(2,2) + 0.00470602_JPRD / RAD
   SELF%W(2,3) = SELF%W(2,3) - 0.00025213_JPRD / RAD
   SELF%W(3,2) = SELF%W(3,2) - 0.00261070_JPRD / RAD
   SELF%W(3,3) = SELF%W(3,3) - 0.00010712_JPRD / RAD
ENDIF

! --- Corrections to the mean motions of the Moon angles W2 and W3 -----
!     infered from the modifications of the constants

ZX2  = SELF%W(2,1) / SELF%W(1,1)
ZX3  = SELF%W(3,1) / SELF%W(1,1)
ZY2  = SELF%AM * ZBP(1,1) + ZXA * ZBP(5,1)
ZY3  = SELF%AM * ZBP(1,2) + ZXA * ZBP(5,2)

ZD21 = ZX2 - ZY2
ZD22 = SELF%W(1,1) * ZBP(2,1)
ZD23 = SELF%W(1,1) * ZBP(3,1)
ZD24 = SELF%W(1,1) * ZBP(4,1)
ZD25 = ZY2 / SELF%AM

ZD31 = ZX3 - ZY3
ZD32 = SELF%W(1,1) * ZBP(2,2)
ZD33 = SELF%W(1,1) * ZBP(3,2)
ZD34 = SELF%W(1,1) * ZBP(4,2)
ZD35 = ZY3 / SELF%AM

ZCW2_1 = ZD21 * ZDW1_1 + ZD25 * ZDEART_1 + ZD22 * ZDGAM + ZD23 * ZDE + ZD24 * ZDEP
ZCW3_1 = ZD31 * ZDW1_1 + ZD35 * ZDEART_1 + ZD32 * ZDGAM + ZD33 * ZDE + ZD34 * ZDEP

SELF%W(2,1) = SELF%W(2,1) + ZCW2_1 / RAD
SELF%W(3,1) = SELF%W(3,1) + ZCW3_1 / RAD

! --- Arguments of Delaunay --------------------------------------------

DO I = 0, 4
   SELF%DEL(1,I) = SELF%W(1,I) - ZEART(I)        !***** D 
   SELF%DEL(2,I) = SELF%W(1,I) - SELF%W(3,I)     !***** F 
   SELF%DEL(3,I) = SELF%W(1,I) - SELF%W(2,I)     !***** L 
   SELF%DEL(4,I) = ZEART(I) - ZPERI(I)           !***** L'
ENDDO
SELF%DEL(1,0) = SELF%DEL(1,0) + REAL(RPI,JPRD)

! --- Planetary arguments (mean longitudes and mean motions) -----------

SELF%P(1,0) = DMS(252,15, 3.216919_JPRD)    !***** VSOP2000
SELF%P(2,0) = DMS(181,58,44.758419_JPRD)    !***** VSOP2000
SELF%P(3,0) = DMS(100,27,59.138850_JPRD)    !***** VSOP2000
SELF%P(4,0) = DMS(355,26, 3.642778_JPRD)    !***** VSOP2000
SELF%P(5,0) = DMS( 34,21, 5.379392_JPRD)    !***** VSOP2000
SELF%P(6,0) = DMS( 50, 4,38.902495_JPRD)    !***** VSOP2000
SELF%P(7,0) = DMS(314, 3, 4.354234_JPRD)    !***** VSOP2000
SELF%P(8,0) = DMS(304,20,56.808371_JPRD)    !***** VSOP2000

SELF%P(1,1) = 538101628.66888_JPRD / RAD    !***** VSOP2000
SELF%P(2,1) = 210664136.45777_JPRD / RAD    !***** VSOP2000
SELF%P(3,1) = 129597742.29300_JPRD / RAD    !***** VSOP2000
SELF%P(4,1) =  68905077.65936_JPRD / RAD    !***** VSOP2000
SELF%P(5,1) =  10925660.57335_JPRD / RAD    !***** VSOP2000
SELF%P(6,1) =   4399609.33632_JPRD / RAD    !***** VSOP2000
SELF%P(7,1) =   1542482.57845_JPRD / RAD    !***** VSOP2000
SELF%P(8,1) =    786547.89700_JPRD / RAD    !***** VSOP2000

DO I = 1, 8
  DO J = 2, 4
    SELF%P(I,J) = 0._JPRD
  ENDDO
ENDDO

! --- Zeta : Mean longitude W1 + Rate of the precession ----------------

SELF%ZETA(0) = SELF%W(1,0)
SELF%ZETA(1) = SELF%W(1,1) + (5029.0966_JPRD + ZDPREC) / RAD
SELF%ZETA(2) = SELF%W(1,2)
SELF%ZETA(3) = SELF%W(1,3)
SELF%ZETA(4) = SELF%W(1,4)

! --- Corrections to the parameters: Nu, E, Gamma, n' et e' ------------

SELF%DELNU = (+0.55604_JPRD + ZDW1_1) / RAD / SELF%W(1,1)    !***** ELP
SELF%DELE  = (+0.01789_JPRD + ZDE) / RAD                     !***** ELP
SELF%DELG  = (-0.08066_JPRD + ZDGAM) / RAD                   !***** ELP
SELF%DELNP = (-0.06424_JPRD + ZDEART_1) / RAD / SELF%W(1,1)  !***** ELP
SELF%DELEP = (-0.12879_JPRD + ZDEP) / RAD                    !***** ELP

! --- Precession coefficients for P and Q (Laskar, 1986) ---------------

SELF%P1 =  0.10180391E-04_JPRD
SELF%P2 =  0.47020439E-06_JPRD
SELF%P3 = -0.5417367E-09_JPRD
SELF%P4 = -0.2507948E-11_JPRD
SELF%P5 =  0.463486E-14_JPRD

SELF%Q1 = -0.113469002E-03_JPRD
SELF%Q2 =  0.12372674E-06_JPRD
SELF%Q3 =  0.1265417E-08_JPRD
SELF%Q4 = -0.1371808E-11_JPRD
SELF%Q5 = -0.320334E-14_JPRD

IF (LHOOK) CALL DR_HOOK('YOMASTRO:INIT_ELPMPP02',1,ZHOOK_HANDLE)

END SUBROUTINE INIT_ELPMPP02

!=======================================================================

SUBROUTINE READ_ELPMPP02 (SELF, KUNIT)

!-----------------------------------------------------------------------
!
!     Ref: JCGF0206
!
! --- PURPOSE ----------------------------------------------------------
!
!     Reading the 6 files containing the ELP/MPP02 series.
!
! --- INPUT ------------------------------------------------------------
!
!     KUNIT : Logical unit of the files ELP/MPP02 (integer).
!
! --- OUTPUT -----------------------------------------------------------
!
!     Main Problem and Perturbations series read from input files (TASTRO derived type).
!
! --- Declarations -----------------------------------------------------
                   
IMPLICIT NONE

CLASS(TASTRO),      INTENT(INOUT) :: SELF
INTEGER(KIND=JPIM), INTENT(IN)    :: KUNIT

!-------------------------------------------------------------

INTEGER(KIND=JPIM) :: I, IN, IR, IT, IV, IK, IERR, ICOUNT, IPT
INTEGER(KIND=JPIM) :: ILU(4), IFI(16)

REAL(KIND=JPRD), PARAMETER :: RPI = 2.0_JPRD * ASIN(1.0_JPRD)
REAL(KIND=JPRD), PARAMETER :: RPIS2 = RPI / 2._JPRD, R2PI = 2._JPRD * RPI
REAL(KIND=JPRD) :: ZTGV, ZPHA, ZA, ZS, ZC
REAL(KIND=JPRD) :: ZB(5)

CHARACTER*11 :: CLFILENAME(6)

LOGICAL :: LLEXIST

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOMASTRO:READ_ELPMPP02',0,ZHOOK_HANDLE)

! --- Names of the ELPMPP02 files --------------------------------------

CLFILENAME(1) = 'ELP_MAIN.S1'
CLFILENAME(2) = 'ELP_MAIN.S2'
CLFILENAME(3) = 'ELP_MAIN.S3'
CLFILENAME(4) = 'ELP_PERT.S1'
CLFILENAME(5) = 'ELP_PERT.S2'
CLFILENAME(6) = 'ELP_PERT.S3'

! --- Check up the files -----------------------------------------------

DO I = 1, 6
  INQUIRE(FILE = CLFILENAME(I), EXIST=LLEXIST)
  IF (.NOT.LLEXIST) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Input file '//CLFILENAME(I)//' not found!')
ENDDO

! --- Reading Main Problem series --------------------------------------

WRITE(NULOUT,'(A)') 'Reading Main Problem series from ELP-MPP02 files.'

IR = 0
DO IV = 1, 3
  DO IK = 1, 3
    SELF%NMPB(IV,IK) = 0
  ENDDO
ENDDO

DO IV = 1, 3
  OPEN (KUNIT, FILE=CLFILENAME(IV), STATUS='OLD', IOSTAT=IERR)
  IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error opening input file '//CLFILENAME(IV))
  READ (KUNIT, '(25X,I10)', IOSTAT=IERR) SELF%NMPB(IV,1)
  IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error reading input file '//CLFILENAME(IV))
  SELF%NMPB(IV,2) = IR + 1
  SELF%NMPB(IV,3) = SELF%NMPB(IV,1) + SELF%NMPB(IV,2) - 1
  DO IN = 1, SELF%NMPB(IV,1)
    READ (KUNIT, '(4I3,2X,F13.5,5F12.2)', IOSTAT=IERR) ILU, ZA, ZB
    IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error reading input file '//CLFILENAME(IV))
    IR = IR + 1
    ZTGV = ZB(1) + SELF%DTASM * ZB(5)
    IF (IV == 3) ZA = ZA - 2._JPRD * ZA * SELF%DELNU / 3._JPRD
    SELF%CMPB(IR) = ZA + ZTGV * (SELF%DELNP - SELF%AM * SELF%DELNU) &
                & + ZB(2) * SELF%DELG + ZB(3) * SELF%DELE + ZB(4) * SELF%DELEP
    DO IK = 0, 4
      SELF%FMPB(IK,IR) = 0._JPRD
      DO I = 1, 4
        SELF%FMPB(IK,IR) = SELF%FMPB(IK,IR) + ILU(I) * SELF%DEL(I,IK)
      ENDDO
    ENDDO
    IF (IV == 3) SELF%FMPB(0,IR) = SELF%FMPB(0,IR) + RPIS2
  ENDDO
  CLOSE(KUNIT)
ENDDO

! --- Reading Perturbations series -------------------------------------

WRITE(NULOUT,'(A)') 'Reading Perturbations series from ELP-MPP02 files.'

IR = 0
DO IV = 1, 3
  DO IT = 0, 3
    DO IK = 1, 3
      SELF%NPER(IV,IT,IK) = 0
    ENDDO
  ENDDO
ENDDO

DO IV = 1, 3
   OPEN (KUNIT, FILE=CLFILENAME(IV+3), STATUS='OLD', IOSTAT=IERR) 
   IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error opening input file '//CLFILENAME(IV+3))
   DO IT = 0, 3
      READ (KUNIT, '(25X,2I10)', IOSTAT=IERR) SELF%NPER(IV,IT,1), IPT
      IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error reading input file '//CLFILENAME(IV+3))
      SELF%NPER(IV,IT,2) = IR + 1
      SELF%NPER(IV,IT,3) = SELF%NPER(IV,IT,1) + SELF%NPER(IV,IT,2) - 1
      IF (SELF%NPER(IV,IT,1) == 0) CYCLE
      DO IN = 1, SELF%NPER(IV,IT,1)
         READ (KUNIT, '(I5,2D20.13,16I3)', IOSTAT=IERR) ICOUNT, ZS, ZC, IFI
         IF (IERR /= 0) CALL ABOR1('YOMASTRO:READ_ELPMPP02: Error reading input file '//CLFILENAME(IV+3))
         IR = IR + 1
         SELF%CPER(IR) = SQRT(ZC * ZC + ZS * ZS)
         ZPHA = ATAN2(ZC,ZS)
         IF (ZPHA < 0._JPRD) ZPHA = ZPHA + R2PI
         DO IK = 0, 4
            SELF%FPER(IK,IR) = 0._JPRD
            IF (IK == 0) SELF%FPER(IK,IR) = ZPHA
            DO I = 1, 4
               SELF%FPER(IK,IR) = SELF%FPER(IK,IR) + IFI(I) * SELF%DEL(I,IK)
            ENDDO
            DO I = 5, 12
               SELF%FPER(IK,IR) = SELF%FPER(IK,IR) + IFI(I) * SELF%P(I-4,IK)
            ENDDO
            SELF%FPER(IK,IR) = SELF%FPER(IK,IR) + IFI(13) * SELF%ZETA(IK)
         ENDDO
      ENDDO
   ENDDO
   CLOSE(KUNIT)
ENDDO

IF (LHOOK) CALL DR_HOOK('YOMASTRO:READ_ELPMPP02',1,ZHOOK_HANDLE)

END SUBROUTINE READ_ELPMPP02

!=======================================================================

SUBROUTINE EVAL_ELPMPP02(SELF, PTJ)

!------------------------------------------------------------------------
!
!     Ref: JCGF0206
!
! --- OBJECT ------------------------------------------------------------
!
!     Evaluation of the series ELP/MPP02.
!     Computation of the geocentric rectangular coordinates of the Moon
!     Frame: dynamical mean ecliptic and equinox of J2000.
!
!     Also outputs ecliptic longitude, latitude and Earth-Moon distance
!     Frame: mean ecliptic and equinox of date. 
!
! --- INPUT -------------------------------------------------------------
!
!     ptj  : Dynamical time in centuries from J2000 (real*8).
!     Set of constants and series for ELP/MPP02 solution (TASTRO derived type).
!
! --- OUTPUT ------------------------------------------------------------
!
!     xyz(6)   : Geocentric rectangular coordinates (real*8) (TASTRO derived type).
!                xyz(1) : Position X [km]
!                xyz(2) : Position Y [km]
!                xyz(3) : Position Z [km]
!                xyz(4) : Velocity X' [km/day]
!                xyz(5) : Velocity Y' [km/day]
!                xyz(6) : Velocity Z' [km/day]
!                Note: Relative to mean J2000 ecliptic and equinox.
!
!     lbr[3]   : Moon's geocentric ecliptic longitude, latitude [rad] and
!                distance to Earth [km] (real*8) (TASTRO derived type).
!                Note: Relative to mean ecliptic and equinox of date.
! --- Declarations ------------------------------------------------------
                  
IMPLICIT NONE

CLASS(TASTRO),   INTENT(INOUT) :: SELF
REAL(KIND=JPRD), INTENT(IN)    :: PTJ

!-------------------------------------------------------------

INTEGER(KIND=JPIM) :: IT, IV, IK, IN

REAL(KIND=JPRD), PARAMETER :: RA405 = 384747.9613701725_JPRD
REAL(KIND=JPRD), PARAMETER :: RAELP = 384747.980674318_JPRD
REAL(KIND=JPRD), PARAMETER :: RPI = 2.0_JPRD * ASIN(1.0_JPRD)
REAL(KIND=JPRD), PARAMETER :: RAD = 648000._JPRD / RPI, RSC = 36525._JPRD

REAL(KIND=JPRD) :: ZX, ZY, ZXP, ZYP, ZCLAMB, ZSLAMB, ZCBETA, ZSBETA, ZCW, ZSW
REAL(KIND=JPRD) :: ZX1, ZX2, ZX3, ZXP1, ZXP2, ZXP3
REAL(KIND=JPRD) :: ZPW, ZQW, ZRA, ZPWQW, ZPW2, ZQW2, ZPWRA, ZQWRA
REAL(KIND=JPRD) :: ZPPW, ZQPW, ZPPW2, ZQPW2, ZPPWQPW, ZRAP, ZPPWRA, ZQPWRA

REAL(KIND=JPRD) :: ZT(0:4), ZV(6)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!==========================================================================

IF (LHOOK) CALL DR_HOOK('YOMASTRO:EVAL_ELPMPP02',0,ZHOOK_HANDLE)

! --- Initialization of time powers ------------------------------------

ZT(0) = 1._JPRD
ZT(1) = PTJ
ZT(2) = ZT(1) * ZT(1)
ZT(3) = ZT(2) * ZT(1)
ZT(4) = ZT(3) * ZT(1)

! --- Evaluation of the series: substitution of time in the series -----
!     Variable iv = 1 : Longitude
!     Variable iv = 2 : Latitude
!     Variable iv = 3 : Distance

DO IV = 1, 3

   ZV(IV) = 0._JPRD
   ZV(IV+3) = 0._JPRD

! ------ Main Problem series -------------------------------------------

   DO IN = SELF%NMPB(IV,2), SELF%NMPB(IV,3)
      ZX = SELF%CMPB(IN)
      ZY = SELF%FMPB(0,IN)
      ZYP = 0._JPRD
      DO IK = 1, 4
         ZY = ZY + SELF%FMPB(IK,IN) * ZT(IK)
         ZYP = ZYP + IK * SELF%FMPB(IK,IN) * ZT(IK-1)
      ENDDO
      ZV(IV)   = ZV(IV)   + ZX * SIN(ZY)
      ZV(IV+3) = ZV(IV+3) + ZX * ZYP * COS(ZY)
   ENDDO

! ------ Perturbations series  -----------------------------------------

   DO IT = 0, 3
      DO IN = SELF%NPER(IV,IT,2), SELF%NPER(IV,IT,3)
         ZX = SELF%CPER(IN)
         ZY = SELF%FPER(0,IN)
         ZXP = 0._JPRD
         ZYP = 0._JPRD
         IF (IT /= 0) ZXP = IT * ZX * ZT(IT-1)
         DO IK = 1, 4
            ZY = ZY + SELF%FPER(IK,IN) * ZT(IK)
            ZYP = ZYP + IK * SELF%FPER(IK,IN) * ZT(IK-1)
         ENDDO
         ZV(IV) = ZV(IV) + ZX * ZT(IT) * SIN(ZY)
         ZV(IV+3) = ZV(IV+3) + ZXP * SIN(ZY) + ZX * ZT(IT) * ZYP * COS(ZY)
      ENDDO
   ENDDO

ENDDO

! --- Computation of the rectangular coordinates (Epoch J2000) ---------           

ZV(1)   = ZV(1) / RAD + SELF%W(1,0) + SELF%W(1,1) * ZT(1) + SELF%W(1,2) * ZT(2) &
      & + SELF%W(1,3) * ZT(3) + SELF%W(1,4) * ZT(4)
ZV(2)   = ZV(2) / RAD
ZV(3)   = ZV(3) * RA405 / RAELP
ZV(4)   = ZV(4) / RAD + SELF%W(1,1) + 2._JPRD * SELF%W(1,2) * ZT(1) + 3._JPRD * SELF%W(1,3) * ZT(2) &
      & + 4._JPRD * SELF%W(1,4) * ZT(3)
ZV(5)   = ZV(5) / RAD

IF (SELF%LCOMPUTE_XYZ) THEN
  ZCLAMB  = COS(ZV(1))
  ZSLAMB  = SIN(ZV(1))
  ZCBETA  = COS(ZV(2))
  ZSBETA  = SIN(ZV(2))
  ZCW     = ZV(3) * ZCBETA
  ZSW     = ZV(3) * ZSBETA
  
  ZX1     = ZCW * ZCLAMB
  ZX2     = ZCW * ZSLAMB
  ZX3     = ZSW
  ZXP1    = (ZV(6) * ZCBETA - ZV(5) * ZSW) * ZCLAMB - ZV(4) * ZX2
  ZXP2    = (ZV(6) * ZCBETA - ZV(5) * ZSW) * ZSLAMB + ZV(4) * ZX1
  ZXP3    = ZV(6) * ZSBETA + ZV(5) * ZCW
  
  ZPW     = (SELF%P1 + SELF%P2 * ZT(1) + SELF%P3 * ZT(2) + SELF%P4 * ZT(3) + SELF%P5 * ZT(4)) * ZT(1)
  ZQW     = (SELF%Q1 + SELF%Q2 * ZT(1) + SELF%Q3 * ZT(2) + SELF%Q4 * ZT(3) + SELF%Q5 * ZT(4)) * ZT(1)
  ZRA     = 2._JPRD * SQRT(1._JPRD - ZPW * ZPW - ZQW * ZQW)
  ZPWQW   = 2._JPRD * ZPW * ZQW
  ZPW2    = 1._JPRD - 2._JPRD * ZPW * ZPW
  ZQW2    = 1._JPRD - 2._JPRD * ZQW * ZQW
  ZPWRA   = ZPW * ZRA
  ZQWRA   = ZQW * ZRA
  
  SELF%XYZ(1) = ZPW2 * ZX1 + ZPWQW * ZX2 + ZPWRA * ZX3
  SELF%XYZ(2) = ZPWQW * ZX1 + ZQW2 * ZX2 - ZQWRA * ZX3
  SELF%XYZ(3) = -ZPWRA * ZX1 + ZQWRA * ZX2 + (ZPW2 + ZQW2 - 1._JPRD) * ZX3
  
  ZPPW    = SELF%P1 + (2._JPRD * SELF%P2 + 3._JPRD * SELF%P3 * ZT(1) &
        & + 4._JPRD * SELF%P4 * ZT(2) + 5._JPRD * SELF%P5 * ZT(3)) * ZT(1)
  ZQPW    = SELF%Q1 + (2._JPRD * SELF%Q2 + 3._JPRD * SELF%Q3 * ZT(1) &
        & + 4._JPRD * SELF%Q4 * ZT(2) + 5._JPRD * SELF%Q5 * ZT(3)) * ZT(1)
  ZPPW2   = -4._JPRD * ZPW * ZPPW
  ZQPW2   = -4._JPRD * ZQW * ZQPW
  ZPPWQPW = 2._JPRD * (ZPPW * ZQW + ZPW * ZQPW)
  ZRAP    = (ZPPW2 + ZQPW2) / ZRA
  ZPPWRA  = ZPPW * ZRA + ZPW * ZRAP
  ZQPWRA  = ZQPW * ZRA + ZQW * ZRAP
  
  SELF%XYZ(4) = (ZPW2 * ZXP1 + ZPWQW * ZXP2 + ZPWRA * ZXP3 &
           &  +  ZPPW2 * ZX1 + ZPPWQPW * ZX2 + ZPPWRA * ZX3) / RSC
  SELF%XYZ(5) = (ZPWQW * ZXP1 + ZQW2 * ZXP2 - ZQWRA * ZXP3 &
           &  +  ZPPWQPW * ZX1 + ZQPW2 * ZX2 - ZQPWRA * ZX3) / RSC
  SELF%XYZ(6) = (-ZPWRA * ZXP1 + ZQWRA * ZXP2 + (ZPW2 + ZQW2 - 1._JPRD) * ZXP3 &
            & -  ZPPWRA * ZX1 + ZQPWRA * ZX2 + (ZPPW2 + ZQPW2) * ZX3) / RSC
ELSE
  ! Set to dummy value (unused).
  SELF%XYZ(1:6) = 0._JPRD
ENDIF

! Convert longitude from J2000 ecliptic to the inertial mean ecliptic and equinox of date 
! following Laskar (1986), with correction from Herring et al. (2002).
! Output geocentric ecliptic longitude [rad], latitude [rad] and distance [km]. 
SELF%LBR(1) = ZV(1) + ((5029.0966_JPRD - 0.29965_JPRD) * ZT(1) + 1.1120_JPRD * ZT(2) &
          & + 0.000077_JPRD * ZT(3) - 0.00002353_JPRD * ZT(4)) / RAD
SELF%LBR(2) = ZV(2)
SELF%LBR(3) = ZV(3) 

IF (LHOOK) CALL DR_HOOK('YOMASTRO:EVAL_ELPMPP02',1,ZHOOK_HANDLE)

END SUBROUTINE EVAL_ELPMPP02

!====================================================================================

END MODULE YOMASTRO

