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

SUBROUTINE POSNAM(KULNAM,CDNAML)

!**** *POSNAM* - position namelist file for reading

!     Purpose.
!     --------
!     To position namelist file at correct place for reading
!     namelist CDNAML. Replaces use of Cray specific ability
!     to skip to the correct namelist.

!**   Interface.
!     ----------
!        *CALL* *POSNAM*(..)

!        Explicit arguments :     KULNAM - file unit number (input)
!        --------------------     CDNAML - namelist name    (input)

!        Implicit arguments :     None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-06-22
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib 04-08-10 Apply norms + proper abort if namelist is missing
!      P. Marguinaud   Proxy to POSNAME
!      H Petithomme Sept 2023: some cleaning
!     --------------------------------------------------------------

USE PARKIND1, ONLY : JPIM
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN,   ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KULNAM
CHARACTER(LEN=*)  ,INTENT(IN) :: CDNAML

INTEGER(KIND=JPIM) :: ISTAT
CHARACTER(LEN=256) :: CLFILE
LOGICAL            :: LLOPEN
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "posname.intfb.h"

IF (LHOOK) CALL DR_HOOK('POSNAM',0,ZHOOK_HANDLE)

INQUIRE(KULNAM,NAME=CLFILE,OPENED=LLOPEN)
IF (.NOT. LLOPEN) THEN
  ! Value of CLFILE is not specified
  ! Next READ statement will automatically open fort.<KULNAM>
  WRITE(NULOUT, "('Unit ',I0,' is not connected')") KULNAM
  WRITE(CLFILE,'(A5,I0)') 'fort.', KULNAM
ENDIF

WRITE(NULOUT,"('Reading namelist ',A,' from file ',A)") CDNAML,TRIM(CLFILE)

CALL POSNAME (KULNAM, CDNAML, ISTAT)

SELECT CASE (ISTAT)
  CASE (0)
  CASE (1)
    CALL ABOR1 ('POSNAM:CANNOT LOCATE '//CDNAML//' ')
  CASE DEFAULT
    CALL ABOR1 ('POSNAM:READ ERROR IN NAMELIST FILE')
END SELECT

IF (LHOOK) CALL DR_HOOK('POSNAM',1,ZHOOK_HANDLE)
END SUBROUTINE POSNAM

