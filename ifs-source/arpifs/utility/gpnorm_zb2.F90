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

! Purpose: computation of GP norms for SL buffer 2
! Author: H Petithomme, 2023
! Modifications:
!   (add here)...

! remark: this routine could be a type-bound procedure of tslb2
subroutine gpnorm_zb2(yddim,ydgem,yddyna,ydptrslb2,nflevg,pb2)
use parkind1,only : jpim,jprb
use yomhook,only : lhook,dr_hook,jphook
use yomct0,only : nsppr,nconf
use yomlun,only : nulout,nulerr
use yomdim,only: tdim
use yomgem,only: tgem
use yomdyna,only: tdyna
use ptrslb2,only: tptrslb2
use gpnorm,only: gpnorm2dn,gpnorms2dn,printgpnorm

implicit none

type(tdim),intent(in) :: yddim
type(tgem),intent(in) :: ydgem
type(tdyna),intent(in) :: yddyna
type(tptrslb2),intent(in) :: ydptrslb2
integer(kind=jpim),intent(in) :: nflevg
real(kind=jprb),intent(in) :: pb2(yddim%nproma,ydptrslb2%nfldslb2,yddim%ngpblks)

integer(kind=jpim) :: impt(10),nf
character(len=16) :: clname(10)
real(kind=jprb) :: zm(1),zn(1),zx(1)
real(kind=jphook) :: zhook_handle

if (lhook) call dr_hook("GPNORM_ZB2",0,zhook_handle)

! SLB2 2D fields
impt(1:3) = (/ydptrslb2%mslb2spsi,ydptrslb2%mslb2dbbc1,ydptrslb2%mslb2dphi1/)
nf = 1
if (yddyna%lrdbbc) nf = 3

if (any(impt(1:nf) < 1.or.impt(1:nf) > ydptrslb2%nfldslb2)) then
  write(nulerr,*) "nf:",nf,"impt:",impt(:)
  call abor1("Error: mslb2 2D")
endif

clname(1) = "SL_SPSI"
clname(2) = "SL_DBBC1"
clname(3) = "SL_DPHI1"

call gpnorms2dn(yddim,ydgem,1,nf,impt,clname,pb2,.false.)

! SLB2 3D fields (main ones)
impt(1:8) = (/ydptrslb2%mslb2url,ydptrslb2%mslb2vrl,ydptrslb2%mslb2wrl,ydptrslb2%mslb2usi,&
 & ydptrslb2%mslb2vsi,ydptrslb2%mslb2tsi,ydptrslb2%mslb2vdsi,ydptrslb2%mslb2pdsi/)
if (yddyna%lnhee) then
  nf = 8
else if (yddyna%lnhdyn) then
  nf = 7
else
  nf = 6
endif

if (any(impt(1:nf) < 1.or.impt(1:nf) > ydptrslb2%nfldslb2)) then
  write(nulerr,*) "nf:",nf,"impt:",impt(:)
  call abor1("Error: impt(:) out of dim(slb2)")
endif

clname(1) = "SL_URL"
clname(2) = "SL_VRL"
clname(3) = "SL_WRL"
clname(4) = "SL_USI"
clname(5) = "SL_VSI"
clname(6) = "SL_TSI"
clname(7) = "SL_VDSI"
clname(8) = "SL_PDSI"

call gpnorms2dn(yddim,ydgem,nflevg,nf,impt,clname,pb2,nsppr > 0)

! SLB2 3D fields (some traj ones)
if (nconf == 131.or.4 <= nconf/100.and.nconf/100 <= 8.and.yddyna%lslag) then
  nf = 3
  impt(1:3) = (/ydptrslb2%mslb2url5,ydptrslb2%mslb2vrl5,ydptrslb2%mslb2wrl5/)

  if (any(impt(1:nf) < 1.or.impt(1:nf) > ydptrslb2%nfldslb2)) then
    write(nulerr,*) "nf:",nf,"impt:",impt(:)
    call abor1("Error: impt(:) out of dim(slb2)")
  endif

  clname(1) = "SL_URL5"
  clname(2) = "SL_VRL5"
  clname(3) = "SL_WRL5"
  call gpnorms2dn(yddim,ydgem,nflevg,nf,impt,clname,pb2,nsppr > 0)
endif

! SLB2 3D fields (COMAD ones)
if (yddyna%lcomad) then
  impt(1:3) = (/ydptrslb2%mslb2stddisu,ydptrslb2%mslb2stddisv,ydptrslb2%mslb2stddisw/)

  if (any(impt(1:3) < 1.or.impt(1:3) > ydptrslb2%nfldslb2)) then
    write(nulerr,*) "impt COMAD:",impt(:)
    call abor1("Error: impt(:) COMAD out of dim(slb2)")
  endif

  clname(1) = "SL_DISU"
  clname(2) = "SL_DISV"
  clname(3) = "SL_DISW"
  call gpnorms2dn(yddim,ydgem,nflevg,3,impt,clname,pb2,nsppr > 0)
endif

! SLB2 3D fields (main SLHD ones)
if (yddyna%lslhd) then
  call gpnorm2dn(yddim,ydgem,pb2,nflevg,ydptrslb2%mslb2kappa,zm,zn,zx,nsppr > 0)
  call printgpnorm(nulout,1,zm,zn,zx,.false.,"SL_KAPPA")
endif

if (lhook) call dr_hook("GPNORM_ZB2",1,zhook_handle)
end subroutine gpnorm_zb2
