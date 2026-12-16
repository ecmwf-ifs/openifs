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

module gpnorm
  use parkind1,  only: jpim,jprb,jprd
  use yomct0,    only: lelam
  use yomdim,    only: tdim
  use yomgem,    only: tgem
  use yomhook,   only: lhook,dr_hook,jphook
  use yommp0,    only: myproc,nproc
  use yomlun,    only: nulout
  use mpl_module,only: mpl_broadcast
  use blocks,    only: blocksize
  use codetools, only: setdefaulti
  use yomhook,   only: lhook,dr_hook,jphook

  implicit none

#include "egpnorm_trans.h"
#include "gpnorm_trans.h"
contains
  subroutine packfield3d(dimg,gem,nl,jf,pgp,zgp,off)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: nl,jf
    integer(kind=jpim),optional,intent(in) :: off
    real(kind=jprb),intent(in) :: pgp(:,:,:,:)
    real(kind=jprb),intent(out) :: zgp(:,:,:)

    integer(kind=jpim) :: k2,ibl,ioff
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->packfield3d',0,zhook_handle)
    associate(nproma=>dimg%nproma,ngptot=>gem%ngptot,ngpblks=>dimg%ngpblks)

    ioff = setdefaulti(0,off)
    if (any(shape(zgp) /= (/nproma,nl,ngpblks/))) call abor1("Error: dim zgp")
    if (size(pgp,1) /= nproma) call abor1("Error: dim 1 pgp")
    if (size(pgp,4) /= ngpblks) call abor1("Error: dim 4 pgp")
    if (jf < 1) call abor1("Error: jf")
    if (jf > size(pgp,3)) call abor1("Error: jf")
    if (ioff+nl > size(pgp,2)) call abor1("Error: nl > dim pgp")

    !$omp parallel do schedule(static)
    do ibl=1,ngpblks
      zgp(:,1:nl,ibl) = pgp(:,ioff+1:ioff+nl,jf,ibl)
    enddo
    !$omp end parallel do
    end associate
    if (lhook) call dr_hook('gpnorm->packfield3d',1,zhook_handle)
  end subroutine packfield3d

  subroutine packfield2dn(dimg,gem,nl,jf,pgp,zgp)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: nl,jf
    real(kind=jprb),intent(in) :: pgp(:,:,:)
    real(kind=jprb),intent(out) :: zgp(:,:,:)

    integer(kind=jpim) :: k2,ibl,jl
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->packfield2dn',0,zhook_handle)
    associate(nproma=>dimg%nproma,ngptot=>gem%ngptot,ngpblks=>dimg%ngpblks)

    if (any(shape(zgp) /= (/nproma,nl,ngpblks/))) call abor1("Error: dim zgp")
    if (size(pgp,1) /= nproma) call abor1("Error: dim 1 pgp")
    if (size(pgp,3) /= ngpblks) call abor1("Error: dim 3 pgp")
    if (jf < 1) call abor1("Error: jf")
    if (jf+nl-1 > size(pgp,2)) call abor1("Error: jf")

    !$omp parallel do schedule(static)
    do ibl=1,ngpblks
      zgp(:,:,ibl) = pgp(:,jf:jf+nl-1,ibl)
    enddo
    !$omp end parallel do
    end associate
    if (lhook) call dr_hook('gpnorm->packfield2dn',1,zhook_handle)
  end subroutine packfield2dn

  subroutine setvsumstat2dn(dimg,gem,pgp,nl,nf,indf,zvsum,zmin,zmax)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: nl,nf,indf(nf)
    real(kind=jprb),intent(in) :: pgp(:,:,:)
    real(kind=jprb),intent(out) :: zvsum(:,:,:),zmin(:),zmax(:)

    integer(kind=jpim) :: k2,jl,jf,ibl,ioff
    real(kind=jprb) :: zminb(dimg%ngpblks,nf),zmaxb(dimg%ngpblks,nf)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->setvsumstat2dn',0,zhook_handle)
    associate(ngpblks=>dimg%ngpblks,nproma=>dimg%nproma,ngptot=>gem%ngptot)

    if (any(shape(zvsum) /= (/nproma,nf,ngpblks/))) call abor1("Error: dim zvsum")
    if (size(pgp,1) /= nproma) call abor1("Error: dim 1 pgp")
    if (size(pgp,3) /= ngpblks) call abor1("Error: dim 3 pgp")
    if (size(zmin) < nf.or.size(zmax) < nf) call abor1("Error: zmin/zmax")
    if (any(indf(1:nf) < 1)) call abor1("Error: dim pgp")
    if (any(indf(1:nf)+nl-1 > size(pgp,2))) call abor1("Error: dim pgp")

    !$omp parallel do schedule(static) private(k2,jl,jf,ioff)
    do ibl=1,ngpblks
      k2 = blocksize(ibl,nproma,ngptot)

      zvsum(:,:,ibl) = 0

      do jf=1,nf
        ioff = indf(jf)-1
        zminb(ibl,jf) = huge(0._jprb)
        zmaxb(ibl,jf) = -huge(0._jprb)

        do jl=1,nl
          zvsum(1:k2,jf,ibl) = zvsum(1:k2,jf,ibl)+pgp(1:k2,ioff+jl,ibl)
          zminb(ibl,jf) = min(zminb(ibl,jf),minval(pgp(1:k2,ioff+jl,ibl)))
          zmaxb(ibl,jf) = max(zmaxb(ibl,jf),maxval(pgp(1:k2,ioff+jl,ibl)))
        enddo
      enddo
    enddo
    !$omp end parallel do

    zmin(1:nf) = minval(zminb,1)
    zmax(1:nf) = maxval(zmaxb,1)
    end associate
    if (lhook) call dr_hook('gpnorm->setvsumstat2dn',1,zhook_handle)
  end subroutine setvsumstat2dn

  subroutine setvsumstat3d(dimg,gem,pgp,nl,nf,ind,zvsum,zmin,zmax,off)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: nl,nf,ind(nf)
    integer(kind=jpim),optional,intent(in) :: off
    real(kind=jprb),intent(in) :: pgp(:,:,:,:)
    real(kind=jprb),intent(out) :: zvsum(:,:,:),zmin(:),zmax(:)

    integer(kind=jpim) :: k2,jl,jf,ibl,ioff
    real(kind=jprb) :: zminb(dimg%ngpblks,nf),zmaxb(dimg%ngpblks,nf)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->setvsumstat3d',0,zhook_handle)
    associate(ngpblks=>dimg%ngpblks,nproma=>dimg%nproma,ngptot=>gem%ngptot)

    if (any(shape(zvsum) /= (/nproma,nf,ngpblks/))) call abor1("Error: dim zvsum")
    if (size(pgp,1) /= nproma) call abor1("Error: dim 1 pgp")
    if (size(pgp,4) /= ngpblks) call abor1("Error: dim 4 pgp")
    if (size(zmin) < nf.or.size(zmax) < nf) call abor1("Error: zmin/zmax")
    if (any(ind(1:nf) < 1)) call abor1("Error: dim pgp")
    if (any(ind(1:nf) > size(pgp,3))) call abor1("Error: dim pgp")

    ioff = setdefaulti(0,off)

    !$omp parallel do schedule(static) private(k2,jl,jf)
    do ibl=1,ngpblks
      k2 = blocksize(ibl,nproma,ngptot)

      zvsum(:,:,ibl) = 0

      do jf=1,nf
        zminb(ibl,jf) = huge(0._jprb)
        zmaxb(ibl,jf) = -huge(0._jprb)

        do jl=1,nl
          zvsum(1:k2,jf,ibl) = zvsum(1:k2,jf,ibl)+pgp(1:k2,ioff+jl,ind(jf),ibl)
          zminb(ibl,jf) = min(zminb(ibl,jf),minval(pgp(1:k2,ioff+jl,ind(jf),ibl)))
          zmaxb(ibl,jf) = max(zmaxb(ibl,jf),maxval(pgp(1:k2,ioff+jl,ind(jf),ibl)))
        enddo
      enddo
    enddo
    !$omp end parallel do

    zmin(1:nf) = minval(zminb,1)
    zmax(1:nf) = maxval(zmaxb,1)
    end associate
    if (lhook) call dr_hook('gpnorm->setvsumstat3d',1,zhook_handle)
  end subroutine setvsumstat3d

  subroutine gpnorm2d(dimg,gem,pgp,jf,zsum,zmin,zmax)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim) :: jf
    real(kind=jprb),intent(in) :: pgp(:,:,:)
    real(kind=jprb),intent(out) :: zsum(1),zmin(1),zmax(1)

    real(kind=jprb) :: zgp(dimg%nproma,1,dimg%ngpblks)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->gpnorm2d',0,zhook_handle)
    associate(nproma=>dimg%nproma,nresol=>dimg%nresol)

    if (size(pgp,2) == 1) then
      if (lelam) then
        call egpnorm_trans(pgp,1,nproma,zsum,zmin,zmax,.false.,nresol)
      else
        call gpnorm_trans(pgp,1,nproma,zsum,zmin,zmax,.false.,nresol)
      endif
    else
      call packfield2dn(dimg,gem,1,jf,pgp,zgp)

      if (lelam) then
        call egpnorm_trans(zgp,1,nproma,zsum,zmin,zmax,.false.,nresol)
      else
        call gpnorm_trans(zgp,1,nproma,zsum,zmin,zmax,.false.,nresol)
      endif
    endif
    end associate
    if (lhook) call dr_hook('gpnorm->gpnorm2d',1,zhook_handle)
  end subroutine gpnorm2d

  subroutine gpnorm2dn(dimg,gem,pgp,nl,jf,zsum,zmin,zmax,llev)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: nl,jf
    logical,intent(in) :: llev
    real(kind=jprb),intent(in) :: pgp(:,:,:)
    real(kind=jprb),intent(out) :: zsum(:),zmin(:),zmax(:)

    integer(kind=jpim) :: ind(1)
    real(kind=jprb),allocatable :: zgp(:,:,:)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->gpnorm2dn',0,zhook_handle)
    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,nresol=>dimg%nresol)

    if (jf+nl-1 > size(pgp,2)) call abor1("Error: nl > dim pgp")

    if (llev) then
      allocate(zgp(nproma,nl,ngpblks))

      call packfield2dn(dimg,gem,nl,jf,pgp,zgp)

      ! note: zmin/zmax are inout
      if (lelam) then
        call egpnorm_trans(zgp,nl,nproma,zsum(1:nl),zmin(1:nl),zmax(1:nl),.false.,nresol)
      else
        call gpnorm_trans(zgp,nl,nproma,zsum(1:nl),zmin(1:nl),zmax(1:nl),.false.,nresol)
      endif
    else
      allocate(zgp(nproma,1,ngpblks))

      ind(1) = jf
      call setvsumstat2dn(dimg,gem,pgp,nl,1,ind,zgp,zmin,zmax)

      ! note: zmin/zmax are inout
      if (lelam) then
        call egpnorm_trans(zgp,1,nproma,zsum(1:1),zmin(1:1),zmax(1:1),.true.,nresol)
      else
        call gpnorm_trans(zgp,1,nproma,zsum(1:1),zmin(1:1),zmax(1:1),.true.,nresol)
      endif

      zsum(1) = zsum(1)/nl
    endif

    deallocate(zgp)
    end associate
    if (lhook) call dr_hook('gpnorm->gpnorm2dn',1,zhook_handle)
  end subroutine gpnorm2dn

  subroutine gpnorm3d(dimg,gem,pgp,jf,zsum,zmin,zmax,llev,joff)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    integer(kind=jpim),intent(in) :: jf
    integer(kind=jpim),optional,intent(in) :: joff
    logical,intent(in) :: llev
    real(kind=jprb),intent(in) :: pgp(:,:,:,:)
    real(kind=jprb),intent(out) :: zsum(:),zmax(:),zmin(:)

    integer(kind=jpim) :: ind(1),nl,ioff
    real(kind=jprb),allocatable :: zgp(:,:,:)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->gpnorm3d',0,zhook_handle)
    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,nresol=>dimg%nresol)

    ! note: nflevg or nflevg+1
    ioff = setdefaulti(0,joff)
    nl = size(pgp,2)-ioff
    if (nl <= 0) call abor1("Error: nl <= 0")
    if (nl > size(pgp,2)) call abor1("Error: nl > dim pgp")

    if (llev) then
      if (nl > size(zsum)) call abor1("Error: nl > dim zsum")
      allocate(zgp(nproma,nl,ngpblks))

      call packfield3d(dimg,gem,nl,jf,pgp,zgp,joff)

      if (lelam) then
        call egpnorm_trans(zgp,nl,nproma,zsum(1:nl),zmin(1:nl),zmax(1:nl),.false.,nresol)
      else
        call gpnorm_trans(zgp,nl,nproma,zsum(1:nl),zmin(1:nl),zmax(1:nl),.false.,nresol)
      endif
    else
      allocate(zgp(nproma,1,ngpblks))

      ind(1) = jf
      call setvsumstat3d(dimg,gem,pgp,nl,1,ind,zgp,zmin,zmax,joff)

      ! note: zmin/zmax are inout
      if (lelam) then
        call egpnorm_trans(zgp,1,nproma,zsum(1:1),zmin(1:1),zmax(1:1),.true.,nresol)
      else
        call gpnorm_trans(zgp,1,nproma,zsum(1:1),zmin(1:1),zmax(1:1),.true.,nresol)
      endif

      zsum(1) = zsum(1)/nl
    endif

    deallocate(zgp)
    end associate
    if (lhook) call dr_hook('gpnorm->gpnorm3d',1,zhook_handle)
  end subroutine gpnorm3d

  subroutine printgpnorm(out,nl,zave,zmin,zmax,ldlevels,clabel,joff,zsd)
    integer(kind=jpim),intent(in) :: out,nl
    integer(kind=jpim),optional,intent(in) :: joff
    character(len=*),optional,intent(in) :: clabel
    logical,intent(in) :: ldlevels
    real(kind=jprb),intent(in) :: zave(nl),zmax(nl),zmin(nl)
    real(kind=jprb),optional,intent(in) :: zsd(nl)

    integer(kind=jpim) :: jl,ioff
    real(kind=jprd) :: zm
    character(len=3) :: cadv
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->printgpnorm',0,zhook_handle)
    cadv = "yes"
    if (present(zsd)) cadv = "no"

    if (present(clabel)) then
      write(out,"(' GPNORM ',a16,x,a10,2(x,a22))",advance=cadv) trim(clabel),"AVERAGE",&
        &"MINIMUM","MAXIMUM"
    else
      write(out,"(' GPNORM ',a16,x,a10,2(x,a22))",advance=cadv) "OUTPUT","AVERAGE",&
        &"MINIMUM","MAXIMUM"
    endif

    if (nl == 1) then
      write(out,"(9x,'AVE',3(x,e21.15))",advance=cadv) zave,zmin,zmax
      if (present(zsd)) write(out,"(x,e22.15)") zsd
    else
      ioff = setdefaulti(0,joff)
      zm = 0
      do jl=ioff+1,nl
        zm = zm+zave(jl)
      enddo

      write(out,"(9x,'AVE',3(x,e21.15))",advance=cadv) zm/(nl-ioff),&
        &real(minval(zmin(ioff+1:nl)),jprd),real(maxval(zmax(ioff+1:nl)),jprd)
      if (present(zsd)) write(out,"(x,e22.15)") sum(zsd(ioff+1:nl))/(nl-ioff)

      if (ldlevels) then
        do jl=ioff+1,nl
          write(out,"(9x,i4,3(x,e21.15))",advance=cadv) jl,zave(jl),zmin(jl),zmax(jl)
          if (present(zsd)) write(out,"(x,e22.15)") zsd(jl)
        enddo
      endif
    endif
    if (lhook) call dr_hook('gpnorm->printgpnorm',1,zhook_handle)
  end subroutine printgpnorm

  subroutine gpnorms3d(yddim,ydgem,nf,indf,clname,z3d,llev,off)
    type(tdim),intent(in) :: yddim
    type(tgem),intent(in) :: ydgem
    integer(kind=jpim),intent(in) :: nf,indf(nf)
    integer(kind=jpim),optional,intent(in) :: off
    character(len=*),intent(in) :: clname(nf)
    logical,intent(in) :: llev
    real(kind=jprb),intent(in) :: z3d(:,:,:,:)

    integer(kind=jpim) :: nl,jf,ioff
    real(kind=jprb),allocatable :: zgp(:,:,:),zave(:),zmax(:),zmin(:)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->gpnorms3d',0,zhook_handle)
    associate(nproma=>yddim%nproma)

    ! note: nflevg or nflevg+1
    ioff = setdefaulti(0,off)
    nl = size(z3d,2)-ioff
    if (nl <= 0) call abor1("Error: nl <= 0")
    if (nl > size(z3d,2)) call abor1("Error: nl > dim pgp")

    if (llev) then
      allocate(zgp(nproma,nl,yddim%ngpblks),zave(nl),zmin(nl),zmax(nl))

      do jf=1,nf
        call gpnorm3d(yddim,ydgem,z3d,indf(jf),zave,zmin,zmax,.true.,off)
        call printgpnorm(nulout,nl,zave,zmin,zmax,.true.,clname(jf))
      enddo

      deallocate(zgp,zave,zmin,zmax)
    else
      allocate(zgp(nproma,nf,yddim%ngpblks),zave(nf),zmin(nf),zmax(nf))

      call setvsumstat3d(yddim,ydgem,z3d,nl,nf,indf,zgp,zmin,zmax,off)

      ! note: zmin/zmax are inout
      if (lelam) then
        call egpnorm_trans(zgp,nf,nproma,zave,zmin,zmax,.true.,yddim%nresol)
      else
        call gpnorm_trans(zgp,nf,nproma,zave,zmin,zmax,.true.,yddim%nresol)
      endif

      if (myproc == 1.or.nproc == 1) then
        zave(:) = zave(:)/nl

        do jf=1,nf
          call printgpnorm(nulout,1,zave(jf),zmin(jf),zmax(jf),.false.,clname(jf))
        enddo
      endif

      deallocate(zgp,zave,zmin,zmax)
    endif
    end associate
    if (lhook) call dr_hook('gpnorm->gpnorms3d',1,zhook_handle)
  end subroutine gpnorms3d

  subroutine gpnorms2dn(yddim,ydgem,nl,nf,indf,clname,z3d,llev)
    type(tdim),intent(in) :: yddim
    type(tgem),intent(in) :: ydgem
    integer(kind=jpim),intent(in) :: nl,nf,indf(nf)
    character(len=*),intent(in) :: clname(nf)
    logical,intent(in) :: llev
    real(kind=jprb),intent(in) :: z3d(:,:,:)

    integer(kind=jpim) :: jf
    real(kind=jprb),allocatable :: zgp(:,:,:),zave(:),zmax(:),zmin(:)
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('gpnorm->gpnorms2dn',0,zhook_handle)
    associate(nproma=>yddim%nproma)

    if (nl <= 0) call abor1("Error: nl <= 0")
    if (any(indf(:)+nl-1 > size(z3d,2))) call abor1("Error: nl > dim pgp")

    if (llev) then
      allocate(zgp(nproma,nl,yddim%ngpblks),zave(nl),zmin(nl),zmax(nl))

      do jf=1,nf
        call gpnorm2dn(yddim,ydgem,z3d,nl,indf(jf),zave,zmin,zmax,.true.)
        call printgpnorm(nulout,nl,zave,zmin,zmax,.true.,clname(jf))
      enddo

      deallocate(zgp,zave,zmin,zmax)
    else
      allocate(zgp(nproma,nf,yddim%ngpblks),zave(nf),zmin(nf),zmax(nf))

      call setvsumstat2dn(yddim,ydgem,z3d,nl,nf,indf,zgp,zmin,zmax)

      ! note: zmin/zmax are inout
      if (lelam) then
        call egpnorm_trans(zgp,nf,nproma,zave,zmin,zmax,.true.,yddim%nresol)
      else
        call gpnorm_trans(zgp,nf,nproma,zave,zmin,zmax,.true.,yddim%nresol)
      endif

      do jf=1,nf
        call printgpnorm(nulout,1,zave(jf),zmin(jf),zmax(jf),.false.,clname(jf))
      enddo

      deallocate(zgp,zave,zmin,zmax)
    endif
    end associate
    if (lhook) call dr_hook('gpnorm->gpnorms2dn',1,zhook_handle)
  end subroutine gpnorms2dn
end module gpnorm
