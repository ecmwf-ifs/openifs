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

! module for 'nproma' blocks management: utility routines
! original by H Petithomme, 2019
module blocks
  use parkind1,only: jpim,jprb
  use yomhook,only: lhook,dr_hook,jphook
  use codetools,only: setdefaultl

  implicit none
contains
  integer(kind=jpim) function blockcount(nproma,ngptot)
    integer(kind=jpim),intent(in) :: nproma,ngptot

    blockcount = (ngptot-1)/nproma+1
  end function

  integer(kind=jpim) function blocksize(ib,nproma,ngptot)
    integer(kind=jpim),intent(in) :: ib,nproma,ngptot

    blocksize = min(ngptot-(ib-1)*nproma,nproma)
  end function

  subroutine block2contiguous1(nproma,ngpblks,ngptot,nfield,ip,zb,z,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nfield,ip
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: zb(nproma,nfield,ngpblks)
    real(kind=jprb),intent(out) :: z(ngptot)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS1",0,zhook_handle)

    !$omp parallel private(joff,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks
      joff = (ibl-1)*nproma
      z(joff+1:joff+nproma) = zb(:,ip,ibl)
    enddo
    !$omp end do nowait

    !$omp single
    joff = (ngpblks-1)*nproma
    np = blocksize(ngpblks,nproma,ngptot)
    z(joff+1:joff+np) = zb(1:np,ip,ngpblks)
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS1",1,zhook_handle)
  end subroutine block2contiguous1

  subroutine block2contiguous1n(nproma,ngpblks,ngptot,nlevel,nfield,ip,zb,z,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nlevel,nfield,ip
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: zb(nproma,nlevel,nfield,ngpblks)
    real(kind=jprb),intent(out) :: z(nproma,nlevel)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS1N",0,zhook_handle)

    !$omp parallel private(joff,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks-1
      joff = (ibl-1)*nproma
      z(joff+1:joff+nproma,:) = zb(:,:,ip,ibl)
    enddo
    !$omp end do nowait

    !$omp single
    joff = (ngpblks-1)*nproma
    np = blocksize(ngpblks,nproma,ngptot)
    z(joff+1:joff+np,:) = zb(1:np,:,ip,ngpblks)
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS1N",1,zhook_handle)
  end subroutine block2contiguous1n

  subroutine block2contiguous(nproma,ngpblks,ngptot,nfield,zb,z,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nfield
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: zb(nproma,nfield,ngpblks)
    real(kind=jprb),intent(out) :: z(ngptot,nfield)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS",0,zhook_handle)

    !$omp parallel private(joff,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks-1
      joff = (ibl-1)*nproma
      z(joff+1:joff+nproma,:) = zb(:,:,ibl)
    enddo
    !$omp end do nowait

    !$omp single
    joff = (ngpblks-1)*nproma
    np = blocksize(ngpblks,nproma,ngptot)
    z(joff+1:joff+np,:) = zb(1:np,:,ngpblks)
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("BLOCK2CONTIGUOUS",1,zhook_handle)
  end subroutine block2contiguous

  subroutine contiguous2block1(nproma,ngpblks,ngptot,nfield,ip,z,zb,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nfield,ip
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: z(ngptot)
    real(kind=jprb),intent(out) :: zb(nproma,nfield,ngpblks)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("CONTIGUOUS2BLOCK1",0,zhook_handle)

    !$omp parallel private(joff,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks-1
      joff = (ibl-1)*nproma
      zb(:,ip,ibl) = z(joff+1:joff+nproma)
    enddo
    !$omp end do nowait

    !$omp single
    joff = (ngpblks-1)*nproma
    np = blocksize(ngpblks,nproma,ngptot)
    zb(1:np,ip,ngpblks) = z(joff+1:joff+np)
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("CONTIGUOUS2BLOCK1",1,zhook_handle)
  end subroutine contiguous2block1

  subroutine contiguous2block1n(nproma,ngpblks,ngptot,nlevel,nfield,ip,z,zb,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nlevel,nfield,ip
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: z(ngptot,nlevel)
    real(kind=jprb),intent(out) :: zb(nproma,nlevel,nfield,ngpblks)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("CONTIGUOUS2BLOCK1N",0,zhook_handle)

    !$omp parallel private(joff,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks-1
      joff = (ibl-1)*nproma
      zb(:,:,ip,ibl) = z(joff+1:joff+nproma,:)
    enddo
    !$omp end do nowait

    !$omp single
    joff = (ngpblks-1)*nproma
    np = blocksize(ngpblks,nproma,ngptot)
    zb(1:np,:,ip,ngpblks) = z(joff+1:joff+np,:)
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("CONTIGUOUS2BLOCK1N",1,zhook_handle)
  end subroutine contiguous2block1n

  subroutine blockvsumraw(nproma,ngpblks,ngptot,nlevel,nfield,ip,z,zsum,lomp)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,ngptot,nlevel,nfield,ip
    logical,optional,intent(in) :: lomp
    real(kind=jprb),intent(in) :: z(nproma,nlevel,nfield,ngpblks)
    real(kind=jprb),intent(out) :: zsum(nproma,ngpblks)

    integer(kind=jpim) :: ibl,jl,np
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("BLOCKVSUMRAW",0,zhook_handle)

    zsum(:,:) = 0

    !$omp parallel private(jl,np) if (setdefaultl(.false.,lomp))
    !$omp do schedule(static)
    do ibl=1,ngpblks-1
      do jl=1,nlevel
        zsum(:,ibl) = zsum(:,ibl)+z(:,jl,ip,ibl)
      enddo
    enddo
    !$omp end do nowait

    !$omp single
    np = blocksize(ngpblks,nproma,ngptot)
    do jl=1,nlevel
      zsum(:,ngpblks) = zsum(:,ngpblks)+z(:,jl,ip,ngpblks)
    enddo
    !$omp end single
    !$omp end parallel

    if (lhook) call dr_hook("BLOCKVSUMRAW",1,zhook_handle)
  end subroutine blockvsumraw
end module blocks
