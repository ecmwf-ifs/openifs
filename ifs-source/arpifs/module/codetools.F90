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

module codetools
  use parkind1,only: jpim,jprb
  use yomhook,only: lhook,dr_hook,jphook

  implicit none
contains
  elemental integer(kind=jpim) function ifelse(ltest,yes,no)
    logical,intent(in) :: ltest
    integer(kind=jpim),intent(in) :: yes,no

    if (ltest) then
      ifelse = yes
    else
      ifelse = no
    endif
  end function

  elemental real(kind=jprb) function ifelser(ltest,yes,no)
    logical,intent(in) :: ltest
    real(kind=jprb),intent(in) :: yes,no

    if (ltest) then
      ifelser = yes
    else
      ifelser = no
    endif
  end function

  integer(kind=jpim) function setdefaulti(val,x)
    integer(kind=jpim),intent(in) :: val
    integer(kind=jpim),optional,intent(in) :: x

    setdefaulti = val
    if (present(x)) setdefaulti = x
  end function

  logical function setdefaultl(val,x)
    logical,intent(in) :: val
    logical,optional,intent(in) :: x

    setdefaultl = val
    if (present(x)) setdefaultl = x
  end function

  real(kind=jprb) function setdefaultr(val,x)
    real(kind=jprb),intent(in) :: val
    real(kind=jprb),optional,intent(in) :: x

    setdefaultr = val
    if (present(x)) setdefaultr = x
  end function

  subroutine setptrdefaulti(xp,x,val)
    integer(kind=jpim),pointer,intent(inout) :: xp
    integer(kind=jpim),target,intent(inout) :: x
    integer(kind=jpim),intent(in) :: val

    xp => x
    xp = val
  end subroutine setptrdefaulti

  subroutine setptrdefaultl(xp,x,val)
    logical,pointer,intent(inout) :: xp
    logical,target,intent(inout) :: x
    logical,intent(in) :: val

    xp => x
    xp = val
  end subroutine setptrdefaultl

  subroutine setptrdefaultr(xp,x,val)
    real(kind=jprb),pointer,intent(inout) :: xp
    real(kind=jprb),target,intent(inout) :: x
    real(kind=jprb),intent(in) :: val

    xp => x
    xp = val
  end subroutine setptrdefaultr

  subroutine setptrdefaultc(xp,x,val)
    character(len=*),pointer,intent(inout) :: xp
    character(len=*),target,intent(inout) :: x
    character(len=*),intent(in) :: val

    xp => x
    xp = val
  end subroutine setptrdefaultc

  subroutine setptrdefaulti1(xp,x,val)
    integer(kind=jpim),pointer,intent(inout) :: xp(:)
    integer(kind=jpim),target,intent(inout) :: x(:)
    integer(kind=jpim),intent(in) :: val

    xp => x
    xp(:) = val
  end subroutine setptrdefaulti1

  subroutine setptrdefaultl1(xp,x,val)
    logical,pointer,intent(inout) :: xp(:)
    logical,target,intent(inout) :: x(:)
    logical,intent(in) :: val

    xp => x
    xp(:) = val
  end subroutine setptrdefaultl1

  subroutine setptrdefaultr1(xp,x,val)
    real(kind=jprb),pointer,intent(inout) :: xp(:)
    real(kind=jprb),target,intent(inout) :: x(:)
    real(kind=jprb),intent(in) :: val

    xp => x
    xp(:) = val
  end subroutine setptrdefaultr1

  subroutine setptrdefaultc1(xp,x,val)
    character(len=*),pointer,intent(inout) :: xp(:)
    character(len=*),target,intent(inout) :: x(:)
    character(len=*),intent(in) :: val

    xp => x
    xp(:) = val
  end subroutine setptrdefaultc1

  subroutine setptrdefaulti2(xp,x,val)
    integer(kind=jpim),pointer,intent(inout) :: xp(:,:)
    integer(kind=jpim),target,intent(inout) :: x(:,:)
    integer(kind=jpim),intent(in) :: val

    xp => x
    xp(:,:) = val
  end subroutine setptrdefaulti2

  subroutine setptrdefaultl2(xp,x,val)
    logical,pointer,intent(inout) :: xp(:,:)
    logical,target,intent(inout) :: x(:,:)
    logical,intent(in) :: val

    xp => x
    xp(:,:) = val
  end subroutine setptrdefaultl2

  subroutine setptrdefaultr2(xp,x,val)
    real(kind=jprb),pointer,intent(inout) :: xp(:,:)
    real(kind=jprb),target,intent(inout) :: x(:,:)
    real(kind=jprb),intent(in) :: val

    xp => x
    xp(:,:) = val
  end subroutine setptrdefaultr2

  subroutine setptrdefaultc2(xp,x,val)
    character(len=*),pointer,intent(inout) :: xp(:,:)
    character(len=*),target,intent(inout) :: x(:,:)
    character(len=*),intent(in) :: val

    xp => x
    xp(:,:) = val
  end subroutine setptrdefaultc2

  integer(kind=jpim) function addindex(i,n)
    integer(kind=jpim),intent(in) :: n
    integer(kind=jpim),intent(inout) :: i

    i = i+n
    addindex = i
  end function

  integer(kind=jpim) function indexadd(i,n)
    integer(kind=jpim),intent(in) :: n
    integer(kind=jpim),intent(inout) :: i

    indexadd = i+1
    i = i+n
  end function

  real(kind=jprb) function shamean(z,n)
    real(kind=jprb),intent(in) :: z(*)
    integer(kind=jpim),intent(in) :: n

    integer(kind=jpim) :: i,ni,off
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("SETVALUE",0,zhook_handle)

    ni = sqrt(real(n,jprb))
    ! assert that last off < n
    if (ni*(ni+1) >= n) ni = ni-1

    shamean = 0
    off = 0
    if (ni > 1) then
      do i=1,ni
        shamean = (shamean+(2*mod(i,2)-1)*sum(z(off+1:off+i))/i)/2
        off = off+i
      enddo

      do i=ni,1,-1
        shamean = (shamean-(2*mod(i,2)-1)*sum(z(off+1:off+i))/i)/2
        off = off+i
      enddo
    endif

    shamean = (shamean+sum(z(off+1:n))/(n-off))/2
  end function

  subroutine stat2d(out,z,np,nf,nb)
    real(kind=jprb) :: z(:,:,:)
    integer(kind=jpim),intent(in) :: out,np,nf,nb

    integer(kind=jpim) :: i,nz
    real(kind=jprb) :: m
    real(kind=jphook) :: zhook_handle

    if (nf == 0) then
      print*,"no fields"
      return
    endif

    if (lhook) call dr_hook("STAT2D",0,zhook_handle)

    nz = np*nb

    do i=1,nf
      m = sum(z(:,i,:))/nz
      write(out,"('#',i0,':',4(x,g0))") i,minval(z(:,i,:)),maxval(z(:,i,:)),&
        shamean(z(:,i,:),nz),sum(z(:,i,:)**2)/nz-m**2
    enddo

    if (lhook) call dr_hook("STAT2D",1,zhook_handle)
  end subroutine stat2d

  subroutine stat2dn(out,z,np,nl,nf,nb)
    real(kind=jprb) :: z(:,:,:)
    integer(kind=jpim),intent(in) :: out,np,nl,nf,nb

    integer(kind=jpim) :: i,i1,i2,nz
    real(kind=jprb) :: m
    real(kind=jphook) :: zhook_handle

    if (nf == 0) then
      print*,"no fields"
      return
    endif

    if (lhook) call dr_hook("STAT2DN",0,zhook_handle)

    nz = np*nl*nb

    do i=1,nf
      i2 = i*nl
      i1 = i2-nl+1
      m = sum(z(:,i1:i2,:))/nz
      write(out,"('#',i0,':',4(x,g0))") i,minval(z(:,i1:i2,:)),&
        maxval(z(:,i1:i2,:)),shamean(z(:,i1:i2,:),nz),&
        sqrt(sum(z(:,i1:i2,:)**2)/nz-m**2)
    enddo

    if (lhook) call dr_hook("STAT2DN",1,zhook_handle)
  end subroutine stat2dn

  subroutine stat3d(out,z,np,nl,nf,nb)
    real(kind=jprb) :: z(:,:,:,:)
    integer(kind=jpim),intent(in) :: out,np,nl,nf,nb

    integer(kind=jpim) :: i,nz
    real(kind=jprb) :: m
    real(kind=jphook) :: zhook_handle

    if (nf == 0) then
      print*,"no fields"
      return
    endif

    if (lhook) call dr_hook("STAT3D",0,zhook_handle)

    nz = np*nl*nb

    do i=1,nf
      m = sum(z(:,:,i,:))/nz
      write(out,"('#',i0,':',4(x,g0))") i,minval(z(:,:,i,:)),maxval(z(:,:,i,:)),&
        shamean(z(:,:,i,:),nz),sqrt(sum((z(:,:,i,:)-m)**2)/nz)
    enddo

    if (lhook) call dr_hook("STAT3D",1,zhook_handle)
  end subroutine stat3d

  subroutine statb2d(out,z,np,nf)
    real(kind=jprb) :: z(np,*)
    integer(kind=jpim),intent(in) :: out,np,nf

    integer(kind=jpim) :: i
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("STATB2D",0,zhook_handle)

    do i=1,nf
      write(out,"('#',i0,':',a)") i,cstatb2d(z(:,i),np)
    enddo

    if (lhook) call dr_hook("STATB2D",1,zhook_handle)
  end subroutine statb2d

  subroutine statb3d(out,z,np,nl,nf)
    real(kind=jprb) :: z(np,nl,*)
    integer(kind=jpim),intent(in) :: out,np,nl,nf

    integer(kind=jpim) :: i
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("STATB3D",0,zhook_handle)

    do i=1,nf
      write(out,"('#',i0,':',a)") i,cstatb3d(z(:,:,i),np,nl)
    enddo

    if (lhook) call dr_hook("STATB3D",1,zhook_handle)
  end subroutine statb3d

  character(len=120) function cstatb2d(z,np)
    real(kind=jprb) :: z(np)
    integer(kind=jpim),intent(in) :: np

    real(kind=jprb) :: m
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("CSTATB2D",0,zhook_handle)

    m = sum(z)/np
    write(cstatb2d,"(5(x,g0))") minval(z),m,maxval(z),shamean(z,np),&
      sqrt(sum((z-m)**2)/np)

    if (lhook) call dr_hook("CSTATB2D",1,zhook_handle)
  end function

  character(len=120) function cstatb3d(z,np,nl)
    real(kind=jprb) :: z(np,nl)
    integer(kind=jpim),intent(in) :: np,nl

    integer(kind=jpim) :: nz
    real(kind=jprb) :: m
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook("CSTATB3D",0,zhook_handle)

    nz = np*nl

    m = sum(z)/nz
    write(cstatb3d,"(5(x,g0))") minval(z),m,maxval(z),shamean(z,nz),&
      sqrt(sum((z-m)**2)/nz)

    if (lhook) call dr_hook("CSTATB3D",1,zhook_handle)
  end function
end module codetools
