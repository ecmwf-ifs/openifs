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

! module for mass and water conservation, mainly for long runs (climate)
! original by A Voldoire, routines conservini/conserv

module conserve
  use parkind1,only: jpim,jprb
  use yomlun,only: nulout
  use yomcst,only: rg,rcpd,rcpv,rcw,rcs
  use yomct0,only: lcorwat
  use disgrid_mod,only: disgrid_send,disgrid_recv
  use diwrgrid_mod,only: diwrgrid_send,diwrgrid_recv
  use mpl_module,only: mpl_broadcast
  use yomgppb,only: gparbuf
  use yomcfu,only: tcfu
  use yommp0,only: myproc,my_region_ns,my_region_ew
  use type_geometry,only: geometry
  use yomdim,only: tdim
  use yomdimv,only: tdimv
  use yomgem,only: tgem
  use yomvert,only: tvab
  use yommp,only: tmp
  use yomrip,only: trip
  use yom_ygfl,only: type_gfld
  use yomgfl,only: tgfl
  use spectral_fields_data,only: spectral_field
  use surface_fields_mix,only: tsurf
  use yomphy,only: tphy
  use yomparar,only: tparar
  use yomhook,only: lhook,dr_hook,jphook
  use blocks
  use codetools,only: addindex
  use yomxios, only: lxios

  implicit none

  private
  public :: conservini,conserv

  integer(kind=jpim),parameter :: proc0=1
  real(kind=jprb) :: vtotwat,vdrymass

#include "inv_trans.h"
#include "dir_trans.h"
contains
  subroutine conservini(geo,ygfl,phy,sp,pgfl,ldcorm)
    type(geometry),intent(in) :: geo
    type(type_gfld),intent(in) :: ygfl
    type(tphy),intent(in) :: phy
    type(spectral_field),intent(in) :: sp
    real(kind=jprb),intent(in) :: pgfl(geo%yrdim%nproma,geo%yrdimv%nflevg,ygfl%ndim,&
      geo%yrdim%ngpblks)
    logical,intent(in) :: ldcorm

    integer(kind=jpim) :: jp,ifld,irw,igm,ipsf,ipdryf,ipvf,iener,liquid,ice,rain,snow
    real(kind=jprb),allocatable :: zweight(:),zphis(:)
    real(kind=jprb),allocatable :: zsendg(:,:),zh(:,:),zrr(:,:)
    real(kind=jprb),allocatable :: zpq(:,:,:)
    real(kind=jprb),allocatable,target :: zsend(:,:)
    real(kind=jprb),contiguous,pointer :: zpsf(:),zpvf(:)
    real(kind=jprb) :: ztotmass
    real(kind=jphook) :: zhook_handle

    if (lhook) call dr_hook('conservini',0,zhook_handle)

    associate(dimg=>geo%yrdim,dimv=>geo%yrdimv,gem=>geo%yrgem,vab=>geo%YRVERT_GEOM%yrvab,&
      mp=>geo%yrmp,gsgeom=>geo%yrgsgeom_nb,csgleg=>geo%yrcsgleg,lcondwt=>phy%lcondwt,&
      lgpcmt=>phy%lgpcmt)

    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,nflevg=>dimv%nflevg,&
      nspec2=>dimg%nspec2,ngptot=>gem%ngptot,ngptotg=>gem%ngptotg,rw=>csgleg%rw,&
      gm=>gsgeom%gm,nbsetsp=>mp%nbsetsp,nbsetlev=>mp%nbsetlev)

    irw = 1
    igm = 2
    ifld = 2

    if (ldcorm) then
      ipsf = addindex(ifld,1)
      ipdryf = addindex(ifld,1)
    endif

    if (lcorwat) ipvf = addindex(ifld,1)

    allocate(zsend(ngptot,ifld))

    call setprocfield(mp,ngptot,rw,zsend(:,irw))

    ! optim: no way to avoid copying
    !$omp parallel do
    !dir$ ivdep
    !cdir nodep
    do jp=1,ngptot
      zsend(jp,igm) = gm(jp)
    enddo
    !$omp end parallel do

    if (ldcorm) then
      zpsf => zsend(:,ipsf)
    else
      allocate(zpsf(ngptot))
    endif

    if (lcorwat) then
      zpvf => zsend(:,ipvf)
    else
      allocate(zpvf(ngptot))
    endif

    call sptrans_spsc2(nproma,ngpblks,nspec2,ngptot,nbsetsp,sp%sp,zpsf)

    !$omp parallel do
    !dir$ ivdep
    !cdir nodep
    do jp=1,ngptot
      zpsf(jp) = exp(zpsf(jp))
    enddo
    !$omp end parallel do

    allocate(zh(ngptot,nflevg))

    allocate(zpq(nproma,nflevg,ngpblks))
    call inv_trans(pspscalar=sp%q,kproma=nproma,pgp=zpq,kvsetsc=nbsetlev)
    call block2contiguous(nproma,ngpblks,ngptot,nflevg,zpq,zh,lomp=.true.)
    deallocate(zpq)

    zpvf(:) = 0
    call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zh,zpvf)

    deallocate(zh)

    if (ldcorm) then
      !$omp parallel do
      !dir$ ivdep
      !cdir nodep
      do jp=1,ngptot
        zsend(jp,ipdryf) = zpsf(jp)-zpvf(jp)
      enddo
      !$omp end parallel do
    endif

    if (lcorwat) then
      allocate(zrr(ngptot,nflevg))

      if (lcondwt) then
        call condensatesind(ygfl,liquid,ice,rain,snow)
        call condpre(dimg,dimv,gem,ygfl,pgfl,liquid,ice,rain,snow,zrr)
        call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zrr,zpvf)
      endif

      if (lgpcmt) then
        call convcondensatesind(ygfl,liquid,ice,rain,snow)
        call condpre(dimg,dimv,gem,ygfl,pgfl,liquid,ice,rain,snow,zrr)
        call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zrr,zpvf)
      endif

      deallocate(zrr)
    endif

    if (.not.ldcorm) deallocate(zpsf)
    if (.not.lcorwat) deallocate(zpvf)

    if (myproc == proc0) then
      allocate(zsendg(ngptotg,ifld),zweight(ngptotg))

      call diwrgrid_recv(geo,ifld,zsend,1,zsendg)

      call gpweights(dimg,gem,zsendg(:,irw),zsendg(:,igm),zweight)

      if (ldcorm) then
        vdrymass = sum(zsendg(:,ipdryf)*zweight(:))
        ztotmass = sum(zsendg(:,ipsf)*zweight(:))
        write(nulout,"('conservini: total and dry masses',2(x,f15.7))")&
          ztotmass,vdrymass
      endif

      if (lcorwat) then
        vtotwat = sum(zsendg(:,ipvf)*zweight(:))/rg
        write(nulout,"('conservini: total atm. water mass ',f15.7)") vtotwat
      endif

      deallocate(zweight,zsendg)
    else
      call diwrgrid_send(gem,1,ifld,zsend,1)
    endif

    deallocate(zsend)
    end associate
    end associate

    if (lhook) call dr_hook('conservini',1,zhook_handle)
  end subroutine conservini

  subroutine conserv(geo,rip,ygfl,phy,parar,sp,surf,ydcfu,pgfl,ldcorm)
    type(geometry),intent(in) :: geo
    type(trip),intent(in) :: rip
    type(type_gfld),intent(in) :: ygfl
    type(tphy),intent(in) :: phy
    type(tparar),intent(in) :: parar
    type(spectral_field),intent(in) :: sp
    type(tsurf),intent(in) :: surf
    type(tcfu),intent(inout) :: ydcfu
    real(kind=jprb),intent(in) :: pgfl(geo%yrdim%nproma,geo%yrdimv%nflevg,ygfl%ndim,&
      geo%yrdim%ngpblks)
    logical,intent(in) :: ldcorm

    integer(kind=jpim) :: ifld,jfl,jp,jf,ibl,joff,k1,k2,np,irw,igm,ipsf,ipdryf,ievasf,&
      iprpar,ipvf,ispvf,iprparl,iprparn,iphis,iflxt,ifts,ifsols,liquid,ice,rain,snow
    real(kind=jprb) :: zapcorm,zdrymass,ztotwat,zda,zdb,zesuf,zadd,zpr,zratio(1),zz
    real(kind=jphook) :: zhook_handle
    real(kind=jprb),allocatable :: zweight(:),zsendg(:,:),zh(:,:),zrr(:,:),zrrcv(:,:)
    real(kind=jprb),allocatable,target :: zsend(:,:)
    real(kind=jprb),allocatable :: zpq(:,:,:)
    real(kind=jprb),contiguous,pointer :: zpsf(:),zpvf(:),zspvf(:),zpdryf(:),&
      zevasf(:),zprpar(:),zprparl(:),zprparn(:)

#include "xsend.intfb.h"

    if (lhook) call dr_hook('conserv',0,zhook_handle)

    associate(dimg=>geo%yrdim,dimv=>geo%yrdimv,gem=>geo%yrgem,vab=>geo%YRVERT_GEOM%yrvab,&
      mp=>geo%yrmp,gsgeom=>geo%yrgsgeom_nb,csgleg=>geo%yrcsgleg,lcondwt=>phy%lcondwt,&
      lgpcmt=>phy%lgpcmt)

    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,nflevg=>dimv%nflevg,&
      nspec2=>dimg%nspec2,ngptot=>gem%ngptot,ngptotg=>gem%ngptotg,nbsetsp=>mp%nbsetsp,&
      nbsetlev=>mp%nbsetlev,tstep=>rip%tstep,rw=>csgleg%rw,gm=>gsgeom%gm,&
      sd_vh=>surf%sd_vh,sp_rr=>surf%sp_rr,ysd_vh=>surf%ysd_vh,ysp_rr=>surf%ysp_rr,&
      ycfupt=>ydcfu%ycfupt,cfubuf_b=>ydcfu%cfubuf_b)

    irw = 1
    igm = 2
    ipsf = 3
    ispvf = 4
    ifld = 4

    if (ldcorm) ipdryf = addindex(ifld,1)

    if (lcorwat) then
      ievasf = addindex(ifld,1)
      ipvf = addindex(ifld,1)
      iprpar = addindex(ifld,1)
      iprparl = addindex(ifld,1)
      iprparn = addindex(ifld,1)
    endif

    allocate(zsend(ngptot,ifld))

    !$omp parallel do
    !dir$ ivdep
    !cdir nodep
    do jp=1,ngptot
      zsend(jp,igm) = gm(jp)
    enddo
    !$omp end parallel do

    zpsf => zsend(:,ipsf)
    zspvf => zsend(:,ispvf)

    if (ldcorm) zpdryf => zsend(:,ipdryf)

    if (lcorwat) then
      zpvf => zsend(:,ipvf)
      zevasf => zsend(:,ievasf)
      zprpar => zsend(:,iprpar)
      zprparl => zsend(:,iprparl)
      zprparn => zsend(:,iprparn)
    else
      allocate(zpvf(ngptot))
    endif

    call setprocfield(mp,ngptot,rw,zsend(:,irw))

    call sptrans_spsc2(nproma,ngpblks,nspec2,ngptot,nbsetsp,sp%sp,zpsf)

    !$omp parallel do
    !dir$ ivdep
    !cdir nodep
    do jp=1,ngptot
      zpsf(jp) = exp(zpsf(jp))
    enddo
    !$omp end parallel do

    allocate(zh(ngptot,nflevg))

    allocate(zpq(nproma,nflevg,ngpblks))
    call inv_trans(pspscalar=sp%q,kproma=nproma,pgp=zpq,kvsetsc=nbsetlev)
    call block2contiguous(nproma,ngpblks,ngptot,nflevg,zpq,zh)
    deallocate(zpq)

    zpvf(:) = 0
    zspvf(:) = 0
    call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zh,zpvf,zspvf)

    deallocate(zh)

    if (ldcorm) then
      !$omp parallel do
      !dir$ ivdep
      !cdir nodep
      do jp=1,ngptot
        zsend(jp,ipdryf) = zpsf(jp)-zpvf(jp)
      enddo
      !$omp end parallel do
    endif

    if (lcorwat) then
      allocate(zrr(ngptot,nflevg))

      if (lcondwt) then
        call condensatesind(ygfl,liquid,ice,rain,snow)
        call condpre(dimg,dimv,gem,ygfl,pgfl,liquid,ice,rain,snow,zrr)
        call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zrr,zpvf,zspvf)
      endif

      if (lgpcmt) then
        call convcondensatesind(ygfl,liquid,ice,rain,snow)
        call condpre(dimg,dimv,gem,ygfl,pgfl,liquid,ice,rain,snow,zrr)
        call blockvsum(dimg,ngptot,nflevg,vab,zpsf,zrr,zpvf,zspvf)
      endif

      deallocate(zrr)

      call block2contiguous1(nproma,ngpblks,ngptot,size(sd_vh,2),ysd_vh%yeva%mp,sd_vh,&
        zevasf)

      if (parar%ngpar == 0) call abor1("Error: no gp parameter")

      call block2contiguous1(nproma,ngpblks,ngptot,size(gparbuf,2),parar%mrain,gparbuf,&
        zprparl,lomp=.true.)
      call block2contiguous1(nproma,ngpblks,ngptot,size(gparbuf,2),parar%msnow,gparbuf,&
        zprparn,lomp=.true.)

      !$omp parallel do
      !dir$ ivdep
      !cdir nodep
      do jp=1,ngptot
        zprpar(jp) = zprparl(jp)+zprparn(jp)
      enddo
      !$omp end parallel do
    endif

    if (myproc == proc0) then
      allocate(zsendg(ngptotg,ifld),zweight(ngptotg))

      !$! call disgrid_recv(geo,proc0,ifld,zsendg,1)
      call diwrgrid_recv(geo,ifld,zsend,1,zsendg)

      call gpweights(dimg,gem,zsendg(:,irw),zsendg(:,igm),zweight)

      if (ldcorm.or.lcorwat) zadd = sum(zsendg(:,ispvf)*zweight(:))

      if (ldcorm) then
        zdrymass = sum(zsendg(:,ipdryf)*zweight(:))
        zapcorm = (vdrymass-zdrymass)/(1-zadd)

        write(nulout,"('current/former dry masses + correction:',3(x,f15.7))")&
          zdrymass,vdrymass,zapcorm

        zsendg(:,ipsf) = zsendg(:,ipsf)+zapcorm

        ifld = ifld+1
        call disgrid_send(geo,1,zsendg(:,ipsf),ifld,zpsf)
      else
        zapcorm = 0
      endif

      if (lcorwat) then
        zpr = sum(zsendg(:,iprpar)*zweight(:))*tstep
        ztotwat = (sum(zsendg(:,ipvf)*zweight(:))+zapcorm*zadd)/rg

        if (zpr > epsilon(1._jprb)) then
          zesuf = sum(zsendg(:,ievasf)*zweight(:))*tstep
          zratio = (vtotwat-ztotwat+zesuf)/zpr
        else
          zratio = 1
        endif

        write(nulout,"('current/former water masses + correction ratio:',2(x,f15.7),&
          &x,f15.12)") ztotwat,vtotwat,zratio

        vtotwat = ztotwat

        ifld = ifld+1
        call mpl_broadcast(zratio,ifld,proc0,cdstring="conserv-wat:")
      endif

      deallocate(zsendg)
    else
      call diwrgrid_send(gem,proc0,ifld,zsend,1)

      if (ldcorm) then
        ifld = ifld+1
        call disgrid_recv(geo,proc0,1,zpsf,ifld)
      endif

      if (lcorwat) then
        ifld = ifld+1
        call mpl_broadcast(zratio,ifld,proc0,cdstring="conserv-wat:")
      endif
    endif

    if (ldcorm) then
      !$omp parallel do
      !dir$ ivdep
      !cdir nodep
      do jp=1,ngptot
        zpsf(jp) = log(zpsf(jp))
      enddo
      !$omp end parallel do

      call gptrans_spsc2(nproma,ngpblks,nspec2,ngptot,nbsetsp,zpsf,sp%sp)
    endif

    deallocate(zsend)

    if (lcorwat) then
      ! note: size of last block not taken into account (for easiness)
      !$omp parallel do
      do ibl=1,ngpblks
        gparbuf(:,parar%mrain,ibl) = gparbuf(:,parar%mrain,ibl)*zratio(1)
        gparbuf(:,parar%msnow,ibl) = gparbuf(:,parar%msnow,ibl)*zratio(1)
      enddo
      !$omp end parallel do

      if (ydcfu%nfdcfu > 0) then
        zz = tstep*zratio(1)

        !$omp parallel do private(np,jf,k1,k2,jfl,jp)
        do ibl=1,ngpblks
          np = blocksize(ibl,nproma,ngptot)

          k1 = 1
          do jf=1,ydcfu%ntypcfu
            k2 = k1+ydcfu%type_cfu(jf)%ilev-1

            if (k1 == ycfupt%mfplcl) then
              do jfl=k1,k2
                !dir$ ivdep
                !cdir nodep
                do jp=1,np
                  cfubuf_b(jp,jfl,ibl) = cfubuf_b(jp,jfl,ibl)+sd_vh(jp,ysd_vh%ypcl%mp,ibl)*zz
                enddo
              enddo
            else if (k1 == ycfupt%mfplsl) then
              do jfl=k1,k2
                !dir$ ivdep
                !cdir nodep
                do jp=1,np
                  cfubuf_b(jp,jfl,ibl) = cfubuf_b(jp,jfl,ibl)+sd_vh(jp,ysd_vh%ypsl%mp,ibl)*zz
                enddo
              enddo
            else if (k1 == ycfupt%mfplcn) then
              do jfl=k1,k2
                !dir$ ivdep
                !cdir nodep
                do jp=1,np
                  cfubuf_b(jp,jfl,ibl) = cfubuf_b(jp,jfl,ibl)+sd_vh(jp,ysd_vh%ypcn%mp,ibl)*zz
                enddo
              enddo
            else if (k1 == ycfupt%mfplsn) then
              do jfl=k1,k2
                !dir$ ivdep
                !cdir nodep
                do jp=1,np
                  cfubuf_b(jp,jfl,ibl) = cfubuf_b(jp,jfl,ibl)+sd_vh(jp,ysd_vh%ypsn%mp,ibl)*zz
                enddo
              enddo
            endif

            k1 = k2+1
          enddo
          if (lxios) then
            call xsend('prlic',  sd_vh(1:np, ysd_vh%ypcl%mp, ibl)*zratio(1))
            call xsend('prlils', sd_vh(1:np, ysd_vh%ypsl%mp, ibl)*zratio(1))
            call xsend('prsnc',  sd_vh(1:np, ysd_vh%ypcn%mp, ibl)*zratio(1))
            call xsend('prsnls', sd_vh(1:np, ysd_vh%ypsn%mp, ibl)*zratio(1))
          endif 
        enddo
        !$omp end parallel do
      endif
    else
      deallocate(zpvf)
    endif
    end associate
    end associate

    if (lhook) call dr_hook('conserv',1,zhook_handle)
  end subroutine conserv

  subroutine setprocfield(mp,ngptot,xgeo,z)
    type(tmp),intent(in) :: mp
    integer(kind=jpim),intent(in) :: ngptot
    real(kind=jprb),intent(in) :: xgeo(:)
    real(kind=jprb),intent(out) :: z(ngptot)

    integer(kind=jpim) :: k1,k2,jgl

    associate(nonl=>mp%nonl,nlstlat=>mp%nlstlat,nptrfloff=>mp%nptrfloff,&
      nfrstloff=>mp%nfrstloff,mylats=>mp%mylats)

    k1 = 1

    do jgl=1,nlstlat(my_region_ns)-nfrstloff
      k2 = k1+nonl(nptrfloff+jgl,my_region_ew)-1
      z(k1:k2) = xgeo(mylats(jgl))
      k1 = k2+1
    enddo
    end associate
  end subroutine setprocfield

  subroutine sptrans_spsc2(nproma,ngpblks,nspec2,ngptot,nbsetsp,zsps,zpsf)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,nspec2,ngptot,nbsetsp
    real(kind=jprb),intent(in) :: zsps(1,nspec2)
    real(kind=jprb),intent(out) :: zpsf(ngptot)

    integer(kind=jpim) :: ibl,joff,np,ivsetsc(1)
    real(kind=jprb) :: pgp2(nproma,1,ngpblks)

    ivsetsc(1) = nbsetsp
    call inv_trans(pspsc2=zsps,kproma=nproma,pgp2=pgp2,kvsetsc2=ivsetsc)

    call block2contiguous1(nproma,ngpblks,ngptot,1,1,pgp2,zpsf,lomp=.true.)
  end subroutine sptrans_spsc2

  subroutine sptrans_spvordiv(nproma,nflevg,ngpblks,sp,nbsetlev,zu,zv)
    type(spectral_field),intent(in) :: sp
    integer(kind=jpim),intent(in) :: nproma,nflevg,ngpblks,nbsetlev(:)
    real(kind=jprb),intent(out) :: zu(nproma,nflevg,ngpblks)
    real(kind=jprb),intent(out) :: zv(nproma,nflevg,ngpblks)

    integer(kind=jpim) :: ibl,jl
    real(kind=jprb) :: zuv(nproma,2*nflevg,ngpblks)

    call inv_trans(pspvor=sp%vor,pspdiv=sp%div,kproma=nproma,pgp=zuv,kvsetuv=nbsetlev)

    !$omp parallel do private(jl)
    do ibl=1,ngpblks
      do jl=1,nflevg
        zu(:,jl,ibl) = zuv(:,jl,ibl)
        zv(:,jl,ibl) = zuv(:,nflevg+jl,ibl)
      enddo
    enddo
    !$omp end parallel do
  end subroutine sptrans_spvordiv

  subroutine gptrans_spsc2(nproma,ngpblks,nspec2,ngptot,nbsetsp,zpsf,zsps)
    integer(kind=jpim),intent(in) :: nproma,ngpblks,nspec2,ngptot,nbsetsp
    real(kind=jprb),intent(in) :: zpsf(ngptot)
    real(kind=jprb),intent(out) :: zsps(1,nspec2)

    integer(kind=jpim) :: ibl,joff,np,ivsetsc(1)
    real(kind=jprb) :: pgp2(nproma,1,ngpblks)

    call contiguous2block1(nproma,ngpblks,ngptot,1,1,zpsf,pgp2)

    ivsetsc(1) = nbsetsp
    call dir_trans(pspsc2=zsps,kproma=nproma,pgp2=pgp2,kvsetsc2=ivsetsc)
  end subroutine gptrans_spsc2

  subroutine energy(lcondwt,lgpcmt,dimg,dimv,gem,vab,sp,nbsetlev,zh,zrr,zrrcv,zpsf,&
    zener,zsener)
    logical,intent(in) :: lcondwt,lgpcmt
    type(tdim),intent(in) :: dimg
    type(tdimv),intent(in) :: dimv
    type(tgem),intent(in) :: gem
    type(tvab),intent(in) :: vab
    type(spectral_field),intent(in) :: sp
    integer(kind=jpim),intent(in) :: nbsetlev(:)
    real(kind=jprb),intent(in) :: zh(gem%ngptot,dimv%nflevg),zrr(gem%ngptot,dimv%nflevg)
    real(kind=jprb),intent(in) :: zrrcv(gem%ngptot,dimv%nflevg),zpsf(gem%ngptot)
    real(kind=jprb),intent(out) :: zener(:)
    real(kind=jprb),optional,intent(out) :: zsener(:)

    integer(kind=jpim) :: ibl,joff,np
    real(kind=jprb),allocatable :: zt(:,:,:),zu(:,:,:),zv(:,:,:),ze(:,:)

    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,nflevg=>dimv%nflevg,&
      ngptot=>gem%ngptot)

    allocate(zt(nproma,nflevg,ngpblks))
    allocate(zu(nproma,nflevg,ngpblks),zv(nproma,nflevg,ngpblks))

    call sptrans_spvordiv(nproma,nflevg,ngpblks,sp,nbsetlev,zu,zv)
    call inv_trans(pspscalar=sp%t,kproma=nproma,pgp=zt,kvsetsc=nbsetlev)

    allocate(ze(ngptot,nflevg))

    ! optim: minimisation of loops, whole array syntax
    ! note: mind the brackets in RHS for precise computations
    ! ze is Cp in this loop
    if (lcondwt.and.lgpcmt) then
      ze(:,:) = rcpd+((rcpv-rcpd)*zh(:,:)+(rcw-rcpd)*zrr(:,:)+(rcs-rcpd)*zrrcv(:,:))
    else if (lcondwt) then
      ze(:,:) = rcpd+((rcpv-rcpd)*zh(:,:)+(rcw-rcpd)*zrr(:,:))
    else if (lgpcmt) then
      ze(:,:) = rcpd+((rcpv-rcpd)*zh(:,:)+(rcs-rcpd)*zrrcv(:,:))
    else
      ze(:,:) = rcpd+(rcpv-rcpd)*zh(:,:)
    endif

    joff = 0

    do ibl=1,ngpblks
      np = blocksize(ibl,nproma,ngptot)

      ze(joff+1:joff+np,:) = ze(joff+1:joff+np,:)*zt(1:np,:,ibl)+(zu(1:np,:,ibl)**2+&
        zv(1:np,:,ibl)**2)/2

      joff = joff+np
    enddo

    zener(:) = 0
    if (present(zsener)) zsener(:) = 0
    call blockvsum(dimg,ngptot,nflevg,vab,zpsf,ze,zener,zsener)

    deallocate(ze,zv,zu,zt)
    end associate
  end subroutine energy

  subroutine gpweights(dimg,gem,zrw,zgm,zweight)
    type(tdim),intent(in) :: dimg
    type(tgem),intent(in) :: gem
    real(kind=jprb),intent(in) :: zrw(gem%ngptotg),zgm(gem%ngptotg)
    real(kind=jprb),intent(out) :: zweight(gem%ngptotg)

    integer(kind=jpim) :: jgl,k1,k2

    associate(ndglg=>dimg%ndglg,nloeng=>gem%nloeng)

    k1 = 1

    do jgl=1,ndglg
      k2 = k1+nloeng(jgl)-1
      zweight(k1:k2) = zrw(k1:k2)/(zgm(k1:k2)**2*nloeng(jgl))
      k1 = k2+1
    enddo
    end associate
  end subroutine gpweights

  subroutine blockvsum(dimg,ngptot,nflevg,vab,zpsf,zmult,z,zs)
    type(tdim),intent(in) :: dimg
    type(tvab),intent(in) :: vab
    integer(kind=jpim),intent(in) :: ngptot,nflevg
    real(kind=jprb),intent(in) :: zpsf(ngptot),zmult(ngptot,nflevg)
    real(kind=jprb),intent(out) :: z(ngptot)
    real(kind=jprb),optional,intent(out) :: zs(ngptot)

    integer(kind=jpim) :: jl,jp,ibl,k1,k2
    real(kind=jprb) :: zdela(nflevg)

    associate(nproma=>dimg%nproma,ngpblks=>dimg%ngpblks,vah=>vab%vah,vdelb=>vab%vdelb)

    ! note: vdela only set/defined in VFE
    zdela(:) = vah(1:nflevg)-vah(0:nflevg-1)

    !$omp parallel do private(k1,k2,jp,jl)
    do ibl=1,ngpblks
      k1 = 1+(ibl-1)*nproma
      k2 = k1+blocksize(ibl,nproma,ngptot)-1

      ! optim: test is purposedly hoisted from loop on levels
      if (present(zs)) then
        do jl=1,nflevg
          do jp=k1,k2
            z(jp) = z(jp)+zmult(jp,jl)*(zdela(jl)+vdelb(jl)*zpsf(jp))
            zs(jp) = zs(jp)+zmult(jp,jl)*vdelb(jl)
          enddo
        enddo
      else
        do jl=1,nflevg
          do jp=k1,k2
            z(jp) = z(jp)+zmult(jp,jl)*(zdela(jl)+vdelb(jl)*zpsf(jp))
          enddo
        enddo
      endif
    enddo
    !$omp end parallel do
    end associate
  end subroutine blockvsum

  subroutine condensatesind(ygfl,liquid,ice,rain,snow)
    type(type_gfld),intent(in) :: ygfl
    integer(kind=jpim),intent(out) :: liquid,ice,rain,snow

    liquid = ygfl%yl%mp
    ice = ygfl%yi%mp
    rain = ygfl%yr%mp
    snow = ygfl%ys%mp
  end subroutine condensatesind

  subroutine convcondensatesind(ygfl,liquid,ice,rain,snow)
    type(type_gfld),intent(in) :: ygfl
    integer(kind=jpim),intent(out) :: liquid,ice,rain,snow

    liquid = ygfl%ylconv%mp
    ice = ygfl%yiconv%mp
    rain = ygfl%yrconv%mp
    snow = ygfl%ysconv%mp
  end subroutine convcondensatesind

  subroutine condpre(dimg,dimv,gem,ygfl,pgfl,liquid,ice,rain,snow,z)
    type(tdim),intent(in) :: dimg
    type(tdimv),intent(in) :: dimv
    type(tgem),intent(in) :: gem
    type(type_gfld),intent(in) :: ygfl
    integer(kind=jpim),intent(in) :: liquid,ice,rain,snow
    real(kind=jprb),intent(in) :: pgfl(dimg%nproma,dimv%nflevg,ygfl%ndim,dimg%ngpblks)
    real(kind=jprb),intent(out) :: z(gem%ngptot,dimv%nflevg)

    integer(kind=jpim) :: ibl,joff,np,jl

    associate(nproma=>dimg%nproma,nflevg=>dimv%nflevg,ngpblks=>dimg%ngpblks,&
      ngptot=>gem%ngptot)

    !$omp parallel do private(joff,np,jl)
    do ibl=1,ngpblks
      joff = (ibl-1)*nproma
      np = blocksize(ibl,nproma,ngptot)

      do jl=1,nflevg
        z(joff+1:joff+np,jl) = pgfl(1:np,jl,liquid,ibl)+pgfl(1:np,jl,ice,ibl)+&
          pgfl(1:np,jl,snow,ibl)+pgfl(1:np,jl,rain,ibl)
      enddo
    enddo
    !$omp end parallel do
    end associate
  end subroutine condpre
end module conserve
