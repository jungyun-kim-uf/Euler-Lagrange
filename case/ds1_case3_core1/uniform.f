#include "PPICLF_USER.h"
#include "PPICLF_STD.h"
c-----------------------------------------------------------------------
      subroutine uservp (ix,iy,iz,ieg)
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'
      integer e,eg

      e = gllel(eg)

      udiff=0.0
      utrans=0.0

      return
      end
c-----------------------------------------------------------------------
      subroutine userf  (ix,iy,iz,ieg)
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'

      ie = gllel(ieg)

      ! First couple hydrodynamic force
      call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie,PPICLF_P_JFX,ffx)
      call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie,PPICLF_P_JFY,ffy)
      call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie,PPICLF_P_JFZ,ffz)
      call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie,PPICLF_P_JPHIP,rphip)

      ! Make it an acceleration
      rdum = 1./vtrans(ix,iy,iz,ie,1)
      rdum = rdum/(1.-rphip)

      ffx = (ffx+1.d0)*rdum
c      ffx = ffx*rdum
      ffy = ffy*rdum
      ffz = ffz*rdum


      return
      end
c-----------------------------------------------------------------------
      subroutine userq  (ix,iy,iz,eg)
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'
      integer e,eg

      qvol   = 0.0

      return
      end
c-----------------------------------------------------------------------
      subroutine userchk
      include 'SIZE'
      include 'TOTAL'
      include 'PPICLF'

      real ffx(PPICLF_LEX,PPICLF_LEY,PPICLF_LEZ,lelt)
      real ffy(PPICLF_LEX,PPICLF_LEY,PPICLF_LEZ,lelt)
      real ffz(PPICLF_LEX,PPICLF_LEY,PPICLF_LEZ,lelt)
      real rphip(PPICLF_LEX,PPICLF_LEY,PPICLF_LEZ,lelt)

      real*8 y(PPICLF_LRS    , PPICLF_LPART) ! Normal ordering
      real*8 rprop(PPICLF_LRP, PPICLF_LPART) ! Normal ordering
      integer*4 inject_freq,inject_start,npart

      real temp(PPICLF_LEX,PPICLF_LEY,PPICLF_LEZ,lelt)
      real uave(3),vol_tot,rphipave,vave(3),f_ffx

      real*8 dprdx(lx1,ly1,lz1,lelt)
      real*8 dprdy(lx1,ly1,lz1,lelt)
      real*8 dprdz(lx1,ly1,lz1,lelt)
      real*8 d2uxdx2(lx1,ly1,lz1,lelt)
      real*8 d2uydy2(lx1,ly1,lz1,lelt)
      real*8 d2uzdz2(lx1,ly1,lz1,lelt)

      real*8 funx(lx1,ly1,lz1,lelt)
      real*8 funy(lx1,ly1,lz1,lelt)
      real*8 funz(lx1,ly1,lz1,lelt)

      real*8 famx(lx1,ly1,lz1,lelt)
      real*8 famy(lx1,ly1,lz1,lelt)
      real*8 famz(lx1,ly1,lz1,lelt)

      common /DRAG/ dpdx,dpdy,dpdz

      !input
      integer,parameter :: lex= 8 ! (set) total element number in x-dir
      integer,parameter :: ley= 8 ! (set) total element number in y-dir
      integer,parameter :: lez= 8 ! (set) total element number in z-dir

      !coordinate
      integer nex,ney,nez
      integer ntot
      integer nxc,nyc,nzc,nxc1,nyc1,nzc1
      integer nxyzc,nxyzc1,nyzc1,nxzc1,nxyc1

      !toggle
      integer fl_do_post_proc,fl_print_param,fl_debug,fl_continue_acc

      !variable
      real*8  lix1((lx1-1)*lex+1)
      real*8  liy1((ly1-1)*ley+1)
      real*8  liz1((lz1-1)*lez+1)
      real*8  slx1((ly1-1)*ley+1,(lz1-1)*lez+1)
      real*8  sly1((lx1-1)*lex+1,(lz1-1)*lez+1)
      real*8  slz1((lx1-1)*lex+1,(ly1-1)*ley+1)
      real*8  ff3d0(lx1*lex,ly1*ley,lz1*lez)
      real*8  ff3d((lx1-1)*lex+1,(ly1-1)*ley+1,(lz1-1)*lez+1)

      !integer ppi(np)
      !real*8  pp3d(PPICLF_LPART)
      integer,parameter :: nptot_limit=10
      integer ppi(np)
      real*8  pp3d(nptot_limit)

      real*8  nacc,naccr
      real*8  vold
      integer nptot
      integer,parameter :: nev0=4
      real*8  ev0(nev0)
      integer,parameter :: nlv0=4
      real*8  lv0(nlv0)

      real*8  pp3d_sic(3)

      !output
      character*32 filename
      integer      stepnum(3)
      integer      accstep

      integer      sn_1dm(3)
      character*32 fn_1dm(2,1)
      integer      sn_2dm(3)
      character*32 fn_2dm(2,1)
      integer      sn_3dm(3)
      character*32 fn_3dm(2,1)

      integer      sn_1dl(3)
      character*32 fn_1dl(2,1)
      integer      sn_2ds(3)
      character*32 fn_2ds(2,1)
      integer      sn_3df(3)
      character*32 fn_3df(2,1)

      integer      sn_1dt(3)
      character*32 fn_1dt(2,1)

      integer      sn_3dp(3)
      character*32 fn_3dp(2,1)

      !save
      common /POST/ nex,ney,nez

      save ntot
      save nxc,nyc,nzc,nxc1,nyc1,nzc1
      save nxyzc,nxyzc1,nyzc1,nxzc1,nxyc1
      save fl_do_post_proc,fl_print_param,fl_debug,fl_continue_acc
      save nacc
      save vold
      save nptot
      save sn_1dm,fn_1dm
      save sn_2dm,fn_2dm
      save sn_3dm,fn_3dm
      save sn_1dl,fn_1dl
      save sn_2ds,fn_2ds
      save sn_3df,fn_3df
      save sn_1dt,fn_1dt
      save sn_3dp,fn_3dp



ccccccc velocity shifting [start]---------------------------------
      ifxyo=.true.
      if (istep.gt.1) ifxyo=.false.
      call rzero(uave,3)

      vol_tot = glsum(bm1,           nx1*ny1*nz1*nelv)  ! bm1:volume per grid point
      uave(1) = glsc2(bm1,        vx,nx1*ny1*nz1*nelv)  ! interal of vx
      uave(2) = glsc2(bm1,        vy,nx1*ny1*nz1*nelv)
      uave(3) = glsc2(bm1,        vz,nx1*ny1*nz1*nelv)
      rphipave= glsc2(bm1,        rphip,nx1*ny1*nz1*nelv)
      f_ffx=glsc2(bm1,        ffx,nx1*ny1*nz1*nelv)

      do i=1,3
         uave(i)=uave(i)/vol_tot  ! mean velocity
      enddo
      rphipave=rphipave/vol_tot
      f_ffx=f_ffx/vol_tot
 

      if(nid.eq.0)then 
         if(istep.eq.0)then
            open(unit=1517,file='chk_dft.dat',status='replace')
         else
            open(unit=1517,file='chk_dft.dat',status='old',position=
     >           "append")
         endif

         write(1517,'(1p4e19.9e3)') 1.*istep        ! 1
     >                              ,uave(1)        ! 2
     >                              ,uave(2)        ! 3
     >                              ,uave(3)        ! 4

         close(1517)
      endif


      if(nid.eq.0)then
         if(istep.eq.0)then
            open(unit=1517,file='chk_rphip.dat',status='replace')
         else
            open(unit=1517,file='chk_rphip.dat',status='old',position=
     >           "append")
         endif

         write(1517,'(1p4e19.9e3)') 1.*istep        ! 1
     >                              ,rphipave       ! 2
   
         close(1517)
      endif


      if(nid.eq.0)then
         if(istep.eq.0)then
            open(unit=1517,file='f.dat',status='replace')
         else
            open(unit=1517,file='f.dat',status='old',position=
     >           "append")
         endif

         write(1517,'(1p4e19.9e3)') 1.*istep        ! 1
     >                              ,f_ffx       ! 2

         close(1517)
      endif

ccccccc velocity shifting [ end ]---------------------------------

c      if(ppiclf_npart.gt.0)then
c         print*,PPICLF_JX,PPICLF_JY,PPICLF_JZ,
c     >PPICLF_JVX,PPICLF_JVY,PPICLF_JVZ,PPICLF_R_JRHOP,PPICLF_R_JDP,
c     >PPICLF_R_JVOLP,PPICLF_R_JPHIP,PPICLF_R_JUX,PPICLF_R_JUY,
c     >PPICLF_R_JUZ,PPICLF_P_JPHIP,PPICLF_P_JFX,PPICLF_P_JFY,
c     >PPICLF_P_JFZ
c         print*,ppiclf_y(1:PPICLF_LRS,1)
c         print*,ppiclf_ydot(1:PPICLF_LRS,1)
c         print*,ppiclf_ydotc(1:PPICLF_LRS,1)
c         print*,ppiclf_rprop(1:PPICLF_LRP,1)
c         print*,ppiclf_rprop2(1:4,1)
c      endif



ccccccc parameter initializing [start]----------------------------
      if(istep.eq.0)then
         !1.aray
         nex =lex
         ney =ley
         nez =lez
         ntot=nx1*ny1*nz1*nelv
         nxc =nx1*nex
         nyc =ny1*ney
         nzc =nz1*nez
         nxyzc=nxc*nyc*nzc
         nxc1=(nx1-1)*nex+1
         nyc1=(ny1-1)*ney+1
         nzc1=(nz1-1)*nez+1
         nyzc1=nyc1*nzc1
         nxzc1=nxc1*nzc1
         nxyc1=nxc1*nyc1
         nxyzc1=nxc1*nyc1*nzc1

         !2.toggle
         fl_do_post_proc =1 ! do post-processing or not
         fl_print_param  =1 ! print input parameters for checking or not
         fl_debug        =0 ! print debug variables or not
         fl_continue_acc =1 ! continue accumulation for time average

         !3.output
         !1dm:1d mesh
         sn_1dm=(/999999,     1,999999/)
         fn_1dm=reshape((/
     >          '1dm_','.bin'
     >          /),shape(fn_1dm))
         !2dm:2d mesh
         sn_2dm=(/     0,     1,     0/)
         fn_2dm=reshape((/
     >          '2dm_','.bin'
     >          /),shape(fn_2dm))
         !3dm:3d mesh
         sn_3dm=(/999999,     1,999999/)
         fn_3dm=reshape((/
     >          '3dm_','.bin'
     >          /),shape(fn_3dm))

         !1dl:1d line
         sn_1dl=(/999999,     1,999999/)
         fn_1dl=reshape((/
     >          '1dl_','.bin'
     >          /),shape(fn_1dl))
         !2ds:2d slice
         sn_2ds=(/  1000,  10000,900000/)
         fn_2ds=reshape((/
     >          '2ds_','.bin'
     >          /),shape(fn_2ds))
         !3df:3d field
         sn_3df=(/999999,     1,999999/)
         fn_3df=reshape((/
     >          '3df_','.bin'
     >          /),shape(fn_3df))

         !1dt:1d time
         sn_1dt=(/     0,     1,900000/)
         fn_1dt=reshape((/
     >          '1dt_','.bin'
     >          /),shape(fn_1dt))

         !3dp:3d particle
         sn_3dp=(/     0,    10000,900000/)
         fn_3dp=reshape((/
     >          '3dp_','.bin'
     >          /),shape(fn_3dp))

         !4.property
         vold = glsum(bm1,ntot)
         nptot= iglsum(ppiclf_npart,1)


         accstep=999999!restart from
      endif!if(istep.eq.0)then
ccccccc parameter initializing [ end ]----------------------------
      if(fl_do_post_proc.eq.1)then
ccccccc check input parameter [start]-----------------------------
      if(fl_print_param.eq.1)then
      if(nid.eq.0.and.istep.eq.0)then
         print*,'post-processing parameters start:'

         print*,'1. array'
         print*,'lelg,np',lelg,np
         print*,'lx1,ly1,lz1,lelv',lx1,ly1,lz1,lelv
         print*,'le1x,le1y,le1z,lelt',le1x,le1y,le1z,lelt
         print*,'nx1,ny1,nz1,nelv',nx1,ny1,nz1,nelv
         print*,'ne1x,ne1y,ne1z,nelt',ne1x,ne1y,ne1z,nelt
         print*,'nex,ney,nez',nex,ney,nez
c        good to use:
c                      lelg,np
c                      nx1,ny1,nz1,nelv (lx1,ly1,lz1,netv)
c                      nex,ney,nez

         print*,'2. toggles'
         print*,'fl_do_post_proc',fl_do_post_proc
         print*,'fl_print_param',fl_print_param

         print*,'3. time'
         print*,'time',time
         print*,'istep',istep
         print*,'iostep',iostep

         print*,'4. property'
         print*,'volume',vold
         print*,'nptot',nptot

         print*,'post-processing parameters end.'

      endif!if(nid.eq.0.and.istep.eq.0)
      endif!if(fl_print_param.eq.1)
ccccccc check input parameter [ end ]-----------------------------

ccccccc variable initializing [ start ]---------------------------

      if(istep.eq.0)then
         if(fl_continue_acc.eq.0)then
            nacc      =0.d0

         else

         endif!if(fl_continue_acc.eq.0)
      endif!if(istep.eq.0)
ccccccc variable initializing [ end ]-----------------------------

ccccccc post-processing [start]-----------------------------------
c     0. one time variables [start]
      if(istep.eq.0)then
      ! 1d mesh
      stepnum=sn_1dm
      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
         if(nid.eq.0)print*,'output 1d mesh'
         if(nid.eq.0)call get_filename(filename,fn_1dm(1,1),istep
     >                                ,fn_1dm(2,1))
         call get_unique_1dl_x(lix1,xm1,3,1,3,1)
         if(nid.eq.0)call write_file(filename,nzc1,lix1,0)
         call get_unique_1dl_x(lix1,ym1,3,1,3,1)
         if(nid.eq.0)call write_file(filename,nzc1,lix1,1)
         call get_unique_1dl_x(lix1,zm1,3,1,3,1)
         if(nid.eq.0)call write_file(filename,nzc1,lix1,1)
      endif!if(istep.ge.stepnum(1)...

        print*,"00000000000002"


      ! 2d mesh
      stepnum=sn_2dm
      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
         if(nid.eq.0)print*,'output 2d mesh'
         if(nid.eq.0)call get_filename(filename,fn_2dm(1,1),istep
     >                                ,fn_2dm(2,1))
c         call get_unique_2ds_z(slz1,xm1,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,0)
c         call get_unique_2ds_z(slz1,ym1,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,zm1,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
         call get_unique_2ds_z(slz1,xm1,3,1)
         if(nid.eq.0)call write_file(filename,nxyc1,slz1,0)
         call get_unique_2ds_z(slz1,ym1,3,1)
         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
         call get_unique_2ds_z(slz1,zm1,3,1)
         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
      endif!if(istep.ge.stepnum(1)...

        print*,"00000000000003"


      ! 3d mesh
      stepnum=sn_3dm
      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
         if(nid.eq.0)print*,'output 3d mesh'
         if(nid.eq.0)call get_filename(filename,fn_3dm(1,1),istep
     >                                ,fn_3dm(2,1))
         call get_unique_3df(ff3d,xm1)
         if(nid.eq.0)call write_file(filename,nxyzc1,ff3d,0)
         call get_unique_3df(ff3d,ym1)
         if(nid.eq.0)call write_file(filename,nxyzc1,ff3d,1)
         call get_unique_3df(ff3d,zm1)
         if(nid.eq.0)call write_file(filename,nxyzc1,ff3d,1)
      endif!if(istep.ge.stepnum(1)...
      endif!if(istep.eq.0)
c     0. one time variables [ end ]

c        print*,"00000000000004"


c     1.output 1d time [start]
c      stepnum=sn_1dt
c      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
c     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
c         if(nid.eq.0)print*,'output 1d time'
c         if(nid.eq.0)call get_filename(filename,fn_1dt(1,1),0
c     >                                ,fn_1dt(2,1))
c         if(istep.eq.stepnum(1))then
c            if(nid.eq.0)call write_file(filename,1,istep*dt,0)
c         else
c            if(nid.eq.0)call write_file(filename,1,istep*dt,1)
c         endif
c
c       print*,"00000000000444"



c         call eulerian_variable_0(ev0,nev0,   vx,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)

c        print*,"44444444444444"
c

c         call eulerian_variable_0(ev0,nev0,   vy,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c         call eulerian_variable_0(ev0,nev0,   vz,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c         call eulerian_variable_0(ev0,nev0,  ffx,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c         call eulerian_variable_0(ev0,nev0,  ffy,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c         call eulerian_variable_0(ev0,nev0,  ffz,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c         call eulerian_variable_0(ev0,nev0,rphip,ntot,vold)
c         if(nid.eq.0)call write_file(filename,nev0,ev0,1)
c

        
c        print*,"00000000444444"



c         call lagrangian_variable_0(lv0,nlv0,PPICLF_JVX,nptot,0)
c         if(nid.eq.0)call write_file(filename,nlv0,lv0,1)
c         call lagrangian_variable_0(lv0,nlv0,PPICLF_JVY,nptot,0)
c         if(nid.eq.0)call write_file(filename,nlv0,lv0,1)
c         call lagrangian_variable_0(lv0,nlv0,PPICLF_JVZ,nptot,0)
c         if(nid.eq.0)call write_file(filename,nlv0,lv0,1)
c      endif!if(istep.ge.stepnum(1)...

c     1.output 1d time [ end ]

c        print*,"00000000000005"


c     3. output 1d line [start]
c      stepnum=sn_1dl
c      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
c     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
c         if(nid.eq.0)print*,'output 1d line'
c         if(nid.eq.0)call get_filename(filename,fn_1dl(1,1),istep
c     >                                ,fn_1dl(2,1))
c         call get_unique_1dl_z(liz1,vx,5,1,5,1)
c         if(nid.eq.0)call write_file(filename,nzc1,liz1,0)
c         call get_unique_1dl_z(liz1,vy,5,1,5,1)
c         if(nid.eq.0)call write_file(filename,nzc1,liz1,1)
c         call get_unique_1dl_z(liz1,vz,5,1,5,1)
c         if(nid.eq.0)call write_file(filename,nzc1,liz1,1)
c         naccr=1.d0/nacc
c         call dcmult(vzave,vzacc,naccr,ntot)
c         call get_unique_1dl_z(liz1,vzave,5,1,5,1)
c         if(nid.eq.0)call write_file(filename,nzc1,liz1,0)
c         !mass
c         call planar_integrate_xy(xyint,vzave,0)
c         call unique_array_1d(xyint1,xyint,nz1,nez)
c         if(nid.eq.0)call write_file(filename,nzc1,xyint1,1)
c         !momentum
c         call col3(vzs,vzave,vzave,ntot)
c         call planar_integrate_xy(xyint,vzs,0)
c         call unique_array_1d(xyint1,xyint,nz1,nez)
c         if(nid.eq.0)call write_file(filename,nzc1,xyint1,1)
c      endif!if(istep.ge.stepnum(1)...
c     3. output 1d line [ end ]

c        print*,"00000000000006"


c     4. output 2d slice [start]
c      stepnum=sn_2ds
c      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
c     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
c         if(nid.eq.0)print*,'output 2d slice'
c         if(nid.eq.0)call get_filename(filename,fn_2ds(1,1),istep
c     >                                ,fn_2ds(2,1))
c         call get_unique_2ds_z(slz1,vx,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,0)
c         call get_unique_2ds_z(slz1,vy,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,2,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz, 1,  1)!z=  0
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,0)
c         call get_unique_2ds_z(slz1,vz, 7,  1)!z=100
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,13,  1)!z=200
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,19,  1)!z=300
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,25,  1)!z=400
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,31,  1)!z=500
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,36,lz1)!z=600
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)

c         naccr=1.d0/nacc
c         call dcmult(vxave,vxacc,naccr,ntot)
c         call dcmult(vyave,vyacc,naccr,ntot)
c         call dcmult(vzave,vzacc,naccr,ntot)
c         call get_unique_2ds_x(slx1,vxave,11,1)
c         if(nid.eq.0)call write_file(filename,nyzc1,slx1,0)
c         call get_unique_2ds_x(slx1,vyave,11,1)
c         if(nid.eq.0)call write_file(filename,nyzc1,slx1,1)
c         call get_unique_2ds_x(slx1,vzave,11,1)
c         if(nid.eq.0)call write_file(filename,nyzc1,slx1,1)
c         call get_unique_2ds_x(slx1,sqrt(vx**2+vy**2+vz**2),4,1)
c         if(nid.eq.0)call write_file(filename,nyzc1,slx1,0)
c         call get_unique_2ds_z(slz1,vx,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,0)
c         call get_unique_2ds_z(slz1,vy,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,vz,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,pr,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,ffx,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,ffy,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,ffz,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)
c         call get_unique_2ds_z(slz1,rphip,3,1)
c         if(nid.eq.0)call write_file(filename,nxyc1,slz1,1)


c      endif!if(istep.ge.stepnum(1)...
c     4. output 2d slice [ end ]

c        print*,"00000000000007"


c     5. output 3d particle [start]
c      stepnum=sn_3dp
c      if(istep.ge.stepnum(1).and.istep.le.stepnum(3).and.
c     >   mod(istep-stepnum(1),stepnum(2)).eq.0)then
c         if(nid.eq.0)print*,'output 3d particle'
c         if(nid.eq.0)call get_filename(filename,fn_3dp(1,1),istep
c     >                                ,fn_3dp(2,1))

c         nptot= iglsum(ppiclf_npart,1)
c         call get_unique_3dp_index(ppi,ppiclf_npart)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JX,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,0)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JY,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JZ,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JVX,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JVY,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_JVZ,ppi,0)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JDP,ppi,1)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JUX,ppi,1)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JUY,ppi,1)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JUZ,ppi,1)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JPHIP,ppi,1)
c         if(nid.eq.0)call write_file_particle
c     >                    (filename,nptot,pp3d,nptot_limit,1)
c

c        print*,"00000000000008"


c         if(nid.eq.0)print*,'output 1d SIC'
c         if(nid.eq.0)filename='1ds_000000.dat'
c         pp3d_sic(1)=istep
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JUX,ppi,1)
c         pp3d_sic(2)=pp3d(1)
c         call get_unique_3dp(pp3d,nptot_limit,PPICLF_R_JUY,ppi,1)
c         pp3d_sic(3)=pp3d(1)
c         if(istep.eq.stepnum(1))then
c            if(nid.eq.0)call write_file_particle_sic
c     >                       (filename,3,pp3d_sic,0)
c         else
c            if(nid.eq.0)call write_file_particle_sic
c     >                       (filename,3,pp3d_sic,1)
c         endif
c
c      endif!if(istep.ge.stepnum(1)...
c     5. output 3d particle [ end ]

c       print*,"00000000000009"



ccccccc post-processing [ end ]-----------------------------------
      endif!if(fl_post_proc.eq.1)



ccccccc particle computing [start]--------------------------------
      do ie=1,nelt
      do iz=1,PPICLF_LEZ
      do iy=1,PPICLF_LEY
      do ix=1,PPICLF_LEX
         call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie
     >                              ,PPICLF_P_JFX  ,ffx(ix,iy,iz,ie)  )
         call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie
     >                              ,PPICLF_P_JFY  ,ffy(ix,iy,iz,ie)  )
         call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie
     >                              ,PPICLF_P_JFZ  ,ffz(ix,iy,iz,ie)  )
         call ppiclf_solve_GetProFldIJKEF(ix,iy,iz,ie
     >                              ,PPICLF_P_JPHIP,rphip(ix,iy,iz,ie))
      enddo
      enddo
      enddo
      enddo

      ! Set divergence equal to -1/phi_f * D/Dt( phi_f )
      call qtl_pvol(usrdiv,rphip)
      ! Set divergence at outflow elements so that characteristics go
      ! out
c      call fill_div(usrdiv)

      call gradm1(dprdx,dprdy,dprdz,pr)
      call laplacian(d2uxdx2,vx)
      call laplacian(d2uydy2,vy)
      call laplacian(d2uzdz2,vz)
      do i=1,ntot !here assume fluid density == 1
         funx(i,1,1,1)=-dprdx(i,1,1,1)+param(2)*d2uxdx2(i,1,1,1)
         funy(i,1,1,1)=-dprdy(i,1,1,1)+param(2)*d2uydy2(i,1,1,1)
         funz(i,1,1,1)=-dprdz(i,1,1,1)+param(2)*d2uzdz2(i,1,1,1)
      enddo
      call smooth_fld(funx,1)
      call smooth_fld(funy,2)
      call smooth_fld(funz,3)

c      call rzero(famx,ntot)
c      call rzero(famy,ntot)
c      call rzero(famz,ntot)
      call dcmult(famx,funx,5.d-1,ntot)
      call dcmult(famy,funy,5.d-1,ntot)
      call dcmult(famz,funz,5.d-1,ntot)

      ! Interpolate fields to particle positions
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JPHIP,rphip)
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JUX  ,vx   )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JUY  ,vy   )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JUZ  ,vz   )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFUNX,funx )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFUNY,funy )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFUNZ,funz )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFAMX,famx )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFAMY,famy )
      call ppiclf_solve_InterpFieldUser(PPICLF_R_JFAMZ,famz )

      ! Integrate particles
      call ppiclf_solve_IntegrateParticle(istep ,
     >                                    iostep,
     >                                    dt    ,
     >                                    time  )

c      do i=1,PPICLF_LEX*PPICLF_LEY*PPICLF_LEZ*lelt
c         temp(i,1,1,1)=1.d0*nid
c      enddo

      if (mod(istep,iostep) .eq. 0)
     >   call outpost2(dprdz
     >                ,ffx
     >                ,ffy
     >                ,ffz
     >                ,rphip,1,'ptw')
c     >                ,temp,1,'ptw')



ccccccc particle computing [ end ]--------------------------------


      return
      end



c-----------------------------------------------------------------------
      subroutine userbc (ix,iy,iz,iside,eg)
      include 'SIZE'
      include 'TSTEP'
      include 'NEKUSE'
      include 'INPUT'
      include 'GEOM'

            ux=1.d0
            uy=0.d0
            uz=0.d0

      return
      end
c-----------------------------------------------------------------------
      subroutine useric (ix,iy,iz,eg)
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'

            ux=1.d0
            uy=0.d0
            uz=0.d0

      return
      end
c-----------------------------------------------------------------------
      subroutine usrdat
      include 'SIZE'
      include 'TOTAL'

      return
      end
c-----------------------------------------------------------------------
      subroutine usrdat2
      include 'SIZE'
      include 'TOTAL'

      real*8 ksp,erest
      common /ucollision/ ksp,erest
      data ksp   /10.0/ ! note: this limits dt, whcih we explicity set in .par file
      data erest /0.5/

      common /nekmpi/ mid,mp,nekcomm,nekgroup,nekreal

      real*8 y(PPICLF_LRS    , PPICLF_LPART) ! Normal ordering
      real*8 rprop(PPICLF_LRP, PPICLF_LPART) ! Normal ordering

      real*8 particle_center(PPICLF_LPART,3)

      integer*4 imethod,iendian,npart

      real*8 dp,rhop,rlx,rrx,rly,rry,rlz,rrz
      real*8 ppx,ppy,ppz
      integer*4 overlap
      real*8 overlapdist,overlapthrd
      real*8 rlzi,rrzi
      real*8 dump

      ! Pass to library to Init MPI
      call ppiclf_comm_InitMPI(nekcomm,
     >                         nid    , ! nid already defined in Nek5000
     >                         np     ) ! np already defined in Nek5000

      ! Set initial conditions and parameters for particles
      rhop    = 2.d0
      rlx     = -6.891168669d0
      rrx     = 6.891168669d0
      rly     = -6.891168669d0
      rry     = 6.891168669d0
      rlz     = -6.891168669d0
      rrz     = 6.891168669d0

c      rlzi    = rlz+(rrz-rlz)/np*nid
c      rrzi    = rlz+(rrz-rlz)/np*(nid+1)

      npart=0
      if(nid.eq.0)then
         npart=1000

         
      open(unit=23,file="DNS_ds1_case4_location.txt",status='old',
     &      action= 'read')
        do i = 1,npart
        read(23,*)ppx,ppy,ppz

            particle_center(i,1) = ppx
            particle_center(i,2) = ppy
            particle_center(i,3) = ppz

            dp=1.d0
            rprop(PPICLF_R_JDP  ,i) = dp
            rprop(PPICLF_R_JVOLP,i) = (pi/6.0D0)*dp**3
            rprop(PPICLF_R_JRHOP,i) = rhop

            y(PPICLF_JX ,i)  = ppx
            y(PPICLF_JY ,i)  = ppy
            y(PPICLF_JZ ,i)  = ppz

            y(PPICLF_JVX,i) = 0.0d0
            y(PPICLF_JVY,i) = 0.0d0
            y(PPICLF_JVZ,i) = 0.0d0
         enddo
	close(23)
      endif

c      npart   = 0

      imethod = -1
      iendian = 0
!     ndim    = 2 ! ndim already defined in Nek5000

      ! Restart
c      call ppiclf_io_ReadParticleVTU("par99999.vtu")

      call ppiclf_solve_InitParticle(imethod   ,
     >                               ndim      ,
     >                               iendian   ,
     >                               npart     ,
     >                               y(1,1)    ,
     >                               rprop(1,1))

      ! Specify Gaussian filter
      call ppiclf_solve_InitGaussianFilter(
     >     1.d0*2.d0*sqrt(2.d0*log(2.d0)),1.E-8,0)

c      call ppiclf_solve_InitSuggestedDir('z')

      ! Specify Overlap Mesh
      call ppiclf_comm_InitOverlapMesh(nelt,lx1,ly1,lz1,xm1,ym1,zm1)

      ! Specify neighbor bin size
      call ppiclf_solve_InitNeighborBin(4.d0)

      ! Add a bottom wall boundary
c      call ppiclf_solve_InitWall(
c     >                 (/-0.022,0.0/),
c     >                 (/ 0.022,0.0/),
c     >                 (/ 0.0  ,0.0/))
c      call ppiclf_solve_InitWall(
c     >                 (/10.*rlx,0.d0,10.*rlz/),
c     >                 (/10.*rlx,0.d0,10.*rrz/),
c     >                 (/10.*rrx,0.d0,10.*rrz/))
c      call ppiclf_solve_InitWall(
c     >                 (/10.*rlx,0.d0,10.*rlz/),
c     >                 (/10.*rrx,0.d0,10.*rlz/),
c     >                 (/10.*rrx,0.d0,10.*rrz/))

      ! Set left and right boundaries to periodic
      call ppiclf_solve_InitPeriodicX(rlx,rrx)
      call ppiclf_solve_InitPeriodicY(rly,rry)
      call ppiclf_solve_InitPeriodicZ(rlz,rrz)

      return
      end

      subroutine usr_injection(ppx,ppy,ppz,rlx,rrx,rly,rry,rlz,rrz,seed)

      real*8,intent(out):: ppx,ppy,ppz
      real*8,intent( in):: rlx,rrx,rly,rry,rlz,rrz
      integer,intent( in):: seed

      ppx = rlx + (rrx-rlx)*ran2(seed)
      ppy = rly + (rry-rly)*ran2(seed)
      ppz = rlz + (rrz-rlz)*ran2(seed)

      return
      end
!-----------------------------------------------------------------------
      subroutine usrdat3
      return
      end
c-----------------------------------------------------------------------

      subroutine fill_div(div)
c
c     Fill the domain with a nontrivial divergence, where desired.
c
c
      include 'SIZE'
      include 'TOTAL'
c
      integer icalld
      save    icalld
      data    icalld  /0/
c
      common /cvflow_d/ dist(lx2,ly2,lz2,lelt),dmax
      common /cvflow_l/ ifdivf
      logical ifdivf
c
      real div(lx2,ly2,lz2,lelv)
c
      ntot2 = nx2*ny2*nz2*nelv
c     call rzero(div,ntot2)
      if (ifdivf) return
c
      if (icalld.eq.0) then
         icalld = 1
         call set_outflow_dist
      endif
      dmax2 = dmax*dmax
c
      call get_div_const(cdiv)
c
      nd    = 0
      do i=1,ntot2
         dd = dist(i,1,1,1)*dist(i,1,1,1)
         dd = min(dmax2,dd)
         if (dist(i,1,1,1).ne.0) div(i,1,1,1) = cdiv*(1-dd/dmax2)
         if (dist(i,1,1,1).ne.0) nd = nd+1
      enddo
      dsmin = glmin(dist,ntot2)
      dsmax = glmax(dist,ntot2)
      dvmin = glmin(div,ntot2)
      dvmax = glmax(div,ntot2)
      xd    = nd
      xd    = glsum(xd,1)
      nd    = xd
      if(nid.eq.0)write(6,1) istep,nd,dvmin,dvmax,dsmin,dsmax,cdiv,dmax2
    1 format(2i9,1p6e11.3,'divmnmx')
    2 format(2i9,1p2e11.3,'divdstm')
c
      return
      end
c-----------------------------------------------------------------------
      subroutine set_outflow_dist
c
c     Compute projected normal distance from outflow
c
      include 'SIZE'
      include 'TOTAL'
c
      common /cvflow_d/ dist(lx2,ly2,lz2,lelt),dmax
c
      integer e,f
c
c
      nxyz2 = nx2*ny2*nz2
      ntot2 = nx2*ny2*nz2*nelv
      ntot1 = nx1*ny1*nz1*nelv
c
      call rzero(dist,ntot2)
      davg = 0.
      wavg = 0.
c
      zmax = glmax(ym1,ntot1)
c
      do e=1,nelv
c       write(6,*) 'any', cbc(3,e,1)
         if (cbc(3,e,1).eq.'O  ') then  ! Outflow at y+
            do k=1,nxyz2
               dist(k,1,1,e) = zmax-ym1(k,1,1,e)
               davg = davg+dist(k,1,1,e)
               wavg = wavg+1.0
            enddo
         endif
      enddo
      dmax = glmax(dist,ntot2)
      davg = glsum(davg,1)
      wavg = glsum(wavg,1)
      if (wavg.gt.0) davg = davg/wavg
      if (nid.eq.0) write(6,1) dmax,davg,wavg
    1 format('div: davg:',1p3e12.4)
      dmax = 0.5*(dmax+davg)
c
      return
      end
c-----------------------------------------------------------------------
      subroutine get_div_const(cdiv)
c
c     Get constant multiplier for divergence
c
      include 'SIZE'
      include 'TOTAL'
c
      common /cvflow_d/ dist(lx2,ly2,lz2,lelt),dmax
      real flx(0:2)
c
      integer e,f

      vnmo_desired  = 2.

      cdivt         = 1.5*vnmo_desired/dmax
      cdiv          = max(0.,cdivt)       ! No contraction!

      if (nid.eq.0) write(6,1) istep,time,vnmo,dmax,cdiv,cdivt
    1 format(i9,1p5e13.5,'  cdiv')

      return
      end
c-----------------------------------------------------------------------
      subroutine qtl_pvol(divin,phipin)
c
c     Computes modified divergence constraint for multiphase dense
c     incompressible flow
c
      include 'SIZE'
      include 'TOTAL'

      common /phig_qtl_blk/ phig_last
      real phig_last(lx1,ly1,lz1,lelt)

      real divin(lx2,ly2,lz2,lelv), phipin(lx1,ly1,lz1,lelt)

      COMMON /SCRNS/ ur(lx1,ly1,lz1,lelt)
     >              ,us(lx1,ly1,lz1,lelt)
     >              ,ut(lx1,ly1,lz1,lelt)
     >              ,phigin(lx1,ly1,lz1,lelt)
     >              ,phig_qtl(lx1,ly1,lz1,lelt)
     >              ,grad_dot(lx1,ly1,lz1,lelt)

      integer icalld
      save    icalld
      data    icalld  /-1/

      icalld = icalld + 1
      nxyze = lx1*ly1*lz1*lelt

      rdt_in = 1./dt

      call rzero(phig_qtl,nxyze)

      if (icalld .eq. 0) then
         call rone(phig_last,nxyze)
         call sub2(phig_last,phipin,nxyze)
      endif

      call rone(phigin,nxyze)
      call sub2(phigin,phipin,nxyze)

c     if (icalld .lt. 5) goto 123

      call gradm1(ur,us,ut,phigin)
      call sub3(phig_qtl,phigin,phig_last,nxyze)
      call cmult(phig_qtl,rdt_in,nxyze)
      call vdot3(grad_dot,vx,vy,vz,ur,us,ut,nxyze)
      call add2(phig_qtl,grad_dot,nxyze)
      call invcol2(phig_qtl,phigin,nxyze)
      call chsign(phig_qtl,nxyze)

      call copy(phig_last,phigin,nxyze)

      do ie=1,nelt
         call map12(divin(1,1,1,ie),phig_qtl(1,1,1,ie),ie)
      enddo

      return
      end
!-----------------------------------------------------------------------
      FUNCTION ran2(idum)
      INTEGER idum,IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NTAB,NDIV
      REAL ran2,AM,EPS,RNMX
      PARAMETER (IM1=2147483563,IM2=2147483399,AM=1./IM1,IMM1=IM1-1,
     $        IA1=40014,IA2=40692,IQ1=53668,IQ2=52774,IR1=12211,
     $        IR2=3791,NTAB=32,NDIV=1+IMM1/NTAB,EPS=1.2e-7,RNMX=1.-EPS)
c Long period (> 2 ! 1018 ) random number generator of L’Ecuyer with
c Bays-Durham shuffle and added safeguards. Returns a uniform random deviate
c between 0.0 and 1.0 (exclusive of the endpoint values).
c Call with idum a negative integer to initialize; thereafter, do not alter
c idum between successive deviates in a sequence. RNMX should approximate the
c largest floating value that is less than 1.
      INTEGER idum2,j,k,iv(NTAB),iy
      SAVE iv,iy,idum2
      DATA idum2/123456789/, iv/NTAB*0/, iy/0/
      if (idum.le.0) then
         idum1=max(-idum,1)
         idum2=idum1
         do j=NTAB+8,1,-1
            k=idum1/IQ1
            idum1=IA1*(idum1-k*IQ1)-k*IR1
            if (idum1.lt.0) idum1=idum1+IM1
            if (j.le.NTAB) iv(j)=idum1
         enddo
         iy=iv(1)
      endif
      k=idum1/IQ1
      idum1=IA1*(idum1-k*IQ1)-k*IR1
      if (idum1.lt.0) idum1=idum1+IM1
      k=idum2/IQ2
      idum2=IA2*(idum2-k*IQ2)-k*IR2
      if (idum2.lt.0) idum2=idum2+IM2
      j=1+iy/NDIV
      iy=iv(j)-idum2
      iv(j)=idum1
      if(iy.lt.1)iy=iy+IMM1
      ran2=min(AM*iy,RNMX)
      return
      END


      subroutine planar_integrate_xy(ua,u,fl)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua(nz1,nez)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: fl
      integer                nz,e,eg,ex,ey,ez
      real*8                 zz,aa,w1(nz1,nez),w2(nz1,nez)

      nz = nz1*nez
      call rzero(ua,nz)
      call rzero(w1,nz)
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            zz = (1.-zgm1(k,3))/2.  ! = 1 for k=1, = 0 for k=nz1
            aa = zz*area(i,j,5,e) + (1-zz)*area(i,j,6,e)
            w1(k,ez) = w1(k,ez) + aa
            ua(k,ez) = ua(k,ez) + aa*u(i,j,k,e)
         enddo
         enddo
         enddo
      enddo
      call gop(w1,w2,'+  ',nz)
      call gop(ua,w2,'+  ',nz)
      if(fl.eq.1)then
         do i=1,nz
            ua(i,1) = ua(i,1)/w1(i,1)
         enddo
      endif

      return
      end

      subroutine planar_integrate_xz(ua,u,fl)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua(ny1,ney)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: fl
      integer                ny,e,eg,ex,ey,ez
      real*8                 yy,aa,w1(ny1,ney),w2(ny1,ney)


      ny = ny1*ney
      call rzero(ua,ny)
      call rzero(w1,ny)
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            yy = (1.-zgm1(j,2))/2.  ! = 1 for k=1, = 0 for k=ny1
            aa = yy*area(i,k,1,e) + (1-yy)*area(i,k,3,e)
            w1(j,ey) = w1(j,ey) + aa
            ua(j,ey) = ua(j,ey) + aa*u(i,j,k,e)
         enddo
         enddo
         enddo
      enddo
      call gop(w1,w2,'+  ',ny)
      call gop(ua,w2,'+  ',ny)
      if(fl.eq.1)then
         do i=1,ny
            ua(i,1) = ua(i,1)/w1(i,1)
         enddo
      endif

      return
      end

      subroutine planar_integrate_yz(ua,u,fl)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua(nx1,nex)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: fl
      integer                nx,e,eg,ex,ey,ez
      real*8                 xx,aa,w1(nx1,nex),w2(nx1,nex)

      nx = nx1*nex
      call rzero(ua,nx)
      call rzero(w1,nx)
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            xx = (1.-zgm1(i,1))/2.  ! = 1 for k=1, = 0 for k=nz1
            aa = xx*area(j,k,4,e) + (1-xx)*area(j,k,2,e)
            w1(i,ex) = w1(i,ex) + aa
            ua(i,ex) = ua(i,ex) + aa*u(i,j,k,e)
         enddo
         enddo
         enddo
      enddo
      call gop(w1,w2,'+  ',nx)
      call gop(ua,w2,'+  ',nx)
      if(fl.eq.1)then
         do i=1,nx
            ua(i,1) = ua(i,1)/w1(i,1)
         enddo
      endif

      return
      end


      subroutine eulerian_variable_0(ev0o,nev0,ev0i,ntot,vold)
      include 'SIZE'
      include 'TOTAL'

      integer,intent(in   )::nev0,ntot
      real*8 ,intent(in   )::ev0i(lx1,ly1,lz1,nelv),vold
      real*8 ,intent(  out)::ev0o(nev0)
      real*8 dump(lx1,ly1,lz1,nelv)

      call rzero(ev0,nev0)
      call rzero(dump,ntot)
      ev0o(1)=glmin(ev0i,ntot)
      ev0o(2)=glmax(ev0i,ntot)
      ev0o(3)=glsc2 (bm1,ev0i,ntot)/vold
      call cadd2(dump,ev0i,-ev0o(3),ntot)
      ev0o(4)=sqrt(glsc3(bm1,dump,dump,ntot)/vold)

      return
      end

      subroutine lagrangian_variable_0(lv0o,nlv0,lv0i,nptot,fl)
      include 'PPICLF'

      integer,intent(in   )::nlv0,lv0i,nptot,fl
      real*8 ,intent(  out)::lv0o(nlv0)
      real*8 dump(ppiclf_npart)
      integer i

      if(ppiclf_npart.gt.0)then
         if(fl.eq.0)then
            do i=1,ppiclf_npart
               dump(i)=ppiclf_y(lv0i,i)
            enddo
         elseif(fl.eq.1)then
            do i=1,ppiclf_npart
               dump(i)=ppiclf_rprop(lv0i,i)
            enddo
         endif
      endif

      lv0o(1)=glmin(minval(dump),1)
      lv0o(2)=glmax(maxval(dump),1)
      lv0o(3)=glsum(sum(dump),1)/nptot
      call cadd2(dump,dump,-lv0o(3),ppiclf_npart)
      lv0o(4)=sqrt(glsum(dot_product(dump,dump),1)/nptot)

      return
      end




      subroutine get_unique_1dl_x(ua,u,iny,ily,inz,ilz)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((nx1-1)*nex+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: iny,ily,inz,ilz
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((nx1-1)*nex+1)

      ntot1=(nx1-1)*nex+1
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      k=ilz
      j=ily
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ey.eq.iny.and.ez.eq.inz)then
            do i=1,nx1-1
               ua((ex-1)*(nx1-1)+i)=u(i,j,k,e)
            enddo
            if(ex.eq.nex)then
               ua(ntot1)=u(nx1,j,k,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end



      subroutine get_unique_1dl_y(ua,u,inx,ilx,inz,ilz)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((ny1-1)*ney+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: inx,ilx,inz,ilz
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((ny1-1)*ney+1)

      ntot1=(ny1-1)*ney+1
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      k=ilz
      i=ilx
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ex.eq.inx.and.ez.eq.inz)then
            do j=1,ny1-1
               ua((ey-1)*(ny1-1)+j)=u(i,j,k,e)
            enddo
            if(ey.eq.ney)then
               ua(ntot1)=u(i,ny1,k,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end


      subroutine get_unique_1dl_z(ua,u,inx,ilx,iny,ily)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((nz1-1)*nez+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: inx,ilx,iny,ily
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((nz1-1)*nez+1)

      ntot1=(nz1-1)*nez+1
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      j=ily
      i=ilx
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ex.eq.inx.and.ey.eq.iny)then
            do k=1,nz1-1
               ua((ez-1)*(nz1-1)+k)=u(i,j,k,e)
            enddo
            if(ez.eq.nez)then
               ua(ntot1)=u(i,j,nz1,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end


      subroutine get_unique_2ds_x(ua,u,inx,ilx)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((ny1-1)*ney+1,(nz1-1)*nez+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: inx,ilx
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((ny1-1)*ney+1,(nz1-1)*nez+1)

      ntot1=((ny1-1)*ney+1)*((nz1-1)*nez+1)
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      i=ilx
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ex.eq.inx)then
            do k=1,nz1-1
            do j=1,ny1-1
               ua((ey-1)*(ny1-1)+j,(ez-1)*(nz1-1)+k)=u(i,j,k,e)
            enddo
            enddo
            if(ey.eq.ney)then
            do k=1,nz1-1
               ua((ny1-1)*ney+1,(ez-1)*(nz1-1)+k)=u(i,ny1,k,e)
            enddo
            endif
            if(ez.eq.nez)then
            do j=1,ny1-1
               ua((ey-1)*(ny1-1)+j,(nz1-1)*nez+1)=u(i,j,nz1,e)
            enddo
            endif
            if(ey.eq.ney.and.ez.eq.nez)then
               ua((ny1-1)*ney+1,(nz1-1)*nez+1)=u(i,ny1,nz1,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end


      subroutine get_unique_2ds_y(ua,u,iny,ily)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((nx1-1)*nex+1,(nz1-1)*nez+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: iny,ily
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((nx1-1)*nex+1,(nz1-1)*nez+1)

      ntot1=((nx1-1)*nex+1)*((nz1-1)*nez+1)
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      j=ily
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ey.eq.iny)then
            do k=1,nz1-1
            do i=1,nx1-1
               ua((ex-1)*(nx1-1)+i,(ez-1)*(nz1-1)+k)=u(i,j,k,e)
            enddo
            enddo
            if(ex.eq.nex)then
            do k=1,nz1-1
               ua((nx1-1)*nex+1,(ez-1)*(nz1-1)+k)=u(nx1,j,k,e)
            enddo
            endif
            if(ez.eq.nez)then
            do i=1,nx1-1
               ua((ex-1)*(nx1-1)+i,(nz1-1)*nez+1)=u(i,j,nz1,e)
            enddo
            endif
            if(ex.eq.nex.and.ez.eq.nez)then
               ua((nx1-1)*nex+1,(nz1-1)*nez+1)=u(nx1,j,nz1,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end


      subroutine get_unique_2ds_z(ua,u,inz,ilz)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((nx1-1)*nex+1,(ny1-1)*ney+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer,intent(in)  :: inz,ilz
      integer                ntot1,e,eg,ex,ey,ez
      real*8                 w1((nx1-1)*nex+1,(ny1-1)*ney+1)

      ntot1=((nx1-1)*nex+1)*((ny1-1)*ney+1)
      call rzero(ua,ntot1)
      call rzero(w1,ntot1)
      k=ilz
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         if(ez.eq.inz)then
            do j=1,ny1-1
            do i=1,nx1-1
               ua((ex-1)*(nx1-1)+i,(ey-1)*(ny1-1)+j)=u(i,j,k,e)
            enddo
            enddo
            if(ex.eq.nex)then
            do j=1,ny1-1
               ua((nx1-1)*nex+1,(ey-1)*(ny1-1)+j)=u(nx1,j,k,e)
            enddo
            endif
            if(ey.eq.ney)then
            do i=1,nx1-1
               ua((ex-1)*(nx1-1)+i,(ny1-1)*ney+1)=u(i,ny1,k,e)
            enddo
            endif
            if(ex.eq.nex.and.ey.eq.ney)then
               ua((nx1-1)*nex+1,(ny1-1)*ney+1)=u(nx1,ny1,k,e)
            endif
         endif
      enddo
      call gop(ua,w1,'+  ',ntot1)

      return
      end


      subroutine get_unique_3df(ua,u)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua((nx1-1)*nex+1,(ny1-1)*ney+1
     >                         ,(nz1-1)*nez+1)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer                nxyz1,e,eg,ex,ey,ez
      real*8                 w1((nx1-1)*nex+1,(ny1-1)*ney+1
     >                         ,(nz1-1)*nez+1)

      nxyz1=((nx1-1)*nex+1)*((ny1-1)*ney+1)*((nz1-1)*nez+1)
      call rzero(ua,nxyz1)
      call rzero(w1,nxyz1)
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
c         do k=1,nz1
c         do j=1,ny1
c         do i=1,nx1
c            ua((ex-1)*(nx1-1)+i,(ey-1)*(ny1-1)+j,(ez-1)*(nz1-1)+k)
c     >      =u(i,j,k,e)
c         enddo
c         enddo
c         enddo
         do k=1,nz1-1
         do j=1,ny1-1
         do i=1,nx1-1
            ua((ex-1)*(nx1-1)+i,(ey-1)*(ny1-1)+j,(ez-1)*(nz1-1)+k)
     >      =u(i,j,k,e)
         enddo
         enddo
         enddo

         if(ex.eq.nex)then
         do k=1,nz1-1
         do j=1,ny1-1
            ua((nx1-1)*nex+1,(ey-1)*(ny1-1)+j,(ez-1)*(nz1-1)+k)
     >      =u(nx1,j,k,e)
         enddo
         enddo
         endif

         if(ey.eq.ney)then
         do k=1,nz1-1
         do i=1,nx1-1
            ua((ex-1)*(nx1-1)+i,(ny1-1)*ney+1,(ez-1)*(nz1-1)+k)
     >      =u(i,ny1,k,e)
         enddo
         enddo
         endif


         if(ez.eq.nez)then
         do j=1,ny1-1
         do i=1,nx1-1
            ua((ex-1)*(nx1-1)+i,(ey-1)*(ny1-1)+j,(nz1-1)*nez+1)
     >      =u(i,j,nz1,e)
         enddo
         enddo
         endif

         if(ex.eq.nex.and.ey.eq.ney)then
         do k=1,nz1-1
            ua((nx1-1)*nex+1,(ny1-1)*ney+1,(ez-1)*(nz1-1)+k)
     >      =u(nx1,ny1,k,e)
         enddo
         endif

         if(ex.eq.nex.and.ez.eq.nez)then
         do j=1,ny1-1
            ua((nx1-1)*nex+1,(ey-1)*(ny1-1)+j,(nz1-1)*nez+1)
     >      =u(nx1,j,nz1,e)
         enddo
         endif

         if(ey.eq.ney.and.ez.eq.nez)then
         do i=1,nx1-1
            ua((ex-1)*(nx1-1)+i,(ny1-1)*ney+1,(nz1-1)*nez+1)
     >      =u(i,ny1,nz1,e)
         enddo
         endif

         if(ex.eq.nex.and.ey.eq.ney.and.ez.eq.nez)then
            ua((nx1-1)*nex+1,(ny1-1)*ney+1,(nz1-1)*nez+1)
     >      =u(nx1,ny1,nz1,e)
         endif

      enddo
      call gop(ua,w1,'+  ',nxyz1)

      return
      end


      subroutine get_unique_3dp_index(ppi,ppn)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'
c      include 'PPICLF'

      integer,intent(in   )::ppn
      integer,intent(  out)::ppi(np)
      integer dump(np)
      integer i

      call izero(ppi,np)
      ppi(nid+1)=ppn
      call igop(ppi,dump,'+  ',np)

      call icopy(dump,ppi,np)
      ppi(2)=ppi(1)
      ppi(1)=0
      do i=3,np
         ppi(i)=ppi(i-1)+dump(i-1)
      enddo

      return
      end

      subroutine get_unique_3dp(pp3d,ppn,ppl,ppi,fl)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'
      include 'PPICLF'

      integer,intent(in   )::ppn,ppl,ppi(np),fl
      real*8 ,intent(  out)::pp3d(ppn)
      real*8 dump(ppn)
      integer i

      call rzero(pp3d,ppn)
      call rzero(dump,ppn)
      if(ppiclf_npart.gt.0)then
         if(fl.eq.0)then
            do i=1,ppiclf_npart
               pp3d(ppi(nid+1)+i)=ppiclf_y(ppl,i)
            enddo
         elseif(fl.eq.1)then
            do i=1,ppiclf_npart
               pp3d(ppi(nid+1)+i)=ppiclf_rprop(ppl,i)
            enddo
         endif
      endif
      call gop(pp3d,dump,'+  ',ppn)

      return
      end


      subroutine get_unique_3dp_capture(pp3d,ppnv,ppn
     >                                 ,ppx,ppxn_lim,ppxn,ppi)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'
c      include 'PPICLF'
      integer,intent(in   )::ppnv,ppn,ppxn_lim,ppxn,ppi(np)
      real*8 ,intent(in   )::ppx(ppxn_lim,ppnv)
      real*8 ,intent(  out)::pp3d(ppnv,ppn)
      real*8 dump(ppnv,ppn)
      integer i

      call rzero(pp3d,ppn*ppnv)
      call rzero(dump,ppn*ppnv)

      if(ppxn.gt.0)then
         do j=1,ppnv
         do i=1,ppxn
            pp3d(j,ppi(nid+1)+i)=ppx(i,j)
         enddo
         enddo
      endif
      call gop(pp3d,dump,'+  ',ppn*ppnv)

      return
      end


      subroutine get_3df(ua,u)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: ua(nx1*nex,ny1*ney,nz1*nez)
      real*8 ,intent(in)  :: u(nx1,ny1,nz1,nelv)
      integer                nxyz,e,eg,ex,ey,ez
      real*8                 w1(nx1*nex,ny1*ney,nz1*nez)

      nxyz=nx1*nex*ny1*ney*nz1*nez
      call rzero(ua,nxyz)
      call rzero(w1,nxyz)
      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            ua((ex-1)*nx1+i,(ey-1)*ny1+j,(ez-1)*nz1+k)=u(i,j,k,e)
         enddo
         enddo
         enddo
      enddo
      call gop(ua,w1,'+  ',nxyz)

      return
      end

      subroutine get_3df_reverse(u,ua)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'
      include 'WZ'
      include 'ZPER'

      common /POST/          nex,ney,nez
      real*8 ,intent(out) :: u(nx1,ny1,nz1,nelv)
      real*8 ,intent(in)  :: ua(nx1*nex,ny1*ney,nz1*nez)
      integer                e,eg,ex,ey,ez

      do e=1,nelt
         eg = lglel(e)
         call get_exyz(ex,ey,ez,eg,nex,ney,nez)
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            u(i,j,k,e)=ua((ex-1)*nx1+i,(ey-1)*ny1+j,(ez-1)*nz1+k)
         enddo
         enddo
         enddo
      enddo
      return
      end


      subroutine get_filename(filename,head,num,ext)
      character*32,intent(out)::filename
      integer     ,intent(in) ::num
      character*32,intent(in) ::head,ext
      character*32              chr,zone,istr
      integer                   i

      chr = '00000'
      write(istr,"(I6)") num
      zone = adjustr(trim(chr)//trim(adjustl(adjustr(istr))))
      do i=1,15
         if(zone(7:7).ne.' ')then
            zone(1:1) = ' '
            zone = adjustl(zone)
         else
            go to 01
         endif
      enddo
01    continue
      filename=trim(head)//trim(zone)//trim(ext)

      return
      end

      subroutine unique_array_1d(ua,u,n1,ne)
      real*8 ,intent(out) :: ua((n1-1)*ne+1)
      real*8 ,intent(in)  :: u(n1*ne)
      integer,intent(in)  :: n1,ne
      integer                i,j

      do j=1,ne
         do i=1,n1-1
            ua((j-1)*(n1-1)+i)=u((j-1)*n1+i)
         enddo
      enddo
      ua((n1-1)*ne+1)=u(n1*ne)

      return
      end


      subroutine write_file(filename,n,x,fl)
      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(in)      ::x(n)
      integer,intent(in)     ::fl ! 0-rewind ; 1-append
c      print*,'filename,n,x(1)',filename,n,x(1)
      if(fl.eq.0)then
         open(unit=03,file=filename,form='binary'
     >       ,status='replace',position='rewind',action='write')
         write(03) x

c         open(unit=04,file=trim(filename)//'.dat',form='formatted'
c     >       ,status='replace',position='rewind',action='write')
c         write(04,'(1p1e19.9e3)') x
c         print*,'x',x

      elseif(fl.eq.1)then
         open(unit=03,file=filename,form='binary'
     >       ,status='old',position='append',action='write')
         write(03) x

c         open(unit=04,file=trim(filename)//'.dat',form='formatted'
c     >       ,status='old',position='append',action='write')
c         write(04,'(1p1e19.9e3)') x
c         print*,'x',x

      endif
      close(03)

c      close(04)

      return
      end

      subroutine write_file_particle(filename,n,x,nt,fl)
      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(in)      ::x(nt)
      integer,intent(in)     ::fl ! 0-rewind ; 1-append
c      print*,'filename,n,x(1)',filename,n,x(1)
      if(fl.eq.0)then
         open(unit=03,file=filename,form='binary'
     >       ,status='replace',position='rewind',action='write')
         write(03) x(1:n)

c         open(unit=04,file=trim(filename)//'.dat',form='formatted'
c     >       ,status='replace',position='rewind',action='write')
c         write(04,'(1p1e19.9e3)') x
c         print*,'x',x

      elseif(fl.eq.1)then
         open(unit=03,file=filename,form='binary'
     >       ,status='old',position='append',action='write')
         write(03) x(1:n)

c         open(unit=04,file=trim(filename)//'.dat',form='formatted'
c     >       ,status='old',position='append',action='write')
c         write(04,'(1p1e19.9e3)') x
c         print*,'x',x

      endif
      close(03)

c      close(04)

      return
      end


      subroutine write_file_particle_sic(filename,n,x,fl)
      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(in)      ::x(n)
      integer,intent(in)     ::fl ! 0-rewind ; 1-append
c      print*,'filename,n,x(1)',filename,n,x(1)
      if(fl.eq.0)then
         open(unit=04,file=filename,form='formatted'
     >       ,status='replace',position='rewind',action='write')
         write(04,'(1p3e19.9e3)') x
c         print*,'x',x

      elseif(fl.eq.1)then
         open(unit=04,file=filename,form='formatted'
     >       ,status='old',position='append',action='write')
         write(04,'(1p3e19.9e3)') x
c         print*,'x',x

      endif
      close(03)

c      close(04)

      return
      end

      subroutine read_file(filename,n,x,i)
      include 'SIZE'
      include 'GEOM'
      include 'PARALLEL'

      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(out)     ::x(n)
      integer,intent(inout)  ::i
      integer                  j
      real*8                   w(n)

c         open(unit=05,file=filename,form='binary',access='direct'
c     >     ,recl=n*8,status='old',position='rewind',action='read')
      call rzero(x,n)
      if(nid.eq.1)then
         open(unit=05,file=filename,form='binary',access='direct'
     >     ,recl=8,status='old',action='read')

          do j=1,n
             i=i+1
             read(05,rec=i) x(j)
          enddo

          close(05)
      endif
      call gop(x,w,'+  ',n)

      return
      end


      subroutine write_file_1d(filename,x,y,n,t,fl)
      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(in)      ::x(n)
      real*8,intent(in)      ::y(n)
      real*8,intent(in)      ::t
      integer,intent(in)     ::fl

      open(unit=02,file=filename)
      if(fl.eq.1)write(02,'(A,1p1e19.9e3)') 'time=',t
      do i=1,n
         write(02,'(1p2e19.9e3)') x(i),y(i)
      enddo
      close(02)

      return
      end

      subroutine write_file_3d(filename,n,x,fl)
      character*32,intent(in)::filename
      integer,intent(in)     ::n
      real*8,intent(in)      ::x(n)
      integer,intent(in)     ::fl ! 0-rewind ; 1-append

      if(fl.eq.0)then
         open(unit=03,file=filename,form='binary'
     >       ,status='replace',position='rewind',action='write')
         write(03) x

c         open(unit=04,file='1dt_000000.dat',form='formatted'
c     >       ,status='replace',position='rewind',action='write')
c         write(04,'(1p12e19.9e3)') x
c         print*,'x',x
      elseif(fl.eq.1)then
         open(unit=03,file=filename,form='binary'
     >       ,status='old',position='append',action='write')
         write(03) x

c         open(unit=04,file='1dt_000000.dat',form='formatted'
c     >       ,status='old',position='append',action='write')
c         write(04,'(1p12e19.9e3)') x
c         print*,'x',x
      endif
      close(03)
c      close(04)

      return
      end


      subroutine dissipation(diss,sij,sij2) ! epsilon
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'

      real*8 diss(lx1,ly1,lz1,lelv)
      real*8 sij (lx1,ly1,lz1,lelv,6)
      real*8 sij2(lx1,ly1,lz1,lelv,6)

      do i=1,lx1*ly1*lz1*lelv
         diss(i,1,1,1)=-2.d0*param(2)*(
     $      (sij2(i,1,1,1,1)   +sij2(i,1,1,1,2)   +sij2(i,1,1,1,3)
     $+2.d0*(sij2(i,1,1,1,4)   +sij2(i,1,1,1,5)   +sij2(i,1,1,1,6)   ))
     $     -(sij (i,1,1,1,1)**2+sij (i,1,1,1,2)**2+sij (i,1,1,1,3)**2
     $+2.d0*(sij (i,1,1,1,4)**2+sij (i,1,1,1,5)**2+sij (i,1,1,1,6)**2))
     $                                )
      enddo

      return
      end

      subroutine production(prod,sij,uu,vv,ww,uv,vw,uw) ! P
      include 'SIZE'
      include 'TOTAL'

      real*8 prod(lx1,ly1,lz1,lelv)
      real*8 sij (lx1,ly1,lz1,lelv,6)
      real*8 uu  (lx1,ly1,lz1,lelv)
      real*8 vv  (lx1,ly1,lz1,lelv)
      real*8 ww  (lx1,ly1,lz1,lelv)
      real*8 uv  (lx1,ly1,lz1,lelv)
      real*8 vw  (lx1,ly1,lz1,lelv)
      real*8 uw  (lx1,ly1,lz1,lelv)

      do i=1,lx1*ly1*lz1*lelv
         prod(i,1,1,1)=-(  uu(i,1,1,1)*sij(i,1,1,1,1)
     $                    +vv(i,1,1,1)*sij(i,1,1,1,2)
     $                    +ww(i,1,1,1)*sij(i,1,1,1,3)
     $              +2.d0*(uv(i,1,1,1)*sij(i,1,1,1,4)
     $                    +vw(i,1,1,1)*sij(i,1,1,1,5)
     $                    +uw(i,1,1,1)*sij(i,1,1,1,6)))
      enddo

      return
      end



      subroutine mean_convection(conv,u,v,w,k) ! Dk/Dt
      include 'SIZE'
      include 'TOTAL'
      include 'NEKUSE'

      real conv(lx1,ly1,lz1,lelt)
      real u   (lx1,ly1,lz1,lelv)
      real v   (lx1,ly1,lz1,lelv)
      real w   (lx1,ly1,lz1,lelv)
      real k   (lx1,ly1,lz1,lelv)
      real kx  (lx1,ly1,lz1,lelv)
      real ky  (lx1,ly1,lz1,lelv)
      real kz  (lx1,ly1,lz1,lelv)
      common /POST02/ kx,ky,kz,vgx

      n=lx1*ly1*lz1*lelv
      call copy(vgx,k,n)
      call gradm1(kx,ky,kz,vgx)
      call smooth_fld(kx,1)
      call smooth_fld(ky,2)
      call smooth_fld(kz,3)
      call col2(kx,u,n)
      call col2(ky,v,n)
      call col2(kz,w,n)
      call dadd4s1(conv,kx,ky,kz,-1.d0,n)
c      do i=1,n
c         conv(i,1,1,1)=kx(i,1,1,1)+ky(i,1,1,1)+kz(i,1,1,1)
c      enddo

      return
      end

      subroutine transport(tx,ty,tz,uu2,uv2,uw2,vu2,vv2,vw2,wu2,wv2
     >                       ,ww2,uvw,u,v,w,uu,vv,ww,uv,vw,uw)
      include 'SIZE'
      include 'TOTAL'

      real*8 ,intent(  out):: tx(lx1,ly1,lz1,lelv)
      real*8 ,intent(  out):: ty(lx1,ly1,lz1,lelv)
      real*8 ,intent(  out):: tz(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: uu2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: uv2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: uw2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: vu2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: vv2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: vw2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: wu2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: wv2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: ww2(lx1,ly1,lz1,lelv)
      real*8 ,intent(inout):: uvw(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: u(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: v(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: w(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: uu(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: vv(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: ww(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: uv(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: vw(lx1,ly1,lz1,lelv)
      real*8 ,intent(in   ):: uw(lx1,ly1,lz1,lelv)
c         if(nid.eq.0)print*,'10000000002.1'
      do i=1,lx1*ly1*lz1*lelv
         uu2(i,1,1,1)=uu2(i,1,1,1)-u(i,1,1,1)*u(i,1,1,1)**2
     >    -u(i,1,1,1)*uu(i,1,1,1)-2*uu(i,1,1,1)*u(i,1,1,1)
         uv2(i,1,1,1)=uv2(i,1,1,1)-u(i,1,1,1)*v(i,1,1,1)**2
     >    -u(i,1,1,1)*vv(i,1,1,1)-2*uv(i,1,1,1)*v(i,1,1,1)
         uw2(i,1,1,1)=uw2(i,1,1,1)-u(i,1,1,1)*w(i,1,1,1)**2
     >    -u(i,1,1,1)*ww(i,1,1,1)-2*uw(i,1,1,1)*w(i,1,1,1)
         vu2(i,1,1,1)=vu2(i,1,1,1)-v(i,1,1,1)*u(i,1,1,1)**2
     >    -v(i,1,1,1)*uu(i,1,1,1)-2*uv(i,1,1,1)*u(i,1,1,1)
         vv2(i,1,1,1)=vv2(i,1,1,1)-v(i,1,1,1)*v(i,1,1,1)**2
     >    -v(i,1,1,1)*vv(i,1,1,1)-2*vv(i,1,1,1)*v(i,1,1,1)
         vw2(i,1,1,1)=vw2(i,1,1,1)-v(i,1,1,1)*w(i,1,1,1)**2
     >    -v(i,1,1,1)*ww(i,1,1,1)-2*vw(i,1,1,1)*w(i,1,1,1)
         wu2(i,1,1,1)=wu2(i,1,1,1)-w(i,1,1,1)*u(i,1,1,1)**2
     >    -w(i,1,1,1)*uu(i,1,1,1)-2*uw(i,1,1,1)*u(i,1,1,1)
         wv2(i,1,1,1)=wv2(i,1,1,1)-w(i,1,1,1)*v(i,1,1,1)**2
     >    -w(i,1,1,1)*vv(i,1,1,1)-2*vw(i,1,1,1)*v(i,1,1,1)
         ww2(i,1,1,1)=ww2(i,1,1,1)-w(i,1,1,1)*w(i,1,1,1)**2
     >    -w(i,1,1,1)*ww(i,1,1,1)-2*ww(i,1,1,1)*w(i,1,1,1)
         uvw(i,1,1,1)=uvw(i,1,1,1)-u(i,1,1,1)*vw(i,1,1,1)
     >    -v(i,1,1,1) *uw(i,1,1,1)-w(i,1,1,1)*uv(i,1,1,1)

         tx(i,1,1,1)=-5.d-1*(uu2(i,1,1,1)+uv2(i,1,1,1)+uw2(i,1,1,1))
         ty(i,1,1,1)=-5.d-1*(vu2(i,1,1,1)+vv2(i,1,1,1)+vw2(i,1,1,1))
         tz(i,1,1,1)=-5.d-1*(wu2(i,1,1,1)+wv2(i,1,1,1)+ww2(i,1,1,1))
      enddo

      return
      end


      subroutine lambdaci(lci)
c
c     Generate Lambda-ci vortex
c
      include 'SIZE'
      include 'TOTAL'

      real*8 lci(lx1,ly1,lz1,1)
      real*8 udx(lx1,ly1,lz1,nelv),udy(lx1,ly1,lz1,nelv),
     $       udz(lx1,ly1,lz1,nelv),vdx(lx1,ly1,lz1,nelv),
     $       vdy(lx1,ly1,lz1,nelv),vdz(lx1,ly1,lz1,nelv),
     $       wdx(lx1,ly1,lz1,nelv),wdy(lx1,ly1,lz1,nelv),
     $       wdz(lx1,ly1,lz1,nelv)
      parameter (lxyz=lx1*ly1*lz1)
      real*8 gije(lxyz,ldim,ldim),a(ldim,ldim)
      real*8 wr(3),wi(3)
      real*8 work(4*3),aux
      integer iaux,imax

      nxyz = nx1*ny1*nz1
      n    = nxyz*nelv

      wght = 0.5
      ncut = 1
      call filter_s0(vx,wght,ncut,'vx')
      call filter_s0(vy,wght,ncut,'vy')
      call filter_s0(vz,wght,ncut,'vz')

      do ie=1,nelv
         ! Compute velocity gradient tensor
         call comp_gije(gije,vx(1,1,1,ie),vy(1,1,1,ie),vz(1,1,1,ie),ie)
         do l=1,nxyz
            udx(l,1,1,ie)=gije(l,1,1)
            udy(l,1,1,ie)=gije(l,1,2)
            udz(l,1,1,ie)=gije(l,1,3)

            vdx(l,1,1,ie)=gije(l,2,1)
            vdy(l,1,1,ie)=gije(l,2,2)
            vdz(l,1,1,ie)=gije(l,2,3)

            wdx(l,1,1,ie)=gije(l,3,1)
            wdy(l,1,1,ie)=gije(l,3,2)
            wdz(l,1,1,ie)=gije(l,3,3)
         enddo
      enddo

c     Smooth derivatives
      call smooth_fld(udx,1)
      call smooth_fld(udy,2)
      call smooth_fld(udz,3)

      call smooth_fld(vdx,1)
      call smooth_fld(vdy,2)
      call smooth_fld(vdz,3)

      call smooth_fld(wdx,1)
      call smooth_fld(wdy,2)
      call smooth_fld(wdz,3)

c     Compute lci
      do ie=1,nelv
         do l=1,nxyz
            a(1,1)=udx(l,1,1,ie)
            a(1,2)=udy(l,1,1,ie)
            a(1,3)=udz(l,1,1,ie)

            a(2,1)=vdx(l,1,1,ie)
            a(2,2)=vdy(l,1,1,ie)
            a(2,3)=vdz(l,1,1,ie)

            a(3,1)=wdx(l,1,1,ie)
            a(3,2)=wdy(l,1,1,ie)
            a(3,3)=wdz(l,1,1,ie)

            call dgeev('N','N',3,a,3
     $                ,wr,wi,a,3,a,3,work,4*3,iaux)
            imax=idamax(3,wi,1)
            lci(l,1,1,ie) = abs(wi(imax))
         enddo

      enddo

      return
      end

      subroutine smooth_fld(u,ddir)

      include 'SIZE'
      include 'TOTAL'

      real*8 u(lx1,ly1,lz1,nelv),udum(lx1,ly1,lz1,nelv)
      integer i,j,k,im,jm,km,ie,ddir

      nxyz = nx1*ny1*nz1
      n    = nxyz*nelv
      call copy(udum,u,n)

      if (ddir.eq.1) then
c       x derivative
        do ie=1,nelv
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            if (i.eq.1) then
              im = i+1
              udum(i,j,k,ie) = u(im,j,k,ie)
            elseif (i.eq.nx1) then
              im = i-1
              udum(i,j,k,ie) = u(im,j,k,ie)
            endif
         enddo
         enddo
         enddo
        enddo
      elseif (ddir.eq.2) then


c       y derivative
        do ie=1,nelv
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            if (j.eq.1) then
              jm = j+1
              udum(i,j,k,ie) = u(i,jm,k,ie)
            elseif (j.eq.ny1) then
              jm = j-1
              udum(i,j,k,ie) = u(i,jm,k,ie)
            endif
         enddo
         enddo
         enddo
        enddo
      elseif (ddir.eq.3) then
c       z derivative
        do ie=1,nelv
         do k=1,nz1
         do j=1,ny1
         do i=1,nx1
            if (k.eq.1) then
              km = k+1
              udum(i,j,k,ie) = u(i,j,km,ie)
            elseif (k.eq.nz1) then
              km = k-1
              udum(i,j,k,ie) = u(i,j,km,ie)
            endif
         enddo
         enddo
         enddo
        enddo

      endif

      call copy(u,udum,n)
      call dsavg(u)

      return
      end


      subroutine gradient(grao,grai)
c     calculate density material time derivative at the grid points
c     used for inviscid unsteady force
      include 'SIZE'
      include 'TOTAL'
c      include 'INPUT'
c      include 'GEOM'
c      include 'SOLN'
c      include 'CMTDATA'
c      include 'CMTPART'

      integer e
      parameter (ldd=lxd*lyd*lzd)

      real ur(lx1,ly1,lz1),us(lx1,ly1,lz1),ut(lx1,ly1,lz1),
     >     urp(lx1,ly1,lz1), usp(lx1,ly1,lz1), utp(lx1,ly1,lz1)
      real pcheat
      real dvdx(lx1,ly1,lz1,lelt),
     >     dvdy(lx1,ly1,lz1,lelt),
     >     dvdz(lx1,ly1,lz1,lelt)
      real grai(lx1,ly1,lz1,lelt),grao(lx1,ly1,lz1,lelt,3)

      pcheat = 0.0d+0
      if (if3d) pcheat = 1.0d+0

c     set fluid volume fraction
c      do i=1,lx1*ly1*lz1*lelt
c         phig(i,1,1,1) = 1.d0 - ptw(i,1,1,1,4)
c      enddo

c     first derivative

      do e=1,nelt
         call gradl_rst(ur,us,ut,grai(1,1,1,e),lx1,if3d)
c         call gradl_rst(urp,usp,utp,phig(1,1,1,e),lx1,if3d)
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
c         print*,'grai-vz',grai(i,j,k,e)-vy(i,j,k,e)
         dvdx(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(grai(i,j,k,e)/phig(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         *(grai(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         + SXM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*utp(i,j,k))
     >         + RXM1(i,j,k,e)*ur(i,j,k)  + SXM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
         dvdy(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(grai(i,j,k,e)/phig(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         *(grai(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         + SYM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*utp(i,j,k))
     >         + RYM1(i,j,k,e)*ur(i,j,k)  + SYM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
         dvdz(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(grai(i,j,k,e)/phig(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         *(grai(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         + SZM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*utp(i,j,k))
     >         + RZM1(i,j,k,e)*ur(i,j,k)  + SZM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
c
c
c     print*,'grai,dvdx,dvdy,dvdz,phig',grai(i,j,k,e),dvdx(i,j,k,e),
c     >          dvdy(i,j,k,e),dvdz(i,j,k,e),phig(i,j,k,e)
      enddo
      enddo
      enddo
      enddo

c     Laplacian
      do e=1,nelt
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         grao(i,j,k,e,1)=dvdx(i,j,k,e)
         grao(i,j,k,e,2)=dvdy(i,j,k,e)
         grao(i,j,k,e,3)=dvdz(i,j,k,e)
c         print*,'grao(i,j,k,e)',grao(i,j,k,e),dvdx2(i,j,k,e),
c     >          dvdy2(i,j,k,e),dvdz2(i,j,k,e)
      enddo
      enddo
      enddo
      enddo

      return
      end


c----------------------------------------------------------------------


      subroutine laplacian(lapo,lapi)
c     calculate density material time derivative at the grid points
c     used for inviscid unsteady force
      include 'SIZE'
      include 'TOTAL'
c      include 'INPUT'
c      include 'GEOM'
c      include 'SOLN'
c      include 'CMTDATA'
c      include 'CMTPART'

      integer e
      parameter (ldd=lxd*lyd*lzd)

      real ur(lx1,ly1,lz1),us(lx1,ly1,lz1),ut(lx1,ly1,lz1),
     >     urp(lx1,ly1,lz1), usp(lx1,ly1,lz1), utp(lx1,ly1,lz1)
      real pcheat
      real dvdx(lx1,ly1,lz1,lelt),dvdx2(lx1,ly1,lz1,lelt),
     >     dvdy(lx1,ly1,lz1,lelt),dvdy2(lx1,ly1,lz1,lelt),
     >     dvdz(lx1,ly1,lz1,lelt),dvdz2(lx1,ly1,lz1,lelt)
      real lapi(lx1,ly1,lz1,lelt),lapo(lx1,ly1,lz1,lelt)

      pcheat = 0.0d+0
      if (if3d) pcheat = 1.0d+0

c     set fluid volume fraction
c      do i=1,lx1*ly1*lz1*lelt
c         phig(i,1,1,1) = 1.d0 - ptw(i,1,1,1,4)
c      enddo

c     first derivative

      do e=1,nelt
         call gradl_rst(ur,us,ut,lapi(1,1,1,e),lx1,if3d)
c         call gradl_rst(urp,usp,utp,phig(1,1,1,e),lx1,if3d)
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
c         print*,'lapi-vz',lapi(i,j,k,e)-vy(i,j,k,e)
         dvdx(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(lapi(i,j,k,e)/phig(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         *(lapi(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         + SXM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*utp(i,j,k))
     >         + RXM1(i,j,k,e)*ur(i,j,k)  + SXM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
         dvdy(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(lapi(i,j,k,e)/phig(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         *(lapi(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         + SYM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*utp(i,j,k))
     >         + RYM1(i,j,k,e)*ur(i,j,k)  + SYM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
         dvdz(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(lapi(i,j,k,e)/phig(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         *(lapi(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         + SZM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*utp(i,j,k))
     >         + RZM1(i,j,k,e)*ur(i,j,k)  + SZM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
c
c     print*,'lapi,dvdx,dvdy,dvdz,phig',lapi(i,j,k,e),dvdx(i,j,k,e),
c     >          dvdy(i,j,k,e),dvdz(i,j,k,e),phig(i,j,k,e)
      enddo
      enddo
      enddo
      enddo

c     second derivative

      do e=1,nelt
         call gradl_rst(ur,us,ut,dvdx(1,1,1,e),lx1,if3d)
c         call gradl_rst(urp,usp,utp,phig(1,1,1,e),lx1,if3d)
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         dvdx2(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(dvdx(i,j,k,e)/phig(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         *(dvdx(i,j,k,e)*(RXM1(i,j,k,e)*urp(i,j,k)
     >         + SXM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*utp(i,j,k))
     >         + RXM1(i,j,k,e)*ur(i,j,k)  + SXM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TXM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
      enddo
      enddo
      enddo
      enddo

      do e=1,nelt
         call gradl_rst(ur,us,ut,dvdy(1,1,1,e),lx1,if3d)
c         call gradl_rst(urp,usp,utp,phig(1,1,1,e),lx1,if3d)
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         dvdy2(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(dvdy(i,j,k,e)/phig(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         *(dvdy(i,j,k,e)*(RYM1(i,j,k,e)*urp(i,j,k)
     >         + SYM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*utp(i,j,k))
     >         + RYM1(i,j,k,e)*ur(i,j,k)  + SYM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TYM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
      enddo
      enddo
      enddo
      enddo


      do e=1,nelt
         call gradl_rst(ur,us,ut,dvdz(1,1,1,e),lx1,if3d)
c         call gradl_rst(urp,usp,utp,phig(1,1,1,e),lx1,if3d)
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         dvdz2(i,j,k,e)= 1.0d+0/JACM1(i,j,k,e)
c     >         *(dvdz(i,j,k,e)/phig(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         *(dvdz(i,j,k,e)*(RZM1(i,j,k,e)*urp(i,j,k)
     >         + SZM1(i,j,k,e)*usp(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*utp(i,j,k))
     >         + RZM1(i,j,k,e)*ur(i,j,k)  + SZM1(i,j,k,e)*us(i,j,k)
     >         + pcheat*TZM1(i,j,k,e)*ut(i,j,k))
c     >         / (-1.0*vtrans(i,j,k,e,1))
c    >         / 1.0d+0
      enddo
      enddo
      enddo
      enddo

c     Laplacian
c      do e=1,nelt
c      do k=1,lz1
c      do j=1,ly1
c      do i=1,lx1
c         lapo(i,j,k,e)=dvdx2(i,j,k,e)+dvdy2(i,j,k,e)+dvdz2(i,j,k,e)
c         print*,'lapo(i,j,k,e)',lapo(i,j,k,e),dvdx2(i,j,k,e),
c     >          dvdy2(i,j,k,e),dvdz2(i,j,k,e)
c      enddo
c      enddo
c      enddo
c      enddo

      do i=1,lx1*ly1*lz1*lelt
         lapo(i,1,1,1)=dvdx2(i,1,1,1)+dvdy2(i,1,1,1)+dvdz2(i,1,1,1)
      enddo

      return
      end







c automatically added by makenek
      subroutine usrdat0() 

      return
      end

c automatically added by makenek
      subroutine usrsetvert(glo_num,nel,nx,ny,nz) ! to modify glo_num
      integer*8 glo_num(1)

      return
      end

c automatically added by makenek
      subroutine userqtl

      call userqtl_scig

      return
      end
