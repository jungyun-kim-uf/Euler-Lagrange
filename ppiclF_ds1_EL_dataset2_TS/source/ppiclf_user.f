!-----------------------------------------------------------------------
      subroutine ppiclf_user_SetYdot
!
      implicit none
!
      include "PPICLF"
!
! Internal:
!
      real*8 rpi, rhof, rmass,rmassf, vmag, dp, rep, rphip, rphif,
     >       beta, reps, cds, pi,fx,fy,fz,PHI1,PHI2,PHI3,PHI4,PHI5
      real*8 force_TS, angle,urel,vrel,wrel,u_i,Re,Re_i,phi_p_i,PHI_i

      integer istep
      integer*4 i
 
      rpi  = 4.0*atan(1.0)
      rhof = 1.d0



      ! evaluate ydot
      do i=1,ppiclf_npart
         ! particle mass
         rmass = ppiclf_rprop(PPICLF_R_JVOLP,i)
     >          *ppiclf_rprop(PPICLF_R_JRHOP,i)
         rmassf = ppiclf_rprop(PPICLF_R_JVOLP,i)
     >          *rhof

         ! set ydot for all PPICLF_SLN number of equations
         ppiclf_ydot(PPICLF_JX ,i) = 0.d0
         ppiclf_ydot(PPICLF_JY ,i) = 0.d0
         ppiclf_ydot(PPICLF_JZ ,i) = 0.d0
         ppiclf_ydot(PPICLF_JVX,i) = 0.d0
         ppiclf_ydot(PPICLF_JVY,i) = 0.d0
         ppiclf_ydot(PPICLF_JVZ,i) = 0.d0



        !Tenneti & Subramanian drag law
        dp = ppiclf_rprop(PPICLF_R_JDP,i)
        urel = ppiclf_rprop(PPICLF_R_JUX,i)
        vrel = ppiclf_rprop(PPICLF_R_JUY,i)
        wrel = ppiclf_rprop(PPICLF_R_JUZ,i)
        u_i = sqrt(urel**2 + vrel**2 + wrel**2)

        Re = 39.12106384d0
        Re_i = Re*dp*u_i
        phi_p_i =  ppiclf_rprop(PPICLF_R_JPHIP,i)
        PHI_i = ((1+0.15*((Re_i*(1-phi_p_i))**0.687))/((1-phi_p_i)**2))
     >          +(5.81*phi_p_i/((1-phi_p_i)**2))
     >          +(0.48*phi_p_i**0.3333333333333)/((1-phi_p_i)**3)
     >          +(phi_p_i**3)*Re_i*(1-phi_p_i)*(0.95*(1-phi_p_i)
     >          +(0.61*(phi_p_i**3)/(1-phi_p_i)))


        PHI1 = (1+0.15*((Re_i*(1-phi_p_i))**0.687))/((1-phi_p_i)**2)
        PHI2 = (5.81*phi_p_i/((1-phi_p_i)**2))
        PHI3 = (0.48*phi_p_i**0.3333333333333)/((1-phi_p_i)**3)
        PHI4 = (phi_p_i**3)*Re_i*(1-phi_p_i)
        PHI5 = (0.95*(1-phi_p_i) +(0.61*(phi_p_i**3)/(1-phi_p_i)))

        force_TS= - 3.d0*rpi*dp*PHI_i/Re   !please note the negative sign***
        fx= force_TS*urel
        fy= force_TS*vrel
        fz= force_TS*wrel
        ppiclf_ydotc(PPICLF_JVX,i) = force_TS*urel
        ppiclf_ydotc(PPICLF_JVY,i) = force_TS*vrel
        ppiclf_ydotc(PPICLF_JVZ,i) = force_TS*wrel


        write(*, '(A, F12.6, A, F12.6, A, F12.6, A, F12.6,
     >        A, F12.6, A, F12.6, A, F12.6, A, F12.6, A, F12.6,
     >        A, F12.6, A, F12.6, A, F12.6, A, F12.6, A, F12.6,
     >        A, F12.6, A, F12.6)')
     >        ': urel ', urel, ': vrel ', vrel,
     >        ': wrel ', wrel, ':  u_i ',  u_i,
     >        ': fx ', fx, ': fy ', fy, ': fz ', fz,
     >        ': Re_i', Re_i, ': phi_p_i', phi_p_i,
     >        ': PHI_i ', PHI_i,': PHI1 ', PHI1,': PHI2 ', PHI2,
     >        ': PHI3 ', PHI3,': PHI4 ', PHI4,': PHI5 ', PHI5



      enddo        
      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_user_MapProjPart(map,y,ydot,ydotc,rprop)
!
      implicit none
!
! Input:
!
      real*8 y    (PPICLF_LRS)
      real*8 ydot (PPICLF_LRS)
      real*8 ydotc(PPICLF_LRS)
      real*8 rprop(PPICLF_LRP)
!
! Output:
!
      real*8 map  (PPICLF_LRP_PRO)
!
! Internal:
!
      real*8 dp_norm
!

c      ! particle volume divided by particle diameter for 2d
c      dp_norm = 1./rprop(PPICLF_R_JDP)
c      map(PPICLF_P_JPHIP) = dp_norm*rprop(PPICLF_R_JVOLP)
c      map(PPICLF_P_JFX)   = dp_norm*ydotc(PPICLF_JVX)
c      map(PPICLF_P_JFY)   = dp_norm*ydotc(PPICLF_JVY)

      map(PPICLF_P_JPHIP) = rprop(PPICLF_R_JVOLP)
      map(PPICLF_P_JFX)   = ydotc(PPICLF_JVX)
      map(PPICLF_P_JFY)   = ydotc(PPICLF_JVY)
      map(PPICLF_P_JFZ)   = ydotc(PPICLF_JVZ)

      return
      end
!-----------------------------------------------------------------------
      subroutine ppiclf_user_EvalNearestNeighbor
     >                                        (i,j,yi,rpropi,yj,rpropj)
!
      implicit none
!
      include "PPICLF"
!
! Input:
!
      integer*4 i
      integer*4 j
      real*8 yi    (PPICLF_LRS)
      real*8 rpropi(PPICLF_LRP)
      real*8 yj    (PPICLF_LRS)
      real*8 rpropj(PPICLF_LRP)
!
! Internal:
!
      real*8 ksp,erest
      common /ucollision/ ksp,erest
#ifdef PPICLC
      BIND(C, name="ucollision") :: /ucollision/ ! c binding
#endif

      real*8 rpi2, rthresh, rxdiff, rydiff, rzdiff, rdiff, rm1, rm2,
     >       rmult, eta, rbot, rn_12x, rn_12y, rn_12z, rdelta12,
     >       rv12_mag, rv12_mage, rksp_max, rnmag, rksp_wall, rextra
!
      rpi2  =  9.869604401089358d0
c      if(.false.)then
c      print*,'0000000000000000000001'
      ! other particles
      if (j .ne. 0) then
         rthresh  = 0.5d0*(rpropi(PPICLF_R_JDP) + rpropj(PPICLF_R_JDP))

         rxdiff = yj(PPICLF_JX) - yi(PPICLF_JX)
         rydiff = yj(PPICLF_JY) - yi(PPICLF_JY)
         rzdiff = yj(PPICLF_JZ) - yi(PPICLF_JZ)

         rdiff = sqrt(rxdiff**2 + rydiff**2 + rzdiff**2)

         if (rdiff .gt. rthresh) return

         rm1 = rpropi(PPICLF_R_JRHOP)*rpropi(PPICLF_R_JVOLP)
         rm2 = rpropj(PPICLF_R_JRHOP)*rpropj(PPICLF_R_JVOLP)

         rmult = 1.0d0/sqrt(1.0d0/rm1+1.0d0/rm2)
         eta   = 2.0d0*sqrt(ksp)*log(erest)/sqrt(log(erest)**2+rpi2)
     >           *rmult

         rbot = 1.0d0/rdiff
         rn_12x = rxdiff*rbot
         rn_12y = rydiff*rbot
         rn_12z = rzdiff*rbot

         rdelta12 = rthresh - rdiff

         rv12_mag = (yj(PPICLF_JVX)-yi(PPICLF_JVX))*rn_12x +
     >              (yj(PPICLF_JVY)-yi(PPICLF_JVY))*rn_12y +
     >              (yj(PPICLF_JVZ)-yi(PPICLF_JVZ))*rn_12z

         rv12_mage = rv12_mag*eta
         rksp_max  = ksp*rdelta12
         rnmag     = -rksp_max - rv12_mage

         ppiclf_ydotc(PPICLF_JVX,i) = ppiclf_ydotc(PPICLF_JVX,i)
     >                              + rnmag*rn_12x
         ppiclf_ydotc(PPICLF_JVY,i) = ppiclf_ydotc(PPICLF_JVY,i)
     >                              + rnmag*rn_12y
         ppiclf_ydotc(PPICLF_JVZ,i) = ppiclf_ydotc(PPICLF_JVZ,i)
     >                              + rnmag*rn_12z

      ! boundaries
      elseif (j .eq. 0) then

         rksp_wall = ksp

         ! give a bit larger collision threshold for walls
         rextra   = 0.5d0
         rthresh  = (0.5d0+rextra)*rpropi(PPICLF_R_JDP)

         rxdiff = yj(PPICLF_JX) - yi(PPICLF_JX)
         rydiff = yj(PPICLF_JY) - yi(PPICLF_JY)
         rzdiff = yj(PPICLF_JZ) - yi(PPICLF_JZ)

         rdiff = sqrt(rxdiff**2 + rydiff**2 + rzdiff**2)

         if (rdiff .gt. rthresh) return

         rm1 = rpropi(PPICLF_R_JRHOP)*rpropi(PPICLF_R_JVOLP)

         rmult = sqrt(rm1)
         eta   = 2.0d0*sqrt(rksp_wall)*log(erest)
     >           /sqrt(log(erest)**2+rpi2)*rmult

         rbot = 1.0d0/rdiff
         rn_12x = rxdiff*rbot
         rn_12y = rydiff*rbot
         rn_12z = rzdiff*rbot

         rdelta12 = rthresh - rdiff

         rv12_mag = -1.0d0*(yi(PPICLF_JVX)*rn_12x +
     >                      yi(PPICLF_JVY)*rn_12y +
     >                      yi(PPICLF_JVZ)*rn_12z)

         rv12_mage = rv12_mag*eta
         rksp_max  = rksp_wall*rdelta12
         rnmag     = -rksp_max - rv12_mage

         ppiclf_ydotc(PPICLF_JVX,i) = ppiclf_ydotc(PPICLF_JVX,i)
     >                              + rnmag*rn_12x
         ppiclf_ydotc(PPICLF_JVY,i) = ppiclf_ydotc(PPICLF_JVY,i)
     >                              + rnmag*rn_12y
         ppiclf_ydotc(PPICLF_JVZ,i) = ppiclf_ydotc(PPICLF_JVZ,i)
     >                              + rnmag*rn_12z

      endif
c      endif
c         ppiclf_ydotc(PPICLF_JVX,i) = 0.d0
c         ppiclf_ydotc(PPICLF_JVY,i) = 0.d0
c         ppiclf_ydotc(PPICLF_JVZ,i) = 0.d0

      return
      end
!-----------------------------------------------------------------------
