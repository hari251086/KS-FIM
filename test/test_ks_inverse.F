      program test_ks_inverse
c     Issue #7, Phase B: the inverse KS maps of src/ksinverse.F
c     (Table 2.2, one branch of it, thesis eq 2.73, eq 2.71 turned by
c     -Ra/2) checked against each other, against KSROP's car2ks, and
c     against the closed forms of notebooks/inverse_ks_2_3_4.nb.
      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      parameter (npt = 240)
      double precision pts(3,npt+6), x(3), u(4), ua(4), ub(4), uc(4)
      double precision us(4), xb(3), xd(3), ajac(4,3), xdot(3)
      double precision a_kep(7), r0(3), v0(3), r1(3), v1(3)
      double precision u0a(4), u0b(4), s0a(4), s0b(4)
      double precision u1a(4), u1b(4), s1a(4), s1b(4), urot(4)
      double precision x1a(3), x1b(3), xd1a(3), xd1b(3)
      double precision stat_pos(3,4), sigma(4), Fa(4,4), Fb(4,4)
      double precision eiga(4), eigb(4), up(4), uks(4), ucont(4)
      double precision fibre_angle
      integer npass, nfail, nall, iopt, k, m, ip, ierr, ranka, rankb
      integer nskip, nrevs, nsteps

      call init_constants()
      npass = 0
      nfail = 0
      write(*,*) '=== test_ks_inverse ==='

c     ---- sample points: a spiral over the sphere, radii 6600-46600
c     km, then six special points (near the poles, near x = 0, on
c     both sides of the Ra cut)
      do k = 1, npt
         zf = 1.d0 - dble(2*k-1)/dble(npt)
         rho = dsqrt(1.d0 - zf*zf)
         ang = dble(k)*2.399963229728653d0
         rr = 6600.d0 + dble(mod(k*7919, 40000))
         pts(1,k) = rr*rho*dcos(ang)
         pts(2,k) = rr*rho*dsin(ang)
         pts(3,k) = rr*zf
      end do
      call setpt(pts, npt+1, 1.d-7, 2.d-7, 1.d0, 7000.d0)
      call setpt(pts, npt+2, -3.d-7, 1.d-7, -1.d0, 8000.d0)
      call setpt(pts, npt+3, 1.d-9, 0.6d0, 0.8d0, 9000.d0)
      call setpt(pts, npt+4, -1.d-9, 0.6d0, -0.8d0, 9000.d0)
      call setpt(pts, npt+5, -0.8d0, 1.d-9, 0.6d0, 10000.d0)
      call setpt(pts, npt+6, -0.8d0, -1.d-9, 0.6d0, 10000.d0)
      nall = npt + 6

c     ---- 1. every inverse returns x (via KSROP's ks2car)
      do iopt = 1, 4
         errmax = 0.d0
         do ip = 1, nall
            call getpt(pts, ip, x, rr)
            call ksinv(iopt, x, u)
            do m = 1, 4
               us(m) = 0.d0
            end do
            call ks2car(u, us, xb, xd, 1.d0)
            err = dsqrt((xb(1)-x(1))**2 + (xb(2)-x(2))**2
     &                  + (xb(3)-x(3))**2)/rr
            errmax = dmax1(errmax, err)
         end do
         call check(errmax .lt. 1.d-12, npass, nfail,
     &      'round trip ks2car(ksinv(x)) = x, iopt', iopt, errmax)
      end do

c     ---- 1b. eq 2.72 as printed, El = asin(z/r), loses digits near
c     the poles; ksinv takes El = atan2(z, rho) instead. At 2.2e-7
c     rad from the north pole (point npt+1):
      call getpt(pts, npt+1, x, rr)
      call t2asin(x, u)
      do m = 1, 4
         us(m) = 0.d0
      end do
      call ks2car(u, us, xb, xd, 1.d0)
      errasin = dsqrt((xb(1)-x(1))**2 + (xb(2)-x(2))**2
     &                + (xb(3)-x(3))**2)/rr
      call ksinv(3, x, u)
      call ks2car(u, us, xb, xd, 1.d0)
      erratan = dsqrt((xb(1)-x(1))**2 + (xb(2)-x(2))**2
     &                + (xb(3)-x(3))**2)/rr
      call check(errasin .gt. 1.d-12, npass, nfail,
     &   'printed asin form near the pole, round-trip error', 3,
     &   errasin)
      call check(erratan .lt. 1.d-14, npass, nfail,
     &   'atan2 form near the pole, round-trip error', 3, erratan)

c     ---- 2. iopt 1 is the position part of KSROP's car2ks
      errmax = 0.d0
      do ip = 1, nall
         call getpt(pts, ip, x, rr)
         call ksinv(1, x, u)
         xdot(1) = 0.d0
         xdot(2) = 0.d0
         xdot(3) = 0.d0
         call car2ks(x, xdot, ua, us, 1.d0)
         do m = 1, 4
            errmax = dmax1(errmax, dabs(u(m)-ua(m))/dsqrt(rr))
         end do
      end do
      call check(errmax .lt. 1.d-14, npass, nfail,
     &   'iopt 1 equals KSROP car2ks', 1, errmax)

c     ---- 3. eq 2.73's gauge: u1 u4 = u2 u3
      errmax = 0.d0
      do ip = 1, nall
         call getpt(pts, ip, x, rr)
         call ksinv(3, x, u)
         errmax = dmax1(errmax, dabs(u(1)*u(4) - u(2)*u(3))/rr)
      end do
      call check(errmax .lt. 1.d-14, npass, nfail,
     &   'eq 2.73 gauge u1 u4 = u2 u3', 3, errmax)

c     ---- 4. across the Ra cut (points npt+5, npt+6) eq 2.73 turns
c     u into -u; the turned form (iopt 4) does not jump
      call getpt(pts, npt+5, x, rr)
      call ksinv(3, x, ua)
      call ksinv(4, x, uc)
      call getpt(pts, npt+6, x, rr)
      call ksinv(3, x, ub)
      call ksinv(4, x, u)
      flip = 0.d0
      gap4 = 0.d0
      do m = 1, 4
         flip = flip + (ua(m) + ub(m))**2
         gap4 = gap4 + (uc(m) - u(m))**2
      end do
      flip = dsqrt(flip/rr)
      gap4 = dsqrt(gap4/rr)
      call check(flip .lt. 1.d-6, npass, nfail,
     &   'eq 2.73 gives -u across the Ra cut, |u+ + u-|/sqrt(r)',
     &   3, flip)
      call check(gap4 .lt. 1.d-6, npass, nfail,
     &   'iopt 4 has no Ra cut, |u+ - u-|/sqrt(r)', 4, gap4)

c     ---- 5. at the north pole, eq 2.73 has no limit (u depends on
c     the direction of approach); iopt 4 has one
      do iopt = 3, 4
         x(1) = 1.d-9
         x(2) = 0.d0
         x(3) = 7000.d0
         call ksinv(iopt, x, ua)
         x(1) = -0.5d-9
         x(2) = 0.866d-9
         call ksinv(iopt, x, ub)
         gap = 0.d0
         do m = 1, 4
            gap = gap + (ua(m) - ub(m))**2
         end do
         gap = dsqrt(gap/7000.d0)
         if (iopt .eq. 3) then
            call check(gap .gt. 0.1d0, npass, nfail,
     &         'eq 2.73 has no limit at the north pole, gap', 3, gap)
         else
            call check(gap .lt. 1.d-6, npass, nfail,
     &         'iopt 4 is continuous at the north pole, gap', 4, gap)
         end if
      end do

c     ---- 6. tau and sqrt(r)|du/dx| by finite differences against
c     the closed forms of the notebook (section 3)
      do iopt = 1, 4
         errmax = 0.d0
         errsjn = 0.d0
         sjnmax = 0.d0
         nskip = 0
         do ip = 1, nall
            call getpt(pts, ip, x, rr)
            sel = x(3)/rr
            cel = dsqrt(dmax1(0.d0, 1.d0 - sel*sel))
            if (iopt .eq. 1) then
               if (x(1) .ge. 0.d0) then
                  tcf = dsqrt((rr-x(1))/(4.d0*(rr+x(1))))
               else
                  tcf = dsqrt((rr+x(1))/(4.d0*(rr-x(1))))
               end if
            else if (iopt .eq. 2) then
               if (rr + x(1) .lt. 1.d-2*rr) then
                  nskip = nskip + 1
                  goto 60
               end if
               tcf = dsqrt((rr-x(1))/(4.d0*(rr+x(1))))
            else if (iopt .eq. 3) then
               if (cel .lt. 1.d-2) then
                  nskip = nskip + 1
                  goto 60
               end if
               tcf = 0.5d0*dabs(sel)/cel
            else
               if (1.d0 + sel .lt. 1.d-3) then
                  nskip = nskip + 1
                  goto 60
               end if
               tcf = dsqrt((1.d0-sel)/(4.d0*(1.d0+sel)))
            end if
            call ksinv_jac(iopt, x, ajac, tau, sjn)
            errmax = dmax1(errmax, dabs(tau-tcf)/(1.d0+tcf))
            errsjn = dmax1(errsjn, dabs(sjn*sjn - 0.75d0 - tau*tau)
     &                             /(1.d0+tau*tau))
            sjnmax = dmax1(sjnmax, sjn)
 60         continue
         end do
         write(*,'(A,I2,A,I3,A,F10.4)') '   iopt', iopt,
     &      ': points skipped near the bad set', nskip,
     &      ', max sqrt(r)|du/dx|_F =', sjnmax
         call check(errmax .lt. 1.d-6, npass, nfail,
     &      'tau (finite differences) = closed form, iopt',
     &      iopt, errmax)
         call check(errsjn .lt. 1.d-6, npass, nfail,
     &      'r |du/dx|_F^2 = 3/4 + tau^2, iopt', iopt, errsjn)
         if (iopt .eq. 1) then
            call check(sjnmax .le. 1.d0 + 1.d-6, npass, nfail,
     &         'Table 2.2: sqrt(r)|du/dx|_F <= 1 everywhere', 1,
     &         sjnmax)
         end if
      end do

c     ---- 7. no KS-FIM result depends on the inverse: the KS FIM
c     from eq 2.73's u has the eigenvalues, rank and reduced
c     determinant of the one from car2ks's u
      errmax = 0.d0
      do ip = 1, npt, 24
         call getpt(pts, ip, x, rr)
         do k = 1, 4
            ang = dble(k)*1.1d0 + 0.07d0*dble(ip)
            stat_pos(1,k) = R_earth*dcos(ang)
            stat_pos(2,k) = R_earth*dsin(ang)*dcos(0.3d0*dble(k))
            stat_pos(3,k) = R_earth*dsin(ang)*dsin(0.3d0*dble(k))
            sigma(k) = 0.5d0 + 0.2d0*dble(k)
         end do
         w = 1.d0
         call ksinv(1, x, ua)
         call ksinv(3, x, ub)
         call fim_build_ks_analytical(ua, w, 4, stat_pos, sigma,
     &                                Fa, ierr)
         call fim_build_ks_analytical(ub, w, 4, stat_pos, sigma,
     &                                Fb, ierr)
         call fim_reduced_det_ks(Fa, deta, ranka, eiga, ierr)
         call fim_reduced_det_ks(Fb, detb, rankb, eigb, ierr)
         if (ranka .ne. rankb) errmax = 1.d0
         errmax = dmax1(errmax, dabs(deta-detb)/dabs(deta))
         do m = 1, 3
            errmax = dmax1(errmax, dabs(eiga(m)-eigb(m))/eiga(1))
         end do
      end do
      call check(errmax .lt. 1.d-10, npass, nfail,
     &   'KS FIM eigenvalues/rank/det same for eq 2.73 and car2ks',
     &   3, errmax)

c     ---- 8. velocity from eq 2.48 for eq 2.73's u: the bilinear
c     relation holds and xdot is recovered
      errb = 0.d0
      errv = 0.d0
      do ip = 1, npt, 7
         call getpt(pts, ip, x, rr)
         xdot(1) = 1.3d0 - 0.01d0*dble(ip)
         xdot(2) = -2.1d0 + 0.02d0*dble(ip)
         xdot(3) = 0.7d0
         do iopt = 3, 4
            call ksinv(iopt, x, u)
            up(1) = 0.5d0*(u(1)*xdot(1)+u(2)*xdot(2)+u(3)*xdot(3))
            up(2) = 0.5d0*(-u(2)*xdot(1)+u(1)*xdot(2)+u(4)*xdot(3))
            up(3) = 0.5d0*(-u(3)*xdot(1)-u(4)*xdot(2)+u(1)*xdot(3))
            up(4) = 0.5d0*(u(4)*xdot(1)-u(3)*xdot(2)+u(2)*xdot(3))
            bl = u(4)*up(1) - u(3)*up(2) + u(2)*up(3) - u(1)*up(4)
            vn = dsqrt(xdot(1)**2 + xdot(2)**2 + xdot(3)**2)
            errb = dmax1(errb, dabs(bl)/(rr*vn))
            xb(1) = 2.d0*(u(1)*up(1)-u(2)*up(2)-u(3)*up(3)
     &              +u(4)*up(4))/rr
            xb(2) = 2.d0*(u(2)*up(1)+u(1)*up(2)-u(4)*up(3)
     &              -u(3)*up(4))/rr
            xb(3) = 2.d0*(u(3)*up(1)+u(4)*up(2)+u(1)*up(3)
     &              +u(2)*up(4))/rr
            do m = 1, 3
               errv = dmax1(errv, dabs(xb(m)-xdot(m))/vn)
            end do
         end do
      end do
      call check(errb .lt. 1.d-14, npass, nfail,
     &   'bilinear relation B(u,u'') = 0 for iopt 3, 4', 3, errb)
      call check(errv .lt. 1.d-14, npass, nfail,
     &   'xdot = (2/r) L(u) u'' for iopt 3, 4', 3, errv)

c     ---- 9. propagation: the KS closed form (thesis eq 2.57/2.63)
c     started from car2ks's u and from eq 2.73's u gives the same
c     x(t) and xdot(t), and the two u(t) differ by the fibre turn
c     they started with
      a_kep(1) = 26600.d0
      a_kep(2) = 0.72d0
      a_kep(3) = 63.4d0
      a_kep(4) = 45.d0
      a_kep(5) = 270.d0
      a_kep(6) = 20.d0
      a_kep(7) = 0.d0
      call oe2car(a_kep, r0, v0, 1.d-12)
      w = dsqrt(0.25d0*amue/a_kep(1))
      call car2ks(r0, v0, u0a, s0a, w)
      call ksinv(3, r0, u0b)
      call ustar(u0b, v0, w, s0b)
      phi0 = fibre_angle(u0a, u0b)
      dt = 15000.d0
      call kepler_delta_E(r0, v0, dt, dE)
      call ksflow(u0a, s0a, dE, u1a, s1a)
      call ksflow(u0b, s0b, dE, u1b, s1b)
      call ks2car(u1a, s1a, x1a, xd1a, w)
      call ks2car(u1b, s1b, x1b, xd1b, w)
      call kepler_flow_cartesian(r0, v0, dt, r1, v1)
      call fibre_rot(phi0, u1a, urot)
      e1 = 0.d0
      e2 = 0.d0
      e3 = 0.d0
      rr = dsqrt(r1(1)**2 + r1(2)**2 + r1(3)**2)
      vn = dsqrt(v1(1)**2 + v1(2)**2 + v1(3)**2)
      do m = 1, 3
         e1 = dmax1(e1, dabs(x1a(m)-x1b(m))/rr,
     &              dabs(xd1a(m)-xd1b(m))/vn)
         e2 = dmax1(e2, dabs(x1b(m)-r1(m))/rr,
     &              dabs(xd1b(m)-v1(m))/vn)
      end do
      do m = 1, 4
         e3 = dmax1(e3, dabs(urot(m)-u1b(m))/dsqrt(rr))
      end do
      call check(e1 .lt. 1.d-12, npass, nfail,
     &   'same x(t), xdot(t) from either starting inverse', 3, e1)
      call check(e2 .lt. 1.d-8, npass, nfail,
     &   'KS closed form from eq 2.73 matches the Kepler flow', 3, e2)
      call check(e3 .lt. 1.d-12, npass, nfail,
     &   'u(t) from eq 2.73 = R(phi0) u(t) from car2ks', 3, e3)

c     ---- 10. the path-continuous inverse reproduces the KS flow:
c     along one revolution sampled finely in time, u from ksinv_cont
c     equals the propagated u, and after one revolution both are -u0
      nrevs = 1
      nsteps = 3600
      per = 2.d0*pi*dsqrt(a_kep(1)**3/amue)
      do m = 1, 4
         ucont(m) = u0a(m)
      end do
      errmax = 0.d0
      dEprev = 0.d0
      do k = 1, nsteps*nrevs
         dt = per*dble(k)/dble(nsteps)
         call kepler_flow_cartesian(r0, v0, dt, r1, v1)
         call ksinv_cont(r1, ucont, uc)
         do m = 1, 4
            ucont(m) = uc(m)
         end do
         call kepler_delta_E(r0, v0, dt, dE)
c        unwrap: a 2 pi slip in dE would turn u into -u
         dE = dE + 2.d0*pi*dnint((dEprev - dE)/(2.d0*pi))
         dEprev = dE
         call ksflow(u0a, s0a, dE, uks, s1a)
         rr = dsqrt(r1(1)**2 + r1(2)**2 + r1(3)**2)
         do m = 1, 4
            errmax = dmax1(errmax, dabs(ucont(m)-uks(m))/dsqrt(rr))
         end do
      end do
      call check(errmax .lt. 1.d-6, npass, nfail,
     &   'path-continuous inverse = KS-propagated u, one rev',
     &   5, errmax)
      e1 = 0.d0
      rr = dsqrt(r0(1)**2 + r0(2)**2 + r0(3)**2)
      do m = 1, 4
         e1 = dmax1(e1, dabs(ucont(m)+u0a(m))/dsqrt(rr))
      end do
      call check(e1 .lt. 1.d-6, npass, nfail,
     &   'after one revolution u = -u0', 5, e1)

c     ---- 11. (O5) the range gradient of the 2018-2020 notebooks,
c     g_k = sum_i (dR/du_i)/(dx_k/du_i) (FIM.nb: DRux = sum D[R,ui]
c     Duix with Duix = 1/(dx/dui)), changes with the inverse that gave
c     u (and is infinite when a component is 0, as Table 2.2 makes
c     one). The regular form sum_i (dR/du_i) L(k,i)/(2r) is dR/dx for
c     every inverse.
      call getpt(pts, 37, x, rr)
      xb(1) = R_Earth
      xb(2) = 0.d0
      xb(3) = 0.d0
      rng = dsqrt((x(1)-xb(1))**2 + (x(2)-xb(2))**2
     &            + (x(3)-xb(3))**2)
      ecor = 0.d0
      do iopt = 3, 4
         call ksinv(iopt, x, u)
         call grads(u, x, xb, rng, rr, ua, ub)
         do m = 1, 3
            ecor = dmax1(ecor, dabs(ub(m) - (x(m)-xb(m))/rng))
            if (iopt .eq. 3) uc(m) = ua(m)
         end do
      end do
      erec = 0.d0
      do m = 1, 3
         erec = dmax1(erec, dabs(ua(m) - uc(m)))
      end do
      call check(ecor .lt. 1.d-14, npass, nfail,
     &   'regular gradient = dR/dx for iopt 3 and 4', 3, ecor)
      call check(erec .gt. 1.d-1, npass, nfail,
     &   'reciprocal-table gradient differs, iopt 3 vs 4', 3, erec)

      write(*,'(A,I3,A,I3)') ' Total pass=', npass, ' fail=', nfail
      if (nfail .gt. 0) then
         write(*,*) 'TESTS FAILED'
         stop 1
      end if
      write(*,*) 'ALL TESTS PASSED'
      end

      subroutine setpt(pts, ip, dx, dy, dz, rr)
c     point ip = rr times the unit vector along (dx, dy, dz)
      implicit double precision (a-h, o-z)
      dimension pts(3,*)
      s = dsqrt(dx*dx + dy*dy + dz*dz)
      pts(1,ip) = rr*dx/s
      pts(2,ip) = rr*dy/s
      pts(3,ip) = rr*dz/s
      return
      end

      subroutine t2asin(x, u)
c     thesis eqs 2.71-2.72 exactly as printed (El = asin(z/r)), with
c     Ra = atan2(y, x)
      implicit double precision (a-h, o-z)
      dimension x(3), u(4)
      r = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
      ra = datan2(x(2), x(1))
      el = dasin(x(3)/r)
      sr = dsqrt(r)
      u(1) = sr*dcos(0.5d0*el)*dcos(0.5d0*ra)
      u(2) = sr*dcos(0.5d0*el)*dsin(0.5d0*ra)
      u(3) = sr*dsin(0.5d0*el)*dcos(0.5d0*ra)
      u(4) = sr*dsin(0.5d0*el)*dsin(0.5d0*ra)
      return
      end

      subroutine grads(u, x, xb, rng, rr, grec, gcor)
c     range gradient w.r.t. x through u: grec by the reciprocal table
c     of the 2018-2020 notebooks, gcor by the regular L^T/(2r) form.
c     dx_k/du_i = 2 L(k,i), L = KS matrix (thesis eq 2.36).
      implicit double precision (a-h, o-z)
      dimension u(4), x(3), xb(3), grec(3), gcor(3), el(3,4), dRdu(4)
      el(1,1) = u(1)
      el(1,2) = -u(2)
      el(1,3) = -u(3)
      el(1,4) = u(4)
      el(2,1) = u(2)
      el(2,2) = u(1)
      el(2,3) = -u(4)
      el(2,4) = -u(3)
      el(3,1) = u(3)
      el(3,2) = u(4)
      el(3,3) = u(1)
      el(3,4) = u(2)
      do i = 1, 4
         dRdu(i) = 0.d0
         do k = 1, 3
            dRdu(i) = dRdu(i) + (x(k)-xb(k))/rng*2.d0*el(k,i)
         end do
      end do
      do k = 1, 3
         grec(k) = 0.d0
         gcor(k) = 0.d0
         do i = 1, 4
            grec(k) = grec(k) + dRdu(i)/(2.d0*el(k,i))
            gcor(k) = gcor(k) + dRdu(i)*el(k,i)/(2.d0*rr)
         end do
      end do
      return
      end

      subroutine getpt(pts, ip, x, rr)
      implicit double precision (a-h, o-z)
      dimension pts(3,*), x(3)
      x(1) = pts(1,ip)
      x(2) = pts(2,ip)
      x(3) = pts(3,ip)
      rr = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
      return
      end

      subroutine ustar(u, xdot, w, us)
c     u* = du/dE = L(u)^T xdot/(4w) (thesis eq 2.62), as KSROP car2ks
      implicit double precision (a-h, o-z)
      dimension u(4), xdot(3), us(4)
      c = 0.25d0/w
      us(1) = (u(1)*xdot(1)+u(2)*xdot(2)+u(3)*xdot(3))*c
      us(2) = (-u(2)*xdot(1)+u(1)*xdot(2)+u(4)*xdot(3))*c
      us(3) = (-u(3)*xdot(1)-u(4)*xdot(2)+u(1)*xdot(3))*c
      us(4) = (u(4)*xdot(1)-u(3)*xdot(2)+u(2)*xdot(3))*c
      return
      end

      subroutine ksflow(u0, us0, dE, u1, us1)
c     unperturbed KS motion: u(E) = u0 cos(dE/2) + 2 us0 sin(dE/2)
c     (thesis eqs 2.57, 2.63), us = du/dE
      implicit double precision (a-h, o-z)
      dimension u0(4), us0(4), u1(4), us1(4)
      c = dcos(0.5d0*dE)
      s = dsin(0.5d0*dE)
      do m = 1, 4
         u1(m) = u0(m)*c + 2.d0*us0(m)*s
         us1(m) = -0.5d0*u0(m)*s + us0(m)*c
      end do
      return
      end

      subroutine check(ok, npass, nfail, label, iopt, val)
      implicit double precision (a-h, o-z)
      logical ok
      integer npass, nfail, iopt
      character*(*) label
      if (ok) then
         npass = npass + 1
         write(*,'(A,A,I2,A,E11.3)') ' [PASS] ', label, iopt,
     &      '  value=', val
      else
         nfail = nfail + 1
         write(*,'(A,A,I2,A,E11.3)') ' [FAIL] ', label, iopt,
     &      '  value=', val
      end if
      return
      end
