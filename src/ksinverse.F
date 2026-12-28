c     ksinverse.F -- issue #7, Phase B: the inverse KS maps compared in
c     thesis section 2.3.4, position only (u from x).
c
c       iopt = 1  Table 2.2 as printed: u4 = 0 if x >= 0, u3 = 0 if
c                 x < 0 (the position part of KSROP's car2ks)
c       iopt = 2  the x >= 0 branch of Table 2.2 used everywhere
c       iopt = 3  thesis eq 2.73 (T2 o T1), Ra = atan2(y, x) in
c                 (-pi, pi], El = atan2(z, rho) (= asin(z/r), see
c                 ksinv_at)
c       iopt = 4  eq 2.71 turned along the fibre by -Ra/2 (no Ra cut)
c
c     plus the fibre rotation, the fibre angle between two points, a
c     path-continuous inverse, and a finite-difference Jacobian. The
c     exact algebra (closed forms of tau for each iopt) is in
c     notebooks/inverse_ks_2_3_4.nb.

      subroutine ksinv(iopt, x, u)
c     u = inverse number iopt of x
      implicit double precision (a-h,o-z)
      dimension x(3), u(4)
      call ksinv_at(iopt, x, x, u)
      return
      end

      subroutine ksinv_at(iopt, x, xref, u)
c     As ksinv, but the branch (iopt 1) or the branch of Ra (iopt 3,
c     4) is the one that holds at xref. With xref = x this is ksinv;
c     with xref a nearby point it evaluates the inverse smoothly
c     across a jump, for finite differences and for detecting jumps.
      implicit double precision (a-h,o-z)
      dimension x(3), xref(3), u(4)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      r = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
      if (iopt .le. 2) then
         if (iopt .eq. 2 .or. xref(1) .ge. 0.d0) then
            rpx = r + x(1)
            u(1) = dsqrt(0.5d0*rpx)
            u(2) = x(2)*u(1)/rpx
            u(3) = x(3)*u(1)/rpx
            u(4) = 0.d0
         else
            rmx = r - x(1)
            u(2) = dsqrt(0.5d0*rmx)
            u(1) = x(2)*u(2)/rmx
            u(4) = x(3)*u(2)/rmx
            u(3) = 0.d0
         end if
      else
         ra = datan2(x(2), x(1))
         ra0 = datan2(xref(2), xref(1))
         if (ra - ra0 .gt. pi) ra = ra - 2.d0*pi
         if (ra - ra0 .lt. -pi) ra = ra + 2.d0*pi
c        El = atan2(z, rho), the same angle as eq 2.72's asin(z/r)
c        but without its loss of digits near the poles (an error of
c        about 1e-16/theta at an angle theta from the pole)
         el = datan2(x(3), dsqrt(x(1)**2 + x(2)**2))
         sr = dsqrt(r)
         ce = dcos(0.5d0*el)
         se = dsin(0.5d0*el)
         ca = dcos(0.5d0*ra)
         sa = dsin(0.5d0*ra)
         u(1) = sr*ce*ca
         u(2) = sr*ce*sa
         u(3) = sr*se*ca
         u(4) = sr*se*sa
         if (iopt .eq. 4) call fibre_rot(-0.5d0*ra, u, u)
      end if
      return
      end

      subroutine fibre_rot(phi, u, w)
c     w = cos(phi) u + sin(phi) Ju, Ju = (-u4, u3, -u2, u1): the
c     rotation by phi along the fibre of u. w may be the same array
c     as u.
      implicit double precision (a-h,o-z)
      dimension u(4), w(4), t(4)
      c = dcos(phi)
      s = dsin(phi)
      t(1) = c*u(1) - s*u(4)
      t(2) = c*u(2) + s*u(3)
      t(3) = c*u(3) - s*u(2)
      t(4) = c*u(4) + s*u(1)
      do k = 1, 4
         w(k) = t(k)
      end do
      return
      end

      double precision function fibre_angle(ua, ub)
c     atan2(Jua.ub, ua.ub). If ub = R(phi) ua (one fibre) this is phi;
c     for two nearby points it is the part of the step ua -> ub that
c     runs along the fibre. Also the rotation of ua that brings it
c     closest to ub.
      implicit double precision (a-h,o-z)
      dimension ua(4), ub(4)
      dot = ua(1)*ub(1) + ua(2)*ub(2) + ua(3)*ub(3) + ua(4)*ub(4)
      dotj = -ua(4)*ub(1) + ua(3)*ub(2) - ua(2)*ub(3) + ua(1)*ub(4)
      fibre_angle = datan2(dotj, dot)
      return
      end

      subroutine ksinv_cont(x, uprev, u)
c     Path-continuous inverse: the point of the fibre of x closest to
c     uprev (any preimage, turned by its fibre angle to uprev). Along
c     a finely sampled path this gives u without jumps; it is the
c     discrete form of the bilinear relation B(u, u') = 0.
      implicit double precision (a-h,o-z)
      dimension x(3), uprev(4), u(4)
      double precision fibre_angle
      call ksinv(1, x, u)
      phi = fibre_angle(u, uprev)
      call fibre_rot(phi, u, u)
      return
      end

      subroutine ksinv_jac(iopt, x, ajac, tau, sjn)
c     ajac(4,3) = du/dx of inverse iopt by central differences (step
c     1e-6 r), evaluated on the branch that holds at x. Returns
c     tau = |ajac^T Ju| (= r |v| of notebooks/inverse_ks_2_3_4.nb,
c     section 3) and sjn = sqrt(r) |ajac|_F (= sqrt(3/4 + tau^2)).
      implicit double precision (a-h,o-z)
      dimension x(3), ajac(4,3), u(4), up(4), um(4), xp(3), xm(3)
      dimension vj(3)

      r = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
      h = 1.d-6*r
      call ksinv_at(iopt, x, x, u)
      do k = 1, 3
         do m = 1, 3
            xp(m) = x(m)
            xm(m) = x(m)
         end do
         xp(k) = x(k) + h
         xm(k) = x(k) - h
         call ksinv_at(iopt, xp, x, up)
         call ksinv_at(iopt, xm, x, um)
         do m = 1, 4
            ajac(m,k) = (up(m) - um(m))/(2.d0*h)
         end do
      end do

      fsum = 0.d0
      do k = 1, 3
         vj(k) = -u(4)*ajac(1,k) + u(3)*ajac(2,k) - u(2)*ajac(3,k)
     &           + u(1)*ajac(4,k)
         do m = 1, 4
            fsum = fsum + ajac(m,k)**2
         end do
      end do
      tau = dsqrt(vj(1)**2 + vj(2)**2 + vj(3)**2)
      sjn = dsqrt(r*fsum)
      return
      end
