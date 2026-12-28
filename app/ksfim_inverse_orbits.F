      program ksfim_inverse_orbits
c     Issue #7, Phase B2: the inverse KS maps of src/ksinverse.F along
c     real orbits. For each orbit, one revolution sampled at 3600
c     points equally spaced in mean anomaly; for each inverse:
c       jumps      branch or Ra-cut switches per revolution (u from
c                  ksinv against u on the previous point's branch)
c       jump_deg   largest fibre angle of a jump (180 = u -> -u)
c       step_deg   largest fibre turn between neighbouring samples
c                  outside the jumps (fast turning near a bad set)
c       sjn_max    largest sqrt(r)|du/dx|_F (finite differences);
c                  0.866 is the least possible, Table 2.2 is <= 1
c       el_deg     declination where sjn_max occurs
c     and for the path-continuous inverse (ksinv_cont, iopt 5 in the
c     table): jumps (none by construction), step_deg, and
c     |u_N + u_0|/sqrt(r) after one revolution (KS returns -u0).
c     Writes output/ksfim_inverse_orbits.csv.
      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth
      common /loopctl/ iorb, iopt, k, m

      parameter (norb = 9, nstep = 3600)
      double precision el6(5,norb), a_kep(7), x(3), xd(3), xprev(3)
      double precision u(4), uprev(4), ufz(4), ajac(4,3)
      double precision u0(4), ucont(4), uc(4)
      double precision fibre_angle
      character*24 oname(norb)
      integer njump

      call init_constants()

c     a [km], e, i, RAAN, argument of perigee [deg]
      data oname /'LEO i=51.6', 'SSO i=98.2', 'Polar, plane x-z',
     &            'GEO i=0.05', 'Molniya i=63.4', 'HEO 35497',
     &            'HEO 37151', 'HEO 39615', 'HEO 42928'/
      el6(1,1) = 6798.d0
      el6(2,1) = 0.0005d0
      el6(3,1) = 51.6d0
      el6(4,1) = 30.d0
      el6(5,1) = 0.d0
      el6(1,2) = 7078.d0
      el6(2,2) = 0.001d0
      el6(3,2) = 98.2d0
      el6(4,2) = 45.d0
      el6(5,2) = 90.d0
      el6(1,3) = 7078.d0
      el6(2,3) = 0.001d0
      el6(3,3) = 90.d0
      el6(4,3) = 0.d0
      el6(5,3) = 0.d0
      el6(1,4) = 42164.17d0
      el6(2,4) = 1.d-4
      el6(3,4) = 0.05d0
      el6(4,4) = 30.d0
      el6(5,4) = 10.d0
      el6(1,5) = 26600.d0
      el6(2,5) = 0.72d0
      el6(3,5) = 63.4d0
      el6(4,5) = 45.d0
      el6(5,5) = 270.d0
c     the four HEO case-study objects (app/ksfim_case_study.F)
      call heo(el6, 6, 243.13d0, 0.6049d0, 5.7825d0, 346.1476d0,
     &         154.0352d0)
      call heo(el6, 7, 145.09d0, 0.4099d0, 24.8672d0, 204.061d0,
     &         163.8209d0)
      call heo(el6, 8, 143.5d0, 0.3367d0, 48.4571d0, 118.9947d0,
     &         333.8816d0)
      call heo(el6, 9, 156.33d0, 0.3095d0, 19.1455d0, 315.4336d0,
     &         125.4322d0)

      open(21, file='output/ksfim_inverse_orbits.csv',
     &     status='replace')
      write(21,'(A)') 'orbit,iopt,jumps_per_rev,jump_deg,step_deg,'//
     &   'sjn_max,el_deg_at_max,return_minus_u0'
      write(*,'(A)') ' Issue #7 B2: inverse KS maps along one '//
     &   'revolution (3600 samples)'
      write(*,'(A)') ' iopt 1 Table 2.2, 2 one branch, 3 eq 2.73, '//
     &   '4 eq 2.71 turned by -Ra/2, 5 path-continuous'
      write(*,'(A)') ' orbit                    iopt jumps jump_deg '//
     &   'step_deg    sjn_max  el_deg'

      do iorb = 1, norb
         do k = 1, 5
            a_kep(k) = el6(k,iorb)
         end do
         a_kep(7) = 0.d0

         do iopt = 1, 4
            njump = 0
            ajmp = 0.d0
            astep = 0.d0
            sjnmax = 0.d0
            elmax = 0.d0
            do k = 0, nstep
               a_kep(6) = 360.d0*dble(k)/dble(nstep)
               call oe2car(a_kep, x, xd, 1.d-12)
               call ksinv(iopt, x, u)
               if (k .gt. 0) then
                  call ksinv_at(iopt, x, xprev, ufz)
                  rr = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
                  gap = 0.d0
                  do m = 1, 4
                     gap = gap + (u(m) - ufz(m))**2
                  end do
                  if (dsqrt(gap/rr) .gt. 1.d-6) then
                     njump = njump + 1
                     ajmp = dmax1(ajmp,
     &                      dabs(fibre_angle(ufz, u))*r2d)
                  else
                     astep = dmax1(astep,
     &                       dabs(fibre_angle(uprev, u))*r2d)
                  end if
               end if
               if (k .lt. nstep) then
                  call ksinv_jac(iopt, x, ajac, tau, sjn)
                  if (sjn .gt. sjnmax) then
                     sjnmax = sjn
                     rr = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
                     elmax = dasin(x(3)/rr)*r2d
                  end if
               end if
               do m = 1, 4
                  uprev(m) = u(m)
               end do
               do m = 1, 3
                  xprev(m) = x(m)
               end do
            end do
            call report(oname(iorb), iopt, njump, ajmp, astep,
     &                  sjnmax, elmax, -1.d0)
         end do

c        path-continuous inverse, started from Table 2.2's u
         astep = 0.d0
         do k = 0, nstep
            a_kep(6) = 360.d0*dble(k)/dble(nstep)
            call oe2car(a_kep, x, xd, 1.d-12)
            if (k .eq. 0) then
               call ksinv(1, x, ucont)
               do m = 1, 4
                  u0(m) = ucont(m)
               end do
            else
               call ksinv_cont(x, ucont, uc)
               astep = dmax1(astep, dabs(fibre_angle(ucont, uc))*r2d)
               do m = 1, 4
                  ucont(m) = uc(m)
               end do
            end if
         end do
         rr = dsqrt(x(1)**2 + x(2)**2 + x(3)**2)
         ret = 0.d0
         do m = 1, 4
            ret = ret + (ucont(m) + u0(m))**2
         end do
         ret = dsqrt(ret/rr)
         call report(oname(iorb), 5, 0, 0.d0, astep, 0.d0, 0.d0, ret)
      end do
      close(21)
      write(*,'(A)') ' wrote output/ksfim_inverse_orbits.csv'
      end

      subroutine heo(el6, j, hp, e, ai, raan, aop)
c     orbit j from perigee altitude, as app/ksfim_case_study.F does
      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth
      dimension el6(5,*)
      el6(1,j) = (R_Earth + hp)/(1.d0 - e)
      el6(2,j) = e
      el6(3,j) = ai
      el6(4,j) = raan
      el6(5,j) = aop
      return
      end

      subroutine report(name, iopt, njump, ajmp, astep, sjnmax,
     &                  elmax, ret)
      implicit double precision (a-h, o-z)
      character*(*) name
      integer iopt, njump
      if (iopt .le. 4) then
         write(*,'(1X,A24,I5,I6,F9.2,F9.3,F11.3,F8.2)') name, iopt,
     &      njump, ajmp, astep, sjnmax, elmax
         write(21,'(A,A,I1,A,I0,4(A,ES12.5),A)') trim(name), ',',
     &      iopt, ',', njump, ',', ajmp, ',', astep, ',', sjnmax, ',',
     &      elmax, ','
      else
         write(*,'(1X,A24,I5,I6,A9,F9.3,A,ES9.2)') name, iopt, 0,
     &      '      -', astep, '   |u_N + u_0|/sqrt(r) =', ret
         write(21,'(A,A,I1,A,I0,A,ES12.5,A,ES12.5)') trim(name), ',',
     &      iopt, ',', 0, ',,', astep, ',,,', ret
      end if
      return
      end
