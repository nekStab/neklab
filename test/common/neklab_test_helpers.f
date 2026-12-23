c-----------------------------------------------------------------------
c     neklab_test_helpers.f -- reporting helpers shared by all tests
c
c     The .usr of every test case pulls it in with its first line
c
c           include 'neklab_test_helpers.f'
c
c     (each case folder holds a symlink to test/common/). Fixed-form
c     source, like the .usr itself.
c
c     check(name, ok)      NEKLAB_CHECK <name> [tol = x] PASSED|FAILED [info]
c                          (names of at most 45 characters)
c     report(key, value)   NEKLAB_RESULT <key> <value>, 17 significant digits
c                          (keys of at most 50 characters)
c     tests_completed()    the end marker the harness waits for
c
c     Besides the check/report helpers, it logs what a run used, so every
c     log (lightkrylov.log and the Nek logfile) records its own setup:
c        log_section('title'), log_setting(name, value)  -- one per setting
c
c     Helpers for analyses (2Dh tests and others):
c        taylor_orders(sys, X, dx, ...)  Taylor test in a fixed order of
c                          evaluation: F(X), J(X) dx, then F(X + eps dx).
c                          For systems whose Jacobian replays the trajectory
c                          of the last residual evaluation.
c        load_dvec(file, vec)            field file -> nek_dvector
c        zmode_amp_error(mode, fre, fim) |mode| - |reference| (pointwise
c                          modulus, phase-free) of a complex mode, in norm
c        report_eigs(pfx, lambda, res)   <pfx>_lambda_<i>_re/_im and
c                          <pfx>_mode_<i>_residual for every eigenvalue
c-----------------------------------------------------------------------
      module neklab_test_helpers
      use LightKrylov, only: dp
      use LightKrylov, only: abstract_vector_rdp, abstract_system_rdp
      use LightKrylov, only: abstract_linop_rdp, abstract_jacobian_linop_rdp
      use neklab
      implicit none
      private

      public :: check, report, check_linop, check_taylor
      public :: tests_completed, check_restart
      public :: log_section, log_setting
      public :: taylor_orders, load_dvec, zmode_amp_error, report_eigs

      interface log_setting
         module procedure log_setting_r, log_setting_i
         module procedure log_setting_l, log_setting_c
      end interface

      contains

c-----------------------------------------------------------------------
      subroutine check(name, ok, tol, info)
c     one PASSED/FAILED line; info is shown only when the check fails
      use stdlib_strings, only : padr
      character(len=*), intent(in) :: name
      logical, intent(in) :: ok
      real(dp), intent(in), optional :: tol
      character(len=*), intent(in), optional :: info
      ! internal
      character(len=*), parameter :: esc   = achar(27)
      character(len=*), parameter :: green = esc//'[32m'
      character(len=*), parameter :: red   = esc//'[31m'
      character(len=*), parameter :: reset = esc//'[0m'
      character(len=*), parameter :: pfx = 'NEKLAB_CHECK '
      character(len=*), parameter :: p   = green//'PASSED'//reset
      character(len=*), parameter :: f   = red//'FAILED'//reset
      character(len=512) :: msg
      character(len=45) :: ntr
      character(len=20) :: tstr
      ntr = padr(trim(name),45)
      call nek_log_message('')
      call nek_log_message('#####################################################', procedure='main')
      call nek_log_message('#     test '//trim(name), procedure='main')
      call nek_log_message('#####################################################', procedure='main')
      call nek_log_message('')
      tstr = ''
      if (present(tol)) then
         write(tstr, '(A6,ES10.2,4X)') 'tol = ', tol
      end if
      if (ok) then
         write(msg, '(A,A45,A20,A)')      pfx, ntr, tstr, p
      else if (present(info)) then
         write(msg, '(A,A45,A20,A,1X,A)') pfx, ntr, tstr, f, trim(info)
      else
         write(msg, '(A,A45,A20,A)')      pfx, ntr, tstr, f
      end if
      call nek_log_message(msg, procedure='main')
      call nek_log_message('')
      end subroutine check

c-----------------------------------------------------------------------
      subroutine report(key, value)
c     one value for measured_values.json, in full precision: the harness
c     compares it with the references to tolerances down to 1e-6 and below
      use stdlib_strings, only : padr
      character(len=*), intent(in) :: key
      real(dp), intent(in) :: value
      character(len=512) :: msg
      write(msg, '(A,A50,2X,ES24.16)') 'NEKLAB_RESULT ', padr(trim(key), 50), value
      call nek_log_message(msg, procedure='main')
      end subroutine report

c-----------------------------------------------------------------------
      subroutine check_linop(name, ok, maxerr, with_adjoint, tol, a_tol)
c     verify_linop_axioms result + the largest error of each axiom:
c       linearity (additivity, homogeneity, zero map) against tol,
c       adjoint consistency against a_tol (only if with_adjoint)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ok
      real(dp), intent(in) :: maxerr(4)
      logical, intent(in) :: with_adjoint
      real(dp), intent(in) :: tol
      real(dp), intent(in) :: a_tol
      logical :: chk
      character(len=128) :: msg
      call report(trim(name)//'.max_err_additivity ', maxerr(1))
      call report(trim(name)//'.max_err_homogeneity', maxerr(2))
      call report(trim(name)//'.max_err_zero_map   ', maxerr(3))
      write(msg, '(A,ES9.2,A,ES9.2)') 'max error ', maxval(maxerr(1:3)),' > lin_tol ', tol
      chk = all(maxerr(1:3) <= tol)
      call check(trim(name)//'.linearity', chk, tol=tol, info=msg)
      if (with_adjoint) then
         call report(trim(name)//'.max_err_adjoint', maxerr(4))
         write(msg, '(A,ES9.2,A,ES9.2)') 'error ', maxerr(4), ' > adj_tol ', a_tol
         chk = maxerr(4) <= a_tol
         call check(trim(name)//'.adjoint', chk, tol=a_tol, info=msg)
      end if
      call nek_log_message('')
      end subroutine check_linop

c-----------------------------------------------------------------------
      subroutine check_taylor(name, orders, min_order)
c     Taylor test: pass if at least half of the observed orders reach
c     min_order (the smallest steps may level off at the solver tolerance)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: orders(:)
      real(dp), intent(in) :: min_order
      character(len=128) :: key, msg
      integer :: k, ngood
      logical :: chk
      call nek_log_message('')
      do k = 1, size(orders)
         write(key, '(2A,I0)') trim(name), '.order_', k
         call report(key, orders(k))
      end do
      ngood = count(orders >= min_order)
      write(msg, '(I0,A,I0,A,F4.2)') ngood, ' of ', size(orders), ' orders >= ', min_order
      chk = (size(orders) > 0 .and. 2*ngood >= size(orders))
      call check(name, chk, info=msg)
      call nek_log_message('')
      end subroutine check_taylor

c-----------------------------------------------------------------------
      subroutine check_restart(name, A_half, A_full, x, tol, adjoint)
c     Restart storage: two runs over T/2 = one run over T, at the same dt.
c     A_half, A_full: the same operator (exptA or Jacobian) over T/2 and T
      character(len=*), intent(in) :: name
      class(abstract_linop_rdp), intent(inout) :: A_half, A_full
      type(nek_dvector), intent(in) :: x
      real(dp), intent(in) :: tol
      logical, intent(in), optional :: adjoint
      include 'SIZE'
      include 'INPUT'
      type(nek_dvector), allocatable :: x0, xm, y, y_ref
      real(dp) :: err_on, err_off
      integer :: k
      logical :: adj
      character(len=128) :: msg
      adj = .false.
      if (present(adjoint)) adj = adjoint
      allocate(x0, xm, y, y_ref)
      call x0%init(use_rst=.true.); call xm%init(use_rst=.true.)
      call y%init(); call y_ref%init()
c     a Jacobian returns a history only if its input has one. Any history
c     will do, since both runs start from it: take x itself
      call x0%axpby(1.0_dp, x, 0.0_dp)
      do k = 1, abs(int(param(27))) - 1
         call x0%save_rst(x, k)
      end do
      call propagate(A_half, x0, xm)
      call propagate(A_half, xm, y)              ! with the history of xm
      call propagate(A_full, x0, y_ref)
      call y%sub(y_ref)
      err_on = y%norm()/y_ref%norm()
      call xm%clear_rst_fields()
      call propagate(A_half, xm, y)              ! without
      call y%sub(y_ref)
      err_off = y%norm()/y_ref%norm()
      call report(trim(name)//'.restart_err_on', err_on)
      call report(trim(name)//'.restart_err_off', err_off)
      write(msg, '(2(A,ES9.2))') 'err_on ', err_on, ', err_off ', err_off
      call check(trim(name)//'.restart', err_on <= tol .and. err_off > tol, tol=tol, info=msg)
      call x0%free(); call xm%free(); call y%free(); call y_ref%free()
      contains
         subroutine propagate(A, u, v)
         class(abstract_linop_rdp), intent(inout) :: A
         type(nek_dvector), intent(in) :: u
         type(nek_dvector), intent(inout) :: v
         if (adj) then
            call A%rmatvec(u, v)
         else
            call A%matvec(u, v)
         end if
         select type (A)
         class is (abstract_jacobian_linop_rdp)
            call v%add(u)                        ! (P - I) u + u
         end select
         end subroutine propagate
      end subroutine check_restart

c-----------------------------------------------------------------------
      subroutine tests_completed()
c     end marker the harness waits for, then stop Nek
      call nek_log_message('############################', procedure='main')
      call nek_log_message('#     tests completed      #', procedure='main')
      call nek_log_message('############################', procedure='main')
      call nek_end()
      end subroutine tests_completed

c=======================================================================
c     HELPERS FOR ANALYSES
c=======================================================================

      subroutine taylor_orders(sys, X, dx, nsteps, eps0, stepratio, atol,
     &                         orders)
c     Taylor test of a system:  e(eps) = |F(X + eps dx) - F(X) - eps J(X) dx|
c     for eps = eps0, eps0*stepratio, ...; orders(k) = observed order between
c     steps k and k+1 (-> 2). F(X) and J(X) dx are evaluated first, so a
c     Jacobian that replays the trajectory of the last residual evaluation
c     (the 2Dh periodic orbit) sees the trajectory of X. On return
c     sys%jacobian%X = X, but the last residual evaluated is F(X + eps dx):
c     evaluate F(X) again before using the Jacobian.
      class(abstract_system_rdp), intent(inout) :: sys
      class(abstract_vector_rdp), intent(in) :: X, dx
      integer, intent(in) :: nsteps
      real(dp), intent(in) :: eps0, stepratio, atol
      real(dp), allocatable, intent(out) :: orders(:)
      ! internal
      class(abstract_vector_rdp), allocatable :: F0, Jdx, Xp, Fp
      real(dp), allocatable :: errs(:)
      real(dp) :: eps
      integer :: k
      character(len=128) :: msg
      allocate(F0, source=X); allocate(Jdx, source=X)
      allocate(Xp, source=X); allocate(Fp, source=X)
      allocate(errs(nsteps), orders(max(nsteps-1, 0)))
      call sys%response(X, F0, atol)
      if (allocated(sys%jacobian%X)) deallocate(sys%jacobian%X)
      allocate(sys%jacobian%X, source=X)
      call sys%jacobian%matvec(dx, Jdx)
      eps = eps0
      do k = 1, nsteps
         call Xp%axpby(1.0_dp, X, 0.0_dp)          ! Xp = X
         call Xp%axpby(eps, dx, 1.0_dp)            ! Xp = X + eps dx
         call sys%response(Xp, Fp, atol)
         call Fp%axpby(-1.0_dp, F0, 1.0_dp)        ! F(X + eps dx) - F(X)
         call Fp%axpby(-eps, Jdx, 1.0_dp)          !   - eps J dx
         errs(k) = Fp%norm()
         write(msg, '(A,I0,A,ES12.4,A,ES12.4)') 'taylor step ', k,
     &        ': eps = ', eps, '  error = ', errs(k)
         call nek_log_message(msg, procedure='taylor_orders')
         eps = eps*stepratio
      end do
      do k = 1, nsteps - 1
         orders(k) = log(errs(k)/max(errs(k+1), tiny(1.0_dp)))
     &             / log(1.0_dp/stepratio)
      end do
      end subroutine taylor_orders

c-----------------------------------------------------------------------
      subroutine load_dvec(fname, vec)
c     read a field file into vec (load_fld syntax: 'BF.fld' or 'BF.fld U P T')
      character(len=*), intent(in) :: fname
      type(nek_dvector), intent(inout) :: vec
      include 'SIZE'
      include 'TOTAL'
      call load_fld(fname)
      call nek2vec(vec, vx, vy, vz, pr, t)
      end subroutine load_dvec

c-----------------------------------------------------------------------
      real(dp) function zmode_amp_error(mode, fre, fim) result(err)
c     | |mode| - |ref| | in the norm of nek_dvector, where |.| is the
c     pointwise modulus sqrt(re**2 + im**2) of each component (velocity and
c     scalars; pressure left out). The modulus does not depend on the phase
c     of the mode; both are expected unit-norm (as eigs returns them).
c     ref = files fre (real part) and fim (imaginary part).
      type(nek_zvector), intent(in) :: mode
      character(len=*), intent(in) :: fre, fim
      ! internal
      type(nek_dvector), allocatable :: ar, ai, amp, amp_ref
      allocate(ar, ai, amp, amp_ref)
      call ar%init(); call ai%init(); call amp%init(); call amp_ref%init()
      call load_dvec(fre, ar)
      call load_dvec(fim, ai)
      call modulus(ar, ai, amp_ref)
      call modulus(mode%re, mode%im, amp)
      call amp%axpby(-1.0_dp, amp_ref, 1.0_dp)
      err = amp%norm()
      call ar%free(); call ai%free(); call amp%free(); call amp_ref%free()
      contains
         subroutine modulus(re, im, m)
         type(nek_dvector), intent(in) :: re, im
         type(nek_dvector), intent(inout) :: m
         m%vx = sqrt(re%vx**2 + im%vx**2)
         m%vy = sqrt(re%vy**2 + im%vy**2)
         m%vz = sqrt(re%vz**2 + im%vz**2)
         m%theta = sqrt(re%theta**2 + im%theta**2)
         m%pr = 0.0_dp
         end subroutine modulus
      end function zmode_amp_error

c-----------------------------------------------------------------------
      subroutine report_eigs(pfx, lambda, res)
c     one report per eigenvalue (real and imaginary part) and residual
      character(len=*), intent(in) :: pfx
      complex(dp), intent(in) :: lambda(:)
      real(dp), intent(in) :: res(:)
      character(len=128) :: key
      integer :: i
      do i = 1, size(lambda)
         write(key, '(2A,I0,A)') pfx, '_lambda_', i, '_re'
         call report(key, real(lambda(i), dp))
         write(key, '(2A,I0,A)') pfx, '_lambda_', i, '_im'
         call report(key, aimag(lambda(i)))
         write(key, '(2A,I0,A)') pfx, '_mode_', i, '_residual'
         call report(key, res(i))
      end do
      end subroutine report_eigs

c=======================================================================
c     LOGGING OF THE SETUP
c=======================================================================

      subroutine log_section(title)
      character(len=*), intent(in) :: title
      call nek_log_message('')
      call nek_log_message('---- '//trim(title)//' ----', procedure='setup')
      end subroutine log_section

      subroutine log_setting_r(name, value)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: value
      character(len=256) :: msg
      write(msg, '(2X,A,T30,"= ",ES14.6)') name, value
      call nek_log_message(msg, procedure='setup')
      end subroutine log_setting_r

      subroutine log_setting_i(name, value)
      character(len=*), intent(in) :: name
      integer, intent(in) :: value
      character(len=256) :: msg
      write(msg, '(2X,A,T30,"= ",I14)') name, value
      call nek_log_message(msg, procedure='setup')
      end subroutine log_setting_i

      subroutine log_setting_l(name, value)
      character(len=*), intent(in) :: name
      logical, intent(in) :: value
      character(len=256) :: msg
      write(msg, '(2X,A,T30,"= ",L14)') name, value
      call nek_log_message(msg, procedure='setup')
      end subroutine log_setting_l

      subroutine log_setting_c(name, value)
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: value
      character(len=256) :: msg
      write(msg, '(2X,A,T30,"= ",A14)') name, "'"//trim(value)//"'"
      call nek_log_message(msg, procedure='setup')
      end subroutine log_setting_c

      end module neklab_test_helpers
