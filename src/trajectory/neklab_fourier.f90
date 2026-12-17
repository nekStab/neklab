      module neklab_fourier
      !! Fourier storage of a recorded trajectory: a truncated series instead of
      !! the states, on any time grid (fixed or variable dt).
      !!
      !!    u(t) = v(t) + (t/T) r + q(t) d,     r = u(T) - u(0),  d = u'(T) - u'(0)
      !!    q(t) = t (t - T) / (2 T)
      !!    v(t) = a_0 + sum_{k=1}^{nk} ( a_k cos(k w t) + b_k sin(k w t) ),  w = 2 pi / T
      !!
      !! COEFFICIENTS. a_0 = (1/T) int u, a_k = (2/T) int u cos(kwt), b_k likewise,
      !! accumulated during the run. On each interval [t_j, t_j+1] u is the cubic
      !! through 4 neighbouring samples (one-sided at both ends), integrated
      !! against cos/sin with 8-point Gauss-Legendre: exact for the cubic up to
      !! the oscillation of the harmonic, and O(h^4) for u on any grid. The
      !! weights are collected per sample, so each sample is added once per
      !! harmonic (2 (kmax+1) axpys per step), when no interval needs it any
      !! more: a window of 5 samples is enough.
      !!
      !! END JUMPS. Off the orbit u(T) /= u(0) and u'(T) /= u'(0); with a jump the
      !! harmonics of v would decay like 1/k or 1/k^2. The coefficients of t/T and
      !! q(t) are accumulated with the same weights and subtracted, so v is the
      !! quadrature of a C1-periodic function. u'(0) and u'(T) come from one-sided
      !! quartic (5-point) differences on the recorded grid: O(h^4), like the
      !! quadrature. (With 4 points the slope error dominated, O(h^3).)
      !!
      !! TRUNCATION. nk is the smallest number of harmonics whose relative energy
      !! error on the fluctuating part, sum_{k>nk} E_k / sum_{k>0} E_k, is below
      !! tol (E_k mass-weighted), and at most N/2. A warning is given if the
      !! harmonic kmax still carries more than tol.
      !!
      !! QUADRATURE ERROR. The scalar s(t) = <u(t) - u(0), u(t) - u(0)> is kept for
      !! every step; its coefficients with the cubic and with a quadratic rule
      !! differ by about the error of the quadratic rule, an upper estimate of
      !! the error of the coefficients (reported as quad_err).
      !!
      !! MEMORY: 2 (kmax+1) states for the coefficients, plus 11 states while
      !! sampling. init stops if that exceeds the memory budget.
         use stdlib_optval, only: optval
         use LightKrylov, only: dp
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error,
     &                               set_fldindex
         use neklab_trajectory
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_fourier'

         integer, parameter, public :: bf_fourier_kmax_default = 32
         real(dp), parameter, public :: bf_fourier_tol_default = 1.0e-8_dp

         real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)
         integer, parameter :: nwin = 5
      !! Samples kept while sampling: i-4 .. i.
         integer, parameter :: nstart = 5
      !! First samples kept for u'(0).
         integer, parameter :: nextra = nwin + nstart + 1
      !! States besides the coefficients: window, first samples, scratch.
         real(dp), parameter :: ppw_min = 8.0_dp
      !! Warn below this many steps per period of the highest kept harmonic.
         integer, parameter :: ngl = 8
         real(dp), parameter :: glx(ngl) = [ -0.9602898564975363_dp, -0.7966664774136267_dp,
     &               -0.5255324099163290_dp, -0.1834346424956498_dp,  0.1834346424956498_dp,
     &                0.5255324099163290_dp,  0.7966664774136267_dp,  0.9602898564975363_dp ]
         real(dp), parameter :: glw(ngl) = [  0.1012285362903763_dp,  0.2223810344533745_dp,
     &                0.3137066458778873_dp,  0.3626837833783620_dp,  0.3626837833783620_dp,
     &                0.3137066458778873_dp,  0.2223810344533745_dp,  0.1012285362903763_dp ]

         type, extends(nek_trajectory), public :: nek_fourier_trajectory
            integer :: kmax = 0
      !! Harmonics accumulated.
            integer :: nk = -1
      !! Harmonics kept (-1: no series).
            real(dp) :: tol = bf_fourier_tol_default
            real(dp) :: err_est = 0.0_dp
      !! Relative energy of the truncated harmonics (fluctuating part).
            real(dp) :: quad_err = 0.0_dp
      !! Estimated relative quadrature error of the coefficients.
            real(dp) :: ppw = 0.0_dp
      !! Steps per period of harmonic nk at the largest dt.
            real(dp) :: omega = 0.0_dp
            logical :: verbose = .false.
            real(dp), allocatable :: a(:, :), b(:, :)
      !! (nloc, 0:kmax), then (nloc, 0:nk).
            real(dp), allocatable :: drift(:), slope(:)
            real(dp), allocatable :: energy(:)
      ! sampling
            real(dp), allocatable :: win(:, :)
      !! (nloc, 0:nwin-1): sample i in slot mod(i, nwin).
            real(dp), allocatable :: wc(:, :), ws(:, :)
      !! (0:kmax, 0:nwin-1): quadrature weights collected per sample.
            real(dp), allocatable :: ustart(:, :)
      !! (nloc, 0:nstart-1): first samples.
            real(dp), allocatable :: scr(:)
            real(dp), allocatable :: ra(:), rb(:), qa(:), qb(:)
            real(dp), allocatable :: probe(:)
      !! s(t_i) = <u_i - u_0, u_i - u_0>, i = 0 .. N.
            integer :: nlast = -1
      !! Index of the last sample (0-based).
         contains
            procedure, pass(self), public :: init => fourier_init
            procedure, pass(self), public :: rec_init => fourier_rec_init
            procedure, pass(self), public :: rec_sample => fourier_rec_sample
            procedure, pass(self), public :: rec_close => fourier_rec_close
            procedure, pass(self), public :: state_at => fourier_state_at
            procedure, pass(self), public :: release => fourier_release
            procedure, pass(self), public :: outpost => fourier_outpost
            procedure, pass(self), public :: reconstruct => fourier_reconstruct
         end type nek_fourier_trajectory

         public :: interval_weights, series_coefficients

      contains

      !====================================================================
      !     CONFIGURATION
      !====================================================================

         subroutine fourier_init(self, kmax, tol, scalars, mem_budget_mb, verbose)
      !! Call once the mesh is set up.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, optional, intent(in) :: kmax
      !! Harmonics accumulated, default bf_fourier_kmax_default.
            real(dp), optional, intent(in) :: tol
      !! Relative truncation error (energy), default bf_fourier_tol_default.
            integer, dimension(:), optional, intent(in) :: scalars
      !! Scalar fields recorded with the velocity, e.g. [1] for temperature.
            real(dp), optional, intent(in) :: mem_budget_mb
            logical, optional, intent(in) :: verbose
      !! Log the energy of every harmonic.
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_init'
            character(len=256) :: msg
            integer :: need

            call self%init_base('fourier', scalars, mem_budget_mb)
            self%kmax = optval(kmax, bf_fourier_kmax_default)
            self%tol = optval(tol, bf_fourier_tol_default)
            self%verbose = optval(verbose, .false.)
            if (self%kmax < 0) call nek_stop_error('kmax must be >= 0.', this_module, this_procedure)
            if (self%tol <= 0.0_dp) call nek_stop_error('tol must be positive.', this_module, this_procedure)

            need = 2*(self%kmax + 1) + nextra
            write (msg, '(A,I0,A,ES9.2,A,I0,A)') '   kmax = ', self%kmax, ', tol = ', self%tol,
     &         ': ', need, ' states while sampling.'
            call nek_log_message(msg, this_module, this_procedure)
            if (need > self%budget_states()) then
               write (msg, '(A,I0,A,I0,A,I0,A)') 'kmax = ', self%kmax, ' needs ', need,
     &            ' states, the memory budget holds ', self%budget_states(), '.'
               call nek_log_message(msg, this_module, this_procedure)
               call nek_stop_error('The Fourier storage does not fit the memory budget: lower '//
     &            'fourier_kmax or raise the memory budget.', this_module, this_procedure)
            end if
         end subroutine fourier_init

      !====================================================================
      !     RECORDING
      !====================================================================

         subroutine fourier_rec_init(self, nsteps_est)
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: nsteps_est
            integer :: nloc, km
            nloc = self%fields%nloc
            km = self%kmax
            if (nloc < 1) call nek_stop_error('Fourier storage used before its init.',
     &         this_module, 'fourier_rec_init')
            call free_series(self)
            allocate (self%a(nloc, 0:km), self%b(nloc, 0:km))
            allocate (self%win(nloc, 0:nwin - 1), self%ustart(nloc, 0:nstart - 1), self%scr(nloc))
            allocate (self%wc(0:km, 0:nwin - 1), self%ws(0:km, 0:nwin - 1))
            allocate (self%ra(0:km), self%rb(0:km), self%qa(0:km), self%qb(0:km))
            allocate (self%probe(0:max(64, nsteps_est + 1)))
            self%a = 0.0_dp; self%b = 0.0_dp
            self%wc = 0.0_dp; self%ws = 0.0_dp
            self%ra = 0.0_dp; self%rb = 0.0_dp; self%qa = 0.0_dp; self%qb = 0.0_dp
            self%nlast = -1
            self%nk = -1
            self%omega = twopi/self%period
         end subroutine fourier_rec_init

         subroutine fourier_rec_sample(self, k, tk, state)
      !! Sample i = k-1 at t_i: process the interval that now has its stencil,
      !! retire the sample no interval needs any more.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(in) :: state
      ! internal
            real(dp), allocatable :: tmp(:)
            integer :: i, slot, nloc
            nloc = self%fields%nloc
            i = k - 1
            if (i /= self%nlast + 1) call nek_stop_error('Samples out of order.',
     &         this_module, 'fourier_rec_sample')
            slot = mod(i, nwin)
            self%win(:, slot) = state(1:nloc)
            self%wc(:, slot) = 0.0_dp
            self%ws(:, slot) = 0.0_dp
            self%nlast = i
            if (i < nstart) self%ustart(:, i) = state(1:nloc)
      ! scalar probe for the quadrature error
            if (i > ubound(self%probe, 1)) then
               allocate (tmp(0:2*ubound(self%probe, 1)))
               tmp(0:ubound(self%probe, 1)) = self%probe
               call move_alloc(tmp, self%probe)
            end if
            self%scr = state(1:nloc) - self%ustart(:, 0)
            self%probe(i) = self%fields%energy(self%scr)
      ! intervals: j = 0, 1 on stencil 0..3 when sample 3 arrives; then j = i-2
      ! on stencil i-3..i. Sample i-4 is then no longer needed.
            if (i == 3) then
               call add_interval(self, 0, 0)
               call add_interval(self, 1, 0)
            else if (i >= 4) then
               call add_interval(self, i - 2, i - 3)
               call retire(self, i - 4)
            end if
         end subroutine fourier_rec_sample

         subroutine fourier_rec_close(self)
      !! Last interval, last samples, normalisation, end jumps, truncation.
            class(nek_fourier_trajectory), intent(inout) :: self
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_rec_close'
            character(len=256) :: msg
            real(dp), allocatable :: tmp(:, :)
            real(dp), dimension(nstart) :: tn, dw0, dwn
            real(dp) :: tt, fac, efluc, tail, e0, dtmax
            integer :: nn, i, k, kcap, l

            nn = self%nlast
            if (nn < nstart - 1) call nek_stop_error('The Fourier storage needs at least 4 steps.',
     &         this_module, this_procedure)
            tt = self%period

      ! ---- last interval (stencil N-3..N) and the samples still in the window
            call add_interval(self, nn - 1, nn - 3)
            do i = max(0, nn - 3), nn
               call retire(self, i)
            end do

      ! ---- normalise: a_0 = mean, a_k, b_k = (2/T) integral
            do k = 0, self%kmax
               fac = merge(1.0_dp, 2.0_dp, k == 0)/tt
               self%a(:, k) = fac*self%a(:, k)
               self%b(:, k) = fac*self%b(:, k)
               self%ra(k) = fac*self%ra(k); self%rb(k) = fac*self%rb(k)
               self%qa(k) = fac*self%qa(k); self%qb(k) = fac*self%qb(k)
            end do
            self%b(:, 0) = 0.0_dp; self%rb(0) = 0.0_dp; self%qb(0) = 0.0_dp

      ! ---- end jumps: r = u(T) - u(0), d = u'(T) - u'(0), one-sided quartic on
      !      samples 0..4 and N-4..N (the window still holds the latter)
            allocate (self%drift(self%fields%nloc), self%slope(self%fields%nloc))
            self%drift = self%win(:, mod(nn, nwin)) - self%ustart(:, 0)
            do l = 1, nstart
               tn(l) = self%grid%get_t(l - 1)
            end do
            call lagrange_derivative_weights(tn, tn(1), dw0)
            do l = 1, nstart
               tn(l) = self%grid%get_t(nn - nstart + l)
            end do
            call lagrange_derivative_weights(tn, tn(nstart), dwn)
            self%slope = 0.0_dp
            do l = 1, nstart
               self%slope = self%slope + dwn(l)*self%win(:, mod(nn - nstart + l, nwin))
     &                                 - dw0(l)*self%ustart(:, l - 1)
            end do

      ! ---- coefficients of v = u - (t/T) r - q d
            do k = 0, self%kmax
               self%a(:, k) = self%a(:, k) - self%ra(k)*self%drift - self%qa(k)*self%slope
               self%b(:, k) = self%b(:, k) - self%rb(k)*self%drift - self%qb(k)*self%slope
            end do

      ! ---- energy per harmonic and truncation
            allocate (self%energy(0:self%kmax))
            do k = 0, self%kmax
               self%energy(k) = self%fields%energy(self%a(:, k))
               if (k > 0) self%energy(k) = 0.5_dp*(self%energy(k) + self%fields%energy(self%b(:, k)))
            end do
            kcap = min(self%kmax, nn/2)
            efluc = sum(self%energy(1:self%kmax))
            if (efluc <= epsilon(1.0_dp)*max(self%energy(0), tiny(1.0_dp))) then
               self%nk = 0
               self%err_est = 0.0_dp
            else
               self%nk = kcap
               do k = 0, kcap
                  tail = sum(self%energy(k + 1:self%kmax))
                  if (tail/efluc <= self%tol) then
                     self%nk = k
                     exit
                  end if
               end do
               self%err_est = sum(self%energy(self%nk + 1:self%kmax))/efluc
               if (self%nk == self%kmax .and. self%kmax > 0) self%err_est = self%energy(self%kmax)/efluc
               if (self%kmax > 0) then
                  if (self%energy(self%kmax)/efluc > self%tol) then
                     write (msg, '(A,I0,A,ES10.3,A)') 'Harmonic kmax = ', self%kmax, ' still carries ',
     &                  self%energy(self%kmax)/efluc, ' of the fluctuation (> tol): raise fourier_kmax.'
                     call nek_log_warning(msg, this_module, this_procedure)
                  end if
               end if
               if (kcap < self%kmax .and. self%nk == kcap) then
                  write (msg, '(A,I0,A,I0,A)') 'Only ', nn, ' steps: at most ', kcap,
     &               ' harmonics are resolved.'
                  call nek_log_warning(msg, this_module, this_procedure)
               end if
            end if

      ! ---- resolution and quadrature error
            dtmax = maxval(self%grid%dts(1:nn))
            self%ppw = huge(1.0_dp)
            if (self%nk > 0) self%ppw = twopi/(self%nk*self%omega*dtmax)
            if (self%nk > 0 .and. self%ppw < ppw_min) then
               write (msg, '(A,I0,A,F6.2,A)') 'Harmonic ', self%nk, ' is resolved by only ', self%ppw,
     &            ' steps per period at the largest dt.'
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            self%quad_err = probe_error(self, nn, max(kcap, 1))

      ! ---- log
            if (self%verbose) then
               e0 = max(efluc, tiny(1.0_dp))
               do k = 1, self%kmax
                  write (msg, '(A,I4,A,ES12.5)') '   k = ', k, '   E_k/E_fluc = ', self%energy(k)/e0
                  call nek_log_information(msg, this_module, this_procedure)
               end do
            end if
            write (msg, '(A,I0,A,I0,A,ES9.2,A,ES9.2,A,ES9.2)') 'Kept ', self%nk, ' of ', self%kmax,
     &         ' harmonics: truncation ', self%err_est, ', quadrature ', self%quad_err,
     &         ', jump |r|^2/E_0 ', self%fields%energy(self%drift)/max(self%energy(0), tiny(1.0_dp))
            call nek_log_information(msg, this_module, this_procedure)

      ! ---- free the sampling storage and the harmonics not kept
            deallocate (self%win, self%wc, self%ws, self%ustart, self%probe)
            if (self%nk < self%kmax) then
               allocate (tmp(self%fields%nloc, 0:self%nk))
               tmp = self%a(:, 0:self%nk); call move_alloc(tmp, self%a)
               allocate (tmp(self%fields%nloc, 0:self%nk))
               tmp = self%b(:, 0:self%nk); call move_alloc(tmp, self%b)
            end if
         end subroutine fourier_rec_close

      !====================================================================
      !     REPLAY
      !====================================================================

         subroutine fourier_state_at(self, k, tk, state)
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(out) :: state
            call self%reconstruct(tk, state)
         end subroutine fourier_state_at

         subroutine fourier_reconstruct(self, tr, state)
      !! u(tr) from the series (any tr: v is periodic, the jump terms are not).
            class(nek_fourier_trajectory), intent(in) :: self
            real(dp), intent(in) :: tr
            real(dp), dimension(:), intent(out) :: state
            real(dp) :: ramp, q, c, s, tt
            integer :: k, n
            if (self%nk < 0) call nek_stop_error('No Fourier series: nothing recorded.',
     &         this_module, 'fourier_reconstruct')
            n = self%fields%nloc
            tt = self%period
            ramp = tr/tt
            q = tr*(tr - tt)/(2.0_dp*tt)
            state(1:n) = self%a(:, 0) + ramp*self%drift + q*self%slope
            do k = 1, self%nk
               c = cos(k*self%omega*tr)
               s = sin(k*self%omega*tr)
               state(1:n) = state(1:n) + c*self%a(:, k) + s*self%b(:, k)
            end do
         end subroutine fourier_reconstruct

      !====================================================================
      !     HOUSEKEEPING
      !====================================================================

         subroutine fourier_release(self)
            class(nek_fourier_trajectory), intent(inout) :: self
            call free_series(self)
            self%nk = -1
            self%nlast = -1
         end subroutine fourier_release

         subroutine free_series(self)
            type(nek_fourier_trajectory), intent(inout) :: self
            if (allocated(self%a)) deallocate (self%a)
            if (allocated(self%b)) deallocate (self%b)
            if (allocated(self%drift)) deallocate (self%drift)
            if (allocated(self%slope)) deallocate (self%slope)
            if (allocated(self%energy)) deallocate (self%energy)
            if (allocated(self%win)) deallocate (self%win)
            if (allocated(self%wc)) deallocate (self%wc)
            if (allocated(self%ws)) deallocate (self%ws)
            if (allocated(self%ustart)) deallocate (self%ustart)
            if (allocated(self%scr)) deallocate (self%scr)
            if (allocated(self%ra)) deallocate (self%ra, self%rb, self%qa, self%qb)
            if (allocated(self%probe)) deallocate (self%probe)
         end subroutine free_series

         subroutine fourier_outpost(self, prefix)
      !! Field files <p>c<case>0.f* (a_0, a_1, ..., a_nk), <p>s (b_1 .. b_nk),
      !! <p>d (r), <p>l (d), with p = the first two characters of prefix; the
      !! header <prefix>_fourier.txt and the time grid <prefix>_dt.txt.
            class(nek_fourier_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: prefix
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_outpost'
            character(len=2) :: p2
            character(len=3) :: pfc, pfs, pfd, pfl
            integer :: k, iu
            if (self%nk < 0) then
               call nek_log_warning('No Fourier series to outpost.', this_module, this_procedure)
               return
            end if
            p2 = prefix(1:min(2, len(prefix)))
            pfc = p2//'c'; pfs = p2//'s'; pfd = p2//'d'; pfl = p2//'l'
            call set_fldindex(pfc, 1, delete_old=.true.)
            call set_fldindex(pfs, 1, delete_old=.true.)
            call set_fldindex(pfd, 1, delete_old=.true.)
            call set_fldindex(pfl, 1, delete_old=.true.)
            call nek_log_message('Outposting the Fourier base flow.', this_module, this_procedure)
            call outpost_state(self%fields, self%a(:, 0), pfc)
            do k = 1, self%nk
               call outpost_state(self%fields, self%a(:, k), pfc)
               call outpost_state(self%fields, self%b(:, k), pfs)
            end do
            call outpost_state(self%fields, self%drift, pfd)
            call outpost_state(self%fields, self%slope, pfl)
            call self%grid%write_file(trim(prefix)//'_dt.txt')
            if (nid == 0) then
               open (newunit=iu, file=trim(prefix)//'_fourier.txt', status='replace', action='write')
               write (iu, '(A)') '# Fourier base flow: '//trim(self%fields%describe())
               write (iu, '(A)') '# files: '//pfc//' a_0..a_nk, '//pfs//' b_1..b_nk, '//pfd//' r, '//pfl//' d'
               write (iu, '(A,ES24.16)') 'period   ', self%period
               write (iu, '(A,I0)') 'nsteps   ', self%grid%n
               write (iu, '(A,L1)') 'uniform  ', self%grid%is_uniform()
               write (iu, '(A,I0)') 'nk       ', self%nk
               write (iu, '(A,ES24.16)') 'err      ', self%err_est
               write (iu, '(A,ES24.16)') 'quad_err ', self%quad_err
               write (iu, '(A)') '# k  E_k'
               do k = 0, self%kmax
                  write (iu, '(I4,1X,ES24.16)') k, self%energy(k)
               end do
               close (iu)
            end if
         end subroutine fourier_outpost

         subroutine outpost_state(fs, state, pfx)
      !! One state as a Nek field file (pressure zero).
            type(nek_field_set), intent(in) :: fs
            real(dp), dimension(:), intent(in) :: state
            character(len=3), intent(in) :: pfx
            real(dp), allocatable :: wx(:), wy(:), wz(:), wp(:), wt(:, :)
            integer :: c, i0, i1
            allocate (wx(lx1*ly1*lz1*lelv), wy(lx1*ly1*lz1*lelv), wz(lx1*ly1*lz1*lelv))
            allocate (wp(lx2*ly2*lz2*lelv), wt(lx1*ly1*lz1*lelt, ldimt))
            wx = 0.0_dp; wy = 0.0_dp; wz = 0.0_dp; wp = 0.0_dp; wt = 0.0_dp
            do c = 1, fs%ncomp
               i0 = fs%offs(c) + 1
               i1 = fs%offs(c) + fs%lens(c)
               select case (c)
               case (1)
                  wx(1:fs%lens(c)) = state(i0:i1)
               case (2)
                  wy(1:fs%lens(c)) = state(i0:i1)
               case (3:)
                  if (c == 3 .and. fs%nvel == 3) then
                     wz(1:fs%lens(c)) = state(i0:i1)
                  else
                     wt(1:fs%lens(c), fs%scalars(c - fs%nvel)) = state(i0:i1)
                  end if
               end select
            end do
            call outpost(wx, wy, wz, wp, wt, pfx)
         end subroutine outpost_state

      !====================================================================
      !     QUADRATURE
      !====================================================================

         subroutine add_interval(self, j, s0)
      !! Weights of interval [t_j, t_j+1] on the stencil s0 .. s0+3, added to the
      !! samples of the stencil.
            type(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: j, s0
            real(dp), dimension(4) :: tn
            real(dp), dimension(0:self%kmax, 4) :: wcos, wsin
            integer :: l, slot
            do l = 1, 4
               tn(l) = self%grid%get_t(s0 + l - 1)
            end do
            call interval_weights(tn, self%grid%get_t(j), self%grid%get_t(j + 1),
     &                            self%omega, self%kmax, wcos, wsin)
            do l = 1, 4
               slot = mod(s0 + l - 1, nwin)
               self%wc(:, slot) = self%wc(:, slot) + wcos(:, l)
               self%ws(:, slot) = self%ws(:, slot) + wsin(:, l)
            end do
         end subroutine add_interval

         subroutine retire(self, i)
      !! Add sample i with its final weights to the coefficients.
            type(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: i
            real(dp) :: ti, tt, rti, qti
            integer :: k, slot
            slot = mod(i, nwin)
            ti = self%grid%get_t(i)
            tt = self%period
            rti = ti/tt
            qti = ti*(ti - tt)/(2.0_dp*tt)
            do k = 0, self%kmax
               self%a(:, k) = self%a(:, k) + self%wc(k, slot)*self%win(:, slot)
               if (k > 0) self%b(:, k) = self%b(:, k) + self%ws(k, slot)*self%win(:, slot)
               self%ra(k) = self%ra(k) + self%wc(k, slot)*rti
               self%rb(k) = self%rb(k) + self%ws(k, slot)*rti
               self%qa(k) = self%qa(k) + self%wc(k, slot)*qti
               self%qb(k) = self%qb(k) + self%ws(k, slot)*qti
            end do
         end subroutine retire

         subroutine interval_weights(tn, ta, tb, om, kmax, wcos, wsin)
      !! wcos(k, l) = int_ta^tb L_l(t) cos(k om t) dt (wsin likewise), L_l the
      !! Lagrange basis on the nodes tn (3 or 4 of them). 8-point Gauss-Legendre.
            real(dp), dimension(:), intent(in) :: tn
            real(dp), intent(in) :: ta, tb, om
            integer, intent(in) :: kmax
            real(dp), dimension(0:, :), intent(out) :: wcos, wsin
            real(dp) :: half, mid, tau, wg, lb(size(tn))
            integer :: g, k, l, m, np
            np = size(tn)
            wcos(0:kmax, 1:np) = 0.0_dp
            wsin(0:kmax, 1:np) = 0.0_dp
            half = 0.5_dp*(tb - ta)
            mid = 0.5_dp*(tb + ta)
            do g = 1, ngl
               tau = mid + half*glx(g)
               wg = half*glw(g)
               do l = 1, np
                  lb(l) = 1.0_dp
                  do m = 1, np
                     if (m /= l) lb(l) = lb(l)*(tau - tn(m))/(tn(l) - tn(m))
                  end do
               end do
               do k = 0, kmax
                  wcos(k, 1:np) = wcos(k, 1:np) + wg*cos(k*om*tau)*lb
                  wsin(k, 1:np) = wsin(k, 1:np) + wg*sin(k*om*tau)*lb
               end do
            end do
         end subroutine interval_weights

         subroutine lagrange_derivative_weights(tn, x, dw)
      !! dw(l) = L_l'(x) for the Lagrange basis on the nodes tn.
            real(dp), dimension(:), intent(in) :: tn
            real(dp), intent(in) :: x
            real(dp), dimension(:), intent(out) :: dw
            real(dp) :: term
            integer :: l, p, m, np
            np = size(tn)
            do l = 1, np
               dw(l) = 0.0_dp
               do p = 1, np
                  if (p == l) cycle
                  term = 1.0_dp/(tn(l) - tn(p))
                  do m = 1, np
                     if (m /= l .and. m /= p) term = term*(x - tn(m))/(tn(l) - tn(m))
                  end do
                  dw(l) = dw(l) + term
               end do
            end do
         end subroutine lagrange_derivative_weights

         subroutine series_coefficients(tg, f, om, kmax, order, ca, cb)
      !! Fourier coefficients of the scalar series f(0:N) on the times tg(0:N),
      !! a_0 = (1/T) int f, a_k, b_k = (2/T) int f cos/sin, with piecewise
      !! polynomials of the given order (2 or 3) on one-sided stencils at the ends.
            real(dp), dimension(0:), intent(in) :: tg, f
            real(dp), intent(in) :: om
            integer, intent(in) :: kmax, order
            real(dp), dimension(0:), intent(out) :: ca, cb
            real(dp), dimension(0:kmax, order + 1) :: wcos, wsin
            real(dp) :: tt
            integer :: nn, j, s0, l
            nn = ubound(tg, 1)
            ca(0:kmax) = 0.0_dp
            cb(0:kmax) = 0.0_dp
            do j = 0, nn - 1
               s0 = min(max(j - (order - 1)/2, 0), nn - order)
               call interval_weights(tg(s0:s0 + order), tg(j), tg(j + 1), om, kmax, wcos, wsin)
               do l = 1, order + 1
                  ca(0:kmax) = ca(0:kmax) + wcos(:, l)*f(s0 + l - 1)
                  cb(0:kmax) = cb(0:kmax) + wsin(:, l)*f(s0 + l - 1)
               end do
            end do
            tt = tg(nn) - tg(0)
            ca(0) = ca(0)/tt
            cb(0) = 0.0_dp
            ca(1:kmax) = 2.0_dp*ca(1:kmax)/tt
            cb(1:kmax) = 2.0_dp*cb(1:kmax)/tt
         end subroutine series_coefficients

         real(dp) function probe_error(self, nn, kk) result(err)
      !! Cubic minus quadratic coefficients of the probe s(t), harmonics 1..kk,
      !! relative to the largest harmonic of s.
            type(nek_fourier_trajectory), intent(in) :: self
            integer, intent(in) :: nn, kk
            real(dp), dimension(0:kk) :: c3, s3, c2, s2
            real(dp) :: scale
            if (nn < 3) then
               err = 0.0_dp
               return
            end if
            call series_coefficients(self%grid%tk(0:nn), self%probe(0:nn), self%omega, kk, 3, c3, s3)
            call series_coefficients(self%grid%tk(0:nn), self%probe(0:nn), self%omega, kk, 2, c2, s2)
            scale = max(maxval(abs(c3(1:kk))), maxval(abs(s3(1:kk))), tiny(1.0_dp))
            err = max(maxval(abs(c3(1:kk) - c2(1:kk))), maxval(abs(s3(1:kk) - s2(1:kk))))/scale
         end function probe_error

      end module neklab_fourier