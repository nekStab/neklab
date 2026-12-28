      submodule(neklab_trajectory) fourier_trajectory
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
      !! COEFFICIENTS GIVEN. A base flow whose Fourier fields are known is not
      !! recorded, its coefficients are set:
      !!
      !!    call orbit%init(kmax=1)                     ! nscal=1 with temperature
      !!    call orbit%begin_series(period)             ! all coefficients zero
      !!    call orbit%set_cos(0, ux, uy, uz, t)        ! a_0, the mean
      !!    call orbit%set_cos(1, ux, uy, uz, t)        ! a_1
      !!    call orbit%set_sin(1, ux, uy, uz, t)        ! b_1
      !!    call orbit%close_series(cfl_limit=0.4_dp)   ! time steps
      !!
      !! For a complex amplitude, Re( c exp(i k w t) ): a_k = Re(c), b_k = -Im(c).
      !! No end jumps, no truncation. k counts from the period given: a flow of
      !! period T followed over 2 T has its first harmonic in k = 2. The flow
      !! must solve the equations of the case: this is not checked.
      !!
      !! MEMORY: 2 (kmax+1) states for the coefficients, plus 13 states while
      !! sampling. init stops if that exceeds the memory budget.
         use stdlib_optval, only: optval
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error,
     &                               set_fldindex, neklab_cfl
         implicit none
         include "SIZE"
         include "TOTAL"
         character(len=*), parameter :: this_module = 'fourier_trajectory'
         real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)
         integer, parameter :: nwin = 5
      !! Samples kept while sampling: i-4 .. i.
         integer, parameter :: nstart = 5
      !! First samples kept for u'(0).
         integer, parameter :: nextra = nwin + nstart + 3
      !! States besides the coefficients: window, first samples, jumps, scratch.
         real(dp), parameter :: ppw_min = 8.0_dp
      !! Warn below this many steps per period of the highest kept harmonic.
         integer, parameter :: ncfl = 64
      !! Times per period at which close_series evaluates the CFL.
         integer, parameter :: ngl = 8
         real(dp), parameter :: glx(ngl) = [ -0.9602898564975363_dp, -0.7966664774136267_dp,
     &               -0.5255324099163290_dp, -0.1834346424956498_dp,  0.1834346424956498_dp,
     &                0.5255324099163290_dp,  0.7966664774136267_dp,  0.9602898564975363_dp ]
         real(dp), parameter :: glw(ngl) = [  0.1012285362903763_dp,  0.2223810344533745_dp,
     &                0.3137066458778873_dp,  0.3626837833783620_dp,  0.3626837833783620_dp,
     &                0.3137066458778873_dp,  0.2223810344533745_dp,  0.1012285362903763_dp ]

      contains

      !====================================================================
      !     CONFIGURATION
      !====================================================================

         module subroutine fourier_init(self, kmax, tol, nscal, mem_budget_mb, verbose)
      !! Call once the mesh is set up.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, optional, intent(in) :: kmax
      !! Harmonics accumulated, default bf_fourier_kmax_default.
            real(dp), optional, intent(in) :: tol
      !! Relative truncation error (energy), default bf_fourier_tol_default.
            integer, optional, intent(in) :: nscal
      !! Scalars recorded with the velocity: 0 (default) or 1 (temperature).
            real(dp), optional, intent(in) :: mem_budget_mb
            logical, optional, intent(in) :: verbose
      !! Log the energy of every harmonic.
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_init'
            character(len=256) :: msg
            integer :: need

            call self%init_base('fourier', nscal, mem_budget_mb)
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

         module subroutine fourier_rec_init(self, nsteps_est)
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: nsteps_est
            integer :: km
            if (self%nloc < 1) call nek_stop_error('Fourier storage used before its init.',
     &         this_module, 'fourier_rec_init')
            call alloc_series(self)
            km = self%kmax
            call self%win%alloc(self%nscal, 0, nwin - 1)
            call self%ustart%alloc(self%nscal, 0, nstart - 1)
            allocate (self%wc(0:km, 0:nwin - 1), self%ws(0:km, 0:nwin - 1))
            allocate (self%ra(0:km), self%rb(0:km), self%qa(0:km), self%qb(0:km))
            allocate (self%probe(0:max(64, nsteps_est + 1)))
            self%wc = 0.0_dp; self%ws = 0.0_dp
            self%ra = 0.0_dp; self%rb = 0.0_dp; self%qa = 0.0_dp; self%qb = 0.0_dp
            self%nlast = -1
         end subroutine fourier_rec_init

         subroutine alloc_series(self)
      !! Zero coefficients for the period of the trajectory. Drops any earlier
      !! series.
            class(nek_fourier_trajectory), intent(inout) :: self
            call free_series(self)
            call self%a%alloc(self%nscal, 0, self%kmax)
            call self%b%alloc(self%nscal, 0, self%kmax)
            call self%scr%alloc(self%nscal, 1, 1)
            self%has_jump = .false.
            self%nk = -1
            self%omega = twopi/self%period
         end subroutine alloc_series

         module subroutine fourier_rec_sample(self, k, vx_, vy_, vz_, t_)
      !! Sample i = k-1 at t_i: process the interval that now has its stencil,
      !! retire the sample no interval needs any more.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
      ! internal
            real(dp), allocatable :: tmp(:)
            integer :: i, slot
            i = k - 1
            if (i /= self%nlast + 1) call nek_stop_error('Samples out of order.',
     &         this_module, 'fourier_rec_sample')
            slot = mod(i, nwin)
            call self%win%put(slot, vx_, vy_, vz_, t_)
            self%wc(:, slot) = 0.0_dp
            self%ws(:, slot) = 0.0_dp
            self%nlast = i
            if (i < nstart) call self%ustart%put(i, vx_, vy_, vz_, t_)
      ! scalar probe for the quadrature error
            if (i > ubound(self%probe, 1)) then
               allocate (tmp(0:2*ubound(self%probe, 1)))
               tmp(0:ubound(self%probe, 1)) = self%probe
               call move_alloc(tmp, self%probe)
            end if
            self%probe(i) = self%win%energy(slot, self%ustart, 0)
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

         module subroutine fourier_rec_close(self)
      !! Last interval, last samples, normalisation, end jumps, truncation.
            class(nek_fourier_trajectory), intent(inout) :: self
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_rec_close'
            character(len=256) :: msg
            real(dp), dimension(nstart) :: tn, dw0, dwn
            real(dp) :: tt, fac, efluc, tail, e0
            integer :: nn, i, k, kcap, l

            nn = self%nlast
            if (nn < nstart - 1) then
               msg = 'The Fourier storage needs at least 4 steps.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            tt = self%period

      ! ---- last interval (stencil N-3..N) and the samples still in the window
            call add_interval(self, nn - 1, nn - 3)
            do i = max(0, nn - 3), nn
               call retire(self, i)
            end do

      ! ---- normalise: a_0 = mean, a_k, b_k = (2/T) integral
            do k = 0, self%kmax
               fac = merge(1.0_dp, 2.0_dp, k == 0)/tt
               self%a%vxyz(:, :, k) = fac*self%a%vxyz(:, :, k)
               self%a%t(:, :, k)    = fac*self%a%t(:, :, k)
               self%b%vxyz(:, :, k) = fac*self%b%vxyz(:, :, k)
               self%b%t(:, :, k)    = fac*self%b%t(:, :, k)
               self%ra(k) = fac*self%ra(k); self%rb(k) = fac*self%rb(k)
               self%qa(k) = fac*self%qa(k); self%qb(k) = fac*self%qb(k)
            end do
            self%b%vxyz(:, :, 0) = 0.0_dp; self%b%t(:, :, 0) = 0.0_dp
            self%rb(0) = 0.0_dp; self%qb(0) = 0.0_dp

      ! ---- end jumps: r = u(T) - u(0), d = u'(T) - u'(0), one-sided quartic on
      !      samples 0..4 and N-4..N (the window still holds the latter)
            call self%jump%alloc(self%nscal, 1, 2)
            self%has_jump = .true.
            call self%jump%axpy(1,  1.0_dp, self%win, mod(nn, nwin))
            call self%jump%axpy(1, -1.0_dp, self%ustart, 0)
            do l = 1, nstart
               tn(l) = self%grid%get_t(l - 1)
            end do
            call lagrange_derivative_weights(tn, tn(1), dw0)
            do l = 1, nstart
               tn(l) = self%grid%get_t(nn - nstart + l)
            end do
            call lagrange_derivative_weights(tn, tn(nstart), dwn)
            do l = 1, nstart
               call self%jump%axpy(2,  dwn(l), self%win, mod(nn - nstart + l, nwin))
               call self%jump%axpy(2, -dw0(l), self%ustart, l - 1)
            end do

      ! ---- coefficients of v = u - (t/T) r - q d
            do k = 0, self%kmax
               call self%a%axpy(k, -self%ra(k), self%jump, 1)
               call self%a%axpy(k, -self%qa(k), self%jump, 2)
               call self%b%axpy(k, -self%rb(k), self%jump, 1)
               call self%b%axpy(k, -self%qb(k), self%jump, 2)
            end do

      ! ---- energy per harmonic and truncation
            call series_energy(self)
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
            call check_resolution(self, this_procedure)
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
     &         ', jump |r|^2/E_0 ', self%jump%energy(1)/max(self%energy(0), tiny(1.0_dp))
            call nek_log_information(msg, this_module, this_procedure)

      ! ---- free the sampling storage and the harmonics not kept
            call self%win%free()
            call self%ustart%free()
            deallocate (self%wc, self%ws, self%probe)
            if (self%nk < self%kmax) then
               call self%a%resize(self%nk, nkeep=self%nk + 1)
               call self%b%resize(self%nk, nkeep=self%nk + 1)
            end if
         end subroutine fourier_rec_close

         subroutine series_energy(self)
      !! E_0 = <a_0, a_0>, E_k = (<a_k, a_k> + <b_k, b_k>)/2, k = 1 .. kmax.
            type(nek_fourier_trajectory), intent(inout) :: self
            integer :: k
            if (allocated(self%energy)) deallocate (self%energy)
            allocate (self%energy(0:self%kmax))
            self%energy(0) = self%a%energy(0)
            do k = 1, self%kmax
               self%energy(k) = 0.5_dp*(self%a%energy(k) + self%b%energy(k))
            end do
         end subroutine series_energy

         subroutine check_resolution(self, caller)
      !! Steps per period of the highest harmonic, at the largest dt.
            type(nek_fourier_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: caller
            character(len=256) :: msg
            self%ppw = huge(1.0_dp)
            if (self%nk < 1) return
            self%ppw = twopi/(self%nk*self%omega*maxval(self%grid%dts(1:self%grid%n)))
            if (self%ppw < ppw_min) then
               write (msg, '(A,I0,A,F6.2,A)') 'Harmonic ', self%nk, ' is resolved by only ', self%ppw,
     &            ' steps per period at the largest dt.'
               call nek_log_warning(msg, this_module, caller)
            end if
         end subroutine check_resolution

      !====================================================================
      !     COEFFICIENTS GIVEN
      !====================================================================

         module subroutine fourier_begin_series(self, period)
      !! Start a series whose coefficients are given: all zero, k = 0 .. kmax,
      !! base frequency 2 pi/period. Any earlier trajectory is dropped.
            class(nek_fourier_trajectory), intent(inout) :: self
            real(dp), intent(in) :: period
            character(len=*), parameter :: this_procedure = 'fourier_begin_series'
            if (self%nloc < 1) call nek_stop_error('Fourier storage used before its init.', this_module, this_procedure)
            if (self%replaying) call nek_stop_error('Not during a replay.', this_module, this_procedure)
            if (period <= 0.0_dp) call nek_stop_error('The period must be positive.', this_module, this_procedure)
            call self%clear()
            self%period = period
            call alloc_series(self)
            self%in_series = .true.
         end subroutine fourier_begin_series

         module subroutine fourier_set_cos(self, k, vx_, vy_, vz_, t_)
      !! a_k: the factor of cos(k w t); k = 0: the mean. vz_ is not read in 2D,
      !! t_ not without scalars.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            call check_mode(self, k, 0, 'fourier_set_cos')
            call self%a%put(k, vx_, vy_, vz_, t_)
         end subroutine fourier_set_cos

         module subroutine fourier_set_sin(self, k, vx_, vy_, vz_, t_)
      !! b_k: the factor of sin(k w t), k >= 1.
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            call check_mode(self, k, 1, 'fourier_set_sin')
            call self%b%put(k, vx_, vy_, vz_, t_)
         end subroutine fourier_set_sin

         subroutine check_mode(self, k, kmin, caller)
            type(nek_fourier_trajectory), intent(in) :: self
            integer, intent(in) :: k, kmin
            character(len=*), intent(in) :: caller
            character(len=128) :: msg
            if (.not. self%in_series) call nek_stop_error('Call begin_series first.', this_module, caller)
            if (k < kmin .or. k > self%kmax) then
               write (msg, '(A,I0,A,I0,A,I0,A)') 'Harmonic ', k, ' outside [', kmin, ', kmax = ', self%kmax, '].'
               call nek_stop_error(msg, this_module, caller)
            end if
         end subroutine check_mode

         module subroutine fourier_close_series(self, nsteps, dt_bf, cfl_limit)
      !! Set the time steps and make the series ready for replay. The time step
      !! is constant and divides the period. In this order:
      !!    nsteps      steps per period
      !!    dt_bf       rounded down to a divisor of the period
      !!    cfl_limit   from the largest CFL over the period [param(26)]; without
      !!                base velocity the current dt (.par), rounded as dt_bf
      !!
      !! Overwrites vx, vy, vz (and t with a scalar).
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, optional, intent(in) :: nsteps
            real(dp), optional, intent(in) :: dt_bf
            real(dp), optional, intent(in) :: cfl_limit
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_close_series'
            character(len=256) :: msg
            real(dp) :: rate, cfl
            integer :: i, n

            if (.not. self%in_series) call nek_stop_error('Call begin_series first.', this_module, this_procedure)
            self%nk = self%kmax

      ! largest CFL per unit dt over the period
            rate = 0.0_dp
            do i = 0, ncfl - 1
               call self%reconstruct(self%period*real(i, dp)/real(ncfl, dp), vx, vy, vz, t)
               call neklab_cfl(cfl, 1.0_dp)
               rate = max(rate, cfl)
            end do

      ! steps per period
            if (present(nsteps)) then
               n = nsteps
            else if (present(dt_bf)) then
               n = steps_of(dt_bf)
            else if (rate > 0.0_dp) then
               n = steps_of(optval(cfl_limit, param(26))/rate)
            else
               n = steps_of(dt)
            end if
            if (n < 1) call nek_stop_error('At least one step per period is needed.', this_module, this_procedure)

      ! time grid: what a recording would have left
            call self%grid%reset()
            do i = 1, n
               call self%grid%push(self%period/real(n, dp))
            end do
            call self%grid%close(self%period)
            self%nstates = n + 1

      ! nothing truncated, no quadrature
            call series_energy(self)
            self%err_est = 0.0_dp
            self%quad_err = 0.0_dp
            call check_resolution(self, this_procedure)
            self%in_series = .false.
            self%is_ready = .true.

            write (msg, '(A,I0,A,I0,A,ES15.8,A,F8.4)') 'Series given: harmonics 0 .. ', self%nk, ', ', n,
     &         ' steps per period, dt = ', self%grid%get_dt(1), ', largest CFL = ', rate*self%grid%get_dt(1)
            call nek_log_message(msg, this_module, this_procedure)

         contains

            integer function steps_of(dtmax) result(ns)
      !! Smallest number of equal steps not larger than dtmax.
               real(dp), intent(in) :: dtmax
               if (dtmax <= 0.0_dp) call nek_stop_error('No positive time step: pass nsteps or dt_bf, or set '//
     &            'dt in the .par.', this_module, this_procedure)
               ns = ceiling(self%period/dtmax*(1.0_dp - 1.0e-12_dp))
            end function steps_of
         end subroutine fourier_close_series

      !====================================================================
      !     REPLAY
      !====================================================================

         module subroutine fourier_get_state(self, k, vx_, vy_, vz_, t_)
            class(nek_fourier_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            call self%reconstruct(self%grid%get_t(k - 1), vx_, vy_, vz_, t_)
         end subroutine fourier_get_state

         module subroutine fourier_reconstruct(self, tr, vx_, vy_, vz_, t_)
      !! u(tr) from the series (any tr: v is periodic, the jump terms are not).
            class(nek_fourier_trajectory), intent(inout) :: self
            real(dp), intent(in) :: tr
            real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_reconstruct'
            character(len=128) :: msg
            real(dp) :: tt
            integer :: k
            if (self%nk < 0) then
               msg = 'No Fourier series: nothing recorded.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            self%scr%vxyz(:, :, 1) = self%a%vxyz(:, :, 0)
            self%scr%t(:, :, 1)    = self%a%t(:, :, 0)
            if (self%has_jump) then
               tt = self%period
               call self%scr%axpy(1, tr/tt, self%jump, 1)
               call self%scr%axpy(1, tr*(tr - tt)/(2.0_dp*tt), self%jump, 2)
            end if
            do k = 1, self%nk
               call self%scr%axpy(1, cos(k*self%omega*tr), self%a, k)
               call self%scr%axpy(1, sin(k*self%omega*tr), self%b, k)
            end do
            call self%scr%get(1, vx_, vy_, vz_, t_)
         end subroutine fourier_reconstruct

      !====================================================================
      !     HOUSEKEEPING
      !====================================================================

         module subroutine fourier_release(self)
            class(nek_fourier_trajectory), intent(inout) :: self
            call free_series(self)
            self%nk = -1
            self%nlast = -1
         end subroutine fourier_release

         subroutine free_series(self)
            class(nek_fourier_trajectory), intent(inout) :: self
            call self%a%free()
            call self%b%free()
            call self%jump%free()
            call self%scr%free()
            call self%win%free()
            call self%ustart%free()
            self%has_jump = .false.
            self%in_series = .false.
            if (allocated(self%energy)) deallocate (self%energy)
            if (allocated(self%wc))     deallocate (self%wc)
            if (allocated(self%ws))     deallocate (self%ws)
            if (allocated(self%ra))     deallocate (self%ra, self%rb, self%qa, self%qb)
            if (allocated(self%probe))  deallocate (self%probe)
         end subroutine free_series

         module subroutine fourier_outpost(self, prefix)
      !! Field files <p>c<case>0.f* (a_0, a_1, ..., a_nk), <p>s (b_1 .. b_nk),
      !! <p>d (r), <p>l (d) (r, d: recorded series only), with p = the first two characters of prefix; the
      !! header <prefix>_fourier.txt and the time grid <prefix>_dt.txt.
            class(nek_fourier_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: prefix
      ! internal
            character(len=*), parameter :: this_procedure = 'fourier_outpost'
            character(len=256) :: msg
            character(len=2) :: p2
            character(len=3) :: pfc, pfs, pfd, pfl
            integer :: k, iunit
            if (self%nk < 0) then
               msg = 'No Fourier series to outpost.'
               call nek_log_warning(msg, this_module, this_procedure)
               return
            end if
            p2 = prefix(1:min(2, len(prefix)))
            pfc = p2//'c'; pfs = p2//'s'; pfd = p2//'d'; pfl = p2//'l'
            call set_fldindex(pfc, 1, delete_old=.true.)
            call set_fldindex(pfs, 1, delete_old=.true.)
            if (self%has_jump) then
               call set_fldindex(pfd, 1, delete_old=.true.)
               call set_fldindex(pfl, 1, delete_old=.true.)
            end if
            msg = 'Outposting the Fourier base flow.'
            call nek_log_message(msg, this_module, this_procedure)
            call self%a%outpost(0, pfc)
            do k = 1, self%nk
               call self%a%outpost(k, pfc)
               call self%b%outpost(k, pfs)
            end do
            if (self%has_jump) then
               call self%jump%outpost(1, pfd)
               call self%jump%outpost(2, pfl)
            end if
            call self%grid%write_file(trim(prefix)//'_dt.txt')
            if (nid == 0) then
               open (newunit=iunit, file=trim(prefix)//'_fourier.txt', status='replace', action='write')
               write (iunit, '(A)') '# Fourier base flow: '//trim(self%describe())
               if (self%has_jump) then
                  write (iunit, '(A)') '# files: '//pfc//' a_0..a_nk, '//pfs//' b_1..b_nk, '//pfd//' r, '//pfl//' d'
               else
                  write (iunit, '(A)') '# files: '//pfc//' a_0..a_nk, '//pfs//' b_1..b_nk'
               end if
               write (iunit, '(A,ES24.16)') 'period   ', self%period
               write (iunit, '(A,I0)') 'nsteps   ', self%grid%n
               write (iunit, '(A,L1)') 'uniform  ', self%grid%is_uniform()
               write (iunit, '(A,I0)') 'nk       ', self%nk
               write (iunit, '(A,ES24.16)') 'err      ', self%err_est
               write (iunit, '(A,ES24.16)') 'quad_err ', self%quad_err
               write (iunit, '(A)') '# k  E_k'
               do k = 0, self%kmax
                  write (iunit, '(I4,1X,ES24.16)') k, self%energy(k)
               end do
               close (iunit)
            end if
         end subroutine fourier_outpost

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
               call self%a%axpy(k, self%wc(k, slot), self%win, slot)
               if (k > 0) call self%b%axpy(k, self%ws(k, slot), self%win, slot)
               self%ra(k) = self%ra(k) + self%wc(k, slot)*rti
               self%rb(k) = self%rb(k) + self%ws(k, slot)*rti
               self%qa(k) = self%qa(k) + self%wc(k, slot)*qti
               self%qb(k) = self%qb(k) + self%ws(k, slot)*qti
            end do
         end subroutine retire

         module subroutine interval_weights(tn, ta, tb, om, kmax, wcos, wsin)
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

         module subroutine series_coefficients(tg, f, om, kmax, order, ca, cb)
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

      end submodule fourier_trajectory
