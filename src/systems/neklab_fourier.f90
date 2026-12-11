      module neklab_fourier
      !! Fourier representation of the base-flow trajectory of a (nearly)
      !! periodic orbit, used by the linearised runs of nek_upo_jacobian
      !! instead of integrating the nonlinear equations a second time.
      !!
      !!    u(t) = v(t) + (t/T) r + q(t) d,   r = u(T) - u(0),  d = u'(T) - u'(0)
      !!    q(t) = t (t - T) / (2 T)
      !!    v(t) = a_0 + sum_{k=1}^{nk} ( a_k cos(k w t) + b_k sin(k w t) ),  w = 2 pi / T
      !!
      !! * The coefficients are accumulated on the fly during the nonlinear
      !!   run: a DFT over the samples u(t_n), t_n = n dt, n = 0, ..., N-1.
      !! * Off the orbit u(T) /= u(0) and u'(T) /= u'(0). Both jumps are
      !!   removed after the run: the DFT is linear, so the DFTs of t/T and
      !!   q(t) are accumulated alongside and subtracted. v is then C1-periodic
      !!   and its series converges fast even before Newton has converged
      !!   (with a jump in v or v' the coefficients would decay only like 1/k
      !!   or 1/k^2). d uses second-order one-sided differences of the first
      !!   and last two steps: their leading errors (-dt^2/3 u''') are the same
      !!   at both ends, so a periodic u gives d = O(dt^3), not a spurious kink.
      !! * The series is truncated at the smallest nk whose relative error on
      !!   the fluctuating part, sum_{k>nk} E_k / sum_{k>0} E_k, is
      !!   below tol (E_k: kinetic energy of harmonic k, mass-matrix weighted).
      !!
      !! Only the velocity is stored: the linearised operator does not need
      !! the base-flow pressure. Temperature is not supported (yet).
         use LightKrylov, only: dp, abstract_vector_rdp
         use LightKrylov_Logger
         use neklab_vectors
         use neklab_nek_setup
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_fourier'

         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lt = lx1*ly1*lz1*lelt
         real(dp), parameter :: twopi = 8.0_dp*atan(1.0_dp)

         type, public :: nek_fourier_baseflow
            integer  :: kmax    = 0         ! harmonics accumulated
            integer  :: nk      = -1        ! harmonics kept (-1: not finalised)
            integer  :: ncomp   = 0         ! velocity components stored
            integer  :: stride  = 1         ! one sample every stride steps
            integer  :: nsamp   = 0         ! samples accumulated
            integer  :: nsteps  = 0         ! steps of the nonlinear run
            real(dp) :: period  = 0.0_dp
            real(dp) :: dt      = 0.0_dp
            real(dp) :: tol     = 0.0_dp    ! truncation tolerance
            real(dp) :: err_est = 0.0_dp    ! relative error of the kept series
            logical  :: is_ready = .false.
            logical  :: in_use   = .false.  ! set by the Jacobian while it reconstructs
            logical  :: reversed = .false.  ! adjoint run: baseflow at T - t
            real(dp), allocatable :: a(:,:,:)     ! (lv, ncomp, 0:kmax) cosine
            real(dp), allocatable :: b(:,:,:)     ! (lv, ncomp, 0:kmax) sine
            real(dp), allocatable :: drift(:,:)   ! (lv, ncomp) u(T) - u(0)
            real(dp), allocatable :: slope(:,:)   ! (lv, ncomp) u'(T) - u'(0)
            real(dp), allocatable :: u1(:,:), u2(:,:)   ! u(dt), u(2dt), while sampling
            real(dp), allocatable :: um1(:,:), um2(:,:) ! u(T-dt), u(T-2dt), while sampling
            real(dp), allocatable :: ra(:), rb(:) ! (0:kmax) DFT of the ramp t/T
            real(dp), allocatable :: qa(:), qb(:) ! (0:kmax) DFT of q(t)
            real(dp), allocatable :: energy(:)    ! (0:kmax)
            type(nek_ext_dvector) :: x_tag        ! state the modes were built from
            type(nek_ext_dvector) :: fdot_end     ! f(X(T)), set by the system
         contains
            procedure, pass(self), public :: init        => fbf_init
            procedure, pass(self), public :: accumulate  => fbf_accumulate
            procedure, pass(self), public :: finalize    => fbf_finalize
            procedure, pass(self), public :: reconstruct => fbf_reconstruct
            procedure, pass(self), public :: matches     => fbf_matches
            procedure, pass(self), public :: outpost     => fbf_outpost
            procedure, pass(self), public :: clear       => fbf_clear
         end type nek_fourier_baseflow

      contains

      !---------------------------------------------------------------------
         subroutine fbf_init(self, kmax, period, dt_, nsteps_, stride, tol)
      !! Allocate and zero the accumulators for a run of nsteps_ steps of
      !! size dt_ over one period.
            class(nek_fourier_baseflow), intent(inout) :: self
            integer,  intent(in) :: kmax, nsteps_, stride
            real(dp), intent(in) :: period, dt_, tol
            character(len=*), parameter :: this_procedure = 'fbf_init'
            character(len=256) :: msg

            call self%clear()
            self%period = period
            self%dt     = dt_
            self%nsteps = nsteps_
            self%tol    = tol
            self%ncomp  = ldim
            self%kmax   = max(kmax, 0)
            self%stride = max(stride, 1)

      ! The samples must cover the period uniformly ...
            if (mod(self%nsteps, self%stride) /= 0) then
               write(msg,'(A,I0,A,I0,A)') 'stride ', self%stride,
     &            ' does not divide nsteps = ', self%nsteps, '. Using stride = 1.'
               call nek_log_warning(msg, this_module, this_procedure)
               self%stride = 1
            end if
      ! ... and resolve kmax harmonics (Nyquist).
            if (self%nsteps/self%stride < 2*self%kmax + 1) then
               self%kmax = (self%nsteps/self%stride - 1)/2
               write(msg,'(A,I0,A)') 'Too few samples per period: kmax reduced to ',
     &            self%kmax, '.'
               call nek_log_warning(msg, this_module, this_procedure)
            end if

            allocate(self%a(lv, self%ncomp, 0:self%kmax))
            allocate(self%b(lv, self%ncomp, 0:self%kmax))
            allocate(self%drift(lv, self%ncomp), self%slope(lv, self%ncomp))
            allocate(self%u1(lv, self%ncomp), self%u2(lv, self%ncomp))
            allocate(self%um1(lv, self%ncomp), self%um2(lv, self%ncomp))
            allocate(self%ra(0:self%kmax), self%rb(0:self%kmax))
            allocate(self%qa(0:self%kmax), self%qb(0:self%kmax))
            allocate(self%energy(0:self%kmax))
            self%a = 0.0_dp; self%b = 0.0_dp; self%drift = 0.0_dp; self%slope = 0.0_dp
            self%u1 = 0.0_dp; self%u2 = 0.0_dp; self%um1 = 0.0_dp; self%um2 = 0.0_dp
            self%ra = 0.0_dp; self%rb = 0.0_dp; self%qa = 0.0_dp; self%qb = 0.0_dp
            self%energy = 0.0_dp

            call self%x_tag%init()
            call self%fdot_end%init()

            write(msg,'(A,I0,A,I0,A,I0,A,ES10.3)') 'Sampling the base flow: kmax = ',
     &         self%kmax, ', ', self%nsteps/self%stride, ' samples (stride ',
     &         self%stride, '), tol = ', self%tol
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine fbf_init

      !---------------------------------------------------------------------
         subroutine fbf_accumulate(self, istep_, u, v, w)
      !! Add the state at the start of step istep_, t = (istep_-1) dt, to the
      !! DFT. Call it before nek_advance(), for istep_ = 1, ..., nsteps.
            class(nek_fourier_baseflow), intent(inout) :: self
            integer,  intent(in) :: istep_
            real(dp), intent(in) :: u(lv), v(lv), w(lv)
            integer  :: k, n
            real(dp) :: tn, c, s, om, q

            n  = nx1*ny1*nz1*nelv
      ! states next to the ends, for the slope jump
            if (istep_ == 2) call keep(self%u1)
            if (istep_ == 3) call keep(self%u2)
            if (istep_ == self%nsteps - 1) call keep(self%um2)
            if (istep_ == self%nsteps)     call keep(self%um1)
            if (mod(istep_ - 1, self%stride) /= 0) return
            tn = (istep_ - 1)*self%dt
            om = twopi/self%period
            q  = tn*(tn - self%period)/(2.0_dp*self%period)
            do k = 0, self%kmax
               c = cos(k*om*tn)
               s = sin(k*om*tn)
               self%a(1:n,1,k) = self%a(1:n,1,k) + c*u(1:n)
               self%a(1:n,2,k) = self%a(1:n,2,k) + c*v(1:n)
               self%b(1:n,1,k) = self%b(1:n,1,k) + s*u(1:n)
               self%b(1:n,2,k) = self%b(1:n,2,k) + s*v(1:n)
               if (self%ncomp == 3) then
                  self%a(1:n,3,k) = self%a(1:n,3,k) + c*w(1:n)
                  self%b(1:n,3,k) = self%b(1:n,3,k) + s*w(1:n)
               end if
               self%ra(k) = self%ra(k) + c*tn/self%period
               self%rb(k) = self%rb(k) + s*tn/self%period
               self%qa(k) = self%qa(k) + c*q
               self%qb(k) = self%qb(k) + s*q
            end do
            self%nsamp = self%nsamp + 1
         contains
            subroutine keep(f)
               real(dp), intent(out) :: f(:,:)
               f(1:n,1) = u(1:n)
               f(1:n,2) = v(1:n)
               if (self%ncomp == 3) f(1:n,3) = w(1:n)
            end subroutine keep
         end subroutine fbf_accumulate

      !---------------------------------------------------------------------
         subroutine fbf_finalize(self, x0, xT, verbose)
      !! Normalise the DFT, remove the drift r = u(T) - u(0), compute the
      !! energy of each harmonic and truncate the series.
      !!    x0  state at t = 0 (the Newton iterate; kept as the tag)
      !!    xT  state at t = T (end of the nonlinear run)
            class(nek_fourier_baseflow), intent(inout) :: self
            type(nek_ext_dvector), intent(in) :: x0, xT
            logical, intent(in) :: verbose
            ! internal
            character(len=*), parameter :: this_procedure = 'fbf_finalize'
            character(len=256) :: msg
            real(dp), external :: glsc3
            real(dp), allocatable :: tmp(:,:,:)
            real(dp) :: efluc, tail, fac, e0
            integer  :: i, j, k, n, nexp

            n = nx1*ny1*nz1*nelv
            nexp = self%nsteps/self%stride
            if (self%nsamp /= nexp) then
               write(msg,'(A,I0,A,I0,A)') 'Got ', self%nsamp, ' samples, expected ',
     &            nexp, '. The Fourier coefficients are inaccurate.'
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            if (self%nsamp == 0) call nek_stop_error('No samples accumulated.',
     &         this_module, this_procedure)

      ! Normalise: a_0 = mean, a_k, b_k = 2/N sum(...)
            do k = 0, self%kmax
               fac = merge(1.0_dp, 2.0_dp, k == 0)/self%nsamp
               self%a(:,:,k) = fac*self%a(:,:,k)
               self%b(:,:,k) = fac*self%b(:,:,k)
               self%ra(k) = fac*self%ra(k)
               self%rb(k) = fac*self%rb(k)
               self%qa(k) = fac*self%qa(k)
               self%qb(k) = fac*self%qb(k)
            end do
            self%b(:,:,0) = 0.0_dp
            self%rb(0)    = 0.0_dp
            self%qb(0)    = 0.0_dp

      ! Jumps: r = u(T) - u(0), d = u'(T) - u'(0) (2nd-order one-sided differences)
      !    u'(0) ~ (-3 u(0) + 4 u(dt) - u(2dt))/(2dt)
      !    u'(T) ~ ( 3 u(T) - 4 u(T-dt) + u(T-2dt))/(2dt)
            call jumps(1, x0%vx, xT%vx)
            call jumps(2, x0%vy, xT%vy)
            if (self%ncomp == 3) call jumps(3, x0%vz, xT%vz)
            if (self%nsteps < 4) self%slope = 0.0_dp
            deallocate(self%u1, self%u2, self%um1, self%um2)

      ! Coefficients of v = u - (t/T) r - q(t) d
            do k = 0, self%kmax
               self%a(:,:,k) = self%a(:,:,k) - self%ra(k)*self%drift - self%qa(k)*self%slope
               self%b(:,:,k) = self%b(:,:,k) - self%rb(k)*self%drift - self%qb(k)*self%slope
            end do

      ! Energy of each harmonic (mass-matrix weighted, all ranks)
            do k = 0, self%kmax
               self%energy(k) = 0.0_dp
               do i = 1, self%ncomp
                  self%energy(k) = self%energy(k)
     &               + glsc3(self%a(1,i,k), bm1, self%a(1,i,k), n)
     &               + glsc3(self%b(1,i,k), bm1, self%b(1,i,k), n)
               end do
               if (k > 0) self%energy(k) = 0.5_dp*self%energy(k)
            end do

      ! Truncation: smallest nk with sqrt(tail/efluc) <= tol
            efluc = sum(self%energy(1:self%kmax))
            if (efluc <= epsilon(1.0_dp)*self%energy(0)) then
               self%nk = 0
               self%err_est = 0.0_dp
            else
               self%nk = self%kmax
               do k = 0, self%kmax
                  tail = sum(self%energy(k+1:self%kmax))
                  if (tail/efluc <= self%tol) then
                     self%nk = k
                     exit
                  end if
               end do
               self%err_est = sum(self%energy(self%nk+1:self%kmax))/efluc
      ! The tail beyond kmax is unknown: the last harmonic must be small.
      ! If all harmonics are kept, use it as the (optimistic) error estimate.
               if (self%nk == self%kmax .and. self%kmax > 0)
     &            self%err_est = self%energy(self%kmax)/efluc
               if (self%kmax > 0) then
                  if (self%energy(self%kmax)/efluc > self%tol) then
                     write(msg,'(A,I0,A,ES10.3,A)') 'Harmonic kmax = ', self%kmax,
     &                  ' still carries ', self%energy(self%kmax)/efluc,
     &                  ' of the fluctuation (> tol): increase fourier_kmax.'
                     call nek_log_warning(msg, this_module, this_procedure)
                  end if
               end if
            end if

            if (verbose) then
               do k = 1, self%kmax
                  e0 = max(efluc, tiny(1.0_dp))
                  write(msg,'(A,I3,A,ES12.5)') '   k = ', k, '   E_k/E_fluc = ', self%energy(k)/e0
                  if (k <= self%nk) then
                     call nek_log_information(msg, this_module, this_procedure)
                  else
                     call nek_log_debug(msg, this_module, this_procedure)
                  end if
               end do
            else
               e0 = max(efluc, tiny(1.0_dp))
               write(msg,'(A,5(1X,ES12.5))') 'E_k/E_fluc: ', ( self%energy(j)/e0, j = 1, 5)
               call nek_log_information(msg, this_module, this_procedure)
            end if
            write(msg,'(A,2(I0,A))') 'Kept nk = ', self%nk, ' of ', self%kmax, ' harmonics'
            call nek_log_message(msg, this_module, this_procedure)
            write(msg,'(A,ES10.3)') 'Truncated energy = ', self%err_est
            call nek_log_message(msg, this_module, this_procedure)
            e0 = max(self%energy(0), tiny(1.0_dp))
            write(msg,'(A,ES10.3)') '      Jump error = ', drift_energy(self)/e0
            call nek_log_message(msg, this_module, this_procedure)

      ! Free the harmonics that are not kept
            if (self%nk < self%kmax) then
               allocate(tmp(lv, self%ncomp, 0:self%nk))
               tmp = self%a(:,:,0:self%nk); call move_alloc(tmp, self%a)
               allocate(tmp(lv, self%ncomp, 0:self%nk))
               tmp = self%b(:,:,0:self%nk); call move_alloc(tmp, self%b)
            end if

            self%x_tag    = x0
            self%is_ready = .true.
         contains
            subroutine jumps(i, f0, fT)
            ! f0, fT: one velocity component at t = 0 and t = T (explicit shape:
            ! the rank-4 field is passed by sequence association).
               integer,  intent(in) :: i
               real(dp), intent(in) :: f0(lv), fT(lv)
               self%drift(1:n,i) = fT(1:n) - f0(1:n)
               self%slope(1:n,i) = ( 3.0_dp*fT(1:n) - 4.0_dp*self%um1(1:n,i) + self%um2(1:n,i)
     &                             + 3.0_dp*f0(1:n) - 4.0_dp*self%u1(1:n,i)  + self%u2(1:n,i) )
     &                             /(2.0_dp*self%dt)
            end subroutine jumps
         end subroutine fbf_finalize

      !---------------------------------------------------------------------
         subroutine fbf_reconstruct(self, tr, u, v, w)
      !! u(t) at time tr (any tr: the series is periodic, the drift linear).
            class(nek_fourier_baseflow), intent(in) :: self
            real(dp), intent(in) :: tr
            real(dp), intent(inout) :: u(lv), v(lv), w(lv)
            integer  :: k, n
            real(dp) :: c, s, om, ramp, q

            if (.not. self%is_ready) call nek_stop_error(
     &         'Fourier base flow used before finalize.', this_module, 'fbf_reconstruct')
            n    = nx1*ny1*nz1*nelv
            om   = twopi/self%period
            ramp = tr/self%period
            q    = tr*(tr - self%period)/(2.0_dp*self%period)
            u(1:n) = self%a(1:n,1,0) + ramp*self%drift(1:n,1) + q*self%slope(1:n,1)
            v(1:n) = self%a(1:n,2,0) + ramp*self%drift(1:n,2) + q*self%slope(1:n,2)
            if (self%ncomp == 3)
     &         w(1:n) = self%a(1:n,3,0) + ramp*self%drift(1:n,3) + q*self%slope(1:n,3)
            do k = 1, self%nk
               c = cos(k*om*tr)
               s = sin(k*om*tr)
               u(1:n) = u(1:n) + c*self%a(1:n,1,k) + s*self%b(1:n,1,k)
               v(1:n) = v(1:n) + c*self%a(1:n,2,k) + s*self%b(1:n,2,k)
               if (self%ncomp == 3)
     &            w(1:n) = w(1:n) + c*self%a(1:n,3,k) + s*self%b(1:n,3,k)
            end do
         end subroutine fbf_reconstruct

      !---------------------------------------------------------------------
         logical function fbf_matches(self, X) result(ok)
      !! True if the modes were built from the state X (same field and period).
            class(nek_fourier_baseflow), intent(in) :: self
            class(abstract_vector_rdp), intent(in) :: X
            type(nek_ext_dvector), allocatable :: dx
            real(dp) :: ref
            ok = .false.
            if (.not. self%is_ready) return
            select type (X)
            type is (nek_ext_dvector)
               if (abs(X%T - self%period) > 1.0e-12_dp*self%period) return
               allocate(dx); call dx%init()
               call dx%axpby(1.0_dp, X, 0.0_dp)      ! dx = X
               call dx%sub(self%x_tag)
               ref = max(1.0_dp, self%x_tag%norm())
               ok = dx%norm() <= 1.0e-12_dp*ref
               call dx%free(); deallocate(dx)
            class default
               ok = .false.
            end select
         end function fbf_matches

      !---------------------------------------------------------------------
         subroutine fbf_outpost(self, prefix)
      !! Write the modes as Nek field files <prefix><case>0.f*, in the order
      !!    a_0, a_1, b_1, ..., a_nk, b_nk, r, d
      !! and a header <prefix>_fourier.txt (period, nk, energies).
            class(nek_fourier_baseflow), intent(in) :: self
            character(len=3), intent(in) :: prefix
            ! internal
            character(len=*), parameter :: this_procedure = 'fbf_outpost'
            character(len=3) :: pfc, pfs, pfd, pfl
            character(len=128) :: msg
            real(dp), allocatable :: wx(:), wy(:), wz(:), wp(:), wt(:)
            integer :: k, iu

            if (.not. self%is_ready) then
               call nek_log_warning('No Fourier base flow to outpost.',
     &            this_module, this_procedure)
               return
            end if
            pfc = prefix(:2)//'c'; call set_fldindex(pfc, 1, delete_old=.true.)
            pfs = prefix(:2)//'s'; call set_fldindex(pfs, 1, delete_old=.true.)
            pfd = prefix(:2)//'d'; call set_fldindex(pfd, 1, delete_old=.true.)
            pfl = prefix(:2)//'l'; call set_fldindex(pfl, 1, delete_old=.true.)

            allocate(wx(lv), wy(lv), wz(lv), wp(lp), wt(lt*ldimt))
            wx = 0.0_dp; wy = 0.0_dp; wz = 0.0_dp; wp = 0.0_dp; wt = 0.0_dp

            call nek_log_message('Outposting Fourier base flow fields.', this_module, this_procedure)
            call put(self%a(:,:,0), pfc)
            do k = 1, self%nk
               call put(self%a(:,:,k), pfc)
               call put(self%b(:,:,k), pfs)
            end do
            call put(self%drift, pfd)
            call put(self%slope, pfl)

            if (nid == 0) then
               open(newunit=iu, file=prefix//'_fourier.txt', status='replace',
     &              action='write')
               write(iu,'(A)') '# Fourier base flow: files a_0, a_1, b_1, ..., a_nk, b_nk, r, d'
               write(iu,'(A,ES24.16)') 'period ', self%period
               write(iu,'(A,ES24.16)') 'dt     ', self%dt
               write(iu,'(A,I0)')      'nsteps ', self%nsteps
               write(iu,'(A,I0)')      'nk     ', self%nk
               write(iu,'(A,ES24.16)') 'err    ', self%err_est
               write(iu,'(A)') '# k  E_k'
               do k = 0, self%kmax
                  write(iu,'(I4,1X,ES24.16)') k, self%energy(k)
               end do
               close(iu)
            end if
         contains
            subroutine put(f, pfx)
               real(dp), intent(in) :: f(:,:)
               character(len=*), intent(in) :: pfx
               wx = f(:,1)
               wy = f(:,2)
               if (self%ncomp == 3) wz = f(:,3)
               call outpost(wx, wy, wz, wp, wt, pfx)
            end subroutine put
         end subroutine fbf_outpost

      !---------------------------------------------------------------------
         subroutine fbf_clear(self)
            class(nek_fourier_baseflow), intent(inout) :: self
            if (allocated(self%a))      deallocate(self%a)
            if (allocated(self%b))      deallocate(self%b)
            if (allocated(self%drift))  deallocate(self%drift)
            if (allocated(self%slope))  deallocate(self%slope)
            if (allocated(self%u1))     deallocate(self%u1)
            if (allocated(self%u2))     deallocate(self%u2)
            if (allocated(self%um1))    deallocate(self%um1)
            if (allocated(self%um2))    deallocate(self%um2)
            if (allocated(self%ra))     deallocate(self%ra)
            if (allocated(self%rb))     deallocate(self%rb)
            if (allocated(self%qa))     deallocate(self%qa)
            if (allocated(self%qb))     deallocate(self%qb)
            if (allocated(self%energy)) deallocate(self%energy)
            call self%x_tag%free()
            call self%fdot_end%free()
            self%nk = -1
            self%nsamp = 0
            self%is_ready = .false.
            self%in_use   = .false.
            self%reversed = .false.
         end subroutine fbf_clear

      !---------------------------------------------------------------------
         real(dp) function drift_energy(self) result(e)
            type(nek_fourier_baseflow), intent(in) :: self
            real(dp), external :: glsc3
            integer :: i, n
            n = nx1*ny1*nz1*nelv
            e = 0.0_dp
            do i = 1, self%ncomp
               e = e + glsc3(self%drift(1,i), bm1, self%drift(1,i), n)
            end do
         end function drift_energy

      end module neklab_fourier
