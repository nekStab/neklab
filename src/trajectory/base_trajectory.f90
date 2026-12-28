      submodule(neklab_trajectory) base_trajectory
      !! Time grid, state buffer, abstract trajectory (recording, replay,
      !! bookkeeping). Declarations in neklab_trajectory.
         use stdlib_optval, only: optval
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error
         implicit none
         include "SIZE"
         include "TOTAL"
         integer, parameter :: grid_init_size = 1024
         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lt = lx1*ly1*lz1*lelt

      contains

      !====================================================================
      !     TIME GRID
      !====================================================================

         module subroutine grid_reset(self)
            class(nek_time_grid), intent(inout) :: self
            if (.not. allocated(self%dts)) then
               allocate (self%dts(grid_init_size))
               allocate (self%tk(0:grid_init_size))
            end if
            self%n = 0
            self%tk(0) = 0.0_dp
            self%dt_min = huge(1.0_dp)
            self%dt_max = 0.0_dp
            self%closed = .false.
         end subroutine grid_reset

         module subroutine grid_push(self, dtk, count_stats)
      !! Append the step dtk. count_stats = .false. keeps it out of the dt
      !! extremes (landing steps, sized by the period and not by the CFL).
            class(nek_time_grid), intent(inout) :: self
            real(dp), intent(in) :: dtk
            logical, optional, intent(in) :: count_stats
      ! internal
            character(len=*), parameter :: this_procedure = 'grid_push'
            character(len=256) :: msg
            real(dp), allocatable :: tmp(:)
            integer :: nold
            if (.not. allocated(self%dts)) call self%reset()
            if (self%closed) then
               msg = 'The time grid is closed: reset it first.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (dtk <= 0.0_dp) then
               msg = 'Time step must be positive.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
      ! Grow the arrays if needed.
            nold = size(self%dts)
            if (self%n + 1 > nold) then
               allocate (tmp(2*nold));   tmp(1:nold) = self%dts
               call move_alloc(tmp, self%dts)
               allocate (tmp(0:2*nold)); tmp(0:nold) = self%tk
               call move_alloc(tmp, self%tk)
            end if
            self%n = self%n + 1
            self%dts(self%n) = dtk
            self%tk(self%n) = self%tk(self%n - 1) + dtk
            if (optval(count_stats, .true.)) then
               self%dt_min = min(self%dt_min, dtk)
               self%dt_max = max(self%dt_max, dtk)
            end if
         end subroutine grid_push

         module subroutine grid_close(self, period, strict)
      !! Close the grid. With a period, check sum(dt) = T: a mismatch means the
      !! replay would run on another time grid than the trajectory. strict
      !! (default) stops, otherwise a warning.
            class(nek_time_grid), intent(inout) :: self
            real(dp), optional, intent(in) :: period
            logical, optional, intent(in) :: strict
      ! internal
            character(len=*), parameter :: this_procedure = 'grid_close'
            character(len=256) :: msg
            real(dp) :: terr
            if (self%n < 1) call nek_stop_error('Empty time grid.', this_module, this_procedure)
            self%closed = .true.
            if (.not. present(period)) return
            terr = abs(self%tk(self%n) - period)
            if (terr > bf_grid_rtol*max(1.0_dp, abs(period))) then
               write (msg, '(A,ES23.15,A,ES23.15)') 'sum(dt) = ', self%tk(self%n), ' but T = ', period
               if (optval(strict, .true.)) then
                  call nek_log_message(msg, this_module, this_procedure)
                  call nek_stop_error('The recorded steps do not add up to the period: the '//
     &               'replay would run on another time grid than the trajectory.',
     &               this_module, this_procedure)
               else
                  call nek_log_warning(msg, this_module, this_procedure)
               end if
            end if
         end subroutine grid_close

         integer module function grid_get_nsteps(self) result(n)
            class(nek_time_grid), intent(in) :: self
            n = self%n
         end function grid_get_nsteps

         real(dp) module function grid_get_dt(self, k) result(dtk)
      !! Timestep by index k
            class(nek_time_grid), intent(in) :: self
            integer, intent(in) :: k
            character(len=128) :: msg
            if (k < 1 .or. k > self%n) then
               write (msg, '(A,I0,A,I0,A)') 'Step ', k, ' outside [1, ', self%n, '].'
               call nek_stop_error(msg, this_module, 'grid_get_dt')
            end if
            dtk = self%dts(k)
         end function grid_get_dt

         real(dp) module function grid_get_t(self, k) result(t_k)
      !! Time t_k by index k
            class(nek_time_grid), intent(in) :: self
            integer, intent(in) :: k
            character(len=128) :: msg
            if (k < 0 .or. k > self%n) then
               write (msg, '(A,I0,A,I0,A)') 'Time index ', k, ' outside [0, ', self%n, '].'
               call nek_stop_error(msg, this_module, 'grid_get_t')
            end if
            t_k = self%tk(k)
         end function grid_get_t

         real(dp) module function grid_duration(self) result(tt)
      !! Time spanned by the steps recorded so far.
            class(nek_time_grid), intent(in) :: self
            tt = 0.0_dp
            if (allocated(self%tk)) tt = self%tk(self%n)
         end function grid_duration

         logical module function grid_is_uniform(self, rtol) result(yes)
      !! All steps equal to dt_1 within rtol (default 1e-12).
            class(nek_time_grid), intent(in) :: self
            real(dp), optional, intent(in) :: rtol
            yes = .false.
            if (self%n < 1) return
            yes = maxval(abs(self%dts(1:self%n) - self%dts(1))) <= optval(rtol, 1.0e-12_dp)*self%dts(1)
         end function grid_is_uniform

         module subroutine grid_write_file(self, fname)
      !! Text file, rank 0: k, t_{k-1} (time of state k), dt_k.
            class(nek_time_grid), intent(in) :: self
            character(len=*), intent(in) :: fname
            character(len=*), parameter :: this_procedure = 'grid_write_file'
            integer :: iunit, k, iostat
            if (nid /= 0) return
            open (newunit=iunit, file=trim(fname), status='replace', action='write', iostat=iostat)
            if (iostat /= 0) then
               call nek_log_warning('Could not open '//trim(fname)//'; skipped.', this_module, this_procedure)
               return
            end if
            write (iunit, '(A)') '# neklab trajectory: time steps'
            write (iunit, '(A,I0,A,ES24.16)') '# nsteps = ', self%n, '   T = ', self%tk(self%n)
            write (iunit, '(A)') '# state k is the state at t_{k-1}, entering step k'
            write (iunit, '(A)') '#      k                  t_{k-1}                     dt_k'
            do k = 1, self%n
               write (iunit, '(I8,2(1X,ES24.16))') k, self%tk(k - 1), self%dts(k)
            end do
            close (iunit)
         end subroutine grid_write_file

      !====================================================================
      !     STATE BUFFER
      !====================================================================

         module subroutine buf_alloc(self, nscal, lb, ub)
      !! Room for the states lb .. ub, set to zero. Call once the mesh is set
      !! up (nelv, nelt).
            class(nek_state_buffer), intent(inout) :: self
            integer, intent(in) :: nscal
            integer, intent(in) :: lb, ub
            call self%free()
            self%ndim  = merge(3, 2, if3d)
            self%nscal = nscal
            self%nv    = lx1*ly1*lz1*nelv
            self%nt    = lx1*ly1*lz1*nelt
            allocate (self%vxyz(self%nv, self%ndim, lb:ub))
            allocate (self%t(self%nt, self%nscal, lb:ub))
            call self%zero()
         end subroutine buf_alloc

         module subroutine buf_resize(self, ub, nkeep)
      !! Change the last state to ub; the first nkeep states are kept, the
      !! others are undefined.
            class(nek_state_buffer), intent(inout) :: self
            integer, intent(in) :: ub
            integer, intent(in) :: nkeep
            real(dp), allocatable :: v(:, :, :), s(:, :, :)
            integer :: lb, l1
            lb = lbound(self%vxyz, 3)
            l1 = lb + nkeep - 1
            allocate (v(self%nv, self%ndim, lb:ub))
            v(:, :, lb:l1) = self%vxyz(:, :, lb:l1)
            call move_alloc(v, self%vxyz)
            allocate (s(self%nt, self%nscal, lb:ub))
            s(:, :, lb:l1) = self%t(:, :, lb:l1)
            call move_alloc(s, self%t)
         end subroutine buf_resize

         module subroutine buf_free(self)
            class(nek_state_buffer), intent(inout) :: self
            if (allocated(self%vxyz)) deallocate (self%vxyz)
            if (allocated(self%t))    deallocate (self%t)
         end subroutine buf_free

         logical module function buf_is_alloc(self) result(yes)
            class(nek_state_buffer), intent(in) :: self
            yes = allocated(self%vxyz)
         end function buf_is_alloc

         integer module function buf_last(self) result(ub)
      !! Index of the last state there is room for.
            class(nek_state_buffer), intent(in) :: self
            ub = ubound(self%vxyz, 3)
         end function buf_last

         module subroutine buf_put(self, j, vx_, vy_, vz_, t_)
      !! Fields -> state j.
            class(nek_state_buffer), intent(inout) :: self
            integer, intent(in) :: j
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            integer :: i
            call copy(self%vxyz(1, 1, j), vx_, self%nv)
            call copy(self%vxyz(1, 2, j), vy_, self%nv)
            if (self%ndim == 3) call copy(self%vxyz(1, 3, j), vz_, self%nv)
            do i = 1, self%nscal
               call copy(self%t(1, i, j), t_(1 + (i - 1)*lt), self%nt)
            end do
         end subroutine buf_put

         module subroutine buf_get(self, j, vx_, vy_, vz_, t_)
      !! State j -> fields. vz_ (2D) and t_ (no scalars) are left as they are.
            class(nek_state_buffer), intent(in) :: self
            integer, intent(in) :: j
            real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            integer :: i
            call copy(vx_, self%vxyz(1, 1, j), self%nv)
            call copy(vy_, self%vxyz(1, 2, j), self%nv)
            if (self%ndim == 3) call copy(vz_, self%vxyz(1, 3, j), self%nv)
            do i = 1, self%nscal
               call copy(t_(1 + (i - 1)*lt), self%t(1, i, j), self%nt)
            end do
         end subroutine buf_get

         module subroutine buf_zero(self)
            class(nek_state_buffer), intent(inout) :: self
            self%vxyz = 0.0_dp
            self%t = 0.0_dp
         end subroutine buf_zero

         module subroutine buf_axpy(self, j, alpha, other, i)
      !! State j of self = state j of self + alpha * state i of other.
            class(nek_state_buffer), intent(inout) :: self
            integer, intent(in) :: j
            real(dp), intent(in) :: alpha
            type(nek_state_buffer), intent(in) :: other
            integer, intent(in) :: i
            self%vxyz(:, :, j) = self%vxyz(:, :, j) + alpha*other%vxyz(:, :, i)
            self%t(:, :, j)    = self%t(:, :, j)    + alpha*other%t(:, :, i)
         end subroutine buf_axpy

         real(dp) module function buf_energy(self, j, other, i) result(e)
      !! <u, u>, mass-weighted, summed over the velocity components and the
      !! scalars, all ranks. u = state j, minus state i of other if given.
            class(nek_state_buffer), intent(in) :: self
            integer, intent(in) :: j
            type(nek_state_buffer), optional, intent(in) :: other
            integer, optional, intent(in) :: i
            real(dp) :: d, loc
            real(dp), external :: glsum
            integer :: c, l
            logical :: diff
            diff = present(other) .and. present(i)
            loc = 0.0_dp
            do c = 1, self%ndim
               do l = 1, self%nv
                  d = self%vxyz(l, c, j)
                  if (diff) d = d - other%vxyz(l, c, i)
                  loc = loc + bm1(l, 1, 1, 1)*d**2
               end do
            end do
            do c = 1, self%nscal
               do l = 1, self%nt
                  d = self%t(l, c, j)
                  if (diff) d = d - other%t(l, c, i)
                  loc = loc + bm1(l, 1, 1, 1)*d**2
               end do
            end do
            e = glsum(loc, 1)
         end function buf_energy

         module subroutine buf_outpost(self, j, prefix)
      !! State j as a Nek field file (pressure zero).
            class(nek_state_buffer), intent(in) :: self
            integer, intent(in) :: j
            character(len=3), intent(in) :: prefix
            real(dp), allocatable :: wx(:), wy(:), wz(:), wp(:), wt(:, :)
            allocate (wx(lv), wy(lv), wz(lv), wp(lp), wt(lt, ldimt))
            wx = 0.0_dp; wy = 0.0_dp; wz = 0.0_dp; wp = 0.0_dp; wt = 0.0_dp
            call self%get(j, wx, wy, wz, wt)
            call outpost(wx, wy, wz, wp, wt, prefix)
         end subroutine buf_outpost

      !====================================================================
      !     TRAJECTORY: CONFIGURATION
      !====================================================================

         module subroutine traj_init_base(self, label, nscal, mem_budget_mb)
      !! Set up the size of a state and the budget. Called by the init of an
      !! extension, once the mesh is set up. Clears any earlier recording.
            class(nek_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: label
            integer, optional, intent(in) :: nscal
            real(dp), optional, intent(in) :: mem_budget_mb
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_init_base'
            character(len=256) :: msg
            integer, external :: iglmax

            call self%clear()
            self%label = label
            self%nscal = optval(nscal, 0)
            if (self%nscal < 0 .or. self%nscal > ldimt) then
               write (msg, '(A,I0,A,I0,A)') 'nscal = ', self%nscal, ' outside [0, ldimt = ', ldimt, '].'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            self%nloc = lx1*ly1*lz1*(merge(3, 2, if3d)*nelv + self%nscal*nelt)
            self%nmax = iglmax(self%nloc, 1)
            self%mem_budget_mb = optval(mem_budget_mb, bf_mem_budget_mb_default)
            if (self%mem_budget_mb <= 0.0_dp) then
               msg = 'The memory budget must be positive.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if

            msg = trim(self%label)//': fields '//trim(self%describe())//'.'
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(A,F10.3,A,F10.1,A,I0,A)') '   one state: ', self%state_bytes()/1024.0_dp**2,
     &         ' MB per rank (largest), budget ', self%mem_budget_mb, ' MB = ',
     &         self%budget_states(), ' states.'
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine traj_init_base

         integer module function traj_budget_states(self) result(n)
      !! Number of states that fit in the memory budget on the most loaded rank.
            class(nek_trajectory), intent(in) :: self
            real(dp) :: b
            n = 0
            b = self%state_bytes()
            if (b <= 0.0_dp) return
            n = int(min(self%mem_budget_mb*1024.0_dp**2/b, real(huge(1), dp)))
         end function traj_budget_states

         real(dp) module function traj_state_bytes(self) result(b)
      !! Bytes of one state on the most loaded rank.
            class(nek_trajectory), intent(in) :: self
            b = 8.0_dp*real(self%nmax, dp)
         end function traj_state_bytes

         module function traj_describe(self) result(str)
      !! e.g. 'vx vy vz t(1)'
            class(nek_trajectory), intent(in) :: self
            character(len=128) :: str
            character(len=8) :: s
            integer :: i
            str = 'vx vy'
            if (if3d) str = trim(str)//' vz'
            do i = 1, self%nscal
               write (s, '(A,I0,A)') 't(', i, ')'
               str = trim(str)//' '//trim(s)
            end do
         end function traj_describe

      !====================================================================
      !     TRAJECTORY: RECORDING
      !====================================================================

         module subroutine traj_begin(self, period, vx_, vy_, vz_, t_, nsteps_estimate)
      !! Start a recording over the horizon period with the state u(0).
      !! nsteps_estimate: expected number of steps if known (fixed dt),
      !! otherwise an estimate or 0. Any earlier recording is dropped.
            class(nek_trajectory), intent(inout) :: self
            real(dp), intent(in) :: period
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            integer, optional, intent(in) :: nsteps_estimate
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_begin'
            character(len=256) :: msg
            if (self%nmax < 1) then
               msg = 'Trajectory used before its init.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (self%replaying) then
               msg = 'Cannot record during a replay.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (period <= 0.0_dp) then
               msg = 'The period must be positive.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (self%recording) then
               msg = 'Unfinished recording dropped.'
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            self%is_ready = .false.
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            call self%grid%reset()
            self%period = period
            call self%rec_init(max(0, optval(nsteps_estimate, 0)))
            call self%rec_sample(1, vx_, vy_, vz_, t_)
            self%nstates = 1
            self%recording = .true.
         end subroutine traj_begin

         module subroutine traj_record(self, dtk, vx_, vy_, vz_, t_, count_stats)
      !! Record a step: its size dtk and the state after it. Call just after
      !! the step (with Nek: dtk = dt, which nek_advance sets).
      !! count_stats = .false. for steps not sized by the CFL (landing).
            class(nek_trajectory), intent(inout) :: self
            real(dp), intent(in) :: dtk
            real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            logical, optional, intent(in) :: count_stats
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_record'
            character(len=256) :: msg
            if (.not. self%recording) then
               msg = 'record outside a recording: call begin first.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            call self%grid%push(dtk, count_stats)
            call self%rec_sample(self%nstates + 1, vx_, vy_, vz_, t_)
            self%nstates = self%nstates + 1
         end subroutine traj_record

         module subroutine traj_finish(self, x0, strict)
      !! Close the recording: check sum(dt) = T (strict, default: stop on a
      !! mismatch) and let the storage finish. x0 is the state the recording
      !! started from, for matches(); without it matches() is .false.
            class(nek_trajectory), intent(inout) :: self
            class(abstract_vector_rdp), optional, intent(in) :: x0
            logical, optional, intent(in) :: strict
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_finish'
            character(len=256) :: msg
            if (.not. self%recording) then
               msg = 'finish outside a recording.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (self%grid%n < 1) then
               msg = 'No step recorded.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            call self%grid%close(self%period, strict)
            call self%rec_close()
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            if (present(x0)) allocate (self%x_tag, source=x0)
            self%recording = .false.
            self%is_ready = .true.
            write (msg, '(A,A,I0,A,ES15.8)') trim(self%label), ': recorded ', self%grid%n,
     &         ' steps, T = ', self%grid%duration()
            call nek_log_information(msg, this_module, this_procedure)
         end subroutine traj_finish

      !====================================================================
      !     TRAJECTORY: REPLAY
      !====================================================================

         module subroutine traj_replay_start(self, reverse)
      !! Start a linearised run: direct (default) or adjoint (reverse).
      !! Saves param(12), which set_state overwrites.
            class(nek_trajectory), intent(inout) :: self
            logical, optional, intent(in) :: reverse
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_replay_start'
            character(len=256) :: msg
            if (.not. self%is_ready) then
               msg = 'Nothing recorded to replay.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (self%recording) then
               msg = 'Cannot replay during a recording.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (self%replaying) then
               msg = 'Replay already started.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            self%reversed = optval(reverse, .false.)
            self%p12_save = param(12)
            self%replaying = .true.
            call self%replay_hook(self%reversed)
         end subroutine traj_replay_start

         module subroutine traj_set_state(self, n, vx_, vy_, vz_, t_)
      !! Base flow of replay step n (n > N wraps around) into the fields given,
      !! and its time step into param(12). For a state alone: get_state.
            class(nek_trajectory), intent(inout) :: self
            integer, intent(in) :: n
            real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_set_state'
            character(len=256) :: msg
            if (.not. self%replaying) then
               msg = 'set_state outside a replay.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            call self%get_state(self%state_of(n), vx_, vy_, vz_, t_)
            param(12) = -abs(self%grid%get_dt(self%step_of(n)))
         end subroutine traj_set_state

         module subroutine traj_replay_end(self)
      !! End the linearised run and restore param(12).
            class(nek_trajectory), intent(inout) :: self
            if (.not. self%replaying) return
            param(12) = self%p12_save
            self%replaying = .false.
            self%reversed = .false.
         end subroutine traj_replay_end

         integer module function traj_step_of(self, n, reverse) result(m)
      !! Forward step m whose dt replay step n uses:
      !! direct m = n, adjoint m = N - n + 1, both modulo N for n > N.
      !! reverse defaults to the direction of the running replay.
            class(nek_trajectory), intent(in) :: self
            integer, intent(in) :: n
            logical, optional, intent(in) :: reverse
            integer :: nn
            character(len=64) :: msg
            nn = self%grid%n
            if (nn < 1 .or. n < 1) then
               write (msg, '(A,I0,A,I0)') 'Replay step ', n, ' of ', nn
               call nek_stop_error(trim(msg)//': nothing recorded or n < 1.', this_module, 'traj_step_of')
            end if
            if (optval(reverse, self%reversed)) then
               m = nn - mod(n - 1, nn)
            else
               m = mod(n - 1, nn) + 1
            end if
         end function traj_step_of

         integer module function traj_state_of(self, n, reverse) result(k)
      !! State k set by replay step n: direct state m (u(t_{m-1})),
      !! adjoint state m+1 (u(t_m)), with m = step_of(n).
            class(nek_trajectory), intent(in) :: self
            integer, intent(in) :: n
            logical, optional, intent(in) :: reverse
            logical :: rev
            rev = optval(reverse, self%reversed)
            k = self%step_of(n, rev)
            if (rev) k = k + 1
         end function traj_state_of

         module subroutine traj_replay_hook(self, reverse)
      !! Called by replay_start. No-op; an extension may prefetch.
            class(nek_trajectory), intent(inout) :: self
            logical, intent(in) :: reverse
         end subroutine traj_replay_hook

      !====================================================================
      !     TRAJECTORY: QUERIES AND HOUSEKEEPING
      !====================================================================

         integer module function traj_nsteps(self) result(n)
            class(nek_trajectory), intent(in) :: self
            n = self%grid%n
         end function traj_nsteps

         real(dp) module function traj_get_period(self) result(tt)
            class(nek_trajectory), intent(in) :: self
            tt = self%period
         end function traj_get_period

         logical module function traj_matches(self, x, period) result(ok)
      !! True if the recording is complete and was made from x (same dynamic
      !! type, same values to bf_match_rtol) over the same period (if given).
            class(nek_trajectory), intent(in) :: self
            class(abstract_vector_rdp), intent(in) :: x
            real(dp), optional, intent(in) :: period
      ! internal
            class(abstract_vector_rdp), allocatable :: dx
            real(dp) :: ref
            ok = .false.
            if (.not. self%is_ready) return
            if (.not. allocated(self%x_tag)) return
            if (present(period)) then
               if (abs(period - self%period) > bf_match_rtol*max(1.0_dp, abs(self%period))) return
            end if
            if (.not. same_type_as(x, self%x_tag)) return
            allocate (dx, source=x)
            call dx%sub(self%x_tag)
            ref = max(1.0_dp, self%x_tag%norm())
            ok = dx%norm() <= bf_match_rtol*ref
            deallocate (dx)
         end function traj_matches

         module subroutine traj_check_landing(self, dtland, landing, time, t_target, n_land, land_factor)
            class(nek_trajectory), intent(in) :: self
            real(dp), intent(out) :: dtland
            logical,  intent(out) :: landing
            real(dp), intent(in)  :: time
            real(dp), intent(in)  :: t_target
            integer , intent(in)  :: n_land
            real(dp), intent(in)  :: land_factor
      ! internal
            character(len=*), parameter :: this_procedure = 'check_landing'
            character(len=128) :: msg
            real(dp) :: trem
            dtland = dt
            landing = .false.
            trem = t_target - time
            if (trem <= land_factor*dt) then
               landing = .true.
               dtland = trem/real(n_land, dp)
               write (msg, '(A,I0,A,ES15.8,A,ES15.8,A)') 'Landing over ', n_land,
     &                    ' steps: dt = ', dtland, ' (was ', dt, ')'
               call nek_log_debug(msg, this_module, this_procedure)
            end if
            return            
         end subroutine traj_check_landing

         module subroutine traj_clear(self)
      !! Drop the recording and its storage. The configuration is kept.
            class(nek_trajectory), intent(inout) :: self
            call self%replay_end()
            call self%release()
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            if (allocated(self%grid%dts)) call self%grid%reset()
            self%nstates = 0
            self%recording = .false.
            self%is_ready = .false.
         end subroutine traj_clear

         module subroutine traj_summary(self)
      !! One block of log lines about the current recording.
            class(nek_trajectory), intent(in) :: self
            character(len=*), parameter :: this_procedure = 'traj_summary'
            character(len=256) :: msg
            msg = trim(self%label)//': '//trim(self%describe())
            call nek_log_message(msg, this_module, this_procedure)
            if (.not. self%is_ready) then
               call nek_log_message('   nothing recorded', this_module, this_procedure)
               return
            end if
            write (msg, '(A,I0,A,ES15.8,A,L1)') '   steps ', self%grid%n, ', T = ', self%grid%duration(),
     &         ', uniform dt: ', self%grid%is_uniform()
            call nek_log_message(msg, this_module, this_procedure)
            if (self%grid%dt_max > 0.0_dp) then
               write (msg, '(A,ES12.5,A,ES12.5)') '   dt min/max (physical steps): ',
     &            self%grid%dt_min, ' / ', self%grid%dt_max
               call nek_log_message(msg, this_module, this_procedure)
            end if
         end subroutine traj_summary

      !====================================================================
      !     TRAJECTORY: RECORD ONE PERIOD
      !====================================================================

         module subroutine traj_record_period(self, x0, period, variable_dt, n_land, land_factor)
      !! Integrate the nonlinear equations over one period and record it.
      !!
      !! Call it after setup_nonlinear_solver(endtime=period, ...), with the
      !! state x0 in vx, vy, vz, pr, t. On return they hold the state at T.
      !! Time starts at 0: a forcing or boundary condition that depends on time
      !! has its phase origin at x0.
      !!
      !! variable_dt = .false.  nsteps steps of the dt of the setup, which must
      !!                        divide the period.
      !! variable_dt = .true.   dt follows the CFL; the last n_land steps are
      !!                        equal and land on T. Until then param(12) is not
      !!                        touched: a negative value fixes dt (iffxdt).
            class(nek_trajectory), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: x0
            real(dp), intent(in) :: period
            logical, intent(in) :: variable_dt
            integer, optional, intent(in) :: n_land
            real(dp), optional, intent(in) :: land_factor
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_record_period'
            integer :: nland, iland
            real(dp) :: fland, dtland
            logical :: landing

            time = 0.0_dp
            if (.not. variable_dt) then
               call self%begin(period, vx, vy, vz, t, nsteps_estimate=nsteps)
               do istep = 1, nsteps
                  call nek_advance()
                  call self%record(dt, vx, vy, vz, t)
               end do
            else
               nland = optval(n_land, bf_n_land_default)
               fland = optval(land_factor, bf_land_factor_default)
               if (nland < 1 .or. fland <= 0.0_dp) then
                  call nek_stop_error('n_land >= 1 and land_factor > 0 required.', this_module, this_procedure)
               end if
               call self%begin(period, vx, vy, vz, t, nsteps_estimate=ceiling(period/dt) + nland)
               istep = 0; iland = 0
               landing = .false.
               do while (iland < nland)
                  istep = istep + 1
                  if (.not. landing) call self%check_landing(dtland, landing, time, period, nland, fland)
                  if (landing) param(12) = -dtland
                  call nek_advance()
                  call self%record(dt, vx, vy, vz, t, count_stats=.not. landing)
                  if (landing) iland = iland + 1
               end do
            end if
            call self%finish(x0)
         end subroutine traj_record_period

         real(dp) module function traj_fluctuation(self, nsamples) result(fluct)
      !! How much the base flow changes over the period: max |u(t) - u(0)| /
      !! max |u(t)| over nsamples times [16], the larger of the velocity and
      !! each scalar. 0 for a steady base flow. Leaves the Nek fields alone.
            class(nek_trajectory), intent(inout) :: self
            integer, optional, intent(in) :: nsamples
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_fluctuation'
            type(nek_state_buffer) :: u
      !! State 0: u(0), state 1: u(t).
            real(dp), allocatable :: wx(:), wy(:), wz(:), wt(:, :)
            real(dp), allocatable :: du2(:), u2(:)
            integer :: ns, i, g
            real(dp), external :: glsum
            if (.not. self%is_ready) call nek_stop_error('No trajectory.', this_module, this_procedure)
      ! group 0: velocity, groups 1..: the scalars
            allocate (du2(0:self%nscal), u2(0:self%nscal))
            allocate (wx(lv), wy(lv), wz(lv), wt(lt, ldimt))
            call u%alloc(self%nscal, 0, 1)
            du2 = 0.0_dp; u2 = 0.0_dp
            ns = min(optval(nsamples, 16), self%grid%n)
            call self%get_state(1, wx, wy, wz, wt)
            call u%put(0, wx, wy, wz, wt)
            do i = 0, ns - 1
               call self%get_state(1 + (i*self%grid%n)/ns, wx, wy, wz, wt)
               call u%put(1, wx, wy, wz, wt)
               du2(0) = max(du2(0), glsum(sum((u%vxyz(:, :, 1) - u%vxyz(:, :, 0))**2), 1))
               u2(0)  = max(u2(0),  glsum(sum(u%vxyz(:, :, 1)**2), 1))
               do g = 1, self%nscal
                  du2(g) = max(du2(g), glsum(sum((u%t(:, g, 1) - u%t(:, g, 0))**2), 1))
                  u2(g)  = max(u2(g),  glsum(sum(u%t(:, g, 1)**2), 1))
               end do
            end do
            fluct = 0.0_dp
            do g = 0, self%nscal
               if (u2(g) > 0.0_dp) fluct = max(fluct, sqrt(du2(g)/u2(g)))
            end do
            call u%free()
         end function traj_fluctuation

      end submodule base_trajectory
