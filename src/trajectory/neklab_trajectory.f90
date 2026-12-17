      module neklab_trajectory
      !! Recorded trajectory of a time-dependent base flow, for the linearised
      !! runs that follow a nonlinear run over one period.
      !!
      !! The nonlinear run is RECORDED (state and time step of every step); the
      !! linearised runs REPLAY it, so they neither integrate the base flow
      !! again nor run on a different time grid. How the states are stored is
      !! left to the extensions of the abstract type nek_trajectory:
      !!
      !!    nek_snapshot_trajectory   every state, in memory and spilled to disk
      !!    nek_fourier_trajectory    a truncated Fourier series of the states
      !!
      !! The three types of this module:
      !!
      !!    nek_time_grid     the time steps dt_1 .. dt_N and the times t_0 .. t_N
      !!    nek_field_set     which Nek arrays make up a base-flow state
      !!    nek_trajectory    abstract: recording, replay, bookkeeping
      !!
      !!--------------------------------------------------------------------
      !! RECORDING (nonlinear run)
      !!--------------------------------------------------------------------
      !!
      !!    call traj%begin(period, nsteps_est)
      !!    do                                   ! N steps
      !!       call traj%before_step()           ! state ENTERING the step
      !!       call nek_advance()
      !!       call traj%after_step()            ! dt the step consumed
      !!    end do
      !!    call traj%finish(x0)                 ! final state u(T), checks sum(dt) = T
      !!
      !! Recording is split around the step because Nek sets dt inside
      !! nek_advance (settime -> setdt): read before the step, dt is the value of
      !! the PREVIOUS step. States are numbered k = 1 .. N+1, state k = u(t_{k-1});
      !! state N+1 = u(T) is recorded by finish.
      !!
      !!--------------------------------------------------------------------
      !! REPLAY (linearised runs)
      !!--------------------------------------------------------------------
      !!
      !!    call traj%replay_start(reverse)
      !!    do n = 1, traj%nsteps()
      !!       call traj%install(n)              ! base flow + forced dt of step n
      !!       call nek_advance()
      !!    end do
      !!    call traj%replay_end()               ! restores param(12)
      !!
      !! Each linear step sees the base flow at the START of the step in its
      !! own time direction:
      !!
      !!    direct   step n undoes nothing: forward step m = n
      !!             base flow u(t_{m-1}) = state m,     dt = dt_m
      !!    adjoint  step n undoes forward step m = N-n+1
      !!             base flow u(t_m)     = state m+1,   dt = dt_m
      !!
      !! The direct rule is the exact linearisation of the discrete map that
      !! produced F. Steps n > N wrap around the period (u(T+s) = u(s) on an
      !! orbit), which is what the restart steps after T need.
      !!
      !! install forces the step size through param(12) = -dt_m; setdt then
      !! takes |param(12)| on every step. replay_end puts param(12) back.
      !! The base-flow lag levels (vxlag, tlag) are not set: the linearised
      !! solver does not read them.
         use stdlib_optval, only: optval
         use LightKrylov, only: dp, abstract_vector_rdp
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_trajectory'

      !--------------------------------------------------------------------
      !-----     CONSTANTS                                            -----
      !--------------------------------------------------------------------

      ! Base flow of the linearised runs. BF_SNAPSHOT is 0 so that decks which
      ! pass the old default (0) get the default storage.
         integer, parameter, public :: BF_SNAPSHOT = 0
      !! every state, in memory and spilled to disk beyond the memory budget
         integer, parameter, public :: BF_FOURIER = 1
      !! truncated Fourier series of the states

         real(dp), parameter, public :: bf_mem_budget_mb_default = 256.0_dp
      !! Default memory budget per rank for the stored states [MB].
         real(dp), parameter, public :: bf_grid_rtol = 1.0e-10_dp
      !! Relative tolerance on sum(dt) = T when a recording is closed.
         real(dp), parameter, public :: bf_match_rtol = 1.0e-12_dp
      !! Relative tolerance of matches(): same state, same period.

         integer, parameter, public :: bf_n_land_default = 2
      !! Variable dt: number of equal steps that land exactly on T.
         real(dp), parameter, public :: bf_land_factor_default = 2.5_dp
      !! Variable dt: the landing starts when T - time <= bf_land_factor*dt.
      !! setdt lets dt grow by at most 20% per step, so two more steps take at
      !! most 1.2 + 1.44 = 2.64 dt: 2.5 never overshoots and starts late.

         integer, parameter, private :: grid_init_size = 1024

         public :: run_period
         public :: nek_stepper

         abstract interface
            subroutine nek_stepper() ! One time step: nek_advance or similar
            end subroutine nek_stepper
         end interface

      !--------------------------------------------------------------------
      !-----     TIME GRID                                            -----
      !--------------------------------------------------------------------

         type, public :: nek_time_grid
      !! Time steps of one recording. dts(k) is the step that step k consumed,
      !! tk(k) = t_k = dt_1 + ... + dt_k, tk(0) = 0. Grown by doubling.
            integer :: n = 0
      !! Number of steps recorded.
            real(dp), allocatable :: dts(:)
            real(dp), allocatable :: tk(:)
            real(dp) :: dt_min = huge(1.0_dp)
            real(dp) :: dt_max = 0.0_dp
      !! Extremes of the steps flagged as physical (landing steps excluded).
            logical :: closed = .false.
         contains
            procedure, pass(self), public :: reset => grid_reset
            procedure, pass(self), public :: push => grid_push
            procedure, pass(self), public :: close => grid_close
            procedure, pass(self), public :: nsteps => grid_nsteps
            procedure, pass(self), public :: get_dt => grid_get_dt
            procedure, pass(self), public :: get_t => grid_get_t
            procedure, pass(self), public :: duration => grid_duration
            procedure, pass(self), public :: is_uniform => grid_is_uniform
            procedure, pass(self), public :: write_file => grid_write_file
         end type nek_time_grid

      !--------------------------------------------------------------------
      !-----     FIELD SET                                            -----
      !--------------------------------------------------------------------

         type, public :: nek_field_set
      !! The Nek arrays that make up one base-flow state, stored back to back
      !! in a flat array:
      !!
      !!    vx, vy [, vz]           on the velocity mesh (nelv elements)
      !!    t(:,:,:,:,i), i in scalars   on the mesh of field i+1 (nelfld)
      !!
      !! 2D: (vx, vy). 3D: (vx, vy, vz). With temperature: scalars = [1].
      !! 2Dh: (vx, vy) + scalars = [1], the third velocity component.
      !! Pressure is not stored: the linearised operator does not read it.
            integer :: nvel = 0
      !! Velocity components, ldim.
            integer, allocatable :: scalars(:)
      !! Indices of the scalar fields in t(:,:,:,:,i).
            integer :: ncomp = 0
      !! nvel + size(scalars).
            integer, allocatable :: lens(:)
      !! Local length of component c.
            integer, allocatable :: offs(:)
      !! Offset of component c in a state.
            integer :: nloc = 0
      !! Local length of one state, sum(lens).
            integer :: nmax = 0
      !! Largest nloc over all ranks: sizes the budget, so every rank holds the
      !! same number of states.
         contains
            procedure, pass(self), public :: init => fs_init
            procedure, pass(self), public :: is_set => fs_is_set
            procedure, pass(self), public :: gather => fs_gather
            procedure, pass(self), public :: scatter => fs_scatter
            procedure, pass(self), public :: energy => fs_energy
            procedure, pass(self), public :: state_bytes => fs_state_bytes
            procedure, pass(self), public :: describe => fs_describe
         end type nek_field_set

      !--------------------------------------------------------------------
      !-----     ABSTRACT TRAJECTORY                                  -----
      !--------------------------------------------------------------------

         type, abstract, public :: nek_trajectory
      !! Components are public so that extensions in other modules (2Dh) can
      !! reach them. Treat them as read-only outside an extension.
            character(len=32) :: label = 'trajectory'
            type(nek_time_grid) :: grid
            type(nek_field_set) :: fields
            real(dp) :: period = 0.0_dp
      !! Horizon of the recording (the period of the orbit).
            real(dp) :: mem_budget_mb = bf_mem_budget_mb_default
      !! Memory budget per rank for the stored states [MB].
            integer :: nstates = 0
      !! States recorded so far: N+1 once finished.
            class(abstract_vector_rdp), allocatable :: x_tag
      !! The state the recording started from (Newton iterate).
            real(dp), allocatable :: work(:)
      !! One state, gather/scatter scratch.
            logical :: recording = .false.
            logical :: pending = .false.
      !! before_step called, after_step not yet.
            logical :: is_ready = .false.
            logical :: replaying = .false.
            logical :: reversed = .false.
            real(dp) :: p12_save = 0.0_dp
         contains
            private
      ! configuration
            procedure, pass(self), public :: init_base => traj_init_base
            procedure, pass(self), public :: budget_states => traj_budget_states
      ! recording
            procedure, pass(self), public :: begin => traj_begin
            procedure, pass(self), public :: before_step => traj_before_step
            procedure, pass(self), public :: after_step => traj_after_step
            procedure, pass(self), public :: finish => traj_finish
      ! replay
            procedure, pass(self), public :: replay_start => traj_replay_start
            procedure, pass(self), public :: install => traj_install
            procedure, pass(self), public :: replay_end => traj_replay_end
            procedure, pass(self), public :: step_of => traj_step_of
            procedure, pass(self), public :: state_of => traj_state_of
      ! queries and housekeeping
            procedure, pass(self), public :: nsteps => traj_nsteps
            procedure, pass(self), public :: get_period => traj_get_period
            procedure, pass(self), public :: matches => traj_matches
            procedure, pass(self), public :: clear => traj_clear
            procedure, pass(self), public :: summary => traj_summary
      ! hook, no-op by default: an extension may prefetch storage
            procedure, pass(self), public :: replay_hook => traj_replay_hook
      ! storage, provided by the extensions
            procedure(traj_rec_init), pass(self), deferred, public :: rec_init
            procedure(traj_rec_sample), pass(self), deferred, public :: rec_sample
            procedure(traj_rec_close), pass(self), deferred, public :: rec_close
            procedure(traj_state_at), pass(self), deferred, public :: state_at
            procedure(traj_release), pass(self), deferred, public :: release
            procedure(traj_outpost), pass(self), deferred, public :: outpost
         end type nek_trajectory

         abstract interface
            subroutine traj_rec_init(self, nsteps_est)
      !! Prepare the storage for a recording of about nsteps_est steps
      !! (0: unknown). Called by begin.
               import :: nek_trajectory
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: nsteps_est
            end subroutine traj_rec_init

            subroutine traj_rec_sample(self, k, tk, state)
      !! Store state k = u(t_{k-1}) at time tk = t_{k-1}, k = 1 .. N+1.
               import :: nek_trajectory, dp
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(in) :: state
            end subroutine traj_rec_sample

            subroutine traj_rec_close(self)
      !! All N+1 states have been sampled and the time grid is closed.
               import :: nek_trajectory
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_rec_close

            subroutine traj_state_at(self, k, tk, state)
      !! Return state k = u(t_{k-1}), tk = t_{k-1}, k = 1 .. N+1.
               import :: nek_trajectory, dp
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(out) :: state
            end subroutine traj_state_at

            subroutine traj_release(self)
      !! Free the storage (and any files) of the current recording.
               import :: nek_trajectory
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_release

            subroutine traj_outpost(self, prefix)
      !! Write the stored trajectory for inspection.
               import :: nek_trajectory
               class(nek_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: prefix
            end subroutine traj_outpost
         end interface

      contains

      !====================================================================
      !     TIME GRID
      !====================================================================

         subroutine grid_reset(self)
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

         subroutine grid_push(self, dtk, count_stats)
      !! Append the step dtk. count_stats = .false. keeps it out of the dt
      !! extremes (landing steps, sized by the period and not by the CFL).
            class(nek_time_grid), intent(inout) :: self
            real(dp), intent(in) :: dtk
            logical, optional, intent(in) :: count_stats
      ! internal
            character(len=*), parameter :: this_procedure = 'grid_push'
            real(dp), allocatable :: tmp(:)
            integer :: nold
            if (.not. allocated(self%dts)) call self%reset()
            if (self%closed) call nek_stop_error('The time grid is closed: reset it first.',
     &         this_module, this_procedure)
            if (dtk <= 0.0_dp) call nek_stop_error('Time step must be positive.',
     &         this_module, this_procedure)
            nold = size(self%dts)
            if (self%n + 1 > nold) then
               allocate (tmp(2*nold))
               tmp(1:nold) = self%dts
               call move_alloc(tmp, self%dts)
               allocate (tmp(0:2*nold))
               tmp(0:nold) = self%tk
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

         subroutine grid_close(self, period, strict)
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

         integer function grid_nsteps(self) result(n)
            class(nek_time_grid), intent(in) :: self
            n = self%n
         end function grid_nsteps

         real(dp) function grid_get_dt(self, k) result(dtk)
      !! Step consumed by step k, k = 1 .. n.
            class(nek_time_grid), intent(in) :: self
            integer, intent(in) :: k
            character(len=128) :: msg
            if (k < 1 .or. k > self%n) then
               write (msg, '(A,I0,A,I0,A)') 'Step ', k, ' outside [1, ', self%n, '].'
               call nek_stop_error(msg, this_module, 'grid_get_dt')
            end if
            dtk = self%dts(k)
         end function grid_get_dt

         real(dp) function grid_get_t(self, k) result(t_k)
      !! Time t_k = dt_1 + ... + dt_k, k = 0 .. n.
            class(nek_time_grid), intent(in) :: self
            integer, intent(in) :: k
            character(len=128) :: msg
            if (k < 0 .or. k > self%n) then
               write (msg, '(A,I0,A,I0,A)') 'Time index ', k, ' outside [0, ', self%n, '].'
               call nek_stop_error(msg, this_module, 'grid_get_t')
            end if
            t_k = self%tk(k)
         end function grid_get_t

         real(dp) function grid_duration(self) result(tt)
      !! Time spanned by the steps recorded so far.
            class(nek_time_grid), intent(in) :: self
            tt = 0.0_dp
            if (allocated(self%tk)) tt = self%tk(self%n)
         end function grid_duration

         logical function grid_is_uniform(self, rtol) result(yes)
      !! All steps equal to dt_1 within rtol (default 1e-12).
            class(nek_time_grid), intent(in) :: self
            real(dp), optional, intent(in) :: rtol
            yes = .false.
            if (self%n < 1) return
            yes = maxval(abs(self%dts(1:self%n) - self%dts(1))) <= optval(rtol, 1.0e-12_dp)*self%dts(1)
         end function grid_is_uniform

         subroutine grid_write_file(self, fname)
      !! Text file, rank 0: k, t_{k-1} (time of state k), dt_k.
            class(nek_time_grid), intent(in) :: self
            character(len=*), intent(in) :: fname
            character(len=*), parameter :: this_procedure = 'grid_write_file'
            integer :: iu, k, ios
            if (nid /= 0) return
            open (newunit=iu, file=trim(fname), status='replace', action='write', iostat=ios)
            if (ios /= 0) then
               call nek_log_warning('Could not open '//trim(fname)//'; skipped.', this_module, this_procedure)
               return
            end if
            write (iu, '(A)') '# neklab trajectory: time steps'
            write (iu, '(A,I0,A,ES24.16)') '# nsteps = ', self%n, '   T = ', self%tk(self%n)
            write (iu, '(A)') '# state k is the state at t_{k-1}, entering step k'
            write (iu, '(A)') '#      k                  t_{k-1}                     dt_k'
            do k = 1, self%n
               write (iu, '(I8,2(1X,ES24.16))') k, self%tk(k - 1), self%dts(k)
            end do
            close (iu)
         end subroutine grid_write_file

      !====================================================================
      !     FIELD SET
      !====================================================================

         subroutine fs_init(self, scalars)
      !! Velocity (ldim components) plus the scalar fields listed in scalars.
      !! Call once the mesh is set up (nelv, nelfld).
            class(nek_field_set), intent(inout) :: self
            integer, dimension(:), optional, intent(in) :: scalars
      ! internal
            character(len=*), parameter :: this_procedure = 'fs_init'
            character(len=128) :: msg
            integer :: i, c, nxyz, nel, nscal
            integer, external :: iglmax

            nxyz = lx1*ly1*lz1
            self%nvel = merge(3, 2, if3d)
            nscal = 0
            if (present(scalars)) nscal = size(scalars)
            if (allocated(self%scalars)) deallocate (self%scalars)
            allocate (self%scalars(nscal))
            if (nscal > 0) self%scalars = scalars
            do i = 1, nscal
               if (self%scalars(i) < 1 .or. self%scalars(i) > ldimt) then
                  write (msg, '(A,I0,A,I0,A)') 'Scalar field ', self%scalars(i),
     &               ' outside [1, ldimt = ', ldimt, '].'
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
            end do

            self%ncomp = self%nvel + nscal
            if (allocated(self%lens)) deallocate (self%lens)
            if (allocated(self%offs)) deallocate (self%offs)
            allocate (self%lens(self%ncomp), self%offs(self%ncomp))
            do c = 1, self%nvel
               self%lens(c) = nxyz*nelv
            end do
            do i = 1, nscal
      ! field ifield = i+1 lives on nelfld(i+1) elements (nelt for temperature)
               nel = nelfld(self%scalars(i) + 1)
               if (nel <= 0) nel = nelt
               self%lens(self%nvel + i) = nxyz*nel
            end do
            self%offs(1) = 0
            do c = 2, self%ncomp
               self%offs(c) = self%offs(c - 1) + self%lens(c - 1)
            end do
            self%nloc = sum(self%lens)
            self%nmax = iglmax(self%nloc, 1)
         end subroutine fs_init

         logical function fs_is_set(self) result(yes)
            class(nek_field_set), intent(in) :: self
            yes = self%ncomp > 0
         end function fs_is_set

         subroutine fs_gather(self, state)
      !! Nek arrays -> state.
            class(nek_field_set), intent(in) :: self
            real(dp), dimension(:), intent(out) :: state
            integer :: c, i0, i1
            call check_state_size(self, size(state), 'fs_gather')
            do c = 1, self%ncomp
               i0 = self%offs(c) + 1
               i1 = self%offs(c) + self%lens(c)
               select case (c)
               case (1)
                  call copy(state(i0:i1), vx, self%lens(c))
               case (2)
                  call copy(state(i0:i1), vy, self%lens(c))
               case (3:)
                  if (c == 3 .and. self%nvel == 3) then
                     call copy(state(i0:i1), vz, self%lens(c))
                  else
                     call copy(state(i0:i1), t(1, 1, 1, 1, self%scalars(c - self%nvel)), self%lens(c))
                  end if
               end select
            end do
         end subroutine fs_gather

         subroutine fs_scatter(self, state)
      !! state -> Nek arrays.
            class(nek_field_set), intent(in) :: self
            real(dp), dimension(:), intent(in) :: state
            integer :: c, i0, i1
            call check_state_size(self, size(state), 'fs_scatter')
            do c = 1, self%ncomp
               i0 = self%offs(c) + 1
               i1 = self%offs(c) + self%lens(c)
               select case (c)
               case (1)
                  call copy(vx, state(i0:i1), self%lens(c))
               case (2)
                  call copy(vy, state(i0:i1), self%lens(c))
               case (3:)
                  if (c == 3 .and. self%nvel == 3) then
                     call copy(vz, state(i0:i1), self%lens(c))
                  else
                     call copy(t(1, 1, 1, 1, self%scalars(c - self%nvel)), state(i0:i1), self%lens(c))
                  end if
               end select
            end do
         end subroutine fs_scatter

         real(dp) function fs_energy(self, state) result(e)
      !! Sum over the components of the mass-weighted <state, state>, all ranks.
            class(nek_field_set), intent(in) :: self
            real(dp), dimension(:), intent(in) :: state
            real(dp), external :: glsc3
            integer :: c, i0, i1
            call check_state_size(self, size(state), 'fs_energy')
            e = 0.0_dp
            do c = 1, self%ncomp
               i0 = self%offs(c) + 1
               i1 = self%offs(c) + self%lens(c)
               e = e + glsc3(state(i0:i1), bm1, state(i0:i1), self%lens(c))
            end do
         end function fs_energy

         real(dp) function fs_state_bytes(self) result(b)
      !! Bytes of one state on the most loaded rank.
            class(nek_field_set), intent(in) :: self
            b = 8.0_dp*real(self%nmax, dp)
         end function fs_state_bytes

         function fs_describe(self) result(str)
      !! e.g. 'vx vy vz t(1)'
            class(nek_field_set), intent(in) :: self
            character(len=128) :: str
            character(len=8) :: s
            integer :: i
            str = 'vx vy'
            if (self%nvel == 3) str = trim(str)//' vz'
            do i = 1, size(self%scalars)
               write (s, '(A,I0,A)') 't(', self%scalars(i), ')'
               str = trim(str)//' '//trim(s)
            end do
         end function fs_describe

         subroutine check_state_size(fs, n, caller)
            type(nek_field_set), intent(in) :: fs
            integer, intent(in) :: n
            character(len=*), intent(in) :: caller
            character(len=128) :: msg
            if (fs%ncomp == 0) call nek_stop_error('Field set not initialised.', this_module, caller)
            if (n < fs%nloc) then
               write (msg, '(A,I0,A,I0,A)') 'State array of length ', n, ' < ', fs%nloc, '.'
               call nek_stop_error(msg, this_module, caller)
            end if
         end subroutine check_state_size

      !====================================================================
      !     TRAJECTORY: CONFIGURATION
      !====================================================================

         subroutine traj_init_base(self, label, scalars, mem_budget_mb)
      !! Set up the field set and the budget. Called by the init of an
      !! extension, once the mesh is set up. Clears any earlier recording.
            class(nek_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: label
            integer, dimension(:), optional, intent(in) :: scalars
            real(dp), optional, intent(in) :: mem_budget_mb
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_init_base'
            character(len=256) :: msg

            call self%clear()
            self%label = label
            call self%fields%init(scalars)
            self%mem_budget_mb = optval(mem_budget_mb, bf_mem_budget_mb_default)
            if (self%mem_budget_mb <= 0.0_dp) call nek_stop_error('The memory budget must be positive.',
     &         this_module, this_procedure)
            if (allocated(self%work)) deallocate (self%work)
            allocate (self%work(self%fields%nloc))

            write (msg, '(A,A,A,A)') trim(self%label), ': fields ', trim(self%fields%describe()), '.'
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(A,F10.3,A,F10.1,A,I0,A)') '   one state: ', self%fields%state_bytes()/1024.0_dp**2,
     &         ' MB per rank (largest), budget ', self%mem_budget_mb, ' MB = ',
     &         self%budget_states(), ' states.'
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine traj_init_base

         integer function traj_budget_states(self) result(n)
      !! Number of states that fit in the memory budget on the most loaded rank.
            class(nek_trajectory), intent(in) :: self
            real(dp) :: b
            n = 0
            b = self%fields%state_bytes()
            if (b <= 0.0_dp) return
            n = int(min(self%mem_budget_mb*1024.0_dp**2/b, real(huge(1), dp)))
         end function traj_budget_states

      !====================================================================
      !     TRAJECTORY: RECORDING
      !====================================================================

         subroutine traj_begin(self, period, nsteps_est)
      !! Start a recording over the horizon period. nsteps_est: expected
      !! number of steps if known (fixed dt), otherwise an estimate or 0.
      !! Any earlier recording is dropped.
            class(nek_trajectory), intent(inout) :: self
            real(dp), intent(in) :: period
            integer, optional, intent(in) :: nsteps_est
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_begin'
            if (.not. self%fields%is_set()) call nek_stop_error('Trajectory used before its init.',
     &         this_module, this_procedure)
            if (self%replaying) call nek_stop_error('Cannot record during a replay.',
     &         this_module, this_procedure)
            if (period <= 0.0_dp) call nek_stop_error('The period must be positive.',
     &         this_module, this_procedure)
            if (self%recording) call nek_log_warning('Unfinished recording dropped.',
     &         this_module, this_procedure)
            self%is_ready = .false.
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            call self%grid%reset()
            self%nstates = 0
            self%period = period
            self%pending = .false.
            call self%rec_init(max(0, optval(nsteps_est, 0)))
            self%recording = .true.
         end subroutine traj_begin

         subroutine traj_before_step(self)
      !! Record the state entering the next step. Call just before the step.
            class(nek_trajectory), intent(inout) :: self
            character(len=*), parameter :: this_procedure = 'traj_before_step'
            if (.not. self%recording) call nek_stop_error('before_step outside a recording.',
     &         this_module, this_procedure)
            if (self%pending) call nek_stop_error('before_step twice without after_step.',
     &         this_module, this_procedure)
            call self%fields%gather(self%work)
            call self%rec_sample(self%nstates + 1, self%grid%duration(), self%work)
            self%nstates = self%nstates + 1
            self%pending = .true.
         end subroutine traj_before_step

         subroutine traj_after_step(self, count_stats)
      !! Record the step the step just took (Nek's dt). Call just after it.
      !! count_stats = .false. for steps not sized by the CFL (landing).
            class(nek_trajectory), intent(inout) :: self
            logical, optional, intent(in) :: count_stats
            character(len=*), parameter :: this_procedure = 'traj_after_step'
            if (.not. self%pending) call nek_stop_error('after_step without before_step.',
     &         this_module, this_procedure)
            call self%grid%push(dt, count_stats)
            self%pending = .false.
         end subroutine traj_after_step

         subroutine traj_finish(self, x0, strict)
      !! Close the recording: record the final state u(T) as state N+1, check
      !! sum(dt) = T (strict, default: stop on a mismatch), let the storage
      !! finish and tag the recording with the state it started from.
            class(nek_trajectory), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: x0
            logical, optional, intent(in) :: strict
      ! internal
            character(len=*), parameter :: this_procedure = 'traj_finish'
            character(len=256) :: msg
            if (.not. self%recording) call nek_stop_error('finish outside a recording.',
     &         this_module, this_procedure)
            if (self%pending) call nek_stop_error('finish between before_step and after_step.',
     &         this_module, this_procedure)
            if (self%grid%n < 1 .or. self%nstates /= self%grid%n) call nek_stop_error(
     &         'No complete step recorded.', this_module, this_procedure)
            call self%fields%gather(self%work)
            call self%rec_sample(self%nstates + 1, self%grid%duration(), self%work)
            self%nstates = self%nstates + 1
            call self%grid%close(self%period, strict)
            call self%rec_close()
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            allocate (self%x_tag, source=x0)
            self%recording = .false.
            self%is_ready = .true.
            write (msg, '(A,A,I0,A,ES15.8)') trim(self%label), ': recorded ', self%grid%n,
     &         ' steps, T = ', self%grid%duration()
            call nek_log_information(msg, this_module, this_procedure)
         end subroutine traj_finish

      !====================================================================
      !     TRAJECTORY: REPLAY
      !====================================================================

         subroutine traj_replay_start(self, reverse)
      !! Start a linearised run: direct (default) or adjoint (reverse).
      !! Saves param(12), which install overwrites.
            class(nek_trajectory), intent(inout) :: self
            logical, optional, intent(in) :: reverse
            character(len=*), parameter :: this_procedure = 'traj_replay_start'
            if (.not. self%is_ready) call nek_stop_error('Nothing recorded to replay.',
     &         this_module, this_procedure)
            if (self%recording) call nek_stop_error('Cannot replay during a recording.',
     &         this_module, this_procedure)
            if (self%replaying) call nek_stop_error('Replay already started.',
     &         this_module, this_procedure)
            self%reversed = optval(reverse, .false.)
            self%p12_save = param(12)
            self%replaying = .true.
            call self%replay_hook(self%reversed)
         end subroutine traj_replay_start

         subroutine traj_install(self, n)
      !! Base flow and forced time step of replay step n (n > N wraps around).
            class(nek_trajectory), intent(inout) :: self
            integer, intent(in) :: n
            character(len=*), parameter :: this_procedure = 'traj_install'
            integer :: m, k
            if (.not. self%replaying) call nek_stop_error('install outside a replay.',
     &         this_module, this_procedure)
            m = self%step_of(n)
            k = self%state_of(n)
            call self%state_at(k, self%grid%get_t(k - 1), self%work)
            call self%fields%scatter(self%work)
            param(12) = -abs(self%grid%get_dt(m))
         end subroutine traj_install

         subroutine traj_replay_end(self)
      !! End the linearised run and restore param(12).
            class(nek_trajectory), intent(inout) :: self
            if (.not. self%replaying) return
            param(12) = self%p12_save
            self%replaying = .false.
            self%reversed = .false.
         end subroutine traj_replay_end

         integer function traj_step_of(self, n, reverse) result(m)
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

         integer function traj_state_of(self, n, reverse) result(k)
      !! State k installed by replay step n: direct state m (u(t_{m-1})),
      !! adjoint state m+1 (u(t_m)), with m = step_of(n).
            class(nek_trajectory), intent(in) :: self
            integer, intent(in) :: n
            logical, optional, intent(in) :: reverse
            logical :: rev
            rev = optval(reverse, self%reversed)
            k = self%step_of(n, rev)
            if (rev) k = k + 1
         end function traj_state_of

         subroutine traj_replay_hook(self, reverse)
      !! Called by replay_start. No-op; an extension may prefetch.
            class(nek_trajectory), intent(inout) :: self
            logical, intent(in) :: reverse
         end subroutine traj_replay_hook

      !====================================================================
      !     TRAJECTORY: QUERIES AND HOUSEKEEPING
      !====================================================================

         integer function traj_nsteps(self) result(n)
            class(nek_trajectory), intent(in) :: self
            n = self%grid%n
         end function traj_nsteps

         real(dp) function traj_get_period(self) result(tt)
            class(nek_trajectory), intent(in) :: self
            tt = self%period
         end function traj_get_period

         logical function traj_matches(self, x, period) result(ok)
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

         subroutine traj_clear(self)
      !! Drop the recording and its storage. The configuration is kept.
            class(nek_trajectory), intent(inout) :: self
            call self%replay_end()
            call self%release()
            if (allocated(self%x_tag)) deallocate (self%x_tag)
            if (allocated(self%grid%dts)) call self%grid%reset()
            self%nstates = 0
            self%recording = .false.
            self%pending = .false.
            self%is_ready = .false.
         end subroutine traj_clear

         subroutine traj_summary(self)
      !! One block of log lines about the current recording.
            class(nek_trajectory), intent(in) :: self
            character(len=*), parameter :: this_procedure = 'traj_summary'
            character(len=256) :: msg
            write (msg, '(A,A,A)') trim(self%label), ': ', trim(self%fields%describe())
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
      !     THE NONLINEAR TIME LOOP OVER ONE PERIOD
      !====================================================================

         subroutine run_period(period, advance, traj, n_land, land_factor, nsteps_run)
      !! Integrate from time = 0 to time = period with the time-step mode set by
      !! the last setup_nonlinear_solver call, recording into traj if present.
      !!
      !!    fixed dt (param(12) < 0)     nsteps steps of dt. Only if nsteps*dt = T:
      !!                                 otherwise a clean stop BEFORE the run
      !!                                 (recompute_dt = .false. with a dt that
      !!                                 does not divide T).
      !!    variable dt (param(12) > 0)  CFL-driven steps; once T - time <=
      !!                                 land_factor*dt, the remainder is split
      !!                                 into n_land equal steps that end exactly
      !!                                 at T. The landing steps are kept out of
      !!                                 the dt statistics.
      !!
      !! The landing consumes exactly n_land steps by construction instead of
      !! leaving the end to setdt: n_land equal steps add up to T only in exact
      !! arithmetic, and a shortfall of one ulp would cost a whole extra step.
      !! param(12) is restored on exit. Nek's nsteps is set to the steps taken.
      !! The caller sets the initial condition and calls traj%begin before and
      !! traj%finish after this routine.
            real(dp), intent(in) :: period
            procedure(nek_stepper) :: advance
      !! nek_advance, or a variant of it.
            class(nek_trajectory), optional, intent(inout) :: traj
            integer, optional, intent(in) :: n_land
      !! Default bf_n_land_default.
            real(dp), optional, intent(in) :: land_factor
      !! Default bf_land_factor_default.
            integer, optional, intent(out) :: nsteps_run
      ! internal
            character(len=*), parameter :: this_procedure = 'run_period'
            character(len=256) :: msg
            real(dp) :: p12, terr, trem, dtland, lf
            integer :: nl, iland
            logical :: rec, landing

            if (period <= 0.0_dp) call nek_stop_error('The period must be positive.',
     &         this_module, this_procedure)
            rec = present(traj)
            p12 = param(12)

            if (p12 < 0.0_dp) then
      ! ---- fixed dt
               terr = abs(nsteps*dt - period)
               if (nsteps < 1 .or. terr > bf_grid_rtol*max(1.0_dp, period)) then
                  write (msg, '(A,ES15.8,A,I0,A,ES15.8,A,ES15.8)') 'Fixed dt = ', dt, ': ', nsteps,
     &               ' steps span ', nsteps*dt, ', not T = ', period
                  call nek_log_message(msg, this_module, this_procedure)
                  call nek_stop_error('A fixed time step must divide the period. Use '//
     &               'recompute_dt = .true. (dt = T/nsteps) or a variable time step.',
     &               this_module, this_procedure)
               end if
               time = 0.0_dp
               do istep = 1, nsteps
                  if (rec) call traj%before_step()
                  call advance()
                  if (rec) call traj%after_step()
               end do
               if (present(nsteps_run)) nsteps_run = nsteps
            else
      ! ---- variable dt, landing on T
               nl = optval(n_land, bf_n_land_default)
               lf = optval(land_factor, bf_land_factor_default)
               if (nl < 1 .or. lf <= 0.0_dp) call nek_stop_error('n_land >= 1 and '//
     &            'land_factor > 0 required.', this_module, this_procedure)
               time = 0.0_dp
               istep = 0
               landing = .false.
               iland = 0
               do
                  istep = istep + 1
                  if (.not. landing .and. istep > 2) then
                     trem = period - time
                     if (trem <= lf*dt) then
                        landing = .true.
                        dtland = trem/real(nl, dp)
                        param(12) = -dtland
                        write (msg, '(A,I0,A,ES15.8,A,ES15.8,A)') 'Landing over ', nl,
     &                     ' steps: dt = ', dtland, ' (was ', dt, ')'
                        call nek_log_debug(msg, this_module, this_procedure)
                     end if
                  end if
                  if (rec) call traj%before_step()
                  call advance()
                  if (rec) call traj%after_step(count_stats=.not. landing)
                  if (landing) then
                     iland = iland + 1
                     if (iland == nl) exit
                  else if (lastep /= 0) then
                     exit   ! safety net: Nek ended the run before the landing
                  end if
               end do
               nsteps = istep
               if (present(nsteps_run)) nsteps_run = istep
               write (msg, '(A,I0,A,ES12.5)') 'Ran ', istep, ' steps, T - time = ', period - time
               call nek_log_debug(msg, this_module, this_procedure)
            end if
            param(12) = p12
         end subroutine run_period

      end module neklab_trajectory