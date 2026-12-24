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
      !!    nek_analytical_trajectory a routine that returns the state at time t
      !!                              (nothing is recorded: init replaces it)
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
      !!    do n = 1, traj%get_nsteps()
      !!       call traj%set_state(n)              ! base flow + forced dt of step n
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
      !! set_state forces the step size through param(12) = -dt_m; setdt then
      !! takes |param(12)| on every step. replay_end puts param(12) back.
      !! The base-flow lag levels (vxlag, tlag) are not set: the linearised
      !! solver does not read them.
      !!
      !!--------------------------------------------------------------------
      !! LAYOUT
      !!--------------------------------------------------------------------
      !!
      !! This module holds the declarations only: constants, types and the
      !! interfaces of their procedures. The code is in the submodules
      !!
      !!    base_trajectory      time grid, field set, abstract trajectory
      !!    snapshot_trajectory  nek_snapshot_trajectory
      !!    fourier_trajectory   nek_fourier_trajectory
      !!    analytical_trajectory nek_analytical_trajectory
      !!
      !! A storage strategy outside core (e.g. the 2Dh orbit files) extends
      !! nek_trajectory in a module of its own: a submodule cannot declare a
      !! new type.
         use LightKrylov, only: dp, abstract_vector_rdp
         implicit none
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

      ! Snapshot storage
         real(dp), parameter, public :: bf_disk_max_gb_default = 100.0_dp
      !! Default limit on the scratch files of one recording, all ranks [GB].

      ! Fourier storage
         integer, parameter, public :: bf_fourier_kmax_default = 32
         real(dp), parameter, public :: bf_fourier_tol_default = 1.0e-8_dp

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
            procedure, pass(self), public :: get_nsteps => grid_get_nsteps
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
            procedure, pass(self), public :: record_fields => traj_record_fields
            procedure, pass(self), public :: record_dt => traj_record_dt
            procedure, pass(self), public :: finish => traj_finish
            procedure, pass(self), public :: record_period => traj_record_period
      ! replay
            procedure, pass(self), public :: replay_start => traj_replay_start
            procedure, pass(self), public :: set_state => traj_set_state
            procedure, pass(self), public :: replay_end => traj_replay_end
            procedure, pass(self), public :: step_of => traj_step_of
            procedure, pass(self), public :: state_of => traj_state_of
      ! queries and housekeeping
            procedure, pass(self), public :: get_nsteps => traj_nsteps
            procedure, pass(self), public :: get_period => traj_get_period
            procedure, pass(self), public :: matches => traj_matches
            procedure, pass(self), public :: check_landing => traj_check_landing
            procedure, pass(self), public :: clear => traj_clear
            procedure, pass(self), public :: summary => traj_summary
            procedure, pass(self), public :: fluctuation => traj_fluctuation
      ! hook, no-op by default: an extension may prefetch storage
            procedure, pass(self), public :: replay_hook => traj_replay_hook
      ! storage, provided by the extensions
            procedure(traj_rec_init),   pass(self), deferred, public :: rec_init
            procedure(traj_rec_sample), pass(self), deferred, public :: rec_sample
            procedure(traj_rec_close),  pass(self), deferred, public :: rec_close
            procedure(traj_state_at),   pass(self), deferred, public :: state_at
            procedure(traj_release),    pass(self), deferred, public :: release
            procedure(traj_outpost),    pass(self), deferred, public :: outpost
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

      !--------------------------------------------------------------------
      !-----     SNAPSHOT STORAGE                                     -----
      !--------------------------------------------------------------------

         type, extends(nek_trajectory), public :: nek_snapshot_trajectory
            integer :: lbuf = 0
      !! States per chunk (memory budget).
            integer :: ichunk = 0
      !! Chunk held in buf (0: none).
            integer :: nres = 0
      !! States held in buf.
            integer :: nchunk = 0
      !! Chunks of the current recording.
            integer :: nwritten = 0
      !! Highest chunk index on disk.
            integer :: nsteps_est = 0
            real(dp) :: ntot_glob = 0.0_dp
      !! Length of one state summed over all ranks.
            real(dp) :: written_gb = 0.0_dp
      !! Written by the current recording, all ranks.
            real(dp) :: disk_max_gb = bf_disk_max_gb_default
            logical :: ignore_disk_limit = .false.
            logical :: spill_logged = .false.
            character(len=128) :: stem = 'bf'
            character(len=256) :: scratch_dir = '.'
            real(dp), allocatable :: buf(:, :)
         contains
      ! Mandatory TBP
            procedure, pass(self), public :: init => snap_init
            procedure, pass(self), public :: rec_init => snap_rec_init
            procedure, pass(self), public :: rec_sample => snap_rec_sample
            procedure, pass(self), public :: rec_close => snap_rec_close
            procedure, pass(self), public :: state_at => snap_state_at
            procedure, pass(self), public :: release => snap_release
            procedure, pass(self), public :: outpost => snap_outpost
      ! Additional helpers
            procedure, pass(self), public :: chunk_of => snap_chunk_of
            procedure, pass(self), public :: slot_of => snap_slot_of
            procedure, pass(self), public :: chunk_file => snap_chunk_file
            procedure, pass(self), public :: disk_gb => snap_disk_gb
         end type nek_snapshot_trajectory

      !--------------------------------------------------------------------
      !-----     FOURIER STORAGE                                      -----
      !--------------------------------------------------------------------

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
      ! Mandatory TBP
            procedure, pass(self), public :: init => fourier_init
            procedure, pass(self), public :: rec_init => fourier_rec_init
            procedure, pass(self), public :: rec_sample => fourier_rec_sample
            procedure, pass(self), public :: rec_close => fourier_rec_close
            procedure, pass(self), public :: state_at => fourier_state_at
            procedure, pass(self), public :: release => fourier_release
            procedure, pass(self), public :: outpost => fourier_outpost
      ! Additional helpers
            procedure, pass(self), public :: reconstruct => fourier_reconstruct
         end type nek_fourier_trajectory

      !--------------------------------------------------------------------
      !-----     ANALYTICAL BASE FLOW                                 -----
      !--------------------------------------------------------------------

         type, extends(nek_trajectory), public :: nek_analytical_trajectory
      !! Base flow given by a routine instead of a recording: nothing is
      !! integrated or stored. Constant time step, set by init.
            procedure(nek_baseflow_at), pointer, nopass :: baseflow => null()
      !! Puts the base flow at a given time into vx, vy [, vz] [, t].
         contains
      ! Mandatory TBP
            procedure, pass(self), public :: init => analytical_init
            procedure, pass(self), public :: rec_init => analytical_rec_init
            procedure, pass(self), public :: rec_sample => analytical_rec_sample
            procedure, pass(self), public :: rec_close => analytical_rec_close
            procedure, pass(self), public :: state_at => analytical_state_at
            procedure, pass(self), public :: release => analytical_release
            procedure, pass(self), public :: outpost => analytical_outpost
         end type nek_analytical_trajectory

         abstract interface
            subroutine nek_baseflow_at(tbf)
      !! Set vx, vy [, vz] [, t(:,:,:,:,1)] to the base flow at time tbf, on
      !! the whole mesh, boundaries included. Must be periodic in tbf and solve
      !! the equations of the case: neither is checked.
               import :: dp
               real(dp), intent(in) :: tbf
            end subroutine nek_baseflow_at
         end interface
         public :: nek_baseflow_at

         public :: interval_weights, series_coefficients

      !--------------------------------------------------------------------
      !-----     INTERFACES OF THE SEPARATE MODULE PROCEDURES         -----
      !--------------------------------------------------------------------

      ! --> base_trajectory.f90
         interface
            module subroutine grid_reset(self)
               class(nek_time_grid), intent(inout) :: self
            end subroutine grid_reset

            module subroutine grid_push(self, dtk, count_stats)
               class(nek_time_grid), intent(inout) :: self
               real(dp), intent(in) :: dtk
               logical, optional, intent(in) :: count_stats
            end subroutine grid_push

            module subroutine grid_close(self, period, strict)
               class(nek_time_grid), intent(inout) :: self
               real(dp), optional, intent(in) :: period
               logical, optional, intent(in) :: strict
            end subroutine grid_close

            integer module function grid_get_nsteps(self) result(n)
               class(nek_time_grid), intent(in) :: self
            end function grid_get_nsteps

            real(dp) module function grid_get_dt(self, k) result(dtk)
               class(nek_time_grid), intent(in) :: self
               integer, intent(in) :: k
            end function grid_get_dt

            real(dp) module function grid_get_t(self, k) result(t_k)
               class(nek_time_grid), intent(in) :: self
               integer, intent(in) :: k
            end function grid_get_t

            real(dp) module function grid_duration(self) result(tt)
               class(nek_time_grid), intent(in) :: self
            end function grid_duration

            logical module function grid_is_uniform(self, rtol) result(yes)
               class(nek_time_grid), intent(in) :: self
               real(dp), optional, intent(in) :: rtol
            end function grid_is_uniform

            module subroutine grid_write_file(self, fname)
               class(nek_time_grid), intent(in) :: self
               character(len=*), intent(in) :: fname
            end subroutine grid_write_file

            module subroutine fs_init(self, scalars)
               class(nek_field_set), intent(inout) :: self
               integer, dimension(:), optional, intent(in) :: scalars
            end subroutine fs_init

            logical module function fs_is_set(self) result(yes)
               class(nek_field_set), intent(in) :: self
            end function fs_is_set

            module subroutine fs_gather(self, state)
               class(nek_field_set), intent(in) :: self
               real(dp), dimension(:), intent(out) :: state
            end subroutine fs_gather

            module subroutine fs_scatter(self, state)
               class(nek_field_set), intent(in) :: self
               real(dp), dimension(:), intent(in) :: state
            end subroutine fs_scatter

            real(dp) module function fs_energy(self, state) result(e)
               class(nek_field_set), intent(in) :: self
               real(dp), dimension(:), intent(in) :: state
            end function fs_energy

            real(dp) module function fs_state_bytes(self) result(b)
               class(nek_field_set), intent(in) :: self
            end function fs_state_bytes

            module function fs_describe(self) result(str)
               class(nek_field_set), intent(in) :: self
               character(len=128) :: str
            end function fs_describe

            module subroutine traj_init_base(self, label, scalars, mem_budget_mb)
               class(nek_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: label
               integer, dimension(:), optional, intent(in) :: scalars
               real(dp), optional, intent(in) :: mem_budget_mb
            end subroutine traj_init_base

            integer module function traj_budget_states(self) result(n)
               class(nek_trajectory), intent(in) :: self
            end function traj_budget_states

            module subroutine traj_begin(self, period, nsteps_estimate)
               class(nek_trajectory), intent(inout) :: self
               real(dp), intent(in) :: period
               integer, optional, intent(in) :: nsteps_estimate
            end subroutine traj_begin

            module subroutine traj_record_fields(self)
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_record_fields

            module subroutine traj_record_dt(self, count_stats)
               class(nek_trajectory), intent(inout) :: self
               logical, optional, intent(in) :: count_stats
            end subroutine traj_record_dt

            module subroutine traj_finish(self, x0, strict)
               class(nek_trajectory), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: x0
               logical, optional, intent(in) :: strict
            end subroutine traj_finish

            module subroutine traj_replay_start(self, reverse)
               class(nek_trajectory), intent(inout) :: self
               logical, optional, intent(in) :: reverse
            end subroutine traj_replay_start

            module subroutine traj_set_state(self, n)
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: n
            end subroutine traj_set_state

            module subroutine traj_replay_end(self)
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_replay_end

            integer module function traj_step_of(self, n, reverse) result(m)
               class(nek_trajectory), intent(in) :: self
               integer, intent(in) :: n
               logical, optional, intent(in) :: reverse
            end function traj_step_of

            integer module function traj_state_of(self, n, reverse) result(k)
               class(nek_trajectory), intent(in) :: self
               integer, intent(in) :: n
               logical, optional, intent(in) :: reverse
            end function traj_state_of

            module subroutine traj_replay_hook(self, reverse)
               class(nek_trajectory), intent(inout) :: self
               logical, intent(in) :: reverse
            end subroutine traj_replay_hook

            integer module function traj_nsteps(self) result(n)
               class(nek_trajectory), intent(in) :: self
            end function traj_nsteps

            real(dp) module function traj_get_period(self) result(tt)
               class(nek_trajectory), intent(in) :: self
            end function traj_get_period

            logical module function traj_matches(self, x, period) result(ok)
               class(nek_trajectory), intent(in) :: self
               class(abstract_vector_rdp), intent(in) :: x
               real(dp), optional, intent(in) :: period
            end function traj_matches

            module subroutine traj_check_landing(self, dtland, landing, time, t_target, n_land, land_factor)
               class(nek_trajectory), intent(in) :: self
               real(dp), intent(out) :: dtland
               logical,  intent(out) :: landing
               real(dp), intent(in)  :: time
               real(dp), intent(in)  :: t_target
               integer , intent(in)  :: n_land
               real(dp), intent(in)  :: land_factor
            end subroutine traj_check_landing

            module subroutine traj_clear(self)
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_clear

            module subroutine traj_summary(self)
               class(nek_trajectory), intent(in) :: self
            end subroutine traj_summary

            module subroutine traj_record_period(self, x0, period, variable_dt, n_land, land_factor)
               class(nek_trajectory), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: x0
               real(dp), intent(in) :: period
               logical, intent(in) :: variable_dt
               integer, optional, intent(in) :: n_land
               real(dp), optional, intent(in) :: land_factor
            end subroutine traj_record_period

            real(dp) module function traj_fluctuation(self, nsamples) result(fluct)
               class(nek_trajectory), intent(inout) :: self
               integer, optional, intent(in) :: nsamples
            end function traj_fluctuation
         end interface

      ! --> analytical_trajectory.f90
         interface
            module subroutine analytical_init(self, baseflow, period, nsteps, dt_bf, cfl_limit, scalars)
               class(nek_analytical_trajectory), intent(inout) :: self
               procedure(nek_baseflow_at) :: baseflow
               real(dp), intent(in) :: period
               integer, optional, intent(in) :: nsteps
               real(dp), optional, intent(in) :: dt_bf
               real(dp), optional, intent(in) :: cfl_limit
               integer, dimension(:), optional, intent(in) :: scalars
            end subroutine analytical_init

            module subroutine analytical_rec_init(self, nsteps_est)
               class(nek_analytical_trajectory), intent(inout) :: self
               integer, intent(in) :: nsteps_est
            end subroutine analytical_rec_init

            module subroutine analytical_rec_sample(self, k, tk, state)
               class(nek_analytical_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(in) :: state
            end subroutine analytical_rec_sample

            module subroutine analytical_rec_close(self)
               class(nek_analytical_trajectory), intent(inout) :: self
            end subroutine analytical_rec_close

            module subroutine analytical_state_at(self, k, tk, state)
               class(nek_analytical_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(out) :: state
            end subroutine analytical_state_at

            module subroutine analytical_release(self)
               class(nek_analytical_trajectory), intent(inout) :: self
            end subroutine analytical_release

            module subroutine analytical_outpost(self, prefix)
               class(nek_analytical_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: prefix
            end subroutine analytical_outpost
         end interface

      ! --> snapshot_trajectory.f90
         interface
            module subroutine snap_init(self, scalars, mem_budget_mb, disk_max_gb, ignore_disk_limit,
     &                        scratch_dir, stem)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, dimension(:), optional, intent(in) :: scalars
      !! Scalar fields recorded with the velocity, e.g. [1] for temperature.
               real(dp), optional, intent(in) :: mem_budget_mb
      !! Memory budget per rank [MB], default bf_mem_budget_mb_default.
               real(dp), optional, intent(in) :: disk_max_gb
      !! Limit on the scratch files, all ranks [GB], default bf_disk_max_gb_default.
               logical, optional, intent(in) :: ignore_disk_limit
      !! Do not stop above disk_max_gb (default .false.).
               character(len=*), optional, intent(in) :: scratch_dir
      !! Directory of the scratch files, default the case directory.
               character(len=*), optional, intent(in) :: stem
      !! File stem, default 'bf_<session>'.
            end subroutine snap_init

            integer module function snap_chunk_of(self, k) result(c)
               class(nek_snapshot_trajectory), intent(in) :: self
               integer, intent(in) :: k
            end function snap_chunk_of

            integer module function snap_slot_of(self, k) result(j)
               class(nek_snapshot_trajectory), intent(in) :: self
               integer, intent(in) :: k
            end function snap_slot_of

            module function snap_chunk_file(self, c) result(fname)
               class(nek_snapshot_trajectory), intent(in) :: self
               integer, intent(in) :: c
               character(len=400) :: fname
            end function snap_chunk_file

            real(dp) module function snap_disk_gb(self, nst) result(gb)
               class(nek_snapshot_trajectory), intent(in) :: self
               integer, intent(in) :: nst
            end function snap_disk_gb

            module subroutine snap_rec_init(self, nsteps_est)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, intent(in) :: nsteps_est
            end subroutine snap_rec_init

            module subroutine snap_rec_sample(self, k, tk, state)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(in) :: state
            end subroutine snap_rec_sample

            module subroutine snap_rec_close(self)
               class(nek_snapshot_trajectory), intent(inout) :: self
            end subroutine snap_rec_close

            module subroutine snap_state_at(self, k, tk, state)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(out) :: state
            end subroutine snap_state_at

            module subroutine snap_release(self)
               class(nek_snapshot_trajectory), intent(inout) :: self
            end subroutine snap_release

            module subroutine snap_outpost(self, prefix)
               class(nek_snapshot_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: prefix
            end subroutine snap_outpost
         end interface

      ! --> fourier_trajectory.f90
         interface
            module subroutine fourier_init(self, kmax, tol, scalars, mem_budget_mb, verbose)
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
            end subroutine fourier_init

            module subroutine fourier_rec_init(self, nsteps_est)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: nsteps_est
            end subroutine fourier_rec_init

            module subroutine fourier_rec_sample(self, k, tk, state)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(in) :: state
            end subroutine fourier_rec_sample

            module subroutine fourier_rec_close(self)
               class(nek_fourier_trajectory), intent(inout) :: self
            end subroutine fourier_rec_close

            module subroutine fourier_state_at(self, k, tk, state)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: tk
               real(dp), dimension(:), intent(out) :: state
            end subroutine fourier_state_at

            module subroutine fourier_reconstruct(self, tr, state)
               class(nek_fourier_trajectory), intent(in) :: self
               real(dp), intent(in) :: tr
               real(dp), dimension(:), intent(out) :: state
            end subroutine fourier_reconstruct

            module subroutine fourier_release(self)
               class(nek_fourier_trajectory), intent(inout) :: self
            end subroutine fourier_release

            module subroutine fourier_outpost(self, prefix)
               class(nek_fourier_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: prefix
            end subroutine fourier_outpost

            module subroutine interval_weights(tn, ta, tb, om, kmax, wcos, wsin)
               real(dp), dimension(:), intent(in) :: tn
               real(dp), intent(in) :: ta, tb, om
               integer, intent(in) :: kmax
               real(dp), dimension(0:, :), intent(out) :: wcos, wsin
            end subroutine interval_weights

            module subroutine series_coefficients(tg, f, om, kmax, order, ca, cb)
               real(dp), dimension(0:), intent(in) :: tg, f
               real(dp), intent(in) :: om
               integer, intent(in) :: kmax, order
               real(dp), dimension(0:), intent(out) :: ca, cb
            end subroutine series_coefficients
         end interface

      end module neklab_trajectory
