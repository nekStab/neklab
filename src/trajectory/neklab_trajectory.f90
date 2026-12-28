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
      !!    nek_fourier_trajectory    a truncated Fourier series of the states;
      !!                              the coefficients can also be given
      !!                              directly (set_cos, set_sin)
      !!
      !! The three types of this module:
      !!
      !!    nek_time_grid     the time steps dt_1 .. dt_N and the times t_0 .. t_N
      !!    nek_state_buffer  a set of states: vxyz(:,:,j) and t(:,:,j)
      !!    nek_trajectory    abstract: recording, replay, bookkeeping
      !!
      !! The fields are always arguments (vx, vy, vz, t): the Nek arrays, or
      !! others of the same shape. Pressure is not stored: the linearised solver
      !! does not read it.
      !!
      !!--------------------------------------------------------------------
      !! RECORDING
      !!--------------------------------------------------------------------
      !!
      !! The module stores what it is given. It never integrates the base flow:
      !! only the case knows what a step is (forcing, flow rate control, other
      !! stepper). The time loop belongs to the caller:
      !!
      !!    call traj%begin(period, vx, vy, vz, t)       ! the state u(0)
      !!    do                                           ! N steps
      !!       ...                                       ! one step of the base flow
      !!       call traj%record(dt, vx, vy, vz, t)       ! state after the step, its dt
      !!    end do
      !!    call traj%finish(x0)                         ! checks sum(dt) = T
      !!
      !! nek_upo_system does this in its response.
      !!
      !! Record AFTER the step: Nek sets dt inside nek_advance, before the step
      !! it still has the previous value. States are numbered k = 1 .. N+1,
      !! state k = u(t_{k-1}). State k is also the state that enters step k: if
      !! the fields are changed between two steps, do it before record.
      !!
      !! begin / finish cannot tell whether the orbit is right. closure() says
      !! whether it is periodic, fluctuation() whether it depends on time.
      !!
      !!--------------------------------------------------------------------
      !! REPLAY (linearised runs)
      !!--------------------------------------------------------------------
      !!
      !!    call traj%replay_start(reverse)
      !!    do n = 1, traj%get_nsteps()
      !!       call traj%set_state(n, vx, vy, vz, t)   ! base flow + forced dt of step n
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
      !! get_state(k, ...) only reads state k. It needs no replay and changes
      !! nothing else in Nek.
      !!
      !!--------------------------------------------------------------------
      !! LAYOUT
      !!--------------------------------------------------------------------
      !!
      !! This module holds the declarations only: constants, types and the
      !! interfaces of their procedures. The code is in the submodules
      !!
      !!    base_trajectory      time grid, state buffer, abstract trajectory
      !!    snapshot_trajectory  nek_snapshot_trajectory
      !!    fourier_trajectory   nek_fourier_trajectory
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
      !-----     STATE BUFFER                                         -----
      !--------------------------------------------------------------------

         type, public :: nek_state_buffer
      !! A set of base-flow states j = lbound .. ubound:
      !!
      !!    vxyz(:, 1:ndim, j)     vx, vy [, vz]
      !!    t(:, 1:nscal, j)       temperature and further scalars
      !!
      !! The size is that of the mesh of this rank, not lelv / lelt. Without
      !! scalars t has size zero.
            integer :: ndim = 0
      !! Velocity components: 2 or 3.
            integer :: nscal = 0
      !! Scalars, the first nscal of t(:,:,:,:,i). 1: temperature.
            integer :: nv = 0
      !! Points of the velocity mesh, lx1*ly1*lz1*nelv.
            integer :: nt = 0
      !! Points of the temperature mesh, lx1*ly1*lz1*nelt.
            real(dp), allocatable :: vxyz(:, :, :)
            real(dp), allocatable :: t(:, :, :)
         contains
            procedure, pass(self), public :: alloc => buf_alloc
            procedure, pass(self), public :: resize => buf_resize
            procedure, pass(self), public :: free => buf_free
            procedure, pass(self), public :: is_alloc => buf_is_alloc
            procedure, pass(self), public :: last => buf_last
            procedure, pass(self), public :: put => buf_put
            procedure, pass(self), public :: get => buf_get
            procedure, pass(self), public :: zero => buf_zero
            procedure, pass(self), public :: axpy => buf_axpy
            procedure, pass(self), public :: energy => buf_energy
            procedure, pass(self), public :: outpost => buf_outpost
         end type nek_state_buffer

      !--------------------------------------------------------------------
      !-----     ABSTRACT TRAJECTORY                                  -----
      !--------------------------------------------------------------------

         type, abstract, public :: nek_trajectory
      !! Components are public so that extensions in other modules (2Dh) can
      !! reach them. Treat them as read-only outside an extension.
            character(len=32) :: label = 'trajectory'
            type(nek_time_grid) :: grid
            integer :: nscal = 0
      !! Scalars recorded with the velocity (0: none, 1: temperature).
            integer :: nloc = 0
      !! Length of one state on this rank.
            integer :: nmax = 0
      !! Largest nloc over all ranks: sizes the budget, so every rank holds the
      !! same number of states.
            real(dp) :: period = 0.0_dp
      !! Horizon of the recording (the period of the orbit).
            real(dp) :: mem_budget_mb = bf_mem_budget_mb_default
      !! Memory budget per rank for the stored states [MB].
            integer :: nstates = 0
      !! States recorded so far: N+1 once finished.
            class(abstract_vector_rdp), allocatable :: x_tag
      !! The state the recording started from (Newton iterate).
            logical :: recording = .false.
            logical :: is_ready = .false.
            logical :: replaying = .false.
            logical :: reversed = .false.
            real(dp) :: p12_save = 0.0_dp
         contains
            private
      ! configuration
            procedure, pass(self), public :: init_base => traj_init_base
            procedure, pass(self), public :: budget_states => traj_budget_states
            procedure, pass(self), public :: state_bytes => traj_state_bytes
            procedure, pass(self), public :: describe => traj_describe
      ! recording
            procedure, pass(self), public :: begin => traj_begin
            procedure, pass(self), public :: record => traj_record
            procedure, pass(self), public :: finish => traj_finish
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
            procedure, pass(self), public :: closure => traj_closure
      ! hook, no-op by default: an extension may prefetch storage
            procedure, pass(self), public :: replay_hook => traj_replay_hook
      ! storage, provided by the extensions
            procedure(traj_rec_init),   pass(self), deferred, public :: rec_init
            procedure(traj_rec_sample), pass(self), deferred, public :: rec_sample
            procedure(traj_rec_close),  pass(self), deferred, public :: rec_close
            procedure(traj_get_state),  pass(self), deferred, public :: get_state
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

            subroutine traj_rec_sample(self, k, vx_, vy_, vz_, t_)
      !! Store state k = u(t_{k-1}), k = 1 .. N+1. The time grid already holds
      !! t_{k-1}.
               import :: nek_trajectory, dp
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine traj_rec_sample

            subroutine traj_rec_close(self)
      !! All N+1 states have been sampled and the time grid is closed.
               import :: nek_trajectory
               class(nek_trajectory), intent(inout) :: self
            end subroutine traj_rec_close

            subroutine traj_get_state(self, k, vx_, vy_, vz_, t_)
      !! Put state k = u(t_{k-1}), k = 1 .. N+1, into the fields given. What is
      !! not stored is left as it is: vz_ in 2D, t_ without scalars.
               import :: nek_trajectory, dp
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine traj_get_state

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
            type(nek_state_buffer) :: buf
      !! The resident chunk: state k in slot slot_of(k).
         contains
      ! Mandatory TBP
            procedure, pass(self), public :: init => snap_init
            procedure, pass(self), public :: rec_init => snap_rec_init
            procedure, pass(self), public :: rec_sample => snap_rec_sample
            procedure, pass(self), public :: rec_close => snap_rec_close
            procedure, pass(self), public :: get_state => snap_get_state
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
            type(nek_state_buffer) :: a, b
      !! Cosine and sine coefficients: states 0:kmax, then 0:nk.
            logical :: has_jump = .false.
            type(nek_state_buffer) :: jump
      !! State 1: u(T) - u(0), state 2: u'(T) - u'(0). Recorded series only.
            real(dp), allocatable :: energy(:)
            type(nek_state_buffer) :: scr
      !! One state, scratch of reconstruct.
            logical :: in_series = .false.
      !! Between begin_series and close_series.
      ! sampling
            type(nek_state_buffer) :: win
      !! States 0:nwin-1: sample i in slot mod(i, nwin).
            real(dp), allocatable :: wc(:, :), ws(:, :)
      !! (0:kmax, 0:nwin-1): quadrature weights collected per sample.
            type(nek_state_buffer) :: ustart
      !! States 0:nstart-1: first samples.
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
            procedure, pass(self), public :: get_state => fourier_get_state
            procedure, pass(self), public :: release => fourier_release
            procedure, pass(self), public :: outpost => fourier_outpost
      ! Additional helpers
            procedure, pass(self), public :: reconstruct => fourier_reconstruct
      ! Coefficients given instead of recorded
            procedure, pass(self), public :: begin_series => fourier_begin_series
            procedure, pass(self), public :: set_cos => fourier_set_cos
            procedure, pass(self), public :: set_sin => fourier_set_sin
            procedure, pass(self), public :: close_series => fourier_close_series
         end type nek_fourier_trajectory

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

            module subroutine buf_alloc(self, nscal, lb, ub)
               class(nek_state_buffer), intent(inout) :: self
               integer, intent(in) :: nscal
               integer, intent(in) :: lb, ub
            end subroutine buf_alloc

            module subroutine buf_resize(self, ub, nkeep)
               class(nek_state_buffer), intent(inout) :: self
               integer, intent(in) :: ub
               integer, intent(in) :: nkeep
            end subroutine buf_resize

            module subroutine buf_free(self)
               class(nek_state_buffer), intent(inout) :: self
            end subroutine buf_free

            logical module function buf_is_alloc(self) result(yes)
               class(nek_state_buffer), intent(in) :: self
            end function buf_is_alloc

            integer module function buf_last(self) result(ub)
               class(nek_state_buffer), intent(in) :: self
            end function buf_last

            module subroutine buf_put(self, j, vx_, vy_, vz_, t_)
               class(nek_state_buffer), intent(inout) :: self
               integer, intent(in) :: j
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine buf_put

            module subroutine buf_get(self, j, vx_, vy_, vz_, t_)
               class(nek_state_buffer), intent(in) :: self
               integer, intent(in) :: j
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine buf_get

            module subroutine buf_zero(self)
               class(nek_state_buffer), intent(inout) :: self
            end subroutine buf_zero

            module subroutine buf_axpy(self, j, alpha, other, i)
               class(nek_state_buffer), intent(inout) :: self
               integer, intent(in) :: j
               real(dp), intent(in) :: alpha
               type(nek_state_buffer), intent(in) :: other
               integer, intent(in) :: i
            end subroutine buf_axpy

            real(dp) module function buf_energy(self, j, other, i) result(e)
               class(nek_state_buffer), intent(in) :: self
               integer, intent(in) :: j
               type(nek_state_buffer), optional, intent(in) :: other
               integer, optional, intent(in) :: i
            end function buf_energy

            module subroutine buf_outpost(self, j, prefix)
               class(nek_state_buffer), intent(in) :: self
               integer, intent(in) :: j
               character(len=3), intent(in) :: prefix
            end subroutine buf_outpost

            module subroutine traj_init_base(self, label, nscal, mem_budget_mb)
               class(nek_trajectory), intent(inout) :: self
               character(len=*), intent(in) :: label
               integer, optional, intent(in) :: nscal
               real(dp), optional, intent(in) :: mem_budget_mb
            end subroutine traj_init_base

            integer module function traj_budget_states(self) result(n)
               class(nek_trajectory), intent(in) :: self
            end function traj_budget_states

            real(dp) module function traj_state_bytes(self) result(b)
               class(nek_trajectory), intent(in) :: self
            end function traj_state_bytes

            module function traj_describe(self) result(str)
               class(nek_trajectory), intent(in) :: self
               character(len=128) :: str
            end function traj_describe

            module subroutine traj_begin(self, period, vx_, vy_, vz_, t_, nsteps_estimate)
               class(nek_trajectory), intent(inout) :: self
               real(dp), intent(in) :: period
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
               integer, optional, intent(in) :: nsteps_estimate
            end subroutine traj_begin

            module subroutine traj_record(self, dtk, vx_, vy_, vz_, t_, count_stats)
               class(nek_trajectory), intent(inout) :: self
               real(dp), intent(in) :: dtk
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
               logical, optional, intent(in) :: count_stats
            end subroutine traj_record

            module subroutine traj_finish(self, x0, strict)
               class(nek_trajectory), intent(inout) :: self
               class(abstract_vector_rdp), optional, intent(in) :: x0
               logical, optional, intent(in) :: strict
            end subroutine traj_finish

            module subroutine traj_replay_start(self, reverse)
               class(nek_trajectory), intent(inout) :: self
               logical, optional, intent(in) :: reverse
            end subroutine traj_replay_start

            module subroutine traj_set_state(self, n, vx_, vy_, vz_, t_)
               class(nek_trajectory), intent(inout) :: self
               integer, intent(in) :: n
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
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

            real(dp) module function traj_fluctuation(self, nsamples) result(fluct)
               class(nek_trajectory), intent(inout) :: self
               integer, optional, intent(in) :: nsamples
            end function traj_fluctuation

            real(dp) module function traj_closure(self) result(clo)
               class(nek_trajectory), intent(inout) :: self
            end function traj_closure
         end interface

      ! --> snapshot_trajectory.f90
         interface
            module subroutine snap_init(self, nscal, mem_budget_mb, disk_max_gb, ignore_disk_limit,
     &                        scratch_dir, stem)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, optional, intent(in) :: nscal
      !! Scalars recorded with the velocity: 0 (default) or 1 (temperature).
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

            module subroutine snap_rec_sample(self, k, vx_, vy_, vz_, t_)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine snap_rec_sample

            module subroutine snap_rec_close(self)
               class(nek_snapshot_trajectory), intent(inout) :: self
            end subroutine snap_rec_close

            module subroutine snap_get_state(self, k, vx_, vy_, vz_, t_)
               class(nek_snapshot_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine snap_get_state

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
            module subroutine fourier_init(self, kmax, tol, nscal, mem_budget_mb, verbose)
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
            end subroutine fourier_init

            module subroutine fourier_rec_init(self, nsteps_est)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: nsteps_est
            end subroutine fourier_rec_init

            module subroutine fourier_rec_sample(self, k, vx_, vy_, vz_, t_)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine fourier_rec_sample

            module subroutine fourier_rec_close(self)
               class(nek_fourier_trajectory), intent(inout) :: self
            end subroutine fourier_rec_close

            module subroutine fourier_get_state(self, k, vx_, vy_, vz_, t_)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine fourier_get_state

            module subroutine fourier_reconstruct(self, tr, vx_, vy_, vz_, t_)
               class(nek_fourier_trajectory), intent(inout) :: self
               real(dp), intent(in) :: tr
               real(dp), intent(inout) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine fourier_reconstruct

            module subroutine fourier_begin_series(self, period)
               class(nek_fourier_trajectory), intent(inout) :: self
               real(dp), intent(in) :: period
            end subroutine fourier_begin_series

            module subroutine fourier_set_cos(self, k, vx_, vy_, vz_, t_)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine fourier_set_cos

            module subroutine fourier_set_sin(self, k, vx_, vy_, vz_, t_)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, intent(in) :: k
               real(dp), intent(in) :: vx_(*), vy_(*), vz_(*), t_(*)
            end subroutine fourier_set_sin

            module subroutine fourier_close_series(self, nsteps, dt_bf, cfl_limit)
               class(nek_fourier_trajectory), intent(inout) :: self
               integer, optional, intent(in) :: nsteps
               real(dp), optional, intent(in) :: dt_bf
               real(dp), optional, intent(in) :: cfl_limit
            end subroutine fourier_close_series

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
