      module neklab_2Dh_systems
      !! Nonlinear systems of the 2Dh package, for the Newton-Krylov solvers of
      !! LightKrylov. Declarations only; the code is in the submodules.
      !!
      !!    nek_system_2Dh_axisym / nek_jacobian_2Dh_axisym    fixed_point_2Dh_axisym
      !!    nek_system_upo_2Dh    / nek_jacobian_upo_2Dh       periodic_orbit_2Dh
      !!
      !! One map, the steady map of the axisymmetric 2Dh equations,
      !!
      !!    F(X) = phi_T(X) - X,     J dx = [exp(T A(X)) - I] dx      (alpha = 0),
      !!
      !! over T = param(10), with the real alpha = 0 linearisation (lpert = 1),
      !! at a fixed time step. The origin's separate torus pair (time step
      !! recomputed) was removed 2026-12-18: torus cases use this pair too.
      !! The timer rows of the 2Dh CSV channel are no-ops unless timing is on.
      !!
      !! Settings (sys%init, set_option): defaults are the origin's, so a case
      !! that never calls init gets the origin numbers (init is then called
      !! with the defaults at the first evaluation). The system copies its
      !! settings to its Jacobian at every evaluation (sync_jacobian).
      !!
      !!    cfl_limit           CFL target                          0.4
      !!    newton_tol_factor   Nek tolerances = factor*atol        0.1
      !!    recompute_dt        steady: dt from the CFL of X        .false. (fixed dt of the .par)
      !!    baseflow_mode       orbit: BF_SNAPSHOT or BF_FOURIER    BF_SNAPSHOT
      !!    fourier_kmax/_tol   orbit, BF_FOURIER                   core defaults
      !!    bf_mem_budget_mb, bf_disk_max_gb, bf_ignore_disk_limit  core defaults
      !!
      !! The steady Jacobian keeps restart fields when the vectors carry restart
      !! storage (init(use_rst=.true.)), as the core Jacobians do.
      !!
      !! Pulsatile orbit (periodic_orbit_2Dh): nek_system_upo_2Dh /
      !! nek_jacobian_upo_2Dh. F(X) = phi_T(X) - X over the forcing period
      !! T = t2Dh%get_period(), variable time step, landing on T. The residual
      !! records the trajectory (core neklab_trajectory, snapshot storage, w in
      !! t(:,1) recorded as scalar 1) and closes the flow-rate accumulation of
      !! t2Dh; the Jacobian replays it. Non-autonomous: no phase condition, no
      !! unknown period, plain nek_dvector. The adjoint (rmatvec) replays the
      !! orbit backwards (2026-12-18, phase 5).
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_vector_rdp
         use LightKrylov, only: abstract_system_rdp, abstract_jacobian_linop_rdp
         use neklab_logging, only: type_error, nek_stop_error, nek_log_message, nek_log_debug,
     &                             nek_log_warning, set_option, SRC_DEFAULT
         use neklab_vectors, only: nek_dvector
         use neklab_utils, only: nek2vec, vec2nek, abs_vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver
         use neklab_trajectory, only: nek_trajectory, run_period, nek_snapshot_trajectory,
     &                                nek_fourier_trajectory, BF_SNAPSHOT, BF_FOURIER,
     &                                bf_mem_budget_mb_default, bf_disk_max_gb_default,
     &                                bf_fourier_kmax_default, bf_fourier_tol_default
         use neklab_2Dh_stepper, only: nek_advance_2Dh_axisym, nek_advance_2Dh_axisym_nl
         use neklab_timing, only: neklab_timer_start, neklab_timer_stop, neklab_timer_dump,
     &                            t_axisym_nl_step, t_close_mflow
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_2Dh_systems'

         integer, parameter, public :: upo_2Dh_nsteps_min = 50
      !! A pulsatile orbit resolved by fewer steps is refused (origin:
      !! bf_init(min_steps=50) in unsteady_flowrate_newton).

      !--------------------------------------------------------------
      !-----     SETTINGS                                       -----
      !--------------------------------------------------------------

         type, public :: nek_2Dh_system_settings
      !! Set by sys%init (set_option); 0 / .false. means "not set yet".
            real(dp) :: cfl_limit = 0.0_dp
            real(dp) :: period = 0.0_dp
            real(dp) :: newton_tol_factor = 0.0_dp
            logical  :: recompute_dt = .false.
            integer  :: baseflow_mode = BF_SNAPSHOT
            integer  :: fourier_kmax = 0
            real(dp) :: fourier_tol = 0.0_dp
            real(dp) :: bf_mem_budget_mb = 0.0_dp
            real(dp) :: bf_disk_max_gb = 0.0_dp
            logical  :: bf_ignore_disk_limit = .false.
            logical  :: verbose = .false.
            integer  :: bf_stamp = 0
      !! Bumped by init: the orbit storage is rebuilt at the next evaluation.
            logical :: is_set = .false.
         end type nek_2Dh_system_settings

         real(dp), parameter, public :: cfl_2Dh_system_default = 0.4_dp
         real(dp), parameter, public :: newton_tol_factor_2Dh_default = 0.1_dp

      !--------------------------------------------------------------
      !-----     STEADY 2Dh, AXISYMMETRIC                       -----
      !--------------------------------------------------------------

         type, extends(abstract_system_rdp), public :: nek_system_2Dh_axisym
            type(nek_2Dh_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_nek_system_2Dh_axisym
            procedure, pass(self), public :: response => nonlinear_map_2Dh_axisym
            procedure, pass(self), public :: sync_jacobian => sync_jacobian_2Dh_axisym
         end type nek_system_2Dh_axisym

         type, extends(abstract_jacobian_linop_rdp), public :: nek_jacobian_2Dh_axisym
            type(nek_2Dh_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: matvec => jac_direct_map_2Dh_axisym
            procedure, pass(self), public :: rmatvec => jac_adjoint_map_2Dh_axisym
         end type nek_jacobian_2Dh_axisym

         interface
      ! fixed_point_2Dh_axisym.f90
            module subroutine init_nek_system_2Dh_axisym(self, cfl_limit, newton_tol_factor, recompute_dt)
               class(nek_system_2Dh_axisym), intent(inout) :: self
               real(dp), optional, intent(in) :: cfl_limit
      !! CFL target [0.4]; with recompute_dt it sets dt, otherwise it is checked.
               real(dp), optional, intent(in) :: newton_tol_factor
      !! Nek tolerances of an evaluation = newton_tol_factor*atol [0.1].
               logical, optional, intent(in) :: recompute_dt
      !! .false. [default]: the time step of the .par; .true.: from the CFL
      !! target and the state X (the removed torus pair of the origin).
            end subroutine

            module subroutine sync_jacobian_2Dh_axisym(self)
               class(nek_system_2Dh_axisym), intent(inout) :: self
            end subroutine

            module subroutine nonlinear_map_2Dh_axisym(self, vec_in, vec_out, atol)
               class(nek_system_2Dh_axisym), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine

            module subroutine jac_direct_map_2Dh_axisym(self, vec_in, vec_out)
               class(nek_jacobian_2Dh_axisym), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine jac_adjoint_map_2Dh_axisym(self, vec_in, vec_out)
               class(nek_jacobian_2Dh_axisym), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
         end interface

      !--------------------------------------------------------------
      !-----     PULSATILE 2Dh ORBIT (TORUS)                    -----
      !--------------------------------------------------------------

         type, extends(abstract_system_rdp), public :: nek_system_upo_2Dh
            type(nek_2Dh_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_nek_system_upo_2Dh
            procedure, pass(self), public :: response => nonlinear_map_upo_2Dh
            procedure, pass(self), public :: sync_jacobian => sync_jacobian_upo_2Dh
         end type nek_system_upo_2Dh

         type, extends(abstract_jacobian_linop_rdp), public :: nek_jacobian_upo_2Dh
            class(nek_trajectory), allocatable :: orbit
      !! Trajectory recorded by the last residual evaluation (built at the
      !! first one). Read-only for callers: nsteps(), summary(), grid.
            type(nek_2Dh_system_settings), private :: opts
            integer, private :: bf_stamp = -1
      !! opts%bf_stamp the storage was built for.
         contains
            private
            procedure, pass(self), public :: matvec => jac_direct_map_upo_2Dh
            procedure, pass(self), public :: rmatvec => jac_adjoint_map_upo_2Dh
         end type nek_jacobian_upo_2Dh

         interface
      ! periodic_orbit_2Dh.f90
            module subroutine init_nek_system_upo_2Dh(self, cfl_limit, period, newton_tol_factor,
     &                                                baseflow_mode, fourier_kmax, fourier_tol,
     &                                                bf_mem_budget_mb, bf_disk_max_gb,
     &                                                bf_ignore_disk_limit, verbose)
               class(nek_system_upo_2Dh), intent(inout) :: self
               real(dp), optional, intent(in) :: cfl_limit
      !! CFL target of the variable time step [0.4].
               real(dp), optional, intent(in) :: period
      !! Forcing period of the orbit (default: param(10))
               real(dp), optional, intent(in) :: newton_tol_factor
      !! Nek tolerances = newton_tol_factor*atol [0.1].
               integer, optional, intent(in) :: baseflow_mode
      !! Storage of the recorded orbit: BF_SNAPSHOT [default] or BF_FOURIER.
               integer, optional, intent(in) :: fourier_kmax
               real(dp), optional, intent(in) :: fourier_tol
      !! BF_FOURIER: harmonics accumulated, relative truncation error.
               real(dp), optional, intent(in) :: bf_mem_budget_mb
               real(dp), optional, intent(in) :: bf_disk_max_gb
               logical, optional, intent(in) :: bf_ignore_disk_limit
      !! BF_SNAPSHOT: memory per rank, scratch-file limit (core defaults).
               logical, optional, intent(in) :: verbose
      !! BF_FOURIER: log the energy of every harmonic.
            end subroutine

            module subroutine sync_jacobian_upo_2Dh(self)
               class(nek_system_upo_2Dh), intent(inout) :: self
            end subroutine

            module subroutine nonlinear_map_upo_2Dh(self, vec_in, vec_out, atol)
               class(nek_system_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine

            module subroutine jac_direct_map_upo_2Dh(self, vec_in, vec_out)
               class(nek_jacobian_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine jac_adjoint_map_upo_2Dh(self, vec_in, vec_out)
               class(nek_jacobian_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
         end interface

      end module neklab_2Dh_systems
