      module neklab_2Dh_systems
      !! Nonlinear systems of the 2Dh package, for the Newton-Krylov solvers of
      !! LightKrylov. Declarations only; the code is in the submodules.
      !!
      !!    nek_system_2Dh_axisym / nek_jacobian_2Dh_axisym    fixed_point_2Dh_axisym
      !!    nek_system_torus_2Dh  / nek_jacobian_torus_2Dh     fixed_point_torus_2Dh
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
      !! Settings are those of the origin, hard-coded so that the results can
      !! be compared: CFL target 0.4, Nek tolerances 0.1*atol. The Jacobians run
      !! without restart storage.
      !!
      !! Pulsatile orbit (periodic_orbit_torus_2Dh): nek_system_torus_upo_2Dh /
      !! nek_jacobian_torus_upo_2Dh. F(X) = phi_T(X) - X over the forcing period
      !! T = t2Dh%get_period(), variable time step, landing on T. The residual
      !! records the trajectory (core neklab_trajectory, snapshot storage, w in
      !! t(:,1) recorded as scalar 1) and closes the flow-rate accumulation of
      !! t2Dh; the Jacobian replays it. Non-autonomous: no phase condition, no
      !! unknown period, plain nek_dvector.
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_vector_rdp
         use LightKrylov, only: abstract_system_rdp, abstract_jacobian_linop_rdp
         use neklab_logging, only: type_error, nek_stop_error, nek_log_message, nek_log_debug
         use neklab_vectors, only: nek_dvector
         use neklab_utils, only: nek2vec, vec2nek, abs_vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver
         use neklab_trajectory, only: nek_trajectory, run_period
         use neklab_snapshots, only: nek_snapshot_trajectory
         use neklab_t2Dh, only: t2Dh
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
      !-----     STEADY 2Dh, AXISYMMETRIC                       -----
      !--------------------------------------------------------------

         type, extends(abstract_system_rdp), public :: nek_system_2Dh_axisym
         contains
            private
            procedure, pass(self), public :: response => nonlinear_map_2Dh_axisym
         end type nek_system_2Dh_axisym

         type, extends(abstract_jacobian_linop_rdp), public :: nek_jacobian_2Dh_axisym
         contains
            private
            procedure, pass(self), public :: matvec => jac_direct_map_2Dh_axisym
            procedure, pass(self), public :: rmatvec => jac_adjoint_map_2Dh_axisym
         end type nek_jacobian_2Dh_axisym

         interface
      ! fixed_point_2Dh_axisym.f90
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
         interface

      !--------------------------------------------------------------
      !-----     PULSATILE 2Dh ORBIT (TORUS)                    -----
      !--------------------------------------------------------------

         type, extends(abstract_system_rdp), public :: nek_system_torus_upo_2Dh
         contains
            private
            procedure, pass(self), public :: response => nonlinear_map_torus_upo_2Dh
         end type nek_system_torus_upo_2Dh

         type, extends(abstract_jacobian_linop_rdp), public :: nek_jacobian_torus_upo_2Dh
            class(nek_trajectory), allocatable :: orbit
      !! Trajectory recorded by the last residual evaluation (built at the
      !! first one). Read-only for callers: nsteps(), summary(), grid.
         contains
            private
            procedure, pass(self), public :: matvec => jac_direct_map_torus_upo_2Dh
            procedure, pass(self), public :: rmatvec => jac_adjoint_map_torus_upo_2Dh
         end type nek_jacobian_torus_upo_2Dh

         interface
      ! periodic_orbit_torus_2Dh.f90
            module subroutine nonlinear_map_torus_upo_2Dh(self, vec_in, vec_out, atol)
               class(nek_system_torus_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine

            module subroutine jac_direct_map_torus_upo_2Dh(self, vec_in, vec_out)
               class(nek_jacobian_torus_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
            
            module subroutine jac_adjoint_map_torus_upo_2Dh(self, vec_in, vec_out)
               class(nek_jacobian_torus_upo_2Dh), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
         end interface

      end module neklab_2Dh_systems
