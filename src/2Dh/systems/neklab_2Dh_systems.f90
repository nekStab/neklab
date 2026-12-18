module neklab_2Dh_systems
      !! Nonlinear systems of the 2Dh package, for the Newton-Krylov solvers of
      !! LightKrylov. Declarations only; the code is in the submodules.
      !!
      !!    nek_system_2Dh_axisym / nek_jacobian_2Dh_axisym    fixed_point_2Dh_axisym
      !!
      !! It is the steady map of the axisymmetric 2Dh equations,
      !!
      !!    F(X) = phi_T(X) - X,     J dx = [exp(T A(X)) - I] dx      (alpha = 0),
      !!
      !! over T = param(10), with the real alpha = 0 linearisation (lpert = 1).
      !!
      !! Settings are those of the origin, hard-coded so that the results can
      !! be compared: CFL target 0.4, Nek tolerances 0.1*atol. The Jacobians run
      !! without restart storage.
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_vector_rdp
         use LightKrylov, only: abstract_system_rdp, abstract_jacobian_linop_rdp
         use neklab_logging, only: type_error, nek_stop_error
         use neklab_vectors, only: nek_dvector
         use neklab_utils, only: nek2vec, vec2nek, abs_vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver
         use neklab_2Dh_stepper, only: nek_advance_2Dh_axisym, nek_advance_2Dh_axisym_nl
         use neklab_timing, only: neklab_timer_start, neklab_timer_stop, neklab_timer_dump,
     &                            t_axisym_nl_step
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_2Dh_systems'

      !--------------------------------------------------------------
      !-----     STEADY 2Dh, AXISYMMETRIC (fixed time step)     -----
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

      !--------------------------------------------------------------
      !-----     INTERFACES                                     -----
      !--------------------------------------------------------------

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
         end interface

      end module neklab_2Dh_systems