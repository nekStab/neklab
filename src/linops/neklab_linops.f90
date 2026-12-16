      module neklab_linops
         use stdlib_strings, only: padl
         use stdlib_optval, only: optval
         use LightKrylov, only: dp, atol_dp, rtol_dp
         use LightKrylov, only: abstract_exptA_linop_rdp, abstract_linop_rdp, abstract_vector_rdp
         use LightKrylov, only: abstract_linop_cdp, abstract_vector_cdp
         use LightKrylov, only: cg, cg_dp_opts, cg_dp_metadata
         use LightKrylov_Logger
         use neklab_vectors
         use neklab_logging
         use neklab_utils, only: nek2vec, vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver, nek_status
         use neklab_nek_setup, only: nek_log_debug, nek_log_message, nek_log_information, nek_stop_error
         use neklab_nek_forcing, only: set_neklab_forcing
         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"
         private
         character(len=*), parameter, private :: this_module = 'neklab_linops'
      
         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lxyz = lx1*ly1*lz1
      
         public :: apply_exptA
         public :: lns_apply
         public :: lns_project_div_free
         public :: lns_diffusion
         public :: lns_advection

         type, public :: nek_linop_settings
            real(dp) :: cfl_limit         = 0.0_dp
            real(dp) :: ptol              = 0.0_dp
            real(dp) :: vtol              = 0.0_dp
            real(dp) :: p2v_factor        = 0.0_dp
            real(dp) :: ptol_min_par      = 0.0_dp
            real(dp) :: vtol_min_par      = 0.0_dp
            logical  :: recompute_dt      = .true.
            logical  :: is_set            = .false.
         end type nek_linop_settings
      
      !------------------------------------------
      !-----     EXPONENTIAL PROPAGATOR     -----
      !------------------------------------------
      
      ! --> Type.
         type, extends(abstract_exptA_linop_rdp), public :: exptA_linop
            type(nek_dvector) :: baseflow
            type(nek_linop_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_exptA
            procedure, pass(self), public :: matvec => exptA_matvec
            procedure, pass(self), public :: rmatvec => exptA_rmatvec
            procedure, pass(self), public :: compute_rst => exptA_compute_rst
            procedure, pass(self), public :: get_rst => exptA_get_rst
         end type exptA_linop
      
      ! --> Type-bound procedures: exponential_propagator.f90
         interface
            module subroutine init_exptA(self, bf, cfl_limit, ptol, p2v_factor, recompute_dt, silent)
               class(exptA_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine
      
            module subroutine exptA_matvec(self, vec_in, vec_out)
               class(exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
      
            module subroutine exptA_rmatvec(self, vec_in, vec_out)
               class(exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_compute_rst(self, vec_out, nrst)
               class(exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
            end subroutine

            module subroutine exptA_get_rst(self, vec_in, istep)
               class(exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !---------------------------------------------------------
      !-----     EXPONENTIAL PROPAGATOR with TEMP field    -----
      !---------------------------------------------------------
      
      ! --> Type.
         type, extends(abstract_exptA_linop_rdp), public :: exptA_temp_linop
            type(nek_dvector) :: baseflow
            type(nek_linop_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_exptA_temp
            procedure, pass(self), public :: matvec => exptA_temp_matvec
            procedure, pass(self), public :: rmatvec => exptA_temp_rmatvec
            procedure, pass(self), public :: compute_rst => exptA_temp_compute_rst
            procedure, pass(self), public :: get_rst => exptA_temp_get_rst
         end type exptA_temp_linop
      
      ! --> Type-bound procedures: exponential_propagator_temp.f90
         interface
            module subroutine init_exptA_temp(self, bf, cfl_limit, ptol, p2v_factor, recompute_dt, silent)
               class(exptA_temp_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine
      
            module subroutine exptA_temp_matvec(self, vec_in, vec_out)
               class(exptA_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
      
            module subroutine exptA_temp_rmatvec(self, vec_in, vec_out)
               class(exptA_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_temp_compute_rst(self, vec_out, nrst)
               class(exptA_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
            end subroutine

            module subroutine exptA_temp_get_rst(self, vec_in, istep)
               class(exptA_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface
      
      !--------------------------------------
      !-----     RESOLVENT OPERATOR     -----
      !--------------------------------------
      
      ! --> Type.
         type, extends(abstract_linop_cdp), public :: resolvent_linop
            type(nek_dvector) :: baseflow
            real(dp) :: omega
            type(nek_linop_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_resolvent
            procedure, pass(self), public :: matvec => resolvent_matvec
            procedure, pass(self), public :: rmatvec => resolvent_rmatvec
         end type
      
      ! --> Type-bound procedures: resolvent.f90
         interface
            module subroutine init_resolvent(self, bf, omega, cfl_limit, ptol, p2v_factor, recompute_dt, silent)
               class(resolvent_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: omega
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine resolvent_matvec(self, vec_in, vec_out)
               class(resolvent_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine
      
            module subroutine resolvent_rmatvec(self, vec_in, vec_out)
               class(resolvent_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine
         end interface

      !-----------------------------------------------------
      !-----     LINEARISED NAVIER-STOKES OPERATOR     -----
      !-----------------------------------------------------
 
         type, public :: lns_linop_settings
            real(dp) :: ptol               = 0.0_dp
            logical       :: include_convection = .true.
            logical       :: project_input      = .true.
            logical       :: is_set             = .false.
         end type lns_linop_settings
 
      ! --> Type: A = P L P (direct LNS operator, velocity only, PN-PN-2).
         type, extends(abstract_linop_rdp), public :: LNS_linop
            type(nek_dvector) :: baseflow
            type(lns_linop_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_LNS
            procedure, pass(self), public :: matvec => LNS_matvec
            procedure, pass(self), public :: rmatvec => LNS_rmatvec
         end type LNS_linop
 
         public :: lns_project_div_free
 
      ! --> Type-bound procedures and kernels: lns_operator.f90
         interface
            module subroutine init_LNS(self, bf, ptol, include_convection, project_input, silent)
               class(LNS_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: ptol
               logical, optional, intent(in) :: include_convection
               logical, optional, intent(in) :: project_input
               logical, optional, intent(in) :: silent
            end subroutine
 
            module subroutine LNS_matvec(self, vec_in, vec_out)
               class(LNS_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
 
            module subroutine LNS_rmatvec(self, vec_in, vec_out)
               class(LNS_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
 
            module subroutine lns_apply(fx, fy, fz, pp, ux, uy, uz, bx, by, bz,
     &                                  trans, ifadv, project_input, ptol)
               real(dp), dimension(lv), intent(out) :: fx, fy, fz
               real(dp), dimension(lp), intent(out) :: pp
               real(dp), dimension(lv), intent(in) :: ux, uy, uz
               real(dp), dimension(lv), intent(in) :: bx, by, bz
               logical, optional, intent(in) :: trans, ifadv, project_input
               real(dp), optional, intent(in) :: ptol
            end subroutine
 
            module subroutine lns_project_div_free(ux, uy, uz, pp, ptol)
               real(dp), dimension(lv), intent(inout) :: ux, uy, uz
               real(dp), dimension(lp), intent(out) :: pp
               real(dp), optional, intent(in) :: ptol
            end subroutine
 
            module subroutine lns_diffusion(fx, fy, fz, ux, uy, uz)
               real(dp), dimension(lv), intent(out) :: fx, fy, fz
               real(dp), dimension(lv), intent(in) :: ux, uy, uz
            end subroutine
 
            module subroutine lns_advection(fx, fy, fz, ux, uy, uz, bx, by, bz, trans)
               real(dp), dimension(lv), intent(out) :: fx, fy, fz
               real(dp), dimension(lv), intent(in) :: ux, uy, uz
               real(dp), dimension(lv), intent(in) :: bx, by, bz
               logical, optional, intent(in) :: trans
            end subroutine
         end interface
      
      contains
      
         subroutine apply_exptA(vec_out, A, vec_in, tau, info, trans)
      !! Subroutine for the exponential propagator that conforms with the abstract interface
      !! defined in expmlib.f90
            class(abstract_vector_rdp), intent(inout) :: vec_out
      !! Output vector
            class(abstract_linop_rdp), intent(inout) :: A
      !! Linear operator
            class(abstract_vector_rdp), intent(in) :: vec_in
      !! Input vector.
            real(dp), intent(in) :: tau
      !! Integration horizon
            integer, intent(out) :: info
      !! Information flag
            logical, optional, intent(in) :: trans
            logical :: transpose
      !! Direct or Adjoint?
      
      ! optional argument
            transpose = optval(trans, .false.)
      
      ! time integrator
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  select type (A)
                  class is (abstract_exptA_linop_rdp)
                     A%tau = tau
                     if (transpose) then
                        call A%rmatvec(vec_in, vec_out)
                     else
                        call A%matvec(vec_in, vec_out)
                     end if
                  class default
                     call type_error('A','abstract_exptA_linop','INOUT',this_module,'apply_exptA')
                  end select
               class default
                  call type_error('vec_out','nek_dvector','OUT',this_module,'apply_exptA')
               end select
            class default
               call type_error('vec_in','nek_dvector','IN',this_module,'apply_exptA')
            end select
         end subroutine apply_exptA
      
      end module neklab_linops