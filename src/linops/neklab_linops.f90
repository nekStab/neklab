      module neklab_linops
         use stdlib_strings, only: padl
         use stdlib_optval, only: optval
         use LightKrylov, only: dp, atol_dp, rtol_dp
         use LightKrylov, only: abstract_exptA_linop_rdp, abstract_linop_rdp, abstract_vector_rdp
         use LightKrylov, only: abstract_linop_cdp, abstract_vector_cdp
         use LightKrylov, only: cg, cg_dp_opts, cg_dp_metadata
         use LightKrylov_ExpmLib, only: kexpm_substep, kexpm_dp_opts,
     &                                  kexpm_dp_metadata, kexpm_workspace_rdp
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
         public :: compute_LNS_conv
         public :: compute_LNS_gradp
         public :: compute_LNS_laplacian
         public :: apply_Lv, apply_L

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

      ! --> Type: A = P L P (direct LNS operator).
         type, extends(abstract_linop_rdp), public :: LNS_linop
            type(nek_dvector) :: baseflow
            type(lns_linop_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_LNS
            procedure, pass(self), public :: matvec => LNS_matvec
            procedure, pass(self), public :: rmatvec => LNS_rmatvec
         end type LNS_linop

         public :: lns_apply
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

      !-----------------------------------------------------------------
      !-----     EXPONENTIAL OF THE LNS OPERATOR (KRYLOV, kexpm)     -----
      !-----------------------------------------------------------------

         type, extends(abstract_exptA_linop_rdp), public :: LNS_exptA_linop
            type(nek_dvector) :: baseflow
            type(LNS_linop), private :: lns
      !! Direct operator A = P L P (holds ptol, include_convection, project_input).
            real(dp), private :: rtol = 1.0e-10_dp
      !! Tolerance of kexpm_substep, relative to ||b||.
            type(kexpm_dp_opts), private :: kopts
            type(kexpm_dp_metadata), private :: meta_dir, meta_adj
      !! Warm-start data for exp(tau A) and exp(tau A^T).
            type(kexpm_workspace_rdp), private :: work
      !! Krylov basis, H and E re-used by every call.
         contains
            private
            procedure, pass(self), public :: init => init_LNS_exptA
            procedure, pass(self), public :: matvec => LNS_exptA_matvec
            procedure, pass(self), public :: rmatvec => LNS_exptA_rmatvec
            procedure, pass(self), public :: report => LNS_exptA_report
            procedure, pass(self), public :: free => LNS_exptA_free
         end type LNS_exptA_linop

      ! --> Type-bound procedures: lns_exponential.f90
         interface
            module subroutine init_LNS_exptA(self, bf, tau, rtol, ptol, kdim,
     &                         include_convection, project_input, silent)
               class(LNS_exptA_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: tau
               real(dp), optional, intent(in) :: rtol
               real(dp), optional, intent(in) :: ptol
               integer, optional, intent(in) :: kdim
               logical, optional, intent(in) :: include_convection
               logical, optional, intent(in) :: project_input
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine LNS_exptA_matvec(self, vec_in, vec_out)
               class(LNS_exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine LNS_exptA_rmatvec(self, vec_in, vec_out)
               class(LNS_exptA_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine LNS_exptA_report(self)
               class(LNS_exptA_linop), intent(inout) :: self
            end subroutine

            module subroutine LNS_exptA_free(self)
               class(LNS_exptA_linop), intent(inout) :: self
            end subroutine
         end interface

      contains
      
         subroutine apply_exptA(vec_out, A, vec_in, tau, info, trans)
      !! Subroutine for the exponential propagator that conforms with the abstract interface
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
      
         subroutine compute_LNS_conv(c_x, c_y, c_z, uxp, uyp, uzp, trans)
      ! Compute the linearized convective terms
      ! We assume that the baseflow is set in vx, vy, vz
            real(dp), dimension(lv, 1), intent(out) :: c_x
            real(dp), dimension(lv, 1), intent(out) :: c_y
            real(dp), dimension(lv, 1), intent(out) :: c_z
            real(dp), dimension(lv, 1), intent(in) :: uxp
            real(dp), dimension(lv, 1), intent(in) :: uyp
            real(dp), dimension(lv, 1), intent(in) :: uzp
            logical, optional :: trans
      ! internals
            integer :: i
            logical :: transpose
      ! scratch arrays
            real(dp), dimension(lv) :: ta1, ta2, ta3, tb1, tb2, tb3
            transpose = optval(trans, .false.)
      ! (u.grad) Ub
            call opcopy(tb1, tb2, tb3, vx, vy, vz)          ! Save velocity
            call opcopy(vx, vy, vz, uxp, uyp, uzp)          ! U <-- u
            if (transpose) then
               call convop_adj(ta1, ta2, ta3, tb1, tb2, tb3, vx, vy, vz)
            else
               call convop(ta1, tb1)
               call convop(ta2, tb2)
               if (if3d) then
                  call convop(ta3, tb3)
               else
                  call rzero(ta3, lv)
               end if
            end if
            call opcopy(c_x, c_y, c_z, ta1, ta2, ta3) ! copy to output
      ! (Ub.grad) u
            call opcopy(vx, vy, vz, tb1, tb2, tb3)          ! Restore velocity
            if (transpose) then
               call convop_adj(ta1, ta2, ta3, tb1, tb2, tb3, vx, vy, vz)
            else
               call convop(tb1, uxp)
               call convop(tb2, uyp)
               if (if3d) then
                  call convop(tb3, uzp)
               else
                  call rzero(tb3, lv)
               end if
            end if
            call opadd2(c_x, c_y, c_z, tb1, tb2, tb3) ! add to output
         end subroutine compute_LNS_conv
      
         subroutine compute_LNS_laplacian(d_x, d_y, d_z, uxp, uyp, uzp)
      ! compute the laplacian of the input field
            real(dp), dimension(lv, 1), intent(out) :: d_x
            real(dp), dimension(lv, 1), intent(out) :: d_y
            real(dp), dimension(lv, 1), intent(out) :: d_z
            real(dp), dimension(lv, 1), intent(in) :: uxp
            real(dp), dimension(lv, 1), intent(in) :: uyp
            real(dp), dimension(lv, 1), intent(in) :: uzp
            call lap_1D(d_x, uxp)
            call lap_1D(d_y, uyp)
            if (if3d) call lap_1D(d_z, uzp)
      ! multiply by 1/Re
            call col2(d_x, vdiff, lv)
            call col2(d_y, vdiff, lv)
            if (if3d) call col2(d_z, vdiff, lv)
         end subroutine compute_LNS_laplacian
      
         subroutine lap_1D(nabla_u, u)
            real(dp), dimension(lv, 1), intent(in) :: u       ! perturbation velocity component
            real(dp), dimension(lxyz, lelv), intent(out) :: nabla_u
      ! internals
            real(dp), dimension(lxyz, lelv) :: ux, uy, uz
            real(dp), dimension(lxyz) :: us, ur, ut
            integer e, i, nel
            nel = lx1 - 1
            call gradm1(ux, uy, uz, u)
            do e = 1, lelv
            if (if3d) then
               call local_grad3(ur, us, ut, ux, nel, e, dxm1, dxtm1)
               do i = 1, lxyz
                  nabla_u(i, e) = jacmi(i, e)*(ur(i)*rxm1(i, 1, 1, e) + us(i)*sxm1(i, 1, 1, e) + ut(i)*txm1(i, 1, 1, e))
               end do
               call local_grad3(ur, us, ut, uy, nel, e, dxm1, dxtm1)
               do i = 1, lxyz
                  nabla_u(i, e) = nabla_u(i, e) + jacmi(i, e)*(ur(i)*rym1(i, 1, 1, e) + us(i)*sym1(i, 1, 1, e) + ut(i)*tym1(i, 1, 1, e))
               end do
               call local_grad3(ur, us, ut, uz, nel, e, dxm1, dxtm1)
               do i = 1, lxyz
                  nabla_u(i, e) = nabla_u(i, e) + jacmi(i, e)*(ur(i)*rzm1(i, 1, 1, e) + us(i)*szm1(i, 1, 1, e) + ut(i)*tzm1(i, 1, 1, e))
               end do
            else ! 2D
               call local_grad2(ur, us, ux, nel, e, dxm1, dytm1)
               do i = 1, lxyz
                  nabla_u(i, e) = jacmi(i, e)*(ur(i)*rxm1(i, 1, 1, e) + us(i)*sxm1(i, 1, 1, e))
               end do
               call local_grad2(ur, us, uy, nel, e, dxm1, dytm1)
               do i = 1, lxyz
                  nabla_u(i, e) = nabla_u(i, e) + jacmi(i, e)*(ur(i)*rym1(i, 1, 1, e) + us(i)*sym1(i, 1, 1, e))
               end do
            end if ! if3d
            end do
         end subroutine lap_1D
      
         subroutine compute_LNS_gradp(gp_x, gp_y, gp_z, pp)
      ! compute the laplacian of the input field
            real(dp), dimension(lv, 1), intent(out) :: gp_x
            real(dp), dimension(lv, 1), intent(out) :: gp_y
            real(dp), dimension(lv, 1), intent(out) :: gp_z
            real(dp), dimension(lp, 1), intent(in) :: pp
      ! internal
            real(dp), dimension(lv) :: ta1, ta2, wrk
      ! map the perturbation pressure to the velocity mesh
            call mappr(wrk, pp, ta1, ta2)
      ! compute the gradient on the velocity mesh direclty
            call gradm1(gp_x, gp_y, gp_z, wrk)
         end subroutine compute_LNS_gradp
      
         subroutine apply_L(Lux, Luy, Luz, ux, uy, uz, pres, trans)
      !! Apply LNS operator including the subtraction of the pressure gradient
      !! without the projection onto the divergence-free space
            real(dp), dimension(lv, 1), intent(out) :: Lux
            real(dp), dimension(lv, 1), intent(out) :: Luy
            real(dp), dimension(lv, 1), intent(out) :: Luz
            real(dp), dimension(lv, 1), intent(in) :: ux
            real(dp), dimension(lv, 1), intent(in) :: uy
            real(dp), dimension(lv, 1), intent(in) :: uz
            real(dp), dimension(lp, 1), intent(in) :: pres
            logical, optional, intent(in) :: trans
      ! internal
            real(dp), dimension(lv) :: utmpx, utmpy, utmpz
      ! Apply the linear operator to the velocity components
            call apply_Lv(Lux, Luy, Luz, ux, uy, uz, trans)
      ! and subtract the pressure gradient term
            call log_debug(' pressure gradient', this_module, 'compute_L')
            call compute_LNS_gradp(utmpx, utmpy, utmpz, pres)
            call opsub2(Lux, Luy, Luz, utmpx, utmpy, utmpz)
         end subroutine apply_L
      
         subroutine apply_Lv(Lux, Luy, Luz, ux, uy, uz, trans)
      !! Apply the convective and diffusive terms of the LNS operator to the velocity perturbation
            real(dp), dimension(lv, 1), intent(out) :: Lux
            real(dp), dimension(lv, 1), intent(out) :: Luy
            real(dp), dimension(lv, 1), intent(out) :: Luz
            real(dp), dimension(lv, 1), intent(in) :: ux
            real(dp), dimension(lv, 1), intent(in) :: uy
            real(dp), dimension(lv, 1), intent(in) :: uz
            logical, optional, intent(in) :: trans
      ! internal
            real(dp), dimension(lv) :: utmpx, utmpy, utmpz
      ! apply BCs
            call bcdirvc(ux, uy, uz, v1mask, v2mask, v3mask)
      ! Diffusion term
            call log_debug('diffusion term', this_module, 'compute_Lv')
            call compute_LNS_laplacian(Lux, Luy, Luz, ux, uy, uz)
      ! Convective terms
            call log_debug('convective term', this_module, 'compute_Lv')
            call compute_LNS_conv(utmpx, utmpy, utmpz, ux, uy, uz, trans)
      ! subtract from output terms
            call opsub2(Lux, Luy, Luz, utmpx, utmpy, utmpz)
         end subroutine apply_Lv
      
      end module neklab_linops