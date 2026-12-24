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
         use neklab_trajectory
         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"
         private
         character(len=*), parameter, private :: this_module = 'neklab_linops'
      
         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lxyz = lx1*ly1*lz1
      
         public :: LNS_compute_rst, LNS_get_rst
         public :: apply_exptA
         public :: compute_LNS_conv
         public :: compute_LNS_gradp
         public :: compute_LNS_laplacian
         public :: apply_Lv, apply_L

         type, public :: nek_linop_settings
            real(kind=dp) :: cfl_limit         = 0.0_dp
            real(kind=dp) :: ptol              = 0.0_dp
            real(kind=dp) :: vtol              = 0.0_dp
            real(kind=dp) :: p2v_factor        = 0.0_dp
            real(kind=dp) :: ptol_min_par      = 0.0_dp
            real(kind=dp) :: vtol_min_par      = 0.0_dp
            logical       :: recompute_dt      = .true.
            logical       :: is_set            = .false.
         end type nek_linop_settings

         type, extends(nek_linop_settings), public :: nek_floquet_settings
      !! Settings of the Floquet operators, set by init / attach
            logical       :: variable_dt          = .true.
            integer       :: baseflow_mode        = BF_SNAPSHOT
            integer       :: fourier_kmax         = 0
            real(kind=dp) :: fourier_tol          = 0.0_dp
            real(kind=dp) :: bf_mem_budget_mb     = 0.0_dp
            real(kind=dp) :: bf_disk_max_gb       = 0.0_dp
            logical       :: bf_ignore_disk_limit = .false.
         end type nek_floquet_settings
      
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
         end type exptA_linop
      
      ! --> Type-bound procedures: exponential_propagator.f90
         interface
            module subroutine init_exptA(self, bf, cfl_limit, ptol, p2v_factor, recompute_dt, silent)
               class(exptA_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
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
         end type exptA_temp_linop
      
      ! --> Type-bound procedures: exponential_propagator_temp.f90
         interface
            module subroutine init_exptA_temp(self, bf, cfl_limit, ptol, p2v_factor, recompute_dt, silent)
               class(exptA_temp_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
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
         end interface
      
      !--------------------------------------
      !-----     FLOQUET OPERATOR     -----
      !--------------------------------------

      ! --> Type.
         type, extends(abstract_exptA_linop_rdp), public :: floquet_linop
            class(nek_trajectory), allocatable :: orbit
      !! Base flow over one period (set by init / attach). Read-only for callers.
            real(kind=dp) :: closure = -1.0_dp
      !! |X(T) - X(0)| / |X(0)| of the recorded orbit (-1: not recorded here).
            real(kind=dp) :: fluctuation = -1.0_dp
      !! Relative change of the base flow over the period.
            type(nek_floquet_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_floquet
            procedure, pass(self), public :: attach => attach_floquet
            procedure, pass(self), public :: matvec => floquet_matvec
            procedure, pass(self), public :: rmatvec => floquet_rmatvec
         end type floquet_linop

      ! --> Type-bound procedures: floquet_operator.f90
         interface
            module subroutine init_floquet(self, bf, period, cfl_limit, ptol, p2v_factor, variable_dt, recompute_dt,
     &                                       baseflow_mode, fourier_kmax, fourier_tol, bf_mem_budget_mb,
     &                                       bf_disk_max_gb, bf_ignore_disk_limit, silent)
               class(floquet_linop), intent(inout) :: self
               type(nek_dvector), intent(in) :: bf
      !! Base flow at t = 0: a point on the orbit.
               real(kind=dp), intent(in) :: period
      !! Period of the orbit.
               real(kind=dp), optional, intent(in) :: cfl_limit
      !! CFL target of the recording [param(26)]
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
      !! Tolerances of the recording and of the linear runs, as exptA.
               logical, optional, intent(in) :: variable_dt
      !! dt follows the CFL over the period [.true.]. Without base velocity: constant dt.
               logical, optional, intent(in) :: recompute_dt
      !! Constant dt: from the CFL of bf (.true.) or the current dt, .par (.false.) [.true.]
               integer, optional, intent(in) :: baseflow_mode
      !! BF_SNAPSHOT [default] or BF_FOURIER
               integer, optional, intent(in) :: fourier_kmax
               real(kind=dp), optional, intent(in) :: fourier_tol
               real(kind=dp), optional, intent(in) :: bf_mem_budget_mb
               real(kind=dp), optional, intent(in) :: bf_disk_max_gb
               logical, optional, intent(in) :: bf_ignore_disk_limit
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine attach_floquet(self, orbit, cfl_limit, ptol, p2v_factor, silent)
               class(floquet_linop), intent(inout) :: self
               class(nek_trajectory), allocatable, intent(inout) :: orbit
      !! Ready trajectory, moved into the operator (deallocated on return).
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine floquet_matvec(self, vec_in, vec_out)
               class(floquet_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine floquet_rmatvec(self, vec_in, vec_out)
               class(floquet_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
         end interface

      !------------------------------------------------------
      !-----     FLOQUET OPERATOR with TEMP field     -----
      !------------------------------------------------------

      ! --> Type.
         type, extends(abstract_exptA_linop_rdp), public :: floquet_temp_linop
            class(nek_trajectory), allocatable :: orbit
      !! Base flow over one period (set by init / attach). Read-only for callers.
            real(kind=dp) :: closure = -1.0_dp
      !! |X(T) - X(0)| / |X(0)| of the recorded orbit (-1: not recorded here).
            real(kind=dp) :: fluctuation = -1.0_dp
      !! Relative change of the base flow over the period.
            type(nek_floquet_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_floquet_temp
            procedure, pass(self), public :: attach => attach_floquet_temp
            procedure, pass(self), public :: matvec => floquet_temp_matvec
            procedure, pass(self), public :: rmatvec => floquet_temp_rmatvec
         end type floquet_temp_linop

      ! --> Type-bound procedures: floquet_operator_temp.f90
         interface
            module subroutine init_floquet_temp(self, bf, period, cfl_limit, ptol, p2v_factor, variable_dt, recompute_dt,
     &                                       baseflow_mode, fourier_kmax, fourier_tol, bf_mem_budget_mb,
     &                                       bf_disk_max_gb, bf_ignore_disk_limit, silent)
               class(floquet_temp_linop), intent(inout) :: self
               type(nek_dvector), intent(in) :: bf
      !! Base flow at t = 0: a point on the orbit.
               real(kind=dp), intent(in) :: period
      !! Period of the orbit.
               real(kind=dp), optional, intent(in) :: cfl_limit
      !! CFL target of the recording [param(26)]
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
      !! Tolerances of the recording and of the linear runs, as exptA.
               logical, optional, intent(in) :: variable_dt
      !! dt follows the CFL over the period [.true.]. Without base velocity: constant dt.
               logical, optional, intent(in) :: recompute_dt
      !! Constant dt: from the CFL of bf (.true.) or the current dt, .par (.false.) [.true.]
               integer, optional, intent(in) :: baseflow_mode
      !! BF_SNAPSHOT [default] or BF_FOURIER
               integer, optional, intent(in) :: fourier_kmax
               real(kind=dp), optional, intent(in) :: fourier_tol
               real(kind=dp), optional, intent(in) :: bf_mem_budget_mb
               real(kind=dp), optional, intent(in) :: bf_disk_max_gb
               logical, optional, intent(in) :: bf_ignore_disk_limit
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine attach_floquet_temp(self, orbit, cfl_limit, ptol, p2v_factor, silent)
               class(floquet_temp_linop), intent(inout) :: self
               class(nek_trajectory), allocatable, intent(inout) :: orbit
      !! Ready trajectory, moved into the operator (deallocated on return).
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine floquet_temp_matvec(self, vec_in, vec_out)
               class(floquet_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine floquet_temp_rmatvec(self, vec_in, vec_out)
               class(floquet_temp_linop), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine
         end interface

      ! --> Shared by the two Floquet operators: floquet_common.f90
         interface
            module subroutine floquet_settings(opts, caller, cfl_limit, ptol, p2v_factor)
               type(nek_floquet_settings), intent(inout) :: opts
               character(len=*), intent(in) :: caller
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
            end subroutine

            module subroutine floquet_record(opts, orbit, closure, bf, period, if_temp, caller,
     &                                       variable_dt, recompute_dt, baseflow_mode, fourier_kmax,
     &                                       fourier_tol, bf_mem_budget_mb, bf_disk_max_gb, bf_ignore_disk_limit)
               type(nek_floquet_settings), intent(inout) :: opts
               class(nek_trajectory), allocatable, intent(inout) :: orbit
               real(kind=dp), intent(out) :: closure
               type(nek_dvector), intent(in) :: bf
               real(kind=dp), intent(in) :: period
               logical, intent(in) :: if_temp
               character(len=*), intent(in) :: caller
               logical, optional, intent(in) :: variable_dt
               logical, optional, intent(in) :: recompute_dt
               integer, optional, intent(in) :: baseflow_mode
               integer, optional, intent(in) :: fourier_kmax
               real(kind=dp), optional, intent(in) :: fourier_tol
               real(kind=dp), optional, intent(in) :: bf_mem_budget_mb
               real(kind=dp), optional, intent(in) :: bf_disk_max_gb
               logical, optional, intent(in) :: bf_ignore_disk_limit
            end subroutine

            module subroutine floquet_ready(opts, orbit, tau, fluctuation, if_temp, caller, silent)
               type(nek_floquet_settings), intent(inout) :: opts
               class(nek_trajectory), allocatable, intent(inout) :: orbit
               real(kind=dp), intent(out) :: tau
               real(kind=dp), intent(out) :: fluctuation
               logical, intent(in) :: if_temp
               character(len=*), intent(in) :: caller
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine floquet_map(opts, orbit, tau, vec_in, vec_out, trans, if_temp, caller)
               type(nek_floquet_settings), intent(in) :: opts
               class(nek_trajectory), allocatable, intent(inout) :: orbit
               real(kind=dp), intent(in) :: tau
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               logical, intent(in) :: trans
               logical, intent(in) :: if_temp
               character(len=*), intent(in) :: caller
            end subroutine
         end interface

      !--------------------------------------
      !-----     RESOLVENT OPERATOR     -----
      !--------------------------------------
      
      ! --> Type.
         type, extends(abstract_linop_cdp), public :: resolvent_linop
            type(nek_dvector) :: baseflow
            real(kind=dp) :: omega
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
               real(kind=dp), optional, intent(in) :: omega
               real(kind=dp), optional, intent(in) :: cfl_limit
               real(kind=dp), optional, intent(in) :: ptol
               real(kind=dp), optional, intent(in) :: p2v_factor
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
      
      contains

      !---------------------------------------------------------------------
      !-----     RESTART FIELDS OF THE LINEARISED PROPAGATORS          -----
      !---------------------------------------------------------------------

         subroutine LNS_compute_rst(vec_out, nrst, trans, solve_temperature)
            type(nek_dvector), intent(inout) :: vec_out
            integer, intent(in) :: nrst
            logical, optional, intent(in) :: trans
            logical, optional, intent(in) :: solve_temperature
      ! internal
            character(len=*), parameter :: this_procedure = 'LNS_compute_rst'
            type(nek_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            real(dp) :: endtime
            integer :: irst, nst
            logical :: transpose, baseflow

            if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
            write(msg,'(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
            call nek_log_debug(msg, this_module, this_procedure)

      ! Current configuration (setup_linear_solver resets what is not passed).
            nst       = nsteps
            endtime   = param(10)
            baseflow  = ifbase
            call setup_linear_solver(endtime           = endtime + nrst*dt,
     &                               transpose         = trans,
     &                               solve_baseflow    = baseflow,
     &                               solve_temperature = solve_temperature,
     &                               recompute_dt      = .false.,
     &                               silent            = .true.)
            nsteps = nst

            allocate(vec_rst); call vec_rst%init()
            do irst = 1, nrst
               istep = nst + irst
               call nek_advance()
               call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
               call vec_out%save_rst(vec_rst, irst)
            end do
            call vec_rst%free(); deallocate(vec_rst)

      ! Back to the end time.
            call setup_linear_solver(endtime           = endtime,
     &                               transpose         = trans,
     &                               solve_baseflow    = baseflow,
     &                               solve_temperature = solve_temperature,
     &                               recompute_dt      = .false.,
     &                               silent            = .true.)
            istep = nst; time = endtime
         end subroutine LNS_compute_rst

         subroutine LNS_get_rst(vec_in, irst)
            type(nek_dvector), intent(in) :: vec_in
            integer, intent(in) :: irst
      ! internal
            type(nek_dvector), allocatable :: vec_rst
            if (.not. vec_in%has_rst_fields()) return
            allocate(vec_rst); call vec_rst%init()
            call vec_in%get_rst(vec_rst, irst)
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
            call vec_rst%free(); deallocate(vec_rst)
         end subroutine LNS_get_rst

      !-------------------------------------------------------------------
      !-----     HELPERS FOR THE RAW LINEARISED NS OPERATOR          -----
      !-------------------------------------------------------------------
      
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
      !! Direct or Adjoint?
      ! internal
            character(len=*), parameter :: this_procedure = 'apply_exptA'
      ! time integrator
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  select type (A)
                  class is (abstract_exptA_linop_rdp)
                     A%tau = tau
                     if (optval(trans, .false.)) then
                        call A%rmatvec(vec_in, vec_out)
                     else
                        call A%matvec(vec_in, vec_out)
                     end if
                  class default
                     call type_error('A','abstract_exptA_linop','INOUT',this_module,this_procedure)
                  end select
               class default
                  call type_error('vec_out','nek_dvector','OUT',this_module,this_procedure)
               end select
            class default
               call type_error('vec_in','nek_dvector','IN',this_module,this_procedure)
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
      ! internals
            real(dp), dimension(lv) :: ta1, ta2, wrk
      ! map the perturbation pressure to the velocity mesh
            call mappr(wrk, pp, ta1, ta2)
      ! compute the gradient on the velocity mesh direclty
            call gradm1(gp_x, gp_y, gp_z, wrk)
         end subroutine compute_LNS_gradp
      
         subroutine apply_L(Lux, Luy, Luz, ux, uy, uz, pres, trans)
      !! Apply LNS operator including the subtraction of the pressure gradient
      !! (but without the projection onto the divergence-free space)
            real(dp), dimension(lv, 1), intent(out) :: Lux
            real(dp), dimension(lv, 1), intent(out) :: Luy
            real(dp), dimension(lv, 1), intent(out) :: Luz
            real(dp), dimension(lv, 1), intent(in) :: ux
            real(dp), dimension(lv, 1), intent(in) :: uy
            real(dp), dimension(lv, 1), intent(in) :: uz
            real(dp), dimension(lp, 1), intent(in) :: pres
            logical, optional, intent(in) :: trans
      !! adjoint?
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
      !! adjoint?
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
