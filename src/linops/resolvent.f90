      submodule(neklab_linops) resolvent
         use LightKrylov, only: Id_rdp, axpby_linop_rdp
         use LightKrylov, only: gmres, fgmres, gmres_dp_opts, gmres_dp_metadata
         use LightKrylov_Logger
         use stdlib_logger, only: information_level
         use neklab_nek_forcing, only: set_neklab_forcing, zero_neklab_forcing
         implicit none
      
         complex(kind=dp), parameter :: zero_cdp = cmplx(0.0_dp, 0.0_dp, kind=dp)
         complex(kind=dp), parameter :: one_cdp = cmplx(1.0_dp, 0.0_dp, kind=dp)
         complex(kind=dp), parameter :: im_cdp = cmplx(0.0_dp, 1.0_dp, kind=dp)
         real(dp), parameter :: pi_dp = 4.0_dp*atan(1.0_dp)
      
      contains
      module procedure init_resolvent
         character(len=*), parameter :: this_procedure = 'exptA_init'
         logical :: silent_
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)

      ! minimal tolerances: from the .par at every init (keep=.false.)
            call set_option('min values for ptol', opts%ptol_min_par, param(21), SRC_PAR, m, p, keep=.false.)
            call set_option('min values for vtol', opts%vtol_min_par, param(22), SRC_PAR, m, p, keep=.false.)

      ! base flow and frequency
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if
            if (present(omega)) then
               self%omega = omega
               call log_setting('omega', self%omega, SRC_USR, m, p)
            end if

      ! solver
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_PAR, m, p, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('vtol/ptol ratio', opts%p2v_factor, param(22)/param(21), SRC_PAR, m, p, p2v_factor)

      ! tolerances: vtol = ptol * vtol/ptol ratio
            call set_option('pressure tol', opts%ptol, param(21), SRC_PAR, m, p, ptol)
            opts%vtol = opts%ptol * opts%p2v_factor
            param(21) = opts%ptol
            param(22) = opts%vtol
            call log_setting('velocity tol', opts%vtol, SRC_NONE, m, p)

            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)
         
         ! For the baseflow field for dt/nsteps/cfl computation.
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_information("Set self%baseflow -> vx, vy, vz, pr, t", m, p)
         ! Setup Nek5000 for perturbation solver.
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .false.,
     &                               silent            = .true.,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure
      
         module procedure resolvent_matvec
         character(len=*), parameter :: this_procedure = 'resolvent_matvec'
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         call apply_resolvent(self, vec_in, vec_out, ifadj, this_procedure)
         end procedure
      
         module procedure resolvent_rmatvec
         character(len=*), parameter :: this_procedure = 'resolvent_rmatvec'
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         call apply_resolvent(self, vec_in, vec_out, .true., this_procedure)
         end procedure
      
      !-------------------------------------
      !-----     Utility routines      -----
      !-------------------------------------
         
         subroutine apply_resolvent(self, vec_in, vec_out, adjoint, procedure)
      ! vec_out = R(omega) vec_in (adjoint = .false.) or R(omega)^H vec_in (adjoint = .true.).
            class(resolvent_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: adjoint
            character(len=*), intent(in) :: procedure
      ! internal
            type(exptA_linop), allocatable :: exptA
            type(nek_dvector), allocatable :: b
            real(kind=dp) :: tau
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)
      ! Integration time.
                  tau = merge(1.0_dp, 2*pi_dp/abs(self%omega), self%omega == 0.0_dp)
      ! Exponential propagator.
                  allocate(exptA)
                  exptA%tau = tau
                  exptA%baseflow = self%baseflow
                  call exptA%init()
      ! Forced response with zero initial condition.
                  allocate(b); call b%init()
                  call evaluate_rhs(b, vec_in, self%omega, adjoint)
      ! Solve the linear system for the real part.
                  call solve_resolvent_real_part(vec_out%re, exptA, b, adjoint)
      ! Evaluate the imaginary part.
                  exptA%tau = tau/4.0_dp; call exptA%init()
                  call evaluate_imaginary_part(vec_out%im, vec_in, self%omega, vec_out%re, adjoint)
      ! Cleanup
                  call b%free(); deallocate(b)
                  call exptA%baseflow%free(); deallocate(exptA)
               class default
                  call type_error('vec_out','nek_zvector','OUT',this_module, procedure)
               end select
            class default
               call type_error('vec_in','nek_zvector','IN',this_module, procedure)
            end select
         end subroutine apply_resolvent

         subroutine run_forced(forcing, omega, adjoint)
      ! Time integration of the linearised equations from the current vxp, ...
      ! with the forcing Re( exp(+-i omega t) forcing ).
            type(nek_zvector), intent(in) :: forcing
            real(dp), intent(in) :: omega
            logical, intent(in) :: adjoint
      ! internal
            type(nek_dvector), allocatable :: force
            complex(dp) :: alpha
            real(dp) :: sign
      ! Set the sign (adjoint or direct).
            sign = merge(-1.0_dp, 1.0_dp, adjoint)
            allocate(force); call force%init()
            time = 0.0_dp; lastep = 0; fintim = param(10)
            do istep = 1, nsteps
      ! Forcing at the current time: Re(alpha*forcing) = Re(alpha) forcing%re - Im(alpha) forcing%im
               alpha = exp(sign*im_cdp*omega*time)
               call force%axpby( real(alpha, dp), forcing%re, 0.0_dp)
               call force%axpby(-aimag(alpha),    forcing%im, 1.0_dp)
               call set_neklab_forcing(force%vx, force%vy, force%vz, ipert=1)
      ! Nek5000 step.
               call nek_advance()
            end do
            call zero_neklab_forcing()
            call force%free(); deallocate(force)
         end subroutine run_forced
      
         subroutine evaluate_rhs(b, forcing, omega, adjoint)
      ! b: forced response at t = tau from a zero initial condition.
            type(nek_dvector), intent(inout) :: b
            type(nek_zvector), intent(in) :: forcing
            real(dp), intent(in) :: omega
            logical, intent(in) :: adjoint
            if (adjoint) then
               ifadj = .true.; call bcast(ifadj, lsize)
            end if
            call opzero(vxp, vyp, vzp)
            call run_forced(forcing, omega, adjoint)
            call nek2vec(b, vxp, vyp, vzp, prp, tp)
            if (adjoint) then
               ifadj = .false.; call bcast(ifadj, lsize)
            end if
         end subroutine evaluate_rhs
      
         subroutine solve_resolvent_real_part(x, exptA, b, adjoint)
      ! Solve (I - exptA) x = b with GMRES.
            type(nek_dvector), intent(inout) :: x
            type(exptA_linop), intent(in) :: exptA
            type(nek_dvector), intent(inout) :: b
            logical, intent(in) :: adjoint
      ! Local variables.
            type(gmres_dp_opts) :: opts
            integer :: info
            type(axpby_linop_rdp) :: S
            real(dp), parameter :: tol = 1.0e-6_dp
      ! Initialize S = I - exptA.
      ! Built component-wise: the positional structure constructor crashes gfortran 13
      ! (ICE in fold_convert_loc) because of the private components of abstract_linop.
            S%A = Id_rdp(); S%B = exptA
            S%alpha = 1.0_dp; S%beta = -1.0_dp
            call x%zero()
      ! GMRES call.
            call logger_setup(nio=0, log_level=information_level, log_stdout=.true., log_timestamp=.true.)
            opts = gmres_dp_opts(kdim=64)
            call gmres(S, b, x, info, options=opts, atol=1.0e-12_dp, rtol=tol, transpose=adjoint)
         end subroutine solve_resolvent_real_part
      
         subroutine evaluate_imaginary_part(y, forcing, omega, x, adjoint)
      ! y: response at t = tau/4 (exptA%tau) from the initial condition x.
            type(nek_dvector), intent(inout) :: y
            type(nek_zvector), intent(in) :: forcing
            real(dp), intent(in) :: omega
            type(nek_dvector), intent(in) :: x
            logical, intent(in) :: adjoint
            if (adjoint) then
               ifadj = .true.; call bcast(ifadj, lsize)
            end if
            call vec2nek(vxp, vyp, vzp, prp, tp, x)
            call run_forced(forcing, omega, adjoint)
            call nek2vec(y, vxp, vyp, vzp, prp, tp)
            if (adjoint) then
               ifadj = .false.; call bcast(ifadj, lsize)
            end if
         end subroutine evaluate_imaginary_part
      end submodule