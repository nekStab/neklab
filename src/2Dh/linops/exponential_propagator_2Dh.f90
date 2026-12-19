      submodule(neklab_2Dh_linops) exponential_propagator_2Dh
      !! exp(tau A) of the linearised 2Dh equations: one integration of the
      !! 2Dh linear stepper over tau, about the fixed base flow self%baseflow.
      !!
      !! Same structure as the core exponential_propagator_temp (exptA_temp_linop):
      !! init resolves and logs the settings (set_option), sets the base flow and
      !! Nek for the perturbation solver; matvec/rmatvec set the base flow and
      !! Nek, integrate nsteps with the restart fields of vec_in, copy out and
      !! compute the restart fields of vec_out. The init routines are written
      !! out per operator, as in core; the matvec sequence is written once
      !! (run_real, run_complex) for the direct and adjoint of all three
      !! operators, which differ only by transpose and the step. What differs
      !! from core:
      !!   - the stepper: nek_advance_2Dh_axisym(alpha) / nek_advance_2Dh_planar
      !!     instead of nek_advance;
      !!   - nek_zvector in Re/Im slots 1, 2 for the complex operators;
      !!   - the solver setup of the package (init_2Dh_axisym/planar), torsion
      !!     taken from the solver, the W check of the planar operator;
      !!   - with torsion, the pressure is not propagated: prp is zeroed at the
      !!     start and the pressure of vec_out is zero (the origin's helix
      !!     operator).
         use stdlib_optval, only: optval
         use LightKrylov_Logger, only: type_error
         use neklab_logging, only: set_option, log_setting, SRC_NONE, SRC_USR, SRC_PAR, SRC_DEFAULT
         use neklab_nek_setup, only: setup_linear_solver, nek_status
         use neklab_nek_setup, only: nek_log_message, nek_log_information, nek_log_warning, nek_stop_error
         use neklab_2Dh_utils, only: nek2vec, vec2nek
         use neklab_2Dh_planar, only: init_2Dh_planar
         use neklab_2Dh_axisym, only: init_2Dh_axisym
         use neklab_2Dh_torsion, only: lambda_eq_zero, torsion_lambda
         use neklab_2Dh_stepper, only: nek_advance_2Dh_planar, nek_advance_2Dh_axisym
         implicit none
         include "SIZE"
         include "TOTAL"
         character(len=*), parameter :: this_module = 'neklab_2Dh_linops'
         integer, parameter :: STEP_AXISYM = 1, STEP_PLANAR = 2
      !! Kind of 2Dh stepper (step_2Dh).

      contains

      !====================================================================
      !     AXISYMMETRIC, REAL (alpha = 0)
      !====================================================================

         module procedure init_exptA_2Dh_axisym_real
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_real_init'
         logical :: silent_
         if (lpert > 1) call nek_log_message('lpert > 1: slot 2 runs as a decoupled copy '//
     &      '(twice the cost of an lpert = 1 build).', this_module, this_procedure)
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if
            call check_baseflow(self%baseflow, self%tau, p)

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

         ! recompute_dt
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)

         ! 2Dh solver (no-op if already done)
            call init_2Dh_axisym(.true.)

         ! For the baseflow field for dt/nsteps/cfl computation.
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_information('Set self%baseflow -> vx, vy, vz, pr, t', m, p)
         ! Setup Nek5000 for perturbation solver.
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure

         module procedure exptA_2Dh_axisym_matvec_real
         call run_real(self%baseflow, self%tau, self%opts,
     &                 vec_in, vec_out, .false., 'exptA_2Dh_axisym_real_matvec')
         end procedure

         module procedure exptA_2Dh_axisym_rmatvec_real
         call run_real(self%baseflow, self%tau, self%opts,
     &                 vec_in, vec_out, .true., 'exptA_2Dh_axisym_real_rmatvec')
         end procedure

         module procedure exptA_2Dh_axisym_compute_rst_real
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_real_compute_rst'
         select type (vec_out)
         type is (nek_dvector)
            call compute_rst_d(vec_out, nrst, this_procedure)
         class default
            call type_error('vec_out', 'nek_dvector', 'OUT', this_module, this_procedure)
         end select
         end procedure

         module procedure exptA_2Dh_axisym_get_rst_real
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_real_get_rst'
         select type (vec_in)
         type is (nek_dvector)
            call get_rst_d(vec_in, istep)
         class default
            call type_error('vec_in', 'nek_dvector', 'IN', this_module, this_procedure)
         end select
         end procedure

      !====================================================================
      !     AXISYMMETRIC, COMPLEX (any alpha, lpert = 2; torsion automatic)
      !====================================================================

         module procedure init_exptA_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_init'
         logical :: silent_
         if (lpert /= 2) call nek_stop_error('The complex 2Dh operator needs lpert = 2 '//
     &      '(Re and Im slots) in SIZE: recompile.', this_module, this_procedure)
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if
            call check_baseflow(self%baseflow, self%tau, p)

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

         ! recompute_dt
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)

         ! 2Dh solver (no-op if already done; activates torsion)
            call init_2Dh_axisym(.true.)
            self%torsion = .not. lambda_eq_zero
            call log_setting('alpha', self%alpha, SRC_USR, m, p)
            call log_setting('lambda (torsion)', torsion_lambda(), SRC_NONE, m, p)
            if (self%alpha == 0.0_dp) call nek_log_message('alpha = 0: Re and Im are '//
     &         'independent real problems (exptA_2Dh_axisym_linop_real does one at half the cost).',
     &         m, p)

         ! For the baseflow field for dt/nsteps/cfl computation.
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_information('Set self%baseflow -> vx, vy, vz, pr, t', m, p)
         ! Setup Nek5000 for perturbation solver.
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure

         module procedure exptA_2Dh_axisym_matvec
         call run_complex(self%baseflow, self%tau, self%opts, STEP_AXISYM, self%alpha,
     &                    .false., self%torsion, vec_in, vec_out, .false., 'exptA_2Dh_axisym_matvec')
         end procedure

         module procedure exptA_2Dh_axisym_rmatvec
         call run_complex(self%baseflow, self%tau, self%opts, STEP_AXISYM, self%alpha,
     &                    .false., self%torsion, vec_in, vec_out, .true., 'exptA_2Dh_axisym_rmatvec')
         end procedure

         module procedure exptA_2Dh_axisym_compute_rst
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_compute_rst'
         select type (vec_out)
         type is (nek_zvector)
            call compute_rst_z(vec_out, nrst, STEP_AXISYM, self%alpha, .false., this_procedure)
         class default
            call type_error('vec_out', 'nek_zvector', 'OUT', this_module, this_procedure)
         end select
         end procedure

         module procedure exptA_2Dh_axisym_get_rst
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_axisym_get_rst'
         select type (vec_in)
         type is (nek_zvector)
            call get_rst_z(vec_in, istep)
         class default
            call type_error('vec_in', 'nek_zvector', 'IN', this_module, this_procedure)
         end select
         end procedure

      !====================================================================
      !     PLANAR, COMPLEX (betaz /= 0, lpert = 2)
      !====================================================================

         module procedure init_exptA_2Dh_planar
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_planar_init'
         logical :: silent_, if_advW
         if (self%betaz == 0.0_dp) call nek_stop_error('betaz = 0 is a plain 2D problem with w '//
     &      'as a passive scalar: use exptA_temp_linop with the temperature as w.',
     &      this_module, this_procedure)
         if (lpert /= 2) call nek_stop_error('The planar 2Dh operator needs lpert = 2 '//
     &      '(Re and Im slots) in SIZE: recompile.', this_module, this_procedure)
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if
            call check_baseflow(self%baseflow, self%tau, p)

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

         ! recompute_dt
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)

         ! 2Dh solver (no-op if already done)
            call init_2Dh_planar(.true.)
            call log_setting('betaz', self%betaz, SRC_USR, m, p)

         ! For the baseflow field for dt/nsteps/cfl computation.
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_information('Set self%baseflow -> vx, vy, vz, pr, t', m, p)
         ! Spanwise advection by W (checked on the base flow)
            if_advW = check_W(self%if_advW)
            call log_setting('W advection', if_advW, src_W(self%if_advW), m, p)
         ! Setup Nek5000 for perturbation solver.
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure

         module procedure exptA_2Dh_planar_matvec
         call run_complex(self%baseflow, self%tau, self%opts, STEP_PLANAR, self%betaz,
     &                    self%if_advW, .false., vec_in, vec_out, .false., 'exptA_2Dh_planar_matvec')
         end procedure

         module procedure exptA_2Dh_planar_rmatvec
         call run_complex(self%baseflow, self%tau, self%opts, STEP_PLANAR, self%betaz,
     &                    self%if_advW, .false., vec_in, vec_out, .true., 'exptA_2Dh_planar_rmatvec')
         end procedure

         module procedure exptA_2Dh_planar_compute_rst
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_planar_compute_rst'
         select type (vec_out)
         type is (nek_zvector)
            call compute_rst_z(vec_out, nrst, STEP_PLANAR, self%betaz, check_W(self%if_advW),
     &                         this_procedure)
         class default
            call type_error('vec_out', 'nek_zvector', 'OUT', this_module, this_procedure)
         end select
         end procedure

         module procedure exptA_2Dh_planar_get_rst
         character(len=*), parameter :: this_procedure = 'exptA_2Dh_planar_get_rst'
         select type (vec_in)
         type is (nek_zvector)
            call get_rst_z(vec_in, istep)
         class default
            call type_error('vec_in', 'nek_zvector', 'IN', this_module, this_procedure)
         end select
         end procedure

      !====================================================================
      !     MATVEC / RMATVEC (shared by direct and adjoint)
      !====================================================================
      !! The core matvec sequence, written once:
      !!   check is_set; base flow -> v[xyz]; setup_linear_solver(transpose);
      !!   vec_in -> v[xyz]p; nsteps 2Dh steps with get_rst; v[xyz]p -> vec_out;
      !!   compute_rst.
      !! The adjoint differs only by transpose (ifadj in Nek): same wavenumber.

         subroutine step_2Dh(kind, wav, advW)
      !! One linear 2Dh step: axisymmetric at alpha = wav, or planar at
      !! betaz = wav with the W advection advW.
            integer, intent(in) :: kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW
            select case (kind)
            case (STEP_AXISYM)
               call nek_advance_2Dh_axisym(wav)
            case (STEP_PLANAR)
               call nek_advance_2Dh_planar(wav, advW)
            end select
         end subroutine step_2Dh

         subroutine setup_matvec(bf, tau, opts, transpose, proc)
      !! Base flow -> v[xyz] and Nek set up for the perturbation run.
            type(nek_dvector), intent(in) :: bf
            real(dp), intent(in) :: tau
            type(nek_linop_2Dh_settings), intent(in) :: opts
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: proc
            if (.not. opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, proc)
      ! Set baseflow.
            call vec2nek(vx, vy, vz, pr, t, bf)
      ! Set nek configuration (after the v[xzy] and v[xyz]p fields are updated)
            call setup_linear_solver(transpose         = transpose,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               endtime           = tau,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit)
         end subroutine setup_matvec

         subroutine run_real(bf, tau, opts, vec_in, vec_out, transpose, proc)
      !! Real propagator (alpha = 0).
            type(nek_dvector), intent(in) :: bf
            real(dp), intent(in) :: tau
            type(nek_linop_2Dh_settings), intent(in) :: opts
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: proc
            integer :: nrst
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)

                  nrst = abs(param(27)) - 1
                  call setup_matvec(bf, tau, opts, transpose, proc)

      ! Set initial condition for the linearized solver.
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
                  time = 0.0_dp
                  do istep = 1, nsteps
                     call step_2Dh(STEP_AXISYM, 0.0_dp, .false.)
                     ! Set restart fields if present.
                     if (istep <= nrst) call get_rst_d(vec_in, istep)
                  end do

      ! Copy the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
                  call compute_rst_d(vec_out, nrst, proc)

               class default
                  call type_error('vec_out', 'nek_dvector', 'OUT', this_module, proc)
               end select
            class default
               call type_error('vec_in', 'nek_dvector', 'IN', this_module, proc)
            end select
         end subroutine run_real

         subroutine run_complex(bf, tau, opts, kind, wav, advW_req, torsion,
     &                          vec_in, vec_out, transpose, proc)
      !! Complex propagators (Re/Im in slots 1, 2). Planar: the W advection is
      !! checked on the base flow (check_W). Torsion: the pressure is not
      !! propagated (prp zeroed at the start, pressure of vec_out zero; the
      !! restart steps continue from the state before that zeroing).
            type(nek_dvector), intent(in) :: bf
            real(dp), intent(in) :: tau
            type(nek_linop_2Dh_settings), intent(in) :: opts
            integer, intent(in) :: kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW_req, torsion
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: proc
            integer :: nrst
            logical :: advW
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)

                  nrst = abs(param(27)) - 1
                  call setup_matvec(bf, tau, opts, transpose, proc)
                  advW = .false.
                  if (kind == STEP_PLANAR) advW = check_W(advW_req)

      ! Set initial condition for the linearized solver (Re, Im slots).
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
                  if (torsion) call rzero(prp, lx2*ly2*lz2*lelv*lpert)

      ! Integrate the equations forward in time.
                  time = 0.0_dp
                  do istep = 1, nsteps
                     call step_2Dh(kind, wav, advW)
                     ! Set restart fields if present.
                     if (istep <= nrst) call get_rst_z(vec_in, istep)
                  end do

      ! Copy the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
                  if (torsion) call zero_pressure(vec_out)

      ! Compute restart fields.
                  call compute_rst_z(vec_out, nrst, kind, wav, advW, proc)

               class default
                  call type_error('vec_out', 'nek_zvector', 'OUT', this_module, proc)
               end select
            class default
               call type_error('vec_in', 'nek_zvector', 'IN', this_module, proc)
            end select
         end subroutine run_complex

      !====================================================================
      !     RESTART FIELDS (as core exptA_compute_rst / exptA_get_rst)
      !====================================================================

         subroutine compute_rst_d(vec_out, nrst, proc)
            type(nek_dvector), intent(inout) :: vec_out
            integer, intent(in) :: nrst
            character(len=*), intent(in) :: proc
            type(nek_dvector), allocatable :: vec_rst
            integer :: itmp
            real(dp) :: rtmp
            ! nothing to do without restart storage or for a first-order scheme
            if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
            call begin_extra_steps(nrst, itmp, rtmp, proc)
            allocate (vec_rst); call vec_rst%init()
            do istep = nsteps + 1, nsteps + nrst
               call step_2Dh(STEP_AXISYM, 0.0_dp, .false.)
               call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
               call vec_out%save_rst(vec_rst, istep - nsteps)
            end do
            call vec_rst%free(); deallocate (vec_rst)
            call end_extra_steps(itmp, rtmp)
         end subroutine compute_rst_d

         subroutine compute_rst_z(vec_out, nrst, kind, wav, advW, proc)
            type(nek_zvector), intent(inout) :: vec_out
            integer, intent(in) :: nrst, kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW
            character(len=*), intent(in) :: proc
            type(nek_zvector), allocatable :: vec_rst
            integer :: itmp
            real(dp) :: rtmp
            ! nothing to do without restart storage or for a first-order scheme
            if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
            call begin_extra_steps(nrst, itmp, rtmp, proc)
            allocate (vec_rst); call vec_rst%init()
            do istep = nsteps + 1, nsteps + nrst
               call step_2Dh(kind, wav, advW)
               call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
               call vec_out%save_rst(vec_rst, istep - nsteps)
            end do
            call vec_rst%free(); deallocate (vec_rst)
            call end_extra_steps(itmp, rtmp)
         end subroutine compute_rst_z

         subroutine get_rst_d(vec_in, istep_)
            type(nek_dvector), intent(in) :: vec_in
            integer, intent(in) :: istep_
            type(nek_dvector), allocatable :: vec_rst
            if (.not. vec_in%has_rst_fields()) return
            allocate (vec_rst); call vec_rst%init()
            call vec_in%get_rst(vec_rst, istep_)
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
            call vec_rst%free(); deallocate (vec_rst)
         end subroutine get_rst_d

         subroutine get_rst_z(vec_in, istep_)
            type(nek_zvector), intent(in) :: vec_in
            integer, intent(in) :: istep_
            type(nek_zvector), allocatable :: vec_rst
            if (.not. vec_in%has_rst_fields()) return
            allocate (vec_rst); call vec_rst%init()
            call vec_in%get_rst(vec_rst, istep_)
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
            call vec_rst%free(); deallocate (vec_rst)
         end subroutine get_rst_z

      !====================================================================
      !     HELPERS
      !====================================================================

         subroutine begin_extra_steps(nrst, itmp, rtmp, proc)
      !! Extend the run by nrst steps at the same dt (as core exptA_compute_rst).
      !! We don't need to reset the end time but we do it to get a clean logfile.
            integer, intent(in) :: nrst
            integer, intent(out) :: itmp
            real(dp), intent(out) :: rtmp
            character(len=*), intent(in) :: proc
            character(len=128) :: msg
            write (msg, '(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
            call nek_log_message(msg, this_module, proc)
            itmp = nsteps
            rtmp = time
            call setup_linear_solver(endtime      = time + nrst*dt,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
            nsteps = itmp
         end subroutine begin_extra_steps

         subroutine end_extra_steps(itmp, rtmp)
      !! Reset iteration count and time.
            integer, intent(in) :: itmp
            real(dp), intent(in) :: rtmp
            istep = itmp
            time = rtmp
            call setup_linear_solver(endtime      = time,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
         end subroutine end_extra_steps

         subroutine zero_pressure(vec)
      !! Pressure of a complex vector to zero (helix operator: the pressure is
      !! not propagated).
            type(nek_zvector), intent(inout) :: vec
            vec%re%pr = 0.0_dp
            vec%im%pr = 0.0_dp
         end subroutine zero_pressure

         subroutine check_baseflow(bf, tau, caller)
            type(nek_dvector), intent(in) :: bf
            real(dp), intent(in) :: tau
            character(len=*), intent(in) :: caller
            if (.not. allocated(bf%vx)) call nek_stop_error('No base flow: pass init(bf) or set '//
     &         'op%baseflow (an initialised nek_dvector) before init.', this_module, caller)
            if (tau <= 0.0_dp) call nek_stop_error('Set op%tau > 0 before init.', this_module, caller)
         end subroutine check_baseflow

         logical function check_W(if_advW_in) result(if_advW)
      !! Whether the spanwise advection by the base-flow W (in t) is on; stops
      !! if it was requested on a zero W, warns if W is non-zero and it was not
      !! requested. Evaluated on the base flow in place (after vec2nek).
            logical, intent(in) :: if_advW_in
            character(len=*), parameter :: this_procedure = 'check_W'
            real(dp) :: wmax
            real(dp), external :: glamax
            wmax = glamax(t(1, 1, 1, 1, 1), lx1*ly1*lz1*nelv)
            if_advW = if_advW_in
            if (wmax < wtol_2Dh .and. if_advW_in) then
               call nek_stop_error('W advection is enabled, but the W field is zero.',
     &            this_module, this_procedure)
            else if (wmax >= wtol_2Dh .and. .not. if_advW_in) then
               call nek_log_warning('The W field is nonzero but W advection is disabled.',
     &            this_module, this_procedure)
            end if
         end function check_W

         integer pure function src_W(if_advW_in) result(src)
      !! Source tag of the W-advection switch: set by the user if on.
            logical, intent(in) :: if_advW_in
            src = merge(SRC_USR, SRC_DEFAULT, if_advW_in)
         end function src_W

      end submodule exponential_propagator_2Dh