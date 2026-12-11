      submodule(neklab_systems) periodic_orbit
         implicit none
      contains
         module procedure init_nek_upo_system
         character(len=*), parameter :: this_procedure = 'init_nek_upo_system'
         character(len=128) :: msg
         associate (opts => self%opts, m => this_module, p => this_procedure)
            ! minimal tolerances: from the .par at the first init only
            call set_option('min values for ptol', opts%ptol_min_par, param(21), SRC_PAR, m, p)
            call set_option('min values for vtol', opts%vtol_min_par, param(22), SRC_PAR, m, p)

            ! solver
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_PAR, m, p, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('vtol/ptol ratio', opts%p2v_factor, param(22)/param(21), SRC_PAR, m, p, p2v_factor)
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)
            call set_option('newton_tol_factor', opts%newton_tol_factor, 0.1_dp, SRC_DEFAULT, m, p,
     &                      newton_tol_factor)

            ! base flow of the linearised runs (the mode goes back to BF_COSOLVE when omitted)
            call set_option('baseflow mode', opts%baseflow_mode, BF_COSOLVE, SRC_DEFAULT, m, p,
     &                      baseflow_mode, keep=.false.)
            call set_option('fourier_kmax', opts%fourier_kmax, 32, SRC_DEFAULT, m, p, fourier_kmax)
            call set_option('fourier_tol', opts%fourier_tol, 1.0e-8_dp, SRC_DEFAULT, m, p, fourier_tol)
            call set_option('fourier_stride', opts%fourier_stride, 1, SRC_DEFAULT, m, p, fourier_stride)

            if (opts%baseflow_mode /= BF_COSOLVE .and. opts%baseflow_mode /= BF_FOURIER) then
               write(msg,'(A,I0)') 'Unknown baseflow_mode ', opts%baseflow_mode
               call nek_stop_error(msg, m, p)
            end if
            if (opts%baseflow_mode == BF_FOURIER .and. ifheat) call nek_stop_error(
     &         'baseflow_mode = BF_FOURIER does not support temperature yet.', m, p)

            call set_option('outpost_BF', opts%outpost_BF, .false., SRC_DEFAULT, m, p, outpost_BF)
            call set_option('verbose', opts%verbose, .false., SRC_DEFAULT, m, p, verbose)

            opts%is_set = .true.
         end associate
         ! Phase reference and Fourier modes of an earlier system are not valid any more
         if (allocated(self%jacobian)) then
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)
               call clear_phase_reference(jac)
               call jac%bf%clear()
            end select
         end if
         call nek_log_message("Phase reference cleared (set at next call of eval)", this_module, this_procedure)
         end procedure

         module procedure sync_nek_upo_jacobian
            character(len=*), parameter :: this_procedure = 'sync_nek_upo_jacobian'
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)
               jac%opts = self%opts
            class default
               call type_error('self%jacobian','nek_upo_jacobian','IN', this_module, this_procedure)
            end select
         end procedure

         module procedure outpost_fourier_upo
            character(len=*), parameter :: this_procedure = 'outpost_fourier_upo'
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)
               call jac%bf%outpost(prefix)
            class default
               call type_error('self%jacobian','nek_upo_jacobian','IN', this_module, this_procedure)
            end select
         end procedure

         module procedure nonlinear_map_UPO
         character(len=*), parameter :: this_procedure = 'nonlinear_map_UPO'
         character(len=128) :: msg
         real(dp) :: ptol, vtol
         logical :: store_bf
         if (.not. self%opts%is_set) call nek_stop_error('System used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_ext_dvector)
            select type (vec_out)
            type is (nek_ext_dvector)
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)

               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)
               store_bf = self%opts%baseflow_mode == BF_FOURIER

      ! Set the initial condition for the nonlinear solver.
               call vec2nek(vx, vy, vz, pr, t, vec_in)

      ! Set appropriate tolerances and Nek status.
               call setup_nonlinear_solver(recompute_dt = self%opts%recompute_dt,
     &                                     endtime      = vec_in%T,
     &                                     cfl_limit    = self%opts%cfl_limit,
     &                                     ptol         = ptol,
     &                                     vtol         = vtol)
               write (msg, '(A,F9.6)') 'Current period estimate, T = ', vec_in%T
               call nek_log_message(msg, this_module, this_procedure)

      ! Prepare the Fourier accumulators (BF_FOURIER)
               if (store_bf) then
                  call jac%bf%init(kmax   = self%opts%fourier_kmax,
     &                             period = vec_in%T,
     &                             dt_    = dt,
     &                             nsteps_= nsteps,
     &                             stride = self%opts%fourier_stride,
     &                             tol    = self%opts%fourier_tol)
               end if

      ! Integrate the nonlinear equations forward
               time = 0.0_dp
               do istep = 1, nsteps

                  if (store_bf) call jac%bf%accumulate(istep, vx, vy, vz)

                  call nek_advance()

               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vx, vy, vz, pr, t)

      ! Finalise the Fourier modes; f(X(T)) for the Jacobian.
               if (store_bf) then
                  call jac%bf%finalize(vec_in, vec_out, self%opts%verbose)
                  if (self%opts%outpost_BF) call jac%bf%outpost('fbf')
                  call compute_fdot(jac%bf%fdot_end)
               end if

      ! Evaluate residual F(X) - X.
               call vec_out%sub(vec_in)

      ! Phase condition: F_T = < f(x_ref), u - u_ref >
               if (.not. jac%has_phase_ref) call set_phase_reference(jac, vec_in)
               vec_out%T = vec_in%dot(jac%fref_phase) - jac%xref_phase%dot(jac%fref_phase)

            class default
               call type_error('self%jacobian','nek_upo_jacobian','IN',this_module,this_procedure)
            end select
            class default
               call type_error('vec_out','nek_ext_dvector','OUT',this_module,this_procedure)
            end select
         class default
            call type_error('vec_in','nek_ext_dvector','IN',this_module,this_procedure)
         end select
      ! sync options with jacobian
         call self%sync_jacobian()
         end procedure nonlinear_map_UPO

      !=====================================================================
      !     JACOBIAN: one bordered map for both base-flow modes and both directions
      !=====================================================================

         module procedure jac_direct_map
            character(len=*), parameter :: this_procedure = 'jac_direct_map'
            real(dp) :: atol, vtol, ptol
            integer :: nrst
            logical :: fourier
            character(len=128) :: msg
            type(nek_ext_dvector), allocatable :: fT
            if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, this_procedure)
            select type (vec_in)
            type is (nek_ext_dvector)
               select type (vec_out)
               type is (nek_ext_dvector)

               fourier = use_fourier(self, .false., this_procedure)
               nrst = abs(param(27)) - 1
               atol = param(22)
               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)

      ! Base flow at t = 0 (for BF_FOURIER only used to compute dt from the CFL
      ! condition, as in the nonlinear run).
               call abs_ext_vec2nek(vx, vy, vz, pr, t, self%X)

      ! Ensure correct nek status -> set end time.
               call setup_linear_solver(solve_baseflow = .not. fourier,
     &                                  transpose      = .false.,
     &                                  recompute_dt   = .false.,
     &                                  endtime        = get_period_abs(self%X),
     &                                  cfl_limit      = self%opts%cfl_limit,
     &                                  ptol           = ptol,
     &                                  vtol           = vtol)
               if (fourier .and. nsteps /= self%bf%nsteps) then
                  write(msg,'(2(A,I0))') 'nsteps mismatch between nonlinear sample and linear run!', self%bf%nsteps,' / ', nsteps
                  call nek_log_warning(msg, this_module, this_procedure)
               end if

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the linearised equations (+ the base flow if simultaneous).
               self%bf%in_use   = fourier
               self%bf%reversed = .false.
               time = 0.0_dp
               do istep = 1, nsteps

                  if (fourier) call self%bf%reconstruct(bf_time(self%bf, istep), vx, vy, vz)
                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst)
               self%bf%in_use   = .false.
               self%bf%reversed = .false.

      ! [ M - I ] dx   or   [ M^T - I ] v
               call vec_out%sub(vec_in)

      ! f(X(T)): stored with the modes, or one step from the end of the
      ! coupled run (vx, vy, vz hold X(T) here).
               allocate(fT); call fT%init()
               if (fourier) then
                  fT = self%bf%fdot_end
               else
                  call compute_fdot(fT)
               end if

      ! Phase reference f(x_ref) (normally set by the first residual evaluation)
               if (.not. self%has_phase_ref) then
                  if (fourier) call nek_stop_error('Phase reference not set.',
     &               this_module, this_procedure)
                  call set_phase_reference(self, self%X)
               end if

      ! Border
               call vec_out%axpby(vec_in%T, fT, 1.0_dp)
               vec_out%T = vec_in%dot(self%fref_phase)

      ! Reset tolerances
               param(22) = atol
               param(21) = atol * self%opts%p2v_factor

      ! memory management
               call fT%free(); deallocate(fT)

               class default
                  call type_error('vec_out','nek_ext_dvector','OUT',this_module, this_procedure)
               end select
            class default
               call type_error('vec_in','nek_ext_dvector','IN',this_module, this_procedure)
            end select
         end procedure jac_direct_map
      
         module procedure jac_adjoint_map
            character(len=*), parameter :: this_procedure = 'jac_adjoint_map'
            real(dp) :: atol, vtol, ptol
            integer :: nrst
            logical :: fourier
            type(nek_ext_dvector), allocatable :: fT
            character(len=128) :: msg
            if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, this_procedure)
            select type (vec_in)
            type is (nek_ext_dvector)
               select type (vec_out)
               type is (nek_ext_dvector)

               fourier = use_fourier(self, .true., this_procedure)
               nrst = abs(param(27)) - 1
               atol = param(22)
               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)

      ! Base flow at t = 0 (for BF_FOURIER only used to compute dt from the CFL
      ! condition, as in the nonlinear run).
               call abs_ext_vec2nek(vx, vy, vz, pr, t, self%X)

      ! Ensure correct nek status -> set end time.
               call setup_linear_solver(solve_baseflow = .not. fourier,
     &                                  transpose      = .true.,
     &                                  recompute_dt   = .false.,
     &                                  endtime        = get_period_abs(self%X),
     &                                  cfl_limit      = self%opts%cfl_limit,
     &                                  ptol           = ptol,
     &                                  vtol           = vtol)
               if (fourier .and. nsteps /= self%bf%nsteps) then
                  write(msg,'(2(A,I0))') 'nsteps mismatch between nonlinear sample and linear run!', self%bf%nsteps,' / ', nsteps
                  call nek_log_warning(msg, this_module, this_procedure)
               end if

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the linearised equations (+ the base flow if simultaneous).
               self%bf%in_use   = fourier
               self%bf%reversed = fourier
               time = 0.0_dp
               do istep = 1, nsteps

                  if (fourier) call self%bf%reconstruct(bf_time(self%bf, istep), vx, vy, vz)
                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst)
               self%bf%in_use   = .false.
               self%bf%reversed = .false.

      ! [ M - I ] dx   or   [ M^T - I ] v
               call vec_out%sub(vec_in)

      ! f(X(T)): stored with the modes, or one step from the end of the
      ! coupled run (vx, vy, vz hold X(T) here).
               allocate(fT); call fT%init()
               if (fourier) then
                  fT = self%bf%fdot_end
               else
                  call compute_fdot(fT)
               end if

      ! Phase reference f(x_ref) (normally set by the first residual evaluation)
               if (.not. self%has_phase_ref) then
                  if (fourier) call nek_stop_error('Phase reference not set.',
     &               this_module, this_procedure)
                  call set_phase_reference(self, self%X)
               end if

      ! Border
               call vec_out%axpby(vec_in%T, self%fref_phase, 1.0_dp)

      ! Reset tolerances
               param(22) = atol
               param(21) = atol * self%opts%p2v_factor

      ! memory management
               call fT%free(); deallocate(fT)

               class default
                  call type_error('vec_out','nek_ext_dvector','OUT',this_module, this_procedure)
               end select
            class default
               call type_error('vec_in','nek_ext_dvector','IN',this_module, this_procedure)
            end select
         end procedure jac_adjoint_map


         module procedure jac_compute_rst
            ! internal
            character(len=*), parameter :: this_procedure = 'jac_compute_rst'
            type(nek_ext_dvector), allocatable :: vec_rst
            type(nek_dvector), allocatable :: bf
            character(len=128) :: msg
            integer :: irst, itmp
            real(dp) :: rtmp
            logical :: fourier
            select type(vec_out)
            type is (nek_ext_dvector)
               ! nothing to do without restart storage or for a first-order scheme
               if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
               write(msg,'(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
               call nek_log_debug(msg, this_module, this_procedure)
               ! With the Fourier base flow, keep the same mode (direct/adjoint)
               ! and reconstruct the base flow instead of integrating it.
               fourier = self%bf%in_use
               ! We don't need to reset the end time but we do it to get a clean logfile
               itmp = nsteps
               rtmp = time
               if (fourier) then
                  call setup_linear_solver(solve_baseflow = .false.,
     &                                     transpose      = self%bf%reversed,
     &                                     endtime        = time + nrst*dt,
     &                                     silent         = .true.)
               else
                  call setup_linear_solver(solve_baseflow = .true.,
     &                                     endtime        = time + nrst*dt,
     &                                     silent         = .true.)
               end if
               nsteps = itmp
               allocate(bf, vec_rst); 
               call bf%init(); call vec_rst%init()
               call nek2vec(bf, vx, vy, vz, pr, t)
               do istep = nsteps + 1, nsteps + nrst
                  if (fourier) call self%bf%reconstruct(bf_time(self%bf, istep), vx, vy, vz)
                  call nek_advance()
                  irst = istep - nsteps
                  call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
                  call vec_out%save_rst(vec_rst, irst)
               end do
               call vec2nek(vx, vy, vz, pr, t, bf)
               call vec_rst%free(); call bf%free()
               deallocate(bf, vec_rst)
               ! Reset iteration count and time
               istep = itmp
               time  = rtmp
               if (fourier) then
                  call setup_linear_solver(solve_baseflow = .false.,
     &                                     transpose      = self%bf%reversed,
     &                                     endtime        = time,
     &                                     silent         = .true.)
               else
                  call setup_linear_solver(solve_baseflow = .true.,
     &                                     endtime        = time,
     &                                     silent         = .true.)
               end if
            class default
               call type_error('vec_out','nek_ext_dvector','OUT',this_module, this_procedure)
            end select
         end procedure

         module procedure jac_get_rst
            character(len=*), parameter :: this_procedure = 'jac_get_rst'
            type(nek_ext_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            select type(vec_in)
            type is (nek_ext_dvector)
               if (vec_in%has_rst_fields()) then
                  allocate(vec_rst); call vec_rst%init()
                  call vec_in%get_rst(vec_rst, istep)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
                  call vec_rst%free(); deallocate(vec_rst)
               end if
            class default
               call type_error('vec_in','nek_ext_dvector','IN',this_module, this_procedure)
            end select
         end procedure

      !=====================================================================
      !     PRIVATE HELPERS
      !=====================================================================

         logical function use_fourier(self, trans, caller) result(yes)
         !! Which base flow the linearised run uses.
         !!    direct:    BF_FOURIER with modes built from self%X; otherwise the
         !!               base flow is integrated alongside (warning in BF_FOURIER)
         !!    transpose: always the Fourier modes; stops if there are none for self%X
            class(nek_upo_jacobian), intent(in) :: self
            logical, intent(in) :: trans
            character(len=*), intent(in) :: caller
            if (trans) then
               if (self%opts%baseflow_mode /= BF_FOURIER) call nek_stop_error(
     &            'The adjoint of the period map needs the base flow backwards in '//
     &            'time: use baseflow_mode = BF_FOURIER.', this_module, caller)
               if (.not. self%bf%matches(self%X)) call nek_stop_error(
     &            'No Fourier base flow for jacobian%X: evaluate the system at X '//
     &            'before calling rmatvec.', this_module, caller)
               yes = .true.
               return
            end if
            yes = .false.
            if (self%opts%baseflow_mode /= BF_FOURIER) return
            yes = self%bf%matches(self%X)
            if (.not. yes) call nek_log_warning('Fourier base flow does not belong to '//
     &         'jacobian%X (no eval at X yet?): integrating the base flow instead.',
     &         this_module, caller)
         end function use_fourier


         real(dp) function bf_time(bf, istep_) result(tb)
         !! Time of the base flow used by the linearised step istep_.
         !! In nek_advance with ifbase the base flow is advanced BEFORE the
         !! perturbation, so step n of the simultaneous run sees u(n dt):
         !! the direct run uses the same. The adjoint step n is the transpose
         !! of the direct step N-n+1: it uses u((N-n+1) dt) = u(T - (n-1) dt).
            type(nek_fourier_baseflow), intent(in) :: bf
            integer, intent(in) :: istep_
            if (bf%reversed) then
               tb = bf%period - (istep_ - 1)*dt
            else
               tb = istep_*dt
            end if
         end function bf_time

         subroutine set_phase_reference(jac, x)
         ! Store x_ref and f(x_ref) in the Jacobian for the phase condition.
         ! Overwrites vx, vy, vz, pr, t (compute_fdot advances one step).
            class(nek_upo_jacobian), intent(inout) :: jac
            class(abstract_vector_rdp), intent(in) :: x
            character(len=*), parameter :: this_procedure = 'set_phase_reference'
            select type (x)
            type is (nek_ext_dvector)
               call jac%xref_phase%init()
               call jac%xref_phase%axpby(1.0_dp, x, 0.0_dp)   ! x_ref = x
               call jac%fref_phase%init()
               call abs_ext_vec2nek(vx, vy, vz, pr, t, x)
               call compute_fdot(jac%fref_phase)              ! sets fref_phase%T = 0
               jac%has_phase_ref = .true.
               call nek_log_message("Phase reference set", this_module, this_procedure)
            class default
               call type_error('x','nek_ext_dvector','IN',this_module, this_procedure)
            end select
         end subroutine set_phase_reference

         subroutine clear_phase_reference(jac)
            class(nek_upo_jacobian), intent(inout) :: jac
            call jac%xref_phase%free()
            call jac%fref_phase%free()
            jac%has_phase_ref = .false.
         end subroutine clear_phase_reference
      end submodule
