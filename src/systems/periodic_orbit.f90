      submodule(neklab_systems) periodic_orbit
      !! Periodic orbits: residual F(X) = Phi_T(X) - X with a phase condition,
      !! and its bordered Jacobian.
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
            call set_option('endtime', opts%endtime, param(10), SRC_PAR, m, p, endtime, vfmt='F20.8')
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_PAR, m, p, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('vtol/ptol ratio', opts%p2v_factor, param(22)/param(21), SRC_PAR, m, p, p2v_factor)
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)
            call set_option('newton_tol_factor', opts%newton_tol_factor, 0.1_dp, SRC_DEFAULT, m, p, newton_tol_factor)
            call set_option('n_land', opts%n_land, bf_n_land_default, SRC_DEFAULT, m, p, n_land)
            call set_option('land_factor', opts%land_factor, bf_land_factor_default, SRC_DEFAULT, m, p, land_factor)
            if (opts%n_land < 1 .or. opts%land_factor <= 0.0_dp) then
               msg = 'n_land >= 1 and land_factor > 0 required.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if

            ! base flow of the linearised runs (the mode goes back to BF_SNAPSHOT when omitted)
            call set_option('baseflow mode', opts%baseflow_mode, BF_SNAPSHOT, SRC_DEFAULT, m, p, baseflow_mode, keep=.false.)
            if (opts%baseflow_mode /= BF_SNAPSHOT .and. opts%baseflow_mode /= BF_FOURIER) then
               write(msg,'(A,I0,A)') 'Unknown baseflow_mode ', opts%baseflow_mode, ' (BF_SNAPSHOT or BF_FOURIER).'
               call nek_stop_error(msg, m, p)
            end if
            call set_option('bf memory budget [MB]', opts%bf_mem_budget_mb, bf_mem_budget_mb_default, SRC_DEFAULT, m, p, bf_mem_budget_mb)
            if (opts%baseflow_mode == BF_SNAPSHOT) then
               call set_option('bf disk limit [GB]', opts%bf_disk_max_gb, bf_disk_max_gb_default, SRC_DEFAULT, m, p, bf_disk_max_gb)
               call set_option('ignore disk limit', opts%bf_ignore_disk_limit, .false., SRC_DEFAULT, m, p, bf_ignore_disk_limit)
            else
               call set_option('fourier_kmax', opts%fourier_kmax, bf_fourier_kmax_default, SRC_DEFAULT, m, p, fourier_kmax)
               call set_option('fourier_tol', opts%fourier_tol, bf_fourier_tol_default, SRC_DEFAULT, m, p, fourier_tol)
            end if
            if (present(fourier_stride)) call nek_log_warning('fourier_stride is ignored: the Fourier storage uses every step.', m, p)

            call set_option('outpost_BF', opts%outpost_BF, .false., SRC_DEFAULT, m, p, outpost_BF)
            call set_option('verbose', opts%verbose, .false., SRC_DEFAULT, m, p, verbose)

            ! the storage is (re)built at the next residual evaluation
            opts%bf_stamp = opts%bf_stamp + 1
            opts%is_set = .true.
         end associate
         ! Phase reference and trajectory of an earlier system are not valid any more
         if (allocated(self%jacobian)) then
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)
               call clear_phase_reference(jac)
               if (allocated(jac%bf)) call jac%bf%clear()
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
      !! Write the recorded base flow: the Fourier modes (BF_FOURIER) or the time
      !! grid (BF_SNAPSHOT).
            character(len=*), parameter :: this_procedure = 'outpost_fourier_upo'
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)
               if (.not. allocated(jac%bf)) then
                  call nek_log_warning('No base flow recorded yet.', this_module, this_procedure)
                  return
               end if
               call jac%bf%outpost(prefix)
            class default
               call type_error('self%jacobian','nek_upo_jacobian','IN', this_module, this_procedure)
            end select
         end procedure

         module procedure nonlinear_map_UPO
         character(len=*), parameter :: this_procedure = 'nonlinear_map_UPO'
         character(len=128) :: msg
         real(dp) :: ptol, vtol
         integer :: nest, iland
         logical :: landing, rec
         if (.not. self%opts%is_set) call nek_stop_error('System used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_ext_dvector)
            select type (vec_out)
            type is (nek_ext_dvector)
            select type (jac => self%jacobian)
            type is (nek_upo_jacobian)

               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)
               call setup_trajectory(jac, self%opts)

      ! Set the initial condition for the nonlinear solver.
               call vec2nek(vx, vy, vz, pr, t, vec_in)

      ! Set appropriate tolerances and Nek status.
               call setup_nonlinear_solver(recompute_dt = self%opts%recompute_dt,
     &                                     variable_dt  = .true.,
     &                                     endtime      = vec_in%T,
     &                                     cfl_limit    = self%opts%cfl_limit,
     &                                     ptol         = ptol,
     &                                     vtol         = vtol)
               write (msg, '(A,F9.6)') 'Current period estimate, T = ', vec_in%T
               call nek_log_message(msg, this_module, this_procedure)

      ! Initialise baseflow recoding
               nest = ceiling(vec_in%T/dt) + self%opts%n_land
               time = 0.0_dp
               istep = 0; iland = 0
               landing = .false.
               call jac%bf%begin(vec_in%T, nsteps_estimate=nest)
               
      ! Integrate one period and record
               do while (lastep == 0 .and. time < vec_in%T)
                  istep = istep + 1
                  if (.not. landing .and. istep > 2) then
                     ! adapt dt to land on T
                     call jac%bf%check_landing(dt, landing, time, vec_in%T, 
     &                                         self%opts%n_land, self%opts%land_factor)
                     param(12) = -dt
                  end if

                  ! record fields
                  call jac%bf%record_fields()
                  
                  ! step
                  call nek_advance()

                  ! record consumed time step
                  call jac%bf%record_dt(count_stats=.not. landing)

                  if (landing) then
                     iland = iland + 1
                     if (iland == self%opts%n_land) lastep = 1
                  end if
               end do
               
      ! Close the baseflow recording and outpost if requested
               call jac%bf%finish(vec_in)
               if (self%opts%outpost_BF) call jac%bf%outpost('fbf')

      ! Copy the final solution to vector
               call nek2vec(vec_out, vx, vy, vz, pr, t)

      ! f(X(T)) for the border of the Jacobian (vx, vy, vz hold X(T) here)
               call compute_fdot(jac%fdot_end)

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

         module procedure jac_direct_map
            call upo_jac_map(self, vec_in, vec_out, trans=.false., caller='jac_direct_map')
         end procedure jac_direct_map

         module procedure jac_adjoint_map
            call upo_jac_map(self, vec_in, vec_out, trans=.true., caller='jac_adjoint_map')
         end procedure jac_adjoint_map

         module procedure jac_upo_compute_rst
      !! The nrst steps after T, for the restart fields of a multistep scheme:
      !! the replay goes on past N and wraps around the orbit (u(T+s) = u(s)).
            ! internal
            character(len=*), parameter :: this_procedure = 'jac_upo_compute_rst'
            type(nek_ext_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            real(dp) :: endtime
            integer :: irst, nst
            select type(vec_out)
            type is (nek_ext_dvector)
               ! nothing to do without restart storage or for a first-order scheme
               if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
               if (.not. self%bf%replaying) then
                  msg = 'Restart steps outside a replay.'
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
               write(msg,'(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
               call nek_log_debug(msg, this_module, this_procedure)

               ! Current configuration (setup_linear_solver resets what is not passed).
               nst       = nsteps
               endtime   = param(10)
               call setup_linear_solver(endtime      = endtime + nrst*dt,
     &                                  transpose    = trans,
     &                                  recompute_dt = .false.,
     &                                  silent       = .true.)
               nsteps = nst

               allocate(vec_rst); call vec_rst%init()
               do irst = 1, nrst
                  istep = self%bf%get_nsteps() + irst
                  call self%bf%set_state(istep)                ! <- this is the main difference!
                  call nek_advance()
                  call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
                  call vec_out%save_rst(vec_rst, irst)
               end do
               call vec_rst%free(); deallocate(vec_rst)

               ! Reset iteration count and time
               call setup_linear_solver(endtime      = endtime,
     &                                  transpose    = trans,
     &                                  recompute_dt = .false.,
     &                                  silent       = .true.)
               istep = nst; time = endtime
            class default
               call type_error('vec_out','nek_ext_dvector','OUT',this_module, this_procedure)
            end select
         end procedure jac_upo_compute_rst

         module procedure jac_upo_get_rst
            character(len=*), parameter :: this_procedure = 'jac_get_rst'
            type(nek_ext_dvector), allocatable :: vec_rst
            select type(vec_in)
            type is (nek_ext_dvector)
               if (.not. vec_in%has_rst_fields()) return
               allocate(vec_rst); call vec_rst%init()
               call vec_in%get_rst(vec_rst, istep)
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
               call vec_rst%free(); deallocate(vec_rst)
            class default
               call type_error('vec_in','nek_ext_dvector','IN',this_module, this_procedure)
            end select
         end procedure jac_upo_get_rst
 
      !=====================================================================
      !     PRIVATE HELPERS
      !=====================================================================

         subroutine upo_jac_map(self, vec_in, vec_out, trans, caller)
         !! Bordered Jacobian of the period-T map (trans = .false.) and its
         !! transpose (trans = .true.), M = monodromy operator along X(t):
         !!
         !!    direct     [ M - I      f(X(T)) ] [dx]      transpose  [ M^T - I    f(x_ref) ] [v]
         !!               [ f(x_ref)^T    0    ] [dT]                 [ f(X(T))^T     0     ] [s]
         !!
         !! The base flow and the time steps are replayed from the recording of
         !! the last residual evaluation, which must be that of self%X.
            class(nek_upo_jacobian), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: caller
            ! internal
            real(dp) :: atol, vtol, ptol
            integer :: nrst, nst
            if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, caller)
            select type (vec_in)
            type is (nek_ext_dvector)
               select type (vec_out)
               type is (nek_ext_dvector)

               call require_trajectory(self, caller)
               if (.not. self%has_phase_ref) call nek_stop_error('Phase reference not set: evaluate '//
     &            'the system before using the Jacobian.', this_module, caller)
               nrst = abs(param(27)) - 1
               atol = param(22)
               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)
               nst = self%bf%get_nsteps()

      ! Base flow of the first step: sizes the solver setup (CFL). The time
      ! steps themselves are forced by set_state at every step.
               call self%bf%replay_start(reverse=trans)
               call self%bf%set_state(1)
               call setup_linear_solver(solve_baseflow = .false.,
     &                                  transpose      = trans,
     &                                  variable_dt    = .true.,
     &                                  endtime        = self%bf%get_period(),
     &                                  ptol           = ptol,
     &                                  vtol           = vtol)

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the linearised equations along the recorded trajectory.
               time = 0.0_dp
               do istep = 1, nst
                  call self%bf%set_state(istep)
                  call nek_advance()
                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)
               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields (continues the replay past T), end the replay.
               call self%compute_rst(vec_out, nrst, trans=trans)
               call self%bf%replay_end()

      ! [ M - I ] dx   or   [ M^T - I ] v
               call vec_out%sub(vec_in)

      ! Border
               if (trans) then
                  call vec_out%axpby(vec_in%T, self%fref_phase, 1.0_dp)
                  vec_out%T = vec_in%dot(self%fdot_end)
               else
                  call vec_out%axpby(vec_in%T, self%fdot_end, 1.0_dp)
                  vec_out%T = vec_in%dot(self%fref_phase)
               end if

      ! Reset tolerances
               param(22) = atol
               param(21) = atol * self%opts%p2v_factor

               class default
                  call type_error('vec_out','nek_ext_dvector','OUT',this_module, caller)
               end select
            class default
               call type_error('vec_in','nek_ext_dvector','IN',this_module, caller)
            end select
         end subroutine upo_jac_map

         subroutine setup_trajectory(jac, opts)
         !! Build the base-flow storage the settings ask for, unless it is
         !! already there (same opts%bf_stamp). Temperature is recorded with the
         !! velocity when it is solved.
            class(nek_upo_jacobian), intent(inout) :: jac
            type(nek_system_settings), intent(in) :: opts
            integer, allocatable :: scalars(:)
            if (allocated(jac%bf)) then
               if (jac%bf_stamp == opts%bf_stamp) return
               call jac%bf%clear()
               deallocate(jac%bf)
            end if
            if (ifheat) then
               scalars = [1]
            else
               allocate(scalars(0))
            end if
            select case (opts%baseflow_mode)
            case (BF_FOURIER)
               allocate(nek_fourier_trajectory :: jac%bf)
            case default
               allocate(nek_snapshot_trajectory :: jac%bf)
            end select
            select type (bf => jac%bf)
            type is (nek_fourier_trajectory)
               call bf%init(kmax=opts%fourier_kmax, tol=opts%fourier_tol, scalars=scalars,
     &                      mem_budget_mb=opts%bf_mem_budget_mb, verbose=opts%verbose)
            type is (nek_snapshot_trajectory)
               call bf%init(scalars=scalars, mem_budget_mb=opts%bf_mem_budget_mb,
     &                      disk_max_gb=opts%bf_disk_max_gb, ignore_disk_limit=opts%bf_ignore_disk_limit)
            end select
            jac%bf_stamp = opts%bf_stamp
            call jac%fdot_end%init()
         end subroutine setup_trajectory

         subroutine require_trajectory(jac, caller)
         !! Stop unless the recorded trajectory belongs to jac%X (and its period).
            class(nek_upo_jacobian), intent(in) :: jac
            character(len=*), intent(in) :: caller
            logical :: ok
            ok = allocated(jac%bf)
            if (ok) ok = jac%bf%matches(jac%X, get_period_abs(jac%X))
            if (.not. ok) call nek_stop_error('No recorded trajectory for jacobian%X: call '//
     &         'sys%eval(X, ...) once before using the Jacobian (Newton does this itself).',
     &         this_module, caller)
         end subroutine require_trajectory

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