      submodule(neklab_linops) floquet_common
      !! Code of the two Floquet operators (floquet_operator[_temp].f90):
      !!
      !!    floquet_settings   tolerances and CFL target
      !!    floquet_record     init: one nonlinear period, recorded
      !!    floquet_ready      checks of the orbit, solver set up for the linear runs
      !!    floquet_map        matvec / rmatvec: one linear period along the orbit
         implicit none

         real(dp), parameter :: vel_tiny = 1.0e-6_dp
      !! No base velocity below this maximum: no CFL to take dt from (as setup_nek).
         real(dp), parameter :: closure_warn = 1.0e-4_dp
      !! Warn if |X(T) - X(0)| / |X(0)| is larger.
         real(dp), parameter :: fluct_min = 1.0e-6_dp
      !! Stop if the base flow changes less than this over the period.

      contains

         module procedure floquet_settings
         associate (m => this_module)
         ! minimal tolerances: from the .par at every init (keep=.false.)
            call set_option('min values for ptol', opts%ptol_min_par, param(21), SRC_PAR, m, caller, keep=.false.)
            call set_option('min values for vtol', opts%vtol_min_par, param(22), SRC_PAR, m, caller, keep=.false.)
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_PAR, m, caller, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('vtol/ptol ratio', opts%p2v_factor, param(22)/param(21), SRC_PAR, m, caller, p2v_factor)
         ! tolerances: vtol = ptol * vtol/ptol ratio
            call set_option('pressure tol', opts%ptol, param(21), SRC_PAR, m, caller, ptol)
            opts%vtol = opts%ptol * opts%p2v_factor
            param(21) = opts%ptol
            param(22) = opts%vtol
            call log_setting('velocity tol', opts%vtol, SRC_NONE, m, caller)
         end associate
         end procedure floquet_settings

         module procedure floquet_record
         ! internal
         type(nek_dvector), allocatable :: xT
         integer, allocatable :: scalars(:)
         character(len=128) :: msg
         real(dp) :: vmax
         integer :: n, nst
         logical :: variable
         real, external :: glamax
         if (period <= 0.0_dp) call nek_stop_error('The period must be positive.', this_module, caller)
         associate (m => this_module)
            call log_setting('baseflow norm', bf%norm(), SRC_USR, m, caller)
            call log_setting('period', period, SRC_USR, m, caller, vfmt='F20.8')
            call set_option('variable dt', opts%variable_dt, .true., SRC_DEFAULT, m, caller, variable_dt)
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, caller, recompute_dt)
         ! storage (the mode goes back to BF_SNAPSHOT when omitted)
            call set_option('baseflow mode', opts%baseflow_mode, BF_SNAPSHOT, SRC_DEFAULT, m, caller, baseflow_mode, keep=.false.)
            call set_option('bf memory budget [MB]', opts%bf_mem_budget_mb, bf_mem_budget_mb_default,
     &                      SRC_DEFAULT, m, caller, bf_mem_budget_mb)
         end associate

      ! Storage of the orbit, rebuilt at every init.
         if (allocated(orbit)) then
            call orbit%clear()
            deallocate(orbit)
         end if
         allocate(scalars(merge(1, 0, if_temp)))
         if (if_temp) scalars = 1
         select case (opts%baseflow_mode)
         case (BF_SNAPSHOT)
            call set_option('bf disk limit [GB]', opts%bf_disk_max_gb, bf_disk_max_gb_default, SRC_DEFAULT, this_module, caller, bf_disk_max_gb)
            call set_option('ignore disk limit', opts%bf_ignore_disk_limit, .false., SRC_DEFAULT, this_module, caller, bf_ignore_disk_limit)
            allocate(nek_snapshot_trajectory :: orbit)
         case (BF_FOURIER)
            call set_option('fourier_kmax', opts%fourier_kmax, bf_fourier_kmax_default, SRC_DEFAULT, this_module, caller, fourier_kmax)
            call set_option('fourier_tol', opts%fourier_tol, bf_fourier_tol_default, SRC_DEFAULT, this_module, caller, fourier_tol)
            allocate(nek_fourier_trajectory :: orbit)
         case default
            write(msg,'(A,I0,A)') 'Unknown baseflow_mode ', opts%baseflow_mode, ' (BF_SNAPSHOT or BF_FOURIER; analytical base flow: use attach).'
            call nek_stop_error(msg, this_module, caller)
         end select
         select type (orbit)
         type is (nek_snapshot_trajectory)
            call orbit%init(scalars=scalars, mem_budget_mb=opts%bf_mem_budget_mb, disk_max_gb=opts%bf_disk_max_gb, ignore_disk_limit=opts%bf_ignore_disk_limit)
         type is (nek_fourier_trajectory)
            call orbit%init(kmax=opts%fourier_kmax, tol=opts%fourier_tol, scalars=scalars, mem_budget_mb=opts%bf_mem_budget_mb)
         end select

      ! Initial condition, and what sets dt.
         call vec2nek(vx, vy, vz, pr, t, bf)
         n = lx1*ly1*lz1*nelv
         vmax = max(glamax(vx, n), glamax(vy, n))
         if (if3d) vmax = max(vmax, real(glamax(vz, n), dp))
         variable = opts%variable_dt .and. vmax >= vel_tiny
         if (opts%variable_dt .and. .not. variable) then
            msg = 'No base velocity at t = 0: constant dt, from the current dt (.par).'
            call nek_log_information(msg, this_module, caller)
         end if
         if (.not. variable .and. (.not. opts%recompute_dt .or. vmax < vel_tiny)) then
         ! current dt, reduced to a divisor of the period (setup_nek stops if dt <= 0)
            if (dt > 0.0_dp) then
               nst = ceiling(period/dt*(1.0_dp - 1.0e-12_dp))
               dt = period/real(nst, dp)
            end if
         end if

      ! One period of the nonlinear equations.
         call setup_nonlinear_solver(variable_dt       = variable,
     &                               recompute_dt      = opts%recompute_dt,
     &                               solve_temperature = if_temp,
     &                               endtime           = period,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol,
     &                               silent            = .true.)
         call orbit%record_period(bf, period, variable)

      ! Is it periodic?
         allocate(xT); call xT%init()
         call nek2vec(xT, vx, vy, vz, pr, t)
         call xT%sub(bf)
         closure = xT%norm()/max(bf%norm(), tiny(1.0_dp))
         call xT%free(); deallocate(xT)
         call log_setting('|X(T)-X(0)|/|X(0)|', closure, SRC_NONE, this_module, caller)
         if (closure > closure_warn) then
            write(msg,'(A,ES9.2,A)') 'The orbit does not close: ', closure, '. Is bf converged, and the period that of bf?'
            call nek_log_warning(msg, this_module, caller)
         end if
         end procedure floquet_record

         module procedure floquet_ready
         ! internal
         character(len=128) :: msg
         integer :: nrst
         call check_heat(if_temp, caller)
         if (.not. orbit%is_ready) call nek_stop_error('The trajectory holds no orbit.', this_module, caller)
         if (if_temp) then
            if (.not. any(orbit%fields%scalars == 1)) then
               msg = 'The trajectory has no temperature (scalars = [1] in its init).'
               call nek_stop_error(msg, this_module, caller)
            end if
         end if
         nrst = abs(int(param(27))) - 1
         if (orbit%get_nsteps() <= nrst) then
            msg = 'Too few steps per period for the time scheme.'
            call nek_stop_error(msg, this_module, caller)
         end if
         tau = orbit%get_period()
         call log_setting('period', tau, SRC_NONE, this_module, caller, vfmt='F20.8')
         call log_setting('steps per period', orbit%get_nsteps(), SRC_NONE, this_module, caller)

      ! A steady base flow is a mistake: wrong bf, a forcing that ignores time, ...
         fluctuation = orbit%fluctuation()
         call log_setting('base flow fluctuation', fluctuation, SRC_NONE, this_module, caller)
         if (fluctuation < fluct_min) then
            write(msg,'(A,ES9.2,A)') 'The base flow does not change over the period (relative change ',
     &         fluctuation, '): use exptA_linop / exptA_temp_linop.'
            call nek_stop_error(msg, this_module, caller)
         end if

      ! Setup Nek5000 for the perturbation solver.
         call orbit%replay_start()
         call orbit%set_state(1)
         call setup_replay(opts, tau, .false., if_temp)
         call orbit%replay_end()
         if (.not. optval(silent, .false.)) call nek_status(.true.)
         opts%is_set = .true.
         end procedure floquet_ready

         module procedure floquet_map
         ! internal
         type(nek_dvector), allocatable :: vec_rst
         character(len=128) :: msg
         real(dp) :: tend
         integer :: nst, nrst, irst
         logical :: save_rst
         if (.not. opts%is_set) then
            msg = 'Operator used uninitialized: call init or attach.'
            call nek_stop_error(msg, this_module, caller)
         end if
         if (abs(tau - orbit%get_period()) > 1.0e-12_dp*orbit%get_period()) then
            msg = 'tau is not the period of the orbit: do not change it, call init or attach.'
            call nek_stop_error(msg, this_module, caller)
         end if
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

               nst      = orbit%get_nsteps()
               nrst     = abs(int(param(27))) - 1
               save_rst = nrst > 0 .and. vec_out%has_rst_storage()

      ! End time, beyond T with the extra steps of the restart fields.
               call orbit%replay_start(reverse=trans)
               tend = tau
               if (save_rst) then
                  do irst = 1, nrst
                     tend = tend + orbit%grid%get_dt(orbit%step_of(nst + irst))
                  end do
               end if

      ! Set nek configuration, with the base flow of the first step.
               call orbit%set_state(1)
               call setup_replay(opts, tend, trans, if_temp)

      ! Set initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the linearized equations along the orbit.
               time = 0.0_dp
               do istep = 1, nst
                  call set_baseflow(istep)
                  call nek_advance()
      ! Set restart fields if present.
                  if (istep <= nrst) call LNS_get_rst(vec_in, istep)
               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Restart fields: go on along the orbit, u(T + s) = u(s).
               if (save_rst) then
                  allocate(vec_rst); call vec_rst%init()
                  do irst = 1, nrst
                     istep = nst + irst
                     call set_baseflow(istep)
                     call nek_advance()
                     call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
                     call vec_out%save_rst(vec_rst, irst)
                  end do
                  call vec_rst%free(); deallocate(vec_rst)
                  istep = nst; time = tau
                  param(10) = tau; fintim = tau; lastep = 0
               end if
               call orbit%replay_end()

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module,caller)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module,caller)
         end select

         contains

            subroutine set_baseflow(n)
      !! Base flow and dt of replay step n (reversed for the adjoint).
               integer, intent(in) :: n
               call orbit%set_state(n)
               if (trans .and. if_temp) call gradm1(dTdx, dTdy, dTdz, t)
            end subroutine set_baseflow
         end procedure floquet_map

      !---------------------------------------------------
      !-----     PRIVATE HELPERS                     -----
      !---------------------------------------------------

         subroutine setup_replay(opts, endtime, trans, if_temp)
      !! Nek for the linear runs, after set_state(1). Constant dt as far as the
      !! setup is concerned: set_state forces the dt of every step, so no CFL is
      !! needed (nor available without base velocity).
            type(nek_floquet_settings), intent(in) :: opts
            real(dp), intent(in) :: endtime
            logical, intent(in) :: trans
            logical, intent(in) :: if_temp
            dt = abs(param(12))
            call setup_linear_solver(transpose         = trans,
     &                               solve_baseflow    = .false.,
     &                               solve_temperature = if_temp,
     &                               silent            = .true.,
     &                               endtime           = endtime,
     &                               variable_dt       = .false.,
     &                               recompute_dt      = .false.,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
         end subroutine setup_replay

      end submodule floquet_common
