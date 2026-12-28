      submodule(neklab_linops) floquet_common
      !! Code of the two Floquet operators (floquet_operator[_temp].f90):
      !!
      !!    floquet_settings   tolerances
      !!    floquet_ready      checks of the orbit, solver set up for the linear runs
      !!    floquet_map        matvec / rmatvec: one linear period along the orbit
         implicit none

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

         module procedure floquet_ready
         ! internal
         character(len=128) :: msg
         integer :: nrst
         if (.not. orbit%is_ready) call nek_stop_error('The trajectory holds no orbit.', this_module, caller)
         if (if_temp) then
            if (orbit%nscal < 1) then
               msg = 'The trajectory has no temperature (nscal = 1 in its init).'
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

      ! Is it periodic?
         closure = orbit%closure()
         call log_setting('|X(T)-X(0)|/|X(0)|', closure, SRC_NONE, this_module, caller)
         if (closure > closure_warn) then
            write(msg,'(A,ES9.2,A)') 'The orbit does not close: ', closure, '. Is it converged, and the period the right one?'
            call nek_log_warning(msg, this_module, caller)
         end if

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
         call orbit%set_state(1, vx, vy, vz, t)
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
            msg = 'Operator used without an orbit: call attach.'
            call nek_stop_error(msg, this_module, caller)
         end if
         if (abs(tau - orbit%get_period()) > 1.0e-12_dp*orbit%get_period()) then
            msg = 'tau is not the period of the orbit: do not change it, call attach.'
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
               call orbit%set_state(1, vx, vy, vz, t)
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
               call orbit%set_state(n, vx, vy, vz, t)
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
            type(nek_linop_settings), intent(in) :: opts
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
