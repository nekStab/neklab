      module neklab_nek_setup
         use stdlib_optval, only: optval
         use stdlib_logger, only: debug_level, warning_level, information_level
      !---------------------------------------
      !-----     LightKrylov Imports     -----
      !---------------------------------------
      ! Default real kind.
         use LightKrylov, only: dp
         use LightKrylov_Logger
      ! Abstract types for real-valued vectors.
         use LightKrylov, only: abstract_vector_rdp
      ! Neklab vectors
         use neklab_vectors
         use neklab_logging
 
         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"
         private
         character(len=*), parameter, private :: this_module = 'neklab_nek_setup'
 
         integer, parameter :: lv = lx1*ly1*lz1*lelv
      !! Local number of grid points for the velocity mesh.
         integer, parameter :: lp = lx2*ly2*lz2*lelv
      !! Local number of grid points for the pressure mesh.
         integer, parameter :: lt = lx1*ly1*lz1*lelt
      !! Local number of grid points for the temperature/passive scalar mesh.
 
      ! Set up solver
         public :: setup_nek, setup_nonlinear_solver, setup_linear_solver, nek_status
      ! Utilities for logging
         public :: nek_log_message, nek_log_warning, nek_log_information, nek_log_debug, nek_stop_error
      ! Utilities for file handling
         public :: set_fldindex
      ! CFL with a registered transport velocity (2Dh torsion)
         public :: cfl_velocity_hook, set_cfl_velocity_hook, clear_cfl_velocity_hook
         public :: neklab_cfl, neklab_cfl_scale
 
         abstract interface
            subroutine cfl_velocity_hook(cx, cy, cz)
      !! Fills the velocity that sets the explicit advective limit.
               import :: dp, lv
               real(dp), dimension(lv), intent(out) :: cx, cy, cz
            end subroutine cfl_velocity_hook
         end interface
         procedure(cfl_velocity_hook), pointer, private :: cfl_hook => null()
         real(dp), dimension(lv), private :: cfl_cx, cfl_cy, cfl_cz
 
      contains
 
         subroutine set_cfl_velocity_hook(hook)
      !! Register the velocity used by every CFL neklab computes (recompute_dt,
      !! dt = 0, variable dt). Without a hook: (vx, vy, vz), as before.
            procedure(cfl_velocity_hook) :: hook
            cfl_hook => hook
            call nek_log_message('CFL velocity hook registered.', this_module, 'set_cfl_velocity_hook')
         end subroutine set_cfl_velocity_hook
 
         subroutine clear_cfl_velocity_hook()
            cfl_hook => null()
         end subroutine clear_cfl_velocity_hook
 
         subroutine neklab_cfl(cfl, dt_)
      !! compute_cfl on the hook velocity, or on (vx, vy, vz) without a hook.
            real(dp), intent(out) :: cfl
            real(dp), intent(in)  :: dt_
            if (associated(cfl_hook)) then
               call cfl_hook(cfl_cx, cfl_cy, cfl_cz)
               call compute_cfl(cfl, cfl_cx, cfl_cy, cfl_cz, dt_)
            else
               call compute_cfl(cfl, vx, vy, vz, dt_)
            end if
         end subroutine neklab_cfl
 
         real(dp) function neklab_cfl_scale() result(scl)
      !! CFL(vx, vy, vz) / CFL(hook) <= 1; 1 without a hook. Scales Nek's own CFL
      !! target in variable-dt runs (setdt sees only vx, vy, vz).
            real(dp) :: c0, c1
            scl = 1.0_dp
            if (.not. associated(cfl_hook)) return
            call compute_cfl(c0, vx, vy, vz, 1.0_dp)
            call neklab_cfl(c1, 1.0_dp)
            if (c1 > 0.0_dp) scl = min(1.0_dp, c0/c1)
         end function neklab_cfl_scale
 
 
         subroutine setup_nek(LNS, transpose, solve_baseflow, recompute_dt, variable_dt, endtime, vtol, ptol, cfl_limit, solve_temperature, silent)
            logical, intent(in) :: LNS
            logical, optional, intent(in) :: transpose
            logical :: transpose_
            logical, optional, intent(in) :: solve_baseflow
            logical :: solve_baseflow_
            logical, optional, intent(in) :: recompute_dt
            logical :: recompute_dt_
            logical, optional, intent(in) :: variable_dt
            logical :: variable_dt_
            real(dp), optional, intent(in) :: endtime
            real(dp) :: endtime_
            real(dp), optional, intent(in) :: vtol
            real(dp) :: vtol_
            real(dp), optional, intent(in) :: ptol
            real(dp) :: ptol_
            real(dp), optional, intent(in) :: cfl_limit
            real(dp) :: cfl_limit_
            logical, optional, intent(in) :: solve_temperature
            logical :: solve_temperature_
            logical, optional, intent(in) :: silent
            logical :: silent_
      ! internal
            character(len=*), parameter :: this_procedure = 'setup_nek'
            real(dp) :: dt_old
            integer :: idt, n, src
            integer :: imode
            logical :: changed
            character(len=20) :: dt_text
            integer, parameter :: max_idt = 200
            character(len=128) :: msg
            logical :: full_summary
            logical :: iffxdt
            common /FIXDT/ iffxdt
            logical :: if_vel_zero, if_t_zero, if_vel_tiny, if_t_tiny
            real(dp), parameter :: tiny_tol = 1e-6_dp 
            real, external :: glamax
            integer, parameter :: nstate = 7
            real(dp), save :: last_state(nstate, 3) = -huge(1.0_dp)
            real(dp) :: state(nstate)
 
      ! Only print summary if we switch from linear to nonlinear solvers or vice versa
            full_summary = .false.
 
            transpose_         = optval(transpose,         .false.)
            solve_baseflow_    = optval(solve_baseflow,    .false.)
            solve_temperature_ = optval(solve_temperature, .false.)
            endtime_    = optval(endtime,    param(10))
            ptol_       = optval(ptol,       param(21))
            vtol_       = optval(vtol,       param(22))
            cfl_limit_  = optval(cfl_limit,  param(26))
            silent_     = optval(silent,     .false.)
 
            n = lx1*ly1*lz1*nelv
            if_vel_zero = (glamax(vx, n) == 0.0_dp  .and. glamax(vy, n) == 0.0_dp)
            if_t_zero   = (glamax(t,  n) == 0.0_dp)
            if_vel_tiny = (glamax(vx, n) < tiny_tol .and. glamax(vy, n) < tiny_tol)
            if_t_tiny   = (glamax(t,  n) < tiny_tol)
            if (if3D) then
               if_vel_zero = if_vel_zero .and. glamax(vz, n) == 0.0_dp
               if_vel_tiny = if_vel_tiny .and. glamax(vz, n) < tiny_tol
            end if
            if (if_vel_zero) then
               recompute_dt_ = .false.
               write(msg, '(A,ES8.1,A)') 'Velocities are zero. dt =', dt, ' (.par)'
               if (ifaxis .and. if_t_zero) then
                  call nek_log_warning(msg, this_module, this_procedure)
               else
                  call nek_log_debug(msg, this_module, this_procedure)
               end if
            elseif (if_vel_tiny) then
               recompute_dt_  = .false.
               write(msg, '(A,ES8.1,A,F8.6,A)') 'Velocity amplitudes are tiny (max < ', tiny_tol, '). dt =', dt, ' (.par)'
               if (ifaxis .and. if_t_tiny) then
                  call nek_log_warning(msg, this_module, this_procedure)
               else
                  call nek_log_debug(msg, this_module, this_procedure)
               end if
            else
               recompute_dt_ = optval(recompute_dt, .false.)
            end if
            if (.not. recompute_dt_ .and. dt <= 0.0_dp) then
               write(msg, '(A,ES8.1,A,L1,A)') 'dt =', dt, ' (.par) and recompute_dt =', recompute_dt_, '.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
 
            variable_dt_ = optval(variable_dt, .false.)
 
            call nekgsync()
      
      ! general settings
            lastep = 0;
            if (LNS) then
               if (.not. ifpert) full_summary = .true.
               ifpert = .true.; call bcast(ifpert, lsize)
               ifadj  = transpose_;      call bcast(ifadj,  lsize)
               ifbase = solve_baseflow_; call bcast(ifbase, lsize)
      ! Force single perturbation mode.
               npert = param(31)
               write (msg, '(A,I0,A,I0)') 'Neklab '//trim(merge('single', 'multi ', param(31) == 1))//
     &            ' perturbation mode. lpert = ', lpert, ', npert = ', npert
               call nek_log_debug(msg, this_module, this_procedure)
               if (lpert /= npert) then
                  param(31) = lpert
                  npert = lpert
                  call nek_log_message('Neklab requires lpert (SIZE) = npert (.par) to work reliably. '//
     &               'Forcing npert=lpert.', this_module, this_procedure)
               end if
      ! Deactivate OIFS.
               if (ifchar) then
                  write (msg, '(A)') "OIFS is not available for linearized solver. Turning it off."
                  call nek_log_warning(msg, this_module, this_procedure)
                  ifchar = .false.
               end if
            else
               if (ifpert) full_summary = .true.
               ifpert = .false.; call bcast(ifpert, lsize)
            end if
            if (solve_temperature_) then
               ifheat = .true.; call bcast(ifheat, lsize)
            end if
 
      ! Set integration time
            if (endtime_ <= 0.0_dp) then
               write (msg, *) 'Invalid endtime specified. Endtime =', endtime_
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            param(10) = endtime_
 
      ! Force CFL to chosen limit
            src = src_of(present(cfl_limit), SRC_NONE)
            if (cfl_limit_ < 0.0_dp .or. cfl_limit_ > 0.5_dp) then
               write (msg, '(A,F10.6,A)') 'Invalid target CFL = ', cfl_limit_, '. Forcing it to 0.5.'
               call nek_log_warning(msg, this_module, this_procedure)
               cfl_limit_ = 0.5_dp
               src = SRC_FORCED
            end if
            param(26) = cfl_limit_
 
      ! Force constant timestep if requested
            if (variable_dt_) then
               iffxdt = .false.
               ! always recompute dt and flush the internal dtold variable
               call neklab_cfl(ctarg, 1.0_dp)
               dt = param(26)/ctarg
               call neklab_cfl(ctarg, dt)
               if (dt <= 0.0_dp) then
                  call nek_stop_error('dt = 0 and a zero velocity field: no CFL to take dt from. '//
     &            'Set dt > 0 in the .par or start from a non-zero field.', this_module, this_procedure)
               end if
               param(12) = abs(dt)
               dtinit = param(12)
               ! flush dtold in subs1.f
               fintim = huge(1.0_dp) ! this avoids to jump to lastep = 1 irrespective of the value of time
               call setdt            ! resets dt based on cfl and a maximum increase of 20% compared to dtold ...
               idt = 0
               do while (abs(param(12) - dt) > 0.0_dp) ! we need to repeat this until dt_in = dt_out
                  idt = idt + 1
                  if (idt > max_idt) then
                     call nek_log_debug('max_idt reached.', this_module, this_procedure)
                     exit
                  end if
                  dt = param(12)
                  call setdt
               end do
               call nek_log_debug('Flushed dtold (subs1.f/setdt).', this_module, this_procedure)
               ! set correct fintim
               fintim = param(10)
               if (fintim <= 0.0_dp) then
                  write (msg, '(A,ES15.8,A)') 'When using variable dt fintim (param(10)) must be set '//
     &               'to a valid value: fintim = ', fintim, '.'
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
               nsteps = 0
               dt_text = merge('read from baseflow', 'variable dt       ', LNS)
            else
               iffxdt = .true.
               if (dt <= 0.0_dp) then
                  if (if_vel_zero) call nek_stop_error('dt = 0 and a zero velocity field: '//
     &               'no CFL to take dt from. Set dt > 0 in the .par or start from a non-zero field.',
     &               this_module, this_procedure)
                  recompute_dt_ = .true.
               end if
               ! Recompute dt
               if (recompute_dt_) then
                  dt_old = dt
                  call neklab_cfl(ctarg, 1.0_dp)
                  dt = param(26)/ctarg; nsteps = ceiling(param(10)/dt)
                  dt = param(10)/nsteps; param(12) = dt
                  call neklab_cfl(ctarg, dt)
                  write (msg, '(A,F10.6)') 'Recomputed dt/nsteps from the target CFL and the current '//
     &               'base flow: effective CFL = ', ctarg
                  if (dt /= dt_old) then
                     call nek_log_information(msg, this_module, this_procedure)
                  else
                     call nek_log_debug(msg, this_module, this_procedure)
                  end if
               else
      ! dt may have been set to endtime/nsteps by an earlier call: guard the
      ! ceiling against round-off, so that the step count does not change.
                  nsteps = ceiling(param(10)/dt*(1.0_dp - 1.0e-12_dp))
                  param(12) = dt
               end if
               if (nsteps < 1) then
                  write (msg, '(A,ES15.8,A,ES15.8)') 'invalid step count: dt = ', dt, ', endtime = ', param(10)
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
               fintim = nsteps*dt
               param(12) = -abs(param(12))
            end if
 
      ! Set tolerances if requested
            param(21) = ptol_; TOLPDF = param(21); call bcast(TOLPDF,wdsize)
            param(22) = vtol_; TOLHDF = param(22); call bcast(TOLHDF,wdsize)
            restol(:) = param(22); call bcast(restol, (ldimt1+1)*wdsize)
            atol(:) = param(22); call bcast(atol, (ldimt1+1)*wdsize)
 
      ! Broadcast parameters
            call bcast(param, 200*wdsize)

            if (.not. silent_) then
               imode = 1
               if (LNS) imode = merge(3, 2, transpose_)
               state = [param(10), param(26), param(12), real(nsteps, dp), param(21), param(22),
     &                  merge(1.0_dp, 0.0_dp, LNS .and. solve_baseflow_)]
               changed = any(state /= last_state(:, imode))
               last_state(:, imode) = state

               if (full_summary) then
                  call nek_status(.true.)
               else
                  if (nid == 0) then
                     print *, ''
                     print '("neklab ",A)', '################## SETUP NEK ###################'
                     print *, ''
                  end if
                  call log_setting('Set integration time', param(10), src_of(present(endtime), SRC_NONE),
     &                          this_module, this_procedure, vfmt='F20.8', lk=changed)
                  call log_setting('Set CFL limit', param(26), src, this_module, this_procedure,
     &                          vfmt='F20.8', lk=changed)
                  if (variable_dt_) then
                     call log_setting('Set timestep', dt_text, SRC_NONE, this_module, this_procedure, lk=changed)
                     if (.not. LNS) call log_setting('Set fintim', fintim, SRC_NONE, this_module, this_procedure,
     &                                            vfmt='F20.8', lk=changed)
                  else
                     call log_setting('Force constant timestep', -param(12), SRC_NONE, this_module, this_procedure,
     &                             lk=changed)
                     call log_setting('Set fintim', fintim, SRC_NONE, this_module, this_procedure,
     &                             vfmt='F20.8', lk=changed)
                     call log_setting('Set nsteps', nsteps, SRC_NONE, this_module, this_procedure, lk=changed)
                  end if
                  call log_setting('Set pressure tol', param(21), src_of(present(ptol), SRC_NONE),
     &                          this_module, this_procedure, lk=changed)
                  call log_setting('Set velocity tol', param(22), src_of(present(vtol), SRC_NONE),
     &                          this_module, this_procedure, lk=changed)
                  if (nid == 0) then
                     print *, ''
                     print '("neklab ",A)', '############### SETUP COMPLETED ################'
                     print *, ''
                  end if
                  call nek_status(.false.)            ! one debug line
               end if
            end if
         end subroutine setup_nek
 
         subroutine setup_nonlinear_solver(recompute_dt, variable_dt, endtime, vtol, ptol, cfl_limit, solve_temperature, silent)
            logical,  optional, intent(in) :: recompute_dt
            logical,  optional, intent(in) :: variable_dt
            real(dp), optional, intent(in) :: endtime
            real(dp), optional, intent(in) :: vtol
            real(dp), optional, intent(in) :: ptol
            real(dp), optional, intent(in) :: cfl_limit
            logical,  optional, intent(in) :: solve_temperature
            logical,  optional, intent(in) :: silent
            call setup_nek(LNS=.false., recompute_dt=recompute_dt, variable_dt=variable_dt,
     &   endtime = endtime, vtol = vtol, ptol = ptol, cfl_limit = cfl_limit, solve_temperature=solve_temperature,
     &   silent = silent)
         end subroutine setup_nonlinear_solver
 
         subroutine setup_linear_solver(transpose, solve_baseflow, recompute_dt, variable_dt, endtime, vtol, ptol, cfl_limit, solve_temperature, silent)
            logical,  optional, intent(in) :: transpose
            logical,  optional, intent(in) :: solve_baseflow
            logical,  optional, intent(in) :: recompute_dt
            logical,  optional, intent(in) :: variable_dt
            real(dp), optional, intent(in) :: endtime
            real(dp), optional, intent(in) :: vtol
            real(dp), optional, intent(in) :: ptol
            real(dp), optional, intent(in) :: cfl_limit
            logical,  optional, intent(in) :: solve_temperature
            logical,  optional, intent(in) :: silent
            call setup_nek(LNS=.true., transpose=transpose, solve_baseflow=solve_baseflow, recompute_dt=recompute_dt,
     &   variable_dt=variable_dt, endtime = endtime, vtol = vtol, ptol = ptol, cfl_limit = cfl_limit, solve_temperature=solve_temperature,
     &   silent = silent)
         end subroutine setup_linear_solver
 
         subroutine nek_status(full_summary)
      !! Summary of the Nek state after a switch between the nonlinear and the
      !! linearised solver (full_summary); otherwise one debug line.
            logical, optional, intent(in) :: full_summary
            character(len=*), parameter :: this_procedure = 'nek_status'
            character(len=*), parameter :: nekfmt = '(5X,A)'

            if (.not. optval(full_summary, .false.)) then
               call nek_log_debug(trim(merge('LINEAR MODE   ', 'NONLINEAR MODE', ifpert)),
     &                            this_module, this_procedure, nekfmt)
               return
            end if

      ! overview
            if (nid == 0) then
               print *, ''
               print '("neklab ",A)', '################## NEK STATUS ##################'
               print *, ''
            end if
 
            if (ifpert) then
               call nek_log_message('LINEAR MODE:', this_module, this_procedure, nekfmt)
               call log_setting('ifpert', ifpert, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
               call log_setting('npert', npert, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
               if (ifadj)  call log_setting('adjoint mode', ifadj, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
               if (ifbase) call log_setting('solve for baseflow', ifbase, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
            else
               call nek_log_message('NONLINEAR MODE:', this_module, this_procedure, nekfmt)
            end if
            call log_setting('OIFS', ifchar, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
 
      ! parameters
            call nek_log_message('PARAMETERS:', this_module, this_procedure, nekfmt)
            call log_setting('endtime', param(10), SRC_NONE, this_module, this_procedure, vfmt='F20.8', lfmt=nekfmt)
            if (param(12) >= 0.0_dp) then
               call log_setting('variable dt', trim(merge('read from baseflow', 'set at runtime    ', ifpert)),
     &                          SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
            else
               call log_setting('dt', abs(param(12)), SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
            end if
            if (nsteps > 0) call log_setting('nsteps', nsteps, SRC_NONE, this_module, this_procedure, lfmt=nekfmt)
            call log_setting('target CFL', param(26), SRC_NONE, this_module, this_procedure, vfmt='F20.4', lfmt=nekfmt)
            call log_setting('pressure tol', param(21), SRC_NONE, this_module, this_procedure, vfmt='ES20.4', lfmt=nekfmt)
            call log_setting('velocity tol', param(22), SRC_NONE, this_module, this_procedure, vfmt='ES20.4', lfmt=nekfmt)
 
            if (nid == 0) then
               print *, ''
               print '("neklab ",A)', '################## NEK STATUS ##################'
               print *, ''
            end if
         end subroutine nek_status
 
         subroutine set_fldindex(file_prefix, fldindex, delete_old) !file numbering suffix counter
            character(len=3), intent(in) :: file_prefix
            integer, intent(in) :: fldindex
            logical, optional, intent(in) :: delete_old
            ! internal
            character(len=128) :: msg
            integer :: iprefix
            integer :: nopen(99,2)
            common /RES_WANT/ nopen
            character(len=128) :: fname
            integer :: i, iu, ios
            logical :: exists
            ! function
            integer :: i_find_prefix
      !     change prepost.f line 1094 from "save nopen" to "common /RES_WANT/ nopen"
            iprefix          = i_find_prefix(file_prefix,99)
            nopen(iprefix,1) = fldindex - 1
            if (optval(delete_old, .false.)) then
            ! All files written in this run (up to the counter), then any left over
            ! from earlier runs, up to the first missing number.
               msg = 'Deleting old field files with prefix '//trim(file_prefix)
               call nek_log_warning(msg, this_module, 'set_fldindex')
               if (nid == 0) then
                  do i = 1, 99999
                     write(fname, '(A,A,A,I5.5)') file_prefix, trim(session), '0.f', i
                     inquire(file=trim(fname), exist=exists)
                     if (.not. exists) then
                        if (i > nopen(iprefix,1)) exit
                        cycle
                     end if
                     open(newunit=iu, file=trim(fname), status='old', iostat=ios)
                     if (ios == 0) close(iu, status='delete')
                  end do
               end if
               call nekgsync()
            end if
         end subroutine set_fldindex
      end module neklab_nek_setup