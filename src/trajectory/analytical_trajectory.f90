      submodule(neklab_trajectory) analytical_trajectory
      !! Base flow known in closed form: a routine returns the state at time t.
      !!
      !!    allocate(nek_analytical_trajectory :: orbit)
      !!    select type (orbit)
      !!    type is (nek_analytical_trajectory)
      !!       call orbit%init(my_baseflow, period, cfl_limit=0.4_dp)
      !!    end select
      !!    call floq%attach(orbit)
      !!
      !! my_baseflow(tbf) puts the base flow at time tbf into vx, vy [, vz] and,
      !! with scalars = [1], the temperature t (interface nek_baseflow_at). It is
      !! called at every replay step: keep it cheap (e.g. store the profiles of
      !! cos and sin once).
      !!
      !! The time step is constant and divides the period. In this order:
      !!    nsteps      steps per period
      !!    dt_bf       rounded down to a divisor of the period
      !!    cfl_limit   from the largest CFL over the period [param(26)]; without
      !!                base velocity the current dt (.par), rounded as dt_bf
      !!
      !! init overwrites vx, vy, vz (and t with a scalar).
      !! There is no recording: begin/record stop with an error, matches() is
      !! .false. (no state to compare with).
         use stdlib_optval, only: optval
         use neklab_nek_setup, only: nek_log_message, nek_stop_error, neklab_cfl
         implicit none
         include "SIZE"
         include "TOTAL"
         character(len=*), parameter :: this_module = 'analytical_trajectory'
         integer, parameter :: ncfl = 64
      !! Times per period at which the CFL is evaluated.

      contains

         module subroutine analytical_init(self, baseflow, period, nsteps, dt_bf, cfl_limit, scalars)
            class(nek_analytical_trajectory), intent(inout) :: self
            procedure(nek_baseflow_at) :: baseflow
      !! Base flow routine.
            real(dp), intent(in) :: period
            integer, optional, intent(in) :: nsteps
            real(dp), optional, intent(in) :: dt_bf
            real(dp), optional, intent(in) :: cfl_limit
            integer, dimension(:), optional, intent(in) :: scalars
      !! [1] for a base flow with temperature.
      ! internal
            character(len=*), parameter :: this_procedure = 'analytical_init'
            character(len=256) :: msg
            real(dp) :: rate, cfl
            integer :: i, n

            if (period <= 0.0_dp) call nek_stop_error('The period must be positive.', this_module, this_procedure)
            call self%init_base('analytical', scalars)
            self%baseflow => baseflow
            self%period = period

      ! largest CFL per unit dt over the period
            rate = 0.0_dp
            do i = 0, ncfl - 1
               call self%baseflow(period*real(i, dp)/real(ncfl, dp))
               call neklab_cfl(cfl, 1.0_dp)
               rate = max(rate, cfl)
            end do

      ! steps per period
            if (present(nsteps)) then
               n = nsteps
            else if (present(dt_bf)) then
               n = steps_of(dt_bf)
            else if (rate > 0.0_dp) then
               n = steps_of(optval(cfl_limit, param(26))/rate)
            else
               n = steps_of(dt)
            end if
            if (n < 1) call nek_stop_error('At least one step per period is needed.', this_module, this_procedure)

      ! time grid: what a recording would have left
            call self%grid%reset()
            do i = 1, n
               call self%grid%push(period/real(n, dp))
            end do
            call self%grid%close(period)
            self%nstates = n + 1
            self%is_ready = .true.

            write (msg, '(A,I0,A,ES15.8,A,F8.4)') 'analytical: ', n, ' steps per period, dt = ',
     &         self%grid%get_dt(1), ', largest CFL = ', rate*self%grid%get_dt(1)
            call nek_log_message(msg, this_module, this_procedure)

         contains

            integer function steps_of(dtmax) result(ns)
      !! Smallest number of equal steps not larger than dtmax.
               real(dp), intent(in) :: dtmax
               if (dtmax <= 0.0_dp) call nek_stop_error('No positive time step: pass nsteps or dt_bf, or set '//
     &            'dt in the .par.', this_module, this_procedure)
               ns = ceiling(period/dtmax*(1.0_dp - 1.0e-12_dp))
            end function steps_of
         end subroutine analytical_init

         module subroutine analytical_state_at(self, k, tk, state)
      !! State k = u(tk), from the routine. Leaves it in the Nek arrays too.
            class(nek_analytical_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(out) :: state
            if (.not. associated(self%baseflow)) call nek_stop_error('Used before its init.',
     &         this_module, 'analytical_state_at')
            call self%baseflow(tk)
            call self%fields%gather(state)
         end subroutine analytical_state_at

      !====================================================================
      !     NO RECORDING
      !====================================================================

         module subroutine analytical_rec_init(self, nsteps_est)
            class(nek_analytical_trajectory), intent(inout) :: self
            integer, intent(in) :: nsteps_est
            call nek_stop_error('An analytical trajectory is not recorded: use init.', this_module, 'analytical_rec_init')
         end subroutine analytical_rec_init

         module subroutine analytical_rec_sample(self, k, tk, state)
            class(nek_analytical_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(in) :: state
            call nek_stop_error('An analytical trajectory is not recorded: use init.', this_module, 'analytical_rec_sample')
         end subroutine analytical_rec_sample

         module subroutine analytical_rec_close(self)
            class(nek_analytical_trajectory), intent(inout) :: self
            call nek_stop_error('An analytical trajectory is not recorded: use init.', this_module, 'analytical_rec_close')
         end subroutine analytical_rec_close

      !====================================================================
      !     HOUSEKEEPING
      !====================================================================

         module subroutine analytical_release(self)
            class(nek_analytical_trajectory), intent(inout) :: self
            nullify (self%baseflow)
         end subroutine analytical_release

         module subroutine analytical_outpost(self, prefix)
      !! Writes the time grid (<prefix>_dt.txt).
            class(nek_analytical_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: prefix
            if (.not. self%is_ready) call nek_stop_error('Used before its init.', this_module, 'analytical_outpost')
            call self%grid%write_file(trim(prefix)//'_dt.txt')
            call nek_log_message('Time grid written to '//trim(prefix)//'_dt.txt', this_module, 'analytical_outpost')
         end subroutine analytical_outpost

      end submodule analytical_trajectory
