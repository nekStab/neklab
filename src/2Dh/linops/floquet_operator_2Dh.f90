      submodule(neklab_2Dh_linops) floquet_operator_2Dh
      !! Monodromy operator of a pulsatile 2Dh orbit at wavenumber alpha.
      !!
      !! attach(prefix, base) replays the orbit files of an earlier job
      !! (t2Dh_orbit; Newton with lpert = 1, Floquet in a fresh job with
      !! lpert = 2, as in the origin). init(bf) instead integrates one period of
      !! the nonlinear 2Dh flow from bf and records it (core trajectory,
      !! snapshots by default or a Fourier series with baseflow_mode =
      !! BF_FOURIER, w as scalar 1). matvec
      !! replays the orbit forward, rmatvec backward: install(n) puts the base
      !! flow and the recorded time step of replay step n in place, so the
      !! operator is that of the discrete map, and the adjoint step n undoes
      !! forward step N-n+1 from the state at its end (as the origin's
      !! bf_set(mod(k,n)+1) with dt_k).
      !!
      !! Same structure as the 2Dh propagators (exponential_propagator_2Dh) and
      !! the core operators: init / attach resolve and log the settings
      !! (set_option, kept in self%opts), then set Nek up; matvec / rmatvec are
      !! one shared replay (floquet_map) that differs only by transpose. The
      !! settings:
      !!
      !!    tol            Nek tolerances of the recording pass   [param(22), .par]
      !!    cfl_limit      CFL target of the recording pass       [0.4, as the
      !!                   pulsatile system]; the replay forces the recorded dt
      !!    baseflow_mode  BF_SNAPSHOT [default] or BF_FOURIER (not kept: omitted
      !!                   means BF_SNAPSHOT again)
      !!    fourier_kmax, fourier_tol, mem_budget_mb             [core defaults]
      !!    silent         no Nek status summary                 [.false.]
      !!
      !! No restarts: the replay uses the recorded, variable time steps.
      !!
      !! Ported from the origin (src/linops/floquet_operator_torus_2Dh.f90,
      !! t2Dh_bf_buffer replaced by the core trajectory, 2026-12-18).
         use stdlib_optval, only: optval
         use neklab_logging, only: type_error, nek_stop_error, nek_log_message, nek_log_warning,
     &                             nek_log_information
         use neklab_logging, only: set_option, log_setting, SRC_NONE, SRC_USR, SRC_PAR, SRC_DEFAULT
         use neklab_utils, only: nek2vec, vec2nek
         use neklab_2Dh_utils, only: nek2vec, vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver, nek_status
         use neklab_trajectory, only: run_period, nek_snapshot_trajectory, nek_fourier_trajectory,
     &                                BF_SNAPSHOT, BF_FOURIER, bf_mem_budget_mb_default,
     &                                bf_fourier_kmax_default, bf_fourier_tol_default
         use neklab_2Dh_axisym, only: init_2Dh_axisym
         use neklab_2Dh_stepper, only: nek_advance_2Dh_axisym, nek_advance_2Dh_axisym_nl
         use neklab_t2Dh, only: t2Dh
         use t2Dh_orbit, only: t2Dh_orbit_trajectory
         implicit none
         include "SIZE"
         include "TOTAL"
         character(len=*), parameter :: this_module = 'floquet_operator_2Dh'

         real(dp), parameter :: cfl_floquet = 0.4_dp
         real(dp), parameter :: land_factor = 2.5_dp
         integer,  parameter :: n_land = 2
      !! Landing on T as in the pulsatile system.

      contains

      !====================================================================
      !     INIT: record the orbit
      !====================================================================

         module procedure init_floquet_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'floquet_2Dh_axisym_init'
         character(len=256) :: msg
         type(nek_dvector), allocatable :: xT
         real(dp) :: period, rnorm
         logical :: silent_
         silent_ = optval(silent, .false.)
         ! lpert check
         if (lpert /= 2) then
            msg = 'The Floquet 2Dh operator needs lpert = 2 (Re and Im slots) in SIZE: recompile.'
            call nek_stop_error(msg, this_module, this_procedure)
         end if
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! base flow: a point on the orbit (t = 0)
            call log_setting('baseflow norm', bf%norm(), SRC_USR, m, p)

         ! 2Dh solver (no-op if already done) and period of the forcing
            call init_2Dh_axisym(.true.)
            period = t2Dh%get_period()
            if (period <= 0.0_dp) then
               msg = 'Period is not set: configure t2Dh (init_flow with a non-zero Womersley number) before the Floquet operator.'
               call nek_stop_error(msg, m, p)
            end if

         ! recording pass: tolerances and CFL target
            call set_option('tolerance', opts%tol, param(22), SRC_PAR, m, p, tol)
            call set_option('CFL limit', opts%cfl_limit, 0.4_dp, SRC_DEFAULT, m, p, cfl_limit, vfmt='F20.8')

         ! storage of the orbit (the mode goes back to BF_SNAPSHOT when omitted)
            call set_option('baseflow mode', opts%baseflow_mode, BF_SNAPSHOT, SRC_DEFAULT, m, p, baseflow_mode, keep=.false.)
            if (opts%baseflow_mode /= BF_SNAPSHOT .and. opts%baseflow_mode /= BF_FOURIER) then
               call nek_stop_error('Unknown baseflow_mode (BF_SNAPSHOT or BF_FOURIER).', m, p)
            end if
            call set_option('bf memory budget [MB]', opts%mem_budget_mb, bf_mem_budget_mb_default, SRC_DEFAULT, m, p, mem_budget_mb)
            if (opts%baseflow_mode == BF_FOURIER) then
               call set_option('fourier_kmax', opts%fourier_kmax, bf_fourier_kmax_default, SRC_DEFAULT, m, p, fourier_kmax)
               call set_option('fourier_tol', opts%fourier_tol, bf_fourier_tol_default, SRC_DEFAULT, m, p, fourier_tol)
            end if

         ! Storage: velocity and w (scalar 1), rebuilt at every init (an orbit
         ! attached from files is replaced by a fresh recording).
            call new_orbit_storage(self%orbit, opts)

         ! Record one period of the nonlinear flow from bf.
            call vec2nek(vx, vy, vz, pr, t, bf)
            call nek_log_information('Set bf -> vx, vy, vz, pr, t', m, p)
            call setup_nonlinear_solver(variable_dt       = .true.,
     &                                  endtime           = period,
     &                                  solve_temperature = .true.,
     &                                  cfl_limit         = opts%cfl_limit,
     &                                  vtol              = opts%tol,
     &                                  ptol              = opts%tol)
            call self%orbit%begin(period)
            call run_period(period, nek_advance_2Dh_axisym_nl, self%orbit,
     &                      n_land=n_land, land_factor=land_factor)
            allocate (xT); call xT%init()
            call nek2vec(xT, vx, vy, vz, pr, t)
            call self%orbit%finish(bf)
            self%tau = self%orbit%get_period()

         ! Periodicity of the recorded orbit: |X(T) - X(0)| / |X(0)|.
            call xT%sub(bf)
            rnorm = xT%norm()/max(bf%norm(), tiny(1.0_dp))
            call xT%free(); deallocate (xT)
            call log_orbit(self, 'recorded', m, p)
            call log_setting('|X(T)-X(0)|/|X(0)|', rnorm, SRC_NONE, m, p)
            if (rnorm > 1.0e-04_dp) then
               call nek_log_warning('bf is not periodic to 1e-4: is it the converged orbit?', m, p)
            end if

         ! Setup Nek5000 for the perturbation solver (replay).
            call setup_replay(self, .false.)
            call self%orbit%replay_end()
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure init_floquet_2Dh_axisym

      !====================================================================
      !     ATTACH: replay orbit files
      !====================================================================

         module procedure attach_floquet_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'floquet_2Dh_axisym_attach'
         character(len=256) :: msg
         logical :: silent_
         msg = 'The Floquet 2Dh operator needs lpert = 2 (Re and Im slots) in SIZE: recompile.'
         if (lpert /= 2) call nek_stop_error(msg, this_module, this_procedure)
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! 2Dh solver (no-op if already done)
            call init_2Dh_axisym(.true.)

         ! replay: CFL target given to the solver setup (dt: the recorded one)
            call set_option('CFL limit', opts%cfl_limit, cfl_floquet, SRC_DEFAULT, m, p, cfl_limit, vfmt='F20.8')

         ! orbit from the files of an earlier job
            if (allocated(self%orbit)) then
               call self%orbit%clear()
               deallocate (self%orbit)
            end if
            allocate (t2Dh_orbit_trajectory :: self%orbit)
            select type (orbit => self%orbit)
            type is (t2Dh_orbit_trajectory)
               call orbit%attach(prefix, base)
            end select
            self%tau = self%orbit%get_period()
            call log_orbit(self, 'from files', m, p)
            if (t2Dh%is_initialised()) then
               if (t2Dh%is_unsteady()) then
                  if (abs(self%tau - t2Dh%get_period()) > 1.0e-08_dp*self%tau) then
                     write (msg, '(A,E16.8,A,E16.8)') 'Recorded period ', self%tau,
     &                  ' differs from the t2Dh period ', t2Dh%get_period()
                     call nek_log_warning(msg, m, p)
                  end if
               end if
            end if

         ! Setup Nek5000 for the perturbation solver (replay).
            call setup_replay(self, .false.)
            call self%orbit%replay_end()
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure attach_floquet_2Dh_axisym

      !====================================================================
      !     MATVEC / RMATVEC (shared by direct and adjoint)
      !====================================================================

         module procedure floquet_2Dh_axisym_matvec
         call floquet_map(self, vec_in, vec_out, .false., 'floquet_2Dh_axisym_matvec')
         end procedure floquet_2Dh_axisym_matvec

         module procedure floquet_2Dh_axisym_rmatvec
         call floquet_map(self, vec_in, vec_out, .true., 'floquet_2Dh_axisym_rmatvec')
         end procedure floquet_2Dh_axisym_rmatvec

         subroutine floquet_map(self, vec_in, vec_out, transpose, proc)
      !! M_T dx (transpose = .false.) or M_T^H dx (.true.) along the recorded
      !! orbit. The sequence of the core matvec, with the base flow and the dt
      !! of every step installed from the orbit (reversed for the adjoint).
            class(floquet_2Dh_axisym_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: proc
            if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized: '//
     &         'call attach() or init(bf).', this_module, proc)
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)

      ! Set baseflow (first replay step) and nek configuration.
                  call setup_replay(self, transpose)

      ! Set initial condition for the linearized solver (Re, Im slots).
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Replay: state and recorded dt of each step.
                  time = 0.0_dp
                  do istep = 1, self%orbit%nsteps()
                     call self%orbit%install(istep)
                     call nek_advance_2Dh_axisym(self%alpha)
                  end do
                  call self%orbit%replay_end()

      ! Copy the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

               class default
                  call type_error('vec_out', 'nek_zvector', 'OUT', this_module, proc)
               end select
            class default
               call type_error('vec_in', 'nek_zvector', 'IN', this_module, proc)
            end select
         end subroutine floquet_map

      !====================================================================
      !     HELPERS
      !====================================================================

         subroutine setup_replay(self, transpose)
      !! Base flow of the first replay step in place (it sizes the solver
      !! setup) and Nek set up for the linearised replay. The replay is left
      !! open: floquet_map closes it after the replay, init / attach at once.
            class(floquet_2Dh_axisym_linop), intent(inout) :: self
            logical, intent(in) :: transpose
            call self%orbit%replay_start(reverse=transpose)
            call self%orbit%install(1)
            call setup_linear_solver(transpose         = transpose,
     &                               solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               variable_dt       = .true.,
     &                               endtime           = self%tau,
     &                               cfl_limit         = self%opts%cfl_limit)
         end subroutine setup_replay

         subroutine new_orbit_storage(orbit, opts)
      !! Empty storage for one recorded period: snapshots or Fourier series,
      !! velocity and w (scalar 1).
            class(nek_trajectory), allocatable, intent(inout) :: orbit
            type(nek_floquet_2Dh_settings), intent(in) :: opts
            if (allocated(orbit)) then
               call orbit%clear()
               deallocate (orbit)
            end if
            if (opts%baseflow_mode == BF_FOURIER) then
               allocate (nek_fourier_trajectory :: orbit)
            else
               allocate (nek_snapshot_trajectory :: orbit)
            end if
            select type (orbit)
            type is (nek_snapshot_trajectory)
               call orbit%init(scalars=[1], mem_budget_mb=opts%mem_budget_mb)
            type is (nek_fourier_trajectory)
               call orbit%init(kmax=opts%fourier_kmax, tol=opts%fourier_tol, scalars=[1],
     &                         mem_budget_mb=opts%mem_budget_mb)
            end select
            orbit%label = 'floquet_2Dh'
         end subroutine new_orbit_storage

         subroutine log_orbit(self, origin, m, p)
      !! Wavenumber and recorded orbit, as settings lines.
            class(floquet_2Dh_axisym_linop), intent(in) :: self
            character(len=*), intent(in) :: origin, m, p
            call log_setting('alpha', self%alpha, SRC_USR, m, p)
            call log_setting('orbit', origin, SRC_NONE, m, p)
            call log_setting('period T', self%tau, SRC_NONE, m, p)
            call log_setting('nsteps', self%orbit%nsteps(), SRC_NONE, m, p)
         end subroutine log_orbit

      end submodule floquet_operator_2Dh