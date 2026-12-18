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
      !! Ported from the origin (src/linops/floquet_operator_torus_2Dh.f90,
      !! t2Dh_bf_buffer replaced by the core trajectory, 2026-12-18).
         use neklab_logging, only: type_error, nek_stop_error, nek_log_message, nek_log_warning
         use neklab_utils, only: nek2vec, vec2nek
         use neklab_2Dh_utils, only: nek2vec, vec2nek
         use neklab_nek_setup, only: setup_nonlinear_solver, setup_linear_solver
         use neklab_logging, only: set_option, SRC_DEFAULT, SRC_PAR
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
      !! Default CFL target of the recording pass; the replay forces the
      !! recorded dt. Same value as the nonlinear pass of the pulsatile system.
         integer, parameter :: n_land = 2
         real(dp), parameter :: land_factor = 2.5_dp
      !! Landing on T as in the pulsatile system.

      contains

      !====================================================================
      !     INIT: record the orbit
      !====================================================================

         module procedure init_floquet_2Dh_axisym
            character(len=*), parameter :: this_procedure = 'init_floquet_2Dh_axisym'
            character(len=256) :: msg
            type(nek_dvector), allocatable :: xT
            real(dp) :: period, tol_, rnorm, mem, ftol
            integer :: mode, kmax
            call init_2Dh_axisym(.true.) ! no-op if already done
            period = t2Dh%get_period()
            if (period <= 0.0_dp) then
               call nek_stop_error('Period is not set: configure t2Dh (init_flow with a '//
     &            'non-zero Womersley number) before the Floquet operator.',
     &            this_module, this_procedure)
            end if
      ! Settings of the recording pass (logged).
            associate (m => this_module, p => this_procedure)
               tol_ = 0.0_dp
               call set_option('tolerance', tol_, param(22), SRC_PAR, m, p, tol)
               self%cfl_limit = 0.0_dp
               call set_option('CFL limit', self%cfl_limit, cfl_floquet, SRC_DEFAULT, m, p, cfl_limit, vfmt='F20.8')
               mode = BF_SNAPSHOT
               call set_option('baseflow mode', mode, BF_SNAPSHOT, SRC_DEFAULT, m, p, baseflow_mode, keep=.false.)
               if (mode /= BF_SNAPSHOT .and. mode /= BF_FOURIER) then
                  write (msg, '(A,I0,A)') 'Unknown baseflow_mode ', mode, ' (BF_SNAPSHOT or BF_FOURIER).'
                  call nek_stop_error(msg, m, p)
               end if
               mem = 0.0_dp
               call set_option('bf memory budget [MB]', mem, bf_mem_budget_mb_default, SRC_DEFAULT, m, p, mem_budget_mb)
               if (mode == BF_FOURIER) then
                  kmax = 0
                  call set_option('fourier_kmax', kmax, bf_fourier_kmax_default, SRC_DEFAULT, m, p, fourier_kmax)
                  ftol = 0.0_dp
                  call set_option('fourier_tol', ftol, bf_fourier_tol_default, SRC_DEFAULT, m, p, fourier_tol)
               end if
            end associate
      ! Storage: velocity and w (scalar 1), rebuilt at every init (an orbit
      ! attached from files is replaced by a fresh recording).
            if (allocated(self%orbit)) then
               call self%orbit%clear()
               deallocate (self%orbit)
            end if
            if (mode == BF_FOURIER) then
               allocate (nek_fourier_trajectory :: self%orbit)
            else
               allocate (nek_snapshot_trajectory :: self%orbit)
            end if
            select type (orbit => self%orbit)
            type is (nek_snapshot_trajectory)
               call orbit%init(scalars=[1], mem_budget_mb=mem)
            type is (nek_fourier_trajectory)
               call orbit%init(kmax=kmax, tol=ftol, scalars=[1], mem_budget_mb=mem)
            end select
            self%orbit%label = 'floquet_2Dh'
      ! One recorded period of the nonlinear flow from bf.
            call vec2nek(vx, vy, vz, pr, t, bf)
            call setup_nonlinear_solver(variable_dt       = .true.,
     &                                  endtime           = period,
     &                                  solve_temperature = .true.,
     &                                  cfl_limit         = self%cfl_limit,
     &                                  vtol              = tol_,
     &                                  ptol              = tol_)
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

            call nek_log_message('', this_module, this_procedure)
            call nek_log_message('Floquet operator (2Dh axisym):', this_module, this_procedure)
            write (msg, '(3X,A,E16.8)') 'alpha  = ', self%alpha
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,E16.8)') 'T      = ', self%tau
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,I0)') 'nsteps = ', self%orbit%nsteps()
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,E16.8)') '|X(T)-X(0)|/|X(0)| = ', rnorm
            call nek_log_message(msg, this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)
            if (rnorm > 1.0e-04_dp) then
               msg = 'bf is not periodic to 1e-4: is it the converged orbit?'
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            self%is_set = .true.
         end procedure init_floquet_2Dh_axisym

      !====================================================================
      !     ATTACH: replay orbit files
      !====================================================================

         module procedure attach_floquet_2Dh_axisym
            character(len=*), parameter :: this_procedure = 'attach_floquet_2Dh_axisym'
            character(len=256) :: msg
            call init_2Dh_axisym(.true.) ! no-op if already done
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
            if (t2Dh%is_initialised()) then
               if (t2Dh%is_unsteady()) then
                  if (abs(self%tau - t2Dh%get_period()) > 1.0e-08_dp*self%tau) then
                     write (msg, '(A,E16.8,A,E16.8)') 'Recorded period ', self%tau,
     &                  ' differs from the t2Dh period ', t2Dh%get_period()
                     call nek_log_warning(msg, this_module, this_procedure)
                  end if
               end if
            end if
            call nek_log_message('', this_module, this_procedure)
            call nek_log_message('Floquet operator (2Dh axisym), orbit from files:', this_module, this_procedure)
            write (msg, '(3X,A,E16.8)') 'alpha  = ', self%alpha
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,E16.8)') 'T      = ', self%tau
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,I0)') 'nsteps = ', self%orbit%nsteps()
            call nek_log_message(msg, this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)
            self%is_set = .true.
         end procedure attach_floquet_2Dh_axisym

      !====================================================================
      !     DIRECT AND ADJOINT
      !====================================================================

         module procedure floquet_2Dh_axisym_matvec
            call floquet_map(self, vec_in, vec_out, .false., 'floquet_2Dh_axisym_matvec')
         end procedure floquet_2Dh_axisym_matvec

         module procedure floquet_2Dh_axisym_rmatvec
            call floquet_map(self, vec_in, vec_out, .true., 'floquet_2Dh_axisym_rmatvec')
         end procedure floquet_2Dh_axisym_rmatvec

         subroutine floquet_map(self, vec_in, vec_out, trans, caller)
      !! M_T dx (trans = .false.) or M_T^H dx (.true.) along the recorded orbit.
            class(floquet_2Dh_axisym_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: caller
            integer :: nst
            if (.not. self%is_set) call nek_stop_error('Floquet operator used before attach() or init(bf).',
     &         this_module, caller)
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)
                  nst = self%orbit%nsteps()
      ! Base flow of the first replay step: sizes the solver setup (CFL).
                  call self%orbit%replay_start(reverse=trans)
                  call self%orbit%install(1)
                  call setup_linear_solver(transpose         = trans,
     &                                     solve_baseflow    = .false.,
     &                                     solve_temperature = .true.,
     &                                     variable_dt       = .true.,
     &                                     endtime           = self%tau,
     &                                     cfl_limit         = self%cfl_limit)
      ! Set the initial condition of the linearised solver (Re, Im slots).
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
      ! Replay: state and recorded dt of each step (reversed for the adjoint).
                  time = 0.0_dp
                  do istep = 1, nst
                     call self%orbit%install(istep)
                     call nek_advance_2Dh_axisym(self%alpha)
                  end do
                  call self%orbit%replay_end()
      ! Extract the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
               class default
                  call type_error('vec_out', 'nek_zvector', 'INOUT', this_module, caller)
               end select
            class default
               call type_error('vec_in', 'nek_zvector', 'IN', this_module, caller)
            end select
         end subroutine floquet_map

      end submodule floquet_operator_2Dh
