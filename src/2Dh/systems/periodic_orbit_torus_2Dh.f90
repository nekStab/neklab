      !--------------------------------------------------------------------------
      !
      !  PERIODIC ORBITS ON THE 2Dh (AXISYMMETRIC TORUS) MESH
      !
      !  The residual is
      !
      !     F(X) = Phi_T(X) - X
      !
      !  with T = 2*pi/omega imposed by the pulsatile forcing. The problem is
      !  NON-AUTONOMOUS, so there is no phase freedom and no unknown period:
      !  the Poincare section is t = 0 and the state vector is a plain
      !  nek_dvector. The forcing is NOT part of the unknown vector -- it is
      !  held in t2Dh and driven by the segregated outer Newton in
      !  neklab_analysis_torus_2Dh. The linearised equations carry no source,
      !  so userq must return zero for jp > 0.
      !
      !  The Jacobian is one linearised integration about the recorded
      !  trajectory. The residual records it with the core trajectory
      !  (neklab_trajectory, snapshot storage) and each matvec replays it:
      !  install(k) puts state k into the base flow and forces the time step
      !  the nonlinear pass took at step k, so the linearised operator is the
      !  Jacobian of the discrete map that produced F.
      !
      !  The nonlinear pass also accumulates the flow-rate Fourier coefficients
      !  and closes them at the horizon (t2Dh%close_mflow). That measurement
      !  belongs to the trajectory, not to its endpoint, which is why it is made
      !  here rather than in the driver: the outer Newton reads it back through
      !  t2Dh%measure_mflow.
      !
      !  TIME GRID
      !
      !  dt is CFL-adaptive: over a pulsatile period the flow changes enough
      !  that a fixed step would either violate the CFL condition at peak flow
      !  or waste an order of magnitude of steps at the trough. run_period
      !  (core) lands on T over the last n_land equal steps instead of leaving a
      !  sliver, and keeps the landing steps out of the dt statistics. A horizon
      !  resolved by fewer than upo_2Dh_nsteps_min steps is refused.
      !
      !  Ported from the origin (t2Dh_bf_buffer replaced by the core
      !  trajectory, 2026-12-18). Settings as in the origin: CFL target 0.4,
      !  Nek tolerances 0.1*atol, n_land = 2, land_factor = 2.5.
      !
      !--------------------------------------------------------------------------

      submodule(neklab_2Dh_systems) periodic_orbit_torus_2Dh
         implicit none

         integer, parameter :: n_land = 2
      !! Number of equal steps used to land exactly on T.
         real(dp), parameter :: land_factor = 2.5_dp
      !! Engage the landing when the remaining interval falls below
      !! land_factor*dt. setdt caps the growth of dt at 1.2 per step, so n_land
      !! further steps can consume at most 1.2 + 1.44 = 2.64 times the current
      !! dt; 2.5 leaves no room for an overshoot while engaging as late as
      !! possible.
         real(dp), parameter :: cfl_upo = 0.4_dp
         real(dp), parameter :: tol_fact = 0.1_dp

         logical, parameter :: if_upo_adjoint = .false.
      !! Master switch for the adjoint replay (written out below). Off as in the
      !! origin. The trajectory replays backwards across storage chunks, which
      !! was one of the two origin blockers; the other is that the adjoint of
      !! the torus curvature coupling must be checked. Turn on after the
      !! non-regression run, with a dot-product test on the Jacobian (PLAN.md,
      !! phase 5).

      contains

      !====================================================================
      !     NONLINEAR RESIDUAL
      !====================================================================

         module procedure nonlinear_map_torus_upo_2Dh
         character(len=*), parameter :: this_procedure = 'nonlinear_map_torus_upo_2Dh'
         character(len=256) :: msg
         real(dp) :: period
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)
            select type (jac => self%jacobian)
            type is (nek_jacobian_torus_upo_2Dh)
               period = t2Dh%get_period()
               if (period <= 0.0_dp) then
                  call nek_stop_error('Period is not set. The driver must call t2Dh%init_flow '//
     &               'with a non-zero Womersley number first.', this_module, this_procedure)
               end if
               call setup_orbit_storage(jac%orbit)
      ! Set the initial condition.
               call vec2nek(vx, vy, vz, pr, t, vec_in)
      ! Set appropriate tolerances and Nek status.
               call setup_nonlinear_solver(variable_dt       = .true.,
     &                                     endtime           = period,
     &                                     solve_temperature = .true.,
     &                                     cfl_limit         = cfl_upo,
     &                                     vtol              = atol*tol_fact,
     &                                     ptol              = atol*tol_fact)
      ! Start the flow-rate accumulator, seeded with the flow rate of the
      ! initial condition (left endpoint of the first step), and the recording.
               call t2Dh%reset_mflow(t2Dh%ubar())
               call jac%orbit%begin(period)
      ! Integrate exactly one period, recording every step.
               call run_period(period, step_2Dh_nl_mflow, jac%orbit,
     &                         n_land=n_land, land_factor=land_factor)
      ! Copy the final solution to vector; close the recording (sum(dt) = T).
               call nek2vec(vec_out, vx, vy, vz, pr, t)
               call jac%orbit%finish(vec_in)
               if (jac%orbit%nsteps() < upo_2Dh_nsteps_min) then
                  write (msg, '(A,I0,A,I0,A)') 'The orbit is resolved by ', jac%orbit%nsteps(),
     &               ' steps only (minimum ', upo_2Dh_nsteps_min, '). Lower the CFL target '//
     &               'or check the period.'
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
      ! Close the flow-rate accumulation: normalises both quadrature rules,
      ! forms the amplitudes and phases and measures the quadrature error,
      ! which floors the outer Newton's tolerance.
               call neklab_timer_start(t_close_mflow)
               call t2Dh%close_mflow(period=period)
               call neklab_timer_stop(t_close_mflow)
      ! Evaluate residual F(X) - X.
               call vec_out%sub(vec_in)
      ! One CSV row for this F evaluation (every timer read there is idle).
               call neklab_timer_dump('F', eval=self%get_eval_counter(),
     &                                nsteps=jac%orbit%nsteps())
            class default
               call type_error('self%jacobian', 'nek_jacobian_torus_upo_2Dh', 'INOUT',
     &                         this_module, this_procedure)
            end select
            class default
               call type_error('vec_out', 'nek_dvector', 'INOUT', this_module, this_procedure)
            end select
         class default
            call type_error('vec_in', 'nek_dvector', 'IN', this_module, this_procedure)
         end select
         end procedure nonlinear_map_torus_upo_2Dh

      !====================================================================
      !     JACOBIAN
      !====================================================================

         module procedure jac_direct_map_torus_upo_2Dh
         call orbit_jacobian_map(self, vec_in, vec_out, .false., 'jac_direct_map_torus_upo_2Dh')
         call neklab_timer_dump('J', matvec=self%get_counter(.false.), nsteps=self%orbit%nsteps())
         end procedure jac_direct_map_torus_upo_2Dh

         module procedure jac_adjoint_map_torus_upo_2Dh
         if (.not. if_upo_adjoint) then
            call nek_stop_error('rmatvec is not available for the 2Dh periodic-orbit system '//
     &         'yet (adjoint replay not verified). Use a non-transpose solver (gmres).',
     &         this_module, 'jac_adjoint_map_torus_upo_2Dh')
         end if
         call orbit_jacobian_map(self, vec_in, vec_out, .true., 'jac_adjoint_map_torus_upo_2Dh')
         call neklab_timer_dump('JT', rmatvec=self%get_counter(.true.), nsteps=self%orbit%nsteps())
         end procedure jac_adjoint_map_torus_upo_2Dh

      !====================================================================
      !     HELPERS
      !====================================================================

         subroutine step_2Dh_nl_mflow()
      !! One nonlinear 2Dh step (Nek step + torsion), then the flow-rate
      !! accumulation over that step. The stepper of run_period.
            call neklab_timer_start(t_axisym_nl_step)
            call nek_advance_2Dh_axisym_nl()
            call neklab_timer_stop(t_axisym_nl_step)
            call t2Dh%accumulate_mflow(t2Dh%ubar(), time, dt)
         end subroutine step_2Dh_nl_mflow

         subroutine setup_orbit_storage(orbit)
      !! Snapshot storage, built once: velocity and w (scalar 1), default
      !! memory budget and disk limit (neklab_trajectory).
            class(nek_trajectory), allocatable, intent(inout) :: orbit
            if (allocated(orbit)) return
            allocate (nek_snapshot_trajectory :: orbit)
            select type (orbit)
            type is (nek_snapshot_trajectory)
               call orbit%init(scalars=[1])
            end select
            orbit%label = 'orbit_2Dh'
         end subroutine setup_orbit_storage

         subroutine orbit_jacobian_map(self, vec_in, vec_out, trans, caller)
      !! [M_T - I] dx (trans = .false.) or [M_T^T - I] dx (.true.), M_T the
      !! monodromy operator along the recorded orbit, alpha = 0.
            class(nek_jacobian_torus_upo_2Dh), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: caller
            real(dp) :: atol
            integer :: nst
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  call require_orbit(self, caller)
                  atol = param(22)
                  nst = self%orbit%nsteps()
      ! Base flow of the first replay step: sizes the solver setup (CFL). The
      ! time steps themselves are forced by install at every step.
                  call self%orbit%replay_start(reverse=trans)
                  call self%orbit%install(1)
                  call setup_linear_solver(transpose         = trans,
     &                                     solve_baseflow    = .false.,
     &                                     solve_temperature = .true.,
     &                                     variable_dt       = .true.,
     &                                     endtime           = self%orbit%get_period(),
     &                                     cfl_limit         = cfl_upo,
     &                                     vtol              = atol*tol_fact,
     &                                     ptol              = atol*tol_fact)
      ! Set the initial condition of the linearised solver.
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
      ! Replay: state and recorded dt of each step (reversed for the adjoint).
                  time = 0.0_dp
                  do istep = 1, nst
                     call self%orbit%install(istep)
                     call nek_advance_2Dh_axisym(0.0_dp)
                  end do
                  call self%orbit%replay_end()
      ! Extract the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
      ! Evaluate [M_T - I] dx.
                  call vec_out%sub(vec_in)
                  param(22) = atol
               class default
                  call type_error('vec_out', 'nek_dvector', 'INOUT', this_module, caller)
               end select
            class default
               call type_error('vec_in', 'nek_dvector', 'IN', this_module, caller)
            end select
         end subroutine orbit_jacobian_map

         subroutine require_orbit(self, caller)
      !! Stop unless the recorded orbit belongs to the linearisation point X.
            class(nek_jacobian_torus_upo_2Dh), intent(in) :: self
            character(len=*), intent(in) :: caller
            logical :: ok
            ok = allocated(self%orbit) .and. allocated(self%X)
            if (ok) ok = self%orbit%matches(self%X)
            if (.not. ok) call nek_stop_error('No recorded orbit for jacobian%X: evaluate the '//
     &         'system at X once before using the Jacobian (Newton does this itself).',
     &         this_module, caller)
         end subroutine require_orbit

      end submodule periodic_orbit_torus_2Dh
