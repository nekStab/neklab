      submodule(neklab_2Dh_systems) fixed_point_2Dh_axisym
      !! Steady 2Dh axisymmetric map and its Jacobian, fixed time step.
      !! Origin settings: CFL target 0.4, Nek tolerances 0.1*atol.
         implicit none
         real(dp), parameter :: cfl_limit = 0.4_dp
         real(dp), parameter :: tol_fact = 0.1_dp
         real(dp), parameter :: alpha = 0.0_dp
      contains

         module procedure nonlinear_map_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'nonlinear_map_2Dh_axisym'
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)
      ! Set the initial condition.
               call vec2nek(vx, vy, vz, pr, t, vec_in)
      ! Set appropriate tolerances and Nek status.
               call setup_nonlinear_solver(recompute_dt      = .false.,
     &                                     solve_temperature = .true.,
     &                                     cfl_limit         = cfl_limit,
     &                                     vtol              = atol*tol_fact,
     &                                     ptol              = atol*tol_fact)
      ! Integrate the nonlinear equations forward.
               time = 0.0_dp
               do istep = 1, nsteps
                  call neklab_timer_start(t_axisym_nl_step)
                  call nek_advance_2Dh_axisym_nl()
                  call neklab_timer_stop(t_axisym_nl_step)
               end do
      ! Copy the final solution to vector.
               call nek2vec(vec_out, vx, vy, vz, pr, t)
      ! Evaluate residual F(X) - X.
               call vec_out%sub(vec_in)
               call neklab_timer_dump('F', eval=self%get_eval_counter(), nsteps=nsteps)
            class default
               call type_error('vec_out', 'nek_dvector', 'INOUT', this_module, this_procedure)
            end select
         class default
            call type_error('vec_in', 'nek_dvector', 'IN', this_module, this_procedure)
         end select
         end procedure nonlinear_map_2Dh_axisym

         module procedure jac_direct_map_2Dh_axisym
         call jacobian_map(self%X, vec_in, vec_out, .false.,
     &                     'jac_direct_map_2Dh_axisym')
         call neklab_timer_dump('J', matvec=self%get_counter(.false.), nsteps=nsteps)
         end procedure jac_direct_map_2Dh_axisym

         module procedure jac_adjoint_map_2Dh_axisym
         call jacobian_map(self%X, vec_in, vec_out, .true.,
     &                     'jac_adjoint_map_2Dh_axisym')
         call neklab_timer_dump('JT', rmatvec=self%get_counter(.true.), nsteps=nsteps)
         end procedure jac_adjoint_map_2Dh_axisym

         subroutine jacobian_map(X, vec_in, vec_out, trans, this_procedure)
      !! [exp(T A(X)) - I] dx, or its adjoint, at alpha = 0.
            class(abstract_vector_rdp), intent(in) :: X
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: this_procedure
            real(dp) :: atol
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  atol = param(22)
      ! Set the base flow.
                  call abs_vec2nek(vx, vy, vz, pr, t, X)
      ! Ensure correct Nek status.
                  call setup_linear_solver(transpose         = trans,
     &                                     solve_baseflow    = .false.,
     &                                     solve_temperature = .true.,
     &                                     recompute_dt      = .false.,
     &                                     cfl_limit         = cfl_limit,
     &                                     vtol              = atol*tol_fact,
     &                                     ptol              = atol*tol_fact)
      ! Set the initial condition of the linearised solver.
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
      ! Integrate the equations forward in time.
                  time = 0.0_dp
                  do istep = 1, nsteps
                     call nek_advance_2Dh_axisym(alpha)
                  end do
      ! Extract the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
      ! Evaluate [exp(T J) - I] dx.
                  call vec_out%sub(vec_in)
      ! Reset the tolerance.
                  param(22) = atol
               class default
                  call type_error('vec_out', 'nek_dvector', 'INOUT', this_module, this_procedure)
               end select
            class default
               call type_error('vec_in', 'nek_dvector', 'IN', this_module, this_procedure)
            end select
         end subroutine jacobian_map

      end submodule fixed_point_2Dh_axisym
