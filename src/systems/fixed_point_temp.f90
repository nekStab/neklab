      submodule(neklab_systems) fixed_point_temp
         implicit none
      contains
         module procedure init_nek_temp_system
         character(len=*), parameter :: this_procedure = 'init_nek_temp_system'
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

            opts%is_set = .true.
         end associate
         end procedure

         module procedure sync_nek_temp_jacobian
            character(len=*), parameter :: this_procedure = 'sync_nek_temp_jacobian'
            select type (jac => self%jacobian)
            type is (nek_temp_jacobian)
               jac%opts = self%opts
            class default
               call nek_stop_error('nek_temp_system expects a nek_temp_jacobian.', this_module, this_procedure)
            end select
         end procedure

         module procedure nonlinear_map_temp
         real(dp) :: vtol, ptol
         character(len=*), parameter :: this_procedure = 'nonlinear_map_temp'
         if (.not. self%opts%is_set) call nek_stop_error('System used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)
         
               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)

      ! Set the initial condition for the nonlinear solver.
               call vec2nek(vx, vy, vz, pr, t, vec_in)

      ! Set appropriate tolerances.
               call setup_nonlinear_solver(endtime           = self%opts%endtime,
     &                                     recompute_dt      = self%opts%recompute_dt, 
     &                                     solve_temperature = .true.,
     &                                     cfl_limit         = self%opts%cfl_limit,
     &                                     ptol              = ptol,
     &                                     vtol              = vtol)

      ! Integrate the nonlinear equations forward
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

               end do

      ! Extract the final solution to vector.
               call nek2vec(vec_out, vx, vy, vz, pr, t)

      ! Evaluate residual F(X) - X.
               call vec_out%sub(vec_in)

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
      ! sync options with jacobian
         call self%sync_jacobian()
         end procedure nonlinear_map_temp
      
         module procedure jac_exptA_temp_matvec
            call jac_temp_map(self, vec_in, vec_out, .false., 'jac_exptA_temp_matvec')
         end procedure jac_exptA_temp_matvec
      
         module procedure jac_exptA_temp_rmatvec
            call jac_temp_map(self, vec_in, vec_out, .true., 'jac_exptA_temp_rmatvec')
         end procedure jac_exptA_temp_rmatvec

         !---------------------------------------------------
      !
      ! HELPER PROCEDURE FOR THE JACOBIAN
      !
      !---------------------------------------------------

         subroutine jac_temp_map(self, vec_in, vec_out, trans, caller)
         !! exp(tau*A) or exp(tau*A^T) applied to a vector.
         class(nek_temp_jacobian), intent(inout) :: self
         class(abstract_vector_rdp), intent(in) :: vec_in
         class(abstract_vector_rdp), intent(inout) :: vec_out
         logical, intent(in) :: trans
         character(len=*), intent(in) :: caller
         integer :: nrst
         real(dp) :: atol, ptol, vtol
         if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, caller)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

               nrst = abs(param(27)) - 1
               atol = param(22)
               ptol = max(self%opts%ptol_min_par, atol * self%opts%newton_tol_factor)
               vtol = max(self%opts%vtol_min_par, atol * self%opts%newton_tol_factor * self%opts%p2v_factor)

      ! Set baseflow.
               call abs_vec2nek(vx, vy, vz, pr, t, self%X)

      ! Ensure correct nek status.
               call setup_linear_solver(solve_baseflow    = .false.,
     &                                  transpose         = trans,
     &                                  solve_temperature = .true.,
     &                                  endtime           = self%opts%endtime,
     &                                  cfl_limit         = self%opts%cfl_limit,
     &                                  ptol              = ptol,
     &                                  vtol              = vtol)

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call LNS_get_rst(vec_in, istep)

               end do

      ! Extract the final solution to vector.   
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call LNS_compute_rst(vec_out, nrst, trans=trans)

      ! Evaluate [ exp(tau*J) - I ] @ dx.
               call vec_out%sub(vec_in)

      ! Reset tolerances.
               param(22) = atol

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module,caller)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module,caller)
         end select
         end subroutine jac_temp_map

      end submodule
