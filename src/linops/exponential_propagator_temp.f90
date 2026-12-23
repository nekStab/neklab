      submodule(neklab_linops) exponential_propagator_temp
         implicit none
      contains
         module procedure init_exptA_temp
         character(len=*), parameter :: this_procedure = 'exptA_temp_init'
         logical :: silent_
         silent_ = optval(silent, .false.)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! minimal tolerances: from the .par at every init (keep=.false.)
            call set_option('min values for ptol', opts%ptol_min_par, param(21), SRC_PAR, m, p, keep=.false.)
            call set_option('min values for vtol', opts%vtol_min_par, param(22), SRC_PAR, m, p, keep=.false.)
      
         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if
      
         ! solver
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_PAR, m, p, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('vtol/ptol ratio', opts%p2v_factor, param(22)/param(21), SRC_PAR, m, p, p2v_factor)
      
         ! tolerances: vtol = ptol * vtol/ptol ratio
            call set_option('pressure tol', opts%ptol, param(21), SRC_PAR, m, p, ptol)
            opts%vtol = opts%ptol * opts%p2v_factor
            param(21) = opts%ptol
            param(22) = opts%vtol
            call log_setting('velocity tol', opts%vtol, SRC_NONE, m, p)

         ! recompute_dt
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)
            
         ! For the baseflow field for dt/nsteps/cfl computation.
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_information("Set self%baseflow -> vx, vy, vz, pr, t", m, p)
         ! Setup Nek5000 for perturbation solver.
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               silent            = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = opts%recompute_dt,
     &                               cfl_limit         = opts%cfl_limit,
     &                               vtol              = opts%vtol,
     &                               ptol              = opts%ptol)
            if (.not. silent_) call nek_status(.true.)

            opts%is_set = .true.
         end associate
         end procedure

         module procedure exptA_temp_matvec
            call exptA_temp_map(self, vec_in, vec_out, .false., 'exptA_matvec')
         end procedure

         module procedure exptA_temp_rmatvec
            call exptA_temp_map(self, vec_in, vec_out, .true., 'exptA_rmatvec')
         end procedure

      !---------------------------------------------------
      !
      ! HELPER PROCEDURE FOR THE EXPONENTIAL PROPAGATOR
      !
      !---------------------------------------------------

         subroutine exptA_temp_map(self, vec_in, vec_out, trans, caller)
            !! exp(tau*A) or exp(tau*A^T) with temperature applied to a vector.
            class(exptA_temp_linop), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: caller
            ! internal
            integer :: nrst
            if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, caller)
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
   
                  nrst = abs(param(27)) - 1      
         ! Set baseflow.
                  call vec2nek(vx, vy, vz, pr, t, self%baseflow)
         
         ! Set nek configuration (after the v[xzy] and v[xyz]p fields are updated)   
                  call setup_linear_solver(transpose         = trans,
     &                                     solve_temperature = .true.,
     &                                     silent            = .true.,
     &                                     endtime           = self%tau,
     &                                     recompute_dt      = self%opts%recompute_dt,
     &                                     cfl_limit         = self%opts%cfl_limit)
   
         ! Set initial condition for the linearized solver.
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
         
         ! Integrate the equations forward in time.
                  time = 0.0_dp
                  do istep = 1, nsteps
   
                     call nek_advance()
                     
                     ! Set restart fields if present.
                     if (istep <= nrst) call LNS_get_rst(vec_in, istep)
   
                  end do
         
         ! Copy the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
         
         ! Compute restart fields.
                  call LNS_compute_rst(vec_out, nrst, trans=trans, solve_temperature=.true.)
   
               class default
                  call type_error('vec_out','nek_dvector','OUT',this_module, caller)
               end select
            class default
               call type_error('vec_in','nek_dvector','IN',this_module, caller)
            end select
            end subroutine exptA_temp_map
         
      end submodule
