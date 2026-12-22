      submodule(neklab_systems) fixed_point
         implicit none
      contains
         module procedure init_nek_system
         character(len=128) :: msg
         character(len=*), parameter :: this_procedure = 'init_nek_system'
         character(len=*), parameter :: from_par = '      [.par]'
         character(len=*), parameter :: default  = '      [default]'
         character(len=*), parameter :: from_usr = '      [.usr]'
         integer, parameter :: pad = 25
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
            call set_option('newton_tol_factor', opts%newton_tol_factor, 0.1_dp, SRC_DEFAULT, m, p,
     &                      newton_tol_factor)

            opts%is_set = .true.
         end associate
         end procedure

         module procedure sync_nek_jacobian
            character(len=*), parameter :: this_procedure = 'sync_nek_jacobian'
            select type (jac => self%jacobian)
            type is (nek_jacobian)
               jac%opts = self%opts
            class default
               call nek_stop_error('nek_system expects a nek_jacobian.', this_module, this_procedure)
            end select
         end procedure

         module procedure nonlinear_map
         character(len=*), parameter :: this_procedure = 'nonlinear_map'
         real(dp) :: ptol, vtol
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
               call setup_nonlinear_solver(recompute_dt = self%opts%recompute_dt, 
     &                                     endtime      = self%opts%endtime,
     &                                     cfl_limit    = self%opts%cfl_limit,
     &                                     ptol         = ptol,
     &                                     vtol         = vtol)
      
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
         end procedure nonlinear_map

         module procedure jac_exptA_matvec
         character(len=*), parameter :: this_procedure = 'jac_exptA_matvec'
         integer :: nrst
         real(dp) :: atol, ptol, vtol
         if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, this_procedure)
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
               call setup_linear_solver(solve_baseflow = .false.,
     &                                  endtime        = self%opts%endtime,
     &                                  cfl_limit      = self%opts%cfl_limit,
     &                                  ptol           = ptol,
     &                                  vtol           = vtol)

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do

      ! Extract the final solution to vector.   
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst)

      ! Evaluate [ exp(tau*J) - I ] @ dx.
               call vec_out%sub(vec_in)

      ! Reset tolerances.
               param(22) = atol

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure jac_exptA_matvec
      
         module procedure jac_exptA_rmatvec
         character(len=*), parameter :: this_procedure = 'jac_exptA_rmatvec'
         integer :: nrst
         real(dp) :: atol, ptol, vtol
         if (.not. self%opts%is_set) call nek_stop_error('Jacobian used uninitialized.', this_module, this_procedure)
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
               call setup_linear_solver(transpose      = .true., 
     &                                  solve_baseflow = .false.,
     &                                  endtime        = self%opts%endtime,
     &                                  cfl_limit      = self%opts%cfl_limit,
     &                                  ptol           = ptol,
     &                                  vtol           = vtol)

      ! Set the initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do

      ! Extract the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst, transpose=.true.)

      ! Evaluate [ exp(tau*J) - I ] @ dx.
               call vec_out%sub(vec_in)

      ! Reset tolerances.
               param(22) = atol

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure jac_exptA_rmatvec

         module procedure jac_exptA_compute_rst
            character(len=*), parameter :: this_procedure = 'jac_exptA_compute_rst'
            type(nek_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            integer :: irst, itmp
            select type(vec_out)
            type is (nek_dvector)
               ! nothing to do without restart storage or for a first-order scheme
               if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return

               write(msg,'(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
               call nek_log_debug(msg, this_module, this_procedure)
               
               ! We don't need to reset the end time but we do it to get a clean logfile
               itmp = nsteps
               call setup_linear_solver(endtime           = self%opts%endtime + nrst*dt,
     &                                  transpose         = transpose,
     &                                  solve_temperature = .true.,
     &                                  silent            = .true.)
               nsteps = itmp
               allocate(vec_rst); call vec_rst%init()
               do irst= 1, nrst
                  istep = nsteps + irst
                  call nek_advance()
                  call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
                  call vec_out%save_rst(vec_rst, irst)
               end do
               call vec_rst%free(); deallocate(vec_rst)

               ! Reset iteration count and time
               istep = itmp; time = self%opts%endtime
               call setup_linear_solver(endtime           = self%opts%endtime,  
     &                                  transpose         = transpose,
     &                                  solve_temperature = .true.,
     &                                  silent            = .true.)
            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         end procedure

         module procedure jac_exptA_get_rst
            character(len=*), parameter :: this_procedure = 'jac_exptA_get_rst'
            type(nek_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            select type(vec_in)
            type is (nek_dvector)
               if (vec_in%has_rst_fields()) then
                  allocate(vec_rst); call vec_rst%init()
                  call vec_in%get_rst(vec_rst, istep)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
                  call vec_rst%free(); deallocate(vec_rst)
               end if
            class default
               call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
            end select
         end procedure
      end submodule
