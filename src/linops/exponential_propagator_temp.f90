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
         character(len=*), parameter :: this_procedure = 'exptA_temp_matvec'
         integer :: nrst
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

               nrst = abs(param(27)) - 1
      ! Set baseflow.
               call vec2nek(vx, vy, vz, pr, t, self%baseflow)
      
      ! Set nek configuration (after the v[xzy] and v[xyz]p fields are updated)
               call setup_linear_solver(transpose         = .false.,
     &                                  solve_temperature = .true.,
     &                                  silent            = .true.,
     &                                  endtime           = self%tau,
     &                                  recompute_dt      = self%opts%recompute_dt,
     &                                  cfl_limit         = self%opts%cfl_limit)

      ! Set initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do
         
      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst)

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure

         module procedure exptA_temp_rmatvec
         character(len=*), parameter :: this_procedure = 'exptA_temp_rmatvec'
         integer :: nrst
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

               nrst = abs(param(27)) - 1
      ! Set baseflow.
               call vec2nek(vx, vy, vz, pr, t, self%baseflow)
      
      ! Set nek configuration (after the v[xzy] and v[xyz]p fields are updated)
               call setup_linear_solver(transpose         = .true.,
     &                                  solve_temperature = .true.,
     &                                  silent            = .true.,
     &                                  endtime           = self%tau,
     &                                  recompute_dt      = self%opts%recompute_dt,
     &                                  cfl_limit         = self%opts%cfl_limit)

      ! Set initial condition for the linearized solver.
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)

      ! Integrate the equations forward in time.
               time = 0.0_dp
               do istep = 1, nsteps

                  call nek_advance()

                  ! Set restart fields if present.
                  if (istep <= nrst) call self%get_rst(vec_in, istep)

               end do

      ! Copy the final solution to vector.
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)

      ! Compute restart fields.
               call self%compute_rst(vec_out, nrst)

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure

         module procedure exptA_temp_compute_rst
            character(len=*), parameter :: this_procedure = 'exptA_temp_compute_rst'
            type(nek_dvector), allocatable :: vec_rst
            character(len=128) :: msg
            integer :: irst, itmp
            real(dp) :: rtmp
            select type(vec_out)
            type is (nek_dvector)
               ! nothing to do without restart storage or for a first-order scheme
               if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return

               write(msg,'(A,I0,A)') 'Run ', nrst, ' extra step(s) to fill up restart arrays.'
               call nek_log_debug(msg, this_module, this_procedure)
               
               ! We don't need to reset the end time but we do it to get a clean logfile
               itmp = nsteps; rtmp = time
               call setup_linear_solver(endtime           = time + nrst*dt,
     &                                  recompute_dt      = .false.,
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
               istep = itmp; time  = rtmp
               call setup_linear_solver(endtime           = time,  
     &                                  recompute_dt      = .false.,
     &                                  solve_temperature = .true.,
     &                                  silent            = .true.)
            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         end procedure

         module procedure exptA_temp_get_rst
            character(len=*), parameter :: this_procedure = 'exptA_temp_get_rst'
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
