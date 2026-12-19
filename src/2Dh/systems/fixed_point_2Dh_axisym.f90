      submodule(neklab_2Dh_systems) fixed_point_2Dh_axisym
      !! Steady 2Dh axisymmetric map and its Jacobian.
      !!
      !! Settings (init): CFL target, Nek tolerances (factor*atol) and whether
      !! the time step is recomputed from the CFL of X. Defaults are the
      !! origin's (0.4, 0.1, fixed dt of the .par); a case that never calls
      !! init gets them at its first evaluation.
      !!
      !! Restarts: when the vectors carry restart storage (init(use_rst=.true.)),
      !! the Jacobian runs abs(param(27))-1 extra steps after T and stores them
      !! in vec_out, and the next matvec on that vector replaces its start-up
      !! steps by them, as the core Jacobians do. Without storage nothing
      !! changes.
         implicit none
         real(dp), parameter :: alpha = 0.0_dp
      contains

      !====================================================================
      !     SETTINGS
      !====================================================================

         module procedure init_nek_system_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'init_nek_system_2Dh_axisym'
         associate (opts => self%opts, m => this_module, p => this_procedure)
            call set_option('CFL limit', opts%cfl_limit, param(26), SRC_DEFAULT, m, p, cfl_limit, vfmt='F20.8')
            param(26) = opts%cfl_limit
            call set_option('newton_tol_factor', opts%newton_tol_factor, newton_tol_factor_2Dh_default, SRC_DEFAULT, m, p, newton_tol_factor)
            call set_option('recompute_dt', opts%recompute_dt, .true., SRC_DEFAULT, m, p, recompute_dt)
            opts%is_set = .true.
         end associate
         end procedure init_nek_system_2Dh_axisym

         module procedure sync_jacobian_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'sync_jacobian_2Dh_axisym'
         if (.not. allocated(self%jacobian)) return
         select type (jac => self%jacobian)
         type is (nek_jacobian_2Dh_axisym)
            jac%opts = self%opts
         class default
            call type_error('self%jacobian', 'nek_jacobian_2Dh_axisym', 'INOUT', this_module, this_procedure)
         end select
         end procedure sync_jacobian_2Dh_axisym

      !====================================================================
      !     NONLINEAR RESIDUAL
      !====================================================================

         module procedure nonlinear_map_2Dh_axisym
         character(len=*), parameter :: this_procedure = 'nonlinear_map_2Dh_axisym'
         real(dp) :: tol
         if (.not. self%opts%is_set) call self%init()
         call self%sync_jacobian()
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)
               tol = atol*self%opts%newton_tol_factor
      ! Set the initial condition.
               call vec2nek(vx, vy, vz, pr, t, vec_in)
      ! Set appropriate tolerances and Nek status.
               call setup_nonlinear_solver(recompute_dt      = self%opts%recompute_dt,
     &                                     solve_temperature = .true.,
     &                                     cfl_limit         = self%opts%cfl_limit,
     &                                     vtol              = tol,
     &                                     ptol              = tol)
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

      !====================================================================
      !     JACOBIAN
      !====================================================================

         module procedure jac_direct_map_2Dh_axisym
         call jacobian_map(self, vec_in, vec_out, .false., 'jac_direct_map_2Dh_axisym')
         call neklab_timer_dump('J', matvec=self%get_counter(.false.), nsteps=nsteps)
         end procedure jac_direct_map_2Dh_axisym

         module procedure jac_adjoint_map_2Dh_axisym
         call jacobian_map(self, vec_in, vec_out, .true., 'jac_adjoint_map_2Dh_axisym')
         call neklab_timer_dump('JT', rmatvec=self%get_counter(.true.), nsteps=nsteps)
         end procedure jac_adjoint_map_2Dh_axisym

         subroutine jacobian_map(self, vec_in, vec_out, trans, this_procedure)
      !! [exp(T A(X)) - I] dx, or its adjoint, at alpha = 0.
            class(nek_jacobian_2Dh_axisym), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: trans
            character(len=*), intent(in) :: this_procedure
            real(dp) :: atol, tol, cfl
            logical :: rdt
            integer :: nrst
            if (.not. allocated(self%X)) call nek_stop_error('jacobian%X is not set.', this_module, this_procedure)
      ! Settings of the system (synced at its evaluations), else the defaults.
            cfl = cfl_2Dh_system_default
            tol = newton_tol_factor_2Dh_default
            rdt = .false.
            if (self%opts%is_set) then
               cfl = self%opts%cfl_limit
               tol = self%opts%newton_tol_factor
               rdt = self%opts%recompute_dt
            end if
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  atol = param(22)
                  nrst = abs(param(27)) - 1
      ! Set the base flow.
                  call abs_vec2nek(vx, vy, vz, pr, t, self%X)
      ! Ensure correct Nek status.
                  call setup_linear_solver(transpose         = trans,
     &                                     solve_baseflow    = .false.,
     &                                     solve_temperature = .true.,
     &                                     recompute_dt      = rdt,
     &                                     cfl_limit         = cfl,
     &                                     vtol              = atol*tol,
     &                                     ptol              = atol*tol)
      ! Set the initial condition of the linearised solver.
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
      ! Integrate the equations forward in time (restart fields if present).
                  time = 0.0_dp
                  do istep = 1, nsteps
                     call nek_advance_2Dh_axisym(alpha)
                     if (istep <= nrst) call get_rst_2Dh(vec_in, istep)
                  end do
      ! Extract the final solution to vector.
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
      ! Restart fields for the next matvec on vec_out.
                  call compute_rst_2Dh(vec_out, nrst)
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

      !====================================================================
      !     RESTART FIELDS (as the core Jacobians)
      !====================================================================

         subroutine compute_rst_2Dh(vec_out, nrst)
      !! nrst extra linear steps after T; each state is stored in vec_out.
            type(nek_dvector), intent(inout) :: vec_out
            integer, intent(in) :: nrst
            type(nek_dvector), allocatable :: vec_rst
            integer :: itmp
            real(dp) :: rtmp
            if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
            itmp = nsteps
            rtmp = time
            call setup_linear_solver(endtime      = time + nrst*dt,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
            nsteps = itmp
            allocate (vec_rst); call vec_rst%init()
            do istep = nsteps + 1, nsteps + nrst
               call nek_advance_2Dh_axisym(alpha)
               call nek2vec(vec_rst, vxp, vyp, vzp, prp, tp)
               call vec_out%save_rst(vec_rst, istep - nsteps)
            end do
            call vec_rst%free(); deallocate (vec_rst)
            istep = itmp
            time = rtmp
            call setup_linear_solver(endtime      = time,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
         end subroutine compute_rst_2Dh

         subroutine get_rst_2Dh(vec_in, k)
      !! Replace the state after start-up step k by the stored one.
            type(nek_dvector), intent(in) :: vec_in
            integer, intent(in) :: k
            type(nek_dvector), allocatable :: vec_rst
            if (.not. vec_in%has_rst_fields()) return
            allocate (vec_rst); call vec_rst%init()
            call vec_in%get_rst(vec_rst, k)
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_rst)
            call vec_rst%free(); deallocate (vec_rst)
         end subroutine get_rst_2Dh

      end submodule fixed_point_2Dh_axisym
