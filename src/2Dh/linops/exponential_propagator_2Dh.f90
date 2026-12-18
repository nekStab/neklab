      submodule(neklab_2Dh_linops) exponential_propagator_2Dh
      !! exp(tau A) of the linearised 2Dh equations: one integration of the
      !! 2Dh linear stepper over tau, about the fixed base flow self%baseflow.
      !!
      !! recompute_dt per operator and call is that of the origin code (it
      !! differs between init and matvec). Both recompute dt from the same base
      !! flow and CFL target, so it is kept: changing it would move the numbers
      !! of the origin cases.
      !!
      !! Options (init): cfl_limit [0.4]. Restarts: see neklab_2Dh_linops.
         use stdlib_optval, only: optval
         use LightKrylov_Logger, only: type_error
         use neklab_nek_setup, only: setup_linear_solver, nek_log_message, nek_log_warning, nek_stop_error
         use neklab_logging, only: set_option, SRC_DEFAULT
         use neklab_2Dh_utils, only: nek2vec, vec2nek
         use neklab_2Dh_planar, only: init_2Dh_planar
         use neklab_2Dh_axisym, only: init_2Dh_axisym
         use neklab_2Dh_torsion, only: lambda_eq_zero, torsion_lambda
         use neklab_2Dh_stepper, only: nek_advance_2Dh_planar, nek_advance_2Dh_axisym
         implicit none
         include "SIZE"
         include "TOTAL"
         character(len=*), parameter :: this_module = 'neklab_2Dh_linops'
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: STEP_AXISYM = 1, STEP_PLANAR = 2

      contains

      !====================================================================
      !     AXISYMMETRIC, REAL (alpha = 0, lpert = 1)
      !====================================================================

         module subroutine init_exptA_2Dh_axisym_real(self, cfl_limit, recompute_dt)
            class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
            real(dp), optional, intent(in) :: cfl_limit
            logical, optional, intent(in) :: recompute_dt
            character(len=*), parameter :: this_procedure = 'init_exptA_2Dh_axisym_real'
            if (lpert < 1) call nek_stop_error('The real 2Dh operator (alpha = 0) needs lpert >= 1 '//
     &         'in SIZE: recompile.', this_module, this_procedure)
            if (lpert > 1) call nek_log_message('lpert > 1: slot 2 runs as a decoupled copy '//
     &         '(twice the cost of an lpert = 1 build).', this_module, this_procedure)
            call set_cfl(self%cfl_limit, cfl_limit, this_procedure)
            call set_rdt(self%rdt, recompute_dt, this_procedure)
            call check_baseflow(self%baseflow, self%tau, this_procedure)
            call init_2Dh_axisym(.true.)                ! no-op if already done
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_message('Set self%baseflow -> vx, vy, vz, pr, t', this_module, this_procedure)
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = rdt_of(self%rdt, .false.),
     &                               cfl_limit         = self%cfl_limit)
            self%is_set = .true.
         end subroutine init_exptA_2Dh_axisym_real

         module subroutine exptA_2Dh_axisym_matvec_real(self, vec_in, vec_out)
            class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            call axisym_real(self, vec_in, vec_out, .false., 'exptA_2Dh_axisym_matvec_real')
         end subroutine exptA_2Dh_axisym_matvec_real

         module subroutine exptA_2Dh_axisym_rmatvec_real(self, vec_in, vec_out)
            class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            call axisym_real(self, vec_in, vec_out, .true., 'exptA_2Dh_axisym_rmatvec_real')
         end subroutine exptA_2Dh_axisym_rmatvec_real

         subroutine axisym_real(self, vec_in, vec_out, transpose, this_procedure)
            class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
            class(abstract_vector_rdp), intent(in) :: vec_in
            class(abstract_vector_rdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: this_procedure
            if (.not. self%is_set) call nek_stop_error('Operator used uninitialized: call init().',
     &         this_module, this_procedure)
            select type (vec_in)
            type is (nek_dvector)
               select type (vec_out)
               type is (nek_dvector)
                  call vec2nek(vx, vy, vz, pr, t, self%baseflow)
                  call setup_linear_solver(transpose         = transpose,
     &                                     silent            = .false.,
     &                                     solve_temperature = .true.,
     &                                     endtime           = self%tau,
     &                                     recompute_dt      = rdt_of(self%rdt, .true.),
     &                                     cfl_limit         = self%cfl_limit)
                  call run_real(vec_in, vec_out, STEP_AXISYM, 0.0_dp, .false.)
               class default
                  call type_error('vec_out', 'nek_dvector', 'INOUT', this_module, this_procedure)
               end select
            class default
               call type_error('vec_in', 'nek_dvector', 'IN', this_module, this_procedure)
            end select
         end subroutine axisym_real

      !====================================================================
      !     AXISYMMETRIC, COMPLEX (any alpha, lpert = 2; torsion automatic)
      !====================================================================

         module subroutine init_exptA_2Dh_axisym(self, cfl_limit, recompute_dt)
            class(exptA_2Dh_axisym_linop), intent(inout) :: self
            real(dp), optional, intent(in) :: cfl_limit
            logical, optional, intent(in) :: recompute_dt
            character(len=*), parameter :: this_procedure = 'init_exptA_2Dh_axisym'
            character(len=256) :: msg
            if (lpert /= 2) call nek_stop_error('The complex 2Dh operator needs lpert = 2 '//
     &         '(Re and Im slots) in SIZE: recompile.', this_module, this_procedure)
            call check_baseflow(self%baseflow, self%tau, this_procedure)
            call set_cfl(self%cfl_limit, cfl_limit, this_procedure)
            call set_rdt(self%rdt, recompute_dt, this_procedure)
            call init_2Dh_axisym(.true.)                ! no-op if already done; activates torsion
            self%torsion = .not. lambda_eq_zero
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_message('Set self%baseflow -> vx, vy, vz, pr, t', this_module, this_procedure)
            write (msg, '(A,ES14.6,A,ES14.6,A,ES14.6)') 'axisym propagator: alpha =', self%alpha,
     &         ', lambda =', torsion_lambda(), ', tau =', self%tau
            call nek_log_message(msg, this_module, this_procedure)
            if (self%alpha == 0.0_dp) call nek_log_message('alpha = 0: Re and Im are '//
     &         'independent real problems (exptA_2Dh_axisym_linop_real does one at half the cost).',
     &         this_module, this_procedure)
      ! origin: torus init without, helix init with dt recomputation
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = rdt_of(self%rdt, self%torsion),
     &                               cfl_limit         = self%cfl_limit)
            self%is_set = .true.
         end subroutine init_exptA_2Dh_axisym

         module subroutine exptA_2Dh_axisym_matvec(self, vec_in, vec_out)
            class(exptA_2Dh_axisym_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            call axisym_complex(self, vec_in, vec_out, .false., 'exptA_2Dh_axisym_matvec')
         end subroutine exptA_2Dh_axisym_matvec

         module subroutine exptA_2Dh_axisym_rmatvec(self, vec_in, vec_out)
      !! Adjoint: same alpha, same dt/nsteps; the adjoint terms switch on ifadj.
            class(exptA_2Dh_axisym_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            call axisym_complex(self, vec_in, vec_out, .true., 'exptA_2Dh_axisym_rmatvec')
         end subroutine exptA_2Dh_axisym_rmatvec

         subroutine axisym_complex(self, vec_in, vec_out, transpose, this_procedure)
            class(exptA_2Dh_axisym_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: this_procedure
            if (.not. self%is_set) call nek_stop_error('Operator used uninitialized: call init().',
     &         this_module, this_procedure)
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)
                  call vec2nek(vx, vy, vz, pr, t, self%baseflow)
      ! origin: torus matvec with, helix matvec without dt recomputation
                  call setup_linear_solver(transpose         = transpose,
     &                                     silent            = .false.,
     &                                     solve_temperature = .true.,
     &                                     endtime           = self%tau,
     &                                     recompute_dt      = rdt_of(self%rdt, .not. self%torsion),
     &                                     cfl_limit         = self%cfl_limit)
      ! origin: the helix operator propagates the velocity only (prp zeroed
      ! at the start and the end)
                  call run_complex(vec_in, vec_out, STEP_AXISYM, self%alpha, .false.,
     &                             self%torsion)
               class default
                  call type_error('vec_out', 'nek_zvector', 'INOUT', this_module, this_procedure)
               end select
            class default
               call type_error('vec_in', 'nek_zvector', 'IN', this_module, this_procedure)
            end select
         end subroutine axisym_complex

      !====================================================================
      !     PLANAR, COMPLEX (betaz /= 0, lpert = 2)
      !====================================================================

         module subroutine init_exptA_2Dh_planar(self, cfl_limit, recompute_dt)
            class(exptA_2Dh_planar_linop), intent(inout) :: self
            real(dp), optional, intent(in) :: cfl_limit
            logical, optional, intent(in) :: recompute_dt
            character(len=*), parameter :: this_procedure = 'init_exptA_2Dh_planar'
            character(len=256) :: msg
            logical :: if_advW
            real(dp) :: wmax
            real(dp), external :: glamax
            if (self%betaz == 0.0_dp) call nek_stop_error('betaz = 0 is a plain 2D problem with w '//
     &         'as a passive scalar: use exptA_temp_linop with the temperature as w.',
     &         this_module, this_procedure)
            if (lpert /= 2) call nek_stop_error('The planar 2Dh operator needs lpert = 2 '//
     &         '(Re and Im slots) in SIZE: recompile.', this_module, this_procedure)
            call check_baseflow(self%baseflow, self%tau, this_procedure)
            call set_cfl(self%cfl_limit, cfl_limit, this_procedure)
            call set_rdt(self%rdt, recompute_dt, this_procedure)
            call init_2Dh_planar(.true.)                ! no-op if already done
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_message('Set self%baseflow -> vx, vy, vz, pr, t', this_module, this_procedure)
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = rdt_of(self%rdt, .true.),
     &                               cfl_limit         = self%cfl_limit)
            if_advW = check_W(self%if_advW, self%betaz)
            msg = 'W advection is '//merge('active.  ', 'inactive.', if_advW)
            call nek_log_message(msg, this_module, this_procedure)
            if (if_advW) then
               wmax = glamax(t(1, 1, 1, 1, 1), lx1*ly1*lz1*nelv)
               write (msg, '(A,1pE12.4)') '    max|W| = ', wmax
               call nek_log_message(msg, this_module, this_procedure)
               write (msg, '(A,1pE12.4)') '     betaz = ', self%betaz
               call nek_log_message(msg, this_module, this_procedure)
            end if
            self%is_set = .true.
         end subroutine init_exptA_2Dh_planar

         module subroutine exptA_2Dh_planar_matvec(self, vec_in, vec_out)
            class(exptA_2Dh_planar_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            call planar(self, vec_in, vec_out, .false., 'exptA_2Dh_planar_matvec')
         end subroutine exptA_2Dh_planar_matvec

         module subroutine exptA_2Dh_planar_rmatvec(self, vec_in, vec_out)
      !! Same betaz and dt/nsteps as matvec: the adjoint terms switch on ifadj,
      !! so this is the adjoint of the same discrete propagator.
            class(exptA_2Dh_planar_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            call planar(self, vec_in, vec_out, .true., 'exptA_2Dh_planar_rmatvec')
         end subroutine exptA_2Dh_planar_rmatvec

         subroutine planar(self, vec_in, vec_out, transpose, this_procedure)
            class(exptA_2Dh_planar_linop), intent(inout) :: self
            class(abstract_vector_cdp), intent(in) :: vec_in
            class(abstract_vector_cdp), intent(inout) :: vec_out
            logical, intent(in) :: transpose
            character(len=*), intent(in) :: this_procedure
            logical :: if_advW
            if (.not. self%is_set) call nek_stop_error('Operator used uninitialized: call init().',
     &         this_module, this_procedure)
            select type (vec_in)
            type is (nek_zvector)
               select type (vec_out)
               type is (nek_zvector)
                  call vec2nek(vx, vy, vz, pr, t, self%baseflow)
                  if_advW = check_W(self%if_advW, self%betaz)
                  call setup_linear_solver(transpose         = transpose,
     &                                     silent            = .false.,
     &                                     solve_temperature = .true.,
     &                                     endtime           = self%tau,
     &                                     recompute_dt      = rdt_of(self%rdt, .false.),
     &                                     cfl_limit         = self%cfl_limit)
                  call run_complex(vec_in, vec_out, STEP_PLANAR, self%betaz, if_advW, .false.)
               class default
                  call type_error('vec_out', 'nek_zvector', 'INOUT', this_module, this_procedure)
               end select
            class default
               call type_error('vec_in', 'nek_zvector', 'IN', this_module, this_procedure)
            end select
         end subroutine planar

      !====================================================================
      !     HELPERS
      !====================================================================

         subroutine set_cfl(cfl, cfl_usr, caller)
      !! CFL target of an operator: the argument of init, else the default.
            real(dp), intent(inout) :: cfl
            real(dp), optional, intent(in) :: cfl_usr
            character(len=*), intent(in) :: caller
            cfl = 0.0_dp
            call set_option('CFL limit', cfl, cfl_limit_2Dh, SRC_DEFAULT, this_module, caller,
     &                      cfl_usr, vfmt='F20.8')
         end subroutine set_cfl

         subroutine set_rdt(rdt, rdt_usr, caller)
      !! recompute_dt of an operator: -1 (origin choice) unless given.
            integer, intent(out) :: rdt
            logical, optional, intent(in) :: rdt_usr
            character(len=*), intent(in) :: caller
            rdt = -1
            if (present(rdt_usr)) then
               rdt = merge(1, 0, rdt_usr)
               call nek_log_message('recompute_dt = '//merge('.true. ', '.false.', rdt_usr)//
     &            ' (init and every matvec)', this_module, caller)
            end if
         end subroutine set_rdt

         logical pure function rdt_of(rdt, origin) result(yes)
      !! The recompute_dt to use: the init argument, else the origin's choice.
            integer, intent(in) :: rdt
            logical, intent(in) :: origin
            if (rdt < 0) then
               yes = origin
            else
               yes = (rdt == 1)
            end if
         end function rdt_of

         subroutine lin_step(kind, wav, advW)
      !! One linear 2Dh step: axisymmetric at alpha = wav, or planar at
      !! betaz = wav.
            integer, intent(in) :: kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW
            if (kind == STEP_AXISYM) then
               call nek_advance_2Dh_axisym(wav)
            else
               call nek_advance_2Dh_planar(wav, advW)
            end if
         end subroutine lin_step

         subroutine run_real(vec_in, vec_out, kind, wav, advW)
      !! nsteps linear steps from time = 0, vec_in -> vec_out, with restart
      !! fields when the vectors carry them.
            type(nek_dvector), intent(in) :: vec_in
            type(nek_dvector), intent(inout) :: vec_out
            integer, intent(in) :: kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW
            type(nek_dvector), allocatable :: vrst
            integer :: nrst, itmp
            real(dp) :: rtmp
            nrst = abs(param(27)) - 1
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
            time = 0.0_dp
            do istep = 1, nsteps
               call lin_step(kind, wav, advW)
               if (istep <= nrst .and. vec_in%has_rst_fields()) then
                  allocate (vrst); call vrst%init()
                  call vec_in%get_rst(vrst, istep)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vrst)
                  call vrst%free(); deallocate (vrst)
               end if
            end do
            call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
      ! restart fields: nrst extra steps after tau, stored in vec_out
            if (nrst < 1 .or. .not. vec_out%has_rst_storage()) return
            call begin_extra_steps(nrst, itmp, rtmp)
            allocate (vrst); call vrst%init()
            do istep = nsteps + 1, nsteps + nrst
               call lin_step(kind, wav, advW)
               call nek2vec(vrst, vxp, vyp, vzp, prp, tp)
               call vec_out%save_rst(vrst, istep - nsteps)
            end do
            call vrst%free(); deallocate (vrst)
            call end_extra_steps(itmp, rtmp)
         end subroutine run_real

         subroutine run_complex(vec_in, vec_out, kind, wav, advW, zero_pr)
      !! As run_real, on the Re and Im slots. zero_pr: prp is zeroed at the
      !! start and at the end (the origin's helix operator).
            type(nek_zvector), intent(in) :: vec_in
            type(nek_zvector), intent(inout) :: vec_out
            integer, intent(in) :: kind
            real(dp), intent(in) :: wav
            logical, intent(in) :: advW, zero_pr
            type(nek_zvector), allocatable :: vrst
            integer :: nrst, itmp
            real(dp) :: rtmp
            nrst = abs(param(27)) - 1
            call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
            if (zero_pr) call rzero(prp, lp*lpert)
            time = 0.0_dp
            do istep = 1, nsteps
               call lin_step(kind, wav, advW)
               if (istep <= nrst .and. vec_in%has_rst_fields()) then
                  allocate (vrst); call vrst%init()
                  call vec_in%get_rst(vrst, istep)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vrst)
                  call vrst%free(); deallocate (vrst)
               end if
            end do
      ! restart fields first: the extra steps continue from the state at tau
            if (nrst >= 1 .and. vec_out%has_rst_storage()) then
               allocate (vrst); call vrst%init()
               call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)   ! the state at tau
               call begin_extra_steps(nrst, itmp, rtmp)
               do istep = nsteps + 1, nsteps + nrst
                  call lin_step(kind, wav, advW)
                  call nek2vec(vrst, vxp, vyp, vzp, prp, tp)
                  call vec_out%save_rst(vrst, istep - nsteps)
               end do
               call end_extra_steps(itmp, rtmp)
               call vec2nek(vxp, vyp, vzp, prp, tp, vec_out)   ! back to the state at tau
               call vrst%free(); deallocate (vrst)
            end if
            if (zero_pr) call rzero(prp, lp*lpert)
            call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
         end subroutine run_complex

         subroutine begin_extra_steps(nrst, itmp, rtmp)
      !! Extend the run by nrst steps at the same dt (core exptA_compute_rst).
            integer, intent(in) :: nrst
            integer, intent(out) :: itmp
            real(dp), intent(out) :: rtmp
            itmp = nsteps
            rtmp = time
            call setup_linear_solver(endtime      = time + nrst*dt,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
            nsteps = itmp
         end subroutine begin_extra_steps

         subroutine end_extra_steps(itmp, rtmp)
            integer, intent(in) :: itmp
            real(dp), intent(in) :: rtmp
            istep = itmp
            time = rtmp
            call setup_linear_solver(endtime      = time,
     &                               recompute_dt = .false.,
     &                               silent       = .true.)
         end subroutine end_extra_steps

         subroutine check_baseflow(bf, tau, caller)
            type(nek_dvector), intent(in) :: bf
            real(dp), intent(in) :: tau
            character(len=*), intent(in) :: caller
            if (.not. allocated(bf%vx)) call nek_stop_error('Set op%baseflow (an initialised '//
     &         'nek_dvector) before init().', this_module, caller)
            if (tau <= 0.0_dp) call nek_stop_error('Set op%tau > 0 before init().', this_module, caller)
         end subroutine check_baseflow

         logical function check_W(if_advW_in, betaz) result(if_advW)
      !! Whether the spanwise advection by the base-flow W is on; stops if it was
      !! requested on a zero W, warns if W is non-zero and it was not requested.
      !! Re-evaluated at every call (after each reset of the base flow).
            logical, intent(in) :: if_advW_in
            real(dp), intent(in) :: betaz
            character(len=*), parameter :: this_procedure = 'check_W'
            real(dp) :: wmax
            real(dp), external :: glamax
            wmax = glamax(t(1, 1, 1, 1, 1), lx1*ly1*lz1*nelv)
            if_advW = if_advW_in
            if (wmax < wtol_2Dh .and. if_advW_in) then
               call nek_stop_error('W advection is enabled, but the W field is zero.',
     &            this_module, this_procedure)
            else if (wmax >= wtol_2Dh .and. .not. if_advW_in) then
               call nek_log_warning('The W field is nonzero but W advection is disabled.',
     &            this_module, this_procedure)
            end if
         end function check_W

      end submodule exponential_propagator_2Dh
