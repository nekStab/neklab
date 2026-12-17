      submodule(neklab_2Dh_linops) exponential_propagator_2Dh
      !! exp(tau A) of the linearised 2Dh equations: one integration of the
      !! 2Dh linear stepper over tau, about the fixed base flow self%baseflow.
      !!
      !! recompute_dt per operator and call is that of the origin code (it
      !! differs between init and matvec); kept for the non-regression run and
      !! to be made consistent afterwards (PLAN.md, phase 5).
         use stdlib_optval, only: optval
         use LightKrylov_Logger, only: type_error
         use neklab_nek_setup, only: setup_linear_solver, nek_log_message, nek_log_warning, nek_stop_error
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

      contains

      !====================================================================
      !     AXISYMMETRIC, REAL (alpha = 0, lpert = 1)
      !====================================================================

         module subroutine init_exptA_2Dh_axisym_real(self)
            class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
            character(len=*), parameter :: this_procedure = 'init_exptA_2Dh_axisym_real'
            if (lpert /= 1) call nek_stop_error('The real 2Dh operator (alpha = 0) needs lpert = 1 '//
     &         'in SIZE: recompile, or use exptA_2Dh_axisym_linop (complex) with lpert = 2.',
     &         this_module, this_procedure)
            call check_baseflow(self%baseflow, self%tau, this_procedure)
            call init_2Dh_axisym(.true.)                ! no-op if already done
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_message('Set self%baseflow -> vx, vy, vz, pr, t', this_module, this_procedure)
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = .false.,
     &                               cfl_limit         = cfl_limit_2Dh)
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
     &                                     recompute_dt      = .true.,
     &                                     cfl_limit         = cfl_limit_2Dh)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
                  call run_axisym(0.0_dp)
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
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

         module subroutine init_exptA_2Dh_axisym(self)
            class(exptA_2Dh_axisym_linop), intent(inout) :: self
            character(len=*), parameter :: this_procedure = 'init_exptA_2Dh_axisym'
            character(len=256) :: msg
            if (lpert /= 2) call nek_stop_error('The complex 2Dh operator needs lpert = 2 '//
     &         '(Re and Im slots) in SIZE: recompile.', this_module, this_procedure)
            call check_baseflow(self%baseflow, self%tau, this_procedure)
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
     &                               recompute_dt      = self%torsion,
     &                               cfl_limit         = cfl_limit_2Dh)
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
     &                                     recompute_dt      = .not. self%torsion,
     &                                     cfl_limit         = cfl_limit_2Dh)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
      ! origin: the helix operator propagates the velocity only
                  if (self%torsion) call rzero(prp, lp*lpert)
                  call run_axisym(self%alpha)
                  if (self%torsion) call rzero(prp, lp*lpert)
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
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

         module subroutine init_exptA_2Dh_planar(self)
            class(exptA_2Dh_planar_linop), intent(inout) :: self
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
            call init_2Dh_planar(.true.)                ! no-op if already done
            call vec2nek(vx, vy, vz, pr, t, self%baseflow)
            call nek_log_message('Set self%baseflow -> vx, vy, vz, pr, t', this_module, this_procedure)
            call setup_linear_solver(solve_baseflow    = .false.,
     &                               solve_temperature = .true.,
     &                               endtime           = self%tau,
     &                               recompute_dt      = .true.,
     &                               cfl_limit         = cfl_limit_2Dh)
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
     &                                     recompute_dt      = .false.,
     &                                     cfl_limit         = cfl_limit_2Dh)
                  call vec2nek(vxp, vyp, vzp, prp, tp, vec_in)
                  time = 0.0_dp
                  do istep = 1, nsteps
                     call nek_advance_2Dh_planar(self%betaz, if_advW)
                  end do
                  call nek2vec(vec_out, vxp, vyp, vzp, prp, tp)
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

         subroutine run_axisym(alpha)
      !! nsteps linear axisymmetric steps from time = 0.
            real(dp), intent(in) :: alpha
            time = 0.0_dp
            do istep = 1, nsteps
               call nek_advance_2Dh_axisym(alpha)
            end do
         end subroutine run_axisym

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
