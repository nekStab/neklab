      submodule(neklab_linops) lns_exponential
      !! exp(tau A) b with A = P L P (lns_operator.f90), evaluated with
      !! LightKrylov's sub-stepped Krylov exponential (kexpm_substep).
      !!
      !! The input is projected before the exponential is applied.
         implicit none
      contains

      !------------------------------------------
      !-----     TYPE-BOUND PROCEDURES      -----
      !------------------------------------------

         module procedure init_LNS_exptA
         character(len=*), parameter :: this_procedure = 'init_LNS_exptA'
         logical :: silent_
         silent_ = optval(silent, .false.)
         associate (m => this_module, p => this_procedure)
         ! horizon (may also be set by the constructor: LNS_exptA_linop(tau, bf))
            if (present(tau)) self%tau = tau
            call log_setting('tau', self%tau, SRC_USR, m, p)

         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if

         ! Krylov exponential: tolerance relative to ||b||, basis size per sub-step
            call set_option('kexpm rtol', self%rtol, 1.0e-10_dp, SRC_DEFAULT, m, p, rtol)
            self%kopts%kdim = optval(kdim, 30)

         ! learned sub-step counts belong to the previous operator/horizon
            call self%meta_dir%forget() ; call self%meta_dir%reset()
            call self%meta_adj%forget() ; call self%meta_adj%reset()

         ! A = P L P (ptol, include_convection, project_input are stored there)
            call self%lns%init(bf                 = self%baseflow,
     &                         ptol               = ptol,
     &                         include_convection = include_convection,
     &                         project_input      = optval(project_input, .false.),
     &                         silent             = .true.)

            if (.not. silent_) call nek_log_information('exp(tau A), A = P L P (Krylov) ready', m, p)
         end associate
         end procedure

         module procedure LNS_exptA_matvec
         call apply_LNS_exptA(self, vec_in, vec_out, .false.)
         end procedure

         module procedure LNS_exptA_rmatvec
         call apply_LNS_exptA(self, vec_in, vec_out, .true.)
         end procedure

         module procedure LNS_exptA_report
      !! Matvec counts, sub-steps and learned settings of kexpm_substep.
         call self%meta_dir%print()
         if (self%meta_adj%n_calls > 0) call self%meta_adj%print()
         end procedure

         module procedure LNS_exptA_free
         call self%work%free()
         call self%baseflow%free()
         call self%lns%baseflow%free()
         self%lns%opts%is_set = .false.
         end procedure

      !------------------------------------------------
      !-----     HELPERS (private to submodule)   -----
      !------------------------------------------------

         subroutine apply_LNS_exptA(self, vec_in, vec_out, trans)
      !! vec_out = exp(tau A) P vec_in   (trans: exp(tau A^+) P vec_in)
         class(LNS_exptA_linop), intent(inout) :: self
         class(abstract_vector_rdp), intent(in) :: vec_in
         class(abstract_vector_rdp), intent(inout) :: vec_out
         logical, intent(in) :: trans
         character(len=*), parameter :: this_procedure = 'apply_LNS_exptA'
         type(nek_dvector) :: vin
         real(kind=dp) :: tol_k
         integer :: info_k, istep_save

         if (.not. self%lns%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)

         select type (vec_in)
         type is (nek_dvector)
            vin = vec_in
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select

      ! Nek's GMRES pressure solver loosens its tolerance to 1e-4 at istep == 0
      ! (e.g. when called from the istep == 0 block of userchk).
         istep_save = istep
         if (istep == 0) istep = 1

      ! Homogeneous Dirichlet mask, then divergence-free projection.
         call opmask(vin%vx, vin%vy, vin%vz)
         call lns_project_div_free(vin%vx, vin%vy, vin%vz, vin%pr, self%lns%opts%ptol)

         tol_k = self%rtol*vin%norm()
         if (trans) then
            call kexpm_substep(vec_out, self%lns, vin, self%tau, tol_k, info_k,
     &                         trans=.true., options=self%kopts,
     &                         meta=self%meta_adj, work=self%work)
         else
            call kexpm_substep(vec_out, self%lns, vin, self%tau, tol_k, info_k,
     &                         trans=.false., options=self%kopts,
     &                         meta=self%meta_dir, work=self%work)
         end if

         istep = istep_save
         call vin%free()
         if (info_k < 0) call nek_stop_error('kexpm_substep did not converge.', this_module, this_procedure)
         end subroutine apply_LNS_exptA

      end submodule lns_exponential