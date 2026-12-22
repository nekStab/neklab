      module neklab_systems
      ! Fortran standard Library
         use stdlib_stats_distribution_normal, only: normal => rvs_normal
         use stdlib_strings, only: padl
         use stdlib_optval, only: optval
         use stdlib_linalg, only: svd, diag
      !---------------------------------------
      !-----     LightKrylov Imports     -----
      !---------------------------------------
      ! Default real kind.
         use LightKrylov, only: dp, qr
      ! Abstract types for real-valued vectors and utilities
         use LightKrylov, only: atol_dp
         use LightKrylov, only: abstract_linop_rdp, abstract_vector_rdp
         use LightKrylov, only: orthonormalize_basis, orthogonalize_against_basis, zero_basis, copy, rand_basis, linear_combination
         use LightKrylov, only: abstract_system_rdp, abstract_jacobian_linop_rdp
         use LightKrylov_Logger
         use LightKrylov_utils, only: assert_shape
         use neklab_logging
      ! Extensions of the abstract vector types to nek data format.
         use neklab_vectors
         use neklab_linops
         use neklab_utils
         use neklab_nek_setup
         use neklab_trajectory
         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"
         private
         character(len=*), parameter, private :: this_module = 'neklab_systems'
      
         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
      
         public :: compute_fdot
         public :: nek_constant_tol
         public :: nek_dynamic_tol

      ! Base flow of the linearised runs of nek_upo_jacobian: replayed from the
      ! trajectory recorded by the last residual evaluation (neklab_trajectory),
      ! BF_SNAPSHOT (every state, default) or BF_FOURIER (truncated series).

         type, public :: nek_system_settings
            real(dp) :: endtime           = 0.0_dp
            real(dp) :: cfl_limit         = 0.0_dp
            real(dp) :: p2v_factor        = 0.0_dp
            real(dp) :: newton_tol_factor = 0.0_dp
            real(dp) :: ptol_min_par      = 0.0_dp
            real(dp) :: vtol_min_par      = 0.0_dp
            logical  :: recompute_dt      = .true.
            logical  :: is_set            = .false.
      ! periodic orbits only
            integer  :: baseflow_mode     = BF_SNAPSHOT
            integer  :: fourier_kmax      = 0          ! harmonics accumulated
            real(dp) :: fourier_tol       = 0.0_dp     ! rel. truncation error
            integer  :: n_land            = 0
            real(dp) :: land_factor       = 0.0_dp
            real(dp) :: bf_mem_budget_mb  = 0.0_dp     ! memory for the stored base flow, per rank
            real(dp) :: bf_disk_max_gb    = 0.0_dp     ! snapshots: scratch files, all ranks
            logical  :: outpost_BF        = .false.    ! output the baseflow to a file
            logical  :: verbose           = .false.    ! print information about the Fourier baseflow construction
            integer  :: bf_stamp          = 0          ! bumped by init: rebuild the storage
            logical  :: bf_ignore_disk_limit = .false.
         end type nek_system_settings
      
      !--------------------------------------------------
      !-----     NEKLAB SYSTEM FOR FIXED-POINTS   -------
      !--------------------------------------------------
      
      ! --> Type: nek_system
         type, extends(abstract_system_rdp), public :: nek_system
            type(nek_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_nek_system
            procedure, pass(self), public :: response => nonlinear_map
            procedure, pass(self), public :: sync_jacobian => sync_nek_jacobian
         end type nek_system
      
      ! --> Type: nek_jacobian
         type, extends(abstract_jacobian_linop_rdp), public :: nek_jacobian
            type(nek_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: matvec => jac_exptA_matvec
            procedure, pass(self), public :: rmatvec => jac_exptA_rmatvec
            procedure, pass(self), public :: compute_rst => jac_exptA_compute_rst
            procedure, pass(self), public :: get_rst => jac_exptA_get_rst
         end type nek_jacobian
      
      ! --> Type-bound procedures for nek_system & nek_jacobian
         interface
            ! nek_system
            module subroutine init_nek_system(self, endtime, cfl_limit, p2v_factor, newton_tol_factor, recompute_dt)
               class(nek_system), intent(inout) :: self
               real(dp), optional, intent(in) :: endtime
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: p2v_factor
               real(dp), optional, intent(in) :: newton_tol_factor
               logical,  optional, intent(in) :: recompute_dt
            end subroutine
            
            module subroutine nonlinear_map(self, vec_in, vec_out, atol)
               class(nek_system), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine nonlinear_map

            module subroutine sync_nek_jacobian(self)
               class(nek_system), intent(inout) :: self
            end subroutine sync_nek_jacobian
      
            ! nek_jacobian
            module subroutine jac_exptA_matvec(self, vec_in, vec_out)
               class(nek_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_exptA_matvec
      
            module subroutine jac_exptA_rmatvec(self, vec_in, vec_out)
               class(nek_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_exptA_rmatvec

            module subroutine jac_exptA_compute_rst(self, vec_out, nrst, transpose)
               class(nek_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
               logical, optional, intent(in) :: transpose
            end subroutine

            module subroutine jac_exptA_get_rst(self, vec_in, istep)
               class(nek_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !--------------------------------------------------------------------
      !-----     NEKLAB SYSTEM FOR FIXED-POINTS with TEMP field     -------
      !--------------------------------------------------------------------
      
      ! --> Type: nek_system
         type, extends(abstract_system_rdp), public :: nek_temp_system
            type(nek_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_nek_temp_system
            procedure, pass(self), public :: response => nonlinear_map_temp
            procedure, pass(self), public :: sync_jacobian => sync_nek_temp_jacobian
         end type nek_temp_system
      
      ! --> Type: nek_jacobian
         type, extends(abstract_jacobian_linop_rdp), public :: nek_temp_jacobian
            type(nek_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: matvec => jac_exptA_temp_matvec
            procedure, pass(self), public :: rmatvec => jac_exptA_temp_rmatvec
            procedure, pass(self), public :: compute_rst => jac_exptA_temp_compute_rst
            procedure, pass(self), public :: get_rst => jac_exptA_temp_get_rst
         end type nek_temp_jacobian
      
      ! --> Type-bound procedures for nek_system & nek_jacobian
         interface
            ! nek_temp_system
            module subroutine init_nek_temp_system(self, endtime, cfl_limit, p2v_factor, newton_tol_factor, recompute_dt)
               class(nek_temp_system), intent(inout) :: self
               real(dp), optional, intent(in) :: endtime
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: p2v_factor
               real(dp), optional, intent(in) :: newton_tol_factor
               logical, optional, intent(in) :: recompute_dt
            end subroutine

            module subroutine nonlinear_map_temp(self, vec_in, vec_out, atol)
               class(nek_temp_system), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine nonlinear_map_temp
            
            module subroutine sync_nek_temp_jacobian(self)
               class(nek_temp_system), intent(inout) :: self
            end subroutine sync_nek_temp_jacobian
            
            ! nek_temp_jacobian
            module subroutine jac_exptA_temp_matvec(self, vec_in, vec_out)
               class(nek_temp_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_exptA_temp_matvec
      
            module subroutine jac_exptA_temp_rmatvec(self, vec_in, vec_out)
               class(nek_temp_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_exptA_temp_rmatvec

            module subroutine jac_exptA_temp_compute_rst(self, vec_out, nrst, transpose)
               class(nek_temp_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
               logical, optional, intent(in) :: transpose
            end subroutine

            module subroutine jac_exptA_temp_get_rst(self, vec_in, istep)
               class(nek_temp_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !-----------------------------------------------------
      !-----     NEKLAB SYSTEM FOR PERIODIC ORBITS   -------
      !-----------------------------------------------------
      
         type, extends(abstract_system_rdp), public :: nek_upo_system
            type(nek_system_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_nek_upo_system
            procedure, pass(self), public :: response => nonlinear_map_upo
            procedure, pass(self), public :: sync_jacobian => sync_nek_upo_jacobian
            procedure, pass(self), public :: outpost_baseflow => outpost_fourier_upo
         end type nek_upo_system

         type, extends(abstract_jacobian_linop_rdp), public :: nek_upo_jacobian
            type(nek_system_settings), private :: opts
            class(nek_trajectory), allocatable :: bf
            !! Base-flow trajectory recorded by the last residual evaluation
            integer, private :: bf_stamp = -1
            !! opts%bf_stamp the storage was built for
            type(nek_ext_dvector), private :: fdot_end
            !! f(X(T)), computed once after the residual evaluation
            type(nek_ext_dvector), private :: xref_phase, fref_phase
            !! Phase condition F_T = < f(x_ref), u - u_ref >: x_ref defines a fixed Poincare section.
            logical, private :: has_phase_ref = .false.
         contains
            private
            procedure, pass(self), public :: matvec => jac_direct_map
            procedure, pass(self), public :: rmatvec => jac_adjoint_map
            procedure, pass(self), public :: compute_rst => jac_compute_rst
            procedure, pass(self), public :: get_rst => jac_get_rst
         end type nek_upo_jacobian
      
      ! --> Type-bound procedures for nek_upo_system & nek_upo_jacobian
         interface
            module subroutine init_nek_upo_system(self, endtime, cfl_limit, p2v_factor, newton_tol_factor, recompute_dt,
     &                                            baseflow_mode, fourier_kmax, fourier_tol, fourier_stride,
     &                                            outpost_BF, verbose, n_land, land_factor,
     &                                            bf_mem_budget_mb, bf_disk_max_gb, bf_ignore_disk_limit)
               class(nek_upo_system), intent(inout) :: self
               real(dp), optional, intent(in) :: endtime
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: p2v_factor
               real(dp), optional, intent(in) :: newton_tol_factor
               logical, optional, intent(in) :: recompute_dt
               integer, optional, intent(in) :: baseflow_mode
               !! BF_SNAPSHOT (default) or BF_FOURIER
               integer, optional, intent(in) :: fourier_kmax
               !! harmonics accumulated during the nonlinear run [32]
               real(dp), optional, intent(in) :: fourier_tol
               !! relative energy of the truncated harmonics (fluctuating part) [1e-8]
               integer, optional, intent(in) :: fourier_stride
               !! ignored: the Fourier storage uses every step (kept for old decks)
               logical, optional, intent(in) :: outpost_BF
               !! output the baseflow to a file
               logical, optional, intent(in) :: verbose
               !! print information about the Fourier baseflow construction
               integer, optional, intent(in) :: n_land
               !! number of landing steps for the orbit
               real(dp), optional, intent(in) :: land_factor
               !! factor for the landing steps (dt_land = land_factor * dt)
               real(dp), optional, intent(in) :: bf_mem_budget_mb
               !! memory for the stored base flow per rank [256 MB]
               real(dp), optional, intent(in) :: bf_disk_max_gb
               !! BF_SNAPSHOT: limit on the scratch files, all ranks [100 GB]
               logical, optional, intent(in) :: bf_ignore_disk_limit
               !! BF_SNAPSHOT: do not stop above bf_disk_max_gb [.false.]
            end subroutine

            module subroutine nonlinear_map_upo(self, vec_in, vec_out, atol)
               class(nek_upo_system), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
               real(dp), intent(in) :: atol
            end subroutine nonlinear_map_upo

            module subroutine jac_direct_map(self, vec_in, vec_out)
               class(nek_upo_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_direct_map
      
            module subroutine jac_adjoint_map(self, vec_in, vec_out)
               class(nek_upo_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine jac_adjoint_map

            module subroutine jac_compute_rst(self, vec_out, nrst, transpose)
               class(nek_upo_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
               logical, optional, intent(in) :: transpose
            end subroutine

            module subroutine jac_get_rst(self, vec_in, istep)
               class(nek_upo_jacobian), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine

            module subroutine sync_nek_upo_jacobian(self)
               class(nek_upo_system), intent(inout) :: self
            end subroutine sync_nek_upo_jacobian

            module subroutine outpost_fourier_upo(self, prefix)
               class(nek_upo_system), intent(inout) :: self
               character(len=3), intent(in) :: prefix
            end subroutine outpost_fourier_upo
         end interface
      
      contains
      
         subroutine compute_fdot(vec)
            class(nek_ext_dvector), intent(inout) :: vec
      ! internal
            type(nek_ext_dvector), allocatable :: vec_in
      ! copy initial condition
            allocate(vec_in); call vec_in%init()
            call nek2vec(vec_in, vx, vy, vz, pr, t)
      ! Integrate the nonlinear equations forward in time.
            time = 0.0_dp
            do istep = 1, 1
               call nek_advance()
            end do
      ! Extract f(X(t0+dt))
            call nek2vec(vec, vx, vy, vz, pr, t)
      ! Approximate derivative at t = t0:
      !
      !    f'(X(t0)) ~ ( f(X(t0+dt)) - f(X(t0)) ) / dt
      !
            call vec%sub(vec_in)
            call vec%scal(1.0_dp/dt)
            vec%T = 0.0_dp ! ensure that the period shift vec_out%T is zero
            call vec_in%free(); deallocate(vec_in)
            return
         end subroutine compute_fdot

         !---------------------------------------------------------------------
         !-----     Definition of two tolerance schedulers for Nek5000    -----
         !---------------------------------------------------------------------
      
         subroutine nek_constant_tol(tol, target_tol, rnorm, iter, info)
            !! Constant tolerance scheduler for the Newton iteration
            real(dp), intent(out) :: tol
            !! Tolerance to be used
            real(dp), intent(in) :: target_tol
            !! Target tolerance
            real(dp), intent(in)  :: rnorm
            !! Norm of the residual of the current iterate
            integer,  intent(in)  :: iter
            !! Newton iteration count
            integer,  intent(out)  :: info
            !! Information flag

            ! internals
            character(len=*), parameter :: this_procedure = 'nek_constant_tol'
            character(len=256) :: msg
            real(dp), parameter :: mintol = 10.0*atol_dp! minimum acceptable solver tolerance

            ! Sanity checks for the target tolerance
            if (target_tol < mintol) then
               ! Ensure target is above mintol
               tol = mintol
               write(msg,'(A,E11.4)') 'Input tolerance below minimum tolerance! Resetting solver tolerance to mintol= ', tol
               call nek_log_warning(msg, this_module, this_procedure)
            else
               ! Ensure target is below maxtol
               tol = target_tol
               write(msg,'(A,E11.4)') 'Nek velocity and pressure tolerances set to tol= ', tol
               call nek_log_information(msg, this_module, this_procedure)
            end if

            ! Update nek status (in case they have changed in between calls)
            param(21) = tol; TOLPDF = param(21); call bcast(TOLPDF,wdsize)
            param(22) = tol; TOLHDF = param(22); call bcast(TOLHDF,wdsize)
            restol(:) = param(22); call bcast(restol, (ldimt1+1)*wdsize)
            atol(:) = param(22); call bcast(atol, (ldimt1+1)*wdsize)
         end subroutine nek_constant_tol
      
         subroutine nek_dynamic_tol(tol, target_tol, rnorm, iter, info)
            !! Dynamic tolerance scheduler for the Newton iteration that sets the tolerance based on the current residual
            real(dp), intent(out) :: tol
            !! Tolerance to be used
            real(dp), intent(in) :: target_tol
            !! Target tolerance
            real(dp), intent(in)  :: rnorm
            !! Norm of the residual of the current iterate
            integer,  intent(in)  :: iter
            !! Newton iteration count
            integer,  intent(out)  :: info
            !! Information flag

            ! internals
            character(len=*), parameter :: this_procedure = 'nek_dynamic_tol'
            real(dp), parameter :: maxtol = 1.0e-04_dp   ! maximum acceptable solver tolerance
            real(dp), parameter :: mintol = 10.0*atol_dp ! minimum acceptable solver tolerance
            real(dp) :: tol_old, target_tol_
            character(len=256) :: msg

            ! Sanity checks for the target tolerance
            if (target_tol < mintol) then
               ! Ensure target is above mintol
               write(msg,'(A,E11.4)') 'Input target tolerance below minimum tolerance! Resetting target to mintol= ', mintol
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            target_tol_ = max(target_tol, mintol)
            if (target_tol > maxtol) then
               ! Ensure target is below maxtol
               write(msg,'(A,E11.4)') 'Input target tolerance above maximum tolerance! Resetting target to maxtol= ', maxtol
               call nek_log_warning(msg, this_module, this_procedure)
            end if
            target_tol_ = min(target_tol_, maxtol)

            ! Compute new tolerance based on residual and target
            tol_old = tol
            tol = max(0.1_dp*rnorm, target_tol_)

            if (tol < 10*target_tol_) then
               ! If tolerance is close to target, make a single larger reduction step
               write(msg,'(A,E11.4)') 'Residual is close to target. Setting tolerance to input target= ', target_tol_
               call nek_log_information(msg, this_module, this_procedure)
               tol = target_tol_
            end if
            if (tol > maxtol) then
               ! If tolerance is too large, cap it at maxtol
               write(msg,'(A,E11.4)') 'Residual is large. Setting tolerance to tol= ', maxtol
               call nek_log_information(msg, this_module, this_procedure)
            end if
            tol = min(tol, maxtol)
      
            if (tol /= tol_old) then
               ! If tolerance is changed, stamp logs and update nek status
               if (tol == target_tol_) then
                  write(msg,'(A,E11.4)') 'Nek solver tolerance set to input target. tol= ', tol
               else
                  write(msg,'(A,E11.4)') 'Nek solver tolerance set to tol= ', tol
               end if
               call nek_log_information(msg, this_module, this_procedure)
               param(21) = tol; TOLPDF = param(21); call bcast(TOLPDF,wdsize)
               param(22) = tol; TOLHDF = param(22); call bcast(TOLHDF,wdsize)
               restol(:) = param(22); call bcast(restol, (ldimt1+1)*wdsize)
               atol(:) = param(22); call bcast(atol, (ldimt1+1)*wdsize)
            else
               ! Do nothing
               write(msg,'(A,E11.4)') 'Nek solver tolerances unchanged at tol= ', tol_old
               call nek_log_information(msg, this_module, this_procedure)
            end if
         end subroutine nek_dynamic_tol
                  
      end module neklab_systems