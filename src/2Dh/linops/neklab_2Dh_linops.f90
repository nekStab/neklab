      module neklab_2Dh_linops
      !! Linear operators of the 2Dh package. Declarations only; the code is in
      !! the submodules.
      !!
      !!    exptA_2Dh_axisym_linop_real   real,    alpha = 0       nek_dvector, lpert >= 1
      !!    exptA_2Dh_axisym_linop        complex, any alpha       nek_zvector, lpert = 2
      !!    exptA_2Dh_planar_linop        complex, betaz /= 0      nek_zvector, lpert = 2
      !!                                  -> exponential_propagator_2Dh.f90
      !!    floquet_2Dh_axisym_linop      complex, any alpha       nek_zvector, lpert = 2
      !!                                  -> floquet_operator_2Dh.f90
      !!
      !! Axisymmetric (torus, helix). The real operator is the alpha = 0 problem
      !! in real arithmetic: the Jacobian of the base-flow Newton solves and the
      !! cheap way to the axisymmetric eigenvalues. The complex operator takes any
      !! alpha; at alpha = 0 every slot coupling vanishes and it runs Re and Im
      !! as two independent real problems (wavenumber sweeps through 0, Floquet).
      !! Torsion is picked up from the solver (set_torsion_2Dh).
      !!
      !! Planar. betaz = 0 is a plain 2D problem with w as a linearised scalar:
      !! use the core exptA_temp_linop. The planar operator refuses it.
      !!
      !! Floquet. The monodromy operator of a pulsatile orbit at wavenumber
      !! alpha, replayed with the recorded time steps. The orbit comes either
      !! from the orbit files of an earlier job (attach: the usual split, Newton
      !! with lpert = 1, Floquet with lpert = 2) or from one period recorded
      !! here from the converged state (init(bf)).
      !!
      !! lpert (SIZE) decides: lpert = 2 for the complex operators (setup_nek
      !! forces npert = lpert). The real operator runs with lpert = 1, and also
      !! in an lpert = 2 build, where slot 2 runs as a decoupled copy (twice
      !! the cost; the Jacobians of the steady and pulsatile systems do the
      !! same), so a real and a complex operator can share one build.
      !!
      !! PROPAGATORS: SETTINGS AND USAGE (as the core exptA_linop / exptA_temp_linop)
      !!
      !!    op%tau = ...; op%alpha = ...         ! (planar: op%betaz, op%if_advW)
      !!    call op%init(bf, cfl_limit=..., ptol=..., p2v_factor=..., recompute_dt=...)
      !!
      !! Every argument is optional; each setting is resolved by set_option and
      !! logged with its source, exactly as in the core:
      !!
      !!    bf             base flow (else op%baseflow, set beforehand)
      !!    cfl_limit      CFL target                       [param(26), .par]
      !!    p2v_factor     vtol/ptol                        [param(22)/param(21), .par]
      !!    ptol           pressure tolerance               [param(21), .par]
      !!                   vtol = ptol*p2v_factor; both written to param(21/22)
      !!    recompute_dt   dt from the CFL target and the base flow, in init
      !!                   and in every matvec              [.true.]
      !!    silent         no Nek status summary after init [.false.]
      !!
      !! An option given once is kept by later init calls that omit it (as in
      !! the core). The origin cases ran with cfl_limit = 0.4: pass it (or set
      !! param(26) = 0.4 in the .par) to reproduce their numbers.
      !!
      !! Restarts (propagators): when the vectors carry restart storage
      !! (init(use_rst=.true.)), each matvec runs abs(param(27))-1 extra steps
      !! after tau, stores them in vec_out (compute_rst), and a matvec on that
      !! vector replaces its start-up steps by them (get_rst), as the core
      !! exptA_linop. Without storage nothing changes. The Floquet operator
      !! replays a recorded orbit and has no restarts.
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_linop_rdp, abstract_vector_rdp
         use LightKrylov, only: abstract_linop_cdp, abstract_vector_cdp
         use neklab_vectors, only: nek_dvector, nek_zvector
         use neklab_trajectory, only: nek_trajectory
         implicit none
         private

         real(dp), parameter, public :: wtol_2Dh = 1.0e-12_dp
      !! max|W| below which the spanwise advection of the planar operator is off.

      !-----------------------------------------------------------
      !-----     SETTINGS OF THE PROPAGATORS (STEADY)        -----
      !-----------------------------------------------------------

         type, public :: nek_linop_2Dh_settings
      !! Settings of a 2Dh propagator, set by its init (set_option, logged).
      !! The core nek_linop_settings without the minimal tolerances, which only
      !! the systems use. 0 means "not set yet".
            real(dp) :: cfl_limit    = 0.0_dp
            real(dp) :: ptol         = 0.0_dp
            real(dp) :: vtol         = 0.0_dp
            real(dp) :: p2v_factor   = 0.0_dp
            logical       :: recompute_dt = .true.
            logical       :: is_set       = .false.
         end type nek_linop_2Dh_settings

      !---------------------------------------------------
      !-----     AXISYMMETRIC, REAL (alpha = 0)      -----
      !---------------------------------------------------

         type, extends(abstract_linop_rdp), public :: exptA_2Dh_axisym_linop_real
            real(dp) :: tau = 0.0_dp
            real(dp) :: Ls = 0.0_dp
      !! Not used by the operator (kept for existing case files).
            type(nek_dvector) :: baseflow
            type(nek_linop_2Dh_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_axisym_real
            procedure, pass(self), public :: matvec => exptA_2Dh_axisym_matvec_real
            procedure, pass(self), public :: rmatvec => exptA_2Dh_axisym_rmatvec_real
            procedure, pass(self), public :: compute_rst => exptA_2Dh_axisym_compute_rst_real
            procedure, pass(self), public :: get_rst => exptA_2Dh_axisym_get_rst_real
         end type exptA_2Dh_axisym_linop_real

         interface
      ! exponential_propagator_2Dh.f90
            module subroutine init_exptA_2Dh_axisym_real(self, bf, cfl_limit, ptol, p2v_factor,
     &                                                   recompute_dt, silent)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine exptA_2Dh_axisym_matvec_real(self, vec_in, vec_out)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_axisym_rmatvec_real(self, vec_in, vec_out)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               class(abstract_vector_rdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_axisym_compute_rst_real(self, vec_out, nrst)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
            end subroutine

            module subroutine exptA_2Dh_axisym_get_rst_real(self, vec_in, istep)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !---------------------------------------------------
      !-----     AXISYMMETRIC, COMPLEX (any alpha)   -----
      !---------------------------------------------------

         type, extends(abstract_linop_cdp), public :: exptA_2Dh_axisym_linop
            real(dp) :: tau = 0.0_dp
            real(dp) :: alpha = 0.0_dp
            real(dp) :: Ls = 0.0_dp
      !! Not used by the operator (kept for existing case files).
            type(nek_dvector) :: baseflow
            type(nek_linop_2Dh_settings), private :: opts
            logical, private :: torsion = .false.
      !! Set by init from the solver state.
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_axisym
            procedure, pass(self), public :: matvec => exptA_2Dh_axisym_matvec
            procedure, pass(self), public :: rmatvec => exptA_2Dh_axisym_rmatvec
            procedure, pass(self), public :: compute_rst => exptA_2Dh_axisym_compute_rst
            procedure, pass(self), public :: get_rst => exptA_2Dh_axisym_get_rst
         end type exptA_2Dh_axisym_linop

         interface
            module subroutine init_exptA_2Dh_axisym(self, bf, cfl_limit, ptol, p2v_factor,
     &                                              recompute_dt, silent)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine exptA_2Dh_axisym_matvec(self, vec_in, vec_out)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_axisym_rmatvec(self, vec_in, vec_out)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_axisym_compute_rst(self, vec_out, nrst)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
            end subroutine

            module subroutine exptA_2Dh_axisym_get_rst(self, vec_in, istep)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !---------------------------------------------------
      !-----     PLANAR, COMPLEX (betaz /= 0)        -----
      !---------------------------------------------------

         type, extends(abstract_linop_cdp), public :: exptA_2Dh_planar_linop
            real(dp) :: tau = 0.0_dp
            real(dp) :: betaz = 0.0_dp
            real(dp) :: Lz = 0.0_dp
      !! Not used by the operator (kept for existing case files).
            logical :: if_advW = .false.
      !! Spanwise advection by the base-flow W (opt-in).
            type(nek_dvector) :: baseflow
            type(nek_linop_2Dh_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_planar
            procedure, pass(self), public :: matvec => exptA_2Dh_planar_matvec
            procedure, pass(self), public :: rmatvec => exptA_2Dh_planar_rmatvec
            procedure, pass(self), public :: compute_rst => exptA_2Dh_planar_compute_rst
            procedure, pass(self), public :: get_rst => exptA_2Dh_planar_get_rst
         end type exptA_2Dh_planar_linop

         interface
            module subroutine init_exptA_2Dh_planar(self, bf, cfl_limit, ptol, p2v_factor,
     &                                              recompute_dt, silent)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
               type(nek_dvector), optional, intent(in) :: bf
               real(dp), optional, intent(in) :: cfl_limit
               real(dp), optional, intent(in) :: ptol
               real(dp), optional, intent(in) :: p2v_factor
               logical, optional, intent(in) :: recompute_dt
               logical, optional, intent(in) :: silent
            end subroutine

            module subroutine exptA_2Dh_planar_matvec(self, vec_in, vec_out)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_planar_rmatvec(self, vec_in, vec_out)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine

            module subroutine exptA_2Dh_planar_compute_rst(self, vec_out, nrst)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(inout) :: vec_out
               integer, intent(in) :: nrst
            end subroutine

            module subroutine exptA_2Dh_planar_get_rst(self, vec_in, istep)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               integer, intent(in) :: istep
            end subroutine
         end interface

      !------------------------------------------------------------
      !-----     SETTINGS OF THE PROPAGATORS (Fourier)        -----
      !------------------------------------------------------------

         type, public :: nek_floquet_2Dh_settings
      !! Settings of the Floquet operator, set by its init / attach
      !! (set_option, logged). 0 means "not set yet".
            real(dp) :: tol           = 0.0_dp
      !! Nek tolerances of the recording pass.
            real(dp) :: cfl_limit     = 0.0_dp
      !! CFL target of the recording pass; the replay forces the recorded dt.
            real(dp) :: period        = 0.0_dp
      !! Period of the recorded orbit (set by init).
            integer       :: baseflow_mode = 0
            integer       :: fourier_kmax  = 0
            real(dp) :: fourier_tol   = 0.0_dp
            real(dp) :: mem_budget_mb = 0.0_dp
            logical       :: is_set        = .false.
         end type nek_floquet_2Dh_settings

      !---------------------------------------------------
      !-----     FLOQUET, AXISYMMETRIC (any alpha)   -----
      !---------------------------------------------------

 
         type, extends(abstract_linop_cdp), public :: floquet_2Dh_axisym_linop
            real(dp) :: alpha = 0.0_dp
      !! Wavenumber of the perturbation.
            real(dp) :: tau = 0.0_dp
      !! Period of the recorded orbit (set by init).
            class(nek_trajectory), allocatable :: orbit
      !! The recorded orbit (set by init). Read-only for callers.
            type(nek_floquet_2Dh_settings), private :: opts
         contains
            private
            procedure, pass(self), public :: init => init_floquet_2Dh_axisym
            procedure, pass(self), public :: attach => attach_floquet_2Dh_axisym
            procedure, pass(self), public :: matvec => floquet_2Dh_axisym_matvec
            procedure, pass(self), public :: rmatvec => floquet_2Dh_axisym_rmatvec
         end type floquet_2Dh_axisym_linop
 
         interface
      ! floquet_operator_2Dh.f90
            module subroutine init_floquet_2Dh_axisym(self, bf, tol, cfl_limit, period, baseflow_mode,
     &                                                fourier_kmax, fourier_tol, mem_budget_mb,
     &                                                silent)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               type(nek_dvector), intent(in) :: bf
      !! A point on the orbit (t = 0): the converged orbit of the Newton solve.
               real(dp), optional, intent(in) :: tol
      !! Nek tolerances of the recording pass. Default: param(22).
               real(dp), optional, intent(in) :: cfl_limit
      !! CFL target of the recording pass.
               real(dp), optional, intent(in) :: period
      !! Period of the recorded orbit.
               integer, optional, intent(in) :: baseflow_mode
      !! Storage of the orbit: BF_SNAPSHOT [default] or BF_FOURIER.
               integer, optional, intent(in) :: fourier_kmax
               real(dp), optional, intent(in) :: fourier_tol
      !! BF_FOURIER: harmonics accumulated, relative truncation error.
               real(dp), optional, intent(in) :: mem_budget_mb
      !! Memory per rank for the stored orbit [core default].
               logical, optional, intent(in) :: silent
      !! No Nek status summary after init [.false.].
            end subroutine
 
            module subroutine attach_floquet_2Dh_axisym(self, prefix, base, cfl_limit, silent)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               character(len=1), optional, intent(in) :: prefix
      !! Prefix of the orbit files. Default 'n'.
               character(len=*), optional, intent(in) :: base
      !! File stem. Default '2d'//session.
               real(dp), optional, intent(in) :: cfl_limit
      !! CFL target given to the replay setup [0.4] (the dt is the recorded one).
               logical, optional, intent(in) :: silent
      !! No Nek status summary after attach [.false.].
            end subroutine
 
            module subroutine floquet_2Dh_axisym_matvec(self, vec_in, vec_out)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine
 
            module subroutine floquet_2Dh_axisym_rmatvec(self, vec_in, vec_out)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_in
               class(abstract_vector_cdp), intent(inout) :: vec_out
            end subroutine
         end interface
 
      end module neklab_2Dh_linops