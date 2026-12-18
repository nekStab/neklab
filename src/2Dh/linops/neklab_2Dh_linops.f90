      module neklab_2Dh_linops
      !! Linear operators of the 2Dh package. Declarations only; the code is in
      !! the submodules.
      !!
      !!    exptA_2Dh_axisym_linop_real   real,    alpha = 0       nek_dvector, lpert = 1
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
      !! Torsion is picked up from the solver (set_torsion_2Dh): there is no
      !! separate torsion operator any more; exptA_2Dh_axisym_torsion_linop is
      !! kept as an alias of the complex operator for existing case files.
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
      !! lpert (SIZE) decides: lpert = 1 for the real operator, lpert = 2 for the
      !! complex ones (setup_nek forces npert = lpert). A real alpha = 0 run and
      !! a complex run need separate builds; the complex operator at alpha = 0
      !! is the way to stay in one build.
      !!
      !! Usage (components first, then init):
      !!
      !!    op%tau = ...; op%alpha = ...; op%baseflow = bf
      !!    call op%init()
      !!
      !!    floq%alpha = ...
      !!    call floq%attach()               ! orbit files n<base>NNN.fld, or
      !!    call floq%init(bf)               ! records one period from bf
      !!
      !! Restarts: none. Vectors are used without restart storage (init()).
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_linop_rdp, abstract_vector_rdp
         use LightKrylov, only: abstract_linop_cdp, abstract_vector_cdp
         use neklab_vectors, only: nek_dvector, nek_zvector
         use neklab_trajectory, only: nek_trajectory
         implicit none
         private

         real(dp), parameter, public :: cfl_limit_2Dh = 0.4_dp
      !! Target CFL of the 2Dh propagators (as in the origin code).
         real(dp), parameter, public :: wtol_2Dh = 1.0e-12_dp
      !! max|W| below which the spanwise advection of the planar operator is off.

      !---------------------------------------------------
      !-----     AXISYMMETRIC, REAL (alpha = 0)      -----
      !---------------------------------------------------

         type, extends(abstract_linop_rdp), public :: exptA_2Dh_axisym_linop_real
            real(dp) :: tau = 0.0_dp
            real(dp) :: Ls = 0.0_dp
      !! Not used by the operator (kept for existing case files).
            type(nek_dvector) :: baseflow
            logical, private :: is_set = .false.
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_axisym_real
            procedure, pass(self), public :: matvec => exptA_2Dh_axisym_matvec_real
            procedure, pass(self), public :: rmatvec => exptA_2Dh_axisym_rmatvec_real
         end type exptA_2Dh_axisym_linop_real

         interface
      ! exponential_propagator_2Dh.f90
            module subroutine init_exptA_2Dh_axisym_real(self)
               class(exptA_2Dh_axisym_linop_real), intent(inout) :: self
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
            logical, private :: is_set = .false.
            logical, private :: torsion = .false.
      !! Set by init from the solver state.
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_axisym
            procedure, pass(self), public :: matvec => exptA_2Dh_axisym_matvec
            procedure, pass(self), public :: rmatvec => exptA_2Dh_axisym_rmatvec
         end type exptA_2Dh_axisym_linop

         interface
            module subroutine init_exptA_2Dh_axisym(self)
               class(exptA_2Dh_axisym_linop), intent(inout) :: self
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
            logical, private :: is_set = .false.
         contains
            private
            procedure, pass(self), public :: init => init_exptA_2Dh_planar
            procedure, pass(self), public :: matvec => exptA_2Dh_planar_matvec
            procedure, pass(self), public :: rmatvec => exptA_2Dh_planar_rmatvec
         end type exptA_2Dh_planar_linop

         interface
            module subroutine init_exptA_2Dh_planar(self)
               class(exptA_2Dh_planar_linop), intent(inout) :: self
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
         end interface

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
            logical, private :: is_set = .false.
         contains
            private
            procedure, pass(self), public :: init => init_floquet_2Dh_axisym
            procedure, pass(self), public :: attach => attach_floquet_2Dh_axisym
            procedure, pass(self), public :: matvec => floquet_2Dh_axisym_matvec
            procedure, pass(self), public :: rmatvec => floquet_2Dh_axisym_rmatvec
         end type floquet_2Dh_axisym_linop

         interface
      ! floquet_operator_2Dh.f90
            module subroutine init_floquet_2Dh_axisym(self, bf, tol)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               type(nek_dvector), intent(in) :: bf
      !! A point on the orbit (t = 0): the converged orbit of the Newton solve.
               real(dp), optional, intent(in) :: tol
      !! Nek tolerances of the recording pass. Default: param(22).
            end subroutine

            module subroutine attach_floquet_2Dh_axisym(self, prefix, base)
               class(floquet_2Dh_axisym_linop), intent(inout) :: self
               character(len=1), optional, intent(in) :: prefix
      !! Prefix of the orbit files. Default 'n'.
               character(len=*), optional, intent(in) :: base
      !! File stem. Default '2d'//session.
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
