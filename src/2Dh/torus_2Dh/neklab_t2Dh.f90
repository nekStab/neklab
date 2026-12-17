      module neklab_t2Dh
      !! Owner of the flow-rate control state for the 2Dh torus.
      !!
      !! Everything the flow-rate problem needs that is not a Nek field lives
      !! in the single instance `t2Dh` of the type below: the streamwise
      !! forcing, the pulsation time scales, the cross-section geometry, the
      !! flow-rate targets, the running Fourier accumulator and the steady
      !! resistance inherited by an unsteady run. This mirrors the way
      !! neklab_helix keeps all of the helix state in `pipe`.
      !!
      !! There is no bordered vector: the forcing is NOT part of the Newton
      !! unknown. It is driven by the segregated outer iteration in
      !! neklab_analysis_torus_2Dh, which is why nothing here is exposed to
      !! neklab_vectors and why this module is free to sit above
      !! neklab_nek_setup in the dependency graph.
      !!
      !!--------------------------------------------------------------------
      !! FOURIER CONVENTION  (native)
      !!--------------------------------------------------------------------
      !!
      !!   f(t) = a_0 + 2 sum_k [ a_ck cos(k w t) + a_sk sin(k w t) ]
      !!   Q(t) = q_0 + 2 sum_k [ q_ck cos(k w t) + q_sk sin(k w t) ]
      !!
      !!   forcing amplitude    |a_k| = hypot(a_ck, a_sk)     half the peak excursion
      !!   flow-rate amplitude  mf_k  = 2 hypot(q_ck, q_sk)   THE PEAK EXCURSION
      !!   phase_k = atan2(._s, ._c)      ! same sign, both quantities
      !!   t -> t+s :  phase_k -> phase_k - k w s   ! same direction, both
      !!
      !! (c, s) are the real and minus the imaginary part of the one-sided
      !! complex coefficient, f = a_0 + 2 Re sum_k (a_ck - i a_sk) exp(ikwt), i.e.
      !! exactly the c_k = (1/T) int f exp(-ikwt) dt an FFT returns. ONE
      !! convention for the forcing and the flow rate, and the one that is
      !! reported everywhere. The packing is dpds = (a_0, a_c1, a_s1, a_c2, ...),
      !! stored exactly as it is evaluated.
      !!
      !! Relation to the helix code (for reading old decks by hand):
      !!
      !!   a_0 = d_0 ,  a_ck = d_ck ,  a_sk = -d_sk      (forcing: sine flipped)
      !!   q_0 = m_0 ,  q_ck = m_ck ,  q_sk =  m_sk      (flow rate: identical)
      !!
      !! The sine flip is what makes the forcing and flow-rate phases rotate in
      !! the same direction under a time shift.
      !!
      !! FLOW-RATE TARGETS are given as RATIOS:
      !!
      !!   target(1)   = Q(0)                 the mean, absolute
      !!   target(k+1) = 2*Q(k)/Q(0)          peak excursion over mean
      !!
      !! with Q(k) = hypot(q_ck, q_sk), so the stored target is the peak
      !! excursion target(k+1)*Q(0) -- at Q(0) = 1 exactly the deck number,
      !! and exactly what mflow_summary prints. The flow-rate coefficients
      !! qfour stay one-sided; only the amplitude mf carries the factor 2.
      !! See set_target_ratio / get_mflow_ratio.
      !!
      !! Records (.nwt, .t2Dh) carry convention = t2Dh_fourier_convention and
      !! are refused without it: files from the earlier convention, whose
      !! harmonics were twice the present values, cannot be read.
      !!
      !!--------------------------------------------------------------------
      !! FORCING PROFILE
      !!--------------------------------------------------------------------
      !!
      !!   f_phi = amplitude(t) / R
      !!
      !! which is irrotational, i.e. a genuine mean pressure gradient (a
      !! uniform f_phi is not: curl f = f/R). This matches helix exactly --
      !! helix_legacy_utils divides by curv_radius and then multiplies by
      !! fshape = 1/(1 + delta*rr*sin(alpha)), whose product is 1/R -- so the
      !! same physical forcing is obtained once the coefficients are related as
      !! above. The earlier 2Dh port carried a spurious reference radius R0 in
      !! front; it is gone.
         use stdlib_optval, only: optval
         use stdlib_strings, only: padl, padr
         use LightKrylov, only: dp, atol_dp
         use LightKrylov_Logger
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error
         use neklab_nek_forcing, only: add_neklab_source_term
         use neklab_2Dh_torsion, only: set_torsion_2Dh
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_t2Dh'

         integer, parameter :: lv = lx1*ly1*lz1*lelv

      !--------------------------------------------------------------------
      !-----     COMPILE-TIME SIZES                                   -----
      !--------------------------------------------------------------------
      ! Change and recompile, same convention as lpert / lelv / nfft.
         integer, parameter, public :: kmax_t2Dh = 4
      !! Maximum number of harmonics K.
         integer, parameter, public :: lfc = 2*kmax_t2Dh + 1
      !! Number of real forcing components, one mean + two per harmonic.
         integer, parameter, public :: lmfc = kmax_t2Dh + 1
      !! Number of amplitude unknowns / constraints, one mean + one per harmonic.

         integer, parameter, public :: t2Dh_fourier_convention = 2
      !! Version tag written to and required from every record that stores
      !! Fourier coefficients. 2 = one-sided coefficients (factor 2 in the basis).

         real(dp), parameter, public :: c_inertial = 0.3_dp
      !! Empirical prefactor of the inertial forcing law used to seed the
      !! outer Jacobian,
      !!
      !!    |a_k| = c_inertial * k*omega*|q_k| / delta
      !!
      !! calibrated at Q_mean = 1 over a range of omega and delta, for which
      !! all amplitude curves collapse onto a line of this slope once scaled
      !! by omega/delta. The law relates forcing and flow-rate amplitudes taken
      !! in the SAME convention, so it does not depend on the factor 2 of the
      !! basis. NOTE: the angular-momentum balance R_c d(u_phi)/dt = f_phi with
      !! f_phi = a/R gives a prefactor of ONE, and viscosity can only push the
      !! required forcing UP (impedances add in quadrature), so a measured value
      !! below one is almost certainly a definition offset between the plotted
      !! axes and the symbols above -- r versus D as the length scale, for
      !! instance. The value is therefore treated as a calibration, not as
      !! physics, and the first Broyden update logs the measured-to-seeded ratio
      !! so that a systematic factor shows up in every run instead of in a plot.
      !! See seed_jacobian.

      !--------------------------------------------------------------------
      !-----     THE CONTROL TYPE                                     -----
      !--------------------------------------------------------------------

         type, public :: nek_t2Dh
            private
      ! --- regime. NOTE the polarity: this module has if_unsteady, neklab_helix
      !     has is_steady(). Do not mix them up.
            logical :: if_unsteady = .false.
            integer :: kharm = 0
      !! Number of active harmonics K.
            integer :: nf = 1
      !! Number of active forcing components, 2K+1.
            integer :: nmf = 1
      !! Number of amplitude unknowns / constraints, K+1.
      ! --- time scales
            real(dp) :: womersley = 0.0_dp
            real(dp) :: omega = 0.0_dp
            real(dp) :: period = 0.0_dp
      ! --- forcing, native convention
            real(dp), dimension(lfc) :: dpds = 0.0_dp
      ! --- flow rate: coefficients, amplitudes, phases and targets
            real(dp), dimension(lfc) :: qfour = 0.0_dp
            real(dp), dimension(lmfc) :: mf = 0.0_dp
            real(dp), dimension(lmfc) :: mf_phase = 0.0_dp
            real(dp), dimension(lmfc) :: mf_qerr = 0.0_dp
            real(dp), dimension(lmfc) :: mf_target = 0.0_dp
            logical :: mf_extracted = .false.
            logical :: target_defined = .false.
      ! --- Fourier accumulator. q_acc is the trapezoidal rule on every step,
      !     q_crs the same rule on pairs of steps; their difference is a
      !     Richardson estimate of the quadrature error, which is what floors
      !     the outer tolerance (see close_mflow).
            real(dp), dimension(lfc) :: q_acc = 0.0_dp
            real(dp), dimension(lfc) :: q_crs = 0.0_dp
            real(dp) :: t_acc = 0.0_dp
            real(dp) :: q_lag = 0.0_dp
            real(dp) :: t_lag = 0.0_dp
            real(dp) :: q_lag2 = 0.0_dp
            real(dp) :: t_lag2 = 0.0_dp
            integer :: nacc = 0
            logical :: accumulating = .false.
      ! --- cross-section geometry
            real(dp), dimension(lv) :: bm_area = 0.0_dp
            real(dp) :: area = 0.0_dp
            real(dp) :: curv_radius = 0.0_dp
            real(dp) :: radius = 0.0_dp
            real(dp) :: delta = 0.0_dp
            logical :: area_defined = .false.
      ! --- torsion (helical pipes). SET, never measured, via init_geom's
      !     optional lambda/axial_centre arguments: a 2D cross-section
      !     carries no information about pitch. lambda = 0 (the default)
      !     means "torus"; every torsion routine short-circuits on it, so an
      !     existing torus deck that never passes lambda is untouched.
            real(dp) :: lambda = 0.0_dp
            real(dp) :: axial_centre = 0.0_dp
            logical :: torsion_defined = .false.
      ! --- steady resistance dQ_0/da_0, inherited by an unsteady run
            real(dp) :: gslope = 0.0_dp
            logical :: gslope_defined = .false.
      ! --- sanity
            logical :: is_initialized = .false.
         contains
            private
      ! neklab_t2Dh (this file)
            procedure, pass(self), public :: init_geom
            procedure, pass(self), public :: init_flow
            procedure, pass(self), public :: amplitude
            procedure, pass(self), public :: forcing
            procedure, pass(self), public :: is_unsteady
            procedure, pass(self), public :: is_initialised
      ! t2Dh_gs
            procedure, pass(self), public :: get_dpds
            procedure, pass(self), public :: set_dpds
            procedure, pass(self), public :: get_amp_phase
            procedure, pass(self), public :: add_amplitude_step
            procedure, pass(self), public :: probe_dpds
            procedure, pass(self), public :: ensure_nonzero_mean
            procedure, pass(self), public :: seed_harmonics
            procedure, pass(self), public :: rotate_in_time
            procedure, pass(self), public :: get_target
            procedure, pass(self), public :: set_target
            procedure, pass(self), public :: set_target_ratio
            procedure, pass(self), public :: get_slope
            procedure, pass(self), public :: set_slope
            procedure, pass(self), public :: has_slope
            procedure, pass(self), public :: get_mflow
            procedure, pass(self), public :: get_mflow_ratio
            procedure, pass(self), public :: get_omega
            procedure, pass(self), public :: get_period
            procedure, pass(self), public :: get_womersley
            procedure, pass(self), public :: get_nf
            procedure, pass(self), public :: get_nmf
            procedure, pass(self), public :: get_kharm
            procedure, pass(self), public :: summary
            procedure, pass(self), public :: forcing_summary
            procedure, pass(self), public :: mflow_summary
      ! t2Dh_flowrate
            procedure, pass(self) :: build_area_weights
            procedure, pass(self), public :: get_area
            procedure, pass(self), public :: get_delta
            procedure, pass(self), public :: get_curv_radius
            procedure, pass(self), public :: get_radius
            procedure, pass(self), public :: get_lambda
            procedure, pass(self), public :: get_axial_centre
            procedure, pass(self), public :: is_torsion_zero
            procedure, pass(self), public :: ubar_arr
            procedure, pass(self), public :: ubar
            procedure, pass(self), public :: reset_mflow
            procedure, pass(self), public :: accumulate_mflow
            procedure, pass(self), public :: close_mflow
            procedure, pass(self), public :: measure_mflow
            procedure, pass(self), public :: seed_jacobian
         end type nek_t2Dh

         type(nek_t2Dh), public :: t2Dh
      !! The one instance. Everything talks to this.

         public :: t2Dh_basis
      !! Temporal basis function, exposed for the analysis driver's diagnostics.

      !--------------------------------------------------------------------
      !-----     SUBMODULE INTERFACES                                 -----
      !--------------------------------------------------------------------

      ! --- t2Dh_gs
         interface
            module subroutine get_dpds(self, dpds, amp, phase)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(lfc), intent(out) :: dpds
               real(dp), dimension(lmfc), optional, intent(out) :: amp
               real(dp), dimension(lmfc), optional, intent(out) :: phase
            end subroutine get_dpds

            module subroutine set_dpds(self, dpds)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(:), intent(in) :: dpds
            end subroutine set_dpds

            module subroutine get_amp_phase(self, amp, phase)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(lmfc), intent(out) :: amp
               real(dp), dimension(lmfc), intent(out) :: phase
            end subroutine get_amp_phase

            module subroutine add_amplitude_step(self, da)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(:), intent(in) :: da
            end subroutine add_amplitude_step

            module function probe_dpds(self, i, eps) result(d)
               class(nek_t2Dh), intent(in) :: self
               integer, intent(in) :: i
               real(dp), intent(in) :: eps
               real(dp), dimension(lfc) :: d
            end function probe_dpds

            module subroutine ensure_nonzero_mean(self, probe)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), intent(in) :: probe
            end subroutine ensure_nonzero_mean

            module subroutine seed_harmonics(self, force)
               class(nek_t2Dh), intent(inout) :: self
               logical, optional, intent(in) :: force
            end subroutine seed_harmonics

            module subroutine rotate_in_time(self, shift)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), intent(in) :: shift
            end subroutine rotate_in_time

            module function get_target(self) result(tgt)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(lmfc) :: tgt
            end function get_target

            module subroutine set_target(self, tgt)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(:), intent(in) :: tgt
            end subroutine set_target

            module subroutine set_target_ratio(self, tgt)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(:), intent(in) :: tgt
            end subroutine set_target_ratio

            module function get_slope(self) result(g)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: g
            end function get_slope

            module subroutine set_slope(self, g)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), intent(in) :: g
            end subroutine set_slope

            module function has_slope(self) result(l)
               class(nek_t2Dh), intent(in) :: self
               logical :: l
            end function has_slope

            module subroutine get_mflow(self, mflow, amp, phase, qerr)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(lfc), intent(out) :: mflow
               real(dp), dimension(lmfc), optional, intent(out) :: amp
               real(dp), dimension(lmfc), optional, intent(out) :: phase
               real(dp), dimension(lmfc), optional, intent(out) :: qerr
            end subroutine get_mflow

            module subroutine get_mflow_ratio(self, amp, phase)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(:), intent(out) :: amp
               real(dp), dimension(:), optional, intent(out) :: phase
            end subroutine get_mflow_ratio

            module function get_omega(self) result(w)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: w
            end function get_omega

            module function get_period(self) result(T)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: T
            end function get_period

            module function get_womersley(self) result(Wo)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: Wo
            end function get_womersley

            module function get_nf(self) result(n)
               class(nek_t2Dh), intent(in) :: self
               integer :: n
            end function get_nf

            module function get_nmf(self) result(n)
               class(nek_t2Dh), intent(in) :: self
               integer :: n
            end function get_nmf

            module function get_kharm(self) result(k)
               class(nek_t2Dh), intent(in) :: self
               integer :: k
            end function get_kharm

            module subroutine summary(self)
               class(nek_t2Dh), intent(in) :: self
            end subroutine summary

            module subroutine forcing_summary(self)
               class(nek_t2Dh), intent(in) :: self
            end subroutine forcing_summary

            module subroutine mflow_summary(self)
               class(nek_t2Dh), intent(in) :: self
            end subroutine mflow_summary
         end interface

      ! --- t2Dh_flowrate
         interface
            module subroutine build_area_weights(self, force)
               class(nek_t2Dh), intent(inout) :: self
               logical, optional, intent(in) :: force
            end subroutine build_area_weights

            module function get_area(self) result(a)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: a
            end function get_area

            module function get_delta(self) result(d)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: d
            end function get_delta

            module function get_curv_radius(self) result(r)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: r
            end function get_curv_radius

            module function get_radius(self) result(r)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: r
            end function get_radius

            module function get_lambda(self) result(lam)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: lam
            end function get_lambda

            module function get_axial_centre(self) result(zc)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: zc
            end function get_axial_centre

            module function is_torsion_zero(self) result(l)
               class(nek_t2Dh), intent(in) :: self
               logical :: l
            end function is_torsion_zero

            module function ubar_arr(self, theta) result(Q)
               class(nek_t2Dh), intent(in) :: self
               real(dp), dimension(lv), intent(in) :: theta
               real(dp) :: Q
            end function ubar_arr

            module function ubar(self) result(Q)
               class(nek_t2Dh), intent(in) :: self
               real(dp) :: Q
            end function ubar

            module subroutine reset_mflow(self, Q0)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), intent(in) :: Q0
            end subroutine reset_mflow

            module subroutine accumulate_mflow(self, Q, tval, dtn)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), intent(in) :: Q
               real(dp), intent(in) :: tval
               real(dp), intent(in) :: dtn
            end subroutine accumulate_mflow

            module subroutine close_mflow(self, period)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), optional, intent(in) :: period
            end subroutine close_mflow

            module subroutine measure_mflow(self, theta, mf, phase, qerr)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(lv), intent(in) :: theta
               real(dp), dimension(:), intent(out) :: mf
               real(dp), dimension(:), optional, intent(out) :: phase
               real(dp), dimension(:), optional, intent(out) :: qerr
            end subroutine measure_mflow

            module subroutine seed_jacobian(self, J, mf)
               class(nek_t2Dh), intent(inout) :: self
               real(dp), dimension(:, :), intent(out) :: J
               real(dp), dimension(:), intent(in) :: mf
            end subroutine seed_jacobian
         end interface

      contains

      !====================================================================
      !     CONFIGURATION
      !====================================================================

         subroutine init_geom(self, radius, delta, lambda, axial_centre, force, verbose)
      !! Configures the cross-section geometry: the area weights, the area, the
      !! mean radius R_c, the cross-section radius r, the curvature ratio
      !! delta = r/R_c, and (optionally) helical torsion.
      !!
      !! lambda = tau/kappa (torsion-to-curvature ratio) and axial_centre (the
      !! Nek-x coordinate of the cross-section's centre) are SET here exactly
      !! like radius/delta, not measured: a 2D cross-sectional mesh carries no
      !! information about pitch, or about where its own centre sits relative
      !! to whatever the mesh generator called x = 0. Both default to 0, i.e.
      !! a torus (untilted, centred on x = 0); every torsion code path
      !! short-circuits on lambda == 0, so a deck that never passes lambda is
      !! byte-identical to one that predates this argument.
      !!
      !! axial_centre matters only when lambda /= 0: dtheta generates rotation
      !! about (axial_centre, curv_radius), and if that point is not the true
      !! centre of the wall, dtheta stops being tangent to it. See
      !! neklab_2Dh_torsion%check_wall_centering.
      !!
      !! SEPARATE FROM init_flow because the two answer different questions on
      !! different timescales. The geometry is a property of the MESH: measured
      !! once, identical for every forcing the outer Newton tries, and re-
      !! measured on a restart so it can be checked against the record. The
      !! forcing is a property of the SOLVE: it changes at every outer step. The
      !! old init_flow rebuilt the area weights on every call, so a restart that
      !! only wanted to set a forcing paid for a global reduction over the mesh
      !! -- and, worse, could quietly adopt a geometry different from the one
      !! the caller had already checked.
      !!
      !! Call it once, after the mesh and the boundary conditions are available.
            class(nek_t2Dh), intent(inout) :: self
            real(dp), intent(in) :: radius
            real(dp), intent(in) :: delta
            real(dp), optional, intent(in) :: lambda
      !! Torsion-to-curvature ratio. Default 0 (torus).
            real(dp), optional, intent(in) :: axial_centre
      !! Axial (Nek x-direction) coordinate of the cross-section centre.
      !! Default 0, for a mesh built symmetric about x = 0. Ignored (but still
      !! stored) when lambda = 0.
            logical, optional, intent(in) :: force
      !! Re-measure even if the geometry is already defined. Default .false.
            logical, optional, intent(in) :: verbose
      !! Log the measured and adopted values. Default .true.
      ! internal
            character(len=*), parameter :: this_procedure = 'init_geom'
            character(len=256) :: msg
            real(dp) :: b_pitch, pitch
            real(dp), parameter :: pi_geom = 3.14159265358979323846_dp
            logical :: verbose_
            integer, parameter :: pad = 20

            verbose_ = optval(verbose, .true.)
            if (self%area_defined .and. .not. optval(force, .false.)) then
               call nek_log_debug('Geometry already defined. Ignoring.', this_module, this_procedure)
               return
            end if

      ! ---- override
            if (radius <= atol_dp) then
               call nek_stop_error('radius must be positive.', this_module, this_procedure)
            end if
            self%radius = radius

            if (delta <= atol_dp) then
               call nek_stop_error('delta must be positive.', this_module, this_procedure)
            end if
            self%delta = delta

            ! compute curvature radius from the two inputs.
            self%curv_radius = self%radius/self%delta

      ! ---- torsion. Always marked defined once init_geom has run, so
      !     is_torsion_zero() reduces to a plain check on lambda.
            self%lambda = optval(lambda, 0.0_dp)
            self%axial_centre = optval(axial_centre, 0.0_dp)
            self%torsion_defined = .true.
      ! The 2Dh solver owns its torsion geometry: hand it over (a no-op for the
      ! solver at lambda = 0). Must precede init_2Dh_axisym.
            call set_torsion_2Dh(self%lambda, self%axial_centre, self%curv_radius, self%radius)

      ! ---- helical embedding check. A tube of radius a about a helix is free
      !     of self-intersection. Two independent conditions must both hold:
      !!      (1) local curvature: the pipe wall must not reach the centre of
      !!          curvature, i.e. a < R_c, equivalently delta < 1;
      !!      (2) coil clearance: consecutive coils must not overlap, i.e. the
      !!          pitch (axial rise per turn) must exceed the pipe diameter 2a.
      !!    A torus (lambda = 0) has zero pitch, so (2) is vacuous there and
      !!    only (1) binds -- which is the familiar delta < 1 torus condition.
      !!    check_helix_embedding handles both cases; the lambda = 0 branch is
      !!    kept explicit only to give the plain torus message.
            if (self%lambda /= 0.0_dp) then
               call check_helix_embedding(self%curv_radius, self%radius, self%lambda)
            else if (self%delta >= 1.0_dp) then
               call nek_stop_error('delta >= 1: the pipe wall reaches the '//
     &            'torus axis (curvature radius <= pipe radius).', this_module, this_procedure)
            end if

      ! ---- measure. Sets bm_area, area.
            call self%build_area_weights(force=.true.)

            if (verbose_) then
               call nek_log_message('', this_module, this_procedure)
               call nek_log_message(' Cross-section geometry:', this_module, this_procedure)
               write (msg, '(3X,A,1X,E16.8)') padl('area A:', pad), self%area
               call nek_log_message(msg, this_module, this_procedure)
               write (msg, '(3X,A,1X,E16.8)') padl('mean radius R_c:', pad), self%curv_radius
               call nek_log_message(msg, this_module, this_procedure)
               write (msg, '(3X,A,1X,E16.8)') padl('radius r:', pad), self%radius
               call nek_log_message(msg, this_module, this_procedure)
               write (msg, '(3X,A,1X,E16.8)') padl('curvature delta:', pad), self%delta
               call nek_log_message(msg, this_module, this_procedure)
               if (self%lambda /= 0.0_dp) then
                  write (msg, '(3X,A,1X,E16.8)') padl('lambda:', pad), self%lambda
                  call nek_log_message(msg, this_module, this_procedure)
                  write (msg, '(3X,A,1X,E16.8)') padl('axial centre:', pad), self%axial_centre
                  call nek_log_message(msg, this_module, this_procedure)
                  b_pitch = self%lambda*self%curv_radius/(1.0_dp + self%lambda**2)
                  pitch   = 2.0_dp*pi_geom*b_pitch
                  write (msg, '(3X,A,1X,E16.8)') padl('pitch P:', pad), pitch
                  call nek_log_message(msg, this_module, this_procedure)
                  write (msg, '(3X,A,1X,F12.4)') padl('P / 2a:', pad),
     &               pitch/(2.0_dp*self%radius)
                  call nek_log_message(msg, this_module, this_procedure)
               end if
               call nek_log_message('', this_module, this_procedure)
            end if
         end subroutine init_geom

         subroutine check_helix_embedding(curv_radius, radius, lambda)
      !! Stops the run if the proposed helical pipe self-intersects.
      !!
      !! Geometry. A helix of coil radius c and pitch P = 2*pi*b has
      !!   kappa = c/(b^2+c^2) = 1/R_c ,   lambda = tau/kappa = b/c ,
      !! so, inverting,
      !!   c = R_c/(1+lambda^2) ,   b = lambda*R_c/(1+lambda^2) ,
      !!   pitch  P = 2*pi*b = 2*pi*lambda*R_c/(1+lambda^2) .
      !! The pipe radius is a = radius = delta*R_c.
      !!
      !! Two independent conditions, BOTH required for an embeddable tube:
      !!
      !!   (1) CURVATURE:  a < R_c            (equivalently delta < 1)
      !!       The wall must not reach the centre of curvature. This is the
      !!       torus condition; it binds for stretched helices (large lambda).
      !!
      !!   (2) COIL CLEARANCE:  P > 2*a       (pitch exceeds pipe diameter)
      !!       Consecutive coils, stacked an axial distance P apart, must not
      !!       overlap. This binds for tightly wound helices (small lambda).
      !!
      !! Using the pitch P for (2) is very slightly CONSERVATIVE. The true
      !! shortest distance between neighbouring coils is a 3-D chord that is a
      !! little shorter than the pure axial rise P, because adjacent coils lean
      !! toward one another; the gap is P at leading order and falls below it by
      !! at most ~8% near lambda ~ 0.4, approaching P for tight coils. Erring
      !! on the strict side is the right behaviour for a safety check: it may
      !! reject a sliver of just-embeddable geometries but never accepts a
      !! self-intersecting one. If an exact clearance is ever needed, the
      !! nearest-approach separation is d* = 2*pi/(1+lambda^2) and the true gap
      !! is sqrt(2 c^2 (1-cos d*) + b^2 d*^2); this routine deliberately avoids
      !! that in favour of the transparent pitch test.
            real(dp), intent(in) :: curv_radius, radius, lambda
            character(len=*), parameter :: this_procedure = 'check_helix_embedding'
            character(len=256) :: msg
            real(dp) :: a, Rc, b, pitch
            real(dp), parameter :: pi = 3.14159265358979323846_dp

            Rc = curv_radius
            a  = radius
            b  = lambda*Rc/(1.0_dp + lambda**2)
            pitch = 2.0_dp*pi*b

      ! (1) curvature
            if (a >= Rc) then
               write (msg, '(A,E12.5,A,E12.5)') 'Helix self-intersects (curvature): '//
     &            'pipe radius a = ', a, ' >= radius of curvature R_c = ', Rc
               call nek_log_message(msg, this_module, this_procedure)
               call nek_log_message('   The wall reaches the centre of curvature '//
     &            '(delta >= 1). Decrease delta.', this_module, this_procedure)
               call nek_stop_error('Proposed helical geometry is not embeddable.',
     &            this_module, this_procedure)
            end if

      ! (2) coil clearance
            if (pitch <= 2.0_dp*a) then
               write (msg, '(A,E12.5,A,E12.5)') 'Helix self-intersects (coils): '//
     &            'pitch P = ', pitch, ' <= pipe diameter 2a = ', 2.0_dp*a
               call nek_log_message(msg, this_module, this_procedure)
               call nek_log_message('   Neighbouring coils overlap. Increase lambda '//
     &            '(more pitch), or decrease delta (thinner pipe).',
     &            this_module, this_procedure)
               call nek_stop_error('Proposed helical geometry is not embeddable.',
     &            this_module, this_procedure)
            end if
         end subroutine check_helix_embedding

         subroutine init_flow(self, dpds, womersley, overwrite)
      !! Configures the control from a forcing vector and a Womersley number,
      !! mirroring neklab_helix % init_flow.
      !!
      !! The number of harmonics follows from the length of dpds: nf = 2K+1, so
      !! a steady deck passes one component and a K = 1 deck passes three. A
      !! zero (or absent) Womersley number selects the steady problem, in which
      !! case only the mean is kept.
      !!
      !!    omega = Wo**2 * nu ,   T = 2*pi/omega ,   nu = cpfld(1,1)
      !!
      !! Wo is fixed for the whole run: the driver calls this once and the
      !! period never changes afterwards.
      !!
      !! CONVENTION: dpds is native (see the module header). A helix deck
      !! (d_0, d_c1, d_s1, ...) is passed as (d_0, d_c1, -d_s1, ...).
            class(nek_t2Dh), intent(inout) :: self
            real(dp), dimension(:), intent(in) :: dpds
      !! Forcing components, nf = 2K+1 of them. Length is not fixed and does
      !! not need to match lfc: the array is sized by size(dpds).
            real(dp), optional, intent(in) :: womersley
      !! Womersley number of the fundamental. Zero or absent: steady problem.
            logical, optional, intent(in) :: overwrite
      !! Reconfigure even if already initialised. Default .false.
      ! internal
            character(len=*), parameter :: this_procedure = 'init_flow'
            character(len=256) :: msg
            real(dp) :: Wo, pi
            integer :: n
            logical :: overwrite_
            integer, parameter :: pad = 10

            pi = 4.0_dp*atan(1.0_dp)
            n = size(dpds)
            Wo = optval(womersley, 0.0_dp)
            overwrite_ = optval(overwrite, .false.)

            if (self%is_initialized) then
               call nek_log_message('init_flow called on an already-initialized t2Dh.',
     &            this_module, this_procedure)
               write (msg, '(A,A)') 'Current configuration: ', merge('unsteady','  steady', self%if_unsteady)
               call nek_log_message(msg, this_module, this_procedure)
               write (msg, '(3X,A,1X,2(1X,I7))') padl('K, nf:',pad), self%kharm, self%nf
               call nek_log_message(msg, this_module, this_procedure)
               if (self%if_unsteady) then
                  write (msg, '(3X,A,1X,E16.8)') padl('Wo:',pad), self%womersley
                  call nek_log_message(msg, this_module, this_procedure)
                  write (msg, '(3X,A,1X,E16.8)') padl('omega:',pad), self%omega
                  call nek_log_message(msg, this_module, this_procedure)
                  write (msg, '(3X,A,1X,E16.8)') padl('T:',pad), self%period
                  call nek_log_message(msg, this_module, this_procedure)
               end if
               call self%forcing_summary()
               if (overwrite_) then
                  call nek_log_warning('Overwriting the existing configuration.', this_module, this_procedure)
               else
                  call nek_log_message('Use existing configuration. Use overwrite=.true. to force reconfiguration.',
     &               this_module, this_procedure)
                  return
               end if
            end if

            if (n < 1) then
               call nek_stop_error('init_flow requires at least one forcing component.',
     &            this_module, this_procedure)
            end if
            if (n > lfc) then
               write (msg, '(A,I0,A,I0,A)') 'nf= ', n, ' > lfc= ', lfc, '. Increase kmax_t2Dh and recompile.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (mod(n, 2) == 0) then
               write (msg, '(A,I0,A)') 'nf= ', n, ' is even. nf must be 2K+1.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if

            self%if_unsteady = (abs(Wo) > atol_dp)
            self%womersley = Wo

            if (self%if_unsteady) then
               if (n == 1) then
                  call nek_stop_error('A non-zero Womersley number requires nf > 1 forcing components.',
     &               this_module, this_procedure)
               end if
               self%nf = n
               self%kharm = (n - 1)/2
               self%omega = (Wo**2)*cpfld(1, 1)
               self%period = 2.0_dp*pi/self%omega
               call nek_log_message('Running unsteady (pulsatile) case.', this_module, this_procedure)
            else
               if (n > 1) then
                  call nek_log_warning('Zero Womersley number: harmonic forcing components are ignored.',
     &               this_module, this_procedure)
               end if
               self%nf = 1
               self%kharm = 0
               self%omega = 0.0_dp
               self%period = 0.0_dp
               call nek_log_message('Running steady case.', this_module, this_procedure)
            end if
            self%nmf = self%kharm + 1

            self%dpds = 0.0_dp
            self%dpds(1:self%nf) = dpds(1:self%nf)
            call bcast(self%dpds, lfc*wdsize)

      ! measurement state belongs to a trajectory, not to a configuration
            self%qfour = 0.0_dp
            self%mf = 0.0_dp
            self%mf_phase = 0.0_dp
            self%mf_qerr = 0.0_dp
            self%mf_extracted = .false.
            self%accumulating = .false.

            if (.not. self%area_defined) then
               call nek_stop_error('The cross-section geometry is not configured. Call '//
     &            't2Dh%init_geom before t2Dh%init_flow.', this_module, this_procedure)
            end if

      ! Register the source term with Nek's nonlinear solver.
            call add_neklab_source_term(t2Dh_source_term, 't2Dh_forcing')

            self%is_initialized = .true.
         end subroutine init_flow

      !====================================================================
      !     FORCING
      !====================================================================

         real(dp) function amplitude(self, tval) result(f)
      !! Instantaneous streamwise forcing amplitude in the native convention,
      !! f = a_0 + 2 sum_k (a_ck cos + a_sk sin).
      !! This is the analogue of neklab_helix % forcing_amplitude and it is the
      !! ONLY place the temporal shape of the forcing is defined.
            class(nek_t2Dh), intent(in) :: self
            real(dp), intent(in) :: tval
      ! internal
            integer :: k, i
            real(dp) :: wt
            f = self%dpds(1)
            if (self%if_unsteady) then
               do k = 1, self%kharm
                  i = 2*k
                  wt = k*self%omega*tval
                  f = f + 2.0_dp*(self%dpds(i)*cos(wt) + self%dpds(i + 1)*sin(wt))
               end do
            end if
         end function amplitude

         real(dp) function forcing(self, tval, y) result(f)
      !! Streamwise source term for a single grid point of the 2Dh mesh, where
      !! u_phi is carried by the temperature field. Call from userq as
      !!
      !!    qvol = t2Dh%forcing(time, ym1(ix, iy, iz, gllel(ieg)))
      !!
      !! Note that Nek's makeq evaluates userq at t_n (it shifts 'time' by -dt
      !! internally), which is what the linearisation requires. There is no
      !! perturbation branch: the forcing is not a Newton unknown, so the
      !! linearised equations carry no source and userq must return zero for
      !! jp > 0.
      !!
      !! f_phi = amplitude/R is irrotational; a uniform f_phi is not.
            class(nek_t2Dh), intent(in) :: self
            real(dp), intent(in) :: tval
            real(dp), intent(in) :: y
            f = self%amplitude(tval)/y
         end function forcing

         subroutine t2Dh_source_term(q, ix, iy, iz, e)
      !! Pointwise case source for the nonlinear solver: f_phi = a(t)/R. Registered
      !! by init_flow. Nek's makeuq has already shifted 'time' to t_{n-1}.
            real(dp), intent(inout) :: q
            integer, intent(in) :: ix, iy, iz, e
            q = q + t2Dh%forcing(time, ym1(ix, iy, iz, e))
         end subroutine t2Dh_source_term

      !====================================================================
      !     SMALL PREDICATES AND THE TEMPORAL BASIS
      !====================================================================

         logical function is_unsteady(self) result(l)
            class(nek_t2Dh), intent(in) :: self
            l = self%if_unsteady
         end function is_unsteady

         logical function is_initialised(self) result(l)
            class(nek_t2Dh), intent(in) :: self
            l = self%is_initialized
         end function is_initialised

         real(dp) function t2Dh_basis(i, omega, tval) result(phi)
      !! i-th temporal basis function: 1, cos(wt), sin(wt), cos(2wt), ...
      !! Module-level rather than type-bound so that the accumulator can call
      !! it without a self reference in an inner loop. The factor 2 of the
      !! one-sided convention is NOT part of the basis: projections onto it are
      !! normalised by 1/T, and syntheses (amplitude) carry the 2 explicitly.
            integer, intent(in) :: i
            real(dp), intent(in) :: omega
            real(dp), intent(in) :: tval
      ! internal
            integer :: k
            if (i == 1) then
               phi = 1.0_dp
            else
               k = i/2
               if (mod(i, 2) == 0) then
                  phi = cos(k*omega*tval)
               else
                  phi = sin(k*omega*tval)
               end if
            end if
         end function t2Dh_basis

      end module neklab_t2Dh
