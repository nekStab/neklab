      module neklab_2Dh_analysis
      !! Flowrate constrained solves on the 2Dh (axisymmetric torus) mesh.
      !!
      !! ONE outer Newton, two wrappers. The steady and pulsatile problems are
      !! not analogues of each other: the steady problem is the nmf = 1 instance
      !! of the pulsatile one. Once the unknown is the amplitude vector
      !! a(1:nmf), nmf = K+1, and the constraint is the flowrate amplitude
      !! vector mf(1:nmf), the two share everything -- and a Broyden rank-1
      !! update of a 1x1 matrix IS the secant update the steady driver used to
      !! do by hand. flowrate_newton below is that shared core; it contains no
      !! bf_* call and no regime branch, which is what makes it reusable and is
      !! the precondition for the 3D helix driver to adopt it later.
      !!
      !! The regime-specific setup -- buffer lifetime, jacobian type, phase
      !! gauge, converged-orbit recording, unit conversion -- stays visible in
      !! the two wrappers rather than being buried in if (unsteady) branches.
      !!
      !! The temporal Fourier series of the converged orbit is NOT computed
      !! here any more: call tfft_f2d (t2Dh_tfft_run) after the solve, with the
      !! tolerance you want.
      !!
      !!--------------------------------------------------------------------
      !! THE NORM
      !!--------------------------------------------------------------------
      !!
      !!    ||e|| = max_i |mf_i - target_i| / max(|target_i|, eps_scale*|target_1|)
      !!
      !! Max-norm, because a sum lets component errors cancel -- "converged"
      !! could mean the mean is high by d and the fundamental low by d -- and
      !! because a sum makes the effective per-component requirement depend on
      !! K, so that adding a harmonic silently tightens the tolerance. Scaled by
      !! the target, because the mean and the harmonic amplitudes routinely
      !! differ by an order of magnitude and an unscaled norm would let the mean
      !! dominate. Floored at eps_scale*|target_1|, because a near-zero harmonic
      !! target otherwise divides by nothing; the mean is the natural reference.
      !!
      !! The tolerance argument is therefore RELATIVE and is named rtol_*. The
      !! absolute max-norm is kept alongside it for the quantities that live in
      !! physical units -- the finite-difference noise floor, the quadrature
      !! floor and the Broyden update gate -- and both are logged every step.
      !!
      !!--------------------------------------------------------------------
      !! PORT STATUS (2Dh package, phase 3)
      !!--------------------------------------------------------------------
      !!
      !! Steady and pulsatile paths. The pulsatile orbit is recorded by the
      !! core trajectory held in the Jacobian of nek_system_upo_2Dh and
      !! written as orbit files by t2Dh_orbit (t2Dh_bf_buffer is gone).
         use stdlib_strings, only: padl, padr
         use stdlib_optval, only: optval
         use LightKrylov, only: dp, atol_dp
         use LightKrylov, only: abstract_vector_rdp, abstract_system_rdp
         use LightKrylov, only: newton, newton_dp_opts, gmres_rdp
         use neklab_logging, only: nek_log_message, nek_log_information, nek_log_warning,
     &                             nek_stop_error
         use neklab_vectors, only: nek_dvector
         use neklab_utils, only: nek2vec, vec2nek, outpost_nek
         use neklab_nek_setup, only: setup_nonlinear_solver, set_fldindex
         use neklab_systems, only: nek_constant_tol, nek_dynamic_tol
         use neklab_timing, only: neklab_timer_start, neklab_timer_stop, neklab_timer_tag,
     &                            neklab_reset_timers, t_fp_solve, t_fr_iter,
     &                            t_fd_jac, t_shift_phase, t_save_orbit, t_axisym_nl_step
         use neklab_2Dh_systems, only: nek_system_2Dh_axisym, nek_system_upo_2Dh,
     &                                 nek_jacobian_upo_2Dh
         use neklab_2Dh_stepper, only: nek_advance_2Dh_axisym_nl

         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"

         private
         character(len=*), parameter, private :: this_module = 'neklab_2Dh_analysis'

         integer, parameter, private :: lv = lx1*ly1*lz1*lelv

      ! --- inner Newton
         real(dp), parameter, private :: nek_dyn_maxtol = 1.0e-04_dp
      !! Ceiling of the dynamic tolerance (the maxtol of core nek_dynamic_tol).

      ! --- outer Newton parameters
         real(dp), parameter, private :: eps_scale = 1.0e-02_dp
      !! Floor of the norm scaling, as a fraction of the mean target.
         real(dp), parameter, private :: step_rel = 0.5_dp
      !! Trust region: maximum |da_i| relative to the current amplitude.
         real(dp), parameter, private :: pred_limit = 2.0_dp
      !! Maximum extrapolation factor of the state predictor.
         real(dp), parameter, private :: inexact_frac = 0.05_dp
      !! Inner tolerance as a fraction of the absolute flowrate error.
         real(dp), parameter, private :: maxtol = 1.0e-04_dp
      !! Ceiling on the inexact inner tolerance.
         real(dp), parameter, private :: noise_tol_factor = 10.0_dp
      !! Noise floor as a multiple of the inner tolerance.
         integer, parameter, private :: max_fd_retry = 6
      !! Attempts at enlarging a finite-difference step before giving up.
         real(dp), parameter, private :: sing_tol = 1.0e-12_dp
      !! Scaled-determinant threshold for declaring the outer Jacobian singular.

         public :: solve_fixed_point
         public :: flowrate_newton
         public :: steady_flowrate_newton
         public :: unsteady_flowrate_newton
         public :: shift_mflow_phase_upo
         public :: warmup_2Dh

      contains

      !==========================================================================
      !     SOLVER WRAPPER
      !==========================================================================

         subroutine solve_fixed_point(sys, X, tol, tol_mode, info, maxiter)
      !! Thin wrapper around the baseline Newton-Krylov fixed-point solver.
            class(abstract_system_rdp), intent(inout) :: sys
            class(abstract_vector_rdp), intent(inout) :: X
            real(dp), intent(in) :: tol
            integer, intent(in) :: tol_mode
            integer, intent(out) :: info
            integer, optional, intent(in) :: maxiter
      ! internal
            type(newton_dp_opts) :: opts
            opts = newton_dp_opts(maxiter=optval(maxiter, 40), ifbisect=.false.)
            call neklab_timer_start(t_fp_solve)
            if (tol_mode == 1) then
               call newton(sys, X, gmres_rdp, info, rtol=0.0_dp, atol=tol, options=opts, 
     &                     scheduler=nek_constant_tol)
            else
               call newton(sys, X, gmres_rdp, info, rtol=0.0_dp, atol=min(tol, nek_dyn_maxtol),
     &                     options=opts, scheduler=nek_dynamic_tol)
            end if
            call neklab_timer_stop(t_fp_solve)
         end subroutine solve_fixed_point

      end module neklab_2Dh_analysis