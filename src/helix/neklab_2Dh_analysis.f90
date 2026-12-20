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
         use neklab_t2Dh, only: t2Dh, lfc, lmfc
         use neklab_2Dh_systems, only: nek_system_2Dh_axisym, nek_system_upo_2Dh,
     &                                 nek_jacobian_upo_2Dh
         use t2Dh_newton_io, only: t2Dh_nwt_record, nwt_open, nwt_close
         use t2Dh_orbit, only: t2Dh_orbit_write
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
      !     INNER SOLVER WRAPPER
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

      !==========================================================================
      !     THE SHARED OUTER NEWTON
      !==========================================================================

         subroutine flowrate_newton(sys, bf, tol, rtol_mf, tol_mode, maxiter,
     &                              maxiter_inner, if_inexact, jac0, prefix, info)
      !! Segregated outer Newton on the forcing amplitudes, holding the flow
      !! rate at its target. The state is converged by an inner Newton-Krylov
      !! solve at every outer step; the forcing is never part of the inner
      !! unknown.
      !!
      !! t2Dh must be configured (init_geom, then init_flow) and its targets set
      !! before this is called, and any harmonic that is exactly zero must have
      !! been seeded -- a zero harmonic has no phase, and the frozen-phase
      !! directions this iteration steps along would then be arbitrary.
            class(abstract_system_rdp), intent(inout) :: sys
      !! Inner system. Its jacobian must already be assigned by the caller.
            type(nek_dvector), intent(inout) :: bf
      !! In: initial guess. Out: converged state at the target flow rate.
            real(dp), intent(in) :: tol
      !! Absolute tolerance of the inner Newton-Krylov solver.
            real(dp), intent(in) :: rtol_mf
      !! RELATIVE tolerance on the flowrate error, in the scaled max-norm.
            integer, optional, intent(in) :: tol_mode
      !! Constant (1, default) or dynamic (2) inner tolerance scheduling.
            integer, optional, intent(in) :: maxiter
      !! Maximum number of outer steps. Default 10.
            integer, optional, intent(in) :: maxiter_inner
      !! Maximum number of inner Newton iterations. Default 40.
            logical, optional, intent(in) :: if_inexact
      !! Loosen the inner tolerance while far from the target. Default .true.
            character(len=*), optional, intent(in) :: jac0
      !! Initial Jacobian: 'seed' (analytic diagonal, no extra solves) or 'fd'
      !! (one inner solve per amplitude). Default 'fd'.
            character(len=3), optional, intent(in) :: prefix
      !! Outpost prefix for the intermediate states. Default 'nwq'.
            integer, optional, intent(out) :: info
      ! internal
            character(len=*), parameter :: this_procedure = 'flowrate_newton'
            character(len=256) :: msg
            character(len=10) :: step_id
            character(len=8) :: jac0_
            character(len=3) :: prefix_
            type(nek_dvector), allocatable :: Xold, dX
            real(dp), dimension(lmfc) :: tgt, mf, mf_old, mf_err, dmf, qerr, scal, amp, phase
            real(dp), dimension(:, :), allocatable :: Jac, Jnew
            real(dp), dimension(:), allocatable :: da, da_old, Jda, resid
            integer :: nmf, tol_mode_, maxiter_, maxiter_inner_, inwt, i, j, info_, ierr
            logical :: inexact_, have_pred, first_update, ok, converged_
            real(dp) :: enorm, eabs, noise, tol_inner, tol_prev
            real(dp) :: dscale, fac, dmax, nda, nda_old, ratio, denom
            integer, parameter :: pad = 20
      ! recording
            type(t2Dh_nwt_record) :: nwt

      ! ---- work vectors
            allocate (Xold, dX)
            call Xold%init(); call dX%init()

      ! ---- optional arguments
            tol_mode_ = optval(tol_mode, 1)
            maxiter_inner_ = optval(maxiter_inner, 40)
            inexact_ = optval(if_inexact, .true.)
            maxiter_ = optval(maxiter, merge(40, 10, inexact_))
            jac0_ = optval(jac0, 'fd')
            prefix_ = optval(prefix, 'nwq')
            if (present(info)) info = 0

      ! ---- sizes, targets and the norm scaling
            if (.not. t2Dh%is_initialised()) then
               call nek_stop_error('t2Dh is not configured. Call t2Dh%init_geom and '//
     &            't2Dh%init_flow first.', this_module, this_procedure)
            end if
            nmf = t2Dh%get_nmf()
            tgt = t2Dh%get_target()
            if (abs(tgt(1)) <= atol_dp) then
               call nek_stop_error('The mean flowrate target is zero: it sets the reference scale '//
     &            'of the norm and cannot vanish.', this_module, this_procedure)
            end if
            scal = 1.0_dp
            do i = 1, nmf
               scal(i) = max(abs(tgt(i)), eps_scale*abs(tgt(1)))
            end do
            allocate (Jac(nmf, nmf), Jnew(nmf, nmf))
            allocate (da(nmf), da_old(nmf), Jda(nmf), resid(nmf))
            Jac = 0.0_dp; Jnew = 0.0_dp
            da = 0.0_dp; da_old = 0.0_dp

      ! ---- stamp logs
            call nek_log_message('', this_module, this_procedure)
            call nek_log_message(' Flowrate Newton configuration:', this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)
            write (msg, '(3X,A,1X,I16)') padl('unknowns nmf:', pad), nmf
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,E16.8)') padl('inner tol:', pad), tol
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,E16.8)') padl('rel. mflow tol:', pad), rtol_mf
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,A)') padl('tol. scheduling:', pad), padl(merge('constant', ' dynamic', tol_mode_ == 1), 16)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,A)') padl('inexact outer:', pad), padl(merge('yes', ' no', inexact_), 16)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,A)') padl('initial jacobian:', pad), padl(trim(jac0_), 16)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,*(1X,F16.10))') padl('Q target:', pad), (tgt(i), i=1, nmf)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,*(1X,F16.10))') padl('norm scale:', pad), (scal(i), i=1, nmf)
            call nek_log_message(msg, this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)

      ! ---- capture the settings for the restart record. Writes nothing: the
      !      record is emitted in one shot by nwt_close at the end.
            call nwt_open(prefix_, tol, rtol_mf, tol_mode_, maxiter_,
     &                    maxiter_inner_, inexact_, jac0_, scal(1:nmf))

      !
      ! ---- Baseline solve at the incoming forcing
      !
            call nek_log_message('Baseline solve ...', this_module, this_procedure)
            call neklab_timer_tag(phase='baseline', outer=0)
            tol_inner = tol
            tol_prev = tol
            call solve_fixed_point(sys, bf, tol_inner, tol_mode_, info_, maxiter=maxiter_inner_)
            call t2Dh%measure_mflow(bf%theta(:, :, :, :, 1), mf, qerr=qerr)
            call errors()
            noise = max(maxval(qerr(1:nmf)), noise_tol_factor*tol)
            write (msg, '(A,1X,E16.8)') padr('flowrate noise floor:', pad + 4), noise
            call nek_log_message(msg, this_module, this_procedure)
            if (t2Dh%is_unsteady()) then
               if (maxval(qerr(1:nmf)) > rtol_mf*minval(scal(1:nmf))) then
                  call nek_log_warning('The requested tolerance is below the measured quadrature '//
     &               'error of the flowrate accumulator. Lower the CFL target to tighten it.',
     &               this_module, this_procedure)
               end if
            end if
            call t2Dh%mflow_summary()
            call log_state(0)

      !
      ! ---- Initial Jacobian
      !
      ! Nothing to build if the incoming forcing already hits the target: the
      ! loop below will exit on its first test, and an FD Jacobian would cost
      ! nmf inner solves for nothing.
            if (enorm < rtol_mf) then
               call nek_log_message('Initial forcing already meets the flowrate target.',
     &            this_module, this_procedure)
            else if (trim(jac0_) == 'seed') then
               call t2Dh%seed_jacobian(Jac, mf)
            else
               call fd_jacobian()
            end if

            call Xold%zero(); call Xold%add(bf)
            have_pred = .false.
            first_update = .true.

      !
      ! ---- Outer iteration
      !
            call nek_log_message('Begin flowrate Newton iteration', this_module, this_procedure)
            newton_loop: do inwt = 1, maxiter_ + 1
               if (enorm < rtol_mf) then
                  if (tol_inner > tol) then
      ! the last state solve was inexact: confirm at the target tolerance
                     call nek_log_message('Polishing state at target tol ...', this_module, this_procedure)
                     tol_inner = tol
                     call solve_fixed_point(sys, bf, tol_inner, tol_mode_, info_, maxiter=maxiter_inner_)
                     call t2Dh%measure_mflow(bf%theta(:, :, :, :, 1), mf, qerr=qerr)
                     call errors()
                  end if
                  if (enorm < rtol_mf) then
                     write (msg, '(A,I0,A)') 'Flowrate Newton converged after ', inwt - 1, ' step(s).'
                     call nek_log_message(msg, this_module, this_procedure)
                     exit newton_loop
                  end if
               end if
               if (inwt > maxiter_) exit newton_loop
               write (step_id, '("Step ",I3,": ")') inwt
               call neklab_timer_tag(phase='newton', outer=inwt)
               call neklab_timer_start(t_fr_iter)

      ! ---- Newton step, Jac da = -mf_err
               call lusolve(nmf, Jac, -mf_err(1:nmf), da, dscale, ierr)
               if (ierr /= 0 .or. abs(dscale) <= sing_tol) then
                  write (msg, '(A,A,E16.8)') step_id, 'outer Jacobian is numerically singular: '//
     &               'scaled det= ', dscale
                  if (trim(jac0_) == 'seed') then
                     call nek_log_warning(step_id//'Rebuilding the Jacobian by finite differences.',
     &                  this_module, this_procedure)
                     call fd_jacobian()
                     call lusolve(nmf, Jac, -mf_err(1:nmf), da, dscale, ierr)
                  end if
                  if (ierr /= 0 .or. abs(dscale) <= sing_tol) then
                     call nek_stop_error(msg, this_module, this_procedure)
                  end if
               end if

      ! ---- trust region. Scale the WHOLE step rather than clipping component
      !      by component, which would rotate the Newton direction.
               call t2Dh%get_amp_phase(amp, phase)
               fac = 1.0_dp
               do i = 1, nmf
                  dmax = step_rel*max(abs(amp(i)), eps_scale*abs(amp(1)))
                  if (abs(da(i)) > dmax) fac = min(fac, dmax/abs(da(i)))
               end do
               if (fac < 1.0_dp) then
                  write (msg, '(A,A,E16.8)') step_id, 'step limited by factor ', fac
                  call nek_log_message(msg, this_module, this_procedure)
                  da = fac*da
               end if

      ! ---- state predictor: extrapolate along the solution branch. dX is the
      !      state increment produced by the previous forcing step; scaling it
      !      by the ratio of successive parameter steps, signed by their
      !      alignment, gives a first-order guess of the new solution and
      !      typically saves one or two inner Newton iterations.
               call dX%zero(); call dX%add(bf); call dX%sub(Xold)
               call Xold%zero(); call Xold%add(bf)
               if (have_pred) then
                  nda = norm2(da)
                  nda_old = norm2(da_old)
                  if (nda_old > atol_dp) then
                     ratio = nda/nda_old
                     if (dot_product(da, da_old) < 0.0_dp) ratio = -ratio
                     ratio = max(-1.0_dp, min(pred_limit, ratio))
                     call dX%scal(ratio)
                     call bf%add(dX)
                  end if
               end if

      ! ---- apply the step to the forcing amplitudes
               call t2Dh%add_amplitude_step(da)
               write (msg, '(A,A,*(1X,F16.10))') step_id, padl('da:', 10), (da(i), i=1, nmf)
               call nek_log_message(msg, this_module, this_procedure)
               call t2Dh%forcing_summary()

      ! ---- inexact inner tolerance: no point resolving the state far below
      !      the accuracy needed to see the current flowrate error.
               tol_inner = tol
               if (inexact_ .and. enorm > 10.0_dp*rtol_mf) then
                  tol_inner = min(maxtol, max(tol, inexact_frac*eabs))
               end if
               write (msg, '(A,A,1X,E16.8)') step_id, padr('inner tol:', pad), tol_inner
               call nek_log_information(msg, this_module, this_procedure)

      ! ---- converge the state at the new forcing
               mf_old = mf
               call solve_fixed_point(sys, bf, tol_inner, tol_mode_, info_, maxiter=maxiter_inner_)
               call t2Dh%measure_mflow(bf%theta(:, :, :, :, 1), mf, qerr=qerr)
               call errors()
               dmf = mf - mf_old
               noise = max(maxval(qerr(1:nmf)), noise_tol_factor*tol_inner)

      ! ---- Broyden ("good") rank-1 update of the outer Jacobian. Same three
      !      safeguards the scalar secant used: refuse a response buried in the
      !      noise, refuse across a tolerance change, and refuse anything that
      !      would break the physically required positive diagonal (each flow
      !      rate is monotone increasing in its own forcing amplitude).
               Jda = matmul(Jac, da)
               if (first_update) then
                  call seed_diagnostic()
                  first_update = .false.
               end if
               if (abs(tol_inner - tol_prev) > 0.1_dp*tol_prev) then
                  call nek_log_warning(step_id//'Tolerance changed. Jacobian kept.',
     &               this_module, this_procedure)
               else if (maxval(abs(dmf(1:nmf))) <= noise) then
                  call nek_log_warning(step_id//'Response below the noise floor. Jacobian kept.',
     &               this_module, this_procedure)
               else
                  denom = dot_product(da, da)
                  if (denom > atol_dp) then
                     resid = dmf(1:nmf) - Jda
                     do i = 1, nmf
                        do j = 1, nmf
                           Jnew(i, j) = Jac(i, j) + resid(i)*da(j)/denom
                        end do
                     end do
                     ok = .true.
                     do i = 1, nmf
                        if (Jnew(i, i) <= 0.0_dp) ok = .false.
                     end do
                     if (ok) then
                        Jac = Jnew
                     else
                        call nek_log_warning(step_id//'Broyden update breaks the diagonal sign. '//
     &                     'Jacobian kept.', this_module, this_procedure)
                     end if
                  end if
               end if

               tol_prev = tol_inner
               da_old = da
               have_pred = .true.
               call log_state(inwt)
               call outpost_nek(bf, prefix_)
      ! Close the iteration and snapshot the timers. The soft reset is what
      ! turns the finalize summary into a per-outer-iteration table; it must
      ! come AFTER t_fr_iter is stopped, because reset_all refuses to reset a
      ! running timer and logs a line every time it meets one.
               call neklab_timer_stop(t_fr_iter)
               call neklab_reset_timers()
            end do newton_loop

      !
      ! ---- Output
      !
            call nek_log_message('Exiting flowrate Newton iteration.', this_module, this_procedure)
            converged_ = (enorm <= rtol_mf)
            if (.not. converged_) then
               write (msg, '(A,I0,A)') 'Flow rate not converged after ', maxiter_, ' steps.'
               if (present(info)) then
                  info = -1
                  call nek_log_warning(msg, this_module, this_procedure)
               else
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
            end if
            call nek_log_message('OUTPUT:', this_module, this_procedure)
            write (msg, '(3X,A,*(1X,F16.10))') padr('target:', pad), (tgt(i), i=1, nmf)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,E16.8,A,E16.8,A)') padr('error:', pad), enorm, '  (abs ', eabs, ')'
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A)') padr('outer jacobian:', pad)
            call nek_log_message(msg, this_module, this_procedure)
            do i = 1, nmf
               write (msg, '(6X,*(1X,E16.8))') (Jac(i, j), j=1, nmf)
               call nek_log_message(msg, this_module, this_procedure)
            end do

      ! ---- the restart record. Written before set_slope, so the file carries
      !      the same (1,1) entry the next run will be seeded from.
            call fill_record()
            call nwt_close(nwt, converged_)

            call t2Dh%forcing_summary()
            call t2Dh%mflow_summary()
      ! the (1,1) entry is the steady resistance an unsteady run will inherit
            if (Jac(1, 1) > 0.0_dp) call t2Dh%set_slope(Jac(1, 1))

            call Xold%free(); call dX%free()
            deallocate (Xold, dX)

         contains

            subroutine errors()
      !! Refreshes the scaled and absolute flowrate errors from mf.
               integer :: ii
               mf_err = 0.0_dp
               do ii = 1, nmf
                  mf_err(ii) = mf(ii) - tgt(ii)
               end do
               enorm = maxval(abs(mf_err(1:nmf))/scal(1:nmf))
               eabs = maxval(abs(mf_err(1:nmf)))
            end subroutine errors

            subroutine log_state(istp)
               integer, intent(in) :: istp
               character(len=512) :: lmsg
               real(dp), dimension(lfc) :: d
               integer :: ii
               call t2Dh%get_dpds(d)
               write (lmsg, '(A,I3,A,*(1X,E16.8))') ' it= ', istp, ' | dpds           =', (d(ii), ii=1, t2Dh%get_nf())
               call nek_log_message(lmsg, this_module, this_procedure)
               write (lmsg, '(A,I3,A,*(1X,E16.8))') ' it= ', istp, ' | mflow          =', (mf(ii), ii=1, nmf)
               call nek_log_message(lmsg, this_module, this_procedure)
               write (lmsg, '(A,I3,A,2(1X,E16.8))') ' it= ', istp, ' | err (rel, abs) =', enorm, eabs
               call nek_log_message(lmsg, this_module, this_procedure)
            end subroutine log_state

            subroutine fill_record()
      !! Snapshots the outer iteration into the restart record. Called once,
      !! after the loop, so it picks up the polished state if the loop exited
      !! through the polishing branch. from_t2Dh pulls the sizes, geometry,
      !! Reynolds number, time scales, forcing and targets straight off t2Dh;
      !! the lines below are the only things this driver knows that it does not.
               call nwt%from_t2Dh()
               nwt%mflow(1:nmf) = mf(1:nmf)
               nwt%mf_err(1:nmf) = mf_err(1:nmf)
               nwt%qerr(1:nmf) = qerr(1:nmf)
               nwt%enorm = enorm
               nwt%eabs = eabs
               nwt%noise = noise
               nwt%jac(1:nmf, 1:nmf) = Jac(1:nmf, 1:nmf)
            end subroutine fill_record

            subroutine seed_diagnostic()
      !! Compares the measured directional response with the one the initial
      !! Jacobian predicted. This is the self-check on c_inertial: if the
      !! analytic seed is systematically off by a constant factor -- the open
      !! question about whether 0.3 is physics or a definition offset -- it
      !! shows up here, in every run, on the first outer step.
               character(len=512) :: lmsg
               real(dp) :: rn, rd
               integer :: ii
               rn = norm2(dmf(1:nmf))
               rd = norm2(Jda)
               if (rd > atol_dp) then
                  write (lmsg, '(A,F12.5)') 'Jacobian check: |measured|/|predicted| = ', rn/rd
                  call nek_log_message(lmsg, this_module, this_procedure)
               end if
               do ii = 1, nmf
                  if (abs(Jda(ii)) > atol_dp) then
                     write (lmsg, '(A,I0,A,F12.5,A,2(1X,E16.8))') '   component ', ii, ': ratio= ',
     &                  dmf(ii)/Jda(ii), ', (measured, predicted)=', dmf(ii), Jda(ii)
                     call nek_log_message(lmsg, this_module, this_procedure)
                  end if
               end do
            end subroutine seed_diagnostic

            subroutine fd_jacobian()
      !! Full finite-difference Jacobian, one inner solve per amplitude.
      !!
      !!    Jac(j,i) = d(mf_j)/d(a_i)
      !!
      !! ROW = constraint, COLUMN = unknown, because the step solves
      !! Jac da = -mf_err. (mflow_newton in neklab_analysis fills the
      !! transpose and then applies inv(jac) directly. The response is close to
      !! diagonal, so it still converges -- linearly rather than quadratically.
      !! Worth fixing there too.)
      !!
      !! Each column restarts from the same reference state, so the measured
      !! difference is a property of the forcing and not of where the previous
      !! inner solve happened to stop. On exit the forcing and the state are
      !! restored; the measurement cached in t2Dh is NOT, but nothing reads it
      !! before the next inner solve refreshes it.
               character(len=256) :: lmsg
               character(len=18) :: coef_id
               type(nek_dvector), allocatable :: refv
               real(dp), dimension(lfc) :: d0, dtry
               real(dp), dimension(lmfc) :: mfp, eps
               integer :: ii, jj, icnt, linfo
               logical :: too_small

               call nek_log_message('Building the outer Jacobian by finite differences ...',
     &            this_module, this_procedure)
      ! Tag the rows: nmf full inner solves that are NOT Newton steps and would
      ! otherwise be attributed to whichever outer iteration they sit next to.
               call neklab_timer_tag(phase='fdjac')
               call neklab_timer_start(t_fd_jac)
               allocate (refv); call refv%init()
               call refv%zero(); call refv%add(bf)
               call t2Dh%get_dpds(d0)
      ! The mean responds most strongly, so it gets the smallest probe; the
      ! harmonics start an order up.
               eps = 0.0_dp
               eps(1) = min(1.0e-05_dp, 100.0_dp*tol)
               if (nmf > 1) eps(2:nmf) = 10.0_dp*eps(1)

               do ii = 1, nmf
                  write (coef_id, '("Amplitude ",I2,": ")') ii
                  icnt = 0
                  fd_retry: do
      ! Probe in the direction of the root, so the secant is taken on the side
      ! we are heading for.
                     eps(ii) = -sign(eps(ii), mf_err(ii))
                     dtry = t2Dh%probe_dpds(ii, eps(ii))
                     call t2Dh%set_dpds(dtry)
                     write (lmsg, '(A,A,E16.8)') coef_id, 'probe = ', eps(ii)
                     call nek_log_information(lmsg, this_module, this_procedure)
                     call bf%zero(); call bf%add(refv)
                     call solve_fixed_point(sys, bf, tol, tol_mode_, linfo, maxiter=maxiter_inner_)
                     call t2Dh%measure_mflow(bf%theta(:, :, :, :, 1), mfp)
                     dmf = mfp - mf
                     icnt = icnt + 1
      ! A response buried in the quadrature/solver noise carries no gradient
      ! information. Detect that from the MEASUREMENT rather than from whether
      ! the inner Newton happened to iterate: it is the quantity that actually
      ! matters and it does not depend on the inner solver's exit convention.
                     too_small = maxval(abs(dmf(1:nmf))) <= noise
                     if (.not. too_small) exit fd_retry
                     if (icnt >= max_fd_retry) then
                        write (lmsg, '(A,I0,A,I0,A)') 'Amplitude ', ii, ': no measurable response '//
     &                     'after ', icnt, ' attempts. The forcing may be decoupled from it.'
                        call nek_stop_error(lmsg, this_module, this_procedure)
                     end if
                     eps(ii) = 10.0_dp*eps(ii)
                     write (lmsg, '(A,A,E16.8)') coef_id, 'response below the noise floor. '//
     &                  'Enlarged probe = ', abs(eps(ii))
                     call nek_log_message(lmsg, this_module, this_procedure)
                  end do fd_retry
                  write (lmsg, '(A,A,*(1X,E16.8))') coef_id, ' dmflow =', (dmf(jj), jj=1, nmf)
                  call nek_log_message(lmsg, this_module, this_procedure)
                  do jj = 1, nmf
                     Jac(jj, ii) = dmf(jj)/eps(ii)
                  end do
               end do

      ! restore the reference forcing and state
               call t2Dh%set_dpds(d0)
               call bf%zero(); call bf%add(refv)
               call nek_log_message('Outer jacobian  d(mflow_row)/d(a_col):', this_module, this_procedure)
               do ii = 1, nmf
                  write (lmsg, '(6X,*(1X,E16.8))') (Jac(ii, jj), jj=1, nmf)
                  call nek_log_message(lmsg, this_module, this_procedure)
               end do
               call refv%free(); deallocate (refv)
               call neklab_timer_stop(t_fd_jac)
               call neklab_timer_tag(phase='newton')
            end subroutine fd_jacobian

         end subroutine flowrate_newton

      !==========================================================================
      !     WRAPPER: STEADY
      !==========================================================================

         subroutine steady_flowrate_newton(sys, bf, dpds, Q_target, tol, rtol_Q,
     &                                     tol_mode, maxiter, if_inexact, dQdf_guess)
      !! Steady fixed point at a prescribed bulk velocity.
      !!
      !! This is the nmf = 1 instance of flowrate_newton: one unknown (the mean
      !! forcing) and one constraint (the mean flow rate). Nothing regime
      !! specific happens here beyond configuring t2Dh.
      !!
      !! The cross-section geometry is NOT configured here: call t2Dh%init_geom
      !! once from the deck, before this. init_flow below fails loudly if that
      !! was skipped.
            class(abstract_system_rdp), intent(inout) :: sys
      !! Steady 2Dh system (nek_system_2Dh_axisym).
            type(nek_dvector), intent(inout) :: bf
      !! In: initial guess. Out: fixed point at the prescribed flow rate.
            real(dp), intent(inout) :: dpds
      !! In: initial forcing. Out: converged forcing.
            real(dp), intent(in) :: Q_target
      !! Target bulk velocity, Q = (1/A) int_A u_phi dA.
            real(dp), intent(in) :: tol
      !! Absolute tolerance of the inner Newton-Krylov solver.
            real(dp), intent(in) :: rtol_Q
      !! Relative tolerance on the flowrate error, |Q - Q_target|/|Q_target|.
            integer, optional, intent(in) :: tol_mode
            integer, optional, intent(in) :: maxiter
            logical, optional, intent(in) :: if_inexact
            real(dp), optional, intent(in) :: dQdf_guess
      !! Initial slope dQ/d(dpds). Default: the Stokes estimate Q/dpds, taken
      !! from the baseline solve.
      ! internal
            character(len=*), parameter :: this_procedure = 'steady_flowrate_newton'
            character(len=256) :: msg
            real(dp), dimension(lfc) :: d
            real(dp), dimension(1) :: d0, tgt

            select type (sys)
               class is (nek_system_2Dh_axisym)
                  ! correct type, proceed
               class default
                  call nek_stop_error("The intent [INOUT] argument 'sys' must be a steady 2Dh "//
     &               "system ('nek_system_2Dh_axisym')",
     &               this_module, this_procedure)
            end select

            d0(1) = dpds
            tgt(1) = Q_target
            call t2Dh%init_flow(d0)
            call t2Dh%set_target(tgt)
      ! Q(0) = 0 for a steady flow, so a zero forcing yields no slope: probe.
            call t2Dh%ensure_nonzero_mean(1.0e-03_dp)
            if (present(dQdf_guess)) then
               call t2Dh%set_slope(dQdf_guess)
               write (msg, '(A,E16.8)') 'Using the supplied slope dQ/da= ', dQdf_guess
               call nek_log_message(msg, this_module, this_procedure)
            end if

            call flowrate_newton(sys, bf, tol, rtol_Q, tol_mode=tol_mode, maxiter=maxiter,
     &                           if_inexact=if_inexact, jac0='seed', prefix='nwq')

            call t2Dh%get_dpds(d)
            dpds = d(1)
            call set_fldindex('BFQ', 1)
            call outpost_nek(bf, 'BFQ')
         end subroutine steady_flowrate_newton

      !==========================================================================
      !     WRAPPER: UNSTEADY (PULSATILE)
      !==========================================================================
      !

         subroutine unsteady_flowrate_newton(sys, bf, Wo, kharm, dpds, mflow_target,
     &                                       tol, rtol_mf, tol_mode, maxiter, maxiter_inner,
     &                                       buffer_base, if_save_orbit, if_gauge, if_inexact,
     &                                       jac0, nfft_out)
      !! Pulsatile periodic orbit at a prescribed flowrate spectrum.
      !!
      !! CONVENTIONS AT THIS INTERFACE
      !!
      !!   Everything is in the native one-sided convention of neklab_t2Dh
      !!   (f = a_0 + 2 sum_k [a_ck cos + a_sk sin], Q likewise).
      !!
      !!   dpds          native forcing (a_0, a_c1, a_s1, ...) on the way in and
      !!                 the converged forcing on the way out.
      !!
      !!   mflow_target  RATIOS:  index 1 is Q(0), the mean, absolute;
      !!                 index k+1 is Q(k)/Q(0), Q(k) the one-sided amplitude
      !!                 (half the peak excursion) -- the number mflow_summary
      !!                 prints. At Q(0) = 1 it is Q(k) itself.
      !!
      !! A helix deck quotes Q(k) directly and can be copied as is. A deck
      !! written for convention 1 (2*Q(k)/Q(0), peak over mean) must be halved.
      !!
      !! As with the steady wrapper, t2Dh%init_geom must have been called first.
      !!
      !! OUTPUT ON DISK. With if_save_orbit (default) the converged, gauged
      !! orbit is integrated once more, so the trajectory held by the Jacobian
      !! (sys%jacobian%orbit) is the returned orbit. That trajectory is written
      !! as orbit files (t2Dh_orbit) under prefix 'n': n<base>NNN.fld chunks,
      !! n<base>.dt (time-step history) and n<base>.t2Dh (sidecar), the
      !! origin's format. The Floquet operator (attach) and tfft_f2d read them,
      !! in this job or a later one. Its Fourier series is a separate step:
      !!
      !!   call tfft_f2d(tol)      ! writes f2r<...>001.fld / f2i<...>001.fld
            class(abstract_system_rdp), intent(inout) :: sys
      !! Pulsatile 2Dh system (nek_system_upo_2Dh).
            type(nek_dvector), intent(inout) :: bf
      !! In: initial guess for the orbit. Out: converged orbit.
            real(dp), intent(in) :: Wo
      !! Womersley number of the fundamental. Fixed for the whole run.
            integer, intent(in) :: kharm
      !! Number of active harmonics K. nf = 2K+1, nmf = K+1.
            real(dp), dimension(:), intent(inout) :: dpds
      !! In: initial forcing, nf values, native. Out: converged (and gauged) forcing.
            real(dp), dimension(:), intent(in) :: mflow_target
      !! Flowrate targets, nmf values. Index 1 is the mean Q(0), absolute.
      !! Index k+1 is the amplitude RATIO Q(k)/Q(0) of harmonic k.
            real(dp), intent(in) :: tol
            real(dp), intent(in) :: rtol_mf
      !! RELATIVE tolerance in the scaled max-norm. NOTE: this argument changed
      !! meaning from the absolute sum-norm tolerance of the previous driver.
            integer, optional, intent(in) :: tol_mode
            integer, optional, intent(in) :: maxiter
            integer, optional, intent(in) :: maxiter_inner
            character(len=*), optional, intent(in) :: buffer_base
      !! Filename stem of the orbit files. Default '2d'//session (case
      !! torus2Dh -> n2dtorus2Dh001.fld), which is also what the Floquet
      !! operator (attach) and tfft_f2d assume when no base is given.
            logical, optional, intent(in) :: if_save_orbit
      !! Record the converged (gauged) orbit once more, so the stored
      !! trajectory is the returned orbit and not the last Newton iterate.
      !! Default .true.
            logical, optional, intent(in) :: if_gauge
      !! Put the fundamental flowrate harmonic on a pure cosine before
      !! returning. Default .true.
            logical, optional, intent(in) :: if_inexact
      !! Loosen the inner tolerance while far from the target. Default .true.
            character(len=*), optional, intent(in) :: jac0
      !! 'fd' (default) or 'seed'.
            integer, optional, intent(in) :: nfft_out
      !! DEPRECATED and ignored: the orbit is no longer transformed here. Call
      !! tfft_f2d after this routine instead.
      ! internal
            character(len=*), parameter :: this_procedure = 'unsteady_flowrate_newton'
            character(len=256) :: msg
            type(nek_dvector), allocatable :: res
            real(dp), dimension(lmfc) :: amp, phase
            real(dp), dimension(lfc) :: d
            logical :: save_orbit_, gauge_
            integer :: nmf, nf, i, k

            save_orbit_ = optval(if_save_orbit, .true.)
            gauge_ = optval(if_gauge, .true.)
            if (present(nfft_out)) then
               call nek_log_warning('nfft_out is deprecated and ignored: the orbit is no longer '//
     &            'transformed by the Newton driver. Call tfft_f2d(tol) afterwards.',
     &            this_module, this_procedure)
            end if

      ! ---- sizes and checks
            select type (sys)
               type is (nek_system_upo_2Dh)
                  ! correct type, proceed
               class default
                  call nek_stop_error("The intent [INOUT] argument 'sys' must be of type "//
     &               "'nek_system_upo_2Dh'", this_module, this_procedure)
            end select

            nf = 2*kharm + 1
            nmf = kharm + 1
            if (kharm < 1) then
               call nek_stop_error('unsteady_flowrate_newton requires K >= 1. Use '//
     &            'steady_flowrate_newton for the steady problem.', this_module, this_procedure)
            end if
            if (nf > lfc) then
               write (msg, '(A,I0,A,I0,A)') 'nf= ', nf, ' > lfc= ', lfc, '. Increase kmax_t2Dh.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (size(dpds) < nf) then
               write (msg, '(A,I0,A,I0)') 'dpds has ', size(dpds), ' entries but nf= ', nf
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (size(mflow_target) < nmf) then
               write (msg, '(A,I0,A,I0)') 'mflow_target has ', size(mflow_target), ' entries but nmf= ', nmf
               call nek_stop_error(msg, this_module, this_procedure)
            end if

      ! ---- configure
            call t2Dh%init_flow(dpds(1:nf), womersley=Wo)
            call t2Dh%set_target_ratio(mflow_target)

      ! ---- a cold start from a steady solve arrives with every harmonic at
      !      zero, which has no phase to freeze. Seed it.
            call t2Dh%get_amp_phase(amp, phase)
            do k = 2, nmf
               if (amp(k) <= atol_dp) then
                  call nek_log_message('Zero harmonic detected: seeding from the inertial law.',
     &               this_module, this_procedure)
                  call t2Dh%seed_harmonics()
                  exit
               end if
            end do
            call t2Dh%summary()
            if (kharm >= 2) then
               call nek_log_warning('K >= 2: the amplitude spectrum is controlled but the relative '//
     &            'phases between harmonics are not. There are 2K+1 forcing components and one '//
     &            'gauge freedom, hence 2K genuine unknowns against only K+1 amplitude '//
     &            'constraints; the K-1 relative phases are frozen at whatever came in.',
     &            this_module, this_procedure)
            end if

      ! ---- the trajectory is built by the system at its first evaluation
      !      (snapshot storage, minimum upo_2Dh_nsteps_min steps per period).

            call flowrate_newton(sys, bf, tol, rtol_mf, tol_mode=tol_mode, maxiter=maxiter,
     &                           maxiter_inner=maxiter_inner, if_inexact=if_inexact,
     &                           jac0=optval(jac0, 'fd'), prefix='nwf')

      ! ---- gauge the time origin
            if (gauge_) call shift_mflow_phase_upo(bf, tol)

      ! ---- one recorded nonlinear pass over the converged (gauged) orbit. It
      !      leaves the n2d chunk files and n<base>.dt on disk for exactly the
      !      orbit returned; tfft_f2d transforms them on request.
            if (save_orbit_) then
               call nek_log_message('Recording the converged orbit ...', this_module, this_procedure)
               call neklab_timer_tag(phase='save_orbit')
               call neklab_timer_start(t_save_orbit)
               allocate (res); call res%init()
               call sys%response(bf, res, tol)
               call neklab_timer_stop(t_save_orbit)
               write (msg, '(3X,A,1X,E16.8)') 'converged |F(X)| :', res%norm()
               call nek_log_message(msg, this_module, this_procedure)
               call res%free(); deallocate (res)
               call orbit_summary(sys)
            end if

      ! ---- hand the converged forcing back and write the orbit files with
      !      their sidecar. Taken after the gauge, which rotates the forcing.
            call t2Dh%get_dpds(d)
            dpds(1:nf) = d(1:nf)
            select type (jac => sys%jacobian)
            type is (nek_jacobian_upo_2Dh)
               call t2Dh_orbit_write(jac%orbit, 'n', buffer_base, dpds, nf, t2Dh%get_omega())
            end select

            call set_fldindex('BFP', 1)
            call outpost_nek(bf, 'BFP')

            call nek_log_message('OUTPUT:', this_module, this_procedure)
            call t2Dh%forcing_summary()
            call t2Dh%mflow_summary()
      ! Report in the input convention too, so what comes out is directly
      ! comparable with what the deck asked for.
            call t2Dh%get_mflow_ratio(amp)
            write (msg, '(3X,A,*(1X,F16.10))') 'Q(0), Q(k)/Q(0)  :', (amp(i), i=1, nmf)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,*(1X,F16.10))') 'requested        :', (mflow_target(i), i=1, nmf)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,*(1X,F16.10))') 'dpds             :', (dpds(i), i=1, nf)
            call nek_log_message(msg, this_module, this_procedure)
            write (msg, '(3X,A,1X,I0)')        'steps/period     :', orbit_nsteps(sys)
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine unsteady_flowrate_newton

         integer function orbit_nsteps(sys) result(n)
      !! Steps per period of the orbit recorded by the pulsatile system (0 if none).
            class(abstract_system_rdp), intent(in) :: sys
            n = 0
            select type (jac => sys%jacobian)
            type is (nek_jacobian_upo_2Dh)
               if (allocated(jac%orbit)) n = jac%orbit%nsteps()
            end select
         end function orbit_nsteps

         subroutine orbit_summary(sys)
      !! Log the recorded orbit (steps, period, time-step range).
            class(abstract_system_rdp), intent(inout) :: sys
            select type (jac => sys%jacobian)
            type is (nek_jacobian_upo_2Dh)
               if (allocated(jac%orbit)) call jac%orbit%summary()
            end select
         end subroutine orbit_summary


         !====================================================================
         !     WARMUP: Advance a state by nperiods nonlinear periods
         !====================================================================

         subroutine warmup_2Dh(sys, x, nperiods, atol, if_write_residual,
     &                                  if_write_mflow, if_outpost_fld, prefix)
            implicit none
      !! Advance x by nperiods nonlinear periods.
      !!
      !!   sys       -- the system under consideration.
      !!   x         -- on entry: initial guess. On exit: state after nperiods
      !!                periods of the nonlinear flow.
      !!   nperiods  -- number of periods to integrate (>= 1).
      !!   atol      -- tolerance forwarded to sys%response.
      !!   if_write_residual  -- Print residual norm at each period. Default .true.
      !!   if_write_mflow     -- Print the flow rate at each period, native
      !!                         one-sided amplitudes. Default .true.
      !!   if_outpost_fld     -- write the state to disk after each period. Default .false.
      !!   prefix             -- prefix for the output files. Default 'wst'.
            class(abstract_system_rdp), intent(inout) :: sys
            type(nek_dvector),          intent(inout) :: x
            integer,                    intent(in)    :: nperiods
            real(dp),                   intent(in)    :: atol
            logical,          optional, intent(in)    :: if_write_residual
            logical,          optional, intent(in)    :: if_write_mflow
            logical,          optional, intent(in)    :: if_outpost_fld
            character(len=3), optional, intent(in)    :: prefix
      ! internal
            character(len=*), parameter :: this_procedure = 'warmup_2Dh'
            character(len=256) :: msg
            type(nek_dvector), allocatable :: res
            character(len=3)  :: pfx_warm
            real(dp) :: rnrm, T
            real(dp), dimension(lmfc) :: mf
            integer  :: k
            logical  :: do_out, do_mflow, do_res, is_unsteady

            do_res   = optval(if_write_residual, .true.)
            do_mflow = optval(if_write_mflow, .true.)
            do_out   = optval(if_outpost_fld, .false.)
            pfx_warm = optval(prefix, 'wst')

      ! --- pre-conditions
            select type (sys)
               class is (nek_system_2Dh_axisym)
                  is_unsteady = .false.
               type is (nek_system_upo_2Dh)
                  is_unsteady = .true.
               class default
                  call nek_stop_error("The intent [INOUT] argument 'sys' must be of type "//
     &             "'nek_system_2Dh_axisym' or 'nek_system_upo_2Dh'",
     &              this_module, this_procedure)
            end select

            if (nperiods < 1) then
               call nek_stop_error('nperiods must be >= 1.', this_module, this_procedure)
            end if
            if (.not. t2Dh%is_initialised()) then
               call nek_stop_error('t2Dh is not initialised. Call t2Dh%init_flow before '//
     &            'the warm start.', this_module, this_procedure)
            end if
            if (is_unsteady) then
               T = t2Dh%get_period()
            else
               T = param(10)
            end if
            if (T <= 0.0_dp) then
               call nek_stop_error('Integration time must be > 0.0.', this_module, this_procedure)
            end if

      ! --- header
            call nek_log_message('', this_module, this_procedure)
            call nek_log_message('################## WARMUP ####################',
     &                           this_module, this_procedure)
            write (msg, '(3X,A,I0,A,E16.8)') 'nperiods= ', nperiods, ', T= ', T
            call nek_log_message(msg, this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)

            if (do_out) call set_fldindex(pfx_warm, 1)

            allocate (res); call res%init()
            do k = 1, nperiods

               call sys%response(x, res, atol)

               call x%add(res)

               if (do_mflow) then
      ! the unsteady response measures over the period; the steady one does not
                  if (.not. is_unsteady) call t2Dh%measure_mflow(x%theta(:, :, :, :, 1), mf)
                  call t2Dh%mflow_summary()
               end if

               if (do_res) then
                  rnrm = res%norm()
                  write (msg, '(3X,A,E16.8,A,I0,A,I0,A,E16.8)') 'time ', k*T, ' period ', k, '/',
     &               nperiods, ' : res = ', rnrm
               else
                  write (msg, '(3X,A,E16.8,A,I0,A,I0)') 'time ', k*T, ' period ', k, '/', nperiods
               end if
               call nek_log_message(msg, this_module, this_procedure)

               if (do_out) call outpost_nek(x, pfx_warm)

            end do

      ! --- footer
            call nek_log_message('', this_module, this_procedure)
            rnrm = res%norm()
            write (msg, '(A,I0,A,E16.8)') ' warmup ', nperiods, ' period(s), final res = ', rnrm
            call nek_log_message(msg, this_module, this_procedure)
            call nek_log_message('##################################################',
     &                           this_module, this_procedure)
            call nek_log_message('', this_module, this_procedure)
            call res%free(); deallocate (res)

         end subroutine warmup_2Dh

      !====================================================================
      !     PHASE GAUGE
      !====================================================================

         subroutine shift_mflow_phase_upo(bf, tol, cfl_limit)
      !! Uses the time-origin freedom to put the FUNDAMENTAL flowrate harmonic
      !! on a pure cosine, phase_1 = 0.
      !!
      !! Advancing the state by s and re-referencing the forcing gives the same
      !! physical orbit seen from a shifted origin. In the native convention
      !! BOTH phases rotate the same way,
      !!
      !!    t -> t + s :  phase_k -> phase_k - k*omega*s ,
      !!
      !! so one rotation applied to the forcing array is all that is needed;
      !! s = phase_1/omega zeroes the fundamental's flowrate phase. (In the
      !! helix convention the two rotate in opposite directions, which is a
      !! convention artefact and the reason this used to need a paragraph of
      !! sign bookkeeping.)
      !!
      !! ONE shift buys ONE phase. For K >= 2 the higher harmonics are rotated
      !! consistently but their phases are NOT zeroed, and that is the honest
      !! outcome: their relative phases are physical, not gauge.
      !! (shift_mflow_phase in neklab_analysis loops over harmonics
      !! applying phase(i)/omega cumulatively, from phases sampled once before
      !! the loop. That is exact for nmf = 2 and does not do what its name says
      !! for nmf >= 3.)
            type(nek_dvector), intent(inout) :: bf
            real(dp), intent(in) :: tol
            real(dp), optional, intent(in) :: cfl_limit
      ! internal
            character(len=*), parameter :: this_procedure = 'shift_mflow_phase_upo'
            character(len=256) :: msg
            real(dp), dimension(lfc) :: mflow
            real(dp), dimension(lmfc) :: amp, phase
            real(dp) :: omega, period, shift, tend
            integer :: k, kc
            real(dp), parameter :: tol_shift = 1.0e-08_dp

            call neklab_timer_tag(phase='gauge')
            call neklab_timer_start(t_shift_phase)
            omega = t2Dh%get_omega()
            period = t2Dh%get_period()
            kc = t2Dh%get_kharm()
            if (kc < 1) then
               call nek_log_warning('No harmonics: nothing to gauge.', this_module, this_procedure)
               call neklab_timer_stop(t_shift_phase)
               return
            end if

            call t2Dh%get_mflow(mflow, amp, phase)
            write (msg, '(A,*(1X,F16.10))') 'mflow phase (before) =', (phase(k), k=1, kc + 1)
            call nek_log_message(msg, this_module, this_procedure)

            shift = phase(2)/omega
            if (abs(shift) < tol_shift) then
               call nek_log_message('Fundamental is already in phase. Nothing to do.',
     &            this_module, this_procedure)
               call neklab_timer_stop(t_shift_phase)
               return
            end if
      ! Time only runs forward, so a negative shift is taken modulo the period.
            tend = shift
            if (tend < 0.0_dp) tend = period + tend
            write (msg, '(A,E16.8,A,E16.8)') 'Shifting the orbit by s= ', shift, ', integrating for ', tend
            call nek_log_message(msg, this_module, this_procedure)

      ! ---- advance the state by tend at the CURRENT forcing. No recording:
      !      this is a re-gauge, not a residual evaluation.
            call vec2nek(vx, vy, vz, pr, t, bf)
            call setup_nonlinear_solver(variable_dt = .true.,
     &                                  endtime     = tend,
     &                                  solve_temperature = .true.,
     &                                  cfl_limit   = optval(cfl_limit, 0.4_dp),
     &                                  vtol        = tol*0.1,
     &                                  ptol        = tol*0.1)
            time = 0.0_dp
            istep = 0
            do while (lastep == 0)
               istep = istep + 1
               call neklab_timer_start(t_axisym_nl_step)
               call nek_advance_2Dh_axisym_nl()   ! the stepper of the residual (torsion included)
               call neklab_timer_stop(t_axisym_nl_step)
            end do
            call nek2vec(bf, vx, vy, vz, pr, t)

      ! ---- re-reference the forcing to the same origin
            call t2Dh%rotate_in_time(shift)
            call nek_log_message('Updated forcing:', this_module, this_procedure)
            call t2Dh%forcing_summary()
            if (kc >= 2) then
               call nek_log_warning('Only the fundamental has been gauged. Higher harmonics keep '//
     &            'their relative phases, which are physical.', this_module, this_procedure)
            end if
            call neklab_timer_stop(t_shift_phase)
         end subroutine shift_mflow_phase_upo

      !====================================================================
      !     PRIVATE HELPERS
      !====================================================================

         subroutine lusolve(n, A, b, x, dscale, ierr)
      !! Dense solve by Gaussian elimination with partial pivoting, plus the
      !! determinant scaled by the product of the row magnitudes.
      !!
      !! Local rather than stdlib's inv/det: n is at most kmax_t2Dh+1, the LU is
      !! free once the elimination has run, and an exact-zero determinant test
      !! is useless in floating point -- what matters is the determinant
      !! relative to the size of the rows, which is what dscale is.
            integer, intent(in) :: n
            real(dp), dimension(:, :), intent(in) :: A
            real(dp), dimension(:), intent(in) :: b
            real(dp), dimension(:), intent(out) :: x
            real(dp), intent(out) :: dscale
            integer, intent(out) :: ierr
      ! internal
            real(dp), dimension(n, n) :: M
            real(dp), dimension(n) :: y, rowmax
            real(dp) :: piv, fct, det, scl
            integer :: i, j, k, ip

            ierr = 0
            dscale = 0.0_dp
            x = 0.0_dp
            M = A(1:n, 1:n)
            y = b(1:n)
            do i = 1, n
               rowmax(i) = max(maxval(abs(M(i, :))), atol_dp)
            end do
            det = 1.0_dp
            do k = 1, n - 1
               ip = k
               piv = abs(M(k, k))
               do i = k + 1, n
                  if (abs(M(i, k)) > piv) then
                     piv = abs(M(i, k))
                     ip = i
                  end if
               end do
               if (piv <= 0.0_dp) then
                  ierr = 1
                  return
               end if
               if (ip /= k) then
                  do j = 1, n
                     fct = M(k, j); M(k, j) = M(ip, j); M(ip, j) = fct
                  end do
                  fct = y(k); y(k) = y(ip); y(ip) = fct
                  fct = rowmax(k); rowmax(k) = rowmax(ip); rowmax(ip) = fct
                  det = -det
               end if
               do i = k + 1, n
                  fct = M(i, k)/M(k, k)
                  M(i, k) = 0.0_dp
                  do j = k + 1, n
                     M(i, j) = M(i, j) - fct*M(k, j)
                  end do
                  y(i) = y(i) - fct*y(k)
               end do
            end do
            if (abs(M(n, n)) <= 0.0_dp) then
               ierr = 1
               return
            end if
      ! determinant, scaled by the product of the row magnitudes
            scl = 1.0_dp
            do i = 1, n
               det = det*M(i, i)
               scl = scl*rowmax(i)
            end do
            dscale = det/scl
      ! back substitution
            do i = n, 1, -1
               fct = y(i)
               do j = i + 1, n
                  fct = fct - M(i, j)*x(j)
               end do
               x(i) = fct/M(i, i)
            end do
         end subroutine lusolve

      end module neklab_2Dh_analysis
