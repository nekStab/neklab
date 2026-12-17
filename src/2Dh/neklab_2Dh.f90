      module neklab_2Dh
      !! Public interface of the optional 2Dh / torus package.
      !!
      !! Exports only: no code here. A case that needs the package writes
      !!
      !!       use neklab
      !!       use neklab_2Dh
      !!
      !! and lists '2Dh' in its neklab.opts. Core neklab (neklab.f90) never
      !! uses this module or any module below.
      !!
      !! Layout (dependencies point down):
      !!
      !!    neklab_2Dh                     this file
      !!    linops/, systems/, analysis    operators, systems and drivers
      !!    torus_2Dh/                     the torus/helix application (t2Dh)
      !!    solver/                        the 2Dh solver, standalone (core only)
      !!    neklab_2Dh_utils, neklab_timing
      !!
      !! The stepper module is neklab_2Dh_stepper (formerly neklab_2Dh).
      !! Internal modules use the module they need, never this one (cycle).
      !!
      !! 'implicit none' is essential: without it, a public name that no module
      !! defines silently becomes a local variable. With it, compiling this file
      !! lists every name below that the package does not provide.
      !!
      !! Status 2026-12-17: solver, t2Dh, utils, timing and the propagators are
      !! ported. Systems, Floquet, the torus drivers and the temporal Fourier
      !! post-processing follow (PLAN.md, phases 3-4); their exports are listed
      !! below as comments until then.
         use neklab_timing
         use neklab_2Dh_utils
         use neklab_2Dh_planar, only: init_2Dh_planar
         use neklab_2Dh_axisym, only: init_2Dh_axisym, enable_axisym_curvature_terms
         use neklab_2Dh_torsion, only: set_torsion_2Dh
         use neklab_2Dh_stepper
         use neklab_t2Dh, only: nek_t2Dh, t2Dh, kmax_t2Dh, lfc, lmfc, t2Dh_fourier_convention
         use neklab_2Dh_linops
         implicit none

         private

      ! 2Dh solver: setup and time steppers
         public :: init_2Dh_planar, init_2Dh_axisym
         public :: set_torsion_2Dh
         public :: enable_axisym_curvature_terms
         public :: nek_advance_2Dh_planar
         public :: nek_advance_2Dh_axisym
         public :: nek_advance_2Dh_axisym_nl
         public :: divergence_2Dh_axisym

      ! Vectors <-> Nek arrays (extends the core generics), output
         public :: nek2vec, vec2nek
         public :: nek2vec_slot, vec2nek_slot
         public :: outpost_2Dh

      ! 2Dh linear operators
         public :: exptA_2Dh_planar_linop
         public :: exptA_2Dh_axisym_linop
         public :: exptA_2Dh_axisym_linop_real
         public :: exptA_2Dh_axisym_torsion_linop
         public :: cfl_limit_2Dh
      !  public :: floquet_2Dh_axisym_linop                                   ! phase 4

      ! Torus / helix application
         public :: nek_t2Dh, t2Dh
         public :: kmax_t2Dh, lfc, lmfc, t2Dh_fourier_convention

      ! Timing of the 2Dh solver and drivers
         public :: neklab_initialize_timers, neklab_finalize_timers
         public :: neklab_reset_timers, neklab_enumerate_timers
         public :: neklab_timer_start, neklab_timer_stop
         public :: neklab_timer_tag, neklab_timer_dump
         public :: time_neklab, time_neklab_csv

      ! 2Dh systems and Jacobians                                           ! phase 3-4
      !  public :: nek_system_2Dh_axisym, nek_jacobian_2Dh_axisym
      !  public :: nek_system_torus_2Dh, nek_jacobian_torus_2Dh
      !  public :: nek_system_torus_upo_2Dh, nek_jacobian_torus_upo_2Dh

      ! Flow-rate Newton                                                    ! phase 3-4
      !  public :: steady_flowrate_newton
      !  public :: unsteady_flowrate_newton

      ! 2Dh temporal Fourier series (postprocessing)                        ! phase 4
      !  public :: tfft_f2d, tfft_p2d
      !  public :: tfft_baseflow, tfft_perturbation

      ! 3D helix / torus (neklab_helix): decision pending (PLAN.md, item 8)
      !  public :: nek_system_torus, nek_jacobian_torus
      !  public :: nek_system_torus_upo, nek_jacobian_torus_upo
      !  public :: linear_stability_analysis_periodic_orbit
      !  public :: mflow_newton, shift_mflow_phase_torus, compute_nonlinear_period_torus
      end module neklab_2Dh
