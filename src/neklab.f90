      module neklab
         use LightKrylov
         use LightKrylov_Logger, only: logger_setup, logger_add_unit, 
     &                                 logger_remove_unit, get_log_level
      !! --> Abstract Krylov methods.
         use neklab_vectors
      !! --> Definition of the abstract vectors in the Nek framework.
         use neklab_logging
      !! --> Logging utilities for Nek5000
         use neklab_utils
      !! --> Utility functions for Nek5000 setup
         use neklab_nek_setup
      !! --> Routines to control the solver state in Nek5000
         use neklab_nek_forcing
      !! --> Data interface for the user defined forcing
         use neklab_linops
      !! --> Definitions of the abstract linops in the Nek framework.
         use neklab_trajectory
      !! --> Definitions of the abstract trajectory in the Nek framework.
         use neklab_systems
      !! --> Definitions of the abstract systems in the Nek framework.
         use neklab_otd
      !! --> OTD definition
         use neklab_analysis
      !! --> Stability analysis routines
         implicit none

         private
      
      !------------------------------------------
      !-----     LIGHTKRYLOV RE-EXPORTS     -----
      !------------------------------------------
      
      ! Global variables.
         public :: dp, rtol_dp, atol_dp
      
      ! Krylov factorizations.
         public :: initialize_krylov_subspace
         public :: arnoldi, krylov_schur
         public :: bidiagonalization, lanczos

      ! Basic vector operations.
         public :: zero_basis
      
      ! Matrix factorizations.
         public :: eigs, eighs, svds
         public :: save_eigenspectrum
      
      ! Linear solvers.
         public :: cg
      ! Auxiliary exports
         public :: cg_dp_opts, cg_dp_metadata
      
      !----------------------------------
      !-----     NEKLAB EXPORTS     -----
      !----------------------------------
      
      ! Definition of the abstract vectors in the Nek framework.
         public :: nek_dvector
         public :: nek_zvector
         public :: nek_ext_dvector
      
      ! Implementation of the standard linear operators.
         public :: exptA_linop
         public :: exptA_temp_linop
         public :: floquet_linop
         public :: floquet_temp_linop
         public :: resolvent_linop
      
      ! Implementation of the abstract systems and Jacobians
         public :: nek_system, nek_jacobian
         public :: nek_temp_system, nek_temp_jacobian
         public :: nek_upo_system, nek_upo_jacobian
      
      ! Data for nek5000 user-defined forcing function
         public :: get_neklab_forcing, set_neklab_forcing, neklab_forcing
         public :: get_neklab_source, set_neklab_source, neklab_source
         public :: add_neklab_forcing_term, add_neklab_source_term, remove_neklab_term
      
      ! Baseflow computation
         public :: newton_fixed_point_iteration
      ! Periodic orbit computations
         public :: BF_SNAPSHOT, BF_FOURIER
         public :: nek_trajectory, nek_snapshot_trajectory, nek_fourier_trajectory
         public :: nek_analytical_trajectory, nek_baseflow_at
         public :: nek_time_grid, nek_field_set
         
      ! Stability analysis exports.
         public :: linear_stability_analysis_fixed_point
         public :: transient_growth_analysis_fixed_point
      
      ! OTD exports.
         public :: nek_otd, otd_opts
         public :: otd_analysis
      
      ! LNS utilities.
         public :: compute_LNS_conv
         public :: compute_LNS_gradp
         public :: compute_LNS_laplacian
         public :: apply_Lv, apply_L
      
      ! Various utilities.
         public :: nek2vec, vec2nek
         public :: setup_nonlinear_solver, setup_linear_solver
         public :: nek_init_basis, nek_free_basis
         public :: outpost_nek

      ! Workspace sizes (number of vectors for the optional work= arguments).
         public :: eigs_work_size, eighs_work_size, svds_work_size
         public :: gmres_work_size, fgmres_work_size, cg_work_size
         public :: newton_work_size

      ! Logging
         public :: logger_setup, logger_add_unit, logger_remove_unit, get_log_level
         public :: nek_log_message, nek_log_information, nek_log_warning
         public :: lk_debug_level, lk_information_level, lk_warning_level
         public :: lk_error_level, lk_none_level, lk_all_level
         public :: type_error, nek_stop_error
      end module neklab
