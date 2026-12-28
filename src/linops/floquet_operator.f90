      submodule(neklab_linops) floquet_operator
      !! Monodromy operator M of the linearised equations along a periodic orbit:
      !! M x is the perturbation after one period, M^T x that of the adjoint.
      !! The eigenvalues of M are the Floquet multipliers mu, log(mu)/tau the
      !! growth rates (tau = the period).
      !!
      !!    call floq%init(bf, period, ...)   records the orbit from bf: one period
      !!                                      of the nonlinear equations, as
      !!                                      snapshots or a Fourier series
      !!    call floq%attach(orbit, ...)      takes a ready trajectory: Fourier
      !!                                      coefficients known analytically
      !!                                      (set_cos, set_sin), or an orbit
      !!                                      recorded elsewhere
      !!
      !! The time steps are those of the trajectory. The code is shared with the
      !! other Floquet operator: floquet_common.f90.
      !!
      !! Isothermal cases only (stops if ifheat): the base temperature would not
      !! be replayed. Use floquet_temp_linop.
         implicit none
      contains

         module procedure init_floquet
         character(len=*), parameter :: this_procedure = 'floquet_init'
         call floquet_settings(self%opts, this_procedure, cfl_limit, ptol, p2v_factor)
         call floquet_record(self%opts, self%orbit, self%closure, bf, period, .false., this_procedure,
     &                       variable_dt          = variable_dt,
     &                       recompute_dt         = recompute_dt,
     &                       baseflow_mode        = baseflow_mode,
     &                       fourier_kmax         = fourier_kmax,
     &                       fourier_tol          = fourier_tol,
     &                       bf_mem_budget_mb     = bf_mem_budget_mb,
     &                       bf_disk_max_gb       = bf_disk_max_gb,
     &                       bf_ignore_disk_limit = bf_ignore_disk_limit)
         call floquet_ready(self%opts, self%orbit, self%tau, self%fluctuation, .false., this_procedure, silent)
         end procedure init_floquet

         module procedure attach_floquet
         character(len=*), parameter :: this_procedure = 'floquet_attach'
         if (.not. allocated(orbit)) call nek_stop_error('The orbit is not allocated.', this_module, this_procedure)
         call floquet_settings(self%opts, this_procedure, cfl_limit, ptol, p2v_factor)
         if (allocated(self%orbit)) then
            call self%orbit%clear()
            deallocate(self%orbit)
         end if
         call move_alloc(orbit, self%orbit)
         self%closure = -1.0_dp
         call floquet_ready(self%opts, self%orbit, self%tau, self%fluctuation, .false., this_procedure, silent)
         end procedure attach_floquet

         module procedure floquet_matvec
            call floquet_map(self%opts, self%orbit, self%tau, vec_in, vec_out, .false., .false., 'floquet_matvec')
         end procedure floquet_matvec

         module procedure floquet_rmatvec
            call floquet_map(self%opts, self%orbit, self%tau, vec_in, vec_out, .true., .false., 'floquet_rmatvec')
         end procedure floquet_rmatvec

      end submodule floquet_operator
