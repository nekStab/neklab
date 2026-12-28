      submodule(neklab_linops) floquet_operator_temp
      !! Monodromy operator M of the linearised equations along a periodic orbit:
      !! M x is the perturbation after one period, M^T x that of the adjoint.
      !! The eigenvalues of M are the Floquet multipliers mu, log(mu)/tau the
      !! growth rates (tau = the period).
      !!
      !!    call floq%attach(orbit, ...)      takes a ready trajectory
      !!
      !! The operator does not integrate the base flow. The orbit comes from
      !!    * the time loop of the case, recorded (neklab_trajectory),
      !!    * the response of nek_upo_system, which records it in its Jacobian
      !!      (move_alloc(jac%bf, orbit) after sys%response),
      !!    * its Fourier coefficients, if known (nek_fourier_trajectory:
      !!      set_cos, set_sin).
      !! attach checks that it is periodic and depends on time, not that it
      !! solves the equations.
      !!
      !! The time steps are those of the trajectory. The code is shared with the
      !! other Floquet operator: floquet_common.f90.
      !!
      !! With temperature: it is recorded and replayed with the velocity. userf
      !! (direct) and userq (adjoint) provide the buoyancy coupling, as for
      !! exptA_temp_linop; the base temperature gradient of the adjoint
      !! (dTdx, dTdy, dTdz) is updated here at every step.
         implicit none
      contains

         module procedure attach_floquet_temp
         character(len=*), parameter :: this_procedure = 'floquet_temp_attach'
         if (.not. allocated(orbit)) call nek_stop_error('The orbit is not allocated.', this_module, this_procedure)
         call floquet_settings(self%opts, this_procedure, cfl_limit, ptol, p2v_factor)
         if (allocated(self%orbit)) then
            call self%orbit%clear()
            deallocate(self%orbit)
         end if
         call move_alloc(orbit, self%orbit)
         call floquet_ready(self%opts, self%orbit, self%tau, self%closure, self%fluctuation, .true., this_procedure, silent)
         end procedure attach_floquet_temp

         module procedure floquet_temp_matvec
            call floquet_map(self%opts, self%orbit, self%tau, vec_in, vec_out, .false., .true., 'floquet_temp_matvec')
         end procedure floquet_temp_matvec

         module procedure floquet_temp_rmatvec
            call floquet_map(self%opts, self%orbit, self%tau, vec_in, vec_out, .true., .true., 'floquet_temp_rmatvec')
         end procedure floquet_temp_rmatvec

      end submodule floquet_operator_temp
