      module neklab_2Dh_utils
      !! Copies between the 2Dh vectors and Nek's perturbation arrays.
      !!
      !! The 2Dh solvers keep a complex perturbation in two slots of Nek's
      !! perturbation arrays: Re in slot 1, Im in slot 2 (lpert = 2). The third
      !! velocity component (w, or u_phi) is in the temperature slot t(:,1).
      !!
      !!    nek_zvector  <->  slots 1 and 2      nek2vec / vec2nek (this module)
      !!    nek_dvector  <->  slot 1             nek2vec / vec2nek (core)
      !!    nek_dvector  <->  slot ipert         nek2vec_slot / vec2nek_slot
      !!
      !! This module extends the core generics nek2vec and vec2nek with the
      !! nek_zvector specifics, so a 2Dh code that uses this module calls
      !! nek2vec / vec2nek for every vector type. The core generic is not
      !! changed: core neklab never sees the 2Dh specifics.
         use LightKrylov, only: dp
         use neklab_vectors, only: nek_dvector, nek_zvector
         use neklab_nek_setup, only: nek_stop_error
         use neklab_utils, only: nek2vec, vec2nek, outpost_nek, nopcopy
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_2Dh_utils'

         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lt = lx1*ly1*lz1*lelt

         public :: nek2vec, vec2nek
         public :: nek2vec_slot, vec2nek_slot
         public :: outpost_2Dh

         interface nek2vec
      !! The generic nek2vec from the core utils is extended with the 2Dh specifics
         module procedure nek2vec_2Dh
            end interface
            
         interface vec2nek
      !! The generic nek2vec from the core utils is extended with the 2Dh specifics
            module procedure vec2nek_2Dh
         end interface

         interface outpost_2Dh
            module procedure outpost_2Dh_vector
            module procedure outpost_2Dh_basis
         end interface

      contains

         subroutine nek2vec_2Dh(vec, vx_, vy_, vz_, pr_, t_)
      !! Slots 1 and 2 -> (vec%re, vec%im). Needs lpert = 2.
            type(nek_zvector), intent(inout) :: vec
            real(dp), dimension(lv, lpert), intent(in) :: vx_, vy_, vz_
            real(dp), dimension(lp, lpert), intent(in) :: pr_
            real(dp), dimension(lt, ldimt, lpert), intent(in) :: t_
            call check_two_slots('nek2vec_2Dh')
            call nek2vec_slot(vec%re, vx_, vy_, vz_, pr_, t_, 1)
            call nek2vec_slot(vec%im, vx_, vy_, vz_, pr_, t_, 2)
            vec%is_initialized = .true.
         end subroutine nek2vec_2Dh

         subroutine vec2nek_2Dh(vx_, vy_, vz_, pr_, t_, vec)
      !! (vec%re, vec%im) -> slots 1 and 2. Needs lpert = 2.
            real(dp), dimension(lv, lpert), intent(inout) :: vx_, vy_, vz_
            real(dp), dimension(lp, lpert), intent(inout) :: pr_
            real(dp), dimension(lt, ldimt, lpert), intent(inout) :: t_
            type(nek_zvector), intent(in) :: vec
            call check_two_slots('vec2nek_2Dh')
            call vec2nek_slot(vx_, vy_, vz_, pr_, t_, vec%re, 1)
            call vec2nek_slot(vx_, vy_, vz_, pr_, t_, vec%im, 2)
         end subroutine vec2nek_2Dh

         subroutine nek2vec_slot(vec, vx_, vy_, vz_, pr_, t_, ipert)
      !! Slot ipert -> vec.
            type(nek_dvector), intent(inout) :: vec
            real(dp), dimension(lv, lpert), intent(in) :: vx_, vy_, vz_
            real(dp), dimension(lp, lpert), intent(in) :: pr_
            real(dp), dimension(lt, ldimt, lpert), intent(in) :: t_
            integer, intent(in) :: ipert
            call check_slot(ipert, 'nek2vec_slot')
            if (.not. allocated(vec%vx)) call nek_stop_error('vec is not initialised: '//
     &         'call init() or init_like(mold) first.', this_module, 'nek2vec_slot')
            call nopcopy(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta,
     &                   vx_(:, ipert), vy_(:, ipert), vz_(:, ipert), pr_(:, ipert), t_(:, :, ipert))
            if (vec%has_rst_fields()) call vec%clear_rst_fields()
            vec%is_initialized = .true.
         end subroutine nek2vec_slot

         subroutine vec2nek_slot(vx_, vy_, vz_, pr_, t_, vec, ipert)
      !! vec -> slot ipert. The other slots are not touched.
            real(dp), dimension(lv, lpert), intent(inout) :: vx_, vy_, vz_
            real(dp), dimension(lp, lpert), intent(inout) :: pr_
            real(dp), dimension(lt, ldimt, lpert), intent(inout) :: t_
            type(nek_dvector), intent(in) :: vec
            integer, intent(in) :: ipert
            call check_slot(ipert, 'vec2nek_slot')
            if (.not. allocated(vec%vx)) call nek_stop_error('vec is not initialised: '//
     &         'call init() or init_like(mold) first.', this_module, 'vec2nek_slot')
            call nopcopy(vx_(:, ipert), vy_(:, ipert), vz_(:, ipert), pr_(:, ipert), t_(:, :, ipert),
     &                   vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)
         end subroutine vec2nek_slot

         subroutine outpost_2Dh_vector(vec, prefix2)
      !! Writes <prefix2>r (Re) and <prefix2>i (Im).
            type(nek_zvector), intent(in) :: vec
            character(len=2), intent(in) :: prefix2
            call outpost_nek(vec, prefix2//'r')
         end subroutine outpost_2Dh_vector

         subroutine outpost_2Dh_basis(vec, prefix2)
            type(nek_zvector), intent(in) :: vec(:)
            character(len=2), intent(in) :: prefix2
            call outpost_nek(vec, prefix2//'r')
         end subroutine outpost_2Dh_basis

         subroutine check_slot(ipert, caller)
            integer, intent(in) :: ipert
            character(len=*), intent(in) :: caller
            character(len=128) :: msg
            if (ipert < 1 .or. ipert > npert) then
               write (msg, '(A,I0,A,I0,A)') 'Slot ', ipert, ' outside [1, npert = ', npert, '].'
               call nek_stop_error(msg, this_module, caller)
            end if
         end subroutine check_slot

         subroutine check_two_slots(caller)
            character(len=*), intent(in) :: caller
            if (lpert /= 2) call nek_stop_error('A nek_zvector needs lpert = 2 (Re and Im slots).',
     &         this_module, caller)
         end subroutine check_two_slots

      end module neklab_2Dh_utils
