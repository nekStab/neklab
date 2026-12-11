      module neklab_utils
         use stdlib_strings, only: padl
         use stdlib_optval, only: optval
      !---------------------------------------
      !-----     LightKrylov Imports     -----
      !---------------------------------------
      ! Default real kind.
         use LightKrylov, only: dp
         use LightKrylov_Logger
      ! Abstract types for real-valued vectors.
         use LightKrylov, only: abstract_vector_rdp, abstract_vector_cdp
      ! Neklab vectors
         use neklab_vectors
         use neklab_nek_setup
      
         implicit none
         include "SIZE"
         include "TOTAL"
         include "ADJOINT"
         private
         character(len=*), parameter, private :: this_module = 'neklab_utils'
      
         integer, parameter :: lv = lx1*ly1*lz1*lelv
      !! Local number of grid points for the velocity mesh.
         integer, parameter :: lp = lx2*ly2*lz2*lelv
      !! Local number of grid points for the pressure mesh.
         integer, parameter :: lt = lx1*ly1*lz1*lelt
      !! Local number of grid points for the temperature/passive scalar mesh.
      
      ! utilities for regular nek vectors
         public :: nek2vec, vec2nek, abs_vec2nek
      ! utilities for extended nek vectors
         public :: abs_ext_vec2nek
         public :: get_period, get_period_abs
      ! combined utility for outposting nek vectors
         public :: outpost_nek, abs_outpost_nek
      ! miscellaneous
         public :: nopcopy
      ! initialization and deallocation of nek vectors bases
         public :: nek_init_basis, nek_free_basis

      ! Nek vector utilities
         interface nek2vec
            module procedure nek2vec_std
            module procedure nek2vec_prt
            module procedure nek2ext_vec_std
            module procedure nek2ext_vec_prt
         end interface
      
         interface vec2nek
            module procedure vec2nek_std
            module procedure vec2nek_prt
            module procedure ext_vec2nek_std
            module procedure ext_vec2nek_prt
         end interface
      
         interface abs_vec2nek
            module procedure abstract_vec2nek_std
            module procedure abstract_vec2nek_prt
         end interface

         interface nek_init_basis
            module procedure nek_init_basis_d
            module procedure nek_init_basis_ext
            module procedure nek_init_basis_z
         end interface nek_init_basis

         interface nek_free_basis
            module procedure nek_free_basis_rdp
            module procedure nek_free_basis_cdp
         end interface nek_free_basis
      
         interface outpost_nek
            module procedure outpost_dnek_vector
            module procedure outpost_ext_dnek_vector
            module procedure outpost_znek_vector
            module procedure outpost_dnek_basis
            module procedure outpost_ext_dnek_basis
            module procedure outpost_znek_basis
         end interface

         interface abs_outpost_nek
            module procedure abs_outpost_dnek_vector
            module procedure abs_outpost_dnek_basis
            module procedure abs_outpost_znek_vector
            module procedure abs_outpost_znek_basis
         end interface
      
      ! Extended nek vector utilities    
         interface abs_ext_vec2nek
            ! this one needs to be a separate interface because of the ambiguity with the dnek_vector version
            module procedure abstract_ext_vec2nek_std
            module procedure abstract_ext_vec2nek_prt
         end interface
      
      contains
      
         subroutine nek2vec_prt(vec, vx_, vy_, vz_, pr_, t_)
            include "SIZE"
            type(nek_dvector), intent(inout) :: vec
            real(kind=dp), dimension(lv, lpert), intent(in) :: vx_
            real(kind=dp), dimension(lv, lpert), intent(in) :: vy_
            real(kind=dp), dimension(lv, lpert), intent(in) :: vz_
            real(kind=dp), dimension(lp, lpert), intent(in) :: pr_
            real(kind=dp), dimension(lx1*ly1*lz1*lelt, ldimt, lpert), intent(in) :: t_

            call require_init(allocated(vec%vx), 'nek2vec_prt')
            call nopcopy(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1))
            if (vec%has_rst_fields()) call vec%clear_rst_fields()
            vec%is_initialized = .true.

         end subroutine nek2vec_prt
      
         subroutine nek2vec_std(vec, vx_, vy_, vz_, pr_, t_)
            include "SIZE"
            type(nek_dvector), intent(inout) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(in) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(in) :: t_

            call require_init(allocated(vec%vx), 'nek2vec_std')
            call nopcopy(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, vx_, vy_, vz_, pr_, t_)
            if (vec%has_rst_fields()) call vec%clear_rst_fields()
            vec%is_initialized = .true.

         end subroutine nek2vec_std
      
         subroutine vec2nek_std(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            type(nek_dvector), intent(in) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(out) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(out) :: t_
      
            call require_init(allocated(vec%vx), 'vec2nek_std')
            call nopcopy(vx_, vy_, vz_, pr_, t_, vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)
      
         end subroutine vec2nek_std
      
         subroutine vec2nek_prt(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            type(nek_dvector), intent(in) :: vec
            real(kind=dp), dimension(lv, 1), intent(out) :: vx_
            real(kind=dp), dimension(lv, 1), intent(out) :: vy_
            real(kind=dp), dimension(lv, 1), intent(out) :: vz_
            real(kind=dp), dimension(lp, 1), intent(out) :: pr_
            real(kind=dp), dimension(lt, ldimt, 1), intent(out) :: t_
      
            call require_init(allocated(vec%vx), 'vec2nek_prt')
            call nopcopy(vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1), vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)
      
         end subroutine vec2nek_prt
      
         subroutine abstract_vec2nek_std(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            class(abstract_vector_rdp), intent(in) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(out) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(out) :: t_
            select type (vec)
            type is (nek_dvector)

               call require_init(allocated(vec%vx), 'abstract_vec2nek_std')
               call nopcopy(vx_, vy_, vz_, pr_, t_, vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)

            class default
               call type_error('vec','nek_dvector','IN',this_module,'abstract_vec2nek_std')
            end select
         end subroutine abstract_vec2nek_std
      
         subroutine abstract_vec2nek_prt(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            class(abstract_vector_rdp), intent(in) :: vec
            real(kind=dp), dimension(lv, 1), intent(out) :: vx_
            real(kind=dp), dimension(lv, 1), intent(out) :: vy_
            real(kind=dp), dimension(lv, 1), intent(out) :: vz_
            real(kind=dp), dimension(lp, 1), intent(out) :: pr_
            real(kind=dp), dimension(lt, ldimt, 1), intent(out) :: t_
            select type (vec)
            type is (nek_dvector)

               call require_init(allocated(vec%vx), 'abstract_vec2nek_prt')
               call nopcopy(vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1), vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)

            class default
               call type_error('vec','nek_dvector','IN',this_module,'abstract_vec2nek_prt')
            end select
         end subroutine abstract_vec2nek_prt
      
      ! EXTENDED
      
         subroutine nek2ext_vec_prt(vec, vx_, vy_, vz_, pr_, t_)
            include "SIZE"
            type(nek_ext_dvector), intent(inout) :: vec
            real(kind=dp), dimension(lv, 1), intent(in) :: vx_
            real(kind=dp), dimension(lv, 1), intent(in) :: vy_
            real(kind=dp), dimension(lv, 1), intent(in) :: vz_
            real(kind=dp), dimension(lp, 1), intent(in) :: pr_
            real(kind=dp), dimension(lt, ldimt, 1), intent(in) :: t_
      
            call require_init(allocated(vec%vx), 'nek2ext_vec_prt')
            call nopcopy(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1))
            if (vec%has_rst_fields()) call vec%clear_rst_fields()
            vec%is_initialized = .true.
      
         end subroutine nek2ext_vec_prt
      
         subroutine nek2ext_vec_std(vec, vx_, vy_, vz_, pr_, t_)
            include "SIZE"
            type(nek_ext_dvector), intent(inout) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(in) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(in) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(in) :: t_
      
            call require_init(allocated(vec%vx), 'nek2ext_vec_std')
            call nopcopy(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, vx_, vy_, vz_, pr_, t_)
            if (vec%has_rst_fields()) call vec%clear_rst_fields()
            vec%is_initialized = .true.
      
         end subroutine nek2ext_vec_std
      
         subroutine ext_vec2nek_std(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            type(nek_ext_dvector), intent(in) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(out) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(out) :: t_
      
            call require_init(allocated(vec%vx), 'ext_vec2nek_std')
            call nopcopy(vx_, vy_, vz_, pr_, t_, vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)
      
         end subroutine ext_vec2nek_std
      
         subroutine ext_vec2nek_prt(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            type(nek_ext_dvector), intent(in) :: vec
            real(kind=dp), dimension(lv, 1), intent(out) :: vx_
            real(kind=dp), dimension(lv, 1), intent(out) :: vy_
            real(kind=dp), dimension(lv, 1), intent(out) :: vz_
            real(kind=dp), dimension(lp, 1), intent(out) :: pr_
            real(kind=dp), dimension(lt, ldimt, 1), intent(out) :: t_
      
            call require_init(allocated(vec%vx), 'ext_vec2nek_prt')
            call nopcopy(vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1), vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)
      
         end subroutine ext_vec2nek_prt
      
         subroutine abstract_ext_vec2nek_std(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            class(abstract_vector_rdp), intent(in) :: vec
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vx_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vy_
            real(kind=dp), dimension(lx1, ly1, lz1, lelv), intent(out) :: vz_
            real(kind=dp), dimension(lx2, ly2, lz2, lelv), intent(out) :: pr_
            real(kind=dp), dimension(lx1, ly1, lz1, lelt, ldimt), intent(out) :: t_
            select type (vec)
            type is (nek_ext_dvector)

               call require_init(allocated(vec%vx), 'abstract_ext_vec2nek_std')
               call nopcopy(vx_, vy_, vz_, pr_, t_, vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)

            class default
               call type_error('vec','nek_ext_dvector','IN',this_module,'abstract_ext_vec2nek_std')
            end select
         end subroutine abstract_ext_vec2nek_std
      
         subroutine abstract_ext_vec2nek_prt(vx_, vy_, vz_, pr_, t_, vec)
            include "SIZE"
            class(abstract_vector_rdp), intent(in) :: vec
            real(kind=dp), dimension(lv, 1), intent(out) :: vx_
            real(kind=dp), dimension(lv, 1), intent(out) :: vy_
            real(kind=dp), dimension(lv, 1), intent(out) :: vz_
            real(kind=dp), dimension(lp, 1), intent(out) :: pr_
            real(kind=dp), dimension(lt, ldimt, 1), intent(out) :: t_
            select type (vec)
            type is (nek_ext_dvector)

               call require_init(allocated(vec%vx), 'abstract_ext_vec2nek_prt')
               call nopcopy(vx_(:, 1), vy_(:, 1), vz_(:, 1), pr_(:, 1), t_(:, :, 1), vec%vx, vec%vy, vec%vz, vec%pr, vec%theta)

            class default
               call type_error('vec','nek_ext_dvector','IN',this_module,'abstract_ext_vec2nek_prt')
            end select
         end subroutine abstract_ext_vec2nek_prt
      
         real(dp) function get_period_abs(vec) result(period)
            class(abstract_vector_rdp), intent(in) :: vec
            select type (vec)
            type is (nek_ext_dvector)

               period = get_period(vec)

            class default
               call type_error('vec','nek_ext_dvector','IN',this_module,'get_period_abs')
            end select
         end function get_period_abs
      
         real(dp) function get_period(vec) result(period)
            class(nek_ext_dvector), intent(in) :: vec
            call require_init(allocated(vec%vx), 'get_period')
            period = vec%T
         end function get_period
      
         subroutine nopcopy(a1, a2, a3, a4, a5, b1, b2, b3, b4, b5)
            implicit none
            include 'SIZE'
            include 'TOTAL'
            integer :: n, k
            real(kind=dp), intent(inout) :: a1(1), a2(1), a3(1), a4(1), a5(lx1*ly1*lz1*lelt, 1)
            real(kind=dp), intent(in) :: b1(1), b2(1), b3(1), b4(1), b5(lx1*ly1*lz1*lelt, 1)
            n = nx1*ny1*nz1*nelv

            call copy(a1, b1, n)
            call copy(a2, b2, n)
            if (if3D) call copy(a3, b3, n)

            if (ifpo) call copy(a4, b4, nx2*ny2*nz2*nelv)

            if (ifto) call copy(a5(1, 1), b5(1, 1), lx1*ly1*lz1*nelfld(2))

            if (ldimt > 1) then
            do k = 1, npscal
               if (ifpsco(k)) call copy(a5(1, k + 1), b5(1, k + 1), lx1*ly1*lz1*nelfld(k + 2))
            end do
            end if
         end subroutine nopcopy

      ! OUTPOSTING
      
         subroutine outpost_dnek_vector(vec, prefix)
            type(nek_dvector), intent(in) :: vec
            character(len=3), intent(in) :: prefix

            call require_init(allocated(vec%vx), 'outpost_dnek_vector')
            call outpost(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, prefix)

         end subroutine outpost_dnek_vector
      
         subroutine outpost_dnek_basis(vec, prefix)
            type(nek_dvector), intent(in) :: vec(:)
            character(len=3), intent(in) :: prefix
            integer :: i
            do i = 1, size(vec)
               call outpost_dnek_vector(vec(i), prefix)
            end do
         end subroutine outpost_dnek_basis
      
         subroutine outpost_ext_dnek_vector(vec, prefix)
            type(nek_ext_dvector), intent(in) :: vec
            character(len=3), intent(in) :: prefix
            call require_init(allocated(vec%vx), 'outpost_ext_dnek_vector')
            call outpost(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, prefix)
         end subroutine outpost_ext_dnek_vector
      
         subroutine outpost_ext_dnek_basis(vec, prefix)
            type(nek_ext_dvector), intent(in) :: vec(:)
            character(len=3), intent(in) :: prefix
            integer :: i
            do i = 1, size(vec)
               call outpost_ext_dnek_vector(vec(i), prefix)
            end do
         end subroutine outpost_ext_dnek_basis

         subroutine outpost_znek_vector(vec, prefix)
            type(nek_zvector), intent(in) :: vec
            character(len=3), intent(in) :: prefix
            ! internal
            character(len=3) :: p3
            associate(v => vec%re)
               call require_init(allocated(v%vx), 'outpost_znek_vector')
               p3 = prefix(1:2)//"r"
               call outpost(v%vx, v%vy, v%vz, v%pr, v%theta, p3)
            end associate
            associate(v => vec%im)
               call require_init(allocated(v%vx), 'outpost_znek_vector')
               p3 = prefix(1:2)//"i"
               call outpost(v%vx, v%vy, v%vz, v%pr, v%theta, p3)
            end associate
         end subroutine outpost_znek_vector
      
         subroutine outpost_znek_basis(vec, prefix)
            type(nek_zvector), intent(in) :: vec(:)
            character(len=3), intent(in) :: prefix
            integer :: i
            do i = 1, size(vec)
               call outpost_znek_vector(vec(i), prefix)
            end do
         end subroutine outpost_znek_basis

         subroutine abs_outpost_dnek_vector(vec, prefix)
            class(abstract_vector_rdp), intent(in) :: vec
            character(len=3), intent(in) :: prefix
            ! internal
            character(len=*), parameter :: this_procedure = 'abs_outpost_dnek_vector'
            select type (vec)
            type is (nek_dvector)

               call require_init(allocated(vec%vx), this_procedure)
               call outpost(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, prefix)
               
            type is (nek_ext_dvector)
               
               call require_init(allocated(vec%vx), this_procedure)
               call outpost(vec%vx, vec%vy, vec%vz, vec%pr, vec%theta, prefix)
               
            class default
               call type_error('vec','nek_dvector or nek_ext_dvector','IN',this_module,this_procedure)
            end select
         end subroutine abs_outpost_dnek_vector

         subroutine abs_outpost_dnek_basis(vec, prefix)
            class(abstract_vector_rdp), intent(in) :: vec(:)
            character(len=3), intent(in) :: prefix
            ! internal
            character(len=*), parameter :: this_procedure = 'outpost_dnek_basis'
            integer :: i
            do i = 1, size(vec)
               call abs_outpost_dnek_vector(vec(i), prefix)
            end do
         end subroutine abs_outpost_dnek_basis

         subroutine abs_outpost_znek_vector(vec, prefix)
            class(abstract_vector_cdp), intent(in) :: vec
            character(len=3), intent(in) :: prefix
            character(len=*), parameter :: this_procedure = 'abs_outpost_znek_vector'
            ! internal
            character(len=3) :: p3
            select type (vec)
            type is (nek_zvector)
               associate(v => vec%re)
                  call require_init(allocated(v%vx), this_procedure)
                  p3 = prefix(1:2)//"r"
                  call outpost(v%vx, v%vy, v%vz, v%pr, v%theta, p3)
               end associate
               associate(v => vec%im)
                  call require_init(allocated(v%vx), this_procedure)
                  p3 = prefix(1:2)//"i"
                  call outpost(v%vx, v%vy, v%vz, v%pr, v%theta, p3)
               end associate
            class default
               call type_error('vec','nek_zvector','IN',this_module,this_procedure)
            end select
         end subroutine abs_outpost_znek_vector

         subroutine abs_outpost_znek_basis(vec, prefix)
            class(abstract_vector_cdp), intent(in) :: vec(:)
            character(len=3), intent(in) :: prefix
            ! internal
            character(len=*), parameter :: this_procedure = 'abs_outpost_znek_basis'
            integer :: i
            do i = 1, size(vec)
               call abs_outpost_znek_vector(vec(i), prefix)
            end do
         end subroutine abs_outpost_znek_basis

      ! The caller allocates and deallocates the array itself:
      !    allocate(X(n)); call nek_init_basis(X, use_rst=.true.)
      !    ...
      !    call nek_free_basis(X); deallocate(X)

         subroutine nek_init_basis_d(X, use_rst)
            type(nek_dvector), intent(inout) :: X(:)
            logical, optional, intent(in) :: use_rst
            integer :: i
            do i = 1, size(X)
               call X(i)%init(use_rst=use_rst)
            end do
         end subroutine nek_init_basis_d

         subroutine nek_init_basis_ext(X, use_rst)
            type(nek_ext_dvector), intent(inout) :: X(:)
            logical, optional, intent(in) :: use_rst
            integer :: i
            do i = 1, size(X)
               call X(i)%init(use_rst=use_rst)
            end do
         end subroutine nek_init_basis_ext

         subroutine nek_init_basis_z(X, use_rst)
            type(nek_zvector), intent(inout) :: X(:)
            logical, optional, intent(in) :: use_rst
            integer :: i
            do i = 1, size(X)
               call X(i)%init(use_rst=use_rst)
            end do
         end subroutine nek_init_basis_z

         subroutine nek_free_basis_rdp(X)
            class(abstract_vector_rdp), intent(inout) :: X(:)
            integer :: i
            do i = 1, size(X)
               call X(i)%free()
            end do
         end subroutine nek_free_basis_rdp

         subroutine nek_free_basis_cdp(X)
            class(abstract_vector_cdp), intent(inout) :: X(:)
            integer :: i
            do i = 1, size(X)
               call X(i)%free()
            end do
         end subroutine nek_free_basis_cdp

         subroutine require_init(ready, procedure)
      ! Clean stop when a vector is used before init()/init_like().
            logical, intent(in) :: ready
            character(len=*), intent(in) :: procedure
            character(len=128) :: msg
            msg = 'vec is not initialised: call init() or init_like(mold) first.'
            if (.not. ready) call nek_stop_error(msg, this_module, procedure)
         end subroutine require_init

      end module neklab_utils
