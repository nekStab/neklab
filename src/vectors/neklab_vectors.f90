      module neklab_vectors
         use stdlib_optval, only: optval
         use LightKrylov, only: dp
         use LightKrylov, only: abstract_vector, abstract_vector_rdp, abstract_vector_cdp
         use LightKrylov_Logger
      
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_vectors'
      
         integer, parameter :: lv = lx1*ly1*lz1*lelv
         integer, parameter :: lp = lx2*ly2*lz2*lelv
         integer, parameter :: lt = lx1*ly1*lz1*lelt
         integer, parameter :: lrst = lorder - 1        ! restart capacity (levels)
         complex(dp), parameter :: zero_cdp = cmplx(0.0_dp, 0.0_dp, dp)
         complex(dp), parameter :: one_cdp = cmplx(1.0_dp, 0.0_dp, dp)
         complex(dp), parameter :: im_cdp = cmplx(0.0_dp, 1.0_dp, dp)
      
         public :: mth_rand

         ! storage space for restart fields
         type :: nek_rst_storage
            integer :: nrst = 0  ! levels currently stored
            real(dp), allocatable :: vx(:, :), vy(:, :), vz(:, :)   ! (lv, lrst)
            real(dp), allocatable :: pr(:, :)                       ! (lp, lrst)
            real(dp), allocatable :: theta(:, :, :)                 ! (lt, lrst, ldimt)
         end type nek_rst_storage
      
         type, extends(nek_rst_storage) :: nek_ext_rst_storage
            real(dp) :: T(lrst) = 0.0_dp
         end type nek_ext_rst_storage

      ! Number of stored restart levels (0 if no storage).
         interface n_rst
            module procedure n_rst_d, n_rst_ext
         end interface n_rst
      
      !----------------------------------------
      !-----     NEK REAL VECTOR TYPE     -----
      !----------------------------------------
      
         type, extends(abstract_vector_rdp), public :: nek_dvector
            real(dp), allocatable :: vx(:, :, :, :), vy(:, :, :, :), vz(:, :, :, :)   ! (lx1,ly1,lz1,lelv)
            real(dp), allocatable :: pr(:, :, :, :)                                   ! (lx2,ly2,lz2,lelv)
            real(dp), allocatable :: theta(:, :, :, :, :)                             ! (lx1,ly1,lz1,lelt,ldimt)
            type(nek_rst_storage), allocatable, private :: rst
         contains
            private
            ! required basic type-bound procedures
            procedure, pass(self), public :: zero => nek_dzero
            procedure, pass(self), public :: rand => nek_drand
            procedure, pass(self), public :: scal => nek_dscal
            procedure, pass(self), public :: axpby => nek_daxpby
            procedure, pass(self), public :: dot => nek_ddot
            procedure, pass(self), public :: get_size => nek_dsize
            procedure, pass(self), public :: init_like => nek_dinit_like
            ! memory management
            procedure, pass(self), public :: init => nek_dinit
            procedure, pass(self), public :: free => nek_dfree
            procedure, pass(self), public :: swap => nek_dswap
            ! restart fields
            procedure, pass(self), public :: save_rst => dsave_rst
            procedure, pass(self), public :: get_rst => dget_rst
            procedure, pass(self), public :: has_rst_storage => dhas_rst_storage
            procedure, pass(self), public :: has_rst_fields => dhas_rst_fields
            procedure, pass(self), public :: clear_rst_fields => dclear_rst_fields
         end type nek_dvector
      
         interface
            module subroutine nek_dzero(self)
               class(nek_dvector), intent(inout) :: self
            end subroutine
      
            module subroutine nek_drand(self, ifnorm)
               class(nek_dvector), intent(inout) :: self
               logical, optional, intent(in) :: ifnorm
            end subroutine
      
            module subroutine nek_dscal(self, alpha)
               class(nek_dvector), intent(inout) :: self
               real(dp), intent(in) :: alpha
            end subroutine
      
            module subroutine nek_daxpby(alpha, vec, beta, self)
               class(nek_dvector), intent(inout) :: self
               real(dp), intent(in) :: alpha
               class(abstract_vector_rdp), intent(in) :: vec
               real(dp), intent(in) :: beta
            end subroutine
      
            real(dp) module function nek_ddot(self, vec) result(alpha)
               class(nek_dvector), intent(in) :: self
               class(abstract_vector_rdp), intent(in) :: vec
            end function
      
            integer pure module function nek_dsize(self) result(n)
               class(nek_dvector), intent(in) :: self
            end function

            module subroutine nek_dinit_like(self, mold)
               class(nek_dvector), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: mold
            end subroutine
      
            module subroutine nek_dinit(self, use_rst)
               class(nek_dvector), intent(inout) :: self
               logical, optional, intent(in) :: use_rst
            end subroutine
      
            module subroutine nek_dfree(self)
               class(nek_dvector), intent(inout) :: self
            end subroutine
      
            module subroutine nek_dswap(self, other)
               class(nek_dvector), intent(inout) :: self
               class(abstract_vector), intent(inout) :: other
            end subroutine
      
            module subroutine dsave_rst(self, vec_rst, irst)
               class(nek_dvector), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_rst
               integer, intent(in) :: irst
            end subroutine
            
            module subroutine dget_rst(self, vec_rst, irst)
               class(nek_dvector), intent(in) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_rst
               integer, intent(in) :: irst
            end subroutine
            
            logical pure module function dhas_rst_storage(self) result(has_rst_storage)
               class(nek_dvector), intent(in) :: self
            end function
            
            logical pure module function dhas_rst_fields(self) result(has_rst_fields)
               class(nek_dvector), intent(in) :: self
            end function
            
            module subroutine dclear_rst_fields(self)
               class(nek_dvector), intent(inout) :: self
            end subroutine
         end interface
      
      !-------------------------------------------------
      !-----     NEK EXTENDED REAL VECTOR TYPE     -----
      !-------------------------------------------------
      
         type, extends(abstract_vector_rdp), public :: nek_ext_dvector
            real(dp), allocatable :: vx(:, :, :, :), vy(:, :, :, :), vz(:, :, :, :)   ! (lx1,ly1,lz1,lelv)
            real(dp), allocatable :: pr(:, :, :, :)                                   ! (lx2,ly2,lz2,lelv)
            real(dp), allocatable :: theta(:, :, :, :, :)                             ! (lx1,ly1,lz1,lelt,ldimt)
            real(dp) :: T = 0.0_dp
            type(nek_ext_rst_storage), allocatable, private :: rst
         contains
            private
            ! required basic type-bound procedures
            procedure, pass(self), public :: zero => nek_ext_dzero
            procedure, pass(self), public :: rand => nek_ext_drand
            procedure, pass(self), public :: scal => nek_ext_dscal
            procedure, pass(self), public :: axpby => nek_ext_daxpby
            procedure, pass(self), public :: dot => nek_ext_ddot
            procedure, pass(self), public :: get_size => nek_ext_dsize
            procedure, pass(self), public :: init_like => nek_ext_dinit_like
            ! memory management
            procedure, pass(self), public :: init => nek_ext_dinit
            procedure, pass(self), public :: free => nek_ext_dfree
            procedure, pass(self), public :: swap => nek_ext_dswap
            ! restart fields
            procedure, pass(self), public :: save_rst => ext_dsave_rst
            procedure, pass(self), public :: get_rst => ext_dget_rst
            procedure, pass(self), public :: has_rst_storage => ext_dhas_rst_storage
            procedure, pass(self), public :: has_rst_fields => ext_dhas_rst_fields
            procedure, pass(self), public :: clear_rst_fields => ext_dclear_rst_fields
         end type nek_ext_dvector
      
         interface
            module subroutine nek_ext_dzero(self)
               class(nek_ext_dvector), intent(inout) :: self
            end subroutine
      
            module subroutine nek_ext_drand(self, ifnorm)
               class(nek_ext_dvector), intent(inout) :: self
               logical, optional, intent(in) :: ifnorm
            end subroutine
      
            module subroutine nek_ext_dscal(self, alpha)
               class(nek_ext_dvector), intent(inout) :: self
               real(dp), intent(in) :: alpha
            end subroutine
      
            module subroutine nek_ext_daxpby(alpha, vec, beta, self)
               class(nek_ext_dvector), intent(inout) :: self
               real(dp), intent(in) :: alpha
               class(abstract_vector_rdp), intent(in) :: vec
               real(dp), intent(in) :: beta
            end subroutine
      
            real(dp) module function nek_ext_ddot(self, vec) result(alpha)
               class(nek_ext_dvector), intent(in) :: self
               class(abstract_vector_rdp), intent(in) :: vec
            end function
      
            integer pure module function nek_ext_dsize(self) result(n)
               class(nek_ext_dvector), intent(in) :: self
            end function

            module subroutine nek_ext_dinit_like(self, mold)
               class(nek_ext_dvector), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: mold
            end subroutine

            module subroutine nek_ext_dinit(self, use_rst)
               class(nek_ext_dvector), intent(inout) :: self
               logical, optional, intent(in) :: use_rst
            end subroutine
      
            module subroutine nek_ext_dfree(self)
               class(nek_ext_dvector), intent(inout) :: self
            end subroutine

            module subroutine nek_ext_dswap(self, other)
               class(nek_ext_dvector), intent(inout) :: self
               class(abstract_vector), intent(inout) :: other
            end subroutine
            
            module subroutine ext_dsave_rst(self, vec_rst, irst)
               class(nek_ext_dvector), intent(inout) :: self
               class(abstract_vector_rdp), intent(in) :: vec_rst
               integer, intent(in) :: irst
            end subroutine

            module subroutine ext_dget_rst(self, vec_rst, irst)
               class(nek_ext_dvector), intent(in) :: self
               class(abstract_vector_rdp), intent(inout) :: vec_rst
               integer, intent(in) :: irst
            end subroutine
            
            logical pure module function ext_dhas_rst_storage(self) result(has_rst_storage)
               class(nek_ext_dvector), intent(in) :: self
            end function
            
            logical pure module function ext_dhas_rst_fields(self) result(has_rst_fields)
               class(nek_ext_dvector), intent(in) :: self
            end function
            
            module subroutine ext_dclear_rst_fields(self)
               class(nek_ext_dvector), intent(inout) :: self
            end subroutine
         end interface
      
      !-------------------------------------------
      !-----     NEK COMPLEX VECTOR TYPE     -----
      !-------------------------------------------
      
         type, extends(abstract_vector_cdp), public :: nek_zvector
            type(nek_dvector) :: re
            type(nek_dvector) :: im
         contains
            private
            ! required basic type-bound procedures
            procedure, pass(self), public :: zero => nek_zzero
            procedure, pass(self), public :: rand => nek_zrand
            procedure, pass(self), public :: scal => nek_zscal
            procedure, pass(self), public :: axpby => nek_zaxpby
            procedure, pass(self), public :: dot => nek_zdot
            procedure, pass(self), public :: get_size => nek_zsize
            procedure, pass(self), public :: init_like => nek_zinit_like
            ! memory management
            procedure, pass(self), public :: init => nek_zinit
            procedure, pass(self), public :: free => nek_zfree
            procedure, pass(self), public :: swap => nek_zswap
            ! restart fields
            procedure, pass(self), public :: save_rst => zsave_rst
            procedure, pass(self), public :: get_rst => zget_rst
            procedure, pass(self), public :: has_rst_storage => zhas_rst_storage
            procedure, pass(self), public :: has_rst_fields => zhas_rst_fields
            procedure, pass(self), public :: clear_rst_fields => zclear_rst_fields
         end type nek_zvector
      
         interface
            module subroutine nek_zzero(self)
               class(nek_zvector), intent(inout) :: self
            end subroutine
      
            module subroutine nek_zrand(self, ifnorm)
               class(nek_zvector), intent(inout) :: self
               logical, optional, intent(in) :: ifnorm
            end subroutine
      
            module subroutine nek_zscal(self, alpha)
               class(nek_zvector), intent(inout) :: self
               complex(dp), intent(in) :: alpha
            end subroutine
      
            module subroutine nek_zaxpby(alpha, vec, beta, self)
               class(nek_zvector), intent(inout) :: self
               complex(dp), intent(in) :: alpha
               class(abstract_vector_cdp), intent(in) :: vec
               complex(dp), intent(in) :: beta
            end subroutine
      
            complex(dp) module function nek_zdot(self, vec) result(alpha)
               class(nek_zvector), intent(in) :: self
               class(abstract_vector_cdp), intent(in) :: vec
            end function
      
            integer pure module function nek_zsize(self) result(n)
               class(nek_zvector), intent(in) :: self
            end function

            module subroutine nek_zinit_like(self, mold)
               class(nek_zvector), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: mold
            end subroutine

            module subroutine nek_zinit(self, use_rst)
               class(nek_zvector), intent(inout) :: self
               logical, optional, intent(in) :: use_rst
            end subroutine
            
            module subroutine nek_zfree(self)
               class(nek_zvector), intent(inout) :: self
            end subroutine
            
            module subroutine nek_zswap(self, other)
               class(nek_zvector), intent(inout) :: self
               class(abstract_vector), intent(inout) :: other
            end subroutine
            
            module subroutine zsave_rst(self, vec_rst, irst)
               class(nek_zvector), intent(inout) :: self
               class(abstract_vector_cdp), intent(in) :: vec_rst
               integer, intent(in) :: irst
            end subroutine

            module subroutine zget_rst(self, vec_rst, irst)
               class(nek_zvector), intent(in) :: self
               class(abstract_vector_cdp), intent(inout) :: vec_rst
               integer, intent(in) :: irst
            end subroutine

            logical pure module function zhas_rst_storage(self) result(has_rst_storage)
               class(nek_zvector), intent(in) :: self
            end function

            logical pure module function zhas_rst_fields(self) result(has_rst_fields)
               class(nek_zvector), intent(in) :: self
            end function
            
            module subroutine zclear_rst_fields(self)
               class(nek_zvector), intent(inout) :: self
            end subroutine
         end interface

      !------------------------------------------------------------
      !-----     PRIVATE HELPERS (implemented in real_vectors) -----
      !------------------------------------------------------------
 
         interface
            module subroutine check_ready(ready, var, procedure)
               logical, intent(in) :: ready
               character(len=*), intent(in) :: var, procedure
            end subroutine
 
            module subroutine alloc_fields(vx, vy, vz, pr, theta)
               real(dp), allocatable, intent(inout) :: vx(:, :, :, :), vy(:, :, :, :), vz(:, :, :, :)
               real(dp), allocatable, intent(inout) :: pr(:, :, :, :)
               real(dp), allocatable, intent(inout) :: theta(:, :, :, :, :)
            end subroutine
 
            module subroutine free_fields(vx, vy, vz, pr, theta)
               real(dp), allocatable, intent(inout) :: vx(:, :, :, :), vy(:, :, :, :), vz(:, :, :, :)
               real(dp), allocatable, intent(inout) :: pr(:, :, :, :)
               real(dp), allocatable, intent(inout) :: theta(:, :, :, :, :)
            end subroutine
 
            module subroutine alloc_rst_arrays(rst)
               class(nek_rst_storage), intent(inout) :: rst
            end subroutine
 
            pure integer module function n_rst_d(self) result(n)
               type(nek_dvector), intent(in) :: self
            end function
 
            pure integer module function n_rst_ext(self) result(n)
               type(nek_ext_dvector), intent(in) :: self
            end function
         end interface
      
      contains
      
         real(dp) function mth_rand(ix, iy, iz, ieg, xl, fcoeff) !generate random number
            include 'INPUT'           ! IF3D
            integer ix, iy, iz, ieg
            real(dp) xl(LDIM), fcoeff(3)
            mth_rand = fcoeff(1)*(ieg + xl(1)*sin(xl(2))) + fcoeff(2)*ix*iy + fcoeff(3)*ix
            if (IF3D) mth_rand = fcoeff(1)*(ieg + xl(NDIM)*sin(mth_rand)) + fcoeff(2)*iz*ix + fcoeff(3)*iz
            mth_rand = 1.0e3_dp*sin(mth_rand)
            mth_rand = 1.0e3_dp*sin(mth_rand)
            mth_rand = cos(mth_rand)
         end function mth_rand
      
      end module neklab_vectors