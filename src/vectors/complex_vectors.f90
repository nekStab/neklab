      submodule(neklab_vectors) complex_vectors
      ! All storage lives in re and im (nek_dvector). Every routine calls the
      ! nek_d* module procedures directly on the components: type-bound calls on
      ! components (self%re%zero()) trigger a gfortran ICE.
         implicit none
      contains

      !-----------------------------------------
      !-----     MEMORY MANAGEMENT         -----
      !-----------------------------------------

         module procedure nek_zinit
         call nek_dinit(self%re, use_rst)
         call nek_dinit(self%im, use_rst)
         self%is_initialized = .true.
         end procedure

         module procedure nek_zinit_like
         select type (mold)
         type is (nek_zvector)
            call nek_dinit_like(self%re, mold%re)
            call nek_dinit_like(self%im, mold%im)
            self%is_initialized = .true.
         class default
            call type_error('mold','nek_zvector','IN',this_module,'nek_zinit_like')
         end select
         end procedure

         module procedure nek_zfree
         call nek_dfree(self%re)
         call nek_dfree(self%im)
         self%is_initialized = .false.
         end procedure

         module procedure nek_zswap
         logical :: flag
         select type (other)
         type is (nek_zvector)
            call nek_dswap(self%re, other%re)
            call nek_dswap(self%im, other%im)
            flag = self%is_initialized; self%is_initialized = other%is_initialized; other%is_initialized = flag
            flag = self%owns_data;      self%owns_data      = other%owns_data;      other%owns_data      = flag
         class default
            call type_error('other','nek_zvector','INOUT',this_module,'nek_zswap')
         end select
         end procedure
      
      !-----------------------------------------
      !-----     TYPE-BOUND PROCEDURES     -----
      !-----------------------------------------
      
         module procedure nek_zzero
         call nek_dzero(self%re)
         call nek_dzero(self%im)
         end procedure
      
         module procedure nek_zrand
         real(dp) :: alpha
         call nek_drand(self%re); call nek_drand(self%im)
         if (optval(ifnorm, .false.)) then
            alpha = self%norm(); call self%scal(one_cdp/alpha)
         end if
         end procedure
      
         module procedure nek_zscal
      ! (a + ib)(re + i im) = (a re - b im) + i (a im + b re)
         type(nek_dvector), allocatable :: tmp
         if (alpha%im == 0.0_dp) then
            call nek_dscal(self%re, alpha%re)
            call nek_dscal(self%im, alpha%re)
            return
         end if
      ! one real temporary holding the old real part
         allocate(tmp)
         call nek_dinit_like(tmp, self%re)
         call nek_daxpby(1.0_dp, self%re, 0.0_dp, tmp)
         call nek_daxpby(-alpha%im, self%im, alpha%re, self%re)   ! re = a re - b im
         call nek_daxpby( alpha%im, tmp,     alpha%re, self%im)   ! im = a im + b re_old
         call nek_dfree(tmp)
         deallocate(tmp)
         end procedure
      
         module procedure nek_zaxpby
         select type (vec)
         type is (nek_zvector)
            if (beta == zero_cdp) then
      ! LightKrylov contract: self is never read when beta = 0.
               call nek_daxpby( alpha%re, vec%re, 0.0_dp, self%re)
               call nek_daxpby(-alpha%im, vec%im, 1.0_dp, self%re)
               call nek_daxpby( alpha%re, vec%im, 0.0_dp, self%im)
               call nek_daxpby( alpha%im, vec%re, 1.0_dp, self%im)
            else
      ! self = beta*self, then self += alpha*vec component-wise: no scratch vector.
               call nek_zscal(self, beta)
               call nek_daxpby( alpha%re, vec%re, 1.0_dp, self%re)
               call nek_daxpby(-alpha%im, vec%im, 1.0_dp, self%re)
               call nek_daxpby( alpha%re, vec%im, 1.0_dp, self%im)
               call nek_daxpby( alpha%im, vec%re, 1.0_dp, self%im)
            end if
         class default
            call type_error('vec','nek_zvector','IN',this_module,'nek_zaxpby')
         end select
         end procedure
      
         module procedure nek_zdot
         real(dp) :: alpha_r, alpha_i
         select type (vec)
         type is (nek_zvector)
            alpha_r = nek_ddot(self%re, vec%re) + nek_ddot(self%im, vec%im)
            alpha_i = nek_ddot(self%re, vec%im) - nek_ddot(self%im, vec%re)
            alpha = cmplx(alpha_r, alpha_i, dp)
         class default
            call type_error('vec','nek_zvector','IN',this_module,'nek_zdot')
         end select
         end procedure
      
         module procedure nek_zsize
         integer :: lvn, lpn, m
         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv
         n = 2*lvn + lpn
         if (if3d) n = n + lvn
         if (ifto) n = n + lvn
         if (ldimt > 1) then
            do m = 2, ldimt
               if (ifpsco(m - 1)) n = n + lvn
            end do
         end if
         end procedure

      !-----------------------------------------
      !-----     RESTART FIELDS            -----
      !-----------------------------------------

         module procedure zsave_rst
         select type (vec_rst)
         type is (nek_zvector)
            call dsave_rst(self%re, vec_rst%re, irst)
            call dsave_rst(self%im, vec_rst%im, irst)
         class default
            call type_error('vec_rst','nek_zvector','IN', this_module, 'zsave_rst')
         end select
         end procedure
   
         module procedure zget_rst
         select type (vec_rst)
         type is (nek_zvector)
            call dget_rst(self%re, vec_rst%re, irst)
            call dget_rst(self%im, vec_rst%im, irst)
         class default
            call type_error('vec_rst','nek_zvector','OUT',this_module, 'zget_rst')
         end select
         end procedure

         module procedure zhas_rst_storage
         has_rst_storage = allocated(self%re%rst) .and. allocated(self%im%rst)
         end procedure
         
         module procedure zhas_rst_fields
         has_rst_fields = n_rst(self%re) > 0 .and. n_rst(self%im) > 0
         end procedure

         module procedure zclear_rst_fields
         call dclear_rst_fields(self%re)
         call dclear_rst_fields(self%im)
         end procedure
      
      end submodule