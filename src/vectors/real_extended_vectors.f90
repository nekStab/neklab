      submodule(neklab_vectors) real_extended_vectors
         implicit none
      contains

      !-----------------------------------------
      !-----     MEMORY MANAGEMENT         -----
      !-----------------------------------------

         module procedure nek_ext_dinit
      ! Allocate the fields (Nek layout) and set them to zero.
      ! use_rst = .true. also allocates the restart storage (lorder-1 levels).
         call alloc_fields(self%vx, self%vy, self%vz, self%pr, self%theta)
         if (optval(use_rst, .false.)) then
            if (.not. allocated(self%rst)) allocate(self%rst)
            call alloc_rst_arrays(self%rst)
         else
            if (allocated(self%rst)) deallocate(self%rst)
         end if
         self%is_initialized = .true.
         call nek_ext_dzero(self)
         end procedure

         module procedure nek_ext_dinit_like
      ! Same layout as mold (fields + restart storage). Contents undefined.
      ! Idempotent and cheap: LightKrylov calls it on every solver call.
         select type (mold)
         type is (nek_ext_dvector)
            call check_ready(allocated(mold%vx), 'mold', 'nek_ext_dinit_like')
            call alloc_fields(self%vx, self%vy, self%vz, self%pr, self%theta)
            if (allocated(mold%rst)) then
               if (.not. allocated(self%rst)) allocate(self%rst)
               call alloc_rst_arrays(self%rst)
            else
               if (allocated(self%rst)) deallocate(self%rst)
            end if
            self%is_initialized = .true.
         class default
            call type_error('mold','nek_ext_dvector','IN',this_module,'nek_ext_dinit_like')
         end select
         end procedure

         module procedure nek_ext_dfree
      ! Release all storage. Idempotent.
         call free_fields(self%vx, self%vy, self%vz, self%pr, self%theta)
         if (allocated(self%rst)) deallocate(self%rst)
         self%is_initialized = .false.
         end procedure

         module procedure nek_ext_dswap
      ! Exchange the storage of two vectors without copying (move_alloc).
         type(nek_ext_dvector), allocatable :: tmp
         logical :: flag
         real(dp) :: t_
         select type (other)
         type is (nek_ext_dvector)
            allocate(tmp)
            call move_alloc(self%vx, tmp%vx);    call move_alloc(other%vx, self%vx);    call move_alloc(tmp%vx, other%vx)
            call move_alloc(self%vy, tmp%vy);    call move_alloc(other%vy, self%vy);    call move_alloc(tmp%vy, other%vy)
            call move_alloc(self%vz, tmp%vz);    call move_alloc(other%vz, self%vz);    call move_alloc(tmp%vz, other%vz)
            call move_alloc(self%pr, tmp%pr);    call move_alloc(other%pr, self%pr);    call move_alloc(tmp%pr, other%pr)
            call move_alloc(self%theta, tmp%theta); call move_alloc(other%theta, self%theta); call move_alloc(tmp%theta, other%theta)
            call move_alloc(self%rst, tmp%rst);  call move_alloc(other%rst, self%rst);  call move_alloc(tmp%rst, other%rst)
            deallocate(tmp)
            t_ = self%T; self%T = other%T; other%T = t_
            flag = self%is_initialized; self%is_initialized = other%is_initialized; other%is_initialized = flag
            flag = self%owns_data;      self%owns_data      = other%owns_data;      other%owns_data      = flag
         class default
            call type_error('other','nek_ext_dvector','INOUT',this_module,'nek_ext_dswap')
         end select
         end procedure
      
      !-----------------------------------------
      !-----     TYPE-BOUND PROCEDURES     -----
      !-----------------------------------------

         module procedure nek_ext_dzero
      ! Fields to zero, restart history emptied (storage kept).
         call check_ready(allocated(self%vx), 'self', 'nek_ext_dzero')
         self%vx = 0.0_dp
         self%vy = 0.0_dp
         self%vz = 0.0_dp
         self%pr = 0.0_dp
         self%theta = 0.0_dp
         self%T = 0.0_dp
         if (allocated(self%rst)) self%rst%nrst = 0
         end procedure
      
         module procedure nek_ext_drand
         logical :: normalize
         integer :: ix, iy, iz, iel, ieg, m, lvn, ltn
         integer :: iface, kx1, kx2, ky1, ky2, kz1, kz2
         real(dp) :: xl(ldim), fcoeff(3), alpha
         call check_ready(allocated(self%vx), 'self', 'nek_ext_drand')
         normalize = optval(ifnorm, .false.)
      
         lvn = nx1*ny1*nz1*nelv
         ltn = nx1*ny1*nz1*nelt
         ifield = 1 ! for bcdirvc

         do iel = 1, nelv
         do iz = 1, lz1
         do iy = 1, ly1
         do ix = 1, lx1
            ieg = lglel(iel)
            xl(1) = xm1(ix, iy, iz, iel)
            xl(2) = ym1(ix, iy, iz, iel)
            if (if3d) xl(3) = zm1(ix, iy, iz, iel)
            
            call random_number(fcoeff); fcoeff = fcoeff*1.0e4_dp
            self%vx(ix, iy, iz, iel) = mth_rand(ix, iy, iz, ieg, xl, fcoeff)
            
            call random_number(fcoeff); fcoeff = fcoeff*1.0e4_dp
            self%vy(ix, iy, iz, iel) = mth_rand(ix, iy, iz, ieg, xl, fcoeff)

            if (if3d) then
               call random_number(fcoeff); fcoeff = fcoeff*1.0e4_dp
               self%vz(ix, iy, iz, iel) = mth_rand(ix, iy, iz, ieg, xl, fcoeff)
            end if

            if (ifto) then
               call random_number(fcoeff); fcoeff = fcoeff*1.0e4_dp
               self%theta(ix, iy, iz, iel, 1) = mth_rand(ix, iy, iz, ieg, xl, fcoeff)
            end if

            if (ldimt > 1) then
               do m = 2, ldimt
                  call random_number(fcoeff); fcoeff = fcoeff*1.0e4_dp
                  if (ifpsco(m - 1)) self%theta(ix, iy, iz, iel, m) = mth_rand(ix, iy, iz, ieg, xl, fcoeff)
               end do
            end if

         end do
         end do
         end do
         end do
      
      ! Face averaging.
         call opdssum(self%vx, self%vy, self%vz)
         call opcolv(self%vx, self%vy, self%vz, vmult)
         if (ifto) call dsavg(self%theta(:, :, :, :, 1))
         if (ldimt > 1) then
            do m = 2, ldimt
               if (ifpsco(m - 1)) call dsavg(self%theta(:, :, :, :, m))
            end do
         end if

      ! Homogeneous Dirichlet conditions
         call col2(self%vx, v1mask, lvn)
         call col2(self%vy, v2mask, lvn)
         if (if3d) call col2(self%vz, v3mask, lvn)
         if (ifto) call col2(self%theta(:, :, :, :, 1), tmask(1, 1, 1, 1, 1), ltn)
         if (ldimt > 1) then
            do m = 2, ldimt
               if (ifpsco(m - 1)) call col2(self%theta(:, :, :, :, m), tmask(1, 1, 1, 1, m), ltn)
            end do
         end if

      ! 2Dh (axisymmetric with swirl)
         if (ifto .and. ifaxis .and. ifaziv) then
         do iel = 1, nelv
         do iface = 1, 2*ndim
            select case (cbc(iface, iel, 1))
            case ('W  ', 'v  ', 'V  ', 'vl ', 'VL ', 'mv ', 'MV ')
               call facind(kx1, kx2, ky1, ky2, kz1, kz2, lx1, ly1, lz1, iface)
               do iz = kz1, kz2
               do iy = ky1, ky2
               do ix = kx1, kx2
                  self%theta(ix, iy, iz, iel, 1) = 0.0_dp
               end do
               end do
               end do
            end select
         end do
         end do
         end if

         call random_number(self%T)
         call bcast(self%T, wdsize)
         
      ! clear restart fields if present (before scal, which also scales them)
         if (allocated(self%rst)) self%rst%nrst = 0
      ! clear pressure
         self%pr   = 0.0_dp     ! pressure is not a dynamic variable
         
         if (normalize) then
            alpha = self%norm()
            call self%scal(1.0_dp/alpha)
         end if
         end procedure

         module procedure nek_ext_dscal
         integer :: irst, m, lvn, lpn
         call check_ready(allocated(self%vx), 'self', 'nek_ext_dscal')

         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv

         call           cmult(self%vx,                   alpha, lvn)
         call           cmult(self%vy,                   alpha, lvn)
         if (if3d) call cmult(self%vz,                   alpha, lvn)
         call           cmult(self%pr,                   alpha, lpn)
         if (ifto) call cmult(self%theta(:, :, :, :, 1), alpha, lvn)
         if (ldimt > 1) then
            do m = 2, ldimt
               if (ifpsco(m - 1)) then
                  call  cmult(self%theta(:, :, :, :, m), alpha, lvn)
               end if
            end do
         end if

         self%T = alpha*self%T

         do irst = 1, n_rst(self)
            self%rst%T(irst) = alpha*self%rst%T(irst)
            call           cmult(self%rst%vx(:, irst),       alpha, lvn)
            call           cmult(self%rst%vy(:, irst),       alpha, lvn)
            if (if3d) call cmult(self%rst%vz(:, irst),       alpha, lvn)
            call           cmult(self%rst%pr(:, irst),       alpha, lpn)
            if (ifto) call cmult(self%rst%theta(:, irst, 1), alpha, lvn)
            if (ldimt > 1) then
               do m = 2, ldimt
                  if (ifpsco(m - 1)) then
                     call  cmult(self%rst%theta(:, irst, m), alpha, lvn)
                  end if
               end do
            end if
         end do
         end procedure

         module procedure nek_ext_daxpby
         character(len=*), parameter :: this_procedure = 'nek_ext_daxpby'
         integer :: irst, m, lvn, lpn

         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv

         select type (vec)
         type is (nek_ext_dvector)
            call check_ready(allocated(vec%vx), 'vec', this_procedure)
            call check_ready(allocated(self%vx), 'self', this_procedure)

            if (beta == 0.0_dp) then
            ! LightKrylov rule: self is never read when beta = 0.
            ! The default assign (copy) is init_like + axpby(1, from, 0).
               self%T = alpha*vec%T
               call           cmult2(self%vx,                   vec%vx,                   alpha, lvn)
               call           cmult2(self%vy,                   vec%vy,                   alpha, lvn)
               if (if3d) call cmult2(self%vz,                   vec%vz,                   alpha, lvn)
               call           cmult2(self%pr,                   vec%pr,                   alpha, lpn)
               if (ifto) call cmult2(self%theta(:, :, :, :, 1), vec%theta(:, :, :, :, 1), alpha, lvn)
               if (ldimt > 1) then
                  do m = 2, ldimt
                     if (ifpsco(m - 1)) then
                        call  cmult2(self%theta(:, :, :, :, m), vec%theta(:, :, :, :, m), alpha, lvn)
                     end if
                  end do
               end if
            else
               call nek_ext_dscal(self, beta)
               self%T = self%T + alpha*vec%T
               call           add2s2(self%vx,                   vec%vx,                   alpha, lvn)
               call           add2s2(self%vy,                   vec%vy,                   alpha, lvn)
               if (if3d) call add2s2(self%vz,                   vec%vz,                   alpha, lvn)
               call           add2s2(self%pr,                   vec%pr,                   alpha, lpn)
               if (ifto) call add2s2(self%theta(:, :, :, :, 1), vec%theta(:, :, :, :, 1), alpha, lvn)
               if (ldimt > 1) then
                  do m = 2, ldimt
                     if (ifpsco(m - 1)) then
                        call  add2s2(self%theta(:, :, :, :, m), vec%theta(:, :, :, :, m), alpha, lvn)
                     end if
                  end do
               end if
            end if

            ! restart fields: only where self has storage
            if (allocated(self%rst)) then
               if (beta == 0.0_dp) then
                  ! copy the history of vec (if it has one)
                  self%rst%nrst = n_rst(vec)
                  do irst = 1, self%rst%nrst
                     self%rst%T(irst) = alpha*vec%rst%T(irst)
                     call           cmult2(self%rst%vx(:, irst),       vec%rst%vx(:, irst),       alpha, lvn)
                     call           cmult2(self%rst%vy(:, irst),       vec%rst%vy(:, irst),       alpha, lvn)
                     if (if3d) call cmult2(self%rst%vz(:, irst),       vec%rst%vz(:, irst),       alpha, lvn)
                     call           cmult2(self%rst%pr(:, irst),       vec%rst%pr(:, irst),       alpha, lpn)
                     if (ifto) call cmult2(self%rst%theta(:, irst, 1), vec%rst%theta(:, irst, 1), alpha, lvn)
                     if (ldimt > 1) then
                        do m = 2, ldimt
                           if (ifpsco(m - 1)) then
                              call  cmult2(self%rst%theta(:, irst, m), vec%rst%theta(:, irst, m), alpha, lvn)
                           end if
                        end do
                     end if
                  end do
               else if (self%rst%nrst > 0 .and. n_rst(vec) == self%rst%nrst) then
                  ! combine histories (self%rst was already scaled by beta in nek_ext_dscal)
                  do irst = 1, self%rst%nrst
                     self%rst%T(irst) = self%rst%T(irst) + alpha*vec%rst%T(irst)
                     call           add2s2(self%rst%vx(:, irst),       vec%rst%vx(:, irst),       alpha, lvn)
                     call           add2s2(self%rst%vy(:, irst),       vec%rst%vy(:, irst),       alpha, lvn)
                     if (if3d) call add2s2(self%rst%vz(:, irst),       vec%rst%vz(:, irst),       alpha, lvn)
                     call           add2s2(self%rst%pr(:, irst),       vec%rst%pr(:, irst),       alpha, lpn)
                     if (ifto) call add2s2(self%rst%theta(:, irst, 1), vec%rst%theta(:, irst, 1), alpha, lvn)
                     if (ldimt > 1) then
                        do m = 2, ldimt
                           if (ifpsco(m - 1)) then
                              call  add2s2(self%rst%theta(:, irst, m), vec%rst%theta(:, irst, m), alpha, lvn)
                           end if
                        end do
                     end if
                  end do
               else
                  self%rst%nrst = 0      ! history of a combination is only known if all terms have it
               end if
            end if

         class default
            call type_error('vec','nek_ext_dvector','IN',this_module,this_procedure)
         end select

         end procedure

         module procedure nek_ext_ddot
         character(len=*), parameter :: this_procedure = 'nek_ext_ddot'
         real(dp), external :: glsc3
         integer :: lvn, m

         lvn = nx1*ny1*nz1*nelv

         select type (vec)
         type is (nek_ext_dvector)
            call check_ready(allocated(self%vx), 'self', this_procedure)
            call check_ready(allocated(vec%vx), 'vec', this_procedure)

            alpha =                   glsc3(self%vx,                   vec%vx,                   bm1, lvn)
            alpha =           alpha + glsc3(self%vy,                   vec%vy,                   bm1, lvn)
            if (if3d) alpha = alpha + glsc3(self%vz,                   vec%vz,                   bm1, lvn)
            if (ifto) alpha = alpha + glsc3(self%theta(:, :, :, :, 1), vec%theta(:, :, :, :, 1), bm1, lvn)
            if (ldimt > 1) then
               do m = 2, ldimt
                  if (ifpsco(m - 1)) then
                     alpha =  alpha + glsc3(self%theta(:, :, :, :, m), vec%theta(:, :, :, :, m), bm1, lvn)
                  end if
               end do
            end if

            alpha = alpha + self%T*vec%T

         class default
            call type_error('vec','nek_ext_dvector','IN',this_module,this_procedure)
         end select

         end procedure
      
         module procedure nek_ext_dsize
         integer :: lvn, lpn, m
         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv
         n = 2*lvn + lpn + 1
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

         module procedure ext_dsave_rst
         integer :: m, lvn, lpn
         character(len=*), parameter :: this_procedure = 'ext_dsave_rst'
         character(len=128) :: msg

         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv

         ! sanity checks
         if (.not. allocated(self%rst)) then
            msg = 'No restart storage: call init(use_rst=.true.) or check has_rst_storage() first.'
            call stop_error(msg, this_module, this_procedure)
         end if
         if (irst < 1 .or. irst > lrst) then
            write(msg,'(2(A,I0),A)') 'Restart level ', irst, ' out of range 1..', lrst, ' (lorder-1).'
            call stop_error(msg, this_module, this_procedure)
         end if
         write(msg,'(A,I0)') 'Saving rst fields: ', irst
         call log_debug(msg, this_module, this_procedure)

         select type (vec_rst)
         type is (nek_ext_dvector)
            call check_ready(allocated(vec_rst%vx), 'vec_rst', this_procedure)
            call           copy(self%rst%vx(:, irst),       vec_rst%vx,                   lvn)
            call           copy(self%rst%vy(:, irst),       vec_rst%vy,                   lvn)
            if (if3d) call copy(self%rst%vz(:, irst),       vec_rst%vz,                   lvn)
            call           copy(self%rst%pr(:, irst),       vec_rst%pr,                   lpn)
            if (ifto) call copy(self%rst%theta(:, irst, 1), vec_rst%theta(:, :, :, :, 1), lvn)
            if (ldimt > 1) then
               do m = 2, ldimt
                  if (ifpsco(m - 1)) then
                     call  copy(self%rst%theta(:, irst, m), vec_rst%theta(:, :, :, :, m), lvn)
                  end if
               end do
            end if
            self%rst%T(irst) = vec_rst%T
         class default
            call type_error('vec_rst','nek_ext_dvector','IN', this_module, this_procedure)
         end select

         self%rst%nrst = max(self%rst%nrst, irst)
         end procedure

         module procedure ext_dget_rst
         integer :: m, lvn, lpn
         character(len=*), parameter :: this_procedure = 'ext_dget_rst'
         character(len=128) :: msg

         lvn = nx1*ny1*nz1*nelv
         lpn = nx2*ny2*nz2*nelv

         ! sanity checks
         if (irst < 1) then
            write(msg,'(A,I0)') 'Invalid input for irst: ', irst
            call stop_error(msg, this_module, this_procedure)
         else if (irst > n_rst(self)) then
            write(msg,'(A,I0)') 'No rst field to retrieve: ', irst
            call log_warning(msg, this_module, this_procedure)
            return
         end if
         write(msg,'(A,I0)') 'Retrieving rst fields: ', irst
         call log_debug(msg, this_module, this_procedure)

         select type (vec_rst)
         type is (nek_ext_dvector)
            call check_ready(allocated(vec_rst%vx), 'vec_rst', this_procedure)
            call           copy(vec_rst%vx,                   self%rst%vx(:, irst),       lvn)
            call           copy(vec_rst%vy,                   self%rst%vy(:, irst),       lvn)
            if (if3d) call copy(vec_rst%vz,                   self%rst%vz(:, irst),       lvn)
            call           copy(vec_rst%pr,                   self%rst%pr(:, irst),       lpn)
            if (ifto) call copy(vec_rst%theta(:, :, :, :, 1), self%rst%theta(:, irst, 1), lvn)
            if (ldimt > 1) then
               do m = 2, ldimt
                  if (ifpsco(m - 1)) then
                     call  copy(vec_rst%theta(:, :, :, :, m), self%rst%theta(:, irst, m), lvn)
                  end if
               end do
            end if
            vec_rst%T = self%rst%T(irst)
         class default
            call type_error('vec_rst','nek_ext_dvector','OUT', this_module, this_procedure)
         end select
         end procedure

         module procedure ext_dhas_rst_storage
         has_rst_storage = allocated(self%rst)
         end procedure

         module procedure ext_dhas_rst_fields
         has_rst_fields = n_rst(self) > 0
         end procedure

         module procedure ext_dclear_rst_fields
      ! Empty the history, keep the storage.
         if (allocated(self%rst)) self%rst%nrst = 0
         end procedure
      
      end submodule