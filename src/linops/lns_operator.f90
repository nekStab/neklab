      submodule(neklab_linops) lns_operator
      !! Linearised Navier-Stokes operator A = P L P (velocity only, PN-PN-2).
      !!
      !! Discrete form (B: mass, K: stiffness, Q: dssum, M: Dirichlet mask,
      !! D: divergence, E = D (rho B)^-1 D^T):
      !!
      !!   w  = -K_mu u - rho C u                      (weak, element-local)
      !!   f  = (rho B)^-1 M Q w                       (opbinv: point values)
      !!   Pf = f + (rho B)^-1 D^T p,  E p = -D f      (copy of incomprn, no bd/dt)
      !!
      !! P is self-adjoint in the B-weighted inner product of nek_dvector%dot,
      !! hence (P L P)^+ = P L^+ P.
         implicit none

         logical :: dealias_rx_ready = .false.
      !! Geometric factors of the dealiasing mesh (set_dealias_rx) computed?

      contains

      !------------------------------------------
      !-----     TYPE-BOUND PROCEDURES      -----
      !------------------------------------------

         module procedure init_LNS
         character(len=*), parameter :: this_procedure = 'init_LNS'
         logical :: silent_
         silent_ = optval(silent, .false.)
         if (ifsplit) call nek_stop_error('LNS_linop needs PN-PN-2 (lx2 = lx1-2).', this_module, this_procedure)
         associate (opts => self%opts, m => this_module, p => this_procedure)
         ! base flow
            if (present(bf)) then
               self%baseflow = bf
               call log_setting('baseflow norm', self%baseflow%norm(), SRC_USR, m, p)
            end if

         ! tolerance of the pressure solve in the projections
            call set_option('pressure tol', opts%ptol, param(21), SRC_PAR, m, p, ptol)

         ! operator: P L P (default) or P (nu lap) P
            call set_option('include convection', opts%include_convection, .true., SRC_DEFAULT, m, p, include_convection)
            call set_option('project input', opts%project_input, .true., SRC_DEFAULT, m, p, project_input)

            if (.not. silent_) call nek_log_information('LNS operator A = P L P ready', m, p)
            opts%is_set = .true.
         end associate
         end procedure

         module procedure LNS_matvec
         character(len=*), parameter :: this_procedure = 'LNS_matvec'
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

      ! Apply P L P; vec_in is not modified, the pressure goes to vec_out%pr.
               call vec_out%zero()
               associate (opts => self%opts, bf => self%baseflow)
               call lns_apply(vec_out%vx, vec_out%vy, vec_out%vz, vec_out%pr,
     &                        vec_in%vx,  vec_in%vy,  vec_in%vz,
     &                        bf%vx,      bf%vy,      bf%vz,
     &                        trans         = .false.,
     &                        ifadv         = opts%include_convection,
     &                        project_input = opts%project_input,
     &                        ptol          = opts%ptol)
               end associate

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure

         module procedure LNS_rmatvec
         character(len=*), parameter :: this_procedure = 'LNS_rmatvec'
         if (.not. self%opts%is_set) call nek_stop_error('Operator used uninitialized.', this_module, this_procedure)
         select type (vec_in)
         type is (nek_dvector)
            select type (vec_out)
            type is (nek_dvector)

      ! Apply P L+ P (continuous adjoint); vec_in is not modified.
               call vec_out%zero()
               associate (opts => self%opts, bf => self%baseflow)
               call lns_apply(vec_out%vx, vec_out%vy, vec_out%vz, vec_out%pr,
     &                        vec_in%vx,  vec_in%vy,  vec_in%vz,
     &                        bf%vx,      bf%vy,      bf%vz,
     &                        trans         = .true.,
     &                        ifadv         = opts%include_convection,
     &                        project_input = opts%project_input,
     &                        ptol          = opts%ptol)
               end associate

            class default
               call type_error('vec_out','nek_dvector','OUT',this_module, this_procedure)
            end select
         class default
            call type_error('vec_in','nek_dvector','IN',this_module, this_procedure)
         end select
         end procedure

      !----------------------------
      !-----     KERNELS      -----
      !----------------------------

         module procedure lns_apply
         character(len=*), parameter :: this_procedure = 'lns_apply'
         real(dp), allocatable :: px(:), py(:), pz(:)
         real(dp), allocatable :: wx(:), wy(:), wz(:)
         real(dp), allocatable :: cx(:), cy(:), cz(:)
         real(dp), allocatable :: h2inv(:), pdum(:)
         logical :: transpose, if_advection, project_input_
         integer :: n, ifield_save

         transpose    = optval(trans, .false.)
         if_advection = optval(ifadv, .true.)
         project_input_ = optval(project_input, .true.)

         n = lx1*ly1*lz1*nelv
         ifield_save = ifield
         ifield = 1

         allocate (px(lv), py(lv), pz(lv), source=0.0_dp)
         allocate (wx(lv), wy(lv), wz(lv), source=0.0_dp)
         allocate (h2inv(lv), source=1.0_dp)
         allocate (pdum(lp), source=0.0_dp)
         fx = 0.0_dp; fy = 0.0_dp; fz = 0.0_dp; pp = 0.0_dp

      ! Work on a copy: the input is never modified. Homogeneous Dirichlet mask.
         call opcopy(px, py, pz, ux, uy, uz)
         call opmask(px, py, pz)
         if (project_input_) call lns_project_div_free(px, py, pz, pdum, ptol)

      ! Diffusion, weak: w = -K_mu u
         call log_debug('diffusion', this_module, this_procedure)
         call lns_diffusion(wx, wy, wz, px, py, pz)

      ! Convection, weak: w = w - rho C u
         if (if_advection) then
            call log_debug('advection', this_module, this_procedure)
            allocate (cx(lv), cy(lv), cz(lv), source=0.0_dp)
            call lns_advection(cx, cy, cz, px, py, pz, bx, by, bz, trans=transpose)
            call col2(cx, vtrans, n)
            call col2(cy, vtrans, n)
            if (if3d) call col2(cz, vtrans, n)
            call opsub2(wx, wy, wz, cx, cy, cz)
         end if

      ! Point values: f = (rho B)^-1 M Q w   (opbinv masks and dssums w in place)
         call invers2(h2inv, vtrans, n)
         call opbinv(fx, fy, fz, wx, wy, wz, h2inv)

      ! Output projection; its pressure is the perturbation pressure.
         call log_debug('project output', this_module, this_procedure)
         call lns_project_div_free(fx, fy, fz, pp, ptol)

         if (.not. if3d) fz = 0.0_dp
         ifield = ifield_save
         end procedure

         module procedure lns_project_div_free
      !! Same steps as Nek5000's incomprn, without the bd(1)/dt scaling (it cancels),
      !! without usrdiv and without the residual projection history (ifprjp), so a
      !! call does not touch the state of the time-stepper.
         character(len=*), parameter :: this_procedure = 'lns_project_div_free'
         real(dp), allocatable :: h1(:), h2(:), h2inv(:)
         real(dp), allocatable :: w1(:), w2(:), w3(:), dv1(:), dv2(:), dv3(:)
         real(dp), allocatable :: pcorr(:)
         real(dp) :: p21_save, tolps_save, tolpdf_save
         integer :: n1, n2, ifield_save, istep_save

         if (ifsplit) call nek_stop_error('lns_project_div_free needs PN-PN-2.', this_module, this_procedure)
         n1 = lx1*ly1*lz1*nelv
         n2 = lx2*ly2*lz2*nelv
         ifield_save = ifield
         ifield = 1

         allocate (h1(lv), h2(lv), h2inv(lv), source=0.0_dp)
         allocate (w1(lv), w2(lv), w3(lv), source=0.0_dp)
         allocate (dv1(lv), dv2(lv), dv3(lv), source=0.0_dp)
         allocate (pcorr(lp), source=0.0_dp)
         pp = 0.0_dp

         call rzero(h1, n1)
         call copy(h2, vtrans, n1)
         call invers2(h2inv, h2, n1)

      ! rhs = -D u, orthogonal to the pressure null space (closed domains)
         call opdiv(pcorr, ux, uy, uz)
         call chsign(pcorr, n2)
         call ortho(pcorr)

      ! E p = -D u with Nek's preconditioned solver; tolerance set for this solve only.
      ! We pretend to be at step 1 so GMRES does not loosen the tolerance...
         p21_save = param(21)
         tolps_save = tolps
         tolpdf_save = tolpdf
         if (present(ptol)) then
            if (ptol /= 0.0_dp) then
               param(21) = ptol
               tolps = abs(ptol)
               tolpdf = abs(ptol)
            end if
         end if
         istep_save = istep
         if (istep == 0) istep = 1
         call esolver(pcorr, h1, h2, h2inv, 1)
         istep = istep_save
         param(21) = p21_save
         tolps = tolps_save
         tolpdf = tolpdf_save

      ! u <- u + (rho B)^-1 D^T p
         call opgradt(w1, w2, w3, pcorr)
         call opbinv(dv1, dv2, dv3, w1, w2, w3, h2inv)
         call opadd2(ux, uy, uz, dv1, dv2, dv3)

         call copy(pp, pcorr, n2)
         ifield = ifield_save
         end procedure

         module procedure lns_diffusion
      !! -K_mu u with Nek's own operator (axhelm, or axhmsf with the stress formulation).
         real(dp), allocatable :: h1(:), h2(:)
         integer :: n, ifield_save
         n = lx1*ly1*lz1*nelv
         allocate (h1(lv), h2(lv), source=0.0_dp)
         fx = 0.0_dp; fy = 0.0_dp; fz = 0.0_dp
         ifield_save = ifield
         ifield = 1
         call copy(h1, vdiff, n)
         call ophx(fx, fy, fz, ux, uy, uz, h1, h2)
         call chsign(fx, n)
         call chsign(fy, n)
         call chsign(fz, n)
         if (.not. if3d) fz = 0.0_dp
         ifield = ifield_save
         end procedure

         module procedure lns_advection
      !! Dealiased (convect_new) with an explicit convecting field: does not
      !! depend on vx/vy/vz, ifpert or the cached vxd.
         real(dp), allocatable :: tx(:), ty(:), tz(:), gx(:), gy(:), gz(:)
         real(dp) :: un
         logical :: transpose
         integer :: n, iel, iface, ia, ix, iy, iz, idx
         integer :: kx1, kx2, ky1, ky2, kz1, kz2
         character(len=3) :: cb
         transpose = optval(trans, .false.)
         n = lx1*ly1*lz1*nelv
         allocate (tx(lv), ty(lv), tz(lv), source=0.0_dp)
         fx = 0.0_dp; fy = 0.0_dp; fz = 0.0_dp
         call ensure_dealias_rx()

      ! B (U.grad) u
         call convect_new(fx, ux, .false., bx, by, bz, .false.)
         call convect_new(fy, uy, .false., bx, by, bz, .false.)
         if (if3d) call convect_new(fz, uz, .false., bx, by, bz, .false.)

         if (.not. transpose) then
      ! + B (u.grad) U
            call convect_new(tx, bx, .false., ux, uy, uz, .false.)
            call convect_new(ty, by, .false., ux, uy, uz, .false.)
            if (if3d) call convect_new(tz, bz, .false., ux, uy, uz, .false.)
         else
      ! -B (U.grad) u + B (grad U)^T u + Gamma u,  ((grad U)^T u)_i = sum_j u_j d_i U_j
            call chsign(fx, n)
            call chsign(fy, n)
            call chsign(fz, n)
            allocate (gx(lv), gy(lv), gz(lv), source=0.0_dp)
            call gradm1(gx, gy, gz, bx)
            call col3(tx, ux, gx, n)
            call col3(ty, ux, gy, n)
            if (if3d) call col3(tz, ux, gz, n)
            call gradm1(gx, gy, gz, by)
            call addcol3(tx, uy, gx, n)
            call addcol3(ty, uy, gy, n)
            if (if3d) call addcol3(tz, uy, gz, n)
            if (if3d) then
               call gradm1(gx, gy, gz, bz)
               call addcol3(tx, uz, gx, n)
               call addcol3(ty, uz, gy, n)
               call addcol3(tz, uz, gz, n)
            end if
            call col2(tx, bm1, n)
            call col2(ty, bm1, n)
            if (if3d) call col2(tz, bm1, n)

      ! + Gamma u: boundary term of the integration by parts on O/o/ON/on faces,
      ! Gamma = int_face (U.n) phi_i phi_j. lns_apply subtracts this operator, so
      ! the adjoint gets -(U.n) u at the outflow: the Robin condition of Nek's
      ! adjoint solver (bc_out_adj in perturb.f, added there to h2).
            do iel = 1, nelv
            do iface = 1, 2*ldim
               cb = cbc(iface, iel, 1)
               if (cb == 'O  ' .or. cb == 'o  ' .or. cb == 'ON ' .or. cb == 'on ') then
                  call facind(kx1, kx2, ky1, ky2, kz1, kz2, lx1, ly1, lz1, iface)
                  ia = 0
                  do iz = kz1, kz2
                  do iy = ky1, ky2
                  do ix = kx1, kx2
                     ia  = ia + 1
                     idx = ix + lx1*(iy-1) + lx1*ly1*(iz-1) + lxyz*(iel-1)
                     un  = unx(ia,1,iface,iel)*bx(idx) + uny(ia,1,iface,iel)*by(idx)
                     if (if3d) un = un + unz(ia,1,iface,iel)*bz(idx)
                     tx(idx) = tx(idx) + area(ia,1,iface,iel)*un*ux(idx)
                     ty(idx) = ty(idx) + area(ia,1,iface,iel)*un*uy(idx)
                     if (if3d) tz(idx) = tz(idx) + area(ia,1,iface,iel)*un*uz(idx)
                  end do
                  end do
                  end do
               end if
            end do
            end do
         end if
         call opadd2(fx, fy, fz, tx, ty, tz)
         if (.not. if3d) fz = 0.0_dp
         end procedure

      !------------------------------------------------
      !-----     HELPERS (private to submodule)   -----
      !------------------------------------------------

         subroutine ensure_dealias_rx()
      !! convect_new needs the geometric factors of the dealiasing mesh. They are
      !! normally set during the first time step; force them when the operator is
      !! used before any step (e.g. unit tests in the istep == 0 block).
         logical :: ifgeom_save
         if (dealias_rx_ready .and. .not. ifmvbd) return
         ifgeom_save = ifgeom
         ifgeom = .true.
         call set_dealias_rx
         ifgeom = ifgeom_save
         dealias_rx_ready = .true.
         end subroutine ensure_dealias_rx

      end submodule lns_operator