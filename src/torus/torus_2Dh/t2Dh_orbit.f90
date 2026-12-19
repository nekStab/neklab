      module t2Dh_orbit
      !! Orbit files of the 2Dh package: a recorded trajectory written to disk
      !! for a later job, and read back as a trajectory that replays it.
      !!
      !! Replaces the file side of the origin's t2Dh_bf_buffer; the recording
      !! and replay are the core trajectory's (neklab_trajectory).
      !!
      !!    t2Dh_orbit_write(orbit, ...)     recorded trajectory -> files
      !!    t2Dh_orbit_trajectory%attach     files -> trajectory (replay only)
      !!    t2Dh_write_fields                any set of (u_Z, u_R, u_phi)
      !!                                     records (temporal Fourier
      !!                                     coefficients, t2Dh_tfft_run)
      !!
      !!--------------------------------------------------------------------
      !! FILES  (<p> = one-character prefix, 'n' by default; <base> =
      !!         '2d'//session by default, e.g. n2dtorus2Dh001.fld)
      !!--------------------------------------------------------------------
      !!
      !!    <p><base>NNN.fld   chunks of at most orbit_lbuf = 1000 snapshots
      !!    <p><base>.dt       time-step history: k, t_{k-1}, dt_k
      !!    <p><base>.t2Dh     sidecar: nsteps, nchunk, period, omega and the
      !!                       forcing (native one-sided convention, tagged)
      !!
      !! Snapshot k is the state ENTERING step k, u(t_{k-1}), k = 1 .. N, and
      !! dt(k) the step it took, so sum(dt) = T. u(T) is not stored: on a
      !! periodic orbit it is u(0), and the trajectory read back from the files
      !! returns state 1 for state N+1 (the origin's mod(k,n)+1).
      !!
      !! Chunk format: byte-identical to the helix 2D format (fileversion '1')
      !! and to the origin's buffer, so the Python suite (read_2d_data.py /
      !! write_2d_data.py) reads the files unchanged:
      !!
      !!   [116 B]  ascii header  '#1tf <wdsize> (lx1, ly1 = ..) (nelf = ..)
      !!                           (time = ..) (nsave, lbuf = ..)'
      !!   [  4 B]  real*4 endian test pattern (6.54321)
      !!   [ int ]  lx1, ly1, nelf
      !!   [ flt ]  time
      !!   [ int ]  nsave, lbuf
      !!   [ int ]  elmap(nelf)        global element number of each written el.
      !!   [ flt ]  dt(nsave)
      !!   [ flt ]  x(lx1,ly1,nelf)
      !!   [ flt ]  y(lx1,ly1,nelf)
      !!   repeated nsave times:
      !!   [ flt ]  vx(lx1,ly1,nelf)   u_Z
      !!   [ flt ]  vy(lx1,ly1,nelf)   u_R
      !!   [ flt ]  vz(lx1,ly1,nelf)   u_phi = t(:,1)   (the streamwise component)
      !!
      !! Full wdsize precision (the Jacobian consumes this base flow). Serial
      !! IO through nid 0; the element map makes the files portable across a
      !! change in the number of ranks. Pressure is not stored. 'th' instead of
      !! 'tf' in the header marks a half (symmetric) cross-section.
      !!
      !! Ported from the origin's t2Dh_bf_buffer / t2Dh_bf_buffer_io
      !! (2026-12-18). The writer and reader are the origin's, with the module
      !! state of the buffer replaced by arguments.
         use stdlib_optval, only: optval
         use stdlib_sorting, only: sort_index
         use LightKrylov, only: dp
         use neklab_logging, only: nek_log_message, nek_log_information, nek_log_warning,
     &                             nek_log_debug, nek_stop_error
         use neklab_trajectory, only: nek_trajectory
         use neklab_timing, only: neklab_timer_start, neklab_timer_stop, t_bf_write, t_bf_read
         implicit none
         include "SIZE"
         include "TOTAL"
         include "RESTART"
      !! RESTART supplies if_byte_sw, used by the reader.
         private
         character(len=*), parameter, private :: this_module = 't2Dh_orbit'

         integer, parameter, public :: orbit_lbuf = 1000
      !! Snapshots per chunk file (the origin's lbuf).
         integer, parameter, private :: sidecar_convention = 2
      !! Fourier convention of the dpds in the sidecar. Must equal
      !! neklab_t2Dh's t2Dh_fourier_convention.

         public :: t2Dh_orbit_write, t2Dh_orbit_base, t2Dh_orbit_fname
         public :: t2Dh_read_sidecar, t2Dh_write_fields

      !--------------------------------------------------------------------
      !-----     TRAJECTORY READ FROM ORBIT FILES                     -----
      !--------------------------------------------------------------------

         type, extends(nek_trajectory), public :: t2Dh_orbit_trajectory
      !! Replay-only trajectory backed by the orbit files: attach, then
      !! replay_start / install / replay_end as for any trajectory. At most one
      !! chunk is resident. Cannot record.
            character(len=1) :: prefix = 'n'
            character(len=132) :: base = ' '
            integer :: nchunk = 0
            integer, private :: ichunk = 0
      !! Chunk currently resident (0: none).
            integer, private :: nres = 0
      !! Snapshots in the resident chunk.
            real(dp), allocatable, private :: buf(:, :, :)
      !! (nbf, 3, orbit_lbuf): u_Z, u_R, u_phi.
         contains
            private
            procedure, pass(self), public :: attach => orbit_attach
            procedure, pass(self), public :: rec_init => orbit_rec_init
            procedure, pass(self), public :: rec_sample => orbit_rec_sample
            procedure, pass(self), public :: rec_close => orbit_rec_close
            procedure, pass(self), public :: state_at => orbit_state_at
            procedure, pass(self), public :: release => orbit_release
            procedure, pass(self), public :: outpost => orbit_outpost
         end type t2Dh_orbit_trajectory

      contains

      !====================================================================
      !     NAMES
      !====================================================================

         function t2Dh_orbit_base(base) result(b)
      !! The file stem: base if given and not blank, else '2d'//session.
            character(len=*), optional, intent(in) :: base
            character(len=132) :: b
            b = '2d'//trim(session)
            if (present(base)) then
               if (len_trim(base) > 0) b = base
            end if
         end function t2Dh_orbit_base

         function t2Dh_orbit_fname(prefix, base, ichunk) result(fname)
      !! '<prefix><base>NNN.fld', e.g. 'n2dtorus2Dh001.fld'.
            character(len=1), intent(in) :: prefix
            character(len=*), intent(in) :: base
            integer, intent(in) :: ichunk
            character(len=132) :: fname
            fname = ' '
            write (fname, '(A,A,I3.3,A)') prefix, trim(base), ichunk, '.fld'
         end function t2Dh_orbit_fname

      !====================================================================
      !     WRITE A RECORDED ORBIT
      !====================================================================

         subroutine t2Dh_orbit_write(orbit, prefix, base, dpds, nf, omega)
      !! Write the recorded trajectory orbit (states 1..N, the time steps) as
      !! chunk files, the .dt history and the .t2Dh sidecar. Overwrites an
      !! earlier set with the same prefix and base. Collective.
            class(nek_trajectory), intent(inout) :: orbit
            character(len=1), optional, intent(in) :: prefix
      !! Default 'n'.
            character(len=*), optional, intent(in) :: base
      !! Default '2d'//session.
            real(dp), dimension(:), optional, intent(in) :: dpds
            integer, optional, intent(in) :: nf
            real(dp), optional, intent(in) :: omega
      !! Forcing (nf native coefficients) and angular frequency for the sidecar.
      !! Without them the sidecar carries nf = 0.
      ! internal
            character(len=*), parameter :: this_procedure = 't2Dh_orbit_write'
            character(len=256) :: msg
            character(len=132) :: b, fname
            character(len=1) :: p
            real(dp), allocatable :: fx(:, :), fy(:, :), fs(:, :), dtv(:)
            integer :: n, nbf, nchunk, c, k0, nc, j, k
            real(dp) :: tlast

            p = optval(prefix, 'n')
            b = t2Dh_orbit_base(base)
            if (.not. orbit%is_ready) call nek_stop_error('Nothing recorded to write.',
     &         this_module, this_procedure)
            call check_layout(orbit, this_procedure)
            n = orbit%nsteps()
            nbf = lx1*ly1*lz1*nelv
            nchunk = (n - 1)/orbit_lbuf + 1
            nc = min(n, orbit_lbuf)
            allocate (fx(nbf, nc), fy(nbf, nc), fs(nbf, nc), dtv(nc))

            call neklab_timer_start(t_bf_write)
            do c = 1, nchunk
               k0 = (c - 1)*orbit_lbuf
               nc = min(orbit_lbuf, n - k0)
               do j = 1, nc
                  k = k0 + j
                  call orbit%state_at(k, orbit%grid%get_t(k - 1), orbit%work)
                  call unpack_state(orbit, orbit%work, fx(:, j), fy(:, j), fs(:, j))
                  dtv(j) = orbit%grid%get_dt(k)
               end do
               tlast = orbit%grid%get_t(k0 + nc)
               fname = t2Dh_orbit_fname(p, b, c)
               call write_2d_file(fname, nc, orbit_lbuf, tlast, dtv, fx, fy, fs)
               write (msg, '(A,A,I5,A)') trim(fname), ': ', nc, ' snapshots'
               call nek_log_information(msg, this_module, this_procedure)
            end do
            call neklab_timer_stop(t_bf_write)
            deallocate (fx, fy, fs, dtv)

            call write_dt_file(orbit, p, b, nchunk)
            call write_sidecar(p, b, n, nchunk, orbit%get_period(), dpds, nf, omega)
            write (msg, '(A,I0,A,I0,A,A,A)') 'Orbit written: ', n, ' steps in ', nchunk,
     &         ' file(s) ', trim(t2Dh_orbit_fname(p, b, 1)), ' ...'
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine t2Dh_orbit_write

         subroutine write_dt_file(orbit, p, b, nchunk)
      !! <p><b>.dt: one line per step, k, t_{k-1}, dt_k (as the origin).
            class(nek_trajectory), intent(in) :: orbit
            character(len=1), intent(in) :: p
            character(len=*), intent(in) :: b
            integer, intent(in) :: nchunk
            character(len=132) :: fname
            integer :: iunit, k, ios
            if (nid /= 0) return
            fname = ' '
            write (fname, '(A,A,A)') p, trim(b), '.dt'
            open (newunit=iunit, file=trim(fname), status='replace', action='write', iostat=ios)
            if (ios /= 0) then
               call nek_log_warning('Could not open '//trim(fname), this_module, 'write_dt_file')
               return
            end if
            write (iunit, '(A)') '# neklab baseflow buffer time-step history'
            write (iunit, '(A,I0,A,I0,A,I0,A,E24.16)') '# nsteps = ', orbit%nsteps(),
     &         '   nchunk = ', nchunk, '   lbuf = ', orbit_lbuf, '   T = ', orbit%grid%duration()
            write (iunit, '(A)') '# snapshot k of the chunk files is the state at t_{k-1}'
            write (iunit, '(A)') '#      k                  t_{k-1}                     dt_k'
            do k = 1, orbit%nsteps()
               write (iunit, '(I8,2(1X,E24.16))') k, orbit%grid%get_t(k - 1), orbit%grid%get_dt(k)
            end do
            close (iunit)
            call nek_log_information('Time-step history written to '//trim(fname),
     &         this_module, 'write_dt_file')
         end subroutine write_dt_file

         subroutine write_sidecar(p, b, nsteps_, nchunk, period, dpds, nf, omega)
      !! <p><b>.t2Dh, same keys as the origin's bf_write_t2Dh.
            character(len=1), intent(in) :: p
            character(len=*), intent(in) :: b
            integer, intent(in) :: nsteps_, nchunk
            real(dp), intent(in) :: period
            real(dp), dimension(:), optional, intent(in) :: dpds
            integer, optional, intent(in) :: nf
            real(dp), optional, intent(in) :: omega
            character(len=132) :: fname
            integer :: iunit, i, nf_
            if (nid /= 0) return
            nf_ = 0
            if (present(nf) .and. present(dpds)) nf_ = min(nf, size(dpds))
            fname = ' '
            write (fname, '(A,A,A)') p, trim(b), '.t2Dh'
            open (newunit=iunit, file=trim(fname), status='replace', action='write')
            write (iunit, '(A)') '# neklab baseflow buffer t2Dh state'
            write (iunit, '(A,I0)') 'convention = ', sidecar_convention
            write (iunit, '(A,I0)') 'nf     = ', nf_
            write (iunit, '(A,I0)') 'nsteps = ', nsteps_
            write (iunit, '(A,I0)') 'nchunk = ', nchunk
            write (iunit, '(A,I0)') 'lbuf   = ', orbit_lbuf
            write (iunit, '(A,E24.16)') 'omega  = ', optval(omega, 0.0_dp)
            write (iunit, '(A,E24.16)') 'period = ', period
            if (nf_ > 0) then
               write (iunit, '(A,*(1X,E24.16))') 'dpds   =', (dpds(i), i=1, nf_)
            else
               write (iunit, '(A)') 'dpds   ='
            end if
            close (iunit)
            call nek_log_information('Control state written to '//trim(fname),
     &         this_module, 'write_sidecar')
         end subroutine write_sidecar

      !====================================================================
      !     SIDECAR
      !====================================================================

         subroutine t2Dh_read_sidecar(prefix, base, nsteps_, nchunk, period, ierr,
     &                                dpds, nf, omega)
      !! Read <prefix><base>.t2Dh. ierr = 1: missing, 2: dpds too short. Stops
      !! on a sidecar without (or with another) Fourier convention tag.
            character(len=1), intent(in) :: prefix
            character(len=*), intent(in) :: base
            integer, intent(out) :: nsteps_, nchunk
            real(dp), intent(out) :: period
            integer, intent(out) :: ierr
            real(dp), dimension(:), optional, intent(out) :: dpds
            integer, optional, intent(out) :: nf
            real(dp), optional, intent(out) :: omega
      ! internal
            character(len=*), parameter :: this_procedure = 't2Dh_read_sidecar'
            character(len=132) :: fname
            character(len=1024) :: line
            real(dp) :: omega_
            real(dp), allocatable :: d(:)
            integer :: iunit, i, ipos, iconv, nf_
            logical :: exists
            nsteps_ = 0; nchunk = 0; period = 0.0_dp; omega_ = 0.0_dp; nf_ = 0; ierr = 0; iconv = 0
            allocate (d(256)); d = 0.0_dp
            fname = ' '
            write (fname, '(A,A,A)') prefix, trim(base), '.t2Dh'
            if (nid == 0) then
               inquire (file=trim(fname), exist=exists)
               if (.not. exists) then
                  ierr = 1
               else
                  open (newunit=iunit, file=trim(fname), status='old', action='read')
                  do
                     read (iunit, '(A)', end=100) line
                     ipos = index(line, '=')
                     if (ipos == 0 .or. line(1:1) == '#') cycle
                     if (index(line, 'nf') > 0 .and. index(line, 'nchunk') == 0) read (line(ipos + 1:), *) nf_
                     if (index(line, 'nsteps') > 0) read (line(ipos + 1:), *) nsteps_
                     if (index(line, 'nchunk') > 0) read (line(ipos + 1:), *) nchunk
                     if (index(line, 'omega') > 0) read (line(ipos + 1:), *) omega_
                     if (index(line, 'period') > 0) read (line(ipos + 1:), *) period
                     if (index(line, 'convention') > 0) read (line(ipos + 1:), *) iconv
                  end do
100               rewind (iunit)
                  if (nf_ > size(d)) ierr = 2
                  if (iconv /= sidecar_convention) ierr = 3
                  if (ierr == 0 .and. nf_ > 0) then
                     do
                        read (iunit, '(A)', end=200) line
                        ipos = index(line, '=')
                        if (ipos == 0 .or. index(line, 'dpds') == 0) cycle
                        read (line(ipos + 1:), *) (d(i), i=1, nf_)
                     end do
                  end if
200               close (iunit)
               end if
            end if
            call bcast(ierr, isize)
            if (ierr == 3) then
               call nek_stop_error(trim(fname)//' has no Fourier convention tag (old sidecar): '//
     &            'its dpds harmonics are twice the present values. Old sidecars are not supported.',
     &            this_module, this_procedure)
            end if
            if (ierr /= 0) return
            call bcast(nf_, isize)
            call bcast(nsteps_, isize)
            call bcast(nchunk, isize)
            call bcast(omega_, wdsize)
            call bcast(period, wdsize)
            call bcast(d, size(d)*wdsize)
            if (present(nf)) nf = nf_
            if (present(omega)) omega = omega_
            if (present(dpds)) then
               if (size(dpds) < nf_) then
                  ierr = 2
                  return
               end if
               dpds = 0.0_dp
               dpds(1:nf_) = d(1:nf_)
            end if
         end subroutine t2Dh_read_sidecar

      !====================================================================
      !     TRAJECTORY READ FROM FILES
      !====================================================================

         subroutine orbit_attach(self, prefix, base)
      !! Read the sidecar and the time steps of the orbit <prefix><base>, and
      !! make it replayable. Call once the mesh is set up. Collective.
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            character(len=1), optional, intent(in) :: prefix
      !! Default 'n'.
            character(len=*), optional, intent(in) :: base
      !! Default '2d'//session.
      ! internal
            character(len=*), parameter :: this_procedure = 'orbit_attach'
            character(len=256) :: msg
            real(dp), allocatable :: dtv(:)
            real(dp) :: period
            integer :: n, nchunk, ierr, c, nread, j, nbf

            call self%init_base('orbit_files', scalars=[1])
            call check_layout(self, this_procedure)
            self%prefix = optval(prefix, 'n')
            self%base = t2Dh_orbit_base(base)
            call t2Dh_read_sidecar(self%prefix, self%base, n, nchunk, period, ierr)
            if (ierr /= 0 .or. n < 1 .or. nchunk < 1 .or. period <= 0.0_dp) then
               call nek_stop_error('Could not read the orbit '//self%prefix//trim(self%base)//
     &            ': the .t2Dh sidecar is missing or incomplete. Write the orbit first '//
     &            '(unsteady_flowrate_newton does).', this_module, this_procedure)
            end if
            if (nchunk /= (n - 1)/orbit_lbuf + 1) then
               write (msg, '(A,I0,A,I0,A)') 'Sidecar: ', n, ' steps in ', nchunk,
     &            ' chunks does not match 1000 snapshots per chunk.'
               call nek_stop_error(msg, this_module, this_procedure)
            end if

      ! The time grid, from the dt section of each chunk file.
            nbf = lx1*ly1*lz1*nelv
            if (allocated(self%buf)) deallocate (self%buf)
            allocate (self%buf(nbf, 3, orbit_lbuf))
            allocate (dtv(orbit_lbuf))
            call self%grid%reset()
            call neklab_timer_start(t_bf_read)
            do c = 1, nchunk
               call read_2d_file(t2Dh_orbit_fname(self%prefix, self%base, c), nread, dtv,
     &                           self%buf, dt_only=.true.)
               if (nread /= min(orbit_lbuf, n - (c - 1)*orbit_lbuf)) then
                  write (msg, '(A,A,I0,A)') trim(t2Dh_orbit_fname(self%prefix, self%base, c)),
     &               ': ', nread, ' snapshots, inconsistent with the sidecar.'
                  call nek_stop_error(msg, this_module, this_procedure)
               end if
               do j = 1, nread
                  call self%grid%push(dtv(j))
               end do
            end do
            call neklab_timer_stop(t_bf_read)
            deallocate (dtv)
            call self%grid%close(period)

            self%period = period
            self%nchunk = nchunk
            self%ichunk = 0
            self%nres = 0
            self%nstates = n + 1
            self%recording = .false.
            self%pending = .false.
            self%is_ready = .true.
            write (msg, '(A,A,A,I0,A,I0,A,ES15.8)') 'Orbit ', self%prefix//trim(self%base),
     &         ' attached: ', n, ' steps in ', nchunk, ' file(s), T = ', period
            call nek_log_message(msg, this_module, this_procedure)
         end subroutine orbit_attach

         subroutine orbit_state_at(self, k, tk, state)
      !! State k = u(t_{k-1}); state N+1 is state 1 (periodic orbit).
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(out) :: state
            character(len=*), parameter :: this_procedure = 'orbit_state_at'
            character(len=256) :: msg
            real(dp), allocatable :: dtv(:)
            integer :: kk, c, j, n
            n = self%nstates - 1
            kk = k
            if (kk == n + 1) kk = 1
            if (kk < 1 .or. kk > n) then
               write (msg, '(A,I0,A,I0,A)') 'State ', k, ' outside [1, ', n + 1, '].'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            c = (kk - 1)/orbit_lbuf + 1
            j = kk - (c - 1)*orbit_lbuf
            if (c /= self%ichunk) then
               allocate (dtv(orbit_lbuf))
               call neklab_timer_start(t_bf_read)
               call read_2d_file(t2Dh_orbit_fname(self%prefix, self%base, c), self%nres, dtv, self%buf)
               call neklab_timer_stop(t_bf_read)
               deallocate (dtv)
               self%ichunk = c
            end if
            call pack_state(self, self%buf(:, 1, j), self%buf(:, 2, j), self%buf(:, 3, j), state)
            if (tk < 0.0_dp) continue
         end subroutine orbit_state_at

         subroutine orbit_release(self)
      !! Free the resident chunk. The files are kept.
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            if (allocated(self%buf)) deallocate (self%buf)
            self%ichunk = 0
            self%nres = 0
         end subroutine orbit_release

         subroutine orbit_outpost(self, prefix)
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: prefix
            call nek_log_message('Orbit files '//self%prefix//trim(self%base)//
     &         'NNN.fld hold this trajectory; nothing written for '//trim(prefix)//'.',
     &         this_module, 'orbit_outpost')
         end subroutine orbit_outpost

         subroutine orbit_rec_init(self, nsteps_est)
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            integer, intent(in) :: nsteps_est
            call read_only('orbit_rec_init')
            if (nsteps_est < 0) self%nres = 0
         end subroutine orbit_rec_init

         subroutine orbit_rec_sample(self, k, tk, state)
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(in) :: state
            call read_only('orbit_rec_sample')
            if (k < 0 .and. tk < 0.0_dp .and. size(state) < 0) self%nres = 0
         end subroutine orbit_rec_sample

         subroutine orbit_rec_close(self)
            class(t2Dh_orbit_trajectory), intent(inout) :: self
            call read_only('orbit_rec_close')
            self%nres = 0
         end subroutine orbit_rec_close

         subroutine read_only(caller)
            character(len=*), intent(in) :: caller
            call nek_stop_error('An orbit read from files cannot record: record with a '//
     &         'snapshot trajectory and write it with t2Dh_orbit_write.', this_module, caller)
         end subroutine read_only

      !====================================================================
      !     STATE LAYOUT (vx, vy, t1)
      !====================================================================

         subroutine check_layout(traj, caller)
      !! The orbit files hold (vx, vy, t(:,1)) of a 2D mesh with one element
      !! set: the 2Dh layout of nek_field_set.
            class(nek_trajectory), intent(in) :: traj
            character(len=*), intent(in) :: caller
            integer :: nbf
            logical :: ok
            nbf = lx1*ly1*lz1*nelv
            ok = .not. if3d .and. traj%fields%nvel == 2 .and. traj%fields%ncomp == 3
            if (ok) ok = size(traj%fields%scalars) == 1
            if (ok) ok = traj%fields%scalars(1) == 1
            if (ok) ok = all(traj%fields%lens(1:3) == nbf)
            if (.not. ok) call nek_stop_error('Orbit files need a 2D trajectory of (vx, vy, t1) '//
     &         'on the velocity mesh (2Dh: scalars = [1], no conjugate heat transfer).',
     &         this_module, caller)
         end subroutine check_layout

         subroutine unpack_state(traj, state, fx, fy, fs)
            class(nek_trajectory), intent(in) :: traj
            real(dp), dimension(:), intent(in) :: state
            real(dp), dimension(:), intent(out) :: fx, fy, fs
            associate (o => traj%fields%offs, l => traj%fields%lens)
               fx = state(o(1) + 1:o(1) + l(1))
               fy = state(o(2) + 1:o(2) + l(2))
               fs = state(o(3) + 1:o(3) + l(3))
            end associate
         end subroutine unpack_state

         subroutine pack_state(traj, fx, fy, fs, state)
            class(nek_trajectory), intent(in) :: traj
            real(dp), dimension(:), intent(in) :: fx, fy, fs
            real(dp), dimension(:), intent(out) :: state
            associate (o => traj%fields%offs, l => traj%fields%lens)
               state(o(1) + 1:o(1) + l(1)) = fx
               state(o(2) + 1:o(2) + l(2)) = fy
               state(o(3) + 1:o(3) + l(3)) = fs
            end associate
         end subroutine pack_state

      !====================================================================
      !     FIELD RECORDS (temporal Fourier coefficients)
      !====================================================================

         subroutine t2Dh_write_fields(fname, nrec, tval, tags, fx, fy, fs)
      !! Write nrec (u_Z, u_R, u_phi) records in the chunk format. tags(1:nrec)
      !! go into the dt slot, tval into the header time, nrec into 'lbuf'.
            character(len=132), intent(in) :: fname
            integer, intent(in) :: nrec
            real(dp), intent(in) :: tval
            real(dp), dimension(:), intent(in) :: tags
            real(dp), dimension(:, :), intent(in) :: fx, fy, fs
      !! (>= nbf, >= nrec) each.
            character(len=*), parameter :: this_procedure = 't2Dh_write_fields'
            integer :: nbf
            nbf = lx1*ly1*lz1*nelv
            if (nrec < 1) call nek_stop_error('Nothing to write (nrec < 1).', this_module, this_procedure)
            if (size(tags) < nrec .or. size(fx, 2) < nrec .or. size(fy, 2) < nrec
     &          .or. size(fs, 2) < nrec) then
               call nek_stop_error('Record arrays shorter than nrec.', this_module, this_procedure)
            end if
            if (size(fx, 1) < nbf .or. size(fy, 1) < nbf .or. size(fs, 1) < nbf) then
               call nek_stop_error('Record arrays shorter than the local field.',
     &            this_module, this_procedure)
            end if
            call neklab_timer_start(t_bf_write)
            call nek_log_debug('Write 2D fields -> '//trim(fname), this_module, this_procedure)
            call write_2d_file(fname, nrec, nrec, tval, tags, fx, fy, fs)
            call neklab_timer_stop(t_bf_write)
         end subroutine t2Dh_write_fields

      !====================================================================
      !     BINARY WRITER (origin write_2d_file)
      !====================================================================

         subroutine write_2d_file(fname, nrec, nbuf_hdr, tval, dtv, fx, fy, fs)
      !! The one writer. nrec = 0 writes the mesh only.
            character(len=132), intent(in) :: fname
            integer, intent(in) :: nrec
            integer, intent(in) :: nbuf_hdr
      !! Value written in the header's 'lbuf' slot.
            real(dp), intent(in) :: tval
            real(dp), dimension(:), intent(in) :: dtv
            real(dp), dimension(:, :), intent(in) :: fx, fy, fs
      ! internal
            character(len=*), parameter :: this_procedure = 'write_2d_file'
            integer, allocatable :: ngown(:), elmap(:)
            integer :: ierr, itmp, i, ip, iseg, i_own, nrec_, nbuf_, nelf
            integer :: wdsl, isl, nbf
            integer :: isend(lelv)
            real(dp) :: tval_
            real(dp), allocatable :: x2d(:), y2d(:)
            character(len=256) :: msg
            character(len=1024) :: head, ftm
            character(len=2) :: id
            character(len=1), parameter :: fileversion = '1'
            real*4 :: test
            parameter(test=6.54321)

            wdsl = wdsize/4
            isl = isize/4
            nrec_ = nrec
            nbuf_ = nbuf_hdr
            tval_ = tval
            nelf = nelgv
            nbf = lx1*ly1*lz1*nelv

            ierr = 0
            if (nid == 0) call byte_open(fname, ierr)
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error opening '//trim(fname), this_module, this_procedure)

      ! --- header
            if (nid == 0) then
               ftm = "('#',A1,A2,1x,i1,1x,'(lx1, ly1 =',2i9,') (nelf =',i9,"//
     &               "') (time =',e17.9,') (nsave, lbuf =', 2i9,')')"
               id = merge('th', 'tf', is_symmetric())
               write (head, ftm) fileversion, id, wdsize, lx1, ly1, nelf, tval_, nrec_, nbuf_
               call byte_write(head, 116/4, ierr)
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error writing header in '//trim(fname), this_module, this_procedure)

      ! --- endian test pattern and metadata
            if (nid == 0) then
               call byte_write(test, 1, ierr)
               call byte_write(lx1, isl, ierr)
               call byte_write(ly1, isl, ierr)
               call byte_write(nelf, isl, ierr)
               call byte_write(tval_, wdsl, ierr)
               call byte_write(nrec_, isl, ierr)
               call byte_write(nbuf_, isl, ierr)
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error writing metadata in '//trim(fname), this_module, this_procedure)

      ! --- element counts and the global element map
            allocate (ngown(np)); call izero(ngown, np)
            allocate (elmap(nelf)); call izero(elmap, nelf)

            iseg = 0
            if (nid == 0) then
               ngown(1) = nelv
               do i = 1, nelv
                  elmap(i) = lglel(i)
               end do
               iseg = nelv
               do ip = 1, np - 1
                  call csend(ip, itmp, isize, ip, 0)            ! hand shake
                  call crecv(ip, i_own, isize)                  ! element count
                  ngown(ip + 1) = i_own
                  call crecv(ip, isend(:i_own), i_own*isize)    ! global numbers
                  elmap(iseg + 1:iseg + i_own) = isend(:i_own)
                  iseg = iseg + i_own
               end do
               call byte_write(elmap, nelf*isl, ierr)
               if (nrec_ > 0) call byte_write(dtv(:nrec_), nrec_*wdsl, ierr)
            else
               call crecv(nid, itmp, isize)                     ! hand shake
               call csend(nid, nelv, isize, 0, 0)               ! element count
               do i = 1, nelv
                  isend(i) = lglel(i)
               end do
               call csend(nid, isend(:nelv), nelv*isize, 0, 0)  ! global numbers
            end if
            call bcast(iseg, isize)
            if (iseg /= nelf) then
               write (msg, '(A,I0,A,I0)') 'Element count mismatch: gathered ', iseg, ' of ', nelf
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            call bcast(ngown, np*isize)

      ! --- coordinates
            allocate (x2d(nbf), y2d(nbf))
            call copy(x2d, xm1, nbf)
            call copy(y2d, ym1, nbf)
            call gather_and_write(x2d, ngown)
            call gather_and_write(y2d, ngown)
            deallocate (x2d, y2d)

      ! --- fields, one record at a time
            do i = 1, nrec_
               call gather_and_write(fx(:, i), ngown)
               call gather_and_write(fy(:, i), ngown)
               call gather_and_write(fs(:, i), ngown)
            end do

            if (nid == 0) call byte_close(ierr)
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error closing '//trim(fname), this_module, this_procedure)

            deallocate (ngown, elmap)
         end subroutine write_2d_file

      !====================================================================
      !     BINARY READER (origin bf_read_chunk)
      !====================================================================

         subroutine read_2d_file(fname, nread, dtv, buf, dt_only)
      !! Read a chunk file: the time steps into dtv and (unless dt_only) the
      !! snapshots into buf(:, 1:3, 1:nread). nid 0 reads and broadcasts; each
      !! rank extracts its own elements through the global element map. The
      !! discretisation and the mesh are checked against the running case.
            character(len=132), intent(in) :: fname
            integer, intent(out) :: nread
            real(dp), dimension(:), intent(inout) :: dtv
            real(dp), dimension(:, :, :), intent(inout) :: buf
            logical, optional, intent(in) :: dt_only
      ! internal
            character(len=*), parameter :: this_procedure = 'read_2d_file'
            integer :: ierr, hdrsize, nelf
            real*4 :: test_pattern
            integer :: nxr, nyr, nelfr, nsaver, lbufr, wdsizr
            integer :: wdsl, isl, nxy, i, ie, ieg, iel, length
            integer, allocatable :: elmap(:), gmap_index(:)
            real(dp), allocatable :: fdata(:, :, :, :)
            real(dp), allocatable :: xr(:, :, :), yr(:, :, :)
            real(dp) :: timer(1), xyavg, xyavgr
            real(dp), parameter :: mesh_tol = 1.0e-8_dp
            character(len=132) :: hdr
            character(len=256) :: msg
            character(len=4) :: sdummy
            logical, external :: if_byte_swap_test
            integer, external :: iglsum

            hdrsize = 116
            nxy = lx1*ly1
            isl = isize/4
            nread = 0
            nelf = nelgv
            call nekgsync()

            allocate (elmap(nelf)); call izero(elmap, nelf)
            allocate (gmap_index(nelf)); call izero(gmap_index, nelf)

            ierr = 0
            wdsizr = wdsize
            if (nid == 0) call byte_open(fname, ierr)
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error opening '//trim(fname), this_module, this_procedure)

      ! --- header and metadata
            if (nid == 0) then
               call blank(hdr, hdrsize)
               call byte_read(hdr, hdrsize/4, ierr)
               if (ierr == 0) then
                  call byte_read(test_pattern, 1, ierr)
                  if_byte_sw = if_byte_swap_test(test_pattern, ierr)
               end if
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error reading header from '//trim(fname), this_module, this_procedure)

            if (nid == 0) then
               read (hdr, *) sdummy, wdsizr
               wdsl = wdsizr/4
               call byte_read(nxr, isl, ierr)
               call byte_read(nyr, isl, ierr)
               call byte_read(nelfr, isl, ierr)
               call byte_read(timer, wdsl, ierr)
               call byte_read(nsaver, isl, ierr)
               call byte_read(lbufr, isl, ierr)
               if (if_byte_sw) then
                  call byte_reverse(nxr, 1, ierr)
                  call byte_reverse(nyr, 1, ierr)
                  call byte_reverse(nelfr, 1, ierr)
                  call byte_reverse(nsaver, 1, ierr)
                  call byte_reverse(lbufr, 1, ierr)
                  call reverse_real(timer(1), 1, wdsizr, ierr)
               end if
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error reading metadata from '//trim(fname), this_module, this_procedure)
            call bcast(nxr, isize); call bcast(nyr, isize); call bcast(nelfr, isize)
            call bcast(nsaver, isize); call bcast(lbufr, isize); call bcast(wdsizr, isize)

      ! --- consistency of the discretisation
            if (wdsizr /= wdsize) then
               write (msg, '(A,I0,A,I0)') 'Word size mismatch: file ', wdsizr, ', run ', wdsize
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            wdsl = wdsize/4
            if (nxr /= lx1 .or. nyr /= ly1) then
               write (msg, '(A,2(1X,I0),A,2(1X,I0))') 'Polynomial order mismatch: file', nxr, nyr, ', run', lx1, ly1
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (nelfr /= nelf) then
               write (msg, '(A,I0,A,I0)') 'Element count mismatch: file ', nelfr, ', run ', nelf
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            if (nsaver > size(dtv) .or. nsaver > size(buf, 3)) then
               write (msg, '(A,I0,A,I0)') 'File holds ', nsaver, ' snapshots, room for ', size(buf, 3)
               call nek_stop_error(msg, this_module, this_procedure)
            end if

      ! --- element map and time steps
            dtv = 0.0_dp
            if (nid == 0) then
               call byte_read(elmap, nelf*isl, ierr)
               if (if_byte_sw) call byte_reverse(elmap, nelf, ierr)
               if (nsaver > 0) then
                  call byte_read(dtv, nsaver*wdsl, ierr)
                  if (if_byte_sw) call reverse_real(dtv, nsaver, wdsize, ierr)
               end if
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error reading element map from '//trim(fname), this_module, this_procedure)
            call bcast(elmap, nelf*isize)
            call bcast(dtv, size(dtv)*wdsize)
            nread = nsaver
            if (optval(dt_only, .false.)) then
               if (nid == 0) call byte_close(ierr)
               deallocate (elmap, gmap_index)
               return
            end if

      ! Position of global element ieg within the file is gmap_index(ieg).
            call sort_index(elmap, gmap_index)

      ! --- coordinates: read and verify against the running mesh
            length = nxy*nelf
            allocate (xr(lx1, ly1, nelf)); allocate (yr(lx1, ly1, nelf))
            if (nid == 0) then
               call byte_read(xr, length*wdsl, ierr)
               if (if_byte_sw) call reverse_real(xr, length, wdsize, ierr)
               call byte_read(yr, length*wdsl, ierr)
               if (if_byte_sw) call reverse_real(yr, length, wdsize, ierr)
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error reading coordinates from '//trim(fname), this_module, this_procedure)
            call bcast(xr, length*wdsize)
            call bcast(yr, length*wdsize)

            ierr = 0
            do ie = 1, nelv
               ieg = lglel(ie)
               iel = gmap_index(ieg)
               xyavg = sum(xm1(:, :, 1, ie)) + sum(ym1(:, :, 1, ie))
               xyavgr = sum(xr(:, :, iel)) + sum(yr(:, :, iel))
               if (abs(xyavg - xyavgr) > mesh_tol*max(1.0_dp, abs(xyavg))) ierr = ierr + 1
            end do
            ierr = iglsum(ierr, 1)
            if (ierr > 0) then
               write (msg, '(A,I0,A,A)') 'Mesh mismatch on ', ierr, ' element(s) in ', trim(fname)
               call nek_stop_error(msg, this_module, this_procedure)
            end if

      ! --- fields, one snapshot at a time
            length = 3*nxy*nelf
            allocate (fdata(lx1, ly1, nelf, 3)); call rzero(fdata, length)
            do i = 1, nsaver
               if (nid == 0) then
                  call byte_read(fdata, length*wdsl, ierr)
                  if (if_byte_sw) call reverse_real(fdata, length, wdsize, ierr)
               end if
               call bcast(ierr, isize)
               if (ierr /= 0) call nek_stop_error('Error reading snapshot data', this_module, this_procedure)
               call bcast(fdata, length*wdsize)
               do ie = 1, nelv
                  ieg = lglel(ie)
                  iel = gmap_index(ieg)
                  call copy(buf(1 + (ie - 1)*nxy, 1, i), fdata(1, 1, iel, 1), nxy)
                  call copy(buf(1 + (ie - 1)*nxy, 2, i), fdata(1, 1, iel, 2), nxy)
                  call copy(buf(1 + (ie - 1)*nxy, 3, i), fdata(1, 1, iel, 3), nxy)
               end do
            end do

            if (nid == 0) call byte_close(ierr)
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error closing '//trim(fname), this_module, this_procedure)

            write (msg, '(A,I0,A,A)') 'Read ', nread, ' snapshots from ', trim(fname)
            call nek_log_debug(msg, this_module, this_procedure)
            deallocate (elmap, gmap_index, xr, yr, fdata)
         end subroutine read_2d_file

      !====================================================================
      !     HELPERS
      !====================================================================

         logical function is_symmetric() result(yes)
      !! Half cross-section: any 'SYM' boundary (as the origin's bf_init).
            integer :: nsym, ie, iface
            integer, external :: iglsum
            nsym = 0
            do ie = 1, nelv
               do iface = 1, 2*ndim
                  if (cbc(iface, ie, 1) == 'SYM') nsym = nsym + 1
               end do
            end do
            yes = iglsum(nsym, 1) > 0
         end function is_symmetric

         subroutine reverse_real(buf, nwords, wds, ierr)
      !! Endian-swap nwords reals of width wds bytes (byte_reverse8 for real*8:
      !! byte_reverse works on 4-byte words).
            real(dp), intent(inout) :: buf(*)
            integer, intent(in) :: nwords, wds
            integer, intent(inout) :: ierr
            if (wds == 8) then
               call byte_reverse8(buf, nwords, ierr)
            else
               call byte_reverse(buf, nwords, ierr)
            end if
         end subroutine reverse_real

         subroutine gather_and_write(fld, ngown)
      !! Ships every rank's elements to nid 0, which appends them in rank
      !! order; the element map written earlier records the ordering.
            real(dp), intent(in) :: fld(:)
            integer, intent(in) :: ngown(:)
            integer :: nxy, idum, wdsl, length, ierr, ip
            real(dp) :: rtmp(lx1*ly1*lelv)
            nxy = lx1*ly1
            wdsl = wdsize/4
            ierr = 0
            if (nid == 0) then
               length = nxy*ngown(1)
               call byte_write(fld, length*wdsl, ierr)
               do ip = 1, np - 1
                  length = nxy*ngown(ip + 1)
                  call csend(ip, idum, isize, ip, 0)         ! hand shake
                  call crecv2(ip, rtmp, length*wdsize, ip)
                  call byte_write(rtmp, length*wdsl, ierr)
               end do
            else
               call crecv2(nid, idum, isize, 0)              ! hand shake
               length = nxy*ngown(nid + 1)
               call csend(nid, fld, length*wdsize, 0, 0)
            end if
            call bcast(ierr, isize)
            if (ierr /= 0) call nek_stop_error('Error writing field data', this_module, 'gather_and_write')
         end subroutine gather_and_write

      end module t2Dh_orbit
