      module neklab_snapshots
      !! Snapshot storage of a recorded trajectory: every state, exact.
      !!
      !! MEMORY. The states live in one buffer of at most lbuf states, lbuf set
      !! by the memory budget on the most loaded rank (same on every rank). The
      !! buffer grows by doubling up to lbuf, so a short 2D trajectory takes
      !! only what it needs.
      !!
      !! DISK. A trajectory longer than lbuf states is cut into chunks of lbuf
      !! states. A full chunk is written to a scratch file per rank before the
      !! buffer is reused:
      !!
      !!    <scratch_dir>/<stem>.c<chunk>.r<rank>     raw doubles + small header
      !!
      !! When the recording closes the last chunk stays in memory (and is also
      !! written if there is more than one chunk, so every chunk can be read
      !! back). A trajectory that fits in one chunk never touches the disk.
      !! The files are scratch: tied to the number of ranks, overwritten by the
      !! next recording, deleted by clear(). They are not a restart format.
      !!
      !! DISK LIMIT. The total over all ranks is checked against disk_max_gb:
      !!    * before the run, from the expected number of steps, and
      !!    * whenever a chunk is written, from what has been written.
      !! Above the limit the run stops with a message recommending BF_FOURIER,
      !! unless ignore_disk_limit is set.
      !!
      !! REPLAY reads the chunks it needs, one resident at a time: one pass over
      !! the trajectory per matvec. The adjoint starts with the last chunk,
      !! which is the one left in memory by the recording.
         use stdlib_optval, only: optval
         use LightKrylov, only: dp
         use neklab_nek_setup, only: nek_log_message, nek_log_information,
     &                               nek_log_warning, nek_log_debug, nek_stop_error
         use neklab_trajectory
         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_snapshots'

         real(dp), parameter, public :: bf_disk_max_gb_default = 100.0_dp
      !! Default limit on the scratch files of one recording, all ranks [GB].
         integer, parameter, private :: lbuf_min = 4
         integer, parameter, private :: cap_init = 64
         integer, parameter, private :: file_magic = 20261217

         type, extends(nek_trajectory), public :: nek_snapshot_trajectory
            integer :: lbuf = 0
      !! States per chunk (memory budget).
            integer :: ichunk = 0
      !! Chunk held in buf (0: none).
            integer :: nres = 0
      !! States held in buf.
            integer :: nchunk = 0
      !! Chunks of the current recording.
            integer :: nwritten = 0
      !! Highest chunk index on disk.
            integer :: nsteps_est = 0
            real(dp) :: ntot_glob = 0.0_dp
      !! Length of one state summed over all ranks.
            real(dp) :: written_gb = 0.0_dp
      !! Written by the current recording, all ranks.
            real(dp) :: disk_max_gb = bf_disk_max_gb_default
            logical :: ignore_disk_limit = .false.
            logical :: spill_logged = .false.
            character(len=128) :: stem = 'bf'
            character(len=256) :: scratch_dir = '.'
            real(dp), allocatable :: buf(:, :)
         contains
            procedure, pass(self), public :: init => snap_init
            procedure, pass(self), public :: rec_init => snap_rec_init
            procedure, pass(self), public :: rec_sample => snap_rec_sample
            procedure, pass(self), public :: rec_close => snap_rec_close
            procedure, pass(self), public :: state_at => snap_state_at
            procedure, pass(self), public :: release => snap_release
            procedure, pass(self), public :: outpost => snap_outpost
            procedure, pass(self), public :: chunk_of => snap_chunk_of
            procedure, pass(self), public :: slot_of => snap_slot_of
            procedure, pass(self), public :: chunk_file => snap_chunk_file
            procedure, pass(self), public :: disk_gb => snap_disk_gb
         end type nek_snapshot_trajectory

      contains

      !====================================================================
      !     CONFIGURATION
      !====================================================================

         subroutine snap_init(self, scalars, mem_budget_mb, disk_max_gb, ignore_disk_limit,
     &                        scratch_dir, stem)
      !! Call once the mesh is set up.
            class(nek_snapshot_trajectory), intent(inout) :: self
            integer, dimension(:), optional, intent(in) :: scalars
      !! Scalar fields recorded with the velocity, e.g. [1] for temperature.
            real(dp), optional, intent(in) :: mem_budget_mb
      !! Memory budget per rank [MB], default bf_mem_budget_mb_default.
            real(dp), optional, intent(in) :: disk_max_gb
      !! Limit on the scratch files, all ranks [GB], default bf_disk_max_gb_default.
            logical, optional, intent(in) :: ignore_disk_limit
      !! Do not stop above disk_max_gb (default .false.).
            character(len=*), optional, intent(in) :: scratch_dir
      !! Directory of the scratch files, default the case directory.
            character(len=*), optional, intent(in) :: stem
      !! File stem, default 'bf_<session>'.
      ! internal
            character(len=*), parameter :: this_procedure = 'snap_init'
            character(len=256) :: msg
            real(dp), external :: glsum

            call self%init_base('snapshots', scalars, mem_budget_mb)
            self%lbuf = max(lbuf_min, self%budget_states())
            self%disk_max_gb = optval(disk_max_gb, bf_disk_max_gb_default)
            self%ignore_disk_limit = optval(ignore_disk_limit, .false.)
            self%scratch_dir = '.'
            if (present(scratch_dir)) then
               if (len_trim(scratch_dir) > 0) self%scratch_dir = scratch_dir
            end if
            self%stem = 'bf_'//trim(adjustl(session))
            if (len_trim(adjustl(session)) == 0) self%stem = 'bf'
            if (present(stem)) then
               if (len_trim(stem) > 0) self%stem = stem
            end if
            self%ntot_glob = glsum(real(self%fields%nloc, dp), 1)
            self%spill_logged = .false.

            write (msg, '(A,I0,A,A,A)') '   chunk: ', self%lbuf, ' states; scratch: ',
     &         trim(self%scratch_dir)//'/'//trim(self%stem), '.c*.r*'
            call nek_log_message(msg, this_module, this_procedure)
            if (self%ignore_disk_limit) then
               call nek_log_message('   disk limit: ignored', this_module, this_procedure)
            else
               write (msg, '(A,F10.1,A)') '   disk limit: ', self%disk_max_gb, ' GB (all ranks)'
               call nek_log_message(msg, this_module, this_procedure)
            end if
         end subroutine snap_init

         integer function snap_chunk_of(self, k) result(c)
            class(nek_snapshot_trajectory), intent(in) :: self
            integer, intent(in) :: k
            c = (k - 1)/self%lbuf + 1
         end function snap_chunk_of

         integer function snap_slot_of(self, k) result(j)
            class(nek_snapshot_trajectory), intent(in) :: self
            integer, intent(in) :: k
            j = k - (self%chunk_of(k) - 1)*self%lbuf
         end function snap_slot_of

         function snap_chunk_file(self, c) result(fname)
      !! Scratch file of chunk c on this rank.
            class(nek_snapshot_trajectory), intent(in) :: self
            integer, intent(in) :: c
            character(len=400) :: fname
            write (fname, '(A,A,A,A,I4.4,A,I6.6)') trim(self%scratch_dir), '/', trim(self%stem),
     &         '.c', c, '.r', nid
         end function snap_chunk_file

         real(dp) function snap_disk_gb(self, nst) result(gb)
      !! Size of nst states, all ranks [GB].
            class(nek_snapshot_trajectory), intent(in) :: self
            integer, intent(in) :: nst
            gb = 8.0_dp*self%ntot_glob*real(nst, dp)/1024.0_dp**3
         end function snap_disk_gb

      !====================================================================
      !     RECORDING
      !====================================================================

         subroutine snap_rec_init(self, nsteps_est)
            class(nek_snapshot_trajectory), intent(inout) :: self
            integer, intent(in) :: nsteps_est
      ! internal
            character(len=*), parameter :: this_procedure = 'snap_rec_init'
            character(len=256) :: msg
            integer :: cap
            real(dp) :: need

            if (self%lbuf < 1) call nek_stop_error('Snapshot storage used before its init.',
     &         this_module, this_procedure)
            call delete_files(self)
            self%nsteps_est = nsteps_est
            self%ichunk = 1
            self%nres = 0
            self%nchunk = 0
            self%written_gb = 0.0_dp

      ! First capacity: what the run needs if known, a little otherwise.
            if (nsteps_est > 0) then
               cap = min(self%lbuf, nsteps_est + 1)
            else
               cap = min(self%lbuf, cap_init)
            end if
            if (allocated(self%buf)) then
               if (size(self%buf, 1) /= self%fields%nloc .or. size(self%buf, 2) < cap) deallocate (self%buf)
            end if
            if (.not. allocated(self%buf)) allocate (self%buf(self%fields%nloc, cap))

      ! Disk: decide before the run when the length is known.
            if (nsteps_est + 1 > self%lbuf) then
               need = self%disk_gb(nsteps_est + 1)
               write (msg, '(A,I0,A,I0,A,F10.2,A)') 'Expected ', nsteps_est + 1, ' states > ',
     &            self%lbuf, ' in memory: about ', need, ' GB of scratch files (all ranks).'
               call nek_log_information(msg, this_module, this_procedure)
               call check_disk(self, need, 'expected')
            end if
         end subroutine snap_rec_init

         subroutine snap_rec_sample(self, k, tk, state)
            class(nek_snapshot_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(in) :: state
      ! internal
            real(dp), allocatable :: tmp(:, :)
            integer :: c, j, cap
            c = self%chunk_of(k)
            j = self%slot_of(k)
      ! A new chunk starts: the resident one is full, write it out.
            if (c /= self%ichunk) then
               call write_chunk(self)
               self%ichunk = c
               self%nres = 0
            end if
            if (j > size(self%buf, 2)) then
               cap = min(self%lbuf, max(2*size(self%buf, 2), j))
               allocate (tmp(self%fields%nloc, cap))
               if (self%nres > 0) tmp(:, 1:self%nres) = self%buf(:, 1:self%nres)
               call move_alloc(tmp, self%buf)
            end if
            self%buf(:, j) = state(1:self%fields%nloc)
            self%nres = j
            self%nchunk = c
         end subroutine snap_rec_sample

         subroutine snap_rec_close(self)
      !! With more than one chunk, write the last one too, so that every chunk
      !! can be read back; it stays resident.
            class(nek_snapshot_trajectory), intent(inout) :: self
            character(len=*), parameter :: this_procedure = 'snap_rec_close'
            character(len=256) :: msg
            if (self%nchunk > 1) call write_chunk(self)
            write (msg, '(A,I0,A,I0,A,F10.3,A)') 'Stored ', self%nstates, ' states in ', self%nchunk,
     &         ' chunk(s), ', self%written_gb, ' GB on disk (all ranks).'
            call nek_log_debug(msg, this_module, this_procedure)
         end subroutine snap_rec_close

      !====================================================================
      !     REPLAY
      !====================================================================

         subroutine snap_state_at(self, k, tk, state)
            class(nek_snapshot_trajectory), intent(inout) :: self
            integer, intent(in) :: k
            real(dp), intent(in) :: tk
            real(dp), dimension(:), intent(out) :: state
            integer :: c
            c = self%chunk_of(k)
            if (c /= self%ichunk) call read_chunk(self, c)
            state(1:self%fields%nloc) = self%buf(:, self%slot_of(k))
         end subroutine snap_state_at

      !====================================================================
      !     HOUSEKEEPING
      !====================================================================

         subroutine snap_release(self)
      !! Free the buffer and delete the scratch files.
            class(nek_snapshot_trajectory), intent(inout) :: self
            call delete_files(self)
            if (allocated(self%buf)) deallocate (self%buf)
            self%ichunk = 0
            self%nres = 0
            self%nchunk = 0
            self%written_gb = 0.0_dp
         end subroutine snap_release

         subroutine snap_outpost(self, prefix)
      !! Writes the time grid (<prefix>_dt.txt). The states themselves are not
      !! written as field files: there is one per time step.
            class(nek_snapshot_trajectory), intent(inout) :: self
            character(len=*), intent(in) :: prefix
            if (.not. self%is_ready) then
               call nek_log_warning('No trajectory to outpost.', this_module, 'snap_outpost')
               return
            end if
            call self%grid%write_file(trim(prefix)//'_dt.txt')
            call nek_log_message('Time grid written to '//trim(prefix)//'_dt.txt',
     &         this_module, 'snap_outpost')
         end subroutine snap_outpost

      !====================================================================
      !     FILES
      !====================================================================

         subroutine check_disk(self, gb, what)
            type(nek_snapshot_trajectory), intent(in) :: self
            real(dp), intent(in) :: gb
            character(len=*), intent(in) :: what
            character(len=256) :: msg
            if (self%ignore_disk_limit .or. gb <= self%disk_max_gb) return
            write (msg, '(A,A,F10.2,A,F10.2,A)') trim(what), ' scratch files: ', gb,
     &         ' GB > disk limit ', self%disk_max_gb, ' GB (all ranks).'
            call nek_log_message(msg, this_module, 'check_disk')
            call nek_stop_error('The snapshot trajectory does not fit the disk limit. Use '//
     &         'baseflow_mode = BF_FOURIER, raise the memory budget or the disk limit, '//
     &         'or set the flag that ignores the disk limit.', this_module, 'check_disk')
         end subroutine check_disk

         subroutine write_chunk(self)
      !! Write the resident chunk (states 1 .. nres of chunk ichunk).
            type(nek_snapshot_trajectory), intent(inout) :: self
      ! internal
            character(len=*), parameter :: this_procedure = 'write_chunk'
            character(len=400) :: fname
            character(len=256) :: msg
            integer :: iu, ios
            integer, external :: iglmax
            fname = self%chunk_file(self%ichunk)
            open (newunit=iu, file=trim(fname), access='stream', form='unformatted',
     &            status='replace', action='write', iostat=ios)
            if (ios == 0) then
               write (iu, iostat=ios) file_magic, self%fields%nloc, self%nres, self%ichunk
               if (ios == 0) write (iu, iostat=ios) self%buf(:, 1:self%nres)
               close (iu)
            end if
            if (iglmax(abs(ios), 1) /= 0) then
               call nek_stop_error('Could not write the scratch file '//trim(fname)//
     &            ' (or the same file on another rank).', this_module, this_procedure)
            end if
            self%nwritten = max(self%nwritten, self%ichunk)
            self%written_gb = self%written_gb + self%disk_gb(self%nres)
            if (.not. self%spill_logged) then
               write (msg, '(A,I0,A,A)') 'Trajectory exceeds the memory budget: chunks of ',
     &            self%lbuf, ' states go to ', trim(self%scratch_dir)
               call nek_log_information(msg, this_module, this_procedure)
               self%spill_logged = .true.
            end if
            write (msg, '(A,I0,A,I0,A,F10.3,A)') 'Chunk ', self%ichunk, ' written (', self%nres,
     &         ' states), ', self%written_gb, ' GB so far.'
            call nek_log_debug(msg, this_module, this_procedure)
            call check_disk(self, self%written_gb, 'written')
         end subroutine write_chunk

         subroutine read_chunk(self, c)
      !! Make chunk c resident.
            type(nek_snapshot_trajectory), intent(inout) :: self
            integer, intent(in) :: c
      ! internal
            character(len=*), parameter :: this_procedure = 'read_chunk'
            character(len=400) :: fname
            character(len=128) :: msg
            integer :: iu, ios, magic, nloc, nres, cf
            integer, external :: iglmax
            if (c < 1 .or. c > self%nwritten) then
               write (msg, '(A,I0,A,I0,A)') 'Chunk ', c, ' is not on disk (', self%nwritten, ' written).'
               call nek_stop_error(msg, this_module, this_procedure)
            end if
            fname = self%chunk_file(c)
            nres = 0
            open (newunit=iu, file=trim(fname), access='stream', form='unformatted',
     &            status='old', action='read', iostat=ios)
            if (ios == 0) then
               read (iu, iostat=ios) magic, nloc, nres, cf
               if (ios == 0) then
                  if (magic /= file_magic .or. nloc /= self%fields%nloc .or. cf /= c
     &                .or. nres < 1 .or. nres > size(self%buf, 2)) ios = -99
               end if
               if (ios == 0) read (iu, iostat=ios) self%buf(:, 1:nres)
               close (iu)
            end if
            if (iglmax(abs(ios), 1) /= 0) then
               call nek_stop_error('Could not read the scratch file '//trim(fname)//
     &            ' (missing, foreign or truncated, here or on another rank).',
     &            this_module, this_procedure)
            end if
            self%ichunk = c
            self%nres = nres
         end subroutine read_chunk

         subroutine delete_files(self)
      !! Delete this rank's scratch files of the last recording.
            type(nek_snapshot_trajectory), intent(inout) :: self
            integer :: c, iu, ios
            do c = 1, self%nwritten
               open (newunit=iu, file=trim(self%chunk_file(c)), status='old', iostat=ios)
               if (ios == 0) close (iu, status='delete')
            end do
            self%nwritten = 0
         end subroutine delete_files

      end module neklab_snapshots