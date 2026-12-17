      module neklab_logging
   !! Logging for neklab: messages and settings.
   !!
   !! Messages    nek_log_message, nek_log_information, nek_log_warning,
   !!             nek_log_debug, nek_stop_error
   !! Settings    log_setting(name, value, source [, module, procedure, silent, vfmt])
   !!                one line  "<name>: <value>  [<source>]"
   !!             set_option(name, var, fallback, source, module, procedure
   !!                        [, usr, keep, silent, vfmt])
   !!                resolve a persistent option of an init routine, then log it
   !!             src_of(present(x), SRC_PAR)
   !!                SRC_USR if the optional argument was given, else the fallback
         use stdlib_strings, only: padl
         use stdlib_optval, only: optval
         use LightKrylov, only: dp
         use LightKrylov_Logger, only: type_error, stop_error, logger_writes_to_stdout,
     &                                 log_message, log_information, log_warning, log_debug,
     &                                 get_log_level, lk_debug_level, lk_information_level,
     &                                 lk_warning_level

         implicit none
         include "SIZE"
         include "TOTAL"
         private
         character(len=*), parameter, private :: this_module = 'neklab_logging'

   ! Messages
         public :: nek_log_message, nek_log_information, nek_log_warning
         public :: nek_log_debug, nek_stop_error
         public :: type_error
   ! Settings
         public :: log_setting, set_option, src_of

   ! Where a setting comes from
         integer, parameter, public :: SRC_NONE    = 0   ! computed: no tag
         integer, parameter, public :: SRC_USR     = 1   ! [usr]      passed by the calling routine / usr
         integer, parameter, public :: SRC_PAR     = 2   ! [.par]     read from the .par
         integer, parameter, public :: SRC_DEFAULT = 3   ! [default]  built-in default
         integer, parameter, public :: SRC_FORCED  = 4   ! [forced]   changed to a valid value

   ! Width of the value column of log_setting (all types)
         integer, parameter, public :: VW = 20

         interface log_setting
            module procedure log_setting_rdp, log_setting_int, log_setting_lgl, log_setting_chr
         end interface
         interface set_option
            module procedure set_option_rdp, set_option_int, set_option_lgl
         end interface

      contains

   !=====================================================================
   !     MESSAGES
   !=====================================================================

         subroutine nek_log_message(msg, module, procedure, fmt, lk)
            character(len=*), intent(in) :: msg
            character(len=*), optional, intent(in) :: module, procedure, fmt
            logical, optional, intent(in) :: lk                  ! skip LK output if .false.
            character(len=256) :: fmt_
            fmt_ = line_fmt('', module, procedure, fmt)
            if (optval(lk, .true.)) then
               call log_message(msg, module, procedure)          ! LK: I/O rank only
               if (nid == 0 .and. .not. logger_writes_to_stdout()) print fmt_, trim(msg)
            else
               if (nid == 0) print fmt_, trim(msg)
            end if
         end subroutine nek_log_message

         subroutine nek_log_information(msg, module, procedure, fmt)
            character(len=*), intent(in) :: msg
            character(len=*), optional, intent(in) :: module, procedure, fmt
            character(len=256) :: fmt_
            fmt_ = line_fmt('INFO:', module, procedure, fmt)
            call log_information(msg, module, procedure)
            if (echo_to_stdout(lk_information_level)) print fmt_, trim(msg)
         end subroutine nek_log_information

         subroutine nek_log_warning(msg, module, procedure, fmt)
            character(len=*), intent(in) :: msg
            character(len=*), optional, intent(in) :: module, procedure, fmt
            character(len=256) :: fmt_
            fmt_ = line_fmt('WARNING:', module, procedure, fmt)
            call log_warning(msg, module, procedure)
            if (echo_to_stdout(lk_warning_level)) print fmt_, trim(msg)
         end subroutine nek_log_warning

         subroutine nek_log_debug(msg, module, procedure, fmt)
            character(len=*), intent(in) :: msg
            character(len=*), optional, intent(in) :: module, procedure, fmt
            character(len=256) :: fmt_
            fmt_ = line_fmt('DEBUG:', module, procedure, fmt)
            call log_debug(msg, module, procedure)
            if (echo_to_stdout(lk_debug_level)) print fmt_, trim(msg)
         end subroutine nek_log_debug

         subroutine nek_stop_error(msg, module, procedure, fmt)
            character(len=*), intent(in) :: msg
            character(len=*), optional, intent(in) :: module, procedure
            character(len=*), optional, intent(in) :: fmt    ! unused, kept for the common interface
            if (present(fmt)) continue
            call stop_error(msg, module=module, procedure=procedure)
         end subroutine nek_stop_error

         logical function echo_to_stdout(level)
            integer, intent(in) :: level
            echo_to_stdout = nid == 0 .and. .not. logger_writes_to_stdout() .and. level >= get_log_level()
         end function echo_to_stdout

         function line_fmt(prefix, module, procedure, fmt) result(fmt_)
   ! fmt if given, otherwise ("<prefix> <module> % <procedure> :",1X,A)
            character(len=*), intent(in) :: prefix
            character(len=*), optional, intent(in) :: module, procedure, fmt
            character(len=256) :: fmt_
            character(len=200) :: s
            if (present(fmt)) then
               fmt_ = fmt
               return
            end if
            s = prefix
            if (present(module)) then
               s = trim(s)//' '//trim(module)
               if (present(procedure)) s = trim(s)//' %'
            end if
            if (present(procedure)) s = trim(s)//' '//trim(procedure)//' :'
            write (fmt_, '("(",A,",1X,A)")') '"'//trim(adjustl(s))//'"'
         end function line_fmt

   !=====================================================================
   !     SETTINGS
   !=====================================================================

   !---------------------------------------------------------------------
   ! log_setting(name, value, source [, module, procedure, silent, vfmt, lfmt, lk])
   !    One line  "<name>: <value>  [<source>]" through nek_log_message.
   !    Nothing when silent.
   !    lfmt: format of the whole screen line, passed to nek_log_message as fmt
   !          (e.g. '(5X,A)' for an indented line without the module prefix).
   !    vfmt: edit descriptor of the value; default VW wide:
   !          ES20.8 / I20 / L20 / text right-aligned and cut to 20 characters.
   !          Keep the width VW when you pass one (e.g. 'F20.8').
   !    lk:   .false. -> screen (Nek logfile) only, not lightkrylov.log [.true.]
   !---------------------------------------------------------------------
         subroutine log_setting_rdp(name, value, source, module, procedure, silent, vfmt, lfmt, lk)
            character(len=*), intent(in) :: name
            real(dp), intent(in) :: value
            integer, intent(in) :: source
            character(len=*), optional, intent(in) :: module, procedure, vfmt, lfmt
            logical, optional, intent(in) :: silent, lk
            character(len=256) :: msg
            if (optval(silent, .false.)) return
            write (msg, '(A,'//optval(vfmt, value_fmt('ES', 8))//',A)') setting_label(name), value, src_tag(source)
            call nek_log_message(msg, module, procedure, lfmt, lk)
         end subroutine log_setting_rdp
 
         subroutine log_setting_int(name, value, source, module, procedure, silent, vfmt, lfmt, lk)
            character(len=*), intent(in) :: name
            integer, intent(in) :: value
            integer, intent(in) :: source
            character(len=*), optional, intent(in) :: module, procedure, vfmt, lfmt
            logical, optional, intent(in) :: silent, lk
            character(len=256) :: msg
            if (optval(silent, .false.)) return
            write (msg, '(A,'//optval(vfmt, value_fmt('I'))//',A)') setting_label(name), value, src_tag(source)
            call nek_log_message(msg, module, procedure, lfmt, lk)
         end subroutine log_setting_int
 
         subroutine log_setting_lgl(name, value, source, module, procedure, silent, vfmt, lfmt, lk)
            character(len=*), intent(in) :: name
            logical, intent(in) :: value
            integer, intent(in) :: source
            character(len=*), optional, intent(in) :: module, procedure, vfmt, lfmt
            logical, optional, intent(in) :: silent, lk
            character(len=256) :: msg
            if (optval(silent, .false.)) return
            write (msg, '(A,'//optval(vfmt, value_fmt('L'))//',A)') setting_label(name), value, src_tag(source)
            call nek_log_message(msg, module, procedure, lfmt, lk)
         end subroutine log_setting_lgl
 
         subroutine log_setting_chr(name, value, source, module, procedure, silent, vfmt, lfmt, lk)
            character(len=*), intent(in) :: name
            character(len=*), intent(in) :: value
            integer, intent(in) :: source
            character(len=*), optional, intent(in) :: module, procedure, vfmt, lfmt
            logical, optional, intent(in) :: silent, lk
            character(len=256) :: msg
            if (optval(silent, .false.)) return
            if (present(vfmt)) then
               write (msg, '(A,'//vfmt//',A)') setting_label(name), trim(value), src_tag(source)
            else
      ! right-aligned in VW columns like the numbers, cut to VW characters
               write (msg, '(3A)') setting_label(name), padl(value(1:min(len_trim(value), VW)), VW), src_tag(source)
            end if
            call nek_log_message(msg, module, procedure, lfmt, lk)
         end subroutine log_setting_chr

   !---------------------------------------------------------------------
   ! set_option(name, var, fallback, source, module, procedure [, usr, keep, silent, vfmt])
   !    Persistent options of the init routines, resolved and logged:
   !       usr present             -> var = usr        [.usr]
   !       var unset (0) or keep=F -> var = fallback   [source]
   !       otherwise               -> var unchanged    (set by an earlier init)
   !    Logical options have no unset value: without usr they take the fallback.
   !    usr may be an absent optional argument of the caller.
   !---------------------------------------------------------------------
         subroutine set_option_rdp(name, var, fallback, source, module, procedure, usr, keep, silent, vfmt)
            character(len=*), intent(in) :: name
            real(dp), intent(inout) :: var
            real(dp), intent(in) :: fallback
            integer, intent(in) :: source
            character(len=*), intent(in) :: module, procedure
            real(dp), optional, intent(in) :: usr
            logical, optional, intent(in) :: keep, silent
            character(len=*), optional, intent(in) :: vfmt
            integer :: src
            if (present(usr)) then
               var = usr; src = SRC_USR
            else if (var == 0.0_dp .or. .not. optval(keep, .true.)) then
               var = fallback; src = source
            else
               src = SRC_NONE
            end if
            call log_setting(name, var, src, module, procedure, silent, vfmt)
         end subroutine set_option_rdp

         subroutine set_option_int(name, var, fallback, source, module, procedure, usr, keep, silent, vfmt)
            character(len=*), intent(in) :: name
            integer, intent(inout) :: var
            integer, intent(in) :: fallback
            integer, intent(in) :: source
            character(len=*), intent(in) :: module, procedure
            integer, optional, intent(in) :: usr
            logical, optional, intent(in) :: keep, silent
            character(len=*), optional, intent(in) :: vfmt
            integer :: src
            if (present(usr)) then
               var = usr; src = SRC_USR
            else if (var == 0 .or. .not. optval(keep, .true.)) then
               var = fallback; src = source
            else
               src = SRC_NONE
            end if
            call log_setting(name, var, src, module, procedure, silent, vfmt)
         end subroutine set_option_int

         subroutine set_option_lgl(name, var, fallback, source, module, procedure, usr, silent, vfmt)
            character(len=*), intent(in) :: name
            logical, intent(inout) :: var
            logical, intent(in) :: fallback
            integer, intent(in) :: source
            character(len=*), intent(in) :: module, procedure
            logical, optional, intent(in) :: usr
            logical, optional, intent(in) :: silent
            character(len=*), optional, intent(in) :: vfmt
            integer :: src
            if (present(usr)) then
               var = usr; src = SRC_USR
            else
               var = fallback; src = source
            end if
            call log_setting(name, var, src, module, procedure, silent, vfmt)
         end subroutine set_option_lgl

   !---------------------------------------------------------------------
   ! src_of(given, fallback): SRC_USR if the optional argument was given,
   ! fallback otherwise.   e.g.  src_of(present(ptol), SRC_PAR)
   !---------------------------------------------------------------------
         pure integer function src_of(given, fallback) result(src)
            logical, intent(in) :: given
            integer, intent(in) :: fallback
            src = merge(SRC_USR, fallback, given)
         end function src_of

         pure function value_fmt(descriptor, digits) result(fmt)
      ! 'ES', 8 -> 'ES20.8';  'I' -> 'I20'
            character(len=*), intent(in) :: descriptor
            integer, optional, intent(in) :: digits
            character(len=16) :: fmt
            if (present(digits)) then
               write (fmt, '(A,I0,A,I0)') descriptor, VW, '.', digits
            else
               write (fmt, '(A,I0)') descriptor, VW
            end if
         end function value_fmt

         pure function setting_label(name) result(label)
            character(len=*), intent(in) :: name
            character(len=max(30, len(name) + 2)) :: label
            label = padl(name//': ', 30)
         end function setting_label

         pure function src_tag(source) result(tag)
            integer, intent(in) :: source
            character(len=16) :: tag
            select case (source)
            case (SRC_USR);     tag = '      [usr]'
            case (SRC_PAR);     tag = '      [.par]'
            case (SRC_DEFAULT); tag = '      [default]'
            case (SRC_FORCED);  tag = '      [forced]'
            case default;       tag = ''
            end select
         end function src_tag

      end module neklab_logging