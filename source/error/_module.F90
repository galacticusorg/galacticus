!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026
!!    Andrew Benson <abenson@carnegiescience.edu>
!!
!! This file is part of Galacticus.
!!
!!    Galacticus is free software: you can redistribute it and/or modify
!!    it under the terms of the GNU General Public License as published by
!!    the Free Software Foundation, either version 3 of the License, or
!!    (at your option) any later version.
!!
!!    Galacticus is distributed in the hope that it will be useful,
!!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!    GNU General Public License for more details.
!!
!!    You should have received a copy of the GNU General Public License
!!    along with Galacticus.  If not, see <http://www.gnu.org/licenses/>.

!+    Contributions to this file made by: Andrew Benson, Claude.

!!{RST
Contains a module which implements error reporting for the  Galacticus package.
!!}

! Specify an explicit dependence on the C interface files.
!: $(BUILDPATH)/system/errno.o
!: $(BUILDPATH)/system/signal_thread.o

module Error
  !!{RST
  Implements error reporting for the  Galacticus package.
  !!}
  use, intrinsic :: ISO_C_Binding     , only : c_char        , c_int       , c_size_t
  use            :: ISO_Varying_String, only : varying_string
  use            :: Interface_GSL     , only : GSL_Failure   , GSL_Success , GSL_eDom    , GSL_eRange, &
          &                                    GSL_eUndrFlw  , GSL_eZeroDiv, GSL_eMaxIter, GSL_eRound
  implicit none
  private
  public :: Error_Report               , Error_Handler_Register         , &
       &    Component_List             , GSL_Error_Handler_Abort_On     , &
       &    GSL_Error_Handler_Abort_Off, GSL_Error_Status               , &
       &    Warn                       , Error_Wait_Set                 , &
       &    GSL_Error_Details          , signalHandlerDeregister        , &
       &    signalHandlerRegister      , signalHandlerInterface         , &
       &    GSL_Error_Handler_Aborting , Error_Report_Allocation_Failure, &
       &    System_Error_Clear         , System_Error_Description

  interface Error_Report
     module procedure Error_Report_Char
     module procedure Error_Report_VarStr
  end interface Error_Report

  interface Error_Report_Allocation_Failure
     !!{RST
        Report a failure to allocate memory. The element count is accepted as either a default integer or
        a ``c_size_t``, since the counts which size such allocations are read from files and so are of
        both kinds.
     !!}
     module procedure Error_Report_Allocation_Failure_Integer
     module procedure Error_Report_Allocation_Failure_SizeT
  end interface Error_Report_Allocation_Failure

  interface Warn
     module procedure Warn_Char
     module procedure Warn_VarStr
  end interface Warn

  ! Public error codes. Where relevant these copy GSL error codes, otherwise values above 1024
  ! are used so as not to conflict with GSL error codes.
  integer, parameter, public :: errorStatusSuccess      =GSL_Success  ! Success.
  integer, parameter, public :: errorStatusFail         =GSL_Failure  ! Generic failure.
  integer, parameter, public :: errorStatusInputDomain  =GSL_eDom     ! Input domain error.
  integer, parameter, public :: errorStatusRound        =GSL_eRound   ! Rounding error.
  integer, parameter, public :: errorStatusOutOfRange   =GSL_eRange   ! Output range error.
  integer, parameter, public :: errorStatusDivideByZero =GSL_eZeroDiv ! Divide by zero.
  integer, parameter, public :: errorStatusUnderflow    =GSL_eUndrFlw ! Floating point underflow.
  integer, parameter, public :: errorStatusMaxIterations=GSL_eMaxIter ! Maximum iterations exceeded.
  integer, parameter, public :: errorStatusXCPU         =1025         ! CPU time limit exceeded.
  integer, parameter, public :: errorStatusNotExist     =1026         ! Entity does not exist.

  ! Value passed to registered signal handlers when they are called other than in response to a
  ! signal - that is, from `Error_Report`. Zero is not a valid POSIX signal number, so it cannot be
  ! confused with one, and it is the value which a handler recording "no signal has been seen" would
  ! hold anyway.
  integer, parameter, public :: signalNone              =   0         ! Not a signal.
  
  !![
  <constant variable="Kernel_EACCES"       kernelSymbol="EACCES"       kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for permission denied."                                                                                        group="Kernel"/>
  <constant variable="Kernel_ELOOP"        kernelSymbol="ELOOP"        kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for loop exists in symbolic links."                                                                            group="Kernel"/>
  <constant variable="Kernel_EMLINK"       kernelSymbol="EMLINK"       kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for too many links."                                                                                           group="Kernel"/>
  <constant variable="Kernel_ENAMETOOLONG" kernelSymbol="ENAMETOOLONG" kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for name too long."                                                                                            group="Kernel"/>
  <constant variable="Kernel_ENOENT"       kernelSymbol="ENOENT"       kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for non-existent directory."                                                                                   group="Kernel"/>
  <constant variable="Kernel_ENOSPC"       kernelSymbol="ENOSPC"       kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for no space on file system."                                                                                  group="Kernel"/>
  <constant variable="Kernel_ENOTDIR"      kernelSymbol="ENOTDIR"      kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for not a directory."                                                                                          group="Kernel"/>
  <constant variable="Kernel_EROFS"        kernelSymbol="EROFS"        kernelHeader="errno"                             type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man3/errno.3.html"  description="Error code for read only file system."                                                                                    group="Kernel"/>
  <constant variable="Kernel_SIGINT"       kernelSymbol="SIGINT"       kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for interrupt (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."                group="Kernel"/>
  <constant variable="Kernel_SIGILL"       kernelSymbol="SIGILL"       kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for illegal instruction (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."      group="Kernel"/>
  <constant variable="Kernel_SIGBUS"       kernelSymbol="SIGBUS"       kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for bus error (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."                group="Kernel"/>
  <constant variable="Kernel_SIGFPE"       kernelSymbol="SIGFPE"       kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for floating point exception (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)." group="Kernel"/>
  <constant variable="Kernel_SIGUSR1"      kernelSymbol="SIGUSR1"      kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for user-defined signal 1 (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."    group="Kernel"/>
  <constant variable="Kernel_SIGSEGV"      kernelSymbol="SIGSEGV"      kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for segmentation fault (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."       group="Kernel"/>
  <constant variable="Kernel_SIGTERM"      kernelSymbol="SIGTERM"      kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for termination (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."              group="Kernel"/>
  <constant variable="Kernel_SIGXCPU"      kernelSymbol="SIGXCPU"      kernelHeader="signal"                            type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man7/signal.7.html" description="Signal number for CPU time limit exceeded (platform-dependent: e.g. SIGBUS and SIGUSR1 differ between Linux and macOS)."  group="Kernel"/>
  <constant variable="Kernel_SIG_IGN"      kernelSymbol="SIG_IGN"      kernelHeader="signal" kernelSymbolPointer="true" type="integer" reference="Linux kernel man pages" referenceURL="https://man7.org/linux/man-pages/man2/signal.2.html" description="Signal handler which causes a signal to be ignored, as an integer (the form in which the Signal() intrinsic accepts it)." group="Kernel"/>
  !!]
  
  ! Time to wait after errors under MPI. This is replaced by the value of the `errorWaitTime` parameter once the parameter file
  ! has been read, so it applies only to errors before then (in parsing the parameter file, for example). It matches the default
  ! of that parameter, so that such an error ends the run, rather than leaving every MPI process asleep.
  integer                    :: errorWaitTime          =0

  ! Count of attempts to end the run, by fatal errors and by handlers of terminating signals (SIGINT, SIGTERM, and SIGXCPU). Only
  ! the first attempt proceeds to end the run. A terminating signal is often sent twice - GNU `timeout` signals both the process
  ! and its process group, for example - and the second may be delivered to another thread while the first is still being
  ! handled. A signal may also arrive while a fatal error is being reported, and two threads may report fatal errors at once. Two
  ! threads calling `exit()` concurrently can deadlock: a library's exit-time shutdown (e.g. OpenBLAS's) may wait for one of its
  ! own threads, which is itself blocked in `exit()` waiting for the first.
  integer                    :: terminationEntries     =0
  ! Set in the thread which made the first attempt to end the run.
  logical                    :: terminationOwner       =.false.
  !$omp threadprivate(terminationOwner)

  ! GSL error status.
  integer                 :: abortOnErrorGSL=0
  integer(c_int         ) :: errorStatusGSL   , lineGSL
  type   (varying_string) :: reasonGSL        , fileGSL
  !$omp threadprivate(abortOnErrorGSL,errorStatusGSL,lineGSL,reasonGSL,fileGSL)

  ! Type used to accumulate warning messages.
  type :: warning
     type   (varying_string)          :: message
     integer(c_size_t      )          :: count   =  0_c_size_t
     type   (warning       ), pointer :: next    => null()
  end type warning

  ! Record of warnings. Warnings are accumulated into a linked list, which is consumed only if the
  ! run subsequently exits with an error. Since warnings can be issued very frequently (for example,
  ! once per node), and since the list is maintained inside a global critical section, care is taken
  ! to keep the cost of recording a warning bounded: repeated warnings are deduplicated on their
  ! message text (with a count kept of the number of times each was issued), the number of unique
  ! messages retained is limited to `warningsUniqueMaximum`, and a pointer to the tail of the list is
  ! maintained so that appends need not walk the list.
  integer(c_size_t), parameter :: warningsUniqueMaximum=  100_c_size_t
  type   (warning ), pointer   :: warningList          => null()      , warningListTail => null()
  integer(c_size_t)            :: warningsUnique       =    0_c_size_t, warningsTotal   =  0_c_size_t

  ! Linked-list of functions to call on error.
  abstract interface
     subroutine signalHandlerInterface(signal)
       integer, intent(in   ) :: signal
     end subroutine signalHandlerInterface
  end  interface
  type :: signalHandler
     !!{RST
     Type used to maintain a linked-list of functions to call on error handling.
     !!}
     procedure(signalHandlerInterface), pointer, nopass :: handler
     type     (signalHandler         ), pointer         :: next   => null()
  end type signalHandler
  type   (signalHandler), pointer :: signalHandlers  => null() , signalHandlerLast => null()
  logical                         :: inErrorHandling =  .false.
  !$omp threadprivate(signalHandlers,signalHandlerLast,inErrorHandling)

  interface
     function errnoGet_C() bind(c,name='errnoGet_C')
       !!{RST
       Template for a C function that returns the value of ``errno`` for the calling thread.
       !!}
       import
       integer(c_int) :: errnoGet_C
     end function errnoGet_C
  end interface

  interface
     subroutine errnoClear_C() bind(c,name='errnoClear_C')
       !!{RST
       Template for a C function that sets ``errno`` to zero for the calling thread.
       !!}
     end subroutine errnoClear_C
  end interface

  interface
     subroutine errnoDescription_C(errorNumber,description,descriptionLength) bind(c,name='errnoDescription_C')
       !!{RST
       Template for a C function that writes a null-terminated description of an error number into a buffer.
       !!}
       import
       integer  (c_int ), value        :: errorNumber, descriptionLength
       character(c_char), dimension(*) :: description
     end subroutine errnoDescription_C
  end interface
  
contains

  subroutine Error_Report_Allocation_Failure_Integer(name,elementCount,location)
    !!{RST
    Report a failure to allocate memory, for an element count given as a default integer.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    implicit none
    character(len=*), intent(in   ) :: name        , location
    integer         , intent(in   ) :: elementCount

    call Error_Report_Allocation_Failure_SizeT(name,int(elementCount,kind=c_size_t),location)
    return
  end subroutine Error_Report_Allocation_Failure_Integer

  subroutine Error_Report_Allocation_Failure_SizeT(name,elementCount,location)
    !!{RST
    Report a failure to allocate memory.

    An ``allocate`` which fails without ``stat=`` aborts the process with no indication of what was
    being allocated, which is of no help at all in deciding what to do about it. This reports the
    name of the object and the number of elements requested.

    It exists so that the cost at each call site is a scalar integer and one branch: the message is
    built here, on the failing branch, and not in the caller where the machinery to build it would be
    constructed and destroyed on every call including the overwhelming majority which succeed.
    !!}
    use            :: Display      , only : displayGreen, displayReset
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    implicit none
    character(len=*        ), intent(in   )              :: name        , location
    integer  (c_size_t     ), intent(in   )              :: elementCount
    character(len=32       )                             :: countLabel
    character(len=:        ), allocatable                :: message

    ! The message is assembled before being reported, rather than being built in the call to
    ! `Error_Report`, because the location is supplied by the caller here: a call which builds its
    ! message from literals is required to append `{introspection:location}` itself, and check 5 of
    ! `staticAnalyzer.py` enforces that.
    write (countLabel,'(i0)') elementCount
    message='unable to allocate `'//name//'` ('//trim(countLabel)//' elements)'//char(10)        // &
         &  displayGreen()//'HELP:'//displayReset()                                              // &
         &  ' the run needs more memory than is available to it. Reduce the size of the problem' // &
         &  ' (for example, the number of trees or particles being processed), reduce the number'// &
         &  ' of OpenMP threads, since each holds its own copy of much of the state, or run'     // &
         &  ' where more memory is available'                                                    // &
         &  location
    call Error_Report(message)
    return
  end subroutine Error_Report_Allocation_Failure_SizeT

  subroutine Error_Report_VarStr(message)
    !!{RST
    Display an error message.
    !!}
    use :: ISO_Varying_String, only : char
    implicit none
    type(varying_string), intent(in   ) :: message

    call Error_Report_Char(char(message))
    return
  end subroutine Error_Report_VarStr

  subroutine Error_Report_Char(message)
    !!{RST
    Display an error message.
    !!}
    use   , intrinsic :: ISO_Fortran_Env   , only : error_unit        , output_unit
#ifdef USEMPI
    use               :: MPI               , only : MPI_Comm_Rank     , MPI_Comm_World
#endif
    !$ use            :: OMP_Lib           , only : OMP_Get_Thread_Num, OMP_In_Parallel
    use               :: Display           , only : displayBold       , displayRed     , displayReset
    use               :: System_Output     , only : stdOutIsATTY
    use               :: ISO_Varying_String, only : char
    implicit none
    character(len=*  ), intent(in   ) :: message
#ifdef USEMPI
    integer                           :: mpiRank , error
    character(len=128)                :: hostName
    logical                           :: flag
#endif

    if (stdOutIsATTY()) then
       write (error_unit,'(a)') displayRed()//displayBold()//'Fatal error:'//displayReset()
    else
       write (error_unit,'(a)')                              'Fatal error:'
    end if
    write (error_unit,'(a)') trim(message)
    !$ if (omp_in_parallel()) then
    !$    write (error_unit,*) " => Error occurred in thread ",omp_get_thread_num()
    !$ else
    !$    write (error_unit,*) " => Error occurred in master thread"
    !$ end if
    write (error_unit,*) " => Command line was: ",char(commandLine())
    ! Call any registered signal handlers, so that a deliberate fatal error dumps the same context a
    ! crash would. Handlers are `threadprivate`, so this reports the context of the thread which
    ! failed and of no other - which is what is wanted, since that is the thread whose state is
    ! relevant. `signalHandlersCall` will not re-enter the handlers if one of them itself raises an
    ! error.
    call signalHandlersCall(signalNone )
    call BackTrace         (           )
    ! If another thread is already ending the run (because of a fatal error of its own, or a terminating signal), wait for it to
    ! do so, rather than also calling `exit()` - see the description of `terminationEntries`. (If this thread is the one ending
    ! the run - an error raised while it handles a signal or an earlier error, for example - continue to exit.)
    if (.not.terminationFirst()) then
       if (.not.terminationOwner) then
          call Flush(output_unit)
          call Flush( error_unit)
          do while (.true.)
             call Sleep(1)
          end do
       end if
    end if
    call Warn_Review       (           )
    call Error_Help_Message(           )
    call Flush             (output_unit)
    call Flush             ( error_unit)
#ifdef UNCLEANEXIT
    call Exit(1)
#else
    call closeHDF5()
#ifdef USEMPI
    call MPI_Initialized(flag,error)
    if (flag) then
       call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
       call hostnm(hostName)
       write (error_unit,*) " => Error occurred in MPI process ",mpiRank,"; PID ",getPID(),"; host ",trim(hostName)
       write (error_unit,'(a,i8,a)') " => Sleeping for ",errorWaitTime,"s to allow for attachment of debugger"
       call Flush(output_unit)
       call Flush( error_unit)
       call Sleep(errorWaitTime)
    end if
#endif
    call  Exit(1)
#endif
    return
  end subroutine Error_Report_Char

  subroutine Error_Help_Message(isCrash)
    !!{RST
    Write pointers to help resources (the troubleshooting guide and the bug
    tracker) to standard error, to be shown after a fatal error or crash. If
    ``isCrash`` is present and true the message states that the problem is
    unexpected and most likely a bug.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : error_unit
    implicit none
    logical, intent(in   ), optional :: isCrash
    logical                          :: crash

    crash=.false.
    if (present(isCrash)) crash=isCrash
    write (error_unit,'(a)') " => For help diagnosing this error, see the troubleshooting guide:"
    write (error_unit,'(a)') "      https://galacticus.readthedocs.io/en/latest/manuals/user-guide/troubleshooting/index.html"
    if (crash) then
       write (error_unit,'(a)') " => This is unexpected and most likely indicates a bug. Please report it (include the message and backtrace above, plus your parameter file):"
    else
       write (error_unit,'(a)') " => If you believe this is a bug, please report it (include the message and backtrace above, plus your parameter file):"
    end if
    write (error_unit,'(a)') "      https://github.com/galacticusorg/galacticus/issues/new/choose"
    write (error_unit,'(a)') " => Note: backtrace line numbers refer to the preprocessed sources under work/build/ (files ending in .p.F90)."
    return
  end subroutine Error_Help_Message

  subroutine Warn_VarStr(message)
    !!{RST
    Display a warning message
    !!}
    use :: ISO_Varying_String, only : char
    implicit none
    type(varying_string), intent(in   ) :: message

    call Warn_Char(char(message))
    return
  end subroutine Warn_VarStr

  subroutine Warn_Char(message)
    !!{RST
    Display a warning message.
    !!}
    use :: Display           , only : displayMessage, displayVerbosity, verbosityLevelWarn
    use :: ISO_Varying_String, only : assignment(=) , operator(==)
    implicit none
    character(len=*  ), intent(in   ) :: message
    type     (warning), pointer       :: warning_

    ! Display the message.
    call displayMessage(message,verbosity=verbosityLevelWarn)
    ! If the message was displayed there is no need to record it - it will already have appeared in
    ! the output.
    if (displayVerbosity() >= verbosityLevelWarn) return
    ! Add this warning message to the list of warnings in case we need to display them on an
    ! error condition.
    !$omp critical (Warn)
    warningsTotal =  warningsTotal+1_c_size_t
    ! Search for a matching message already in the list. The list is bounded in length, so this
    ! search costs O(1).
    warning_      => warningList
    do while (associated(warning_))
       if (warning_%message == message) exit
       warning_ => warning_%next
    end do
    if      (associated(warning_)                  ) then
       ! This warning has been issued before - simply count it.
       warning_       %count   =  warning_%count+1_c_size_t
    else if (warningsUnique < warningsUniqueMaximum) then
       ! A previously unseen warning - append it to the tail of the list.
       allocate(warning_)
       warning_       %message =  message
       warning_       %count   =  1_c_size_t
       warning_       %next    => null()
       if (associated(warningListTail)) then
          warningListTail%next => warning_
       else
          warningList          => warning_
       end if
       warningListTail         => warning_
       warningsUnique          =  warningsUnique+1_c_size_t
    end if
    !$omp end critical (Warn)
    return
  end subroutine Warn_Char

  subroutine Warn_Review()
    !!{RST
    Review any warning messages emitted during the run.
    !!}
    use, intrinsic :: ISO_Fortran_Env   , only : error_unit, output_unit
    use            :: ISO_Varying_String, only : char
    implicit none
    type     (warning), pointer :: warning_
    integer  (c_size_t)         :: countRecorded
    character(len=64  )         :: label

    !$omp critical (Warn)
    if (warningsTotal > 0_c_size_t) then
       write (error_unit,*) " => The following warnings were issued:"
       countRecorded =  0_c_size_t
       warning_      => warningList
       do while (associated(warning_))
          countRecorded=countRecorded+warning_%count
          if (warning_%count > 1_c_size_t) then
             write (label       ,'(a,i0,a)') " [issued ",warning_%count," times]"
             write (error_unit  ,*         ) char(warning_%message)//trim(label)
          else
             write (error_unit  ,*         ) char(warning_%message)
          end if
          warning_ => warning_%next
       end do
       ! Report any warnings that were issued but not recorded - this happens once the limit on the
       ! number of unique warning messages retained has been reached.
       if (countRecorded < warningsTotal) &
            & write (error_unit,'(a,i0,a,i0,a)') "  => (a further ",warningsTotal-countRecorded," warnings were issued but not recorded, as the limit of ",warningsUniqueMaximum," unique warning messages had been reached)"
    end if
    !$omp end critical (Warn)
    return
  end subroutine Warn_Review

  subroutine Error_Handler_Register()
    !!{RST
    Register signal handlers.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_funloc          , c_funptr, c_int
    use            :: Interface_GSL, only : gslSetErrorHandler
    implicit none
    interface
       function signalThreadStart(callback,signals,countSignals) bind(c,name='signalThreadStart')
         !!{RST
         Interface to the ``signalThreadStart`` function.
         !!}
         import c_funptr, c_int
         integer(c_int)                              :: signalThreadStart
         type   (c_funptr), value                    :: callback
         integer(c_int   ), dimension(*), intent(in) :: signals
         integer(c_int   ), value                    :: countSignals
       end function signalThreadStart
    end interface
    type   (c_funptr)               :: standardGslErrorHandler
    integer(c_int   ), dimension(3) :: signalsTerminating

    ! The terminating signals (SIGINT, SIGTERM, SIGXCPU) are handled by a dedicated thread, outside of signal context, since
    ! their handlers write messages, allocate memory, close HDF5, and call `exit()`, none of which is safe in a signal handler:
    ! each can deadlock if the signal interrupted a thread holding a lock which it needs (see `source/system/signal_thread.c`).
    ! If that thread can not be started, they are handled directly, as before.
    signalsTerminating=[Kernel_SIGINT,Kernel_SIGTERM,Kernel_SIGXCPU]
    if (signalThreadStart(c_funloc(signalTerminatingDispatch),signalsTerminating,size(signalsTerminating,kind=c_int)) /= 0) then
       call Signal(Kernel_SIGINT ,Signal_Handler_SIGINT )
       call Signal(Kernel_SIGTERM,Signal_Handler_SIGINT )
       call Signal(Kernel_SIGXCPU,Signal_Handler_SIGXCPU)
    end if
    call    Signal(Kernel_SIGILL ,Signal_Handler_SIGILL )
    call    Signal(Kernel_SIGBUS ,Signal_Handler_SIGBUS )
    call    Signal(Kernel_SIGFPE ,Signal_Handler_SIGFPE )
    call    Signal(Kernel_SIGUSR1,Signal_Handler_SIGUSR1)
    call    Signal(Kernel_SIGSEGV,Signal_Handler_SIGSEGV)
    !$omp critical(gslErrorHandler)
    standardGslErrorHandler=gslSetErrorHandler(errorHandlerGSL)
    !$omp end critical(gslErrorHandler)
    return
  end subroutine Error_Handler_Register

  subroutine signalTerminatingDispatch(signalNumber) bind(c)
    !!{RST
    Call the handler for a terminating signal (``SIGINT``, ``SIGTERM``, or ``SIGXCPU``). This is called by the signal-handling
    thread (see ``source/system/signal_thread.c``), in normal (not signal) context.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_int
    implicit none
    integer(c_int), value :: signalNumber

    if (signalNumber == Kernel_SIGXCPU) then
       call Signal_Handler_SIGXCPU()
    else
       call Signal_Handler_SIGINT ()
    end if
    return
  end subroutine signalTerminatingDispatch

  logical function terminationFirst()
    !!{RST
    Return true if this is the first attempt to end the run - by a fatal error, or by a handler of a terminating signal
    (``SIGINT``, ``SIGTERM``, or ``SIGXCPU``) - and false otherwise. On the first attempt, terminating signals are ignored from
    then on, and the calling thread is recorded as the one ending the run. If this returns false, an earlier attempt has been
    made: a signal handler should then return at once, and a fatal error in any thread other than the one ending the run should
    wait for the run to end - see the description of ``terminationEntries``.
    !!}
    implicit none
    integer :: entries

    ! An atomic update compiles to a single lock-free instruction, so is safe to use in a signal handler.
    !$omp atomic capture
    entries           =terminationEntries
    terminationEntries=terminationEntries+1
    !$omp end atomic
    terminationFirst=entries == 0
    if (terminationFirst) then
       terminationOwner=.true.
       call Signal(Kernel_SIGINT ,Kernel_SIG_IGN)
       call Signal(Kernel_SIGTERM,Kernel_SIG_IGN)
       call Signal(Kernel_SIGXCPU,Kernel_SIG_IGN)
    end if
    return
  end function terminationFirst

  subroutine Signal_Handler_SIGINT()
    !!{RST
    Handle ``SIGINT`` (and ``SIGTERM``) signals, by flushing all data and then aborting.
    !!}
    use   , intrinsic :: ISO_Fortran_Env   , only : error_unit        , output_unit
#ifdef USEMPI
    use               :: MPI_F08           , only : MPI_Comm_Rank     , MPI_Comm_World
#endif
    use               :: Display           , only : displayBold       , displayRed     , displayReset
    use               :: System_Output     , only : stdOutIsATTY
    use               :: ISO_Varying_String, only : char
    implicit none
#ifdef USEMPI
    integer            :: mpiRank , error
    character(len=128) :: hostName
    logical            :: flag
#endif

    ! Return at once if another thread is already ending the run.
    if (.not.terminationFirst()) return
    if (stdOutIsATTY()) then
       write (error_unit,*) displayRed()//displayBold()//'Galacticus was interrupted - will try to flush data before exiting.'//displayReset()
    else
       write (error_unit,*)                              'Galacticus was interrupted - will try to flush data before exiting.'
    end if
    ! No thread number or backtrace is reported: this runs in the signal-handling thread (see `Error_Handler_Register`), not in
    ! the thread which the signal interrupted. (`SIGUSR1` gives a backtrace of a running model.)
    write (error_unit,*) " => Command line was: ",char(commandLine())
#ifndef UNCLEANEXIT
    call closeHDF5()
#endif
    call Warn_Review(           )
    call Flush      (output_unit)
    call Flush      ( error_unit)
#ifdef UNCLEANEXIT
    call Exit(2)
#else
#ifdef USEMPI
    call MPI_Initialized(flag,error)
    if (flag) then
       call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
       call hostnm(hostName)
       write (error_unit,*) " => Error occurred in MPI process ",mpiRank,"; PID ",getPID(),"; host ",trim(hostName)
       write (error_unit,'(a,i8,a)') " => Sleeping for ",errorWaitTime,"s to allow for attachment of debugger"
       call Flush(output_unit)
       call Flush( error_unit)
       call Sleep(errorWaitTime)
    end if
#endif
    call Exit(2)
#endif
    return
  end subroutine Signal_Handler_SIGINT

  subroutine Signal_Handler(signalNumber,description,isCrash)
    !!{RST
    Handle the signal with number ``signalNumber``, by flushing all data and then aborting. ``description`` describes the event
    in the message reported (e.g. "a segfault"). ``isCrash`` is true if the signal indicates a bug (rather than, for example,
    the system running out of memory, which commonly causes bus errors and illegal instructions).
    !!}
    use   , intrinsic :: ISO_Fortran_Env   , only : error_unit        , output_unit
#ifdef USEMPI
    use               :: MPI_F08           , only : MPI_Comm_Rank     , MPI_Comm_World
#endif
    !$ use            :: OMP_Lib           , only : OMP_Get_Thread_Num, OMP_In_Parallel
    use               :: Display           , only : displayBold       , displayRed     , displayReset
    use               :: System_Output     , only : stdOutIsATTY
    use               :: ISO_Varying_String, only : char
    implicit none
    integer           , intent(in   ) :: signalNumber
    character(len=*  ), intent(in   ) :: description
    logical           , intent(in   ) :: isCrash
#ifdef USEMPI
    integer                           :: mpiRank     , error
    character(len=128)                :: hostName
    logical                           :: flag
#endif

    call signalHandlersCall(signalNumber)
    ! The message is written in pieces, rather than first assembled into a single string, so that (when not writing to a
    ! terminal) nothing need be allocated on the heap, which may be corrupt.
    if (stdOutIsATTY()) then
       write (error_unit,'(5a)') ' ',displayRed()//displayBold(),'Galacticus experienced '//description,' - will try to flush data before exiting.',displayReset()
    else
       write (error_unit,'(4a)') ' ',                            'Galacticus experienced ',description ,' - will try to flush data before exiting.'
    end if
    !$ if (omp_in_parallel()) then
    !$    write (error_unit,*) " => Error occurred in thread ",omp_get_thread_num()
    !$ else
    !$    write (error_unit,*) " => Error occurred in master thread"
    !$ end if
    write (error_unit,*) " => Command line was: ",char(commandLine())
    ! If another thread is already ending the run (because of a fatal error, a terminating signal, or a crash of its own), wait
    ! for it to do so, rather than also calling `exit()` - see the description of `terminationEntries`. (Returning is not an
    ! option, as the instruction which caused the crash would be executed again.) If this thread is the one ending the run (a
    ! crash while it does so, for example), continue to exit. A crash in a thread which `exit()` waits for (a library's worker
    ! thread, for example) while another thread is ending the run could still hang, but that requires a crash during another
    ! thread's shutdown.
    if (.not.terminationFirst()) then
       if (.not.terminationOwner) then
          call BackTrace(           )
          call Flush    (output_unit)
          call Flush    ( error_unit)
          do while (.true.)
             call Sleep(1)
          end do
       end if
    end if
#ifndef UNCLEANEXIT
    call closeHDF5()
#endif
    call BackTrace         (           )
    call Warn_Review       (           )
    call Error_Help_Message(isCrash    )
    call Flush             (output_unit)
    call Flush             ( error_unit)
#ifdef UNCLEANEXIT
    call Exit(signalNumber)
#else
#ifdef USEMPI
    call MPI_Initialized(flag,error)
    if (flag) then
       call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
       call hostnm(hostName)
       write (error_unit,*) " => Error occurred in MPI process ",mpiRank,"; PID ",getPID(),"; host ",trim(hostName)
       write (error_unit,'(a,i8,a)') " => Sleeping for ",errorWaitTime,"s to allow for attachment of debugger"
       call Flush(output_unit)
       call Flush( error_unit)
       call Sleep(errorWaitTime)
    end if
#endif
    call Exit(signalNumber)
#endif
    return
  end subroutine Signal_Handler

  subroutine Signal_Handler_SIGSEGV()
    !!{RST
    Handle ``SIGSEGV`` signals, by flushing all data and then aborting.
    !!}
    implicit none

    call Signal_Handler(Kernel_SIGSEGV,'a segfault'                ,isCrash=.true. )
    return
  end subroutine Signal_Handler_SIGSEGV

  subroutine Signal_Handler_SIGFPE()
    !!{RST
    Handle ``SIGFPE`` signals, by flushing all data and then aborting.
    !!}
    implicit none

    call Signal_Handler(Kernel_SIGFPE ,'a floating point exception',isCrash=.true. )
    return
  end subroutine Signal_Handler_SIGFPE

  subroutine Signal_Handler_SIGBUS()
    !!{RST
    Handle ``SIGBUS`` signals, by flushing all data and then aborting.
    !!}
    implicit none

    call Signal_Handler(Kernel_SIGBUS ,'a bus error'               ,isCrash=.false.)
    return
  end subroutine Signal_Handler_SIGBUS

  subroutine Signal_Handler_SIGILL()
    !!{RST
    Handle ``SIGILL`` signals, by flushing all data and then aborting.
    !!}
    implicit none

    call Signal_Handler(Kernel_SIGILL ,'an illegal instruction'    ,isCrash=.false.)
    return
  end subroutine Signal_Handler_SIGILL

  subroutine Signal_Handler_SIGXCPU()
    !!{RST
    Handle ``SIGXCPU`` signals, by flushing all data and then aborting.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : error_unit  , output_unit
    use            :: Display        , only : displayBold , displayRed , displayReset
    use            :: System_Output  , only : stdOutIsATTY
    implicit none

    ! Return at once if another thread is already ending the run.
    if (.not.terminationFirst()) return
    call signalHandlersCall(24)
    if (stdOutIsATTY()) then
       write (error_unit,*) displayRed()//displayBold()//'Galacticus exceeded available CPU time - will try to flush data before exiting.'//displayReset()
    else
       write (error_unit,*)                              'Galacticus exceeded available CPU time - will try to flush data before exiting.'
    end if
    call Flush(output_unit)
    call Flush( error_unit)
#ifndef UNCLEANEXIT
    call closeHDF5()
#endif
    call Exit(errorStatusXCPU)
    return
  end subroutine Signal_Handler_SIGXCPU

  subroutine Signal_Handler_SIGUSR1()
    !!{RST
    Handle ``SIGUSR1`` signals, by outputting a backtrace.
    !!}
    use, intrinsic :: ISO_Fortran_Env, only : error_unit
    use            :: Display        , only : displayBold  , displayMagenta, displayReset
    use            :: System_Output  , only : stdOutIsATTY
#ifdef USEMPI
    use            :: MPI_F08        , only : MPI_Comm_Rank, MPI_Comm_World
    implicit none
    integer            :: mpiRank , error
    character(len=128) :: hostName
#endif

    if (stdOutIsATTY()) then
#ifdef USEMPI
       call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
       call hostnm(hostName)
       write (error_unit,*) displayMagenta()//displayBold()//'backtrace requested (rank ',mpiRank,'; PID ',getPID(),'; host ',trim(hostName),'...'//displayReset()
#else
       write (error_unit,*) displayMagenta()//displayBold()//'backtrace requested (PID ',getPID(),')...'//displayReset()
#endif
    else
#ifdef USEMPI
       call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
       call hostnm(hostName)
       write (error_unit,*)                                  'backtrace requested (rank ',mpiRank,'; PID ',getPID(),'; host ',trim(hostName),'...'
#else
       write (error_unit,*)                                  'backtrace requested (PID ',getPID(),')...'
#endif
    end if
    call backtrace()
    if (stdOutIsATTY()) then
       write (error_unit,*) displayMagenta()//displayBold()//'...continuing'//displayReset()
    else
       write (error_unit,*)                                  '...continuing'
    end if
    call flush(error_unit)
    return
  end subroutine Signal_Handler_SIGUSR1

  subroutine errorHandlerGSL(reason,file,line,errorNumber) bind(c)
    !!{RST
    Handle errors from the GSL library, by flushing all data and then aborting.
    !!}
    use   , intrinsic :: ISO_Fortran_Env   , only : error_unit         , output_unit
    use   , intrinsic :: ISO_C_Binding     , only : c_char
    use               :: ISO_Varying_String, only : char
#ifdef USEMPI
    use               :: MPI_F08           , only : MPI_Comm_Rank      , MPI_Comm_World , MPI_Initialized
#endif
    !$ use            :: OMP_Lib           , only : OMP_Get_Thread_Num , OMP_In_Parallel
    use               :: Display           , only : displayBold        , displayRed     , displayReset
    use               :: String_Handling   , only : String_C_To_Fortran
    use               :: System_Output     , only : stdOutIsATTY
    character(c_char), dimension(*) :: file       , reason
    integer  (c_int ), value        :: errorNumber, line
#ifdef USEMPI
    integer                         :: mpiRank    , error
    character(len=128)              :: hostName
    logical                         :: flag
#endif

    if (abortOnErrorGSL == 0) then
       if (stdOutIsATTY()) then
          write (error_unit,*) displayRed()//displayBold()//'Galacticus experienced an error in the GSL library - will try to flush data before exiting.'//displayReset()
       else
          write (error_unit,*)                              'Galacticus experienced an error in the GSL library - will try to flush data before exiting.'
       end if
       write (error_unit,*) ' => Error occurred in ',char(String_C_to_Fortran(file  )),' at line ',line
       write (error_unit,*) ' => Reason was: '      ,char(String_C_to_Fortran(reason))
       !$ if (omp_in_parallel()) then
       !$    write (error_unit,*) " => Error occurred in thread ",omp_get_thread_num()
       !$ else
       !$    write (error_unit,*) " => Error occurred in master thread"
       !$ end if
       write (error_unit,*) " => Command line was: ",char(commandLine())
       ! If another thread is already ending the run (because of a fatal error, or a terminating signal), wait for it to do so,
       ! rather than also calling `exit()` - see the description of `terminationEntries`. (If this thread is the one ending the
       ! run, continue to exit.)
       if (.not.terminationFirst()) then
          if (.not.terminationOwner) then
             call BackTrace(           )
             call Flush    (output_unit)
             call Flush    ( error_unit)
             do while (.true.)
                call Sleep(1)
             end do
          end if
       end if
#ifndef UNCLEANEXIT
       call closeHDF5()
#endif
       call BackTrace  (           )
       call Warn_Review(           )
       call Flush      (output_unit)
       call Flush      ( error_unit)
#ifdef UNCLEANEXIT
       call Exit(1)
#else
#ifdef USEMPI
       call MPI_Initialized(flag,error)
       if (flag) then
          call MPI_Comm_Rank(MPI_Comm_World,mpiRank,error)
          call hostnm(hostName)
          write (error_unit,*) " => Error occurred in MPI process ",mpiRank,"; PID ",getPID(),"; host ",trim(hostName)
          write (error_unit,'(a,i8,a)') " => Sleeping for ",errorWaitTime,"s to allow for attachment of debugger"
          call Flush(output_unit)
          call Flush( error_unit)
          call Sleep(errorWaitTime)
       end if
#endif
       call Exit(1)
#endif
    else
       errorStatusGSL=errorNumber
       reasonGSL     =String_C_to_Fortran(reason)
       fileGSL       =String_C_to_Fortran(file  )
       lineGSL       =line
    end if
    return
  end subroutine errorHandlerGSL

  subroutine GSL_Error_Handler_Abort_On()
    !!{RST
    Record that we should abort on GSL errors.
    !!}
    implicit none

    abortOnErrorGSL=abortOnErrorGSL+1
    return
  end subroutine GSL_Error_Handler_Abort_On

  subroutine GSL_Error_Handler_Abort_Off()
    !!{RST
    Record that we should not abort on GSL errors.
    !!}
    implicit none

    abortOnErrorGSL=abortOnErrorGSL-1
    return
  end subroutine GSL_Error_Handler_Abort_Off

  logical function GSL_Error_Handler_Aborting()
    !!{RST
    Return true if GSL errors will currently cause an abort, false otherwise.

    Intended for assertions and debugging: calls to ``GSL_Error_Handler_Abort_Off()`` and ``GSL_Error_Handler_Abort_On()`` must
    balance, so any routine which disables aborting should find this restored to true once it has re-enabled it.
    !!}
    implicit none

    GSL_Error_Handler_Aborting=(abortOnErrorGSL == 0)
    return
  end function GSL_Error_Handler_Aborting

  integer function GSL_Error_Status()
    !!{RST
    Return current GSL error status.
    !!}
    implicit none

    GSL_Error_Status=errorStatusGSL
    return
  end function GSL_Error_Status

  subroutine GSL_Error_Details(reason,file,line,errorStatus)
    !!{RST
    Return current GSL error details.
    !!}
    implicit none
    type   (varying_string), intent(  out) :: reason     , file
    integer                , intent(  out) :: errorStatus, line

    errorStatus=errorStatusGSL
    reason     =reasonGSL
    file       =fileGSL
    line       =lineGSL
    return
  end subroutine GSL_Error_Details

  function Component_List(className,componentList)
    !!{RST
    Construct a message describing which implementations of a component class provide required functionality.
    !!}
    use :: ISO_Varying_String, only : assignment(=), operator(//)
    use :: String_Handling   , only : String_Join
    implicit none
    type     (varying_string)                              :: Component_List
    character(len=*         ), intent(in   )               :: className
    type     (varying_string), intent(in   ), dimension(:) :: componentList

    if (size(componentList) > 0) then
       Component_List=char(10)//'Implementations of the "'   //className//'" class that provide this functionality are:'// &
            & char(10)//'   '//String_Join(componentList,char(10)//'   ')
    else
       Component_List=char(10)//'No implementations of the "'//className//'" class currently provide this functionality.'
    end if
    return
  end function Component_List

  subroutine Error_Wait_Set(errorWaitTimeNew)
    !!{RST
    Set the time to wait after an error occurs.
    !!}
    implicit none
    integer, intent(in   ) :: errorWaitTimeNew

    errorWaitTime=errorWaitTimeNew
    return
  end subroutine Error_Wait_Set

#ifndef UNCLEANEXIT
  subroutine closeHDF5()
    !!{RST
    Close HDF5 functionality on error. This is called by the error and signal handlers, so must not wait indefinitely for the HDF5
    lock: that lock may be held by another thread which is deadlocked, or which is itself waiting on the interrupted thread, in
    which case waiting for it would block forever (and the process could then be stopped only by ``SIGKILL``). So, the lock is
    waited for for a limited time (5 s) - long enough for another thread which is merely writing output to finish - and, if it is
    still held by another thread after that, HDF5 is not closed here. (HDF5 will then attempt to close any open files itself when
    the process exits, without the lock, so files open for writing may be left damaged.) The lock is recursive, so if it is held by
    the interrupted thread itself it is obtained at once, and HDF5 is closed, as before. Once HDF5 is closed the lock is kept, so
    that no other thread can make HDF5 calls before the process exits.
    !!}
    use, intrinsic :: ISO_C_Binding  , only : c_int
    use, intrinsic :: ISO_Fortran_Env, only : error_unit
    use            :: HDF5           , only : H5Close_F
    use            :: HDF5_Access    , only : hdf5Access, hdf5AccessInitialized
    implicit none
    interface
       function usleep(microseconds) bind(c,name='usleep')
         !!{RST
         Interface to the ``usleep`` function.
         !!}
         import c_int
         integer(c_int)        :: usleep
         integer(c_int), value :: microseconds
       end function usleep
    end interface
    integer       , parameter :: countAttempts=500
    integer(c_int), parameter :: timeWait     =10000_c_int ! Microseconds.
    integer                   :: error                    , i
    integer(c_int)            :: status
    logical                   :: lockObtained

    !$ if (hdf5AccessInitialized) then
    !$    lockObtained=.false.
    !$    do i=1,countAttempts
    !$       lockObtained=hdf5Access%trySet()
    !$       if (lockObtained) exit
    !$       status=usleep(timeWait)
    !$    end do
    !$    if (.not.lockObtained) then
    !$       write (error_unit,*) ' => HDF5 is still in use elsewhere after waiting 5s, so HDF5 is not being closed here - files open for writing may be left damaged'
    !$       return
    !$    end if
    call H5Close_F(error)
    ! The lock is deliberately not released: the process is about to exit, and releasing it would allow another thread to make
    ! HDF5 calls after HDF5 has been closed.
    !$ end if
    return
  end subroutine closeHDF5
#endif

  function commandLine()
    !!{RST
    Return the command line used to run this model.
    !!}
    use :: ISO_Varying_String, only : varying_string, assignment(=)
    implicit none
    type   (varying_string) :: commandLine
    integer                 :: length     , statusLength, &
         &                     statusGet

    call Get_Command(length=length,status=statusLength)
    commandLine=commandLineUnlimited(length,statusGet)
    if (statusLength /= 0 .or. statusGet /= 0) commandLine="????????"
    return
  end function commandLine

  function commandLineUnlimited(length,status) result(argument)
    !!{RST
    Get the full command line of unlimited length.
    !!}
    implicit none
    integer              , intent(in   ) :: length
    integer              , intent(  out) :: status
    character(len=length)                :: argument

    call Get_Command(command=argument,status=status)
    return
  end function commandLineUnlimited

  subroutine signalHandlerRegister(handler)
    !!{RST
    Register an error handler to the list.
    !!}
    implicit none
    procedure(signalHandlerInterface), intent(in   ), pointer :: handler
    type     (signalHandler         )               , pointer :: signalHandlerCurrent

    if (associated(signalHandlers)) then
       allocate(signalHandlerLast%next)
       signalHandlerCurrent => signalHandlerLast%next
    else
       allocate(signalHandlers)
       signalHandlerCurrent => signalHandlers
    end if
    signalHandlerLast            => signalHandlerCurrent
    signalHandlerCurrent%handler => handler
    return
  end subroutine signalHandlerRegister
  
  subroutine signalHandlerDeregister(handler)
    !!{RST
    Deregister an error handler to the list.
    !!}
    implicit none
    procedure(signalHandlerInterface), intent(in   ), pointer :: handler
    type     (signalHandler         )               , pointer :: signalHandlerCurrent , signalHandlerNext, &
         &                                                       signalHandlerPrevious

    signalHandlerCurrent  => signalHandlers
    signalHandlerPrevious => null()
    do while (associated(signalHandlerCurrent))
       signalHandlerNext => signalHandlerCurrent%next
       if (associated(signalHandlerCurrent%handler,handler)) then
          deallocate(signalHandlerCurrent)
          if (associated(signalHandlerPrevious)) then
             signalHandlerPrevious%next => signalHandlerNext
          else
             signalHandlers             => signalHandlerNext
          end if
       else
          signalHandlerPrevious => signalHandlerCurrent
       end if
       signalHandlerCurrent => signalHandlerNext
    end do
    return
  end subroutine signalHandlerDeregister

  subroutine signalHandlersCall(signal)
    !!{RST
    Call all registered signal handlers.
    !!}
    implicit none
    integer               , intent(in   ) :: signal
    type   (signalHandler), pointer       :: signalHandlerCurrent

    ! If a signal was caught during signal handling, do not recursively call handlers.
    if (inErrorHandling) return
    inErrorHandling      =  .true.
    signalHandlerCurrent => signalHandlers
    do while (associated(signalHandlerCurrent))
       call signalHandlerCurrent%handler(signal)
       signalHandlerCurrent => signalHandlerCurrent%next
    end do
    inErrorHandling=.false.
    return
  end subroutine signalHandlersCall

  subroutine System_Error_Clear()
    !!{RST
    Set the system error number (``errno``) of the calling thread to zero, so that a later call to ``System_Error_Description``
    reports only an error from a system call made after this point.
    !!}
    implicit none

    call errnoClear_C()
    return
  end subroutine System_Error_Clear

  function System_Error_Description() result(description)
    !!{RST
    Return a description of the system error number (``errno``) of the calling thread, such as ``errno=5 (Input/output error)``, or
    ``no system error recorded`` if it is zero. Call this immediately after the call that failed, since any later system call may
    change ``errno``.
    !!}
    use, intrinsic :: ISO_C_Binding     , only : c_null_char
    use            :: ISO_Varying_String, only : assignment(=)
    implicit none
    type     (varying_string)                                              :: description
    integer  (c_int         ), parameter                                   :: descriptionLengthMaximum=256
    character(c_char        ), dimension(descriptionLengthMaximum)         :: descriptionC
    character(len=descriptionLengthMaximum                         )       :: descriptionText
    character(len=12                                               )       :: label
    integer  (c_int         )                                              :: errorNumber
    integer                                                                :: i

    errorNumber=errnoGet_C()
    if (errorNumber == 0) then
       description='no system error recorded'
       return
    end if
    call errnoDescription_C(errorNumber,descriptionC,descriptionLengthMaximum)
    descriptionText=''
    do i=1,descriptionLengthMaximum
       if (descriptionC(i) == c_null_char) exit
       descriptionText(i:i)=descriptionC(i)
    end do
    write (label,'(i0)') errorNumber
    description='errno='//trim(label)//' ('//trim(descriptionText)//')'
    return
  end function System_Error_Description
  
end module Error
