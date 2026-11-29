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
  Contains a module which implements advanced locks.
  !!}

! Specify an explicit dependence on the C interface file.
!: $(BUILDPATH)/system/mutex.o

! Note that we can not use the "Error" module for error reporting here, as it depends on this module. Therefore, error conditions
! just trigger a `stop`.
  
module Locks
  !!{RST
  Provides advanced locks.
  !!}
  use   , intrinsic :: ISO_C_Binding   , only : c_size_t       , c_int, c_ptr, c_null_ptr
  !$ use            :: Resource_Manager, only : resourceManager
  !$ use            :: OMP_Lib         , only : omp_lock_kind
  implicit none
  private
  public :: ompLockClass, ompLock, ompReadWriteLock, ompIncrementalLock, &
       &    mutex

  type :: ompLockClass
     !!{RST
     An OpenMP lock type that does no locking. Useful when a function expects a lock, but we actually do not need to lock.
     !!}
     private
   contains
     !![
     <methods docformat="rst">
       <method description="Obtain a lock on the object."                                                              method="set"           />
       <method description="Attempt to obtain a lock on the object, returning false (without blocking) if this fails." method="setNonBlocking"/>
       <method description="Release a lock on the object."                                                             method="unset"         />
       <method description="(Re)initialize an OpenMP lock object."                                                     method="initialize"    />
     </methods>
     !!]
     procedure :: initialize     => ompLockClassInitialize
     procedure :: set            => ompLockClassSet
     procedure :: setNonBlocking => ompLockClassSetNonBlocking
     procedure :: unset          => ompLockClassUnset
  end type ompLockClass

  type, extends(ompLockClass) :: ompLock
     !!{RST
     OpenMP lock type which allows querying based on thread number.
     !!}
     private
     !$ type   (resourceManager)          :: lockManager
     !$ integer(omp_lock_kind  ), pointer :: lock        => null()
     integer                              :: ownerThread =  -1
   contains
     !![
     <methods docformat="rst">
       <method description="Return true if the current thread already owns this lock." method="ownedByThread"/>
       <method description="Assign the lock."                                          method="assignment(=)"/>
     </methods>
     !!]
     final     ::                   ompLockDestructor
     procedure :: initialize     => ompLockInitialize
     procedure :: set            => ompLockSet
     procedure :: setNonBlocking => ompLockSetNonBlocking
     procedure :: unset          => ompLockUnset
     procedure :: ownedByThread  => ompLockOwnedByThread
     procedure ::                   ompLockAssign
     generic   :: assignment(=)  => ompLockAssign
  end type ompLock

  interface ompLock
     !!{RST
     Interface to constructors for OpenMP locks.
     !!}
     module procedure :: ompLockConstructor
  end interface ompLock

  type :: ompReadWriteLock
     !!{RST
     OpenMP lock type which supports read/write locking.
     !!}
     private
     !$ type   (resourceManager)                            :: lockManager
     !$ integer                 , pointer                   :: lock        => null()
     !$ integer(omp_lock_kind  ), pointer    , dimension(:) :: locks       => null()
     !$ logical                 , allocatable, dimension(:) :: owns
   contains
     !![
     <methods docformat="rst">
       <method description="Obtain a read (non-blocking) lock on the object." method="setRead" />
       <method description="Release a read (non-blocking) lock on the object." method="unsetRead" />
       <method description="Obtain a write (blocking) lock on the object. The lock will block until all other read/write locks on the object are released and while held will prevent any read locks from being obtained. If the thread requesting the write lock already has a read lock it should set ``haveReadLock=.true.`` when calling this function." method="setWrite" />
       <method description="Release a write (blocking) lock on the object. If the thread releasing the write lock already had a read lock it should set ``haveReadLock=.true.`` when calling this function to ensure that read locked is retained." method="unsetWrite" />
       <method description="(Re)initialize an OpenMP read/write lock object" method="initialize" />
       <method description="Return true if the current thread owns this lock." method="owned" />
       <method description="Assign the lock." method="assignment(=)"/>
     </methods>
     !!]
     final     ::                  ompReadWriteLockDestructor
     procedure :: initialize    => ompReadWriteLockInitialize
     procedure :: setRead       => ompReadWriteLockSetRead
     procedure :: unsetRead     => ompReadWriteLockUnsetRead
     procedure :: setWrite      => ompReadWriteLockSetWrite
     procedure :: unsetWrite    => ompReadWriteLockUnsetWrite
     procedure :: owned         => ompReadWriteLockOwned
     procedure ::                  ompReadWriteLockAssign
     generic   :: assignment(=) => ompReadWriteLockAssign
  end type ompReadWriteLock

  interface ompReadWriteLock
     !!{RST
     Interface to constructors for OpenMP read/write locks.
     !!}
     module procedure :: ompReadWriteLockConstructor
  end interface ompReadWriteLock

  type :: ompIncrementalLock
     !!{RST
     OpenMP lock type which requires (and forces) locking to proceed in order.
     !!}
     private
     !$ type   (resourceManager)          :: lockManager
     !$ integer(omp_lock_kind  ), pointer :: lock
     integer   (c_size_t       )          :: lockValue
   contains
     !![
     <methods docformat="rst">
       <method description="Obtain a lock on the object." method="set" />
       <method description="Release a lock on the object." method="unset" />
       <method description="(Re)initialize an OpenMP incremental lock object." method="initialize" />
       <method description="Assign the lock." method="assignment(=)"/>
     </methods>
     !!]
     final     ::                  ompIncrementalLockDestructor
     procedure :: initialize    => ompIncrementalLockInitialize
     procedure :: set           => ompIncrementalLockSet
     procedure :: unset         => ompIncrementalLockUnset
     procedure ::                  ompIncrementalLockAssign
     generic   :: assignment(=) => ompIncrementalLockAssign

  end type ompIncrementalLock

  interface ompIncrementalLock
     !!{RST
     Interface to constructors for OpenMP incremental locks.
     !!}
     module procedure :: ompIncrementalLockConstructor
  end interface ompIncrementalLock

  interface
     function mutex_init(mutex,recursive) bind(c,name='mutex_init')
       !!{RST
       Interface to the ``mutex_init`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: mutex_init
       type   (c_ptr)        :: mutex
       integer(c_int), value :: recursive
     end function mutex_init
     
     function mutex_destroy(mutex) bind(c,name='mutex_destroy')
       !!{RST
       Interface to the ``mutex_destroy`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: mutex_destroy
       type   (c_ptr), value :: mutex
     end function mutex_destroy
    
     function mutex_loc(mutex) bind(c,name='mutex_loc')
       !!{RST
       Interface to the ``mutex_loc`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: mutex_loc
       type   (c_ptr), value :: mutex
     end function mutex_loc
    
     function pthread_mutex_lock(mutex) bind(c,name='pthread_mutex_lock')
       !!{RST
       Interface to the ``pthread_mutex_lock`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: pthread_mutex_lock
       type   (c_ptr), value :: mutex
     end function pthread_mutex_lock

     function pthread_mutex_unlock(mutex) bind(c,name='pthread_mutex_unlock')
       !!{RST
       Interface to the ``pthread_mutex_unlock`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: pthread_mutex_unlock
       type   (c_ptr), value :: mutex
     end function pthread_mutex_unlock

     function pthread_mutex_trylock(mutex) bind(c,name='pthread_mutex_trylock')
       !!{RST
       Interface to the ``pthread_mutex_trylock`` function.
       !!}
       import c_int, c_ptr
       integer(c_int)        :: pthread_mutex_trylock
       type   (c_ptr), value :: mutex
     end function pthread_mutex_trylock
  end interface

  type :: mutex
     !!{RST
     Type implementing ``pthread`` mutexes.
     !!}
     type   (c_ptr), pointer :: mutex          => null()
     integer       , pointer :: referenceCount => null()
   contains
     !![
     <methods docformat="rst">
       <method method="set"           description="Set the lock."                                                                                />
       <method method="trySet"        description="Set the lock if it is not already held (without waiting), returning true if the lock was set."/>
       <method method="unset"         description="Unset the lock."                                                                              />
       <method method="assignment(=)" description="Assign a mutex."                                                                              />
     </methods>
     !!]
     final     ::                  mutexDestructor
     procedure ::                  mutexAssign
     generic   :: assignment(=) => mutexAssign
     procedure :: set           => mutexSet
     procedure :: trySet        => mutexTrySet
     procedure :: unset         => mutexUnset
  end type mutex

  interface mutex
     !!{RST
     Constructors for the :galacticus-class:`mutex` class.
     !!}
     module procedure mutexConstructor
  end interface mutex
  
contains

  subroutine ompLockClassInitialize(self)
    !!{RST
    (Re)initialize an OpenMP null lock object.
    !!}
    implicit none
    class(ompLockClass), intent(inout) :: self
    !$GLC attributes unused :: self

    return
  end subroutine ompLockClassInitialize

  subroutine ompLockClassSet(self)
    !!{RST
    Get a lock on an OpenMP null lock objects.
    !!}
    implicit none
    class(ompLockClass), intent(inout) :: self
    !$GLC attributes unused :: self

    return
  end subroutine ompLockClassSet

  logical function ompLockClassSetNonBlocking(self) result(success)
    !!{RST
    Get a lock on an OpenMP null lock objects.
    !!}
    implicit none
    class(ompLockClass), intent(inout) :: self
    !$GLC attributes unused :: self

    success=.true.
    return
  end function ompLockClassSetNonBlocking

  subroutine ompLockClassUnset(self)
    !!{RST
    Release a lock on an OpenMP null lock objects.
    !!}
    implicit none
    class(ompLockClass), intent(inout) :: self
    !$GLC attributes unused :: self

    return
  end subroutine ompLockClassUnset
  
  function ompLockConstructor() result (self)
    !!{RST
    Constructor for OpenMP lock objects.
    !!}
    implicit none
    type (ompLock)          :: self
    class(*      ), pointer :: dummyPointer_

    !$ allocate(self%lock)
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    !$ dummyPointer_    => self%lock
    !$ self%lockManager =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    call self%initialize()
    return
  end function ompLockConstructor

  subroutine ompLockDestructor(self)
    !!{RST
    Destructor for OpenMP lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Destroy_Lock
    implicit none
    type(ompLock), intent(inout) :: self

    ! If this is the last reference to the lock, destroy it.
    !$ if (self%lockManager%count() == 1) call OMP_Destroy_Lock(self%lock)
    ! Release the lock.
    call self%lockManager%release()
    return
  end subroutine ompLockDestructor

  subroutine ompLockInitialize(self)
    !!{RST
    (Re)initialize an OpenMP lock object.
    !!}
    !$ use :: OMP_Lib, only : OMP_Init_Lock
    implicit none
    class  (ompLock), intent(inout) :: self

    ! Initialize the lock.
    self%ownerThread=-1
    !$ call OMP_Init_Lock(self%lock)
    return
  end subroutine ompLockInitialize

  subroutine ompLockSet(self)
    !!{RST
    Get a lock on an OpenMP lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Get_Thread_Num, OMP_Set_Lock
    implicit none
    class  (ompLock), intent(inout) :: self
    integer                         :: ownerThread

    ! Determine the ID of the current thread using a local variable. The shared `self%ownerThread` must be updated in a single
    ! assignment: writing a default of `0` and then overriding it via the OpenMP-conditional line would briefly expose an owner
    ! ID of `0` to other threads, which a concurrent `ownedByThread()` call from thread 0 would mistake for ownership.
    ownerThread   =0
    !$ ownerThread=OMP_Get_Thread_Num()
    !$ call OMP_Set_Lock(self%lock)
    self%ownerThread=ownerThread
    return
  end subroutine ompLockSet

  logical function ompLockSetNonBlocking(self) result(success)
    !!{RST
    Attempt to get a lock on an OpenMP lock object, returning false if this fails without blocking.
    !!}
    !$ use :: OMP_Lib, only : OMP_Get_Thread_Num, OMP_Test_Lock
    implicit none
    class  (ompLock), intent(inout) :: self
    integer                         :: ownerThread

    success=.true.
    !$ success=OMP_Test_Lock(self%lock)
    if (.not.success) return
    ! Set the owner thread ID via a local variable so that `self%ownerThread` is updated in a single assignment (see `ompLockSet`).
    ownerThread   =0
    !$ ownerThread=OMP_Get_Thread_Num()
    self%ownerThread=ownerThread
    return
  end function ompLockSetNonBlocking

  subroutine ompLockUnset(self)
    !!{RST
    Release a lock on an OpenMP lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Unset_Lock
    implicit none
    class(ompLock), intent(inout) :: self

    self%ownerThread=-1
    !$ call OMP_Unset_Lock(self%lock)
    return
  end subroutine ompLockUnset

  logical function ompLockOwnedByThread(self)
    !!{RST
    Return true if the lock is owned by the current thread.
    !!}
    !$ use :: OMP_Lib, only : OMP_Get_Thread_Num
    implicit none
    class(ompLock), intent(inout) :: self

    ompLockOwnedByThread   =self%ownerThread == 0
    !$ ompLockOwnedByThread=self%ownerThread == OMP_Get_Thread_Num()
    return
  end function ompLockOwnedByThread

  subroutine ompLockAssign(to,from)
    !!{RST
    Assignment operator for the ``ompLock`` class.
    !!}
    implicit none
    class(ompLock), intent(  out) :: to
    class(ompLock), intent(in   ) :: from

    !$ to%lockManager =  from%lockManager
    !$ to%lock        => from%lock
    to   %ownerThread =  from%ownerThread
    return
  end subroutine ompLockAssign
  
  function ompReadWriteLockConstructor() result (self)
    !!{RST
    Constructor for OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : omp_get_max_threads
    implicit none
    type (ompReadWriteLock)          :: self
    class(*               ), pointer :: dummyPointer_

    ! Allocate a lock for each thread in the current scope.
    !$ allocate(self%lock                            )
    !$ allocate(self%locks(0:omp_get_max_threads()-1))
    !$ allocate(self%owns (0:omp_get_max_threads()-1))
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    !$ dummyPointer_    => self%lock
    !$ self%lockManager =  resourceManager(dummyPointer_,threadSafe=.true.)
    !![
    </workaround>
    !!]
    call self%initialize()
    return
  end function ompReadWriteLockConstructor

  subroutine ompReadWriteLockDestructor(self)
    !!{RST
    Destructor for OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Destroy_Lock
    implicit none
    type      (ompReadWriteLock), intent(inout) :: self
    !$ integer                                  :: i

    ! If this is the last reference to the locks, destroy them now.
    !$ if (self%lockManager%count() == 1) then
      ! Destroy each lock.
      !$ do i=0,ubound(self%locks,dim=1)
      !$    call OMP_Destroy_Lock(self%locks(i))
      !$ end do
      !$ deallocate(self%locks)
      !$ deallocate(self%lock )
    !$ end if
    ! Release the lock.
    call self%lockManager%release()
    return
  end subroutine ompReadWriteLockDestructor

  subroutine ompReadWriteLockAssign(to,from)
    !!{RST
    Assignment operator for the ``ompReadWriteLock`` class.
    !!}
    implicit none
    class(ompReadWriteLock), intent(  out) :: to
    class(ompReadWriteLock), intent(in   ) :: from

    if (allocated(to  %owns)) deallocate(to%owns)
    if (allocated(from%owns)) then
      allocate(to%owns(lbound(from%owns,dim=1):ubound(from%owns,dim=1)))
      to %owns        =  from%owns
    end if
    !$ to%lockManager =  from%lockManager
    !$ to%lock        => from%lock
    !$ to%locks       => from%locks
    return
  end subroutine ompReadWriteLockAssign
  
  subroutine ompReadWriteLockInitialize(self)
    !!{RST
    (Re)initialize an OpenMP read/write lock object.
    !!}
    !$ use :: OMP_Lib, only : OMP_Init_Lock
    implicit none
    class  (ompReadWriteLock), intent(inout) :: self
    integer                                  :: i

    ! Initialize each lock.
    !$ do i=0,ubound(self%locks,dim=1)
    !$    call OMP_Init_Lock(self%locks(i))
    !$    self%owns(i)=.false.
    !$ end do
    return
  end subroutine ompReadWriteLockInitialize

  subroutine ompReadWriteLockSetRead(self)
    !!{RST
    Get a read lock on an OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Set_Lock, omp_get_thread_num
    implicit none
    class(ompReadWriteLock), intent(inout) :: self

    !$ call OMP_Set_Lock(self%locks(omp_get_thread_num()))
    !$ self%owns(omp_get_thread_num())=.true.
    return
  end subroutine ompReadWriteLockSetRead

  subroutine ompReadWriteLockUnsetRead(self)
    !!{RST
    Release a read lock on an OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Unset_Lock, omp_get_thread_num
    implicit none
    class(ompReadWriteLock), intent(inout) :: self

    !$ call OMP_Unset_Lock(self%locks(omp_get_thread_num()))
    !$ self%owns(omp_get_thread_num())=.false.
    return
  end subroutine ompReadWriteLockUnsetRead

  subroutine ompReadWriteLockSetWrite(self,haveReadLock)
    !!{RST
    Get a write lock on an OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Set_Lock, omp_get_thread_num
    implicit none
    class  (ompReadWriteLock), intent(inout)               :: self
    logical                  , intent(in   ), optional     :: haveReadLock
    integer                                                :: i
    !![
    <optionalArgument name="haveReadLock" defaultsTo=".true." />
    !!]

    ! If we have a read lock, release it to avoid deadlocks.
    !$ if (haveReadLock_) call self%unsetRead()
    ! We must obtain all locks in sequence to avoid the possibility of deadlocking against another thread attempting to obtain a
    ! write lock.
    !$ do i=0,ubound(self%locks,dim=1)
    !$    call OMP_Set_Lock(self%locks(i))
    !$ end do
    !$ self%owns(omp_get_thread_num())=.true.
    return
  end subroutine ompReadWriteLockSetWrite

  subroutine ompReadWriteLockUnsetWrite(self,haveReadLock)
    !!{RST
    Release a write lock on an OpenMP read/write lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Unset_Lock, omp_get_thread_num
    implicit none
    class  (ompReadWriteLock), intent(inout)           :: self
    logical                  , intent(in   ), optional :: haveReadLock
    integer                                            :: i
    !![
    <optionalArgument name="haveReadLock" defaultsTo=".true." />
    !!]

    !$ do i=0,ubound(self%locks,dim=1)
    !$    call OMP_Unset_Lock(self%locks(i))
    !$ end do
    !$ self%owns(omp_get_thread_num())=.false.
    ! Reobtain a read lock if we had one previously.
    !$ if (haveReadLock_) call self%setRead()
    return
  end subroutine ompReadWriteLockUnsetWrite

  logical function ompReadWriteLockOwned(self)
    !!{RST
    Return true if the current thread owns this lock.
    !!}
    !$ use :: OMP_Lib, only : omp_get_thread_num
    implicit none
    class(ompReadWriteLock), intent(in   ) :: self

    ompReadWriteLockOwned=.true.
    !$ ompReadWriteLockOwned=self%owns(omp_get_thread_num())
    return
  end function ompReadWriteLockOwned
  
  function ompIncrementalLockConstructor() result (self)
    !!{RST
    Constructor for OpenMP incremental lock objects.
    !!}
    implicit none
    type (ompIncrementalLock)         :: self
    class(*                ), pointer :: dummyPointer_

    !$ allocate(self%lock)
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    !$ dummyPointer_    => self%lock
    !$ self%lockManager =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    call self%initialize()
    return
  end function ompIncrementalLockConstructor

  subroutine ompIncrementalLockDestructor(self)
    !!{RST
    Destructor for OpenMP incremental lock objects.
    !!}
    !$ use :: OMP_Lib, only : OMP_Destroy_Lock
    implicit none
    type   (ompIncrementalLock), intent(inout) :: self
   
    ! If this is the last reference to the lock, destroy it now.
    !$ if (self%lockManager%count() == 1) call OMP_Destroy_Lock(self%lock)
    ! Release the lock.
    call self%lockManager%release()
    return
  end subroutine ompIncrementalLockDestructor

  subroutine ompIncrementalLockAssign(to,from)
    !!{RST
    Assignment operator for the ``ompIncrementalLock`` class.
    !!}
    implicit none
    class(ompIncrementalLock), intent(  out) :: to
    class(ompIncrementalLock), intent(in   ) :: from

    !$ to%lockManager =  from%lockManager
    !$ to%lock        => from%lock
    to   %lockValue   =  from%lockValue
    return
  end subroutine ompIncrementalLockAssign
  
  subroutine ompIncrementalLockInitialize(self)
    !!{RST
    (Re)initialize an OpenMP incremental lock object.
    !!}
    !$ use :: OMP_Lib, only : OMP_Init_Lock
    implicit none
    class(ompIncrementalLock), intent(inout) :: self

    ! Initialize the lock.
    !$ call OMP_Init_Lock(self%lock)
    self%lockValue=0_c_size_t
    return
  end subroutine ompIncrementalLockInitialize

  subroutine ompIncrementalLockSet(self,lockValue)
    !!{RST
    Get a lock on an OpenMP incremental lock object.
    !!}
    !$ use :: OMP_Lib, only : OMP_Set_Lock
    implicit none
    class  (ompIncrementalLock), intent(inout) :: self
    integer(c_size_t          ), intent(in   ) :: lockValue

    do while (self%lockValue /= lockValue-1_c_size_t)
       ! Spin. We sleep for zero seconds - without this sleep() this loop gets optimized out, such that if the check fails the
       ! first time it never gets rechecked.
       call Sleep(0)
    end do
    !$ call OMP_Set_Lock(self%lock)
    self%lockValue=self%lockValue+1_c_size_t
    return
  end subroutine ompIncrementalLockSet

  subroutine ompIncrementalLockUnset(self)
    !!{RST
    Release a lock on an OpenMP incremental lock object.
    !!}
    !$ use :: OMP_Lib, only : OMP_Unset_Lock
    implicit none
    class(ompIncrementalLock), intent(inout) :: self

    !$ call OMP_Unset_Lock(self%lock)
    return
  end subroutine ompIncrementalLockUnset

  function mutexConstructor(recursiveLock) result(self)
    !!{RST
    Construct a :galacticus-class:`mutex` object.
    !!}
    implicit none
    type   (mutex)                          :: self
    logical       , intent(in   ), optional :: recursiveLock
    integer(c_int)                          :: status       , recursiveLock_

    recursiveLock_=0
    if (present(recursiveLock) .and. recursiveLock) recursiveLock_=1
    allocate(self%mutex)
    status=mutex_init(self%mutex,recursiveLock_)
    if (status /= 0) stop 'failed to initialize mutex'
    allocate(self%referenceCount)
    self%referenceCount=1
    return
  end function mutexConstructor

  subroutine mutexDestructor(self)
    !!{RST
    Destroy a :galacticus-class:`mutex` object.
    !!}
    implicit none
    type   (mutex), intent(inout) :: self
    integer(c_int)                :: status

    if (.not.associated(self%referenceCount)) return
    self%referenceCount=self%referenceCount-1
    if (self%referenceCount == 0) then
       status=mutex_destroy(self%mutex)
       if (status /= 0) stop 'failed to destroy mutex'
       deallocate(self%referenceCount)
       deallocate(self%mutex)
    end if
    self%referenceCount => null()
    self%mutex          => null()
    return
  end subroutine mutexDestructor

  subroutine mutexAssign(self,from)
    !!{RST
    Assign a :galacticus-class:`mutex` object.
    !!}
    implicit none
    class(mutex), intent(  out) :: self
    class(mutex), intent(in   ) :: from

    if (.not.associated(from%referenceCount)) return
    self%referenceCount => from%referenceCount
    self%mutex          => from%mutex
    self%referenceCount =  self%referenceCount+1
    return
  end subroutine mutexAssign

  subroutine mutexSet(self)
    !!{RST
    Set a mutex lock.
    !!}
    implicit none
    class  (mutex), intent(inout) :: self
    integer(c_int)                :: status
    
    status=pthread_mutex_lock(self%mutex)
    if (status /= 0) stop 'failed to lock mutex'
    return
  end subroutine mutexSet
  
  logical function mutexTrySet(self)
    !!{RST
    Set a mutex lock if it is not already held, without waiting. Returns true if the lock was set (in which case it must later be
    unset), and false if it is held elsewhere.
    !!}
    implicit none
    class  (mutex), intent(inout) :: self

    mutexTrySet=pthread_mutex_trylock(self%mutex) == 0
    return
  end function mutexTrySet

  subroutine mutexUnset(self)
    !!{RST
    Unset a mutex lock.
    !!}
    implicit none
    class  (mutex), intent(inout) :: self
    integer(c_int)                :: status
    
    status=pthread_mutex_unlock(self%mutex)
    if (status /= 0) then
       call backtrace()
       stop 'failed to unlock mutex'
    end if
    return
  end subroutine mutexUnset
  
end module Locks
