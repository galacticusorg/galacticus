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

!!{RST
Contains a module which provides tools for working with convex hulls of sets of points.
!!}

! Specify an explicit dependence on the qhull.o object file.
!: $(BUILDPATH)/external/Qhull/qhull.o

module Points_Convex_Hull
  !!{RST
  Provide tools for working with convex hulls of sets of points.
  !!}
  use, intrinsic :: ISO_C_Binding   , only : c_ptr          , c_null_ptr, c_double, c_int, &
       &                                     c_long         , c_bool
  use            :: Resource_Manager, only : resourceManager
  implicit none
  private
  public :: convexHull

  type :: qhull
     !!{RST
     Wrapper class used to manage ``qhull`` objects.
     !!}
     private
     type(c_ptr) :: qhull_=c_null_ptr
   contains
     final :: qhullDestructor
  end type qhull
  
  type :: convexHull
     !!{RST
     Type used to wrap `qhull <http://www.qhull.org>`_ convex hull objects.
     !!}
     type            (qhull          ), pointer                       :: qhull_          => null()
     type            (resourceManager)                                :: qhullManager
     double precision                   , dimension(:,:), allocatable :: pointsSubsample
   contains
     !![
     <methods docformat="rst">
       <method method="assignment(=)" description="Assign convex hull objects."                              />
       <method method="volume"        description="Return the volume of the convex hull."                    />
       <method method="pointIsInHull" description="Return true if the given point is inside the convex hull."/>
     </methods>
     !!]
     procedure :: volume           => convexHullVolume
     procedure :: pointIsInHull    => convexHullPointIsInHull
     procedure :: convexHullAssign
     generic   :: assignment(=)    => convexHullAssign
  end type convexHull

  interface convexHull
     !!{RST
     Interface to constructors for convex hull objects.
     !!}
     module procedure convexHullConstructor
  end interface convexHull
  
#ifdef QHULLAVAIL
  interface
     function convexHullConstructorC(n,points,status) bind(c,name='convexHullConstructorC')
       !!{RST
       Interface to the C++ convex hull constructor.
       !!}
       import c_ptr, c_double, c_int, c_long
       type   (c_ptr   )                 :: convexHullConstructorC
       integer(c_int   ), value          :: n
       real   (c_double), dimension(:,:) :: points
       integer(c_int   )                 :: status
     end function convexHullConstructorC
     subroutine convexHullDestructorC(qhull) bind(c,name='convexHullDestructorC')
       !!{RST
       Interface to the C++ convex hull destructor.
       !!}
       import c_ptr
       type(c_ptr), value :: qhull
     end subroutine convexHullDestructorC
     function convexHullVolumeC(qhull) bind(c,name='convexHullVolumeC')
       !!{RST
       Interface to the C++ convex hull volume function.
       !!}
       import c_ptr, c_double
       real(c_double)        :: convexHullVolumeC
       type(c_ptr   ), value :: qhull
     end function convexHullVolumeC
     function convexHullPointIsInHullC(qhull,point) bind(c,name='convexHullPointIsInHullC')
       !!{RST
       Interface to the C++ convex hull "point is in hull" function.
       !!}
       import c_ptr, c_double, c_bool
       logical(c_bool  )               :: convexHullPointIsInHullC
       real   (c_double), dimension(3) :: point
       type   (c_ptr   ), value        :: qhull
     end function convexHullPointIsInHullC
  end interface
#endif
  
contains

  function convexHullConstructor(points,allowSubsampling,randomNumberGenerator_) result(self)
    !!{RST
    Constructor for ``convexHull`` objects.
    !!}
#ifdef QHULLAVAIL
    use, intrinsic :: ISO_C_Binding           , only : c_size_t                  , c_long                , c_int
    use            :: Error                   , only : Error_Report
    use            :: Sorting                 , only : sortIndex
#endif
    use            :: Numerical_Random_Numbers, only : randomNumberGeneratorClass
    implicit none
    type            (convexHull                )                                :: self
    double precision                            , dimension(:,:), intent(in   ) :: points
    logical                                     , optional      , intent(in   ) :: allowSubsampling
    class           (randomNumberGeneratorClass), optional      , intent(inout) :: randomNumberGenerator_
#ifdef QHULLAVAIL
    double precision                            , dimension(  :), allocatable   :: rankRandom
    integer         (c_size_t                  ), dimension(  :), allocatable   :: order
    integer         (c_long                    ), parameter                     :: countMaximum          =250000000_c_long
    class           (*                         ), pointer                       :: dummyPointer_
    integer                                                                     :: status
    integer         (c_size_t                  )                                :: countPoints                     , i
    logical                                                                     :: allowSubsampling_

    ! The default for `allowSubsampling` is set here, rather than by an `optionalArgument` directive, since the variable which
    ! that directive declares would be unused (and so give a compiler warning) when the qhull library is unavailable.
    allowSubsampling_=.false.
    if (present(allowSubsampling)) allowSubsampling_=allowSubsampling
    if (size(points,dim=1) /= 3) call Error_Report('3D points are required'//{introspection:location})
    allocate(self%qhull_)
    !![
    <workaround type="gfortran" PR="105807" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=105807" docformat="rst">
      <description>
      ICE when passing a derived type component to a class(*) function argument.
      </description>
    !!]
    !$ dummyPointer_     => self%qhull_
    !$ self%qhullManager =  resourceManager(dummyPointer_)
    !![
    </workaround>
    !!]
    countPoints=size(points,dim=2,kind=c_size_t)
    if (countPoints > countMaximum) then
       ! QHull uses a standard `c_int` for the number of points and other internal values. If we have more points than that, our
       ! only option is to subsample - if that is permitted. We limit the size of the subsample to 250,000,000 - this seems to
       ! allow QHull to work without overflows. Note that we retain the subsample of points in `self` - the QHull library retains
       ! only a pointer to the points and so we must maintain this subsample for as long as the convex hull is needed.
       if (allowSubsampling_) then          
          ! Generate a random ordering of points.
          if (.not.present(randomNumberGenerator_)) call Error_Report('subsampling requires a random number generator'//{introspection:location})
          allocate(rankRandom(countPoints))
          do i=1_c_size_t,countPoints
             rankRandom(i)=randomNumberGenerator_%uniformSample()
          end do
          allocate(order(countPoints))
          order=sortIndex(rankRandom)
          deallocate(rankRandom)
          allocate(self%pointsSubsample(3,countMaximum))
          do i=1,countMaximum
             self%pointsSubsample(:,i)=points(:,order(i))
          end do
          deallocate(order)
          self%qhull_%qhull_=convexHullConstructorC(int(countMaximum,kind=c_int),self%pointsSubsample,status)
       else
          call Error_Report('too many points for convex hull construction - you could set `allowSubsampling=.true.` to construct a convex hull from a subsample of points (consisting of a random sample of points with size equal to the maximum allowed)'//{introspection:location})
       end if
    else
       self%qhull_%qhull_=convexHullConstructorC(size(points,dim=2,kind=c_int),points,status)
    end if
    if (status /= 0) call Error_Report('convex hull construction failed'//{introspection:location}) 
#else
    !$GLC attributes unused :: points, allowSubsampling
    self%qhull_ => null()
#endif
    return
  end function convexHullConstructor

  subroutine qhullDestructor(self)
    !!{RST
    Destructor for ``qhull`` objects.
    !!}
#ifdef QHULLAVAIL
    use, intrinsic :: ISO_C_Binding, only : c_associated
#endif
    implicit none
    type(qhull), intent(inout) :: self
    
#ifdef QHULLAVAIL
    if (c_associated(self%qhull_)) call convexHullDestructorC(self%qhull_)
#else
    !$GLC attributes unused :: self
#endif
    return
  end subroutine qhullDestructor

  double precision function convexHullVolume(self)
    !!{RST
    Return the volume of a convex hull.
    !!}
#ifndef QHULLAVAIL
    use :: Error, only : Error_Report
#endif
    implicit none
    class(convexHull), intent(inout) :: self

#ifdef QHULLAVAIL
    convexHullVolume=convexHullVolumeC(self%qhull_%qhull_)
#else
    !$GLC attributes unused :: self
    convexHullVolume=0.0d0
    call Error_Report('qhull library is unavailable'//{introspection:location})
#endif
    return
  end function convexHullVolume
  
  logical function convexHullPointIsInHull(self,point)
    !!{RST
    Return the volume of a convex hull.
    !!}
#ifndef QHULLAVAIL
    use :: Error, only : Error_Report
#endif
    implicit none
    class(convexHull), intent(inout) :: self
    real (c_double  ), dimension(3)  :: point

#ifdef QHULLAVAIL
    convexHullPointIsInHull=convexHullPointIsInHullC(self%qhull_%qhull_,point)
#else
    !$GLC attributes unused :: self, point
    convexHullPointIsInHull=.false.
    call Error_Report('qhull library is unavailable'//{introspection:location})
#endif
    return
  end function convexHullPointIsInHull

  subroutine convexHullAssign(to,from)
    !!{RST
    Assignment operator for :galacticus-class:`convexHull` objects.
    !!}
    implicit none
    class(convexHull), intent(  out) :: to
    class(convexHull), intent(in   ) :: from

    to%qhull_       => from%qhull_
    to%qhullManager =  from%qhullManager
    return
  end subroutine convexHullAssign

end module Points_Convex_Hull
