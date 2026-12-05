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

  !+    Contributions to this file made by:  Alex Merson, Claude.

  !!{RST
  Implements calculations of satellite merging times that are chosen to occur randomly between snapshots.
  !!}

  !![
  <satelliteMergingTimescales name="satelliteMergingTimescalesRandom" docformat="rst">
   <description>
   Returns a satellite merging timescale chosen randomly between the current snapshot time and the next snapshot time, providing a simple statistical prescription for satellite merging that avoids artificial synchronization with snapshot output times.

   Specifically, the time until merging is :math:`u (t_\mathrm{next}-t)`, where :math:`u` is a random number drawn from a uniform
   distribution between 0 and 1, :math:`t` is the current time of the satellite, and :math:`t_\mathrm{next}` is the time of the
   earliest ancestor of its host which exists later than :math:`t`. For a node which is not yet a satellite, :math:`t` is the time
   of infall, which is the time of its parent, so that the time until merging (which is then measured from the time of infall) is
   drawn from the same interval as it would be at infall. If no later ancestor exists the satellite never merges.
   </description>
  </satelliteMergingTimescales>
  !!]

  type, extends(satelliteMergingTimescalesClass) :: satelliteMergingTimescalesRandom
     !!{RST
     A class implementing satellite merging timescales that are chosen to occur randomly between snapshots.
     !!}
     private
   contains
     procedure :: timeUntilMerging => randomTimeUntilMerging
  end type satelliteMergingTimescalesRandom

  interface satelliteMergingTimescalesRandom
     !!{RST
     Constructors for the :galacticus-class:`satelliteMergingTimescalesRandom` satellite merging timescale class.
     !!}
     module procedure randomConstructorParameters
  end interface satelliteMergingTimescalesRandom

contains

  function randomConstructorParameters(parameters) result(self)
    !!{RST
    A constructor for the ``random`` satellite merging timescale class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(satelliteMergingTimescalesRandom)                  :: self
    type(inputParameters                 ), intent(inout) :: parameters

    self=satelliteMergingTimescalesRandom()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function randomConstructorParameters

  double precision function randomTimeUntilMerging(self,node,orbit)
    !!{RST
    Return a randomly chosen timescale for merging satellites.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    use :: Kepler_Orbits   , only : keplerOrbit
    implicit none
    class           (satelliteMergingTimescalesRandom), intent(inout) :: self
    type            (treeNode                        ), intent(inout) :: node
    type            (keplerOrbit                     ), intent(inout) :: orbit
    type            (treeNode                        ), pointer       :: nodeAncestor
    class           (nodeComponentBasic              ), pointer       :: basicAncestor, basicParent, &
         &                                                               basic
    double precision                                                  :: timeStart
    !$GLC attributes unused :: self, orbit

    ! Find the time from which the time until merging is measured. For a satellite this is its own current time (a host never
    ! evolves ahead of its satellites, except by rounding error). For a node which is not yet a satellite it is the time at which
    ! it will become one - that of its parent (a.k.a. descendant) node.
    basic       => node       %basic ()
    basicParent => node%parent%basic ()
    timeStart   =  max(                    &
         &             basic      %time(), &
         &             basicParent%time()  &
         &            )
    ! Find the time of the next snapshot - that of the first ancestor which exists later than this time.
    nodeAncestor => node%parent%parent
    do while (associated(nodeAncestor))
       basicAncestor => nodeAncestor%basic()
       if (basicAncestor%time() > timeStart) exit
       nodeAncestor  => nodeAncestor%parent
    end do
    ! Set the time until merging. If there is no later snapshot the satellite never merges.
    if (associated(nodeAncestor)) then
       randomTimeUntilMerging=+node%parent%hostTree%randomNumberGenerator_%uniformSample() &
            &                 *(                                                           &
            &                   +basicAncestor%time()                                      &
            &                   -timeStart                                                 &
            &                  )
    else
       randomTimeUntilMerging=satelliteMergeTimeInfinite
    end if
    return
  end function randomTimeUntilMerging
