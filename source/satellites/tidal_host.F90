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
Contains a module which finds the host halo whose tidal field acts on a satellite.
!!}

module Satellite_Tidal_Hosts
  !!{RST
  Finds the host halo whose tidal field acts on a satellite, including before the satellite's infall.
  !!}
  implicit none
  private
  public :: Satellite_Tidal_Host

contains

  function Satellite_Tidal_Host(node) result(nodeHost)
    !!{RST
    Return a pointer to the host halo whose tidal field acts on ``node``. All calculations of the tidal effects of a host on a
    given ``node`` should use this function, such that they consistently use the same host.

    For satellites this is the node with which they will merge. For nodes which are not yet satellites (for which tidal effects may
    be computed prior to infall) it is the progenitor, at the time of ``node``, of the halo into which the branch containing
    ``node`` will fall. (Note that the ``mergesWith`` method is not suitable for such nodes: in the absence of a specific merge
    target it returns the parent of ``node`` which, if ``node`` is a primary progenitor, is its own descendant.)

    Nodes on the main branch of their tree have no host---it is an error to call this function for such nodes.
    !!}
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    type (treeNode          ), pointer               :: nodeHost
    type (treeNode          ), intent(inout), target :: node
    class(nodeComponentBasic), pointer               :: basic   , basicHost

    if (node%isSatellite()) then
       ! For satellites, use the node with which they will merge.
       nodeHost => node%mergesWith()
    else
       ! Walk up the branch to find the node with which this node will merge.
       nodeHost => node
       do while (nodeHost%isPrimaryProgenitor())
          nodeHost => nodeHost%parent
       end do
       if (.not.associated(nodeHost%parent)) call Error_Report('nodes on the main branch have no host'//{introspection:location})
       nodeHost  => nodeHost%parent%firstChild
       ! Follow that node back through its progenitors until we find the node at the corresponding time.
       basic     => node    %basic()
       basicHost => nodeHost%basic()
       do while (basicHost%time() > basic%time())
          if (.not.associated(nodeHost%firstChild)) exit
          nodeHost  => nodeHost%firstChild
          basicHost => nodeHost%basic     ()
       end do
    end if
    return
  end function Satellite_Tidal_Host

end module Satellite_Tidal_Hosts
