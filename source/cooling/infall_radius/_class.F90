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
Contains a module that implements calculations of the infall radius for cooling calculations.
!!}

module Cooling_Infall_Radii
  !!{RST
  Provides a class that implements calculations of the infall radius for cooling calculations.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  implicit none
  private

  !![
  <functionClass docformat="rst">
   <name>coolingInfallRadius</name>
   <descriptiveName>Cooling Infall Radius</descriptiveName>
   <description>
   Class providing models of the infall radius (in Mpc)---the radius from which gas in the CGM actually falls in to join the
   galaxy disk or bulge. Different implementations take this to be, e.g., the cooling radius, the minimum of the cooling and
   freefall radii, or some other combination. The infall radius and its growth rate determine the angular momentum of accreting
   gas and hence the size of the resulting galactic disc.
   </description>
   <default>coolingRadius</default>
   <method name="radius" >
    <description>
    Return the infall radius (in units of Mpc) for the halo in ``node``, i.e. the radius within which cooled gas can fall inward
    and join the galaxy disk or bulge, determining the angular momentum of accreting gas. If ``time`` is given, quantities which
    depend on the current epoch are evaluated at that time rather than at the time of ``node``---this allows ``node`` to be a
    formation node, whose structure is frozen at its formation time, while the time available for cooling continues to grow.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout)           :: node</argument>
    <argument>double precision          , intent(in   ), optional :: time</argument>
   </method>
   <method name="radiusIncreaseRate" >
    <description>
    Return the rate at which the infall radius grows for ``node`` (in units of Mpc/Gyr). If ``time`` is given, quantities which
    depend on the current epoch are evaluated at that time rather than at the time of ``node``---this allows ``node`` to be a
    formation node, whose structure is frozen at its formation time, while the time available for cooling continues to grow.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout)           :: node</argument>
    <argument>double precision          , intent(in   ), optional :: time</argument>
   </method>
  </functionClass>
  !!]

end module Cooling_Infall_Radii
