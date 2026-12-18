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
Contains a module that implements calculations of the cooling radius.
!!}

module Cooling_Radii
  !!{RST
  Provides a class that implements calculations of the cooling radius.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  implicit none
  private

  !![
  <functionClass docformat="rst">
   <name>coolingRadius</name>
   <descriptiveName>Cooling Radii</descriptiveName>
   <description>
   Class providing models of the cooling radius (in Mpc) for gas in the CGM surrounding a galaxy, defined as the radius within
   which gas can radiate its thermal energy within a specified cooling time. Gas inside the cooling radius is expected to have
   cooled and infallen onto the galaxy, driving star formation. The growth rate of the cooling radius determines the rate at which
   new gas becomes available to cool, and together with the freefall radius sets which cooling regime (rapid cooling
   vs. quasi-static) applies to a given halo.
   </description>
   <default>simple</default>
   <method name="radius" >
    <description>
    Returns the cooling radius for gas in the hot atmosphere surrounding the galaxy in ``node`` in units of Mpc. If ``time`` is
    given, quantities which depend on the current epoch are evaluated at that time rather than at the time of ``node``---this
    allows ``node`` to be a formation node, whose structure is frozen at its formation time, while the time available for cooling
    continues to grow.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>type            (treeNode), intent(inout), target   :: node</argument>
    <argument>double precision          , intent(in   ), optional :: time</argument>
   </method>
   <method name="radiusGrowthRate" >
    <description>
    Returns the rate of increase of the cooling radius for gas in the hot atmosphere surrounding the galaxy in ``node`` in units
    of Mpc/Gyr. If ``time`` is given, quantities which depend on the current epoch are evaluated at that time rather than at the
    time of ``node``---this allows ``node`` to be a formation node, whose structure is frozen at its formation time, while the
    time available for cooling continues to grow.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type            (treeNode), intent(inout)           :: node</argument>
    <argument>double precision          , intent(in   ), optional :: time</argument>
   </method>
  </functionClass>
  !!]

end module Cooling_Radii
