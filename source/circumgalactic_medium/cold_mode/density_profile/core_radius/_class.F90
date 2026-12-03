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
Contains a module which provides a class that implements core radii for cored cold mode hot halo mass distributions.
!!}

module Circumgalactic_Medium_Cold_Mode_Density_Core_Radii
  !!{RST
  Provides a module which provides a class that implements core radii for cored cold mode hot halo mass distributions.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  private

  !![
  <functionClass docformat="rst">
   <name>circumgalacticMediumColdModeCoreRadius</name>
   <descriptiveName>Circumgalactic Medium Cold Mode Core Radii</descriptiveName>
   <description>
   Class providing the core radius (in Mpc) for cored cold-mode hot halo density profiles. Analogous to the
   :galacticus-class:`circumgalacticMediumCoreRadiusClass` for the hot component, this sets the inner flattening radius for the
   cold-mode gas distribution. The core radius may be expressed, for example, as a fraction of a characteristic halo length scale
   (e.g. virial radius) and affects the central density and cooling rate of the cold-mode component.
   </description>
   <default>virialFraction</default>
   <method name="radius" >
    <description>
    Return the core radius of the hot halo mass distribution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type(treeNode), intent(inout) :: node</argument>
   </method>
  </functionClass>
  !!]

end module Circumgalactic_Medium_Cold_Mode_Density_Core_Radii
