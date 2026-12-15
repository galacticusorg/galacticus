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
Contains a module which implements a class for :term:`CGM` heating.
!!}

module Circumgalactic_Medium_Heating
  !!{RST
  Implements a class for :term:`CGM` heating.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  implicit none
  private

  !![
  <functionClass docformat="rst">
   <name>circumgalacticMediumHeating</name>
   <descriptiveName>Circumgalactic Medium Heating</descriptiveName>
   <description>
   Class providing models of the heating rate (in :math:`\mathrm{M}_\odot` (km/s)\ :math:`^2` Gyr\ :math:`^{-1}`) deposited into
   the :term:`CGM`. This may include contributions from AGN feedback, for example. The :term:`CGM` heating rate directly affects
   the cooling rate and hence the gas supply available for star formation in the central galaxy.
   </description>
   <default>zero</default>
   <method name="heatingRate" >
    <description>
    Compute the heating rate of the CGM [in units of :math:`\mathrm{M}_\odot \mathrm{km}^2\mathrm{s}^{-2}\mathrm{Gyr}^{-1}`].
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type(treeNode), intent(inout) :: node</argument>
   </method>
  </functionClass>
  !!]

end module Circumgalactic_Medium_Heating
