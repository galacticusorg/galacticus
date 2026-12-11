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
Contains a module which provides a class that implements reincorporation of outflowed mass into the hot phase of the CGM.
!!}

module Circumgalactic_Medium_Outflows_Reincorporations
  !!{RST
  Provides a class that implements reincorporation of outflowed mass into the hot phase of the CGM.
  !!}
  use :: Galacticus_Nodes, only : treeNode
  private

  !![
  <functionClass docformat="rst">
   <name>circumgalacticMediumOutflowReincorporation</name>
   <descriptiveName>Circumgalactic Medium Outflow Reincorporation</descriptiveName>
   <description>
   Class providing models of the mass reincorporation rate (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`) at which gas that was
   previously ejected from the galaxy by supernova or AGN feedback (into the outflowed reservoir of the CGM) is returned to the
   hot phase of the CGM. Outflowed gas that escapes the halo but remains bound to the larger structure eventually falls back. The
   reincorporation timescale controls the delayed recycling of ejected gas and has a significant effect on the stellar mass---halo
   mass relation, particularly at low masses.
   </description>
   <default>haloDynamicalTime</default>
   <method name="rate" >
    <description>
    Return the rate at which outflowed mass is being reincorporated into the hot phase of the CGM.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>type(treeNode), intent(inout) :: node</argument>
   </method>
  </functionClass>
  !!]

end module Circumgalactic_Medium_Outflows_Reincorporations
