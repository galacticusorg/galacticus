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
Contains a module which provides a hot halo cold mode mass distribution class.
!!}

module Circumgalactic_Medium_Cold_Mode_Mass_Distributions
  !!{RST
  Provides an object which provides a hot halo cold mode mass distribution class.
  !!}
  use :: Galacticus_Nodes          , only : treeNode
  use :: Mass_Distributions        , only : massDistributionClass
  use :: Galactic_Structure_Options, only : enumerationWeightByType
  private

  !![
  <functionClass docformat="rst">
   <name>circumgalacticMediumColdModeMassDistribution</name>
   <descriptiveName>Circumgalactic Medium Cold Mode Mass Distributions</descriptiveName>
   <description>
   Class providing the radial mass distribution of cold-mode gas in the hot halo, returned as a :galacticus-class:`massDistributionClass` object. In massive halos at high redshift, a fraction of the infalling gas may remain in dense, cold filaments rather than shock-heating to the virial temperature. This class models the spatial distribution of that cold-mode component, which can be compared with the hot halo profile to determine the rate of cold-mode accretion onto the central galaxy.
   </description>
   <default>betaProfile</default>
   <method name="get" >
    <description>
    Return the mass distribution of the hot halo cold mode component.
    </description>
    <type>class(massDistributionClass)</type>
    <pass>yes</pass>
    <argument>type   (treeNode               ), intent(inout)           :: node       </argument>
    <argument>type   (enumerationWeightByType), intent(in   ), optional :: weightBy   </argument>
    <argument>integer                         , intent(in   ), optional :: weightIndex</argument>
   </method>
  </functionClass>
  !!]

end module Circumgalactic_Medium_Cold_Mode_Mass_Distributions
