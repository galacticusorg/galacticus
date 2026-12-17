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

  !+    Contributions to this file made by: Sachi Weerasooriya

!!{RST
Contains a module which provides a class that implements calculations of escape fractions from HII regions.
!!}
  
module HII_Region_Escape_Fraction
  !!{RST
  Provides a class that implements calculations of escape fractions from HII regions.
  !!}
  private
  
  !![
  <functionClass docformat="rst">
   <name>hiiRegionEscapeFraction</name>
   <descriptiveName>HII Regions Escape Fractions</descriptiveName>
   <description>
   Class providing models of the escape fraction :math:`f_\mathrm{esc}` of light from individual H**ii** regions---the fraction of
   the light produced by their stars that escapes the H**ii** region into the surrounding :term:`ISM` or :term:`IGM` without being
   processed by the region. The escape fraction is returned as a function of H**ii** region age, reflecting the time evolution as
   stellar winds and supernovae clear channels through the surrounding gas.

   The escape fraction is a *covering fraction*: light escapes through holes in the H**ii** region, and so the same fraction
   escapes, unprocessed, at all wavelengths. The remaining fraction, :math:`1-f_\mathrm{esc}`, passes through a radiation-bounded
   H**ii** region, which absorbs all of its hydrogen-ionizing (Lyman-continuum) photons, and some of its longer wavelength light
   (see :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption`). For hydrogen-ionizing photons alone,
   :math:`f_\mathrm{esc}` is therefore the usual escape fraction of ionizing photons.
   </description>
   <default>fixed</default>
   <method name="escapeFraction" >
    <description>
    Returns the escape (covering) fraction of light from H**ii** regions of the given age (in Gyr).
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: ageHIIRegion </argument>
   </method>
  </functionClass>
  !!]

end module HII_Region_Escape_Fraction
