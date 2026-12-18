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
Contains a module which implements a class for calculations of Type Ia supernovae.
!!}

module Supernovae_Type_Ia
  !!{RST
  Implements a class for calculations of Type Ia supernovae.
  !!}
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionClass
  implicit none
  private

  !![
  <functionClass docformat="rst">
   <name>supernovaeTypeIa</name>
   <descriptiveName>Supernovae Type Ia</descriptiveName>
   <description>
   Class providing models of Type Ia supernovae from a stellar population, specifically the cumulative number of Type Ia events and the associated metal yield (iron-peak elements) as a function of initial stellar population mass, age, and metallicity. Type Ia supernovae are thermonuclear explosions of white dwarfs in binary systems and are the dominant source of iron in the universe. Their delay-time distribution governs the iron enrichment history of galaxies and is expected to vary across different prescriptions (e.g. power-law vs. single-degenerate vs. double-degenerate channels).
   </description>
   <default>nagashima2005</default>
   <method name="massInitialRange" >
    <description>
    Return the range of initial stellar masses that contribute to the Type Ia population.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <argument>class           (initialMassFunctionClass), intent(inout) :: initialMassFunction_                    </argument>
    <argument>double precision                          , intent(in   ) :: age                 , metallicity       </argument>
    <argument>double precision                          , intent(  out) :: massInitialMinimum  , massInitialMaximum</argument>
   </method>
   <method name="number" >
    <description>
    Return the cumulative number of Type Ia supernovae from a stellar population of the given ``initialMass``, ``age``, and ``metallicity``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>class           (initialMassFunctionClass), intent(inout), target :: initialMassFunction_                  </argument>
    <argument>double precision                          , intent(in   )         :: initialMass         , age, metallicity</argument>
   </method>
   <method name="massEjected" >
    <description>
    Return the cumulative mass returned to the interstellar medium by Type Ia supernovae from a stellar population of the given
    ``initialMass``, ``age``, and ``metallicity``, excluding any mass already counted as ejected by the evolution of single stars
    (see :galacticus-class:`stellarAstrophysicsClass`). For example, in a single-degenerate binary the material accreted by the
    white dwarf from its companion is already counted as ejected by the companion, so only the mass of the white dwarf itself is
    included here. This is normalized in the same way as the ``number`` method.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>class           (initialMassFunctionClass), intent(inout), target :: initialMassFunction_                  </argument>
    <argument>double precision                          , intent(in   )         :: initialMass         , age, metallicity</argument>
   </method>
   <method name="yield" >
    <description>
    Return the cumulative yield from Type Ia supernovae from a stellar population of the given ``initialMass``, ``age``, and ``metallicity``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class           (initialMassFunctionClass), intent(inout)           :: initialMassFunction_                  </argument>
    <argument>double precision                          , intent(in   )           :: initialMass         , age, metallicity</argument>
    <argument>integer                                   , intent(in   ), optional :: atomIndex                             </argument>
   </method>
  </functionClass>
  !!]

end module Supernovae_Type_Ia
