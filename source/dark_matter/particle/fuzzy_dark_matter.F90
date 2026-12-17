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
Implements a fuzzy dark matter particle class.
!!}

  !![
  <darkMatterParticle name="darkMatterParticleFuzzyDarkMatter" docformat="rst">
   <description>
   Provides a fuzzy dark matter particle, representing an ultralight axion-like boson whose quantum pressure suppresses structure on small scales. The particle mass in units of :math:`10^{-22}` eV is set by ``[mass]``, and the fraction of the total dark matter density in this component by ``[densityFraction]``.
   </description>
  </darkMatterParticle>
  !!]
  type, extends(darkMatterParticleClass) :: darkMatterParticleFuzzyDarkMatter
     !!{RST
     A fuzzy dark matter particle class.
     !!}
     private
     ! The mass is stored in the units of the [mass] parameter (10⁻²² eV), so that the generated descriptor describes it in
     ! those units. It is converted to keV by the mass() method.
     double precision :: massValue, densityFractionValue
   contains
     !![
     <methods docformat="rst">
       <method description="Return the density fraction of the fuzzy dark matter with respect to the total dark matter density." method="densityFraction" />
     </methods>
     !!]
     procedure :: mass            => fuzzyDMMass
     procedure :: densityFraction => fuzzyDMDensityFraction
  end type darkMatterParticleFuzzyDarkMatter

  interface darkMatterParticleFuzzyDarkMatter
     !!{RST
     Constructors for the :galacticus-class:`darkMatterParticleFuzzyDarkMatter` dark matter particle class.
     !!}
     module procedure fuzzyDMConstructorParameters
     module procedure fuzzyDMConstructorInternal
  end interface darkMatterParticleFuzzyDarkMatter

contains

  function fuzzyDMConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`darkMatterParticleFuzzyDarkMatter` dark matter particle class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (darkMatterParticleFuzzyDarkMatter)                :: self
    type            (inputParameters                  ), intent(inout) :: parameters
    double precision                                                   :: massValue , densityFractionValue

    !![
    <inputParameter docformat="rst">
      <name>mass</name>
      <source>parameters</source>
      <variable>massValue</variable>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The mass (in units of :math:`10^{-22}` eV) of the fuzzy dark matter particle.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>densityFraction</name>
      <source>parameters</source>
      <variable>densityFractionValue</variable>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The density fraction of the fuzzy dark matter with respect to the total dark matter density.
      </description>
    </inputParameter>
    !!]
    self=darkMatterParticleFuzzyDarkMatter(massValue,densityFractionValue)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function fuzzyDMConstructorParameters

  function fuzzyDMConstructorInternal(mass,densityFraction) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`darkMatterParticleFuzzyDarkMatter` dark matter particle class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (darkMatterParticleFuzzyDarkMatter)                :: self
    double precision                                   , intent(in   ) :: mass, densityFraction

    if (.not. mass            > 0.0d0                                ) call Error_Report('`mass` must be positive'                     //{introspection:location})
    if (.not.(densityFraction > 0.0d0 .and. densityFraction <= 1.0d0)) call Error_Report('`densityFraction` must be in the range (0,1]'//{introspection:location})
    self%massValue           =mass
    self%densityFractionValue=densityFraction
    return
  end function fuzzyDMConstructorInternal

  double precision function fuzzyDMMass(self)
    !!{RST
    Return the mass, in units of keV, of a fuzzy dark matter particle.
    !!}
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (darkMatterParticleFuzzyDarkMatter), intent(inout) :: self
    double precision                                   , parameter     :: massUnitsFuzzyDM=1.0d-22/kilo

    fuzzyDMMass=+self%massValue        &
         &      *     massUnitsFuzzyDM
    return
  end function fuzzyDMMass

  double precision function fuzzyDMDensityFraction(self)
    !!{RST
    Return the density fraction of the fuzzy dark matter with respect to the total dark matter density.
    !!}
    implicit none
    class(darkMatterParticleFuzzyDarkMatter), intent(inout) :: self

    fuzzyDMDensityFraction=self%densityFractionValue
    return
  end function fuzzyDMDensityFraction
