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
Implements a node property extractor class which estimates stellar mass from a luminosity and a fixed mass-to-light ratio.
!!}

  !![
  <nodePropertyExtractor name="nodePropertyExtractorMassStellarFromLuminosity" docformat="rst">
   <description>
   A property extractor that estimates the stellar mass of a node as it would be inferred observationally from its luminosity
   under a fixed mass-to-light ratio, :math:`M_\star = \Upsilon L / L_\odot`, where :math:`\Upsilon` is ``[massToLightRatio]``
   (in Solar units) and the luminosity, :math:`L`, is extracted by the ``[nodePropertyExtractor]`` (which must return a scalar
   luminosity in units of the AB zero-point, such as :galacticus-class:`nodePropertyExtractorLuminosityStellar`). The Solar
   luminosity in the same band is :math:`L_\odot = 10^{-0.4 M_\odot}` in the same units, where :math:`M_\odot` is
   ``[magnitudeAbsoluteSolar]``, the absolute magnitude of the Sun in that band, on the same photometric system as the
   luminosity. This allows model stellar masses to be compared with observed stellar masses which were estimated from a
   luminosity under an assumed mass-to-light ratio, rather than with the true stellar masses of model galaxies.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorScalar) :: nodePropertyExtractorMassStellarFromLuminosity
     !!{RST
     A property extractor class which estimates stellar mass from a luminosity and a fixed mass-to-light ratio.
     !!}
     private
     class           (nodePropertyExtractorClass), pointer :: nodePropertyExtractor_ => null()
     double precision                                      :: massToLightRatio                , magnitudeAbsoluteSolar, &
          &                                                   factorLuminosityToMass
   contains
     final     ::                massStellarFromLuminosityDestructor
     procedure :: extract     => massStellarFromLuminosityExtract
     procedure :: name        => massStellarFromLuminosityName
     procedure :: description => massStellarFromLuminosityDescription
     procedure :: unitsInSI   => massStellarFromLuminosityUnitsInSI
     procedure :: quantity    => massStellarFromLuminosityQuantity
     procedure :: units       => massStellarFromLuminosityUnits
  end type nodePropertyExtractorMassStellarFromLuminosity

  interface nodePropertyExtractorMassStellarFromLuminosity
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorMassStellarFromLuminosity` property extractor class.
     !!}
     module procedure massStellarFromLuminosityConstructorParameters
     module procedure massStellarFromLuminosityConstructorInternal
  end interface nodePropertyExtractorMassStellarFromLuminosity

contains

  function massStellarFromLuminosityConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorMassStellarFromLuminosity` property extractor class which takes a
    parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nodePropertyExtractorMassStellarFromLuminosity)                :: self
    type            (inputParameters                               ), intent(inout) :: parameters
    class           (nodePropertyExtractorClass                    ), pointer       :: nodePropertyExtractor_
    double precision                                                                :: massToLightRatio      , magnitudeAbsoluteSolar

    !![
    <inputParameter docformat="rst">
      <name>massToLightRatio</name>
      <defaultValue>1.0d0</defaultValue>
      <source>parameters</source>
      <description>
      The mass-to-light ratio, in Solar units, used to convert luminosity to stellar mass.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>magnitudeAbsoluteSolar</name>
      <source>parameters</source>
      <description>
      The absolute magnitude of the Sun in the band of the luminosity, on the same photometric system as the luminosity.
      </description>
    </inputParameter>
    <objectBuilder class="nodePropertyExtractor" name="nodePropertyExtractor_" source="parameters"/>
    !!]
    self=nodePropertyExtractorMassStellarFromLuminosity(massToLightRatio,magnitudeAbsoluteSolar,nodePropertyExtractor_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="nodePropertyExtractor_"/>
    !!]
    return
  end function massStellarFromLuminosityConstructorParameters

  function massStellarFromLuminosityConstructorInternal(massToLightRatio,magnitudeAbsoluteSolar,nodePropertyExtractor_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorMassStellarFromLuminosity` property extractor class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (nodePropertyExtractorMassStellarFromLuminosity)                        :: self
    double precision                                                , intent(in   )         :: massToLightRatio      , magnitudeAbsoluteSolar
    class           (nodePropertyExtractorClass                    ), intent(in   ), target :: nodePropertyExtractor_
    !![
    <constructorAssign variables="massToLightRatio, magnitudeAbsoluteSolar, *nodePropertyExtractor_"/>
    !!]

    select type (nodePropertyExtractor_)
    class is (nodePropertyExtractorScalar)
       ! A scalar property, as required.
    class default
       call Error_Report('the luminosity property must be a scalar'//{introspection:location})
    end select
    if (.not.massToLightRatio > 0.0d0) call Error_Report('`massToLightRatio` must be positive'//{introspection:location})
    ! Luminosities are in units of the AB zero-point, so the Solar luminosity in the same units is 10^(-0.4 M☉).
    self%factorLuminosityToMass=+massToLightRatio                    &
         &                      *10.0d0**(+0.4d0*magnitudeAbsoluteSolar)
    return
  end function massStellarFromLuminosityConstructorInternal

  subroutine massStellarFromLuminosityDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorMassStellarFromLuminosity` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self

    !![
    <objectDestructor name="self%nodePropertyExtractor_"/>
    !!]
    return
  end subroutine massStellarFromLuminosityDestructor

  double precision function massStellarFromLuminosityExtract(self,node,instance) result(massStellar)
    !!{RST
    Estimate the stellar mass of the node from its luminosity and the mass-to-light ratio.
    !!}
    implicit none
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout), target   :: self
    type (treeNode                                      ), intent(inout), target   :: node
    type (multiCounter                                  ), intent(inout), optional :: instance

    select type (nodePropertyExtractor_ => self%nodePropertyExtractor_)
    class is (nodePropertyExtractorScalar)
       massStellar=+self                  %factorLuminosityToMass                 &
            &      *nodePropertyExtractor_%extract               (node,instance)
    class default
       massStellar=+0.0d0
    end select
    return
  end function massStellarFromLuminosityExtract

  function massStellarFromLuminosityName(self) result(name)
    !!{RST
    Return the name of the stellar mass property.
    !!}
    implicit none
    type (varying_string                                )                :: name
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self
    !$GLC attributes unused :: self

    name=var_str('massStellarFromLuminosity')
    return
  end function massStellarFromLuminosityName

  function massStellarFromLuminosityDescription(self) result(description)
    !!{RST
    Return a description of the stellar mass property.
    !!}
    implicit none
    type (varying_string                                )                :: description
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self
    !$GLC attributes unused :: self

    description=var_str('The stellar mass inferred from the luminosity under a fixed mass-to-light ratio [M☉].')
    return
  end function massStellarFromLuminosityDescription

  double precision function massStellarFromLuminosityUnitsInSI(self) result(unitsInSI)
    !!{RST
    Return the units of the stellar mass property in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : massSolar
    implicit none
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self
    !$GLC attributes unused :: self

    unitsInSI=massSolar
    return
  end function massStellarFromLuminosityUnitsInSI

  function massStellarFromLuminosityQuantity(self) result(quantity)
    !!{RST
    Return the class of the stellar mass property.
    !!}
    use :: Output_Analyses_Options, only : outputAnalysisPropertyQuantityMass
    implicit none
    type (enumerationOutputAnalysisPropertyQuantityType)                :: quantity
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self
    !$GLC attributes unused :: self

    quantity=outputAnalysisPropertyQuantityMass
    return
  end function massStellarFromLuminosityQuantity

  function massStellarFromLuminosityUnits(self) result(units)
    !!{RST
    Return the units of the stellar mass property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type (unitType                                      )                :: units
    class(nodePropertyExtractorMassStellarFromLuminosity), intent(inout) :: self
    !$GLC attributes unused :: self

    units=unitType(self%unitsInSI(),description='Solar masses',quantity='solMass')
    return
  end function massStellarFromLuminosityUnits
