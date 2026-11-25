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
  Implements a property extractor class which extracts the radius at which the maximum velocity is reached in the dark matter-only density profile.
  !!}

  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMO, darkMatterProfileDMOClass

  !![
  <nodePropertyExtractor name="nodePropertyExtractorRadiusVelocityMaximum" docformat="rst">
   <description>
   Extracts the radius at which the circular velocity reaches its maximum value in the dark matter-only density profile of each halo, a key structural parameter that characterizes halo concentration and mass distribution.
   </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorScalar) :: nodePropertyExtractorRadiusVelocityMaximum
     !!{RST
     A property extractor class which extracts the radius at which the maximum velocity is reached in the dark matter-only density profile.
     !!}
     private
     class(darkMatterProfileDMOClass), pointer :: darkMatterProfileDMO_ => null()
     ! Name of the property.
     type (varying_string           )          :: propertyName
   contains
     final     ::                radiusVelocityMaximumDestructor
     procedure :: extract     => radiusVelocityMaximumExtract
     procedure :: name        => radiusVelocityMaximumName
     procedure :: description => radiusVelocityMaximumDescription
     procedure :: unitsInSI   => radiusVelocityMaximumUnitsInSI
     procedure :: units       => radiusVelocityMaximumUnits
  end type nodePropertyExtractorRadiusVelocityMaximum

  interface nodePropertyExtractorRadiusVelocityMaximum
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorRadiusVelocityMaximum` property extractor class.
     !!}
     module procedure radiusVelocityMaximumConstructorParameters
     module procedure radiusVelocityMaximumConstructorInternal
  end interface nodePropertyExtractorRadiusVelocityMaximum

contains

  function radiusVelocityMaximumConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorRadiusVelocityMaximum` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (nodePropertyExtractorRadiusVelocityMaximum)                :: self
    type (inputParameters                           ), intent(inout) :: parameters
    class(darkMatterProfileDMOClass                 ), pointer       :: darkMatterProfileDMO_
    type (varying_string                            )                :: propertyName

    !![
    <inputParameter docformat="rst">
      <name>propertyName</name>
      <defaultValue>var_str('RadiusVelocityMaximum')</defaultValue>
      <source>parameters</source>
      <description>
      The suffix of the name of the output property, which is named ``darkMatterProfileDMO`` followed by this suffix. Set it to
      distinguish multiple instances of this extractor.
      </description>
    </inputParameter>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=nodePropertyExtractorRadiusVelocityMaximum(propertyName,darkMatterProfileDMO_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function radiusVelocityMaximumConstructorParameters

  function radiusVelocityMaximumConstructorInternal(propertyName,darkMatterProfileDMO_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorRadiusVelocityMaximum` property extractor class.
    !!}
    implicit none
    type (nodePropertyExtractorRadiusVelocityMaximum)                        :: self
    class(darkMatterProfileDMOClass                 ), intent(in   ), target :: darkMatterProfileDMO_
    type (varying_string                            ), intent(in   )         :: propertyName
    !![
    <constructorAssign variables="propertyName,*darkMatterProfileDMO_"/>
    !!]

    return
  end function radiusVelocityMaximumConstructorInternal

  subroutine radiusVelocityMaximumDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorRadiusVelocityMaximum` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorRadiusVelocityMaximum), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine radiusVelocityMaximumDestructor

  double precision function radiusVelocityMaximumExtract(self,node,instance)
    !!{RST
    Implement a radius of maximum velocity output analysis.
    !!}
    use :: Galacticus_Nodes  , only : nodeComponentBasic   , treeNode
    use :: Mass_Distributions, only : massDistributionClass
    implicit none
    class(nodePropertyExtractorRadiusVelocityMaximum), intent(inout), target   :: self
    type (treeNode                                  ), intent(inout), target   :: node
    type (multiCounter                              ), intent(inout), optional :: instance
    class(massDistributionClass                     )               , pointer  :: massDistribution_
    !$GLC attributes unused :: instance

    massDistribution_            => self             %darkMatterProfileDMO_%get                       (node)
    radiusVelocityMaximumExtract =  massDistribution_                      %radiusRotationCurveMaximum(    )
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    return
  end function radiusVelocityMaximumExtract

  function radiusVelocityMaximumName(self)
    !!{RST
    Return the name of the radius of maximum velocity property.
    !!}
    implicit none
    type (varying_string                            )                :: radiusVelocityMaximumName
    class(nodePropertyExtractorRadiusVelocityMaximum), intent(inout) :: self
    !$GLC attributes unused :: self

    radiusVelocityMaximumName=var_str('darkMatterProfileDMO'//char(self%propertyName))
    return
  end function radiusVelocityMaximumName

  function radiusVelocityMaximumDescription(self)
    !!{RST
    Return a description of the radius of maximum velocity property.
    !!}
    implicit none
    type (varying_string                            )                :: radiusVelocityMaximumDescription
    class(nodePropertyExtractorRadiusVelocityMaximum), intent(inout) :: self
    !$GLC attributes unused :: self

    radiusVelocityMaximumDescription=var_str('Radius of the maximum rotation velocity of the dark matter profile [Mpc].')
    return
  end function radiusVelocityMaximumDescription

  double precision function radiusVelocityMaximumUnitsInSI(self)
    !!{RST
    Return the units of the radius of maximum velocity property in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : megaParsec
    implicit none
    class(nodePropertyExtractorRadiusVelocityMaximum), intent(inout) :: self
    !$GLC attributes unused :: self

    radiusVelocityMaximumUnitsInSI=megaParsec
    return
  end function radiusVelocityMaximumUnitsInSI

  function radiusVelocityMaximumUnits(self) result(units)
    !!{RST
    Return the units of the radiusVelocityMaximum property.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type (unitType                                  )                :: units
    class(nodePropertyExtractorRadiusVelocityMaximum), intent(inout) :: self
    !$GLC attributes unused :: self

    units=unitType(self%unitsInSI(),description='Mpc',quantity='Mpc')
    return
  end function radiusVelocityMaximumUnits
