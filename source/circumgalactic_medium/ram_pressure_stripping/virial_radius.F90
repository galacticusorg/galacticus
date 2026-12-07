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
  Implements a class for ram pressure stripping which simply returns the virial radius.
  !!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <circumgalacticMediumRamPressureStripping name="circumgalacticMediumRamPressureStrippingVirialRadius" docformat="rst">
   <description>
   A hot halo ram pressure stripping class which sets the ram pressure stripping radius equal to the virial radius of the halo. The effectively results in no ram pressure stripping.
   </description>
  </circumgalacticMediumRamPressureStripping>
  !!]
  type, extends(circumgalacticMediumRamPressureStrippingClass) :: circumgalacticMediumRamPressureStrippingVirialRadius
     !!{RST
     Implementation of a hot halo ram pressure stripping class which simply returns the virial radius.
     !!}
     private
     class(darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::                   virialRadiusDestructor
     procedure :: radiusStripped => virialRadiusRadiusStripped
  end type circumgalacticMediumRamPressureStrippingVirialRadius

  interface circumgalacticMediumRamPressureStrippingVirialRadius
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumRamPressureStrippingVirialRadius` hot halo ram pressure stripping class.
     !!}
     module procedure virialRadiusConstructorParameters
     module procedure virialRadiusConstructorInternal
  end interface circumgalacticMediumRamPressureStrippingVirialRadius

contains

  function virialRadiusConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingVirialRadius` hot halo ram pressure stripping class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumRamPressureStrippingVirialRadius)                :: self
    type (inputParameters                                     ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass                            ), pointer       :: darkMatterHaloScale_

    !![
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    !!]
    self=circumgalacticMediumRamPressureStrippingVirialRadius(darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function virialRadiusConstructorParameters

  function virialRadiusConstructorInternal(darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingVirialRadius` hot halo ram pressure stripping class.
    !!}
    implicit none
    type (circumgalacticMediumRamPressureStrippingVirialRadius)                        :: self
    class(darkMatterHaloScaleClass                            ), intent(in   ), target :: darkMatterHaloScale_
    !![
    <constructorAssign variables="*darkMatterHaloScale_"/>
    !!]

    return
  end function virialRadiusConstructorInternal

  subroutine virialRadiusDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingVirialRadius` hot halo ram pressure stripping class.
    !!}
    implicit none
    type(circumgalacticMediumRamPressureStrippingVirialRadius), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine virialRadiusDestructor

  double precision function virialRadiusRadiusStripped(self,node)
    !!{RST
    Return the ram pressure stripping radius which is assumed to be equal to the virial radius.
    !!}
    implicit none
    class(circumgalacticMediumRamPressureStrippingVirialRadius), intent(inout), target :: self
    type (treeNode                                            ), intent(inout), target :: node

    virialRadiusRadiusStripped=self%darkMatterHaloScale_%radiusVirial(node)
    return
  end function virialRadiusRadiusStripped
