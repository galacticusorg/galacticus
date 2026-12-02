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
  Implements a class for the timescale of ram pressure stripping of hot halos in which the timescale is equal to the halo dynamical timescale.
  !!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <circumgalacticMediumRamPressureTimescale name="circumgalacticMediumRamPressureTimescaleHaloDynamicalTime" docformat="rst">
   <description>
   A hot halo ram pressure timescale class in which the timescale is equal to the halo dynamical time of the associated halo.
   </description>
  </circumgalacticMediumRamPressureTimescale>
  !!]
  type, extends(circumgalacticMediumRamPressureTimescaleClass) :: circumgalacticMediumRamPressureTimescaleHaloDynamicalTime
     !!{RST
     Implementation of a hot halo ram pressure timescale class in which the timescale is equal to the halo dynamical time.
     !!}
     private
     class(darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::              haloDynamicalTimeDestructor
     procedure :: timescale => haloDynamicalTimeTimescale
  end type circumgalacticMediumRamPressureTimescaleHaloDynamicalTime

  interface circumgalacticMediumRamPressureTimescaleHaloDynamicalTime
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleHaloDynamicalTime` hot halo ram pressure timescale class.
     !!}
     module procedure haloDynamicalTimeConstructorParameters
     module procedure haloDynamicalTimeConstructorInternal
  end interface circumgalacticMediumRamPressureTimescaleHaloDynamicalTime

contains

  function haloDynamicalTimeConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleHaloDynamicalTime` hot halo ram pressure timescale class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumRamPressureTimescaleHaloDynamicalTime)                :: self
    type (inputParameters                                          ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass                                 ), pointer       :: darkMatterHaloScale_


    !![
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    !!]
    self=circumgalacticMediumRamPressureTimescaleHaloDynamicalTime(darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function haloDynamicalTimeConstructorParameters

  function haloDynamicalTimeConstructorInternal(darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleHaloDynamicalTime` hot halo ram pressure timescale class.
    !!}
    implicit none
    type (circumgalacticMediumRamPressureTimescaleHaloDynamicalTime)                        :: self
    class(darkMatterHaloScaleClass                                 ), intent(in   ), target :: darkMatterHaloScale_
    !![
    <constructorAssign variables="*darkMatterHaloScale_"/>
    !!]

    return
  end function haloDynamicalTimeConstructorInternal

  subroutine haloDynamicalTimeDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumRamPressureTimescaleHaloDynamicalTime` hot halo ram pressure timescale class.
    !!}
    implicit none
    type(circumgalacticMediumRamPressureTimescaleHaloDynamicalTime), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine haloDynamicalTimeDestructor

  double precision function haloDynamicalTimeTimescale(self,node)
    !!{RST
    Return a ram pressure timescale due to the hot halo assuming that it equals the halo dynamical time.
    !!}
    implicit none
    class(circumgalacticMediumRamPressureTimescaleHaloDynamicalTime), intent(inout) :: self
    type (treeNode                                                 ), intent(inout) :: node

    haloDynamicalTimeTimescale=self%darkMatterHaloScale_%timescaleDynamical(node)
    return
  end function haloDynamicalTimeTimescale
