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
An implementation of the CGM outflow reincorporation class in which reincorporation occurs on a multiple of the halo dynamical
timescale.
!!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <circumgalacticMediumOutflowReincorporation name="circumgalacticMediumOutflowReincorporationHaloDynamicalTime" docformat="rst">
   <description>
   An implementation of the CGM outflow reincorporation class in which reincorporation occurs on a multiple of the halo dynamical
   timescale.
   </description>
  </circumgalacticMediumOutflowReincorporation>
  !!]
  type, extends(circumgalacticMediumOutflowReincorporationClass) :: circumgalacticMediumOutflowReincorporationHaloDynamicalTime
     !!{RST
     An implementation of the CGM outflow reincorporation class in which reincorporation occurs on a multiple of the halo
     dynamical timescale.
     !!}
     private
     double precision                                    :: multiplier
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::         haloDynamicalTimeDestructor
     procedure :: rate => haloDynamicalTimeRate
  end type circumgalacticMediumOutflowReincorporationHaloDynamicalTime

  interface circumgalacticMediumOutflowReincorporationHaloDynamicalTime
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumOutflowReincorporationHaloDynamicalTime` CGM outflow
     reincorporation class.
     !!}
     module procedure haloDynamicalTimeConstructorParameters
     module procedure haloDynamicalTimeConstructorInternal
  end interface circumgalacticMediumOutflowReincorporationHaloDynamicalTime

contains

  function haloDynamicalTimeConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``haloDynamicalTime`` CGM outflow reincorporation class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumOutflowReincorporationHaloDynamicalTime)                :: self
    type            (inputParameters                                            ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                                   ), pointer       :: darkMatterHaloScale_
    double precision                                                                             :: multiplier

    !![
    <inputParameter docformat="rst">
      <name>multiplier</name>
      <defaultValue>5.0d0</defaultValue>
      <description>
      Specifies the rate at which reheated mass is returned to the hot phase in units of the inverse halo dynamical time.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    !!]
    self=circumgalacticMediumOutflowReincorporationHaloDynamicalTime(multiplier,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function haloDynamicalTimeConstructorParameters

  function haloDynamicalTimeConstructorInternal(multiplier,darkMatterHaloScale_) result(self)
    !!{RST
    Default constructor for the ``haloDynamicalTime`` CGM outflow reincorporation class.
    !!}
    implicit none
    type            (circumgalacticMediumOutflowReincorporationHaloDynamicalTime)           :: self
    double precision                                                , intent(in   )         :: multiplier
    class           (darkMatterHaloScaleClass                      ), intent(in   ), target :: darkMatterHaloScale_
    !![
    <constructorAssign variables="multiplier, *darkMatterHaloScale_"/>
    !!]

    return
  end function haloDynamicalTimeConstructorInternal

  subroutine haloDynamicalTimeDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumOutflowReincorporationHaloDynamicalTime` CGM outflow reincorporation
    class.
    !!}
    implicit none
    type(circumgalacticMediumOutflowReincorporationHaloDynamicalTime), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_" />
    !!]
    return
  end subroutine haloDynamicalTimeDestructor

  double precision function haloDynamicalTimeRate(self,node)
    !!{RST
    Return the rate of mass reincorporation for outflowed gas in the CGM.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentCGM, treeNode
    implicit none
    class(circumgalacticMediumOutflowReincorporationHaloDynamicalTime), intent(inout) :: self
    type (treeNode                                                   ), intent(inout) :: node
    class(nodeComponentCGM                                           ), pointer       :: CGM

    CGM                   =>  node%CGM                                    (    )
    haloDynamicalTimeRate =  +CGM %outflowedMass                          (    )  &
         &                   *self%multiplier                                     &
         &                   /self%darkMatterHaloScale_%timescaleDynamical(node)
    return
  end function haloDynamicalTimeRate
