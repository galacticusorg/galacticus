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
  Implements a node operator class that performs tidal heating in spheroids.
  !!}
  
  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass
  use :: Satellites_Tidal_Fields, only : satelliteTidalFieldClass

  !![
  <nodeOperator name="nodeOperatorTidalHeatingSpheroids" docformat="rst">
   <description>
   Computes tidal heating of satellite galaxy spheroids by the tidal field of the host halo. The heating is applied as a torque which increases the (pseudo-)angular momentum of the spheroid, and so causes it to expand:

   .. math::

      \dot{J}_\mathrm{spheroid} = |\mathcal{T}| ( M_\mathrm{spheroid, gas} + M_\mathrm{spheroid, stars} ) r_\mathrm{spheroid}^2,

   where :math:`\mathcal{T}` is the radial tidal tensor evaluated at pericenter (see :galacticus-class:`satelliteTidalFieldClass`), and :math:`r_\mathrm{spheroid}` is the scale radius of the spheroid. This node operator can not be used together with heating of the spheroid by a :galacticus-class:`galacticComponentHeatingClass` (other than :galacticus-class:`galacticComponentHeatingNone`). No heating is applied if the spheroid has non-positive mass or radius, if its radius already exceeds the virial radius of the halo, or if its angular momentum already exceeds :math:`(M_\mathrm{spheroid, gas} + M_\mathrm{spheroid, stars}) r_\mathrm{virial} V_\mathrm{virial}`.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorTidalHeatingSpheroids
     !!{RST
     A node operator class that performs tidal heating in spheroids.
     !!}
     private
     class(satelliteTidalFieldClass), pointer :: satelliteTidalField_ => null()
     class(darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::                          tidalHeatingSpheroidsDestructor
     procedure :: differentialEvolution => tidalHeatingSpheroidsDifferentialEvolution
     procedure :: torque                => tidalHeatingSpheroidsTorque
  end type nodeOperatorTidalHeatingSpheroids

  interface nodeOperatorTidalHeatingSpheroids
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorTidalHeatingSpheroids` node operator class.
     !!}
     module procedure tidalHeatingSpheroidsConstructorParameters
     module procedure tidalHeatingSpheroidsConstructorInternal
  end interface nodeOperatorTidalHeatingSpheroids

contains
  
  function tidalHeatingSpheroidsConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorTidalHeatingSpheroids` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorTidalHeatingSpheroids)                :: self
    type (inputParameters                  ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass         ), pointer       :: darkMatterHaloScale_
    class(satelliteTidalFieldClass         ), pointer       :: satelliteTidalField_

    !![
    <modelExclusive name="spheroid:tidalHeating" description="tidal heating of spheroids by the `tidalHeatingSpheroids` node operator (&lt;nodeOperator value=&quot;tidalHeatingSpheroids&quot;/&gt;)"/>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="satelliteTidalField" name="satelliteTidalField_" source="parameters"/>
    !!]
    self=nodeOperatorTidalHeatingSpheroids(darkMatterHaloScale_,satelliteTidalField_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="satelliteTidalField_"/>
    !!]
    return
  end function tidalHeatingSpheroidsConstructorParameters

  function tidalHeatingSpheroidsConstructorInternal(darkMatterHaloScale_,satelliteTidalField_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorTidalHeatingSpheroids` node operator class.
    !!}
    implicit none
    type (nodeOperatorTidalHeatingSpheroids)                        :: self
    class(darkMatterHaloScaleClass         ), intent(in   ), target :: darkMatterHaloScale_
    class(satelliteTidalFieldClass         ), intent(in   ), target :: satelliteTidalField_
    !![
    <constructorAssign variables="*darkMatterHaloScale_, *satelliteTidalField_"/>
    !!]

    return
  end function tidalHeatingSpheroidsConstructorInternal

  subroutine tidalHeatingSpheroidsDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorTidalHeatingSpheroids` node operator class.
    !!}
    implicit none
    type(nodeOperatorTidalHeatingSpheroids), intent(inout) :: self
    
    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%satelliteTidalField_"/>
    !!]
    return
  end subroutine tidalHeatingSpheroidsDestructor
  
  subroutine tidalHeatingSpheroidsDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Apply tidal heating to a spheroid.
    !!}
    use :: Galacticus_Nodes, only : propertyInactive, nodeComponentSpheroid
    implicit none
    class           (nodeOperatorTidalHeatingSpheroids), intent(inout), target  :: self
    type            (treeNode                         ), intent(inout), target  :: node
    logical                                            , intent(inout)          :: interrupt
    procedure       (interruptTask                    ), intent(inout), pointer :: functionInterrupt
    integer                                            , intent(in   )          :: propertyType
    class           (nodeComponentSpheroid            )               , pointer :: spheroid

    ! Do nothing during inactive property solving.
    if     (propertyInactive(propertyType)      ) return
    ! Return if the node is not a satellite.
    if     (.not.node%isSatellite()             ) return
    ! Return if the spheroid is unphysical.
    spheroid => node%spheroid()
    if     (    spheroid%angularMomentum() < 0.0d0 &
         & .or. spheroid%radius         () < 0.0d0 &
         & .or. spheroid%massGas        () < 0.0d0 &
         & .or. spheroid%massStellar    () < 0.0d0 &
         & ) return
    ! Return if the spheroid has excessive angular momentum or radius.
    if     (                                                                                                                                                                      &
         &   spheroid%angularMomentum() > (spheroid%massGas()+spheroid%massStellar())*self%darkMatterHaloScale_%radiusVirial(node)*self%darkMatterHaloScale_%velocityVirial(node) &
         &  .or.                                                                                                                                                                  &
         &   spheroid%radius         () >                                             self%darkMatterHaloScale_%radiusVirial(node)                                                &
         & ) return
    call spheroid%angularMomentumRate(self%torque(node))
    return
  end subroutine tidalHeatingSpheroidsDifferentialEvolution

  double precision function tidalHeatingSpheroidsTorque(self,node) result(torque)
    !!{RST
    Return the tidal torque (in units of :math:`\mathrm{M}_\odot` Mpc km s\ :sup:`-1` Gyr\ :sup:`-1`) applied to the spheroid of
    ``node``.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentSpheroid
    use :: Numerical_Constants_Astronomical, only : MpcPerKmPerSToGyr
    implicit none
    class           (nodeOperatorTidalHeatingSpheroids), intent(inout) :: self
    type            (treeNode                         ), intent(inout) :: node
    class           (nodeComponentSpheroid            ), pointer       :: spheroid
    double precision                                                   :: tidalField

    spheroid   => node%spheroid()
    tidalField =  self%satelliteTidalField_%tidalTensorRadial(node,atPericenter=.true.,includeCentrifugalAcceleration=.false.)
    ! The tidal tensor (in units of (km/s/Mpc)²) multiplied by the radius squared has units of (km/s)², so is divided by the
    ! conversion factor from Mpc/(km/s) to Gyr to give the specific torque in units of Mpc km/s Gyr⁻¹, as required for the rate of
    ! change of angular momentum.
    torque     =  +abs(tidalField)               &
         &        *(                             &
         &          +spheroid%massGas    ()      &
         &          +spheroid%massStellar()      &
         &         )                             &
         &        *  spheroid%radius     ()**2   &
         &        /  MpcPerKmPerSToGyr
    return
  end function tidalHeatingSpheroidsTorque

