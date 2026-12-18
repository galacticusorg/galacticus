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
  Implements a node operator class that triggers destruction of satellites based on their density profiles.
  !!}
  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <nodeOperator name="nodeOperatorSatelliteDestructionDensityProfileThreshold" docformat="rst">
   <description>
   A node operator class that destroys satellites when their density at the scale radius of their dark matter profile falls
   below a fraction ``[fractionDensityProfileVirialFraction]`` of their own mean density within the virial radius. That is, a
   satellite is destroyed when :math:`\rho(r_\mathrm{s}) &lt; f \bar{\rho}_\mathrm{v}`, where :math:`\rho(r_\mathrm{s})` is the
   total density (of all components) of the satellite at its scale radius, :math:`r_\mathrm{s}`, and
   :math:`\bar{\rho}_\mathrm{v}` is its mean density within the virial radius as given by the ``[darkMatterHaloScale]`` class
   (which, for the default ``virialDensityContrastDefinition`` class, is evaluated at the time at which the satellite was last
   isolated). This criterion approximates complete tidal disruption and prevents unphysically extended low-density subhalo
   evolution.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorSatelliteDestructionDensityProfileThreshold
     !!{RST
     A node operator class that triggers destruction of satellites based on their density profiles.
     !!}
     private
     class           (darkMatterHaloScaleClass ), pointer :: darkMatterHaloScale_                 => null()
     double precision                                     :: fractionDensityProfileVirialFraction
   contains
     !![
     <methods docformat="rst">
       <method description="Return true if the node should be destroyed." method="shouldDestroy"/>
     </methods>
     !!]
     final     ::                          satelliteDestructionDensityProfileThresholdDestructor
     procedure :: differentialEvolution => satelliteDestructionDensityProfileThresholdDiffEvoltn
     procedure :: shouldDestroy         => satelliteDestructionDensityProfileThresholdShouldDestroy
  end type nodeOperatorSatelliteDestructionDensityProfileThreshold
  
  interface nodeOperatorSatelliteDestructionDensityProfileThreshold
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorSatelliteDestructionDensityProfileThreshold` node operator class.
     !!}
     module procedure satelliteDestructionDensityProfileThresholdCnstrctrPrmtrs
     module procedure satelliteDestructionDensityProfileThresholdCnstrctrInternal
  end interface nodeOperatorSatelliteDestructionDensityProfileThreshold

  ! Submodule-scope pointer to self, used in callback functions.
  class(nodeOperatorSatelliteDestructionDensityProfileThreshold), pointer :: self_
  !$omp threadprivate(self_)
  
contains

  function satelliteDestructionDensityProfileThresholdCnstrctrPrmtrs(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorSatelliteDestructionDensityProfileThreshold` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type            (nodeOperatorSatelliteDestructionDensityProfileThreshold)                :: self
    type            (inputParameters                                        ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                               ), pointer       :: darkMatterHaloScale_
    double precision                                                                         :: fractionDensityProfileVirialFraction

    !![
    <inputParameter docformat="rst">
      <name>fractionDensityProfileVirialFraction</name>
      <description>
      The fraction of the mean density within the virial radius below which the density at the scale radius must fall for a
      satellite to be destroyed.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    !!]
    self=nodeOperatorSatelliteDestructionDensityProfileThreshold(fractionDensityProfileVirialFraction,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_" />
    !!]
    return
  end function satelliteDestructionDensityProfileThresholdCnstrctrPrmtrs

  function satelliteDestructionDensityProfileThresholdCnstrctrInternal(fractionDensityProfileVirialFraction,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorSatelliteDestructionDensityProfileThreshold` node operator class.
    !!}
    implicit none
    type            (nodeOperatorSatelliteDestructionDensityProfileThreshold)                        :: self
    class           (darkMatterHaloScaleClass                               ), intent(in   ), target :: darkMatterHaloScale_
    double precision                                                         , intent(in   )         :: fractionDensityProfileVirialFraction
    !![
    <constructorAssign variables="fractionDensityProfileVirialFraction, *darkMatterHaloScale_"/>
    !!]
    
    return
  end function satelliteDestructionDensityProfileThresholdCnstrctrInternal

  subroutine satelliteDestructionDensityProfileThresholdDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorSatelliteDestructionDensityProfileThreshold` node operator class.
    !!}
    implicit none
    type(nodeOperatorSatelliteDestructionDensityProfileThreshold), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine satelliteDestructionDensityProfileThresholdDestructor

  logical function satelliteDestructionDensityProfileThresholdShouldDestroy(self,node) result(shouldDestroy)
    !!{RST
    Determine if the satellite should be destroyed.
    !!}
    use :: Coordinates       , only : coordinateSpherical           , assignment(=)
    use :: Galacticus_Nodes  , only : nodeComponentDarkMatterProfile
    use :: Mass_Distributions, only : massDistributionClass
    implicit none
    class           (nodeOperatorSatelliteDestructionDensityProfileThreshold), intent(inout), target  :: self
    type            (treeNode                                               ), intent(inout), target  :: node
    class           (massDistributionClass                                  )               , pointer :: massDistribution_
    class           (nodeComponentDarkMatterProfile                         )               , pointer :: darkMatterProfile
    double precision                                                                                  :: radiusScale
    type            (coordinateSpherical                                    )                         :: coordinates
    
    massDistribution_ =>   node                                   %massDistribution                    (           )
    darkMatterProfile =>   node                                   %darkMatterProfile                   (           )
    radiusScale       =   +darkMatterProfile                      %scale                               (           )
    coordinates       =  [radiusScale,0.0d0,0.0d0]
    shouldDestroy     =   +massDistribution_                      %density                             (coordinates) &
         &               <                                                                                           &
         &                +self                                   %fractionDensityProfileVirialFraction              &
         &                *self             %darkMatterHaloScale_ %densityMean                         (node       )
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    return
  end function satelliteDestructionDensityProfileThresholdShouldDestroy
  
  subroutine satelliteDestructionDensityProfileThresholdDiffEvoltn(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Trigger destruction of a satellite halo based on its density profile.
    !!}
    implicit none
    class    (nodeOperatorSatelliteDestructionDensityProfileThreshold), intent(inout), target  :: self
    type     (treeNode                                               ), intent(inout), target  :: node
    logical                                                           , intent(inout)          :: interrupt
    procedure(interruptTask                                          ), intent(inout), pointer :: functionInterrupt
    integer                                                           , intent(in   )          :: propertyType
    !$GLC attributes unused :: propertyType
    
    if (.not.node%isSatellite()) return
    if (self%shouldDestroy(node)) then
       ! Destruction criterion met - trigger an interrupt.
       interrupt         =  .true.
       functionInterrupt => destructionTrigger
       self_             => self
       return
    end if
    return
  end subroutine satelliteDestructionDensityProfileThresholdDiffEvoltn
  
  subroutine destructionTrigger(node,timeEnd)
    !!{RST
    Trigger destruction of the satellite by setting the time until destruction to zero.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentSatellite, treeNode
    use :: Display         , only : displayGreen          , displayReset
    use :: Error           , only : Error_Report
    use :: String_Handling , only : stringXMLFormat
    implicit none
    type            (treeNode              ), intent(inout), target   :: node
    double precision                        , intent(in   ), optional :: timeEnd
    class           (nodeComponentSatellite)               , pointer  :: satellite
    !$GLC attributes unused :: timeEnd
    
    satellite => node%satellite()
    if (self_%shouldDestroy(node)) then
       ! Destruction is triggered by setting the destruction time to zero. This requires a satellite component which supports a
       ! destruction time. (Components which do not support it return a destruction time of zero, which would be mistaken for a
       ! previous trigger below.)
       if (.not.satellite%destructionTimeIsSettable())                                                                                                           &
            call Error_Report(                                                                                                                                   &
            &                 'destruction of satellites requires a satellite component with a settable destruction time'                           //char(10)// &
            &                 displayGreen()//'  HELP:'//displayReset()//' use a satellite component which supports this, for example:'   //char(10)//char(10)// &
            &                 stringXMLFormat('<componentSatellite value="orbiting"/>')                                                                       // &
            &                 {introspection:location}                                                                                                           &
            &                )
       if (satellite%destructionTime() >= 0.0d0)                                                                                                                 &
            call Error_Report(                                                                                                                                   &
            &                 'satellite was previously triggered for destruction - but still exists'                                               //char(10)// &
            &                 displayGreen()//'  HELP:'//displayReset()//' destruction requires the following timestepper to be included:'//char(10)//char(10)// &
            &                 stringXMLFormat('<mergerTreeEvolveTimestep value="satelliteDestruction"/>')                                                     // &
            &                 {introspection:location}                                                                                                           &
            &                )
       call satellite%destructionTimeSet(0.0d0)
    end if
    return
  end subroutine destructionTrigger
