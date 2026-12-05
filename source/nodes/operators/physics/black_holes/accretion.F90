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
  Implements a node operator class that implements accretion onto black holes.
  !!}

  use :: Black_Hole_Accretion_Rates, only : blackHoleAccretionRateClass
  use :: Accretion_Disks           , only : accretionDisksClass

  !![
  <nodeOperator name="nodeOperatorBlackHolesAccretion" docformat="rst">
   <description>
   A node operator class that grows black holes by accretion. The rate at which gas is accreted from the spheroid, the :term:`CGM`, and any nuclear star cluster is computed by a :galacticus-class:`blackHoleAccretionRateClass` object, and is removed from each of those components. The radiative and jet efficiencies of the resulting accretion flow, together with the rate at which it spins the black hole up, are computed by a :galacticus-class:`accretionDisksClass` object; the black hole grows at the rest mass accretion rate reduced by those two efficiencies,

   .. math::

      \dot{M}_\bullet = (1-\epsilon_\mathrm{radiation}-\epsilon_\mathrm{jet}) \dot{M}_0.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorBlackHolesAccretion
     !!{RST
     A node operator class that implements accretion onto black holes.
     !!}
     private
     class(blackHoleAccretionRateClass), pointer :: blackHoleAccretionRate_ => null()
     class(accretionDisksClass        ), pointer :: accretionDisks_         => null()
   contains
     final     ::                          blackHolesAccretionDestructor
     procedure :: differentialEvolution => blackHolesAccretionDifferentialEvolution
  end type nodeOperatorBlackHolesAccretion
  
  interface nodeOperatorBlackHolesAccretion
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorBlackHolesAccretion` node operator class.
     !!}
     module procedure blackHolesAccretionConstructorParameters
     module procedure blackHolesAccretionConstructorInternal
  end interface nodeOperatorBlackHolesAccretion
  
contains

  function blackHolesAccretionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorBlackHolesAccretion` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (nodeOperatorBlackHolesAccretion)                :: self
    type (inputParameters                ), intent(inout) :: parameters
    class(blackHoleAccretionRateClass    ), pointer       :: blackHoleAccretionRate_
    class(accretionDisksClass            ), pointer       :: accretionDisks_

    !![
    <objectBuilder class="blackHoleAccretionRate" name="blackHoleAccretionRate_" source="parameters"/>
    <objectBuilder class="accretionDisks"         name="accretionDisks_"         source="parameters"/>
    !!]
    self=nodeOperatorBlackHolesAccretion(blackHoleAccretionRate_,accretionDisks_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="blackHoleAccretionRate_"/>
    <objectDestructor name="accretionDisks_"        />
    !!]
    return
  end function blackHolesAccretionConstructorParameters

  function blackHolesAccretionConstructorInternal(blackHoleAccretionRate_,accretionDisks_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorBlackHolesAccretion` node operator class.
    !!}
    implicit none
    type (nodeOperatorBlackHolesAccretion)                        :: self
    class(blackHoleAccretionRateClass    ), intent(in   ), target :: blackHoleAccretionRate_
    class(accretionDisksClass            ), intent(in   ), target :: accretionDisks_
    !![
    <constructorAssign variables="*blackHoleAccretionRate_, *accretionDisks_"/>
    !!]
    
    return
  end function blackHolesAccretionConstructorInternal

  subroutine blackHolesAccretionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorBlackHolesAccretion` node operator class.
    !!}
    implicit none
    type(nodeOperatorBlackHolesAccretion), intent(inout) :: self

    !![
    <objectDestructor name="self%blackHoleAccretionRate_"/>
    <objectDestructor name="self%accretionDisks_"        />
    !!]
    return
  end subroutine blackHolesAccretionDestructor

  subroutine blackHolesAccretionDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Account for accretion onto black holes.
    !!}
    use :: Galacticus_Nodes            , only : nodeComponentBlackHole, nodeComponentSpheroid, nodeComponentHotHalo, nodeComponentNSC, &
         &                                      propertyInactive
    use :: Numerical_Constants_Physical, only : speedLight
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (nodeOperatorBlackHolesAccretion), intent(inout), target  :: self
    type            (treeNode                       ), intent(inout), target  :: node
    logical                                          , intent(inout)          :: interrupt
    procedure       (interruptTask                  ), intent(inout), pointer :: functionInterrupt
    integer                                          , intent(in   )          :: propertyType
    class           (nodeComponentBlackHole         )               , pointer :: blackHole
    class           (nodeComponentSpheroid          )               , pointer :: spheroid
    class           (nodeComponentHotHalo           )               , pointer :: hotHalo
    class           (nodeComponentNSC               )               , pointer :: nuclearStarCluster
    integer                                                                   :: countBlackHole       , indexBlackHole
    double precision                                                          :: rateAccretionSpheroid, rateAccretionHotHalo           , &
         &                                                                       efficiencyRadiative  , efficiencyJet                  , &
         &                                                                       rateAccretion        , rateSpinUp                     , &
         &                                                                       rateAccretionReduced , rateAccretionNuclearStarCluster

    ! Do nothing during inactive property solving. None of the properties changed here (black hole mass and spin, and the gas
    ! masses of the spheroid, hot halo, and nuclear star cluster) is ever inactive.
    if (propertyInactive(propertyType)) return
    ! If there are no black holes in this node, we have nothing to do - return immediately.
    countBlackHole=node%blackHoleCount()
    if (countBlackHole < 1) return
    ! Get spheroid, hot halo, and nuclear star cluster components so that accreted mass can be removed from them.
    spheroid           => node%spheroid()
    hotHalo            => node%hotHalo ()
    nuclearStarCluster => node%NSC     ()
    ! Iterate over all black holes in the node.
    do indexBlackHole=1,countBlackHole
       ! Find the accretion rate onto this black hole.
       blackHole => node%blackHole(instance=indexBlackHole)
       call self%blackHoleAccretionRate_%rateAccretion(blackHole,rateAccretionSpheroid,rateAccretionHotHalo,rateAccretionNuclearStarCluster)
       rateAccretion=+rateAccretionSpheroid           &
            &        +rateAccretionHotHalo            &
            &        +rateAccretionNuclearStarCluster
       ! Finish if there is no accretion.
       if (rateAccretion <= 0.0d0) cycle
       if (blackHole%mass() > 0.0d0) then
          ! Find the radiative and jet efficiencies - these will be subtracted from the black hole mass growth rate.
          efficiencyRadiative=+self%accretionDisks_%efficiencyRadiative(blackHole,rateAccretion)
          efficiencyJet      =+self%accretionDisks_%powerJet           (blackHole,rateAccretion) &
               &              /                                                   rateAccretion  &
               &              /                    (speedLight/kilo)**2
          ! Find the spin-up rate for this black hole.
          rateSpinUp         =+self%accretionDisks_%rateSpinUp         (blackHole,rateAccretion)
       else
          ! A black hole of zero mass has zero Eddington accretion rate and gravitational radius, so the accretion disk models
          ! (radiative and jet efficiencies, and the spin-up rate) are undefined. (This can occur with accretion rate models
          ! which do not depend on the black hole mass.) Instead, the black hole grows at the full accretion rate, without
          ! radiative or jet losses, and with no change in spin, until it has non-zero mass.
          efficiencyRadiative=+0.0d0
          efficiencyJet      =+0.0d0
          rateSpinUp         =+0.0d0
       end if
       ! Find the rate of increase in mass of the black hole.
       rateAccretionReduced=rateAccretion*(1.0d0-efficiencyRadiative-efficiencyJet)
       ! Accumulate rates of mass accretion/loss to the relevant components.
       call blackHole         %       massRate(+rateAccretionReduced                                       )
       call spheroid          %massGasSinkRate(-rateAccretionSpheroid                                      )
       call hotHalo           %   massSinkRate(-rateAccretionHotHalo           ,interrupt,functionInterrupt)
       call nuclearStarCluster%massGasSinkRate(-rateAccretionNuclearStarCluster                            )
       ! Set spin-up rate due to accretion.
       call blackHole         %       spinRate(+rateSpinUp                                                 )
     end do
    return
  end subroutine blackHolesAccretionDifferentialEvolution
  
