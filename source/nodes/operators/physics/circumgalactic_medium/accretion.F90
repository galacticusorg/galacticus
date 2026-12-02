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
  Implements a node operator class that implements accretion of gas into the :term:`CGM`.
  !!}

  use :: Accretion_Halos, only : accretionHaloClass

  !![
  <nodeOperator name="nodeOperatorCGMAccretion" docformat="rst">
   <description>
   A node operator class that drives the inflow of gas from the :term:`IGM` into the circumgalactic medium (:term:`CGM`) at each
   ODE timestep, using a :galacticus-class:`accretionHaloClass` object to compute the mass and angular momentum accretion
   rates. ``allowNegativeCGMMass`` controls whether the :term:`CGM` gas mass is permitted to go negative (rates driving it
   negative are optionally truncated to zero). Gas accreted into the :term:`CGM` carries the specific angular momentum of material
   accreted by the halo---which may be negative, but then removes no more than the specific angular momentum of the :term:`CGM`
   gas per unit mass accreted---while gas removed from the :term:`CGM` carries the specific angular momentum of the :term:`CGM`
   gas, so that the :term:`CGM` angular momentum can not become negative while its mass is positive. ``angularMomentumAlwaysGrows``
   instead forces :term:`CGM` angular momentum to only increase, treating all rates of accretion of angular momentum as positive.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCGMAccretion
     !!{RST
     A node operator class that implements accretion of gas into the :term:`CGM`.
     !!}
     private
     class  (accretionHaloClass), pointer :: accretionHalo_       => null()
     logical                              :: allowNegativeCGMMass          , angularMomentumAlwaysGrows
     integer                              :: countChemicals
   contains
     final     ::                          cgmAccretionDestructor
     procedure :: autoHook              => cgmAccretionAutoHook
     procedure :: nodeInitialize        => cgmAccretionNodeInitialize
     procedure :: nodesMerge            => cgmAccretionNodesMerge
     procedure :: nodePromote           => cgmAccretionNodePromote
     procedure :: differentialEvolution => cgmAccretionDifferentialEvolution
  end type nodeOperatorCGMAccretion
  
  interface nodeOperatorCGMAccretion
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCGMAccretion` node operator class.
     !!}
     module procedure cgmAccretionConstructorParameters
     module procedure cgmAccretionConstructorInternal
  end interface nodeOperatorCGMAccretion
  
contains
  
  function cgmAccretionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCGMAccretion` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodeOperatorCGMAccretion)                :: self
    type   (inputParameters         ), intent(inout) :: parameters
    class  (accretionHaloClass      ), pointer       :: accretionHalo_
    logical                                          :: allowNegativeCGMMass, angularMomentumAlwaysGrows
    
    !![
    <inputParameter docformat="rst">
      <name>allowNegativeCGMMass</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, allow negative mass in the :term:`CGM`. If false, rates that would drive the :term:`CGM` mass to be negative are truncated to zero.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>angularMomentumAlwaysGrows</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether or not negative rates of accretion of angular momentum into the hot halo will be treated as positive for
      the purposes of computing the hot halo angular momentum. If false, accreted gas carries the specific angular momentum of
      material accreted by the halo (a negative value removing no more than the specific angular momentum of the hot halo gas per
      unit mass accreted) and removed gas carries the specific angular momentum of the hot halo gas.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="accretionHalo" name="accretionHalo_" source="parameters"/>
    !!]
    self=nodeOperatorCGMAccretion(allowNegativeCGMMass,angularMomentumAlwaysGrows,accretionHalo_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="accretionHalo_"/>
    !!]
    return
  end function cgmAccretionConstructorParameters

  function cgmAccretionConstructorInternal(allowNegativeCGMMass,angularMomentumAlwaysGrows,accretionHalo_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCGMAccretion` node operator class.
    !!}
    use :: Chemical_Abundances_Structure, only : Chemicals_Property_Count
    implicit none
    type   (nodeOperatorCGMAccretion)                        :: self
    class  (accretionHaloClass      ), intent(in   ), target :: accretionHalo_
    logical                          , intent(in   )         :: allowNegativeCGMMass, angularMomentumAlwaysGrows
    !![
    <constructorAssign variables="allowNegativeCGMMass, angularMomentumAlwaysGrows, *accretionHalo_"/>
    !!]

    self%countChemicals=Chemicals_Property_Count()
    return
  end function cgmAccretionConstructorInternal

  subroutine cgmAccretionAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent, openMPThreadBindingAtLevel, dependencyDirectionAfter, dependencyRegEx
    implicit none
    class(nodeOperatorCGMAccretion), intent(inout) :: self
    type (dependencyRegEx         ), dimension(1)  :: dependenciesSatelliteMerger 

    dependenciesSatelliteMerger(1)=dependencyRegEx(dependencyDirectionAfter,'^remnantStructure:')
    call satelliteMergerEvent%attach(self,satelliteMerger,openMPThreadBindingAtLevel,label='cgmAccretion',dependencies=dependenciesSatelliteMerger)
    return
  end subroutine cgmAccretionAutoHook
  
  subroutine cgmAccretionDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCGMAccretion` node operator class.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent
    implicit none
    type(nodeOperatorCGMAccretion), intent(inout) :: self

    if (satelliteMergerEvent%isAttached(self,satelliteMerger)) call satelliteMergerEvent%detach(self,satelliteMerger)
    !![
    <objectDestructor name="self%accretionHalo_"/>
    !!]
    return
  end subroutine cgmAccretionDestructor

  subroutine cgmAccretionNodeInitialize(self,node)
    !!{RST
    Initialize the :term:`CGM` content of a node.
    !!}
    use :: Accretion_Halos , only : accretionModeTotal       , accretionModeHot
    use :: Galacticus_Nodes, only : nodeComponentHotHalo     , nodeComponentBasic, nodeComponentSpin, nodeEvent, &
         &                          nodeEventSubhaloPromotion
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout), target  :: self
    type            (treeNode                ), intent(inout), target  :: node
    class           (nodeComponentBasic      )               , pointer :: basic
    class           (nodeComponentHotHalo    )               , pointer :: hotHalo
    class           (nodeComponentSpin       )               , pointer :: spin
    class           (nodeEvent               )               , pointer :: event
    double precision                                                   :: massHotHalo    , massFailedHotHalo, &
         &                                                                angularMomentum

    ! If this is not a branch tip, then return immediately.
    if (associated(node%firstChild)) return
    ! Search for a subhalo promotion events associated with this node.
    event => node%event
    do while (associated(event))
       ! Check if this event:
       !  a) is a subhalo promotion event;
       !  b) has no associated task (which means this is the node being promoted to, not the node being promoted itself).
       ! Do not assign any mass to such nodes, as they should receive gas from the node which is promoted to them.
       select type (event)
       type is (nodeEventSubhaloPromotion)
          if (.not.associated(event%task)) return
       end select
       event => event%next
    end do
    ! Get the mass of hot gas accreted and the mass that failed to accrete.
    massHotHalo      =self%accretionHalo_%accretedMass      (node,accretionModeHot  )
    massFailedHotHalo=self%accretionHalo_%failedAccretedMass(node,accretionModeTotal)
    ! If either is non-zero, then create a hot halo component and add these masses to it.
    if (massHotHalo > 0.0d0 .or. massFailedHotHalo > 0.0d0) then
       hotHalo => node%hotHalo(autoCreate=.true.)
       basic   => node%basic  (                 )
       spin    => node%spin   (                 )
       ! Compute the initial angular momentum.
       angularMomentum=+spin %angularMomentum() &
            &          *      massHotHalo       &
            &          /basic%mass           ()
       ! Set the other initial properties.
       call        hotHalo%                massSet(                          massHotHalo                                   )
       call        hotHalo%      unaccretedMassSet(                          massFailedHotHalo                             )
       if (hotHalo%     angularMomentumIsSettable()) &
            & call hotHalo%     angularMomentumSet(                          angularMomentum                               )
       call        hotHalo%          abundancesSet(self%accretionHalo_%      accretedMassMetals   (node,accretionModeHot  ))
       if (hotHalo%unaccretedAbundancesIsSettable()) &
            & call hotHalo%unaccretedAbundancesSet(self%accretionHalo_%failedAccretedMassMetals   (node,accretionModeTotal))
       if (hotHalo%           chemicalsIsSettable()) &
            & call hotHalo%           chemicalsSet(self%accretionHalo_%      accretedMassChemicals(node,accretionModeHot  ))
    end if
    return
  end subroutine cgmAccretionNodeInitialize
  
  subroutine cgmAccretionNodePromote(self,node)
    !!{RST
    Update the :term:`CGM` content of a node as a result of promotion.
    !!}
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentHotHalo, nodeComponentHotHaloStandard
    implicit none
    class(nodeOperatorCGMAccretion), intent(inout) :: self
    type (treeNode                ), intent(inout) :: node
    type (treeNode                ), pointer       :: nodeParent
    class(nodeComponentHotHalo    ), pointer       :: hotHaloParent, hotHalo

    nodeParent    => node      %parent
    hotHaloParent => nodeParent%hotHalo()
    ! If the parent node has a hot halo component, then add it to that of this node, and perform other changes needed prior to
    ! promotion.
    select type (hotHaloParent)
    type is (nodeComponentHotHalo)
       ! The parent has no hot halo component - nothing to do.
    class default
       hotHalo => node%hotHalo(autoCreate=.true.)
       ! If mass is non-positive, set mass and all related quantities to zero.
       if (hotHalo%         mass() <= 0.0d0) then
          call        hotHalo%         massSet           (                 0.0d0)
          if (hotHalo%         angularMomentumIsSettable())                       &
               & call hotHalo%         angularMomentumSet(                 0.0d0)
          call        hotHalo%         abundancesSet     (        zeroAbundances)
          if (hotHalo%               chemicalsIsSettable())                       &
               & call hotHalo%         chemicalsSet      (zeroChemicalAbundances)
       end if
       ! Transfer CGM from the parent node.
       call        hotHalo%          unaccretedMassSet(                                           &
            &                                          +hotHalo      %unaccretedMass           () &
            &                                          +hotHaloParent%unaccretedMass           () &
            &                                         )
       call        hotHalo%                    massSet(                                           &
            &                                          +hotHalo      %          mass           () &
            &                                          +hotHaloParent%          mass           () &
            &                                         )
       if (hotHalo%         angularMomentumIsSettable())                                          &
            & call hotHalo%         angularMomentumSet(                                           &
            &                                           hotHalo      %          angularMomentum() &
            &                                          +hotHaloParent%          angularMomentum() &
            &                                         )
       if (hotHalo%    unaccretedAbundancesIsSettable())                                          &
            & call hotHalo%    unaccretedAbundancesSet(                                           &
            &                                           hotHalo      %unaccretedAbundances     () &
            &                                          +hotHaloParent%unaccretedAbundances     () &
            &                                         )
       call        hotHalo% abundancesSet             (                                           &
            &                                          +hotHalo      %          abundances     () &
            &                                          +hotHaloParent%          abundances     () &
            &                                         )
       if (hotHalo%               chemicalsIsSettable())                                          &
            & call hotHalo%               chemicalsSet(                                           &
            &                                           hotHalo      %          chemicals      () &
            &                                          +hotHaloParent%          chemicals      () &
            &                                         )
    end select
    return
  end subroutine cgmAccretionNodePromote

  subroutine cgmAccretionNodesMerge(self,node)
    !!{RST
    Update the :term:`CGM` content of a node as a result of a merger.
    !!}
    use :: Abundances_Structure         , only : abundances        , zeroAbundances        , operator(*)
    use :: Chemical_Abundances_Structure, only : chemicalAbundances, operator(*)
    use :: Accretion_Halos              , only : accretionModeHot  , accretionModeTotal    , accretionModeCold
    use :: Galacticus_Nodes             , only : nodeComponentBasic, nodeComponentHotHalo  , nodeComponentSpin
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout) :: self
    type            (treeNode                ), intent(inout) :: node
    type            (treeNode                ), pointer       :: nodeParent
    class           (nodeComponentHotHalo    ), pointer       :: hotHaloParent                , hotHalo
    class           (nodeComponentBasic      ), pointer       :: basicParent                  , basic
    class           (nodeComponentSpin       ), pointer       :: spinParent
    type            (abundances              ), save          :: massMetalsUnaccretedReservoir, massMetalsReaccreted
    type            (chemicalAbundances      ), save          :: massChemicalsAccreted        , fractionChemicalsAccreted, &
         &                                                       massChemicalsReaccreted
    !$omp threadprivate(massMetalsUnaccretedReservoir,massMetalsReaccreted,massChemicalsAccreted,fractionChemicalsAccreted,massChemicalsReaccreted)
    logical                                                   :: massTotalNonZero
    double precision                                          :: massAccreted                 , massUnaccreted           , &
         &                                                       fractionAccreted             , massReaccreted           , &
         &                                                       angularMomentumAccreted      , massAccretedHot          , &
         &                                                       massAccretedCold             , massUnaccretedReservoir  , &
         &                                                       fractionReaccreted

    ! Get the hot halo component.
    hotHalo => node%hotHalo()
    select type (hotHalo)
    type is (nodeComponentHotHalo)
       ! No hot halo exists - nothing to do.
    class default
       ! Find the parent node and its hot halo component.
       nodeParent    => node      %parent
       hotHaloParent => nodeParent%hotHalo(autoCreate=.true.)
       ! Get the basic components.
       basic       => node      %basic()
       basicParent => nodeParent%basic()
       spinParent  => nodeParent%spin ()
       ! Any gas that failed to be accreted by this halo is always transferred to the parent.
       call    hotHaloParent%      unaccretedMassSet(hotHaloParent%unaccretedMass      ()+hotHalo%unaccretedMass      ())
       call    hotHalo      %      unaccretedMassSet(0.0d0                                                              )
       if (hotHaloParent%unaccretedAbundancesIsSettable()) then
          call hotHaloParent%unaccretedAbundancesSet(hotHaloParent%unaccretedAbundances()+hotHalo%unaccretedAbundances())
          call hotHalo      %unaccretedAbundancesSet(zeroAbundances                                                     )
       end if
       ! Since the parent node is undergoing mass growth through this merger we potentially return some of the unaccreted
       ! gas to the hot phase.
       !! First, find the masses of hot, cold and failed mass the node would have if it formed instantaneously.
       massAccretedHot =self%accretionHalo_%      accretedMass(nodeParent,accretionModeHot  )
       massAccretedCold=self%accretionHalo_%      accretedMass(nodeParent,accretionModeCold )
       massAccreted    =self%accretionHalo_%      accretedMass(nodeParent,accretionModeTotal)
       massUnaccreted  =self%accretionHalo_%failedAccretedMass(nodeParent,accretionModeTotal)
       massTotalNonZero=+massAccreted+massUnaccreted > 0.0d0
       !! Record the unaccreted reservoir prior to any reaccretion. The fractions of hot- and cold-mode gas reaccreted are both
       !! defined relative to the same total mass, so both are applied to this same reservoir. Metals are reaccreted at the
       !! metallicity of the reservoir.
       massUnaccretedReservoir=hotHaloParent%unaccretedMass()
       if (hotHaloParent%unaccretedAbundancesIsSettable()) &
            & massMetalsUnaccretedReservoir=hotHaloParent%unaccretedAbundances()
       !! Find the fraction of hot mass that would be successfully accreted.
       if (massAccretedHot > 0.0d0) then
          if (.not.massTotalNonZero) call Error_Report('mass of hot-mode gas accreted is non-zero, but total mass is zero'//{introspection:location})
          fractionAccreted  =+  massAccretedHot &
               &             /(                 &
               &               +massAccreted    &
               &               +massUnaccreted  &
               &              )
          !! Find the fraction of the unaccreted reservoir that is reaccreted.
          fractionReaccreted=+fractionAccreted   &
               &             *basic      %mass() &
               &             /basicParent%mass()
          massReaccreted    =+massUnaccretedReservoir &
               &             *fractionReaccreted
          !! Reaccrete the gas,
          call hotHaloParent%unaccretedMassSet(hotHaloParent%unaccretedMass()-massReaccreted)
          call hotHaloParent%          massSet(hotHaloParent%          mass()+massReaccreted)
          ! Reaccrete the metals.
          if (hotHaloParent%unaccretedAbundancesIsSettable()) then
             massMetalsReaccreted=+massMetalsUnaccretedReservoir &
                  &               *fractionReaccreted
             call hotHaloParent%unaccretedAbundancesSet(hotHaloParent%unaccretedAbundances()-massMetalsReaccreted)
             call hotHaloParent%          abundancesSet(hotHaloParent%          abundances()+massMetalsReaccreted)
          end if
          ! Compute the reaccreted angular momentum.
          if (hotHaloParent%angularMomentumIsSettable()) then
             angularMomentumAccreted=+            massReaccreted    &
                  &                  *spinParent %angularMomentum() &
                  &                  /basicParent%mass           ()
             call hotHaloParent%angularMomentumSet(hotHaloParent%angularMomentum()+angularMomentumAccreted)
          end if
       end if
       ! Compute the reaccreted chemicals.
       !! First, find the chemicals mass that would be successfully accreted.
       massChemicalsAccreted=self%accretionHalo_%accretedMassChemicals(nodeParent,accretionModeHot)
       !! Find the mass fraction of chemicals that would be successfully accreted.
       !! (Gate on the hot-mode mass accreted, rather than on the chemical masses: the comparison operator for chemical abundances
       !! requires all species to be larger, so a single species with zero mass would suppress reaccretion of all species.)
       if (self%countChemicals > 0 .and. massAccretedHot > 0.0d0 .and. hotHaloParent%chemicalsIsSettable()) then
          if (.not.massTotalNonZero) call Error_Report('mass of hot-mode chemicals accreted is non-zero, but total mass is zero'//{introspection:location})
          fractionChemicalsAccreted=+  massChemicalsAccreted &
               &                    /(                       &
               &                      +massAccreted          &
               &                      +massUnaccreted        &
               &                     )
          !! Find the change in the unaccreted mass.
          massChemicalsReaccreted=+massUnaccretedReservoir   &
               &                  *fractionChemicalsAccreted &
               &                  *basic      %mass()        &
               &                  /basicParent%mass()
          !! Reaccrete the chemicals.
          call hotHaloParent%chemicalsSet(hotHaloParent%chemicals()+massChemicalsReaccreted)
       end if
       !! Find the fraction of cold mass that would be successfully accreted.
       if (massAccretedCold > 0.0d0) then
          if (.not.massTotalNonZero) call Error_Report('mass of cold-mode gas accreted is non-zero, but total mass is zero'//{introspection:location})
          fractionAccreted  =+  massAccretedCold &
               &             /(                  &
               &               +massAccreted     &
               &               +massUnaccreted   &
               &              )
          !! Find the fraction of the unaccreted reservoir that is reaccreted.
          fractionReaccreted=+fractionAccreted   &
               &             *basic      %mass() &
               &             /basicParent%mass()
          massReaccreted    =+massUnaccretedReservoir &
               &             *fractionReaccreted
          !! Reaccrete the gas,
          call hotHaloParent%unaccretedMassSet(hotHaloParent%unaccretedMass()-massReaccreted)
          call hotHaloParent%      massColdSet(hotHaloParent%      massCold()+massReaccreted)
          ! Reaccrete the metals.
          if (hotHaloParent%unaccretedAbundancesIsSettable()) then
             massMetalsReaccreted=+massMetalsUnaccretedReservoir &
                  &               *fractionReaccreted
             call hotHaloParent%unaccretedAbundancesSet(hotHaloParent%unaccretedAbundances()-massMetalsReaccreted)
             call hotHaloParent%      abundancesColdSet(hotHaloParent%      abundancesCold()+massMetalsReaccreted)
          end if
          ! Compute the reaccreted angular momentum.
          if (hotHaloParent%angularMomentumColdIsSettable()) then
             angularMomentumAccreted=+            massReaccreted    &
                  &                  *spinParent %angularMomentum() &
                  &                  /basicParent%mass           ()
             call hotHaloParent%angularMomentumColdSet(hotHaloParent%angularMomentumCold()+angularMomentumAccreted)
          end if
       end if
    end select
    return
  end subroutine cgmAccretionNodesMerge
  
  subroutine satelliteMerger(self,node)
    !!{RST
    Remove any hot halo associated with ``node`` before it merges with its host halo.
    !!}
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances
    use :: Error                        , only : Error_Report
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Galacticus_Nodes             , only : nodeComponentHotHalo  , nodeComponentSpin, nodeComponentBasic
    use :: ISO_Varying_String           , only : char
    use :: Function_Classes             , only : functionClass
    implicit none
    class(*                   ), intent(inout)         :: self
    type (treeNode            ), intent(inout), target :: node
    type (treeNode            ), pointer               :: nodeHost
    class(nodeComponentBasic  ), pointer               :: basicHost
    class(nodeComponentHotHalo), pointer               :: hotHaloHost, hotHalo
    class(nodeComponentSpin   ), pointer               :: spinHost

    select type (self)
    class is (nodeOperatorCGMAccretion)
       ! Get the hot halo component.
       hotHalo => node%hotHalo()
       select type (hotHalo)
       type is (nodeComponentHotHalo)
          ! No hot halo exists - nothing to do.
       class default
          ! Find the node to merge with.
          nodeHost    => node    %mergesWith(                 )
          basicHost   => nodeHost%basic     (                 )
          hotHaloHost => nodeHost%hotHalo   (autoCreate=.true.)
          spinHost    => nodeHost%spin      (                 )
          ! Move the hot halo to the host.
          call        hotHaloHost%                    massSet(                                         &
               &                                              +hotHaloHost%          mass           () &
               &                                              +hotHalo    %          mass           () &
               &                                             )
          call        hotHaloHost%          unaccretedMassSet(                                         &
               &                                               hotHaloHost%unaccretedMass           () &
               &                                              +hotHalo    %unaccretedMass           () &
               &                                             )
          if (hotHaloHost%         angularMomentumIsSettable())                                        &
               & call hotHaloHost%         angularMomentumSet(                                         &
               &                                               hotHaloHost%          angularMomentum() &
               &                                              +hotHalo    %          mass           () &
               &                                              *spinHost   %          angularMomentum() &
               &                                              /basicHost  %          mass           () &
               &                                             )
          call        hotHaloHost%              abundancesSet(                                         &
               &                                              +hotHaloHost%          abundances     () &
               &                                              +hotHalo    %          abundances     () &
               &                                             )
          if (hotHaloHost%    unaccretedAbundancesIsSettable())                                        &
               & call hotHaloHost%    unaccretedAbundancesSet(                                         &
               &                                               hotHaloHost%unaccretedAbundances     () &
               &                                              +hotHalo    %unaccretedAbundances     () &
               &                                             )
          if (hotHaloHost%               chemicalsIsSettable())                                        &
               & call hotHaloHost%               chemicalsSet(                                         &
               &                                               hotHaloHost%          chemicals      () &
               &                                              +hotHalo    %          chemicals      () &
               &                                             )
          call        hotHalo    %                    massSet(                                         &
               &                                               0.0d0                                   &
               &                                             )
          if (hotHalo   %          angularMomentumIsSettable())                                        &
               & call hotHalo    %         angularMomentumSet(                                         &
               &                                               0.0d0                                   &
               &                                             )
          call        hotHalo    %              abundancesSet(                                         &
               &                                               zeroAbundances                          &
               &                                             )
          if (hotHalo        %unaccretedAbundancesIsSettable())                                        &
               & call hotHalo    %    unaccretedAbundancesSet(                                         &
               &                                               zeroAbundances                          &
               &                                             )
          if (hotHalo    %               chemicalsIsSettable())                                        &
               & call hotHalo    %               chemicalsSet(                                         &
               &                                               zeroChemicalAbundances                  &
               &                                             )
       end select
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorCGMAccretion] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorCGMAccretion] class'//{introspection:location})
    end select
    return
  end subroutine satelliteMerger
  
  subroutine cgmAccretionDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Perform accretion of gas into the :term:`CGM`.
    !!}
    use :: Abundances_Structure         , only : abundances
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    use :: Accretion_Halos              , only : accretionModeTotal  , accretionModeHot , accretionModeCold
    use :: Galacticus_Nodes             , only : nodeComponentHotHalo, nodeComponentSpin, nodeComponentBasic, propertyInactive
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout), target  :: self
    type            (treeNode                ), intent(inout), target  :: node
    logical                                   , intent(inout)          :: interrupt
    procedure       (interruptTask           ), intent(inout), pointer :: functionInterrupt
    integer                                   , intent(in   )          :: propertyType
    class           (nodeComponentBasic      )               , pointer :: basic
    class           (nodeComponentHotHalo    )               , pointer :: hotHalo
    class           (nodeComponentSpin       )               , pointer :: spin
    type            (abundances              ), save                   :: rateMetalsAccretionHot         , rateMetalsAccretionCold         , &
         &                                                                rateMetalsAccretionFailed
    type            (chemicalAbundances      ), save                   :: rateChemicalsAccretionHot
    !$omp threadprivate(rateMetalsAccretionHot,rateMetalsAccretionCold,rateMetalsAccretionFailed,rateChemicalsAccretionHot)
    double precision                                                   :: rateMassAccretionHot           , rateMassAccretionCold           , &
         &                                                                rateAngularMomentumAccretionHot, rateAngularMomentumAccretionCold, &
         &                                                                rateMassAccretionFailed
    ! Return immediately if inactive variables are requested.
    if (propertyInactive(propertyType)) return
    ! Get the components needed.
    basic   => node%basic  ()
    hotHalo => node%hotHalo()
    ! Find the rate of gas mass accretion onto the halo. For failed accretion, we take all of the unaccreted gas, including any
    ! which is nominally cold mode, since we do not care what mode it should be in (since it is not actually accreted). It will be
    ! assigned to the relevant mode later when reaccreted. Negative accretion is allowed here as (for example) we may need to
    ! record the amount of negative accretion during periods where a halo is declining in mass, such that this loss of mass must
    ! be accounted for when the halo starts growing again before we allow gas to actually accrete into the hot component.
    rateMassAccretionHot            =   self%accretionHalo_%      accretionRate         (node,accretionModeHot  )
    rateMassAccretionCold           =   self%accretionHalo_%      accretionRate         (node,accretionModeCold )
    rateMassAccretionFailed         =   self%accretionHalo_%failedAccretionRate         (node,accretionModeTotal)
    ! Get the rates of abundances accretion onto the halo.
    rateMetalsAccretionHot          =   self%accretionHalo_%      accretionRateMetals   (node,accretionModeHot  )
    rateMetalsAccretionCold         =   self%accretionHalo_%      accretionRateMetals   (node,accretionModeCold )
    rateMetalsAccretionFailed       =   self%accretionHalo_%failedAccretionRateMetals   (node,accretionModeTotal)
    ! Get the rates of chemicals accretion onto the halo.
    if (self%countChemicals > 0) &
         & rateChemicalsAccretionHot=   self%accretionHalo_%      accretionRateChemicals(node,accretionModeHot  )
    ! Get the rate of angular momentum accretion onto the halo.
    if (hotHalo%angularMomentumIsSettable()) then
       spin => node%spin()
       if (self%angularMomentumAlwaysGrows) then
          rateAngularMomentumAccretionHot =abs(spin%angularMomentumSpecificAccreted()*rateMassAccretionHot )
          rateAngularMomentumAccretionCold=abs(spin%angularMomentumSpecificAccreted()*rateMassAccretionCold)
       else
          ! Gas accreted into the CGM carries the specific angular momentum of material accreted by the halo. (This can be
          ! negative if the halo's angular momentum decreases as it grows, as can happen if its spin is redrawn. Gas carrying
          ! negative angular momentum could drive the angular momentum of the CGM negative while its mass remains positive, so it
          ! removes no more than the specific angular momentum of the CGM gas per unit mass accreted.) Gas removed from the
          ! CGM carries the specific angular momentum of that gas, so that the CGM angular momentum is reduced in proportion to
          ! its mass (subject to a numerical safeguard - see rateAngularMomentumCGM()).
          rateAngularMomentumAccretionHot    =rateAngularMomentumCGM(rateMassAccretionHot ,hotHalo%mass    (),hotHalo%angularMomentum    ())
          if (hotHalo%angularMomentumColdIsGettable()) then
             rateAngularMomentumAccretionCold=rateAngularMomentumCGM(rateMassAccretionCold,hotHalo%massCold(),hotHalo%angularMomentumCold())
          else
             rateAngularMomentumAccretionCold=rateAngularMomentumCGM(rateMassAccretionCold,0.0d0             ,0.0d0                        )
          end if
       end if
    else
       rateAngularMomentumAccretionHot       =0.0d0
       rateAngularMomentumAccretionCold      =0.0d0
    end if
    ! Apply accretion rates for the hot mode. If negative CGM masses are not allowed, rates that would drive a CGM mass negative are
    ! not applied - the corresponding metal rates are skipped also, so that metals can not be added to, or removed from, gas which
    ! is not present.
    if (rateMassAccretionHot    > 0.0d0 .or. hotHalo%          mass() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call hotHalo%                massRate(rateMassAccretionHot            ,interrupt,functionInterrupt)
       call hotHalo%          abundancesRate(rateMetalsAccretionHot          ,interrupt,functionInterrupt)
    end if
    if (rateMassAccretionCold   > 0.0d0 .or. hotHalo%      massCold() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call hotHalo%            massColdRate(rateMassAccretionCold           ,interrupt,functionInterrupt)
       call hotHalo%      abundancesColdRate(rateMetalsAccretionCold         ,interrupt,functionInterrupt)
    end if
    if (rateMassAccretionFailed > 0.0d0 .or. hotHalo%unaccretedMass() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call hotHalo%      unaccretedMassRate(rateMassAccretionFailed         ,interrupt,functionInterrupt)
       ! Only accumulate the rate of change of unaccreted abundances if the hot halo component tracks them. (For a component that
       ! does not, setting a non-zero rate triggers an interrupt to create the component - which already exists, so evolution would
       ! never proceed.)
       if (hotHalo%unaccretedAbundancesIsSettable())                                                           &
            & call hotHalo%unaccretedAbundancesRate(rateMetalsAccretionFailed    ,interrupt,functionInterrupt)
    end if
    ! Rates of chemicals and angular momentum are subject to the same condition as the mass rate of their mode.
    if (rateMassAccretionHot    > 0.0d0 .or. hotHalo%          mass() > 0.0d0 .or. self%allowNegativeCGMMass) then
       if (self%countChemicals > 0) &
            & call hotHalo%          chemicalsRate(rateChemicalsAccretionHot       ,interrupt,functionInterrupt)
       call        hotHalo%    angularMomentumRate(rateAngularMomentumAccretionHot ,interrupt,functionInterrupt)
    end if
    if (rateMassAccretionCold   > 0.0d0 .or. hotHalo%      massCold() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call        hotHalo%angularMomentumColdRate(rateAngularMomentumAccretionCold,interrupt,functionInterrupt)
    end if
    return

  contains

    double precision function rateAngularMomentumCGM(rateMass,mass,angularMomentum)
      !!{RST
      Return the rate of change of the angular momentum of a :term:`CGM` reservoir of the given ``mass`` and ``angularMomentum``
      due to accretion of gas at rate ``rateMass``. Accreted gas (``rateMass``\ :math:`>0`) carries the specific angular momentum
      of material accreted by the halo. If that is negative it removes no more than the specific angular momentum of the
      reservoir, :math:`\max(0,J)/M`, per unit mass accreted, so that the reservoir angular momentum decays smoothly towards zero
      rather than being driven negative. (Switching negative accretion off abruptly when the reservoir angular momentum reaches
      zero lets the ODE solver step past zero by an amount significant compared to the reservoir, while limiting the specific
      angular momentum of accreted gas to be non-negative would bias that of the reservoir above that of the halo whenever the
      halo's angular momentum decreases as it grows.) Removed gas (``rateMass``\ :math:`<0`) carries the specific angular momentum
      of the reservoir, or none if the reservoir mass is non-positive.

      The specific angular momentum of removed gas is limited to lie between zero and ``factorAngularMomentumSpecificMaximum``
      times the larger of the mean specific angular momentum of the halo and that of material accreted by the halo. This limit is a
      numerical safeguard, not physics: the rate of mass removal need not decrease as the reservoir empties, so as its mass passes
      through zero the ratio of its angular momentum to its mass (both then dominated by numerical errors) can become arbitrarily
      large, driving rates of change of angular momentum which the ODE solver can not follow. (In a quickTest model the specific
      angular momentum of the hot-mode :term:`CGM` exceeds the mean of its halo by at most a factor of about 5, so the limit does
      not bind for any reservoir of significant mass.)
      !!}
      implicit none
      double precision, intent(in   ) :: rateMass                                   , mass, &
           &                             angularMomentum
      double precision, parameter     :: factorAngularMomentumSpecificMaximum=10.0d0
      double precision                :: angularMomentumSpecificMaximum

      if      (rateMass > 0.0d0) then
         if (spin%angularMomentumSpecificAccreted() >= 0.0d0) then
            rateAngularMomentumCGM=+spin%angularMomentumSpecificAccreted()     &
                 &                 *rateMass
         else if (angularMomentum > 0.0d0 .and. mass > 0.0d0) then
            if (-spin%angularMomentumSpecificAccreted()*mass < angularMomentum) then
               rateAngularMomentumCGM=+spin%angularMomentumSpecificAccreted()  &
                    &                 *rateMass
            else
               rateAngularMomentumCGM=-angularMomentum                         &
                    &                 /mass                                    &
                    &                 *rateMass
            end if
         else
            rateAngularMomentumCGM=+0.0d0
         end if
      else if (rateMass < 0.0d0 .and. mass > 0.0d0) then
         angularMomentumSpecificMaximum=+factorAngularMomentumSpecificMaximum          &
              &                         *max(                                          &
              &                              +spin %angularMomentum                ()  &
              &                              /basic%mass                           (), &
              &                              +spin %angularMomentumSpecificAccreted()  &
              &                             )
         if (max(0.0d0,angularMomentum) < angularMomentumSpecificMaximum*mass) then
            rateAngularMomentumCGM=+max(0.0d0,angularMomentum)                         &
                 &                 /mass                                               &
                 &                 *rateMass
         else
            rateAngularMomentumCGM=+angularMomentumSpecificMaximum                     &
                 &                 *rateMass
         end if
      else
         rateAngularMomentumCGM=+0.0d0
      end if
      return
    end function rateAngularMomentumCGM

  end subroutine cgmAccretionDifferentialEvolution
  
