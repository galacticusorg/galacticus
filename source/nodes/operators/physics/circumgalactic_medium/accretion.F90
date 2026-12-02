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
   A node operator class that drives the inflow of gas from the :term:`IGM` into the circumgalactic medium (:term:`CGM`) at each ODE timestep, using a :galacticus-class:`accretionHaloClass` object to compute the mass and angular momentum accretion rates. ``allowNegativeCGMMass`` controls whether the :term:`CGM` gas mass is permitted to go negative (rates driving it negative are optionally truncated to zero). ``angularMomentumAlwaysGrows`` forces :term:`CGM` angular momentum to only increase, preventing reversal from negative accretion rates.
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
      Specifies whether or not negative rates of accretion of angular momentum into the hot halo will be treated as positive for the purposes of computing the hot halo angular momentum.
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
    use :: Accretion_Halos , only : accretionModeTotal     , accretionModeHot
    use :: Galacticus_Nodes, only : nodeComponentCGM       , nodeComponentBasic, nodeComponentSpin, nodeEvent, &
         &                          nodeEventSubhaloPromotion
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout), target  :: self
    type            (treeNode                ), intent(inout), target  :: node
    class           (nodeComponentBasic      )               , pointer :: basic
    class           (nodeComponentCGM        )               , pointer :: CGM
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
       CGM   => node%CGM  (autoCreate=.true.)
       basic => node%basic(                 )
       spin  => node%spin (                 )
       ! Compute the initial angular momentum.
       angularMomentum=+spin %angularMomentum() &
            &          *      massHotHalo       &
            &          /basic%mass           ()
       ! Set the other initial properties.
       call        CGM%                massSet(                          massHotHalo                                   )
       call        CGM%      unaccretedMassSet(                          massFailedHotHalo                             )
       if (CGM%     angularMomentumIsSettable()) &
            & call CGM%     angularMomentumSet(                          angularMomentum                               )
       call        CGM%          abundancesSet(self%accretionHalo_%      accretedMassMetals   (node,accretionModeHot  ))
       if (CGM%unaccretedAbundancesIsSettable()) &
            & call CGM%unaccretedAbundancesSet(self%accretionHalo_%failedAccretedMassMetals   (node,accretionModeTotal))
       if (CGM%           chemicalsIsSettable()) &
            & call CGM%           chemicalsSet(self%accretionHalo_%      accretedMassChemicals(node,accretionModeHot  ))
    end if
    return
  end subroutine cgmAccretionNodeInitialize
  
  subroutine cgmAccretionNodePromote(self,node)
    !!{RST
    Update the :term:`CGM` content of a node as a result of promotion.
    !!}
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentCGM, nodeComponentCGMStandard
    implicit none
    class(nodeOperatorCGMAccretion), intent(inout) :: self
    type (treeNode                ), intent(inout) :: node
    type (treeNode                ), pointer       :: nodeParent
    class(nodeComponentCGM        ), pointer       :: CGMParent, CGM

    nodeParent => node      %parent
    CGMParent  => nodeParent%CGM()
    ! If the parent node has a hot halo component, then add it to that of this node, and perform other changes needed prior to
    ! promotion.
    select type (CGMParent)
    type is (nodeComponentCGM)
       ! The parent has no hot halo component - nothing to do.
    class default
       CGM => node%CGM(autoCreate=.true.)
       ! If mass is non-positive, set mass and all related quantities to zero.
       if (CGM%         mass() <= 0.0d0) then
          call        CGM%         massSet           (                 0.0d0)
          if (CGM%         angularMomentumIsSettable())                       &
               & call CGM%         angularMomentumSet(                 0.0d0)
          call        CGM%         abundancesSet     (        zeroAbundances)
          if (CGM%               chemicalsIsSettable())                       &
               & call CGM%         chemicalsSet      (zeroChemicalAbundances)
       end if
       ! Transfer CGM from the parent node.
       call        CGM%          unaccretedMassSet(                                           &
            &                                          +CGM      %unaccretedMass           () &
            &                                          +CGMParent%unaccretedMass           () &
            &                                         )
       call        CGM%                    massSet(                                           &
            &                                          +CGM      %          mass           () &
            &                                          +CGMParent%          mass           () &
            &                                     )
       if (CGM%         angularMomentumIsSettable())                                          &
            & call CGM%         angularMomentumSet(                                           &
            &                                           CGM      %          angularMomentum() &
            &                                          +CGMParent%          angularMomentum() &
            &                                     )
       if (CGM%    unaccretedAbundancesIsSettable())                                          &
            & call CGM%    unaccretedAbundancesSet(                                           &
            &                                           CGM      %unaccretedAbundances     () &
            &                                          +CGMParent%unaccretedAbundances     () &
            &                                         )
       call        CGM% abundancesSet             (                                           &
            &                                          +CGM      %          abundances     () &
            &                                          +CGMParent%          abundances     () &
            &                                     )
       if (CGM%               chemicalsIsSettable())                                          &
            & call CGM%               chemicalsSet(                                           &
            &                                           CGM      %          chemicals      () &
            &                                          +CGMParent%          chemicals      () &
            &                                         )
    end select
    return
  end subroutine cgmAccretionNodePromote

  subroutine cgmAccretionNodesMerge(self,node)
    !!{RST
    Update the :term:`CGM` content of a node as a result of a merger.
    !!}
    use :: Abundances_Structure         , only : abundances        , zeroAbundances        , operator(*)
    use :: Chemical_Abundances_Structure, only : chemicalAbundances, zeroChemicalAbundances, operator(*)      , operator(>)
    use :: Accretion_Halos              , only : accretionModeHot  , accretionModeTotal    , accretionModeCold
    use :: Galacticus_Nodes             , only : nodeComponentBasic, nodeComponentCGM      , nodeComponentSpin
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout) :: self
    type            (treeNode                ), intent(inout) :: node
    type            (treeNode                ), pointer       :: nodeParent
    class           (nodeComponentCGM        ), pointer       :: CGMParent                  , CGM
    class           (nodeComponentBasic      ), pointer       :: basicParent                , basic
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
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! No hot halo exists - nothing to do.
    class default
       ! Find the parent node and its hot halo component.
       nodeParent => node      %parent
       CGMParent  => nodeParent%CGM(autoCreate=.true.)
       ! Get the basic components.
       basic       => node      %basic()
       basicParent => nodeParent%basic()
       spinParent  => nodeParent%spin ()
       ! Any gas that failed to be accreted by this halo is always transferred to the parent.
       call    CGMParent%      unaccretedMassSet(CGMParent%unaccretedMass      ()+CGM%unaccretedMass      ())
       call    CGM      %      unaccretedMassSet(0.0d0                                                      )
       if (CGMParent%unaccretedAbundancesIsSettable()) then
          call CGMParent%unaccretedAbundancesSet(CGMParent%unaccretedAbundances()+CGM%unaccretedAbundances())
          call CGM      %unaccretedAbundancesSet(zeroAbundances                                             )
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
       massUnaccretedReservoir=CGMParent%unaccretedMass()
       if (CGMParent%unaccretedAbundancesIsSettable()) &
            & massMetalsUnaccretedReservoir=CGMParent%unaccretedAbundances()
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
          call CGMParent%unaccretedMassSet(CGMParent%unaccretedMass()-massReaccreted)
          call CGMParent%          massSet(CGMParent%          mass()+massReaccreted)
          ! Reaccrete the metals.
          if (CGMParent%unaccretedAbundancesIsSettable()) then
             massMetalsReaccreted=+massMetalsUnaccretedReservoir &
                  &               *fractionReaccreted
             call CGMParent%unaccretedAbundancesSet(CGMParent%unaccretedAbundances()-massMetalsReaccreted)
             call CGMParent%          abundancesSet(CGMParent%          abundances()+massMetalsReaccreted)
          end if
          ! Compute the reaccreted angular momentum.
          if (CGMParent%angularMomentumIsSettable()) then
             angularMomentumAccreted=+            massReaccreted    &
                  &                  *spinParent %angularMomentum() &
                  &                  /basicParent%mass           ()
             call CGMParent%angularMomentumSet(CGMParent%angularMomentum()+angularMomentumAccreted)
          end if
       end if
       ! Compute the reaccreted chemicals.
       !! First, find the chemicals mass that would be successfully accreted.
       massChemicalsAccreted=self%accretionHalo_%accretedMassChemicals(nodeParent,accretionModeHot)
       !! Find the mass fraction of chemicals that would be successfully accreted.
       if (massChemicalsAccreted > zeroChemicalAbundances) then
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
          call CGMParent%chemicalsSet(CGMParent%chemicals()+massChemicalsReaccreted)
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
          call CGMParent%unaccretedMassSet(CGMParent%unaccretedMass()-massReaccreted)
          call CGMParent%      massColdSet(CGMParent%      massCold()+massReaccreted)
          ! Reaccrete the metals.
          if (CGMParent%unaccretedAbundancesIsSettable()) then
             massMetalsReaccreted=+massMetalsUnaccretedReservoir &
                  &               *fractionReaccreted
             call CGMParent%unaccretedAbundancesSet(CGMParent%unaccretedAbundances()-massMetalsReaccreted)
             call CGMParent%      abundancesColdSet(CGMParent%      abundancesCold()+massMetalsReaccreted)
          end if
          ! Compute the reaccreted angular momentum.
          if (CGMParent%angularMomentumColdIsSettable()) then
             angularMomentumAccreted=+            massReaccreted    &
                  &                  *spinParent %angularMomentum() &
                  &                  /basicParent%mass           ()
             call CGMParent%angularMomentumColdSet(CGMParent%angularMomentumCold()+angularMomentumAccreted)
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
    use :: Galacticus_Nodes             , only : nodeComponentCGM  , nodeComponentSpin, nodeComponentBasic
    use :: ISO_Varying_String           , only : char
    use :: Function_Classes             , only : functionClass
    implicit none
    class(*                 ), intent(inout)         :: self
    type (treeNode          ), intent(inout), target :: node
    type (treeNode          ), pointer               :: nodeHost
    class(nodeComponentBasic), pointer               :: basicHost
    class(nodeComponentCGM  ), pointer               :: CGMHost, CGM
    class(nodeComponentSpin ), pointer               :: spinHost

    select type (self)
    class is (nodeOperatorCGMAccretion)
       ! Get the hot halo component.
       CGM => node%CGM()
       select type (CGM)
       type is (nodeComponentCGM)
          ! No hot halo exists - nothing to do.
       class default
          ! Find the node to merge with.
          nodeHost  => node    %mergesWith(                 )
          basicHost => nodeHost%basic     (                 )
          CGMHost   => nodeHost%CGM       (autoCreate=.true.)
          spinHost  => nodeHost%spin      (                 )
          ! Move the hot halo to the host.
          call        CGMHost%                    massSet(                                         &
               &                                              +CGMHost%          mass           () &
               &                                              +CGM    %          mass           () &
               &                                             )
          call        CGMHost%          unaccretedMassSet(                                         &
               &                                               CGMHost%unaccretedMass           () &
               &                                              +CGM    %unaccretedMass           () &
               &                                         )
          if (CGMHost%         angularMomentumIsSettable())                                          &
               & call CGMHost%         angularMomentumSet(                                           &
               &                                               CGMHost  %          angularMomentum() &
               &                                              +CGM      %          mass           () &
               &                                              *spinHost %          angularMomentum() &
               &                                              /basicHost%          mass           () &
               &                                             )
          call        CGMHost%              abundancesSet(                                         &
               &                                              +CGMHost%          abundances     () &
               &                                              +CGM    %          abundances     () &
               &                                         )
          if (CGMHost%    unaccretedAbundancesIsSettable())                                        &
               & call CGMHost%    unaccretedAbundancesSet(                                         &
               &                                               CGMHost%unaccretedAbundances     () &
               &                                              +CGM    %unaccretedAbundances     () &
               &                                         )
          if (CGMHost%               chemicalsIsSettable())                                        &
               & call CGMHost%               chemicalsSet(                                         &
               &                                               CGMHost%          chemicals      () &
               &                                              +CGM    %          chemicals      () &
               &                                             )
          call        CGM    %                    massSet(                                             &
               &                                               0.0d0                                   &
               &                                         )
          if (CGM   %          angularMomentumIsSettable())                                            &
               & call CGM    %         angularMomentumSet(                                             &
               &                                               0.0d0                                   &
               &                                             )
          call        CGM    %              abundancesSet(                                             &
               &                                               zeroAbundances                          &
               &                                         )
          if (CGM        %unaccretedAbundancesIsSettable())                                            &
               & call CGM    %    unaccretedAbundancesSet(                                             &
               &                                               zeroAbundances                          &
               &                                         )
          if (CGM    %               chemicalsIsSettable())                                            &
               & call CGM    %               chemicalsSet(                                             &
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
    use :: Accretion_Halos              , only : accretionModeTotal, accretionModeHot , accretionModeCold
    use :: Galacticus_Nodes             , only : nodeComponentCGM  , nodeComponentSpin, nodeComponentBasic, propertyInactive
    implicit none
    class           (nodeOperatorCGMAccretion), intent(inout), target  :: self
    type            (treeNode                ), intent(inout), target  :: node
    logical                                   , intent(inout)          :: interrupt
    procedure       (interruptTask           ), intent(inout), pointer :: functionInterrupt
    integer                                   , intent(in   )          :: propertyType
    class           (nodeComponentBasic    )               , pointer   :: basic
    class           (nodeComponentCGM      )               , pointer   :: CGM
    class           (nodeComponentSpin     )               , pointer   :: spin
    type            (abundances            ), save                     :: rateMetalsAccretionHot         , rateMetalsAccretionCold         , &
         &                                                                rateMetalsAccretionFailed
    type            (chemicalAbundances      ), save                   :: rateChemicalsAccretionHot
    !$omp threadprivate(rateMetalsAccretionHot,rateMetalsAccretionCold,rateMetalsAccretionFailed,rateChemicalsAccretionHot)
    double precision                                                   :: rateMassAccretionHot           , rateMassAccretionCold           , &
         &                                                                rateAngularMomentumAccretionHot, rateAngularMomentumAccretionCold, &
         &                                                                rateMassAccretionFailed
    ! Return immediately if inactive variables are requested.
    if (propertyInactive(propertyType)) return
    ! Get the components needed.
    basic => node%basic()
    CGM   => node%CGM  ()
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
    if (CGM%angularMomentumIsSettable()) then
       spin                            =>  node%spin                           ()
       rateAngularMomentumAccretionHot =  +spin%angularMomentumSpecificAccreted() &
            &                             *     rateMassAccretionHot
       rateAngularMomentumAccretionCold=  +spin%angularMomentumSpecificAccreted() &
            &                             *     rateMassAccretionCold
       if (self%angularMomentumAlwaysGrows) then
          rateAngularMomentumAccretionHot =abs(rateAngularMomentumAccretionHot )
          rateAngularMomentumAccretionCold=abs(rateAngularMomentumAccretionCold)
       end if
    else
       rateAngularMomentumAccretionHot =  +0.0d0
       rateAngularMomentumAccretionCold=  +0.0d0
    end if
    ! Apply accretion rates for the hot mode. If negative CGM masses are not allowed, rates that would drive a CGM mass negative are
    ! not applied - the corresponding metal rates are skipped also, so that metals can not be added to, or removed from, gas which
    ! is not present.
    if (rateMassAccretionHot    > 0.0d0 .or. CGM%          mass() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call CGM%                massRate(rateMassAccretionHot            ,interrupt,functionInterrupt)
       call CGM%          abundancesRate(rateMetalsAccretionHot          ,interrupt,functionInterrupt)
    end if
    if (rateMassAccretionCold   > 0.0d0 .or. CGM%      massCold() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call CGM%            massColdRate(rateMassAccretionCold           ,interrupt,functionInterrupt)
       call CGM%      abundancesColdRate(rateMetalsAccretionCold         ,interrupt,functionInterrupt)
    end if
    if (rateMassAccretionFailed > 0.0d0 .or. CGM%unaccretedMass() > 0.0d0 .or. self%allowNegativeCGMMass) then
       call CGM%      unaccretedMassRate(rateMassAccretionFailed         ,interrupt,functionInterrupt)
       ! Only accumulate the rate of change of unaccreted abundances if the hot halo component tracks them. (For a component that
       ! does not, setting a non-zero rate triggers an interrupt to create the component - which already exists, so evolution would
       ! never proceed.)
       if (CGM%unaccretedAbundancesIsSettable())                                                           &
            & call CGM%unaccretedAbundancesRate(rateMetalsAccretionFailed    ,interrupt,functionInterrupt)
    end if
    if (self%countChemicals > 0) &
         & call CGM%           chemicalsRate(rateChemicalsAccretionHot       ,interrupt,functionInterrupt)
    call        CGM%     angularMomentumRate(rateAngularMomentumAccretionHot ,interrupt,functionInterrupt)
    call        CGM% angularMomentumColdRate(rateAngularMomentumAccretionCold,interrupt,functionInterrupt)
    return
  end subroutine cgmAccretionDifferentialEvolution
  
