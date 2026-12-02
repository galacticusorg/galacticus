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
  Implements a node operator class that implements starvation of subhalos by removal of their :term:`CGM`.
  !!}

  use :: Cosmology_Parameters, only : cosmologyParametersClass

  !![
  <nodeOperator name="nodeOperatorCGMStarvation" docformat="rst">
   <description>
   A node operator class that removes :term:`CGM` gas from subhalos at node merger events, simulating environmental gas
   starvation. ``starveOutflowsOnly`` limits removal to outflowing gas only, transferring it to the host halo's :term:`CGM`
   instead of destroying it. ``fractionBaryonLimitInNodeMerger`` optionally trims the merged halo's :term:`CGM` gas (hot-mode gas,
   with its angular momentum, abundances, and chemicals proportionally, and any cold-mode gas, with its abundances) to enforce the
   universal baryon fraction at node mergers.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCGMStarvation
     !!{RST
     A node operator class that implements starvation of subhalos by removal of their :term:`CGM`.
     !!}
     private
     class  (cosmologyParametersClass), pointer :: cosmologyParameters_ => null()
     logical                                    :: starveOutflowsOnly            , fractionBaryonLimitInNodeMerger
   contains
     final     ::                              cgmStarvationDestructor
     procedure :: nodesMerge                => cgmStarvationNodesMerge
     procedure :: differentialEvolutionPost => cgmStarvationDifferentialEvolutionPost
  end type nodeOperatorCGMStarvation
  
  interface nodeOperatorCGMStarvation
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCGMStarvation` node operator class.
     !!}
     module procedure cgmStarvationConstructorParameters
     module procedure cgmStarvationConstructorInternal
  end interface nodeOperatorCGMStarvation
  
contains
  
  function cgmStarvationConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCGMStarvation` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodeOperatorCGMStarvation)                :: self
    type   (inputParameters          ), intent(inout) :: parameters
    class  (cosmologyParametersClass ), pointer       :: cosmologyParameters_
    logical                                           :: starveOutflowsOnly  , fractionBaryonLimitInNodeMerger
    
    !![
    <inputParameter docformat="rst">
      <name>starveOutflowsOnly</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, only starve outflowing gas by transferring it to the :term:`CGM` of the host halo.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fractionBaryonLimitInNodeMerger</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Controls whether the :term:`CGM` gas content of nodes should be limited to not exceed the universal baryon fraction at node
      merger events. If set to ``true``, :term:`CGM` gas (hot-mode gas, with its angular momentum, abundances, and chemicals
      proportionally, and any cold-mode gas, with its abundances) will be removed from the merged halo to the unaccreted gas
      reservoir to limit the baryonic mass to the universal baryon fraction where possible.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nodeOperatorCGMStarvation(starveOutflowsOnly,fractionBaryonLimitInNodeMerger,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>  
    !!]
    return
  end function cgmStarvationConstructorParameters

  function cgmStarvationConstructorInternal(starveOutflowsOnly,fractionBaryonLimitInNodeMerger,cosmologyParameters_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCGMStarvation` node operator class.
    !!}
    implicit none
    type   (nodeOperatorCGMStarvation)                        :: self
    class  (cosmologyParametersClass ), intent(in   ), target :: cosmologyParameters_
    logical                           , intent(in   )         :: starveOutflowsOnly  , fractionBaryonLimitInNodeMerger
    !![
    <constructorAssign variables="starveOutflowsOnly, fractionBaryonLimitInNodeMerger, *cosmologyParameters_"/>
    !!]

    return
  end function cgmStarvationConstructorInternal

  subroutine cgmStarvationDestructor(self)    
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCGMStarvation` node operator class.
    !!}
    implicit none
    type(nodeOperatorCGMStarvation), intent(inout) :: self
    
    !![
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine cgmStarvationDestructor

  subroutine cgmStarvationNodesMerge(self,node)
    !!{RST
    Update the :term:`CGM` content of a node as a result of a merger.
    !!}
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Accretion_Halos              , only : accretionModeHot      , accretionModeTotal  , accretionModeCold
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances
    use :: Galactic_Structure_Options   , only : componentTypeAll      , massTypeBaryonic
    use :: Galacticus_Nodes             , only : nodeComponentBasic    , nodeComponentCGM, nodeComponentSpin
    use :: Mass_Distributions           , only : massDistributionClass
    use :: Error                        , only : Error_Report 
    implicit none
    class           (nodeOperatorCGMStarvation), intent(inout) :: self
    type            (treeNode                 ), intent(inout) :: node
    type            (treeNode                 ), pointer       :: nodeParent
    class           (nodeComponentCGM         ), pointer       :: CGMParent        , CGM
    class           (nodeComponentBasic       ), pointer       :: basicParent      , basic
    class           (nodeComponentSpin        ), pointer       :: spinParent
    class           (massDistributionClass    ), pointer       :: massDistribution_
    double precision                                           :: baryonicMassCurrent, baryonicMassMaximum, &
         &                                                        fractionRemove     , massCGMTotal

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
       if (                                                     .not.self%starveOutflowsOnly) then
          call        CGMParent%                    massSet(                                          &
               &                                                 CGMParent%mass                    () &
               &                                                +CGM      %mass                    () &
               &                                               )
          if (CGMParent%    angularMomentumIsSettable())                                                &
               & call CGMParent%         angularMomentumSet(                                            &
               &                                                 CGMParent  %angularMomentum         () &
               &                                                +CGM        %mass                    () &
               &                                                *spinParent %angularMomentum         () &
               &                                                /basicParent%mass                    () &
               &                                               )
          if (CGMParent%           massColdIsSettable())                                              &
               & call CGMParent%                massColdSet(                                          &
               &                                                 CGMParent %massCold               () &
               &                                                +CGM       %massCold               () &
               &                                               )
          if (CGMParent%angularMomentumColdIsSettable())                                                &
               & call CGMParent%     angularMomentumColdSet(                                            &
               &                                                 CGMParent   %angularMomentumCold    () &
               &                                                +CGM         %massCold               () &
               &                                                *spinParent  %angularMomentum        () &
               &                                                /basicParent %mass                   () &
               &                                               )
       end if
       if (CGMParent%           outflowedMassIsSettable()                                     )       &
            & call    CGMParent%           outflowedMassSet(                                          &
            &                                                    CGMParent%outflowedMass           () &
            &                                                   +CGM      %outflowedMass           () &
            &                                                  )
       if (CGMParent%outflowedAngularMomentumIsSettable()                                     )         &
            & call    CGMParent%outflowedAngularMomentumSet(                                            &
            &                                                    CGMParent  %outflowedAngularMomentum() &
            &                                                   +CGM        %outflowedMass           () &
            &                                                   *spinParent %angularMomentum         () &
            &                                                   /basicParent%mass                    () &
            &                                                  )
       if (                                                     .not.self%starveOutflowsOnly) then
          call        CGM      %                    massSet(                                              &
               &                                                 0.0d0                                    &
               &                                               )
          if (CGM%            angularMomentumIsSettable()                                    )        &
               & call CGM      %         angularMomentumSet(                                          &
               &                                                 0.0d0                                &
               &                                               )
          if (CGM%                   massColdIsSettable())                                                &
               & call CGM      %                massColdSet(                                              &
               &                                                 0.0d0                                    &
               &                                               )
          if (CGM%        angularMomentumColdIsSettable())                                                &
               & call CGM      %     angularMomentumColdSet(                                              &
               &                                                 0.0d0                                    &
               &                                               )
       end if
       if (CGM%                  outflowedMassIsSettable()                                   )        &
            & call    CGM      %           outflowedMassSet(                                          &
            &                                                    0.0d0                                &
            &                                                  )
       if (CGM%       outflowedAngularMomentumIsSettable()                                   )        &
            & call    CGM      %outflowedAngularMomentumSet(                                          &
            &                                                    0.0d0                                &
            &                                                  )
       if (                                                     .not.self%starveOutflowsOnly) then
          call    CGMParent%    abundancesSet(                                 &
               &                                   CGMParent%abundances     () &
               &                                  +CGM      %abundances     () &
               &                                 )
          call    CGM      %    abundancesSet(                                     &
               &                                   zeroAbundances                  &
               &                                 )
          if (CGM%abundancesColdIsSettable())  then
             call CGMParent%abundancesColdSet(                                 &
                  &                                CGMParent %abundancesCold() &
                  &                               +CGM       %abundancesCold() &
                  &                              )
             call CGM      %abundancesColdSet(                                     &
                  &                                zeroAbundances                  &
                  &                              )
          end if          
       end if
       if (CGMParent%outflowedAbundancesIsSettable()                                    ) then
          call CGMParent%     outflowedAbundancesSet(                                          &
               &                                          CGMParent%outflowedAbundances     () &
               &                                         +CGM      %outflowedAbundances     () &
               &                                        )
          call CGM      %     outflowedAbundancesSet(                                              &
               &                                          zeroAbundances                           &
               &                                        )
       end if
       if (CGMParent%           chemicalsIsSettable() .and. .not.self%starveOutflowsOnly) then
          call CGMParent%               chemicalsSet(                                          &
               &                                          CGMParent%chemicals               () &
               &                                         +CGM      %chemicals               () &
               &                                        )
          call CGM      %               chemicalsSet(                                              &
               &                                          zeroChemicalAbundances                   &
               &                                        )
       end if
       if (CGMParent% outflowedChemicalsIsSettable()                                    ) then
          call CGMParent%      outflowedChemicalsSet(                                          &
               &                                          CGMParent%outflowedChemicals      () &
               &                                         +CGM      %outflowedChemicals      () &
               &                                        )
          call CGM      %      outflowedChemicalsSet(                                              &
               &                                          zeroChemicalAbundances                   &
               &                                        )
       end if
       ! Check if the baryon fraction in the parent hot halo exceeds the universal value. If it does, mitigate this by moving
       ! some of the mass to the failed accretion reservoir.
       if (self%fractionBaryonLimitInNodeMerger) then
          ! Get the default cosmology.
          massDistribution_   =>  nodeParent                            %massDistribution(massType=massTypeBaryonic)
          baryonicMassMaximum =  +basicParent                           %mass            (                         ) &
               &                 *self             %cosmologyParameters_%omegaBaryon     (                         ) &
               &                 /self             %cosmologyParameters_%omegaMatter     (                         )
          baryonicMassCurrent =  +massDistribution_                     %massTotal       (                         )
          massCGMTotal        =  +CGMParent                             %mass            (                         ) &
               &                 +CGMParent                             %massCold        (                         )
          !![
	  <objectDestructor name="massDistribution_"/>
	  !!]
          if (baryonicMassCurrent > baryonicMassMaximum .and. CGMParent%mass() > 0.0d0) then
             fractionRemove=min((baryonicMassCurrent-baryonicMassMaximum)/massCGMTotal,1.0d0)
             call    CGMParent%      unaccretedMassSet(                                                              &
                  &                                         CGMParent%unaccretedMass      ()                         &
                  &                                        +CGMParent%mass                ()*       fractionRemove   &
                  &                                       )
             call    CGMParent%unaccretedAbundancesSet(                                                              &
                  &                                         CGMParent%unaccretedAbundances()                         &
                  &                                        +CGMParent%abundances          ()*       fractionRemove   &
                  &                                       )
             call    CGMParent%                massSet( CGMParent%mass                ()*(1.0d0-fractionRemove))
             call    CGMParent%     angularMomentumSet( CGMParent%angularMomentum     ()*(1.0d0-fractionRemove))
             call    CGMParent%          abundancesSet( CGMParent%abundances          ()*(1.0d0-fractionRemove))
             call    CGMParent%          chemicalsSet ( CGMParent%chemicals           ()*(1.0d0-fractionRemove))
             if (CGMParent%massColdIsSettable()) then
                ! The same fraction of the cold mode CGM is also moved to the unaccreted reservoir.
                call CGMParent%      unaccretedMassSet(                                                              &
                     &                                     CGMParent%unaccretedMass      ()                          &
                     &                                    +CGMParent%massCold            ()*       fractionRemove    &
                     &                                   )
                call CGMParent%unaccretedAbundancesSet(                                                              &
                     &                                     CGMParent%unaccretedAbundances()                          &
                     &                                    +CGMParent%abundancesCold      ()*       fractionRemove    &
                     &                                   )
                call CGMParent%            massColdSet( CGMParent%massCold            ()*(1.0d0-fractionRemove))
                call CGMParent% angularMomentumColdSet( CGMParent%angularMomentumCold ()*(1.0d0-fractionRemove))
                call CGMParent%      abundancesColdSet( CGMParent%abundancesCold      ()*(1.0d0-fractionRemove))
             end if
          end if
       end if
    end select
    return
  end subroutine cgmStarvationNodesMerge

  subroutine cgmStarvationDifferentialEvolutionPost(self,node)
    !!{RST
    Starve subhalos at the end of each differential evolution step.
    !!}
    use :: Abundances_Structure                 , only : zeroAbundances
    use :: Chemical_Abundances_Structure        , only : zeroChemicalAbundances 
    use :: Galacticus_Nodes                     , only : nodeComponentCGM  , nodeComponentSpin, nodeComponentBasic
    implicit none
    class(nodeOperatorCGMStarvation), intent(inout) :: self
    type (treeNode                 ), intent(inout) :: node
    type (treeNode                 ), pointer       :: nodeParent
    class(nodeComponentBasic       ), pointer       :: basicParent
    class(nodeComponentCGM         ), pointer       :: CGMParent, CGM
    class(nodeComponentSpin        ), pointer       :: spinParent

    if (.not.node%isSatellite()) return
    CGM => node%CGM(autoCreate=.true.)
    select type (CGM)
    type is (nodeComponentCGM)
       ! No hot halo exists - nothing to do.
    class default
       ! Transfer any outflowed gas to the hot halo of the parent node.
       nodeParent => node%parent
       do while (nodeParent%isSatellite())
          nodeParent => nodeParent%parent
       end do
       basicParent => nodeParent%basic(                 )
       CGMParent   => nodeParent%CGM  (autoCreate=.true.)
       spinParent  => nodeParent%spin (                 )
       if (CGMParent%outflowedAngularMomentumIsSettable()) then
          call CGMParent%outflowedAngularMomentumSet(                                             &
               &                                          CGMParent   %outflowedAngularMomentum() &
               &                                         +CGM         %outflowedMass           () &
               &                                         *spinParent  %angularMomentum         () &
               &                                         /basicParent %mass                    () &
               &                                        )
          call CGM      %outflowedAngularMomentumSet(                                               &
               &                                          0.0d0                                     &
               &                                        )
       end if
       if (CGMParent%           outflowedMassIsSettable()) then
          call CGMParent%outflowedMassSet           (                                           &
               &                                          CGMParent %outflowedMass           () &
               &                                         +CGM       %outflowedMass           () &
               &                                        )
          call CGM      %outflowedMassSet           (                                               &
               &                                          0.0d0                                     &
               &                                        )
       end if
       if (CGMParent%     outflowedAbundancesIsSettable()) then
          call CGMParent%outflowedAbundancesSet     (                                           &
               &                                          CGMParent %outflowedAbundances     () &
               &                                         +CGM       %outflowedAbundances     () &
               &                                        )
          call CGM      %outflowedAbundancesSet     (                                               &
               &                                          zeroAbundances                            &
               &                                        )
       end if
       if (CGMParent%      outflowedChemicalsIsSettable()) then
          call CGMParent%outflowedChemicalsSet      (                                           &
               &                                          CGMParent %outflowedChemicals      () &
               &                                         +CGM       %outflowedChemicals      () &
               &                                        )
          call CGM      %outflowedChemicalsSet      (                                               &
               &                                          zeroChemicalAbundances                    &
               &                                        )
       end if
    end select
    return
  end subroutine cgmStarvationDifferentialEvolutionPost
