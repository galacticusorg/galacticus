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
  Implements a node operator class that implements reincorporation of outflowing gas into the :term:`CGM`.
  !!}

  use :: Circumgalactic_Medium_Outflows_Reincorporations, only : circumgalacticMediumOutflowReincorporationClass

  !![
  <nodeOperator name="nodeOperatorCGMOutflowReincorporation" docformat="rst">
   <description>
   A node operator class that reincorporates gas previously ejected by stellar feedback back into the :term:`CGM` hot gas reservoir, using a :galacticus-class:`circumgalacticMediumOutflowReincorporationClass` to compute the reincorporation rate. ``includeSatellites`` controls whether satellite halos also have their outflowing gas reincorporated, or whether reincorporation is applied only to central galaxies.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorCGMOutflowReincorporation
     !!{RST
     A node operator class that implements reincorporation of outflowing gas into the :term:`CGM`.
     !!}
     private
     class  (circumgalacticMediumOutflowReincorporationClass), pointer :: circumgalacticMediumOutflowReincorporation_ => null()
     logical                                                           :: includeSatellites                       , outflowToColdMode
   contains
     final     ::                          cgmOutflowReincorporationDestructor
     procedure :: autoHook              => cgmOutflowReincorporationAutoHook
     procedure :: nodePromote           => cgmOutflowReincorporationNodePromote
     procedure :: differentialEvolution => cgmOutflowReincorporationDifferentialEvolution
  end type nodeOperatorCGMOutflowReincorporation
  
  interface nodeOperatorCGMOutflowReincorporation
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorCGMOutflowReincorporation` node operator class.
     !!}
     module procedure cgmOutflowReincorporationConstructorParameters
     module procedure cgmOutflowReincorporationConstructorInternal
  end interface nodeOperatorCGMOutflowReincorporation
  
contains
  
  function cgmOutflowReincorporationConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorCGMOutflowReincorporation` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodeOperatorCGMOutflowReincorporation          )                :: self
    type   (inputParameters                                ), intent(inout) :: parameters
    class  (circumgalacticMediumOutflowReincorporationClass), pointer       :: circumgalacticMediumOutflowReincorporation_
    logical                                                                 :: includeSatellites             , outflowToColdMode

    !![
    <inputParameter docformat="rst">
      <name>includeSatellites</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, perform reincorporation for all galaxies. Otherwise, reincorporation is performed only for central galaxies.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>outflowToColdMode</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, outflows are reincorporated into the cold mode component. Otherwise they are reincorporated into the hot mode component.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="circumgalacticMediumOutflowReincorporation" name="circumgalacticMediumOutflowReincorporation_" source="parameters"/>
    !!]
    self=nodeOperatorCGMOutflowReincorporation(includeSatellites,outflowToColdMode,circumgalacticMediumOutflowReincorporation_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="circumgalacticMediumOutflowReincorporation_"/>
    !!]
    return
  end function cgmOutflowReincorporationConstructorParameters

  function cgmOutflowReincorporationConstructorInternal(includeSatellites,outflowToColdMode,circumgalacticMediumOutflowReincorporation_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorCGMOutflowReincorporation` node operator class.
    !!}
    implicit none
    type   (nodeOperatorCGMOutflowReincorporation          )                        :: self
    class  (circumgalacticMediumOutflowReincorporationClass), intent(in   ), target :: circumgalacticMediumOutflowReincorporation_
    logical                                                 , intent(in   )         :: includeSatellites             , outflowToColdMode
    !![
    <constructorAssign variables="includeSatellites, outflowToColdMode, *circumgalacticMediumOutflowReincorporation_"/>
    !!]

    return
  end function cgmOutflowReincorporationConstructorInternal

  subroutine cgmOutflowReincorporationAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent, openMPThreadBindingAtLevel, dependencyDirectionAfter, dependencyRegEx
    implicit none
    class(nodeOperatorCGMOutflowReincorporation), intent(inout) :: self
    type (dependencyRegEx                      ), dimension(1)  :: dependenciesSatelliteMerger 

    dependenciesSatelliteMerger(1)=dependencyRegEx(dependencyDirectionAfter,'^remnantStructure:')
    call satelliteMergerEvent%attach(self,satelliteMerger,openMPThreadBindingAtLevel,label='cgmOutflowReincorporation',dependencies=dependenciesSatelliteMerger)
    return
  end subroutine cgmOutflowReincorporationAutoHook
  
  subroutine cgmOutflowReincorporationDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorCGMOutflowReincorporation` node operator class.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent
    implicit none
    type(nodeOperatorCGMOutflowReincorporation), intent(inout) :: self

    if (satelliteMergerEvent%isAttached(self,satelliteMerger)) call satelliteMergerEvent%detach(self,satelliteMerger)
    !![
    <objectDestructor name="self%circumgalacticMediumOutflowReincorporation_"/>
    !!]
    return
  end subroutine cgmOutflowReincorporationDestructor

  subroutine cgmOutflowReincorporationNodePromote(self,node)
    !!{RST
    Update the :term:`CGM` outflowed content of a node as a result of promotion.
    !!}
    use :: Galacticus_Nodes             , only : nodeComponentCGM
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances 
    implicit none
    class(nodeOperatorCGMOutflowReincorporation), intent(inout) :: self
    type (treeNode                             ), intent(inout) :: node
    type (treeNode                             ), pointer       :: nodeParent
    class(nodeComponentCGM                     ), pointer       :: CGMParent, CGM

    nodeParent => node      %parent
    CGM        => node      %CGM()
    CGMParent  => nodeParent%CGM()
    ! If the parent node has a hot halo component, then add it to that of this node, and perform other changes needed prior to
    ! promotion.
    select type (CGMParent)
    type is (nodeComponentCGM)
       ! The parent has no hot halo component - nothing to do.
    class default
       ! If outflowed mass is non-positive, set mass and all related quantities to zero.
       if (CGM%outflowedMass() <= 0.0d0) then
          call        CGM%outflowedMassSet           (                 0.0d0)
          if (CGM%outflowedAngularMomentumIsSettable())                       &
               & call CGM%outflowedAngularMomentumSet(                 0.0d0)
          call        CGM%outflowedAbundancesSet     (        zeroAbundances)
          if (CGM%      outflowedChemicalsIsSettable())                       &
               &  call CGM%outflowedChemicalsSet     (zeroChemicalAbundances)
       end if
       ! Transfer CGM from the parent node.
       if (CGM%           outflowedMassIsSettable())                                          &
            & call CGM%           outflowedMassSet(                                           &
            &                                           CGM      % outflowedMass           () &
            &                                          +CGMParent% outflowedMass           () &
            &                                     )
       if (CGM%outflowedAngularMomentumIsSettable())                                          &
            & call CGM%outflowedAngularMomentumSet(                                           &
            &                                           CGM      % outflowedAngularMomentum() &
            &                                          +CGMParent% outflowedAngularMomentum() &
            &                                     )
       if (CGM%     outflowedAbundancesIsSettable())                                          &
            & call CGM%     outflowedAbundancesSet(                                           &
            &                                           CGM      % outflowedAbundances     () &
            &                                          +CGMParent% outflowedAbundances     () &
            &                                     )
       if (CGM%      outflowedChemicalsIsSettable())                                          &
            & call CGM%      outflowedChemicalsSet(                                           &
            &                                           CGM      % outflowedChemicals      () &
            &                                          +CGMParent% outflowedChemicals      () &
            &                                         )
    end select
    return
  end subroutine cgmOutflowReincorporationNodePromote

  subroutine satelliteMerger(self,node)
    !!{RST
    Remove any hot halo associated with ``node`` before it merges with its host halo.
    !!}
    use :: Error                        , only : Error_Report
    use :: Abundances_Structure         , only : zeroAbundances
    use :: Chemical_Abundances_Structure, only : zeroChemicalAbundances 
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
    class is (nodeOperatorCGMOutflowReincorporation)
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
          call        CGMHost%           outflowedMassSet(                                       &
               &                                              +CGMHost%outflowedMass          () &
               &                                              +    CGM%outflowedMass          () &
               &                                         )
          if (CGMHost%outflowedAngularMomentumIsSettable())                                         &
               & call CGMHost%outflowedAngularMomentumSet(                                          &
               &                                               CGMHost  %outflowedAngularMomentum() &
               &                                              +CGM      %outflowedMass           () &
               &                                              *spinHost %         angularMomentum() &
               &                                              /basicHost%         mass           () &
               &                                         )
          if (CGMHost%     outflowedAbundancesIsSettable())                                       &
               & call CGMHost%     outflowedAbundancesSet(                                        &
               &                                               CGMHost%outflowedAbundances     () &
               &                                              +CGM    %outflowedAbundances     () &
               &                                         )
          if (CGMHost%      outflowedChemicalsIsSettable())                                       &
               & call CGMHost%      outflowedChemicalsSet(                                        &
               &                                               CGMHost%outflowedChemicals      () &
               &                                              +CGM    %outflowedChemicals      () &
               &                                             )
          call        CGM%               outflowedMassSet(                                            &
               &                                               0.0d0                                  &
               &                                         )
          if (CGM    %outflowedAngularMomentumIsSettable())                                           &
               & call CGM    %outflowedAngularMomentumSet(                                            &
               &                                               0.0d0                                  &
               &                                         )
          if (CGM    %     outflowedAbundancesIsSettable())                                           &
               & call CGM    %     outflowedAbundancesSet(                                            &
               &                                               zeroAbundances                         &
               &                                         )
          if (CGM    %      outflowedChemicalsIsSettable())                                           &
               & call CGM    %      outflowedChemicalsSet(                                            &
               &                                               zeroChemicalAbundances                 &
               &                                             )
       end select
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorCGMOutflowReincorporation] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorCGMOutflowReincorporation] class'//{introspection:location})
    end select
    return
  end subroutine satelliteMerger
  
  subroutine cgmOutflowReincorporationDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Perform accretion of gas into the :term:`CGM`.
    !!}
    use :: Abundances_Structure         , only : abundances        , operator(*)
    use :: Chemical_Abundances_Structure, only : chemicalAbundances, operator(*)
    use :: Galacticus_Nodes             , only : nodeComponentCGM  , propertyInactive
    implicit none
    class           (nodeOperatorCGMOutflowReincorporation), intent(inout), target  :: self
    type            (treeNode                             ), intent(inout), target  :: node
    logical                                                , intent(inout)          :: interrupt
    procedure       (interruptTask                        ), intent(inout), pointer :: functionInterrupt
    integer                                                , intent(in   )          :: propertyType
    class           (nodeComponentCGM                   )               , pointer   :: CGM
    type            (abundances                         ), save                     :: rateAbundancesReturn
    type            (chemicalAbundances                 ), save                     :: rateChemicalsReturn
    !$omp threadprivate(rateAbundancesReturn,rateChemicalsReturn)
    double precision                                                                :: massOutflowed            , rateMassReturn, &
         &                                                                             rateAngularMomentumReturn
    !$GLC attributes unused :: interrupt, functionInterrupt

    ! Return immediately if inactive variables are requested.
    if (propertyInactive(propertyType)) return
    ! Get the hot halo component.
    CGM => node%CGM()
    ! Don't reincorporate gas for satellites if requested.
    if (.not.self%includeSatellites.and.node%isSatellite()) return
    ! Get the hot halo component.
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! No hot halo exists - nothing to do.
    class default
       ! Move outflowed material back to the hot reservoir.
       massOutflowed =CGM                                                %outflowedMass(    )
       rateMassReturn=self   %circumgalacticMediumOutflowReincorporation_%rate         (node)
       if (massOutflowed > 0.0d0) then
          rateAbundancesReturn     =+        rateMassReturn                                        &
               &                    *CGM%outflowedAbundances     ()                                &
               &                    /        massOutflowed
          rateAngularMomentumReturn=+CGM%outflowedAngularMomentum()*(rateMassReturn/massOutflowed)
          rateAbundancesReturn     =+CGM%outflowedAbundances     ()*(rateMassReturn/massOutflowed)
          rateChemicalsReturn      =+CGM%outflowedChemicals      ()*(rateMassReturn/massOutflowed)
          call            CGM%           outflowedMassRate(-           rateMassReturn)
          call            CGM%outflowedAngularMomentumRate(-rateAngularMomentumReturn)
          call            CGM%     outflowedAbundancesRate(-     rateAbundancesReturn)
          if (CGM%outflowedChemicalsIsSettable()) &
               & call     CGM%      outflowedChemicalsRate(-      rateChemicalsReturn)
          if (self%outflowToColdMode) then
             call        CGM%                massColdRate(+           rateMassReturn)
             call        CGM%     angularMomentumColdRate( rateAngularMomentumReturn)
             call        CGM%          abundancesColdRate(      rateAbundancesReturn)
          else
             call        CGM%                    massRate(+           rateMassReturn)
             call        CGM%         angularMomentumRate( rateAngularMomentumReturn)
             call        CGM%              abundancesRate(      rateAbundancesReturn)
             if (CGM%outflowedChemicalsIsSettable()) &
                  & call CGM%               chemicalsRate(       rateChemicalsReturn)
          end if
          ! Trigger an event to allow other processes to respond to this reincorporation.
          !![ 
	  <eventHook name="CGMMassReincorporation">
	    <import>
	      <module name="Galacticus_Nodes"     symbols="nodeComponentCGM"/>
	      <module name="Abundances_Structure" symbols="abundances"      />
	    </import>
	    <interface>
	      class           (nodeComponentCGM), intent(inout) :: CGM
	      double precision                      , intent(in   ) :: rateMassReturn
	      type            (abundances          ), intent(in   ) :: rateAbundancesReturn
	    </interface>
	    <callWith>CGM,rateMassReturn,rateAbundancesReturn</callWith>
	  </eventHook>
          !!]
       end if
    end select
    return
  end subroutine cgmOutflowReincorporationDifferentialEvolution
  
