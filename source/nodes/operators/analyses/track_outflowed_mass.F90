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
  Implements a node operator class that tracks the mass and metals arriving in the :term:`CGM` from outflows.
  !!}

  !![
  <nodeOperator name="nodeOperatorTrackOutflowedMass" docformat="rst">
   <description>
   Tracks the cumulative mass and metal content arriving in the circumgalactic medium (:term:`CGM`) via stellar and AGN-driven outflows, enabling analysis of feedback-driven enrichment histories.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorTrackOutflowedMass
     !!{RST
     A node operator class that tracks the mass and metals arriving in the :term:`CGM` from outflows.
     !!}
     private
     integer :: massOutflowedID, massMetalsOutflowedID
   contains
     final     ::                                trackOutflowedMassDestructor
     procedure :: differentialEvolutionScales => trackOutflowedMassDifferentialEvolutionScales
     procedure :: autoHook                    => trackOutflowedMassAutoHook
  end type nodeOperatorTrackOutflowedMass
  
  interface nodeOperatorTrackOutflowedMass
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorTrackOutflowedMass` node operator class.
     !!}
     module procedure trackOutflowedMassConstructorParameters
     module procedure trackOutflowedMassConstructorInternal
  end interface nodeOperatorTrackOutflowedMass
  
contains

  function trackOutflowedMassConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorTrackOutflowedMass` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(nodeOperatorTrackOutflowedMass)                :: self
    type(inputParameters               ), intent(inout) :: parameters

    self=nodeOperatorTrackOutflowedMass()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function trackOutflowedMassConstructorParameters

  function trackOutflowedMassConstructorInternal() result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorTrackOutflowedMass` node operator class.
    !!}
    implicit none
    type(nodeOperatorTrackOutflowedMass) :: self

    !![
    <addMetaProperty component="CGM" name="massOutflowed"       id="self%massOutflowedID"       isEvolvable="yes" isCreator="yes"/>
    <addMetaProperty component="CGM" name="massMetalsOutflowed" id="self%massMetalsOutflowedID" isEvolvable="yes" isCreator="yes"/>
    !!]
    return
  end function trackOutflowedMassConstructorInternal

  subroutine trackOutflowedMassAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : openMPThreadBindingAtLevel, CGMMassEjectionEvent, CGMMassInflowEvent, CGMMassReincorporationEvent
    implicit none
    class(nodeOperatorTrackOutflowedMass), intent(inout) :: self

    call CGMMassEjectionEvent       %attach(self,trackOutflowedMassCGMMassRemoval        ,openMPThreadBindingAtLevel,label='trackOutflowedMass')
    call CGMMassInflowEvent         %attach(self,trackOutflowedMassCGMMassRemoval        ,openMPThreadBindingAtLevel,label='trackOutflowedMass')
    call CGMMassReincorporationEvent%attach(self,trackOutflowedMassCGMMassReincorporation,openMPThreadBindingAtLevel,label='trackOutflowedMass')
    return
  end subroutine trackOutflowedMassAutoHook

  subroutine trackOutflowedMassDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorTrackOutflowedMass` node operator class.
    !!}
    use :: Events_Hooks, only : CGMMassEjectionEvent, CGMMassInflowEvent, CGMMassReincorporationEvent
    implicit none
    type(nodeOperatorTrackOutflowedMass), intent(inout) :: self

    if (CGMMassEjectionEvent       %isAttached(self,trackOutflowedMassCGMMassRemoval        )) call CGMMassEjectionEvent       %detach(self,trackOutflowedMassCGMMassRemoval        )
    if (CGMMassInflowEvent         %isAttached(self,trackOutflowedMassCGMMassRemoval        )) call CGMMassInflowEvent         %detach(self,trackOutflowedMassCGMMassRemoval        )
    if (CGMMassReincorporationEvent%isAttached(self,trackOutflowedMassCGMMassReincorporation)) call CGMMassReincorporationEvent%detach(self,trackOutflowedMassCGMMassReincorporation)
    return
  end subroutine trackOutflowedMassDestructor

  subroutine trackOutflowedMassDifferentialEvolutionScales(self,node)
    !!{RST
    Set absolute ODE solver scale for the outflowed mass in the :term:`CGM`.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentCGM, nodeComponentBasic
    use :: Numerical_Constants_Astronomical, only : gigaYear        , massSolar
    implicit none
    class           (nodeOperatorTrackOutflowedMass), intent(inout) :: self
    type            (treeNode                      ), intent(inout) :: node
    double precision                                , parameter     :: scaleMassRelative=1.0d-3, scaleMetallicityRelative=1.0d-3
    class           (nodeComponentCGM            )  , pointer       :: CGM
    class           (nodeComponentBasic          )  , pointer       :: basic
    double precision                                                :: massVirial
   
    CGM => node%CGM()
    select type (CGM)
    type is (nodeComponentCGM)
       ! Hot halo does not exist - nothing to do here.
    class default
       basic      => node %basic()
       massVirial =  basic%mass ()
       call CGM%floatRank0MetaPropertyScale(self%massOutflowedID      ,massVirial*scaleMassRelative                         )
       call CGM%floatRank0MetaPropertyScale(self%massMetalsOutflowedID,massVirial*scaleMassRelative*scaleMetallicityRelative)
    end select
    return
  end subroutine trackOutflowedMassDifferentialEvolutionScales

  subroutine trackOutflowedMassCGMMassRemoval(self,CGM,massRate)
    !!{RST
    Respond to mass removal from the hot halo component.
    !!}
    use :: Error             , only : Error_Report
    use :: Galacticus_Nodes  , only : nodeComponentCGM
    use :: ISO_Varying_String, only : char
    use :: Function_Classes  , only : functionClass
    implicit none
    class           (*               ), intent(inout) :: self
    class           (nodeComponentCGM), intent(inout) :: CGM
    double precision                  , intent(in   ) :: massRate

    select type (self)
    class is (nodeOperatorTrackOutflowedMass)
       call CGM%floatRank0MetaPropertyRate(self%massOutflowedID      ,-CGM%floatRank0MetaPropertyGet(self%massOutflowedID      )*massRate/CGM%mass())
       call CGM%floatRank0MetaPropertyRate(self%massMetalsOutflowedID,-CGM%floatRank0MetaPropertyGet(self%massMetalsOutflowedID)*massRate/CGM%mass())
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorTrackOutflowedMass] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorTrackOutflowedMass] class'//{introspection:location})
    end select
    return
  end subroutine trackOutflowedMassCGMMassRemoval

  subroutine trackOutflowedMassCGMMassReincorporation(self,CGM,rateMassReturn,rateAbundancesReturn)
    !!{RST
    Respond to mass removal from the hot halo component.
    !!}
    use :: Error               , only : Error_Report
    use :: Galacticus_Nodes    , only : nodeComponentCGM
    use :: Abundances_Structure, only : abundances
    use :: ISO_Varying_String  , only : char
    use :: Function_Classes    , only : functionClass
    implicit none
    class           (*                )    , intent(inout) :: self
    class           (nodeComponentCGM )    , intent(inout) :: CGM
    double precision                       , intent(in   ) :: rateMassReturn
    type            (abundances           ), intent(in   ) :: rateAbundancesReturn

    select type (self)
    class is (nodeOperatorTrackOutflowedMass)
       call CGM%floatRank0MetaPropertyRate(self%massOutflowedID      ,rateMassReturn                    )
       call CGM%floatRank0MetaPropertyRate(self%massMetalsOutflowedID,rateAbundancesReturn%metallicity())
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorTrackOutflowedMass] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorTrackOutflowedMass] class'//{introspection:location})
    end select
    return
  end subroutine trackOutflowedMassCGMMassReincorporation
