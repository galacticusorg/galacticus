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

  !+    Contributions to this file made by: Yu Zhao, Claude.

  !!{RST
  Implements a node operator class that applies conditional mass loss to orbiting satellite halos.
  !!}

  use :: Dark_Matter_Profiles_Soliton_Status , only : enumerationSolitonStatusType      , solitonStatusSolitonNFW, solitonStatusSolitonOnly
  use :: Mass_Distribution_Soliton_Schive2014, only : massTotalPerMassCore
  use :: Satellite_Tidal_Stripping           , only : satelliteTidalStrippingClass
  use :: Satellite_Tidal_Stripping_Radii     , only : satelliteTidalStrippingRadiusClass

  !![
  <nodeOperator name="nodeOperatorSatelliteTidalMassLossSoliton" docformat="rst">
   <description>
   A node operator class that applies conditional tidal mass loss to orbiting satellite halos at each ODE timestep for use with
   the :galacticus-class:`darkMatterProfileDMOSolitonNFWHeated` dark matter profile. Depending on the halo state, it evolves
   either the outer halo or the solitonic core using a :galacticus-class:`satelliteTidalStrippingClass`. If no solitonic solution
   exists, the halo is treated as an NFW halo and tidal stripping is applied using the NFW model throughout its evolution. The
   satellite bound mass and, where applicable, the solitonic core mass are evolved as ODE variables.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorClass) :: nodeOperatorSatelliteTidalMassLossSoliton
     !!{RST
     A node operator class that applies tidal mass loss to orbiting satellite halos.
     !!}
     private
     integer                                              :: solitonStatusID                         , massCoreNormalID                      , &
          &                                                  radiusSolitonID                         , massCoreTransitionID                  , &
          &                                                  randomOffsetID
     double precision                                     :: fractionMassCoreDestruction
     class  (satelliteTidalStrippingClass      ), pointer :: satelliteTidalStrippingOuter_  => null(), satelliteTidalStrippingCore_ => null()
     class  (satelliteTidalStrippingRadiusClass), pointer :: satelliteTidalStrippingRadius_ => null()
   contains
     final     ::                          satelliteTidalMassLossSolitonDestructor
     procedure :: differentialEvolution => satelliteTidalMassLossSolitonDifferentialEvolution
  end type nodeOperatorSatelliteTidalMassLossSoliton

  interface nodeOperatorSatelliteTidalMassLossSoliton
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorSatelliteTidalMassLossSoliton` node operator class.
     !!}
     module procedure satelliteTidalMassLossSolitonConstructorParameters
     module procedure satelliteTidalMassLossSolitonConstructorInternal
  end interface nodeOperatorSatelliteTidalMassLossSoliton

  ! Submodule-scope pointer to self, used in callback functions.
  class(nodeOperatorSatelliteTidalMassLossSoliton), pointer :: self_ => null()
  !$omp threadprivate(self_)

  ! Allow a 1% tolerance in the bound mass criterion for the transition to the soliton-only state.
  double precision, parameter :: toleranceMassSoliton=1.01d0

contains

  function satelliteTidalMassLossSolitonConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorSatelliteTidalMassLossSoliton` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodeOperatorSatelliteTidalMassLossSoliton)                :: self
    type   (inputParameters                         ), intent(inout) :: parameters
    class  (satelliteTidalStrippingClass            ), pointer       :: satelliteTidalStrippingOuter_ , satelliteTidalStrippingCore_
    class  (satelliteTidalStrippingRadiusClass      ), pointer       :: satelliteTidalStrippingRadius_
    double precision                                                 :: fractionMassCoreDestruction

    ! The outer-halo stripping model is built from the unqualified `satelliteTidalStripping` parameter, so that it is inherited
    ! from the enclosing scope and therefore always matches the tidal stripping model used elsewhere in the model. Only the core
    ! stripping model, which is specific to the solitonic core, is named explicitly.
    !
    ! The tidal radius model is used only to detect the transition to the soliton-only state. Either the limited or the
    ! unlimited model may be given: since the limited model returns max(radiusTidal,radiusSoliton), the test
    ! `radius <= radiusSoliton` made below is satisfied under exactly the same conditions for both. The unlimited model is the
    ! more natural choice, as the transition is a statement about where tides would strip to in the absence of the limit.
    !![
    <objectBuilder class="satelliteTidalStripping"       name="satelliteTidalStrippingOuter_"                                              source="parameters"/>
    <objectBuilder class="satelliteTidalStripping"       name="satelliteTidalStrippingCore_"   parameterName="satelliteTidalStrippingCore" source="parameters"/>
    <objectBuilder class="satelliteTidalStrippingRadius" name="satelliteTidalStrippingRadius_"                                             source="parameters"/>
    <inputParameter docformat="rst">
      <name>fractionMassCoreDestruction</name>
      <defaultValue>0.1d0</defaultValue>
      <source>parameters</source>
      <description>
      The fraction of the solitonic core mass, measured at the point at which the halo entered the soliton-only state, below which
      the satellite is destroyed. The core mass decays exponentially under the :cite:t:`du_tidal_2018` model, and so approaches
      zero without ever reaching it, so a threshold of this kind is required if a satellite is ever to be destroyed.
      </description>
    </inputParameter>
    !!]
    self=nodeOperatorSatelliteTidalMassLossSoliton(satelliteTidalStrippingOuter_,satelliteTidalStrippingCore_,satelliteTidalStrippingRadius_,fractionMassCoreDestruction)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="satelliteTidalStrippingOuter_" />
    <objectDestructor name="satelliteTidalStrippingCore_"  />
    <objectDestructor name="satelliteTidalStrippingRadius_"/>
    !!]
    return
  end function satelliteTidalMassLossSolitonConstructorParameters

  function satelliteTidalMassLossSolitonConstructorInternal(satelliteTidalStrippingOuter_,satelliteTidalStrippingCore_,satelliteTidalStrippingRadius_,fractionMassCoreDestruction) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorSatelliteTidalMassLossSoliton` node operator class.
    !!}
    implicit none
    type            (nodeOperatorSatelliteTidalMassLossSoliton)                        :: self
    class           (satelliteTidalStrippingClass            ), intent(in   ), target :: satelliteTidalStrippingOuter_ , satelliteTidalStrippingCore_
    class           (satelliteTidalStrippingRadiusClass      ), intent(in   ), target :: satelliteTidalStrippingRadius_
    double precision                                          , intent(in   )         :: fractionMassCoreDestruction
    !![
    <constructorAssign variables="*satelliteTidalStrippingOuter_, *satelliteTidalStrippingCore_, *satelliteTidalStrippingRadius_, fractionMassCoreDestruction"/>
    <addMetaProperty component="darkMatterProfile" name="solitonMassCoreTransition" id="self%massCoreTransitionID" isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonRandomOffset"       id="self%randomOffsetID"       isEvolvable="no"  isCreator="no" />
    <addMetaProperty component="darkMatterProfile" name="solitonRadiusSoliton"      id="self%radiusSolitonID"      isEvolvable="no"  isCreator="no" />
    <addMetaProperty component="darkMatterProfile" name="solitonMassCoreNormal"     id="self%massCoreNormalID"     isEvolvable="yes" isCreator="no" />
    <addMetaProperty component="darkMatterProfile" name="solitonStatus"             id="self%solitonStatusID"      type="integer"    isCreator="no" />
    !!]

    return
  end function satelliteTidalMassLossSolitonConstructorInternal

  subroutine satelliteTidalMassLossSolitonDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorSatelliteTidalMassLossSoliton` node operator class.
    !!}
    implicit none
    type(nodeOperatorSatelliteTidalMassLossSoliton), intent(inout) :: self

    !![
    <objectDestructor name="self%satelliteTidalStrippingOuter_" />
    <objectDestructor name="self%satelliteTidalStrippingCore_"  />
    <objectDestructor name="self%satelliteTidalStrippingRadius_"/>
    !!]
    return
  end subroutine satelliteTidalMassLossSolitonDestructor

  subroutine satelliteTidalMassLossSolitonDifferentialEvolution(self,node,interrupt,functionInterrupt,propertyType)
    !!{RST
    Perform mass loss from a satellite due to tidal stripping.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDarkMatterProfile, nodeComponentSatellite
    implicit none
    class    (nodeOperatorSatelliteTidalMassLossSoliton), intent(inout), target  :: self
    type     (treeNode                                ), intent(inout), target  :: node
    logical                                            , intent(inout)          :: interrupt
    procedure(interruptTask                           ), intent(inout), pointer :: functionInterrupt
    integer                                            , intent(in   )          :: propertyType
    class    (nodeComponentSatellite                  )               , pointer :: satellite
    class    (nodeComponentDarkMatterProfile          ), pointer                :: darkMatterProfile
    double precision                                                            :: massLossRateOuter, massLossRateCore  , &
              &                                                                    massCore         , radiusTidal       , &
              &                                                                    radiusSoliton    , massCoreTransition, &
              &                                                                    randomOffset     , massBound         , &
              &                                                                    massCoreNormal   , massSoliton
    type     (enumerationSolitonStatusType            )                         :: solitonStatus
    !$GLC attributes unused :: propertyType

    if (.not.node%isSatellite()) return
    ! Get required quantities from the satellite node.
    satellite         => node%satellite        ()
    darkMatterProfile => node%darkMatterProfile()
    solitonStatus     =  enumerationSolitonStatusType(darkMatterProfile%integerRank0MetaPropertyGet(self%solitonStatusID))
    ! Apply tidal mass loss according to the halo state:
    !  - solitonNFW : strip only the outer NFW component, until the bound mass or tidal radius reaches the soliton.
    !  - solitonOnly: evolve both the bound mass and the solitonic core mass, and destroy the satellite below the core mass threshold.
    !  - otherwise  : no solitonic solution exists, so treat the halo as a pure NFW halo and evolve the NFW mass loss.
    if (solitonStatus == solitonStatusSolitonNFW) then
        ! Test whether tides have stripped the halo down to the solitonic core. Note that this test gives the same result
        ! whether the tidal radius model used here is limited or unlimited, since `max(radiusTidal,radiusSoliton)` is less than
        ! or equal to `radiusSoliton` under precisely the same conditions as `radiusTidal` itself.
        radiusSoliton=darkMatterProfile%floatRank0MetaPropertyGet            (self%radiusSolitonID)
        radiusTidal  =self             %satelliteTidalStrippingRadius_%radius(node                )
        massCoreNormal=+darkMatterProfile%floatRank0MetaPropertyGet(self%massCoreNormalID)
        randomOffset  =+darkMatterProfile%floatRank0MetaPropertyGet(self%randomOffsetID)
        massCore      =+massCoreNormal &
             &         *10.0d0**randomOffset
        massSoliton   =+massTotalPerMassCore*massCore
        if     (                                                            &
             &   satellite%boundMass() <= toleranceMassSoliton*massSoliton  &
             &  .or.                                                        &
             &   (radiusSoliton > 0.0d0 .and. radiusTidal <= radiusSoliton) &
             & ) then
            ! The transition criterion is met - trigger an interrupt to transition to the soliton-only state.
            interrupt         =  .true.
            functionInterrupt => solitonPhaseTransition
            self_             => self
            return
        else
            ! The halo is in the soliton+NFW phase. Strip only the outer NFW component.
            massLossRateOuter=+self%satelliteTidalStrippingOuter_%massLossRate(node)
            call satellite%boundMassRate(massLossRateOuter)
        end if
    else if (solitonStatus == solitonStatusSolitonOnly) then
        ! The halo is soliton-only. Evolve the bound mass and core mass together.
        massLossRateCore =+self%satelliteTidalStrippingCore_%massLossRate(node)
        call satellite%boundMassRate(massLossRateCore)
        ! Convert the rate of loss of bound mass into a rate of change of the *unscattered* core mass, which is the evolved
        ! property. In this state the bound mass is taken to be proportional to the mass of the soliton, so the bound mass and
        ! the core mass decay at the same fractional rate. The unscattered core mass also decays at that fractional rate, since
        ! the dark matter profile applies the log-normal scatter of the core-halo mass relation as a fixed factor, via massCore =
        ! massCoreNormal * 10^randomOffset.
        massBound     =+satellite%boundMass()
        massCoreNormal=+darkMatterProfile%floatRank0MetaPropertyGet(self%massCoreNormalID)
        if (massBound > 0.0d0) then
           call darkMatterProfile%floatRank0MetaPropertyRate(                       &
                &                                            self%massCoreNormalID, &
                &                                            +massLossRateCore      &
                &                                            *massCoreNormal        &
                &                                            /massBound             &
                &                                           )
        end if
        randomOffset  =+darkMatterProfile%floatRank0MetaPropertyGet(self%randomOffsetID)
        ! Test whether the solitonic core has been stripped down to the destruction threshold. Under the Du et al. (2018) model
        ! the core mass decays exponentially, approaching zero without ever reaching it, so destruction must be triggered at some
        ! finite fraction of the core mass at the point at which stripping of the core began.
        ! The core mass is computed here from the evolved (unscattered) core mass, in the same way as the dark matter profile
        ! computes it, rather than read from the `solitonMassCore` meta-property. That meta-property is set only when the dark
        ! matter profile constructs this node's mass distribution, which need not have happened yet in this evaluation, and so it
        ! may correspond to an earlier state of the node.
        massCore          =+massCoreNormal          &
             &             *10.0d0**randomOffset
        massCoreTransition=darkMatterProfile%floatRank0MetaPropertyGet(self%massCoreTransitionID)
        if     (                                                                          &
             &   massCoreTransition > 0.0d0                                               &
             &  .and.                                                                     &
             &   massCore           < self%fractionMassCoreDestruction*massCoreTransition &
             & ) then
            ! Destruction criterion met - trigger an interrupt.
            interrupt         =  .true.
            functionInterrupt => solitonDestruction
            self_             => self
            return
        end if
    else
        ! No solitonic solution exists. Treat the halo as a pure NFW halo.
        massLossRateOuter=+self%satelliteTidalStrippingOuter_%massLossRate(node)
        call satellite%boundMassRate(massLossRateOuter)
    end if
    return
  end subroutine satelliteTidalMassLossSolitonDifferentialEvolution

  subroutine solitonPhaseTransition(node,timeEnd)
    !!{RST
    Transition a soliton+NFW halo whose NFW envelope has been tidally stripped away to the soliton-only state, recording the
    solitonic core mass at that point so that a destruction threshold can later be measured relative to it.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDarkMatterProfile, nodeComponentSatellite
    implicit none
    type            (treeNode                      ), intent(inout), target   :: node
    double precision                                , intent(in   ), optional :: timeEnd
    class           (nodeComponentSatellite        ), pointer                 :: satellite
    class           (nodeComponentDarkMatterProfile), pointer                 :: darkMatterProfile
    double precision                                                          :: radiusTidal      , radiusSoliton, &
         &                                                                       massCore         , massSoliton  , &
         &                                                                       randomOffset
    !$GLC attributes unused :: timeEnd

    satellite         => node             %satellite                            (                     )
    darkMatterProfile => node             %darkMatterProfile                    (                     )
    radiusSoliton     =  darkMatterProfile%floatRank0MetaPropertyGet            (self_%radiusSolitonID)
    radiusTidal       =  self_            %satelliteTidalStrippingRadius_%radius(      node           )
    ! Compute the current core mass from the evolved unscattered core mass and random offset.
    randomOffset  =+darkMatterProfile%floatRank0MetaPropertyGet(self_%randomOffsetID  )
    massCore      =+darkMatterProfile%floatRank0MetaPropertyGet(self_%massCoreNormalID) &
         &         *10.0d0**randomOffset
    massSoliton   =+massTotalPerMassCore*massCore
    ! Transition to the soliton-only state once the tidal radius has reached the soliton radius or the bound mass
    ! has fallen to within the specified tolerance of the total soliton mass.
    if     (                                                            &
         &   satellite%boundMass() <= toleranceMassSoliton*massSoliton  &
         &  .or.                                                        &
         &   (radiusSoliton > 0.0d0 .and. radiusTidal <= radiusSoliton) &
         & ) then
       ! Remove any remaining NFW envelope mass.
       call satellite%boundMassSet(min(satellite%boundMass(),massSoliton))
       ! Reduce the core mass if the remaining bound mass is smaller than the total soliton mass,
       ! preserving the random offset in the core-halo mass relation.
       if (satellite%boundMass() < massSoliton) then
          massCore=+satellite%boundMass()/massTotalPerMassCore
          call darkMatterProfile%floatRank0MetaPropertySet(self_%massCoreNormalID,massCore/10.0d0**randomOffset)
       end if
       call darkMatterProfile%integerRank0MetaPropertySet(self_%solitonStatusID     ,solitonStatusSolitonOnly%ID)
       call darkMatterProfile%floatRank0MetaPropertySet  (self_%massCoreTransitionID,massCore                   )
    end if
    return
  end subroutine solitonPhaseTransition

  subroutine solitonDestruction(node,timeEnd)
    !!{RST
    Destroy a satellite whose solitonic core has been stripped below the destruction threshold.
    !!}
    use :: Display         , only : displayGreen          , displayReset
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : nodeComponentSatellite
    use :: String_Handling , only : stringXMLFormat
    implicit none
    type            (treeNode              ), intent(inout), target   :: node
    double precision                        , intent(in   ), optional :: timeEnd
    class           (nodeComponentSatellite), pointer                 :: satellite
    !$GLC attributes unused :: timeEnd

    satellite => node%satellite()
    ! Destruction is signaled through the destruction time of the satellite, so the satellite component must support it. (Components
    ! which do not support it return a destruction time of zero, which would be mistaken for a previous trigger below.)
    if (.not.satellite%destructionTimeIsSettable())                                                                                                                                  &
         & call Error_Report(                                                                                                                                                        &
         &                   'destruction of satellites by stripping of their solitonic cores requires a satellite component with a settable destruction time'          //char(10)// &
         &                   displayGreen()//'  HELP:'//displayReset()//' use a satellite component which supports this, for example:'                        //char(10)//char(10)// &
         &                   stringXMLFormat('<componentSatellite value="orbiting"/>')                                                                                            // &
         &                   {introspection:location}                                                                                                                                &
         &                  )
    ! Destruction is carried out by the satelliteDestruction timestepper. If destruction was already triggered, but the satellite
    ! still exists, that timestepper must be missing. The destruction criterion would then be met again each time this satellite is
    ! evolved, and evolution would never progress, so report an error instead.
    if (satellite%destructionTime() >= 0.0d0)                                                                                                                   &
         & call Error_Report(                                                                                                                                   &
         &                   'satellite was previously triggered for destruction - but still exists'                                               //char(10)// &
         &                   displayGreen()//'  HELP:'//displayReset()//' destruction requires the following timestepper to be included:'//char(10)//char(10)// &
         &                   stringXMLFormat('<mergerTreeEvolveTimestep value="satelliteDestruction"/>')                                                     // &
         &                   {introspection:location}                                                                                                           &
         &                  )
    call satellite%destructionTimeSet(0.0d0)
    return
  end subroutine solitonDestruction
