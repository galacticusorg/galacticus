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

  !+    Contributions to this file made by: Yu Zhao, Claude

  !!{RST
  Implements a node operator class that triggers merging of satellites based on their orbital radius.
  !!}

  !![
  <nodeOperator name="nodeOperatorSatelliteMergingSoliton" docformat="rst">
   <description>
   A node operator class for fuzzy dark matter (FDM/wave dark matter) models that triggers satellite merging when the orbital radius falls below the sum of the soliton core radii of the host and satellite halos. ``recordMergedSubhaloProperties`` optionally records Keplerian orbital elements of merged subhalos; ``recordFirstLevelOnly`` restricts recording to first-level subhalos.
   </description>
  </nodeOperator>
  !!]
  type, extends(nodeOperatorSatelliteMergingRadius) :: nodeOperatorSatelliteMergingSoliton
     !!{RST
     A node operator that triggers satellite merging in FDM models when the orbital radius falls below the sum of the soliton core radii of the host and satellite.
     !!}
     private
     double precision :: fractionMassRetained
     integer          :: radiusCoreID        , massCoreID      , &
         &               randomOffsetID      , massCoreNormalID, &
         &               solitonStatusID
   contains
     final     ::                satelliteMergingSolitonDestructor
     procedure :: radiusMerge => satelliteMergingSolitonRadiusMerge
     procedure :: autoHook    => satelliteMergingSolitonAutoHook
  end type nodeOperatorSatelliteMergingSoliton

  interface nodeOperatorSatelliteMergingSoliton
     !!{RST
     Constructors for the :galacticus-class:`nodeOperatorSatelliteMergingSoliton` node operator class.
     !!}
     module procedure satelliteMergingSolitonConstructorParameters
     module procedure satelliteMergingSolitonConstructorInternal
  end interface nodeOperatorSatelliteMergingSoliton


contains

  function satelliteMergingSolitonConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodeOperatorSatelliteMergingSoliton` node operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type   (nodeOperatorSatelliteMergingSoliton)                :: self
    type   (inputParameters                    ), intent(inout) :: parameters
    logical                                                     :: recordMergedSubhaloProperties, recordFirstLevelOnly
    double precision                                            :: fractionMassRetained

    !![
    <inputParameter docformat="rst">
      <name>recordMergedSubhaloProperties</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, record the orbital properties of subhalo that merge.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>recordFirstLevelOnly</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, record only mergers with first-level subhalos relative to the host.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fractionMassRetained</name>
      <defaultValue>0.7d0</defaultValue>
      <minimum>0.5</minimum>
      <maximum>1.0</maximum>
      <description>
      Fraction of the summed core mass retained in a major merger. Core mergers with a ratio of the larger to the smaller core
      mass below ``fractionMassRetained/(1-fractionMassRetained)`` are treated as major mergers. In a minor merger the larger
      core remains unchanged. If fractionMassRetained is unity, all core mergers are treated as major mergers.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=nodeOperatorSatelliteMergingSoliton(recordMergedSubhaloProperties,recordFirstLevelOnly,fractionMassRetained)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function satelliteMergingSolitonConstructorParameters

  function satelliteMergingSolitonConstructorInternal(recordMergedSubhaloProperties,recordFirstLevelOnly,fractionMassRetained) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodeOperatorSatelliteMergingSoliton` node operator class.
    !!}
    implicit none
    type   (nodeOperatorSatelliteMergingSoliton)                :: self
    logical                                     , intent(in   ) :: recordMergedSubhaloProperties, recordFirstLevelOnly
    double precision                                            , intent(in   ) :: fractionMassRetained
    !![
    <constructorAssign variables="recordMergedSubhaloProperties, recordFirstLevelOnly, fractionMassRetained"/>
    !!]

    !![
    <addMetaProperty component="darkMatterProfile" name="solitonRandomOffset"   id="self%randomOffsetID"   isEvolvable="no"  isCreator="no"/>
    <addMetaProperty component="darkMatterProfile" name="solitonRadiusCore"     id="self%radiusCoreID"     isEvolvable="no"  isCreator="no"/>
    <addMetaProperty component="darkMatterProfile" name="solitonMassCore"       id="self%massCoreID"       isEvolvable="no"  isCreator="no"/>
    <addMetaProperty component="darkMatterProfile" name="solitonMassCoreNormal" id="self%massCoreNormalID" isEvolvable="yes" isCreator="no"/>
    <addMetaProperty component="darkMatterProfile" name="solitonStatus"         id="self%solitonStatusID"  type="integer"    isCreator="no"/>
    !!]

    call self%recordingInitialize()
    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position" require="gettable"/>
    !!]
    return
  end function satelliteMergingSolitonConstructorInternal

  subroutine satelliteMergingSolitonAutoHook(self)
    !!{RST
    Attach to various event hooks.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent, openMPThreadBindingAtLevel, dependencyDirectionAfter, dependencyRegEx
    implicit none
    class(nodeOperatorSatelliteMergingSoliton), intent   (inout) :: self
    type (dependencyRegEx                    ), dimension(    1) :: dependenciesSatelliteMerger

    dependenciesSatelliteMerger(1)=dependencyRegEx(dependencyDirectionAfter,'^remnantStructure:')
    call satelliteMergerEvent%attach(self,satelliteMerger,openMPThreadBindingAtLevel,label='satelliteMergingSoliton',dependencies=dependenciesSatelliteMerger)
    return
  end subroutine satelliteMergingSolitonAutoHook

  subroutine satelliteMergingSolitonDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodeOperatorSatelliteMergingSoliton` node operator class.
    !!}
    use :: Events_Hooks, only : satelliteMergerEvent
    implicit none
    type(nodeOperatorSatelliteMergingSoliton), intent(inout) :: self

    if (satelliteMergerEvent%isAttached(self,satelliteMerger)) call satelliteMergerEvent%detach(self,satelliteMerger)
    return
  end subroutine satelliteMergingSolitonDestructor

  double precision function satelliteMergingSolitonRadiusMerge(self,node) result(radiusMerge)
    !!{RST
    Compute the merging radius for a node.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentSatellite, nodeComponentDarkMatterProfile, treeNode
    use :: Galactic_Structure_Options, only : massTypeGalactic
    use :: Mass_Distributions        , only : massDistributionClass
    use :: Dark_Matter_Profiles_Soliton_Status, only : enumerationSolitonStatusType, solitonStatusNfwOnly
    implicit none
    class           (nodeOperatorSatelliteMergingSoliton), intent(inout) :: self
    class           (nodeComponentDarkMatterProfile     ), pointer       :: darkMatterProfile, darkMatterProfileHost
    type            (treeNode                           ), intent(inout) :: node
    type            (treeNode                           ), pointer       :: nodeHost
    type            (enumerationSolitonStatusType       )                :: solitonStatusHost, solitonStatusSatellite
    double precision                                                     :: radiusCoreHost   , radiusCoreSatellite

    ! Find the host node profile.
    nodeHost              => node    %mergesWith       ()
    darkMatterProfileHost => nodeHost%darkMatterProfile()
    ! Get the satellite profile.
    darkMatterProfile     => node    %darkMatterProfile()
    ! No soliton overlap criterion applies if either halo is NFW-only.
    solitonStatusHost     =enumerationSolitonStatusType(darkMatterProfileHost%integerRank0MetaPropertyGet(self%solitonStatusID))
    solitonStatusSatellite=enumerationSolitonStatusType(darkMatterProfile    %integerRank0MetaPropertyGet(self%solitonStatusID))
    radiusMerge=0.0d0
    if (solitonStatusHost      == solitonStatusNfwOnly) return
    if (solitonStatusSatellite == solitonStatusNfwOnly) return
    ! Compute the merging radius.
    radiusCoreHost     =+darkMatterProfileHost%floatRank0MetaPropertyGet(self%radiusCoreID)
    radiusCoreSatellite=+darkMatterProfile    %floatRank0MetaPropertyGet(self%radiusCoreID)
    radiusMerge        =+radiusCoreHost      &
         &              +radiusCoreSatellite
    return
  end function satelliteMergingSolitonRadiusMerge

  subroutine satelliteMerger(self,node)
    !!{RST
    Merge the solitonic cores of the satellite and host halos.
    !!}
    use :: Error                              , only : Error_Report
    use :: Function_Classes                   , only : functionClass
    use :: Galacticus_Nodes                   , only : nodeComponentSatellite      , nodeComponentDarkMatterProfile, treeNode
    use :: Dark_Matter_Profiles_Soliton_Status, only : enumerationSolitonStatusType, solitonStatusSolitonOnly      , solitonStatusNfwOnly
    use :: Mass_Distribution_Soliton_Schive2014, only : massTotalPerMassCore
    use :: ISO_Varying_String                 , only : char
    implicit none
    class           (*                             ), intent(inout)         :: self
    type            (treeNode                      ), intent(inout), target :: node
    type            (treeNode                      ), pointer               :: nodeHost
    class           (nodeComponentSatellite        ), pointer               :: satelliteHost
    class           (nodeComponentDarkMatterProfile), pointer               :: darkMatterProfile         , darkMatterProfileHost
    type            (enumerationSolitonStatusType  )                        :: solitonStatusSatellite    , solitonStatusHost
    double precision                                                        :: massCoreHost              , massCoreSatellite      , &
            &                                                                  massCoreNormalHost        , massCoreNormalSatellite, &
            &                                                                  massCoreRemnant           , massCoreNormalRemnant  , &
            &                                                                  massRatioThreshold
    logical                                                                 :: mergerMajor

    select type (self)
    class is (nodeOperatorSatelliteMergingSoliton)
       ! Find the host node profile.
       nodeHost              => node    %mergesWith       ()
       darkMatterProfileHost => nodeHost%darkMatterProfile()
       ! Get the satellite profile.
       darkMatterProfile     => node    %darkMatterProfile()
       ! Determine the soliton status of the progenitor halos.
       solitonStatusHost     =enumerationSolitonStatusType(darkMatterProfileHost%integerRank0MetaPropertyGet(self%solitonStatusID))
       solitonStatusSatellite=enumerationSolitonStatusType(darkMatterProfile    %integerRank0MetaPropertyGet(self%solitonStatusID))
       ! Get the core masses of the progenitor halos.
       massCoreNormalHost     = darkMatterProfileHost%floatRank0MetaPropertyGet(self%massCoreNormalID)
       massCoreNormalSatellite= darkMatterProfile    %floatRank0MetaPropertyGet(self%massCoreNormalID)
       massCoreHost           = darkMatterProfileHost%floatRank0MetaPropertyGet(self%massCoreID      )
       massCoreSatellite      = darkMatterProfile    %floatRank0MetaPropertyGet(self%massCoreID      )
       ! A host in which no soliton formed remains NFW-only. Update the unscattered core mass as before,
       ! but leave its core mass and random offset unchanged.
       if (solitonStatusHost == solitonStatusNfwOnly) then
          call darkMatterProfileHost%floatRank0MetaPropertySet(                                                   &
               &                                               self%massCoreNormalID,                            &
               &                                               +self%fractionMassRetained                        &
               &                                               *(massCoreNormalHost+massCoreNormalSatellite)      &
               &                                              )
          return
       end if
       ! A satellite in which no soliton formed contributes no core mass to the merger.
       if (solitonStatusSatellite == solitonStatusNfwOnly) return
       ! Require positive core masses and unscattered core masses for both progenitors.
       if (massCoreHost            <= 0.0d0) return
       if (massCoreSatellite       <= 0.0d0) return
       if (massCoreNormalHost      <= 0.0d0) return
       if (massCoreNormalSatellite <= 0.0d0) return
       ! Determine whether the core merger is major or minor.
       mergerMajor=.true.
       if (self%fractionMassRetained < 1.0d0) then
          massRatioThreshold=self%fractionMassRetained/(1.0d0-self%fractionMassRetained)
          mergerMajor=min(massCoreHost,massCoreSatellite) > max(massCoreHost,massCoreSatellite)/massRatioThreshold
       end if
       ! Major mergers retain a fraction of the summed core mass, while minor mergers leave the more massive core
       ! unchanged, following Du et al. (2017; PRD; 95; 043519; https://arxiv.org/abs/1609.09414).
       if (mergerMajor) then
          massCoreRemnant      =+self%fractionMassRetained*(massCoreHost      +massCoreSatellite      )
          massCoreNormalRemnant=+self%fractionMassRetained*(massCoreNormalHost+massCoreNormalSatellite)
       else if (massCoreHost >= massCoreSatellite) then
          massCoreRemnant      =+massCoreHost
          massCoreNormalRemnant=+massCoreNormalHost
       else
          massCoreRemnant      =+massCoreSatellite
          massCoreNormalRemnant=+massCoreNormalSatellite
       end if
       ! Update the bound mass of a soliton-only satellite remnant to the total mass of its soliton.
       if (solitonStatusHost == solitonStatusSolitonOnly) then
          if (nodeHost%isSatellite()) then
             satelliteHost => nodeHost%satellite()
             if (satelliteHost%boundMassIsSettable()) &
                  & call satelliteHost%boundMassSet(massTotalPerMassCore*massCoreRemnant)
          end if
       end if
       call darkMatterProfileHost%floatRank0MetaPropertySet(                               &
            &                                               self%massCoreNormalID,         &
            &                                               massCoreNormalRemnant          &
            &                                              )
       call darkMatterProfileHost%floatRank0MetaPropertySet(                               &
            &                                               self%massCoreID,               &
            &                                               massCoreRemnant                &
            &                                              )
       call darkMatterProfileHost%floatRank0MetaPropertySet(                               &
            &                                               self%randomOffsetID,           &
            &                                               +log10(                        &
            &                                                       +massCoreRemnant       &
            &                                                       /massCoreNormalRemnant &
            &                                                      )                       &
            &                                              )
    class is (functionClass)
       call Error_Report('object is not of [nodeOperatorSatelliteMergingSoliton] class, but of ['//char(self%objectType())//'] class'//{introspection:location})
    class default
       call Error_Report('object is not of [nodeOperatorSatelliteMergingSoliton] class'//{introspection:location})
    end select
    return
  end subroutine satelliteMerger


