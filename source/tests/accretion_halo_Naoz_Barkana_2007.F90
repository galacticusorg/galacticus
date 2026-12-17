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
Contains a program which tests the corrective flow of the ``naozBarkana2007`` halo accretion class.
!!}

program Tests_Accretion_Halo_Naoz_Barkana_2007
  !!{RST
  Tests the corrective flow of mass between the accreted and unaccreted reservoirs in the
  :galacticus-class:`accretionHaloNaozBarkana2007` class. The accreted fraction which drives this flow is that of the
  circumgalactic gas (hot plus outflowed), so when the flow is into the halo it must not depend on how the circumgalactic gas is
  split between hot and outflowed gas. When the flow is out of the halo it is drawn from the hot gas in proportion to its share of
  the circumgalactic gas, so vanishes when there is no hot gas. In all cases the flow only moves mass between the accreted and
  unaccreted reservoirs, so the sum of the accreted and failed accretion rates is unchanged by it.
  !!}
  use :: Accretion_Halos           , only : accretionHaloClass          , accretionModeTotal
  use :: Cosmology_Functions       , only : cosmologyFunctionsClass
  use :: Display                   , only : displayVerbositySet         , verbosityLevelStandard
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize, nodeComponentBasic               , nodeComponentCGM                   , treeNode                   , &
       &                                    nodeClassHierarchyFinalize
  use :: Input_Paths               , only : inputPath                   , pathTypeExec
  use :: Input_Parameters          , only : inputParameters
  use :: ISO_Varying_String        , only : assignment(=)               , operator(//)                     , varying_string
  use :: Node_Components           , only : Node_Components_Initialize  , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Unit_Tests                , only : Assert                      , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  class           (accretionHaloClass     ), pointer   :: accretionHalo_
  class           (cosmologyFunctionsClass), pointer   :: cosmologyFunctions_
  ! Halo mass [M☉] and accretion rate [M☉/Gyr], and the mass [M☉] of circumgalactic gas. The halo mass is not far above the
  ! filtering mass, so that the filtered fraction is well below unity, and the flow out of the halo is substantial.
  double precision                         , parameter :: massHalo           =1.0d10, rateAccretionHalo =3.0d09, massCGM               =1.0d09
  double precision                                     :: rateOutHot                , rateOutSplit             , rateOutOutflowed             , &
       &                                                  rateInHot                 , rateInSplit              , rateInOutflowed              , &
       &                                                  rateFailedOutHot          , rateFailedOutSplit       , rateFailedOutOutflowed       , &
       &                                                  rateFailedInHot           , rateFailedInSplit        , rateFailedInOutflowed
  type            (inputParameters        )            :: parameters
  type            (varying_string         )            :: parameterFile

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/accretionHaloNaozBarkana2007.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  !![
  <objectBuilder class="accretionHalo"      name="accretionHalo_"      source="parameters"/>
  <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
  !!]
  ! Compute rates with no unaccreted gas (so that the accreted fraction is unity, and the flow is out of the halo), and with
  ! unaccreted gas one hundred times the circumgalactic gas (so that the accreted fraction is about 0.01, and the flow is into the
  ! halo). In each case the circumgalactic gas is all hot, split equally between hot and outflowed, or all outflowed.
  call rates(massCGM       ,0.0d0         ,0.0d0        ,rateOutHot      ,rateFailedOutHot      )
  call rates(massCGM/2.0d0 ,massCGM/2.0d0 ,0.0d0        ,rateOutSplit    ,rateFailedOutSplit    )
  call rates(0.0d0         ,massCGM       ,0.0d0        ,rateOutOutflowed,rateFailedOutOutflowed)
  call rates(massCGM       ,0.0d0         ,1.0d2*massCGM,rateInHot       ,rateFailedInHot       )
  call rates(massCGM/2.0d0 ,massCGM/2.0d0 ,1.0d2*massCGM,rateInSplit     ,rateFailedInSplit     )
  call rates(0.0d0         ,massCGM       ,1.0d2*massCGM,rateInOutflowed ,rateFailedInOutflowed )
  call Unit_Tests_Begin_Group("Naoz & Barkana (2007) accretion: corrective flow")
  ! With no hot gas the flow out of the halo vanishes, so this rate is that of fresh accretion alone.
  call Assert('flow out of the halo is active'                                    , rateOutHot < 0.99d0*rateOutOutflowed                                    ,.true.                                           )
  call Assert('flow out of the halo is drawn in proportion to the hot gas'        , rateOutOutflowed-rateOutSplit                                           ,0.5d0*(rateOutOutflowed-rateOutHot),relTol=1.0d-9)
  call Assert('flow into the halo is active'                                      , rateInHot  > 1.01d0*rateOutOutflowed                                    ,.true.                                           )
  call Assert('flow into the halo does not depend on the hot/outflowed split (1)' , rateInSplit                                                             ,rateInHot                          ,relTol=1.0d-9)
  call Assert('flow into the halo does not depend on the hot/outflowed split (2)' , rateInOutflowed                                                         ,rateInHot                          ,relTol=1.0d-9)
  call Assert('flow conserves mass'                                               ,[rateOutHot     +rateFailedOutHot     ,rateOutSplit+rateFailedOutSplit,   &
       &                                                                            rateInHot      +rateFailedInHot      ,rateInSplit +rateFailedInSplit ,   &
       &                                                                            rateInOutflowed+rateFailedInOutflowed                                 ], &
       &                                                                            spread(rateOutOutflowed+rateFailedOutOutflowed,1,5)                                                         ,relTol=1.0d-9)
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
  ! Clean up.
  !![
  <objectDestructor name="accretionHalo_"     />
  <objectDestructor name="cosmologyFunctions_"/>
  !!]
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  subroutine rates(massHot,massOutflowed,massUnaccreted,rateAccretion,rateAccretionFailed)
    !!{RST
    Compute the accretion and failed accretion rates for an isolated node at :math:`z=0` with the given hot, outflowed, and
    unaccreted gas masses. A new node is built for each call, so that no memoized results are reused.
    !!}
    implicit none
    double precision                      , intent(in   ) :: massHot       , massOutflowed      , &
         &                                                   massUnaccreted
    double precision                    , intent(  out) ::   rateAccretion , rateAccretionFailed
    type            (treeNode          ), pointer       ::   node
    class           (nodeComponentBasic), pointer       ::   basic
    class           (nodeComponentCGM  ), pointer       ::   CGM

    node  => treeNode      (                 )
    basic => node    %basic(autoCreate=.true.)
    CGM   => node    %CGM  (autoCreate=.true.)
    call basic%timeSet            (cosmologyFunctions_%cosmicTime(1.0d0))
    call basic%timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(1.0d0))
    call basic%massSet            (massHalo                             )
    call basic%accretionRateSet   (rateAccretionHalo                    )
    call CGM  %massSet            (massHot                              )
    call CGM  %outflowedMassSet   (massOutflowed                        )
    call CGM  %unaccretedMassSet  (massUnaccreted                       )
    rateAccretion      =accretionHalo_%accretionRate      (node,accretionModeTotal)
    rateAccretionFailed=accretionHalo_%failedAccretionRate(node,accretionModeTotal)
    call node%destroy()
    deallocate(node)
    return
  end subroutine rates

end program Tests_Accretion_Halo_Naoz_Barkana_2007
