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
Contains a program which tests the loss of gas from shrinking halos by the ``simple``, ``naozBarkana2007``, and ``coldMode`` halo
accretion classes.
!!}

program Tests_Accretion_Halo_Shrinking
  !!{RST
  Tests the loss of gas from a shrinking halo (with negative accretion allowed) by the :galacticus-class:`accretionHaloSimple`,
  :galacticus-class:`accretionHaloNaozBarkana2007`, and :galacticus-class:`accretionHaloColdMode` classes. Each reservoir of
  :term:`CGM` gas into which a class accretes must lose gas at the fractional rate at which the halo loses mass, carrying its own
  metals, elements, and chemicals, so that an empty reservoir loses nothing (and so can not lose gas while retaining metals brought
  in by other flows). The loss from the :term:`CGM` is limited to the total loss of baryons, and the remainder of that loss is drawn
  from the unaccreted reservoir, so the total rate of change of baryons is :math:`(\Omega_\mathrm{b}/\Omega_\mathrm{M})
  \dot{M}_\mathrm{halo}` in all cases. No gas is reaccreted from the unaccreted reservoir while the halo is shrinking.

  The unaccreted reservoir may then hold a deficit (a negative mass). While it does, a growing halo must accrete nothing into the
  :term:`CGM` (no mass, metals, or chemicals): all baryons repay the deficit.

  The unaccreted reservoir is given a negative mass in most cases, as can occur in halos which have been losing mass. For the
  :galacticus-class:`accretionHaloNaozBarkana2007` class this also makes the total mass of circumgalactic and unaccreted gas
  non-positive, so that its corrective flow between those reservoirs vanishes, and the rates tested are those of the loss alone.
  !!}
  use :: Abundances_Structure         , only : abundances                  , adjustElementsReset              , metallicityTypeLinearByMass        , zeroAbundances
  use :: Accretion_Halos              , only : accretionHaloClass          , accretionHaloNaozBarkana2007     , accretionModeTotal                 , accretionModeHot            , &
       &                                       accretionModeCold
  use :: Atomic_Data                  , only : Abundance_Pattern_Lookup
  use :: Chemical_Abundances_Structure, only : chemicalAbundances          , Chemicals_Property_Count
  use :: Cosmology_Functions          , only : cosmologyFunctionsClass
  use :: Cosmology_Parameters         , only : cosmologyParametersClass
  use :: Display                      , only : displayVerbositySet         , verbosityLevelStandard
  use :: Events_Hooks                 , only : eventsHooksInitialize
  use :: Functions_Global_Utilities   , only : Functions_Global_Set
  use :: Galacticus_Nodes             , only : nodeClassHierarchyInitialize, nodeComponentBasic               , nodeComponentHotHalo               , treeNode                    , &
       &                                       nodeClassHierarchyFinalize
  use :: Input_Paths                  , only : inputPath                   , pathTypeExec
  use :: Input_Parameters             , only : inputParameters
  use :: ISO_Varying_String           , only : assignment(=)               , operator(//)                     , varying_string
  use :: Node_Components              , only : Node_Components_Initialize  , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Unit_Tests                   , only : Assert                      , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  class           (accretionHaloClass      ), pointer   :: accretionHaloSimple_       , accretionHaloNaozBarkana2007_, &
       &                                                   accretionHaloColdMode_
  class           (cosmologyFunctionsClass ), pointer   :: cosmologyFunctions_
  class           (cosmologyParametersClass), pointer   :: cosmologyParameters_
  ! Halo mass [M☉] and (negative) accretion rate [M☉/Gyr], so that the halo loses mass at a fractional rate of 0.3 Gyr⁻¹. The
  ! metallicities of the hot-mode and cold-mode CGM differ, so that the metals lost from each can be distinguished.
  double precision                          , parameter :: massHalo            =1.0d10, rateAccretionHalo     =-3.0d9  , &
       &                                                   metallicityHot      =2.0d-2, metallicityCold       =+5.0d-3
  double precision                                      :: rateLossFractional         , rateLossBaryons
  type            (inputParameters         )            :: parameters
  type            (varying_string          )            :: parameterFile

  ! Initialize.
  parameterFile=inputPath(pathTypeExec)//'testSuite/parameters/accretionHaloShrinking.xml'
  parameters   =inputParameters(parameterFile)
  call displayVerbositySet              (verbosityLevelStandard)
  call eventsHooksInitialize            (                      )
  call Functions_Global_Set             (                      )
  call nodeClassHierarchyInitialize     (parameters            )
  call Node_Components_Initialize       (parameters            )
  call Node_Components_Thread_Initialize(parameters            )
  !![
  <objectBuilder class="accretionHalo"       name="accretionHaloSimple_"          source="parameters" parameterName="accretionHaloSimple"         />
  <objectBuilder class="accretionHalo"       name="accretionHaloNaozBarkana2007_" source="parameters" parameterName="accretionHaloNaozBarkana2007"/>
  <objectBuilder class="accretionHalo"       name="accretionHaloColdMode_"        source="parameters" parameterName="accretionHaloColdMode"       />
  <objectBuilder class="cosmologyFunctions"  name="cosmologyFunctions_"           source="parameters"                                             />
  <objectBuilder class="cosmologyParameters" name="cosmologyParameters_"          source="parameters"                                             />
  !!]
  rateLossFractional=+rateAccretionHalo                  &
       &             /massHalo
  rateLossBaryons   =+cosmologyParameters_%OmegaBaryon() &
       &             /cosmologyParameters_%OmegaMatter() &
       &             *rateAccretionHalo
  call testClass(accretionHaloSimple_         ,'simple'         ,includesColdMode=.false.,hasCorrectiveFlow=.false.)
  call testClass(accretionHaloNaozBarkana2007_,'naozBarkana2007',includesColdMode=.false.,hasCorrectiveFlow=.true. )
  call testClass(accretionHaloColdMode_       ,'coldMode'       ,includesColdMode=.true. ,hasCorrectiveFlow=.false.)
  call Unit_Tests_Finish()
  ! Clean up.
  !![
  <objectDestructor name="accretionHaloSimple_"         />
  <objectDestructor name="accretionHaloNaozBarkana2007_"/>
  <objectDestructor name="accretionHaloColdMode_"       />
  <objectDestructor name="cosmologyFunctions_"          />
  <objectDestructor name="cosmologyParameters_"         />
  !!]
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  call nodeClassHierarchyFinalize         ()

contains

  subroutine testClass(accretionHalo_,label,includesColdMode,hasCorrectiveFlow)
    !!{RST
    Run all tests for one accretion class.
    !!}
    implicit none
    class           (accretionHaloClass), intent(inout)                :: accretionHalo_
    character       (len=*             ), intent(in   )                :: label
    logical                             , intent(in   )                :: includesColdMode       , hasCorrectiveFlow
    double precision                    , dimension(2)                 :: metalsRate             , metalsExpected
    double precision                    , allocatable  , dimension(:)  :: chemicalsRate          , chemicalsExpected
    double precision                                                   :: rateHot                , rateCold         , &
         &                                                                rateFailed             , rateTotal        , &
         &                                                                massHot

    call Unit_Tests_Begin_Group("Shrinking halo: "//label)
    allocate(chemicalsRate    (Chemicals_Property_Count()))
    allocate(chemicalsExpected(Chemicals_Property_Count()))
    ! Empty CGM, with a negative unaccreted reservoir. Nothing is lost from the CGM, and the whole loss of baryons is drawn from the
    ! unaccreted reservoir.
    call rates(accretionHalo_,hasCorrectiveFlow,0.0d0,0.0d0,-2.0d8,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate)
    call Assert('empty CGM: no hot gas is lost'                               ,rateHot           ,0.0d0          ,absTol=1.0d-6*abs(rateLossBaryons))
    call Assert('empty CGM: no metals are lost'                               ,metalsRate        ,[0.0d0,0.0d0]  ,absTol=1.0d-6*abs(rateLossBaryons))
    call Assert('empty CGM: the loss is drawn from the unaccreted reservoir'  ,rateFailed        ,rateLossBaryons,relTol=1.0d-9                     )
    ! Some hot gas, with a negative unaccreted reservoir. Hot gas is lost at the fractional rate at which the halo loses mass,
    ! carrying its own metals, elements, and chemicals.
    massHot=1.0d8
    call rates(accretionHalo_,hasCorrectiveFlow,massHot,0.0d0,-2.0d8,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate,metalsExpected,chemicalsExpected)
    call Assert('hot gas: lost at the fractional rate of loss of the halo'    ,rateHot           ,massHot*rateLossFractional ,relTol=1.0d-9)
    call Assert('hot gas: metals and elements lost with the hot gas'          ,metalsRate        ,metalsExpected*rateLossFractional,relTol=1.0d-9)
    call Assert('hot gas: chemicals lost with the hot gas'                    ,chemicalsRate     ,chemicalsExpected*rateLossFractional,relTol=1.0d-9)
    call Assert('hot gas: total loss of baryons is unchanged'                 ,rateTotal+rateFailed,rateLossBaryons,relTol=1.0d-9)
    ! Hot gas exceeding the halo's share of baryons. The loss is limited to the total loss of baryons, and the unaccreted reservoir
    ! does not gain gas.
    massHot=5.0d0*cosmologyParameters_%OmegaBaryon()/cosmologyParameters_%OmegaMatter()*massHalo
    call rates(accretionHalo_,hasCorrectiveFlow,massHot,0.0d0,-2.0d10,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate)
    call Assert('excess hot gas: loss limited to the total loss of baryons'   ,rateHot           ,rateLossBaryons,relTol=1.0d-9                     )
    call Assert('excess hot gas: nothing is drawn from the unaccreted gas'    ,rateFailed        ,0.0d0          ,absTol=1.0d-6*abs(rateLossBaryons))
    ! A positive unaccreted reservoir. No gas is reaccreted from it while the halo is shrinking. (Not tested for classes with a
    ! corrective flow, which may move gas between the reservoirs.)
    if (.not.hasCorrectiveFlow) then
       massHot=1.0d8
       call rates(accretionHalo_,hasCorrectiveFlow,massHot,0.0d0,+1.0d9,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate)
       call Assert('unaccreted gas: none is reaccreted while shrinking'       ,rateHot           ,massHot*rateLossFractional,relTol=1.0d-9)
       call Assert('unaccreted gas: total loss of baryons is unchanged'       ,rateTotal+rateFailed,rateLossBaryons,relTol=1.0d-9)
    end if
    ! Hot-mode and cold-mode gas. For classes which accrete in the cold mode, each mode is lost in proportion to its own mass, not
    ! in proportion to the cold-mode fraction. Other classes lose no cold-mode gas.
    massHot=1.0d8
    call rates(accretionHalo_,hasCorrectiveFlow,massHot,3.0d8,-1.0d9,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate)
    call Assert('two modes: hot-mode gas lost in proportion to its mass'      ,rateHot           ,massHot*rateLossFractional,relTol=1.0d-9)
    if (includesColdMode) then
       call Assert('two modes: cold-mode gas lost in proportion to its mass'  ,rateCold          ,3.0d8*rateLossFractional  ,relTol=1.0d-9)
       call Assert('two modes: metals lost from each mode at its metallicity' ,metalsRate(1)     ,(massHot*metallicityHot+3.0d8*metallicityCold)*rateLossFractional,relTol=1.0d-9)
    else
       call Assert('two modes: no cold-mode gas is lost'                      ,rateCold          ,0.0d0                     ,absTol=1.0d-6*abs(rateLossBaryons))
    end if
    call Assert('two modes: total loss of baryons is unchanged'               ,rateTotal+rateFailed,rateLossBaryons,relTol=1.0d-9)
    ! A growing halo with a deficit in its unaccreted reservoir. Nothing is accreted into the CGM, and all baryons repay the
    ! deficit.
    massHot=1.0d8
    call rates(accretionHalo_,hasCorrectiveFlow,massHot,0.0d0,-2.0d8,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate,rateHalo=-rateAccretionHalo)
    call Assert('growing, deficit: nothing accreted into the CGM'             ,rateTotal         ,0.0d0           ,absTol=1.0d-6*abs(rateLossBaryons))
    call Assert('growing, deficit: no metals accreted into the CGM'           ,metalsRate        ,[0.0d0,0.0d0]   ,absTol=1.0d-6*abs(rateLossBaryons))
    call Assert('growing, deficit: no chemicals accreted into the CGM'        ,chemicalsRate     ,spread(0.0d0,1,size(chemicalsRate)),absTol=1.0d-6*abs(rateLossBaryons))
    call Assert('growing, deficit: all baryons repay the deficit'             ,rateFailed        ,-rateLossBaryons,relTol=1.0d-9)
    ! A growing halo with no deficit accretes into the CGM. (Not tested for classes with a corrective flow, which may move gas
    ! between the reservoirs.)
    if (.not.hasCorrectiveFlow) then
       call rates(accretionHalo_,hasCorrectiveFlow,massHot,0.0d0,0.0d0,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate,rateHalo=-rateAccretionHalo)
       call Assert('growing, no deficit: gas is accreted into the CGM'        ,rateTotal > 0.0d0 ,.true.                                            )
       call Assert('growing, no deficit: total accretion of baryons'          ,rateTotal+rateFailed,-rateLossBaryons,relTol=1.0d-9)
    end if
    call Unit_Tests_End_Group()
    return
  end subroutine testClass

  subroutine rates(accretionHalo_,hasCorrectiveFlow,massHot,massCold,massUnaccreted,rateHot,rateCold,rateFailed,rateTotal,metalsRate,chemicalsRate,metalsHot,chemicalsHot,rateHalo)
    !!{RST
    Compute rates for an isolated, shrinking node at :math:`z=0` with the given hot-mode, cold-mode, and unaccreted gas masses. The
    hot-mode and cold-mode gas have fixed metallicities (with elements in solar proportions), and the hot-mode gas has fixed
    chemical fractions. A new node is built for each call, so that no memoized results are reused. Metal and chemical rates are
    those of the total accretion. Optionally, the metals (total and elements) and chemicals in the hot gas are returned. The halo
    accretion rate is that of a shrinking halo unless ``rateHalo`` is given.
    !!}
    implicit none
    class           (accretionHaloClass  ), intent(inout)                          :: accretionHalo_
    logical                               , intent(in   )                          :: hasCorrectiveFlow
    double precision                      , intent(in   )                          :: massHot       , massCold    , &
         &                                                                            massUnaccreted
    double precision                      , intent(  out)                          :: rateHot       , rateCold    , &
         &                                                                            rateFailed    , rateTotal
    double precision                      , intent(  out), dimension(2)            :: metalsRate
    double precision                      , intent(  out), dimension(:)            :: chemicalsRate
    double precision                      , intent(  out), dimension(2) , optional :: metalsHot
    double precision                      , intent(  out), dimension(:) , optional :: chemicalsHot
    double precision                      , intent(in   )               , optional :: rateHalo
    type            (treeNode            ), pointer                                :: node
    class           (nodeComponentBasic  ), pointer                                :: basic
    class           (nodeComponentHotHalo), pointer                                :: hotHalo
    type            (abundances          )                                         :: abundancesHot , abundancesCold, &
         &                                                                            abundancesRate
    type            (chemicalAbundances  )                                         :: chemicals     , chemicalsRate_
    integer                                                                        :: i

    node    => treeNode        (                 )
    basic   => node    %basic  (autoCreate=.true.)
    hotHalo => node    %hotHalo(autoCreate=.true.)
    call basic  %timeSet            (cosmologyFunctions_%cosmicTime(1.0d0))
    call basic  %timeLastIsolatedSet(cosmologyFunctions_%cosmicTime(1.0d0))
    call basic  %massSet            (massHalo                             )
    if (present(rateHalo)) then
       call basic%accretionRateSet  (rateHalo                             )
    else
       call basic%accretionRateSet  (rateAccretionHalo                    )
    end if
    abundancesHot =zeroAbundances
    abundancesCold=zeroAbundances
    if (massHot  > 0.0d0) call abundancesHot %metallicitySet(metallicityHot ,metallicityTypeLinearByMass,adjustElementsReset,Abundance_Pattern_Lookup(abundanceName='solar'))
    if (massCold > 0.0d0) call abundancesCold%metallicitySet(metallicityCold,metallicityTypeLinearByMass,adjustElementsReset,Abundance_Pattern_Lookup(abundanceName='solar'))
    abundancesHot =abundancesHot *massHot
    abundancesCold=abundancesCold*massCold
    chemicals=chemicalAbundances()
    do i=1,Chemicals_Property_Count()
       call chemicals%abundanceSet(i,1.0d-1*dble(i)*massHot)
    end do
    call hotHalo%massSet            (massHot                              )
    call hotHalo%abundancesSet      (abundancesHot                        )
    call hotHalo%chemicalsSet       (chemicals                            )
    call hotHalo%massColdSet        (massCold                             )
    call hotHalo%abundancesColdSet  (abundancesCold                       )
    call hotHalo%unaccretedMassSet  (massUnaccreted                       )
    ! For a class with a corrective flow, confirm that it vanishes, so that the rates are those of the loss alone.
    if (hasCorrectiveFlow) then
       select type (accretionHalo_)
       class is (accretionHaloNaozBarkana2007)
          call Assert('corrective flow vanishes',accretionHalo_%rateMassCorrection(node),0.0d0,absTol=1.0d-6*abs(rateLossBaryons))
       end select
    end if
    rateHot       =accretionHalo_%accretionRate         (node,accretionModeHot  )
    rateCold      =accretionHalo_%accretionRate         (node,accretionModeCold )
    rateTotal     =accretionHalo_%accretionRate         (node,accretionModeTotal)
    rateFailed    =accretionHalo_%failedAccretionRate   (node,accretionModeTotal)
    abundancesRate=accretionHalo_%accretionRateMetals   (node,accretionModeTotal)
    chemicalsRate_=accretionHalo_%accretionRateChemicals(node,accretionModeHot  )
    call abundancesRate%serialize(metalsRate   )
    call chemicalsRate_%serialize(chemicalsRate)
    if (present(metalsHot   )) call abundancesHot%serialize(metalsHot   )
    if (present(chemicalsHot)) call chemicals    %serialize(chemicalsHot)
    call node%destroy()
    deallocate(node)
    return
  end subroutine rates

end program Tests_Accretion_Halo_Shrinking
