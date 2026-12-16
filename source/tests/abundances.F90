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

!+    Contributions to this file made by: Andrew Robertson, ChatGPT, Andrew Benson, Claude.

!!{RST
Contains a program to test abundances objects functions.
!!}

program Test_Abundances
  !!{RST
  Test abundances objects.
  !!}
  use :: Abundances_Structure      , only : abundances                         , max                                    , &
       &                                    alphaToIronReference               , Abundances_Initialize                  , &
       &                                    Abundances_Index_From_Name
  use :: Display                   , only : displayVerbositySet                , verbosityLevelStandard
  use :: Error                     , only : Error_Handler_Register
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: ISO_Varying_String        , only : assignment(=)                      , varying_string
  use :: Input_Parameters          , only : inputParameters
  use :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize       , treeNode                               , &
       &                                    nodeComponentDisk                  , nodeComponentSpheroid                  , &
       &                                    nodeComponentBasic
  use :: Node_Components           , only : Node_Components_Initialize         , Node_Components_Uninitialize           , &
       &                                    Node_Components_Thread_Initialize  , Node_Components_Thread_Uninitialize
  use :: Node_Property_Extractors  , only : nodePropertyExtractorMetallicityISM, nodePropertyExtractorMetallicityStellar
  use :: Unit_Tests                , only : Assert                             , Unit_Tests_Begin_Group                 , &
       &                                    Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  type            (varying_string                         )                          :: parameterFile
  type            (abundances                             )                          :: abundances1    , abundances2            , &
       &                                                                                abundances3
  double precision                                         , dimension(5)            :: abundancesArray
  type            (inputParameters                        )                          :: parameters     , parametersOxygenOnly
  type            (alphaToIronReference                   )                          :: reference      , referenceOtherUntracked, &
       &                                                                                referenceUntracked
  type            (nodePropertyExtractorMetallicityISM    )                          :: extractor
  type            (nodePropertyExtractorMetallicityStellar)                          :: extractorStellar
  double precision                                                                   :: massScale
  integer                                                                            :: i
  character       (len=4                                  ), dimension(3), parameter :: massScaleLabels=['1e-6','1e+0','1e+6']

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  call Error_Handler_Register()
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Abundances objects functions")

  ! Read in controlling parameters.
  parameterFile='testSuite/parameters/abundances/testAbundances.xml'
  parameters=inputParameters(parameterFile)
  call eventsHooksInitialize           (          )
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call nodeClassHierarchyInitialize    (parameters)
  call Node_Components_Initialize      (parameters)
  call Node_Components_Thread_Initialize(parameters)

  ! Initialize abundances.
  call abundances1%deserialize([1.0d0,2.0d0,3.0d0,4.0d0,5.0d0])
  call abundances2%deserialize([5.0d0,4.0d0,3.0d0,2.0d0,1.0d0])
  abundances3=max(abundances1,abundances2)
  call abundances3%serialize(abundancesArray)
  call Assert('max() function',abundancesArray,[5.0d0,4.0d0,3.0d0,4.0d0,5.0d0])

  ! Check the element-to-hydrogen mass ratio using known hydrogen fractions: X(0.0188)=0.7070 and X(0.0094)=0.7292.
  ! Scaling all masses must not change this ratio. In particular, metal masses must not be passed as metallicities.
  !![
  <referenceConstruct object="extractor">
   <constructor>nodePropertyExtractorMetallicityISM(Abundances_Index_From_Name('O'))</constructor>
  </referenceConstruct>
  <referenceConstruct object="extractorStellar">
   <constructor>nodePropertyExtractorMetallicityStellar(Abundances_Index_From_Name('O'))</constructor>
  </referenceConstruct>
  !!]
  call Unit_Tests_Begin_Group("ISM metallicity mass normalization")
  do i=1,3
     massScale=10.0d0**(-6+7*(i-1))
     call checkMetallicity('disk only'    ,.false.,2.0d0*massScale,0.0d0          ,0.006d0/0.7070d0)
     call checkMetallicity('spheroid only',.false.,0.0d0          ,3.0d0*massScale,0.003d0/0.7292d0)
     call checkMetallicity('mixed gas'    ,.false.,2.0d0*massScale,3.0d0*massScale,0.021d0/(2.0d0*0.7070d0+3.0d0*0.7292d0))
  end do
  call checkMetallicity('empty components',.false.,0.0d0,0.0d0,0.0d0)
  call Unit_Tests_End_Group()
  ! Repeat the same checks for the stellar metallicity extractor, which must normalize stellar abundances in the same way.
  call Unit_Tests_Begin_Group("Stellar metallicity mass normalization")
  do i=1,3
     massScale=10.0d0**(-6+7*(i-1))
     call checkMetallicity('disk only'    ,.true.,2.0d0*massScale,0.0d0          ,0.006d0/0.7070d0)
     call checkMetallicity('spheroid only',.true.,0.0d0          ,3.0d0*massScale,0.003d0/0.7292d0)
     call checkMetallicity('mixed stars'  ,.true.,2.0d0*massScale,3.0d0*massScale,0.021d0/(2.0d0*0.7070d0+3.0d0*0.7292d0))
  end do
  call checkMetallicity('empty components',.true.,0.0d0,0.0d0,0.0d0)
  call Unit_Tests_End_Group()

  ! Check the alpha-to-iron ratio. Tracked elements are C, N, O and Fe, so the serialized order is (Z, C, N, O, Fe). Of the
  ! alpha elements in the reference pattern, only O is tracked.
  call Unit_Tests_Begin_Group("Alpha-to-iron ratio")
  reference              =alphaToIronReference(['O ','Ne','Mg'],[5.0d-3,1.0d-3,0.7d-3],1.2d-3)
  referenceOtherUntracked=alphaToIronReference(['O ','Ne','Mg'],[5.0d-3,3.0d-3,2.0d-3],1.2d-3)
  referenceUntracked     =alphaToIronReference(['Ne','Mg'     ],[       1.0d-3,0.7d-3],1.2d-3)
  do i=1,3
     massScale=10.0d0**(-6+6*(i-1))
     call abundances1%deserialize(massScale*[1.0d-2,1.0d-3,1.0d-3,5.0d-3,1.2d-3])
     call Assert('reference pattern gives zero (mass scale '//massScaleLabels(i)//')',abundances1%ratioAlphaToIron(reference),0.0d0,absTol=1.0d-12)
  end do
  call abundances1%deserialize([1.0d-2,1.0d-3,1.0d-3,1.0d-2,1.2d-3])
  call Assert('doubled O/Fe'                                    ,abundances1%ratioAlphaToIron(reference                             ),log10(2.0d0),relTol=1.0d-12)
  call Assert('untracked reference elements do not bias'        ,abundances1%ratioAlphaToIron(referenceOtherUntracked               ),log10(2.0d0),relTol=1.0d-12)
  call Assert('no tracked alpha elements gives zero'            ,abundances1%ratioAlphaToIron(referenceUntracked     ,fallback=0.3d0),0.0d0       ,absTol=1.0d-12)
  call abundances1%deserialize([1.0d-2,1.0d-3,1.0d-3,5.0d+1,1.2d-3])
  call Assert('ratio is limited (default limit)'                ,abundances1%ratioAlphaToIron(reference                             ),+1.0d0      ,absTol=1.0d-12)
  call Assert('ratio within a wider limit'                      ,abundances1%ratioAlphaToIron(reference              ,limit=5.0d0   ),+4.0d0      ,relTol=1.0d-12)
  call abundances1%deserialize([1.0d-2,1.0d-3,1.0d-3,5.0d-3,0.0d+0])
  call Assert('no iron gives upper limit'                       ,abundances1%ratioAlphaToIron(reference                             ),+1.0d0      ,absTol=1.0d-12)
  call Assert('no iron gives upper limit (limit=2.5)'           ,abundances1%ratioAlphaToIron(reference              ,limit=2.5d0   ),+2.5d0      ,absTol=1.0d-12)
  call abundances1%deserialize([1.0d-2,1.0d-3,1.0d-3,0.0d+0,1.2d-3])
  call Assert('no alpha elements gives lower limit'             ,abundances1%ratioAlphaToIron(reference                             ),-1.0d0      ,absTol=1.0d-12)
  call abundances1%deserialize([1.0d-2,1.0d-3,1.0d-3,-1.0d-12,1.2d-3])
  call Assert('negative alpha mass treated as zero'             ,abundances1%ratioAlphaToIron(reference                             ),-1.0d0      ,absTol=1.0d-12)
  call abundances1%deserialize([0.0d+0,0.0d+0,0.0d+0,0.0d+0,0.0d+0])
  call Assert('no alpha elements or iron gives fallback'        ,abundances1%ratioAlphaToIron(reference                             ),0.0d0       ,absTol=1.0d-12)
  call Assert('no alpha elements or iron gives fallback (0.3)'  ,abundances1%ratioAlphaToIron(reference              ,fallback=0.3d0),0.3d0       ,absTol=1.0d-12)
  call abundances1%deserialize([0.0d+0,0.0d+0,0.0d+0,-1.0d-12,-1.0d-12])
  call Assert('negative alpha and iron masses give fallback'    ,abundances1%ratioAlphaToIron(reference              ,fallback=0.3d0),0.3d0       ,absTol=1.0d-12)
  abundances2=abundances()
  call Assert('zero abundances object gives fallback'           ,abundances2%ratioAlphaToIron(reference              ,fallback=0.3d0),0.3d0       ,absTol=1.0d-12)
  call Unit_Tests_End_Group()

  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()

  ! Check that the alpha-to-iron ratio is zero when iron is not tracked.
  call Unit_Tests_Begin_Group("Alpha-to-iron ratio without iron")
  parameterFile='testSuite/parameters/abundances/testAbundancesOxygenOnly.xml'
  parametersOxygenOnly=inputParameters(parameterFile)
  call Abundances_Initialize(parametersOxygenOnly)
  call abundances1%deserialize([1.0d-2,1.0d-2])
  call Assert('iron not tracked gives zero'                     ,abundances1%ratioAlphaToIron(reference               ,fallback=0.3d0),0.0d0      ,absTol=1.0d-12)
  call Unit_Tests_End_Group()

  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish()

contains

  subroutine checkMetallicity(label,stellar,massDisk,massSpheroid,expected)
    !!{RST
    Check the ISM (or, if ``stellar`` is true, the stellar) metallicity extractor on a fresh node with specified gas (or
    stellar) masses and fixed disk and spheroid abundance fractions.
    !!}
    character(len=*), intent(in) :: label
    logical         , intent(in) :: stellar
    double precision, intent(in) :: massDisk, massSpheroid, expected
    type(treeNode), pointer :: node
    class(nodeComponentBasic), pointer :: basic
    class(nodeComponentDisk), pointer :: disk
    class(nodeComponentSpheroid), pointer :: spheroid
    type(abundances) :: diskAbundances, spheroidAbundances, storedAbundances
    double precision, dimension(5) :: diskMasses, spheroidMasses, storedMasses

    node     => treeNode()
    basic    => node%basic   (autoCreate=.true.)
    disk     => node%disk    (autoCreate=.true.)
    spheroid => node%spheroid(autoCreate=.true.)
    diskMasses=0.0d0
    spheroidMasses=0.0d0
    diskMasses    (1)=0.0188d0*massDisk
    spheroidMasses(1)=0.0094d0*massSpheroid
    diskMasses    (Abundances_Index_From_Name('O'))=0.006d0*massDisk
    spheroidMasses(Abundances_Index_From_Name('O'))=0.003d0*massSpheroid
    call diskAbundances    %deserialize(diskMasses    )
    call spheroidAbundances%deserialize(spheroidMasses)
    if (stellar) then
       call disk    %massStellarSet      (massDisk          )
       call spheroid%massStellarSet      (massSpheroid      )
       call disk    %abundancesStellarSet(diskAbundances    )
       call spheroid%abundancesStellarSet(spheroidAbundances)
       call Assert(label,extractorStellar%extract(node),expected,relTol=1.0d-12)
       call Assert(label//' repeated extraction',extractorStellar%extract(node),expected,relTol=1.0d-12)
    else
       call disk    %massGasSet          (massDisk          )
       call spheroid%massGasSet          (massSpheroid      )
       call disk    %abundancesGasSet    (diskAbundances    )
       call spheroid%abundancesGasSet    (spheroidAbundances)
       call Assert(label,extractor       %extract(node),expected,relTol=1.0d-12)
       call Assert(label//' repeated extraction',extractor       %extract(node),expected,relTol=1.0d-12)
    end if
    ! Normalization must affect only the extractor's local copies, never the node's stored masses.
    if (stellar) then
       storedAbundances=disk%abundancesStellar()
    else
       storedAbundances=disk%abundancesGas    ()
    end if
    call storedAbundances%serialize(storedMasses)
    call Assert(label//' disk unchanged',storedMasses,diskMasses)
    if (stellar) then
       storedAbundances=spheroid%abundancesStellar()
    else
       storedAbundances=spheroid%abundancesGas    ()
    end if
    call storedAbundances%serialize(storedMasses)
    call Assert(label//' spheroid unchanged',storedMasses,spheroidMasses)
    call node%destroy()
  end subroutine checkMetallicity

end program Test_Abundances
