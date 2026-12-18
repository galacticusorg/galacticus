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
Contains a program to test stellar populations.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

program Test_Stellar_Populations
  !!{RST
  Tests of stellar populations.
  !!}
  use :: Abundances_Structure                      , only : abundances                             , Abundances_Atomic_Index, Abundances_Names    , Abundances_Property_Count
  use :: Display                                   , only : displayVerbositySet                    , verbosityLevelWorking
  use :: Events_Hooks                              , only : eventsHooksInitialize
  use :: Input_Paths                               , only : inputPath                              , pathTypeDataStatic
  use :: ISO_Varying_String                        , only : char                                   , varying_string         , assignment(=)       , operator(//)
  use :: Input_Parameters                          , only : inputParameters
  use :: Galacticus_Nodes                          , only : nodeClassHierarchyInitialize
  use :: Node_Components                           , only : Node_Components_Initialize
  use :: Numerical_Constants_Astronomical          , only : metallicitySolar
  use :: Numerical_Integration2                    , only : integratorCompositeGaussKronrod1D
  use :: Stellar_Astrophysics                      , only : stellarAstrophysics                    , stellarAstrophysicsFile
  use :: Stellar_Astrophysics_Tracks               , only : stellarTracksFile
  use :: Stellar_Astrophysics_Winds                , only : stellarWindsLeitherer1992
  use :: Stellar_Feedback                          , only : stellarFeedbackStandard
  use :: Stellar_Population_Spectra                , only : stellarPopulationSpectraFSPS
  use :: Stellar_Populations                       , only : stellarPopulationStandard
  use :: Stellar_Populations_Initial_Mass_Functions, only : initialMassFunctionChabrier2001
  use :: Supernovae_Population_III                 , only : supernovaePopulationIIIHegerWoosley2002
  use :: Supernovae_Type_Ia                        , only : supernovaeTypeIaNagashima2005          , supernovaeTypeIaPowerLawDTD
  !$ use :: OMP_Lib                                , only : OMP_Get_Max_Threads                    , OMP_Set_Num_Threads
  use :: Unit_Tests                                , only : Assert                                 , Unit_Tests_Begin_Group , Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  double precision                                         , parameter :: ageMinimum               =0.0d0, ageMaximum=10.0d0
  type            (inputParameters                        ), target    :: parameters
  type            (abundances                             )            :: abundances_
  type            (initialMassFunctionChabrier2001        )            :: initialMassFunction_
  type            (stellarAstrophysicsFile                )            :: stellarAstrophysics_
  type            (stellarPopulationStandard              )            :: stellarPopulation_             , stellarPopulationInstantaneous_
  type            (stellarFeedbackStandard                )            :: stellarFeedback_
  type            (stellarTracksFile                      )            :: stellarTracks_
  type            (stellarWindsLeitherer1992              )            :: stellarWinds_
  type            (supernovaeTypeIaNagashima2005          )            :: supernovaeTypeIa_
  type            (supernovaeTypeIaPowerLawDTD            )            :: supernovaeTypeIaPowerLawDTD_
  type            (supernovaePopulationIIIHegerWoosley2002)            :: supernovaePopulationIII_
  type            (stellarPopulationSpectraFSPS           )            :: stellarPopulationSpectra_
  double precision                                                     :: recycledMass                   , yieldMetals
  type            (varying_string                         )            :: fileNameCompilation            , fileNameTracks
  ! A point at which the tabulated recycled fraction and yield are evaluated without interpolation. Both coordinates are nodes
  ! of the age and metallicity grids on which the tables are built (50 points logarithmically spaced over 10⁻³ to 10² Gyr, and
  ! zero followed by 9 points logarithmically spaced over 10⁻⁴ to 6 × 10⁻²), so the linear interpolation in each axis returns
  ! the tabulated value exactly.
  double precision                                         , parameter :: ageNode                        =1.2067926406393298d+01
  double precision                                         , parameter :: metallicityNode                =2.6970086794142582d-02
  type            (abundances                             )            :: abundancesNode
  type            (integratorCompositeGaussKronrod1D       )            :: integrator_
  double precision                                                     :: recycledFractionTabulated      , recycledFractionIntegrated, &
       &                                                                  yieldTabulated                 , yieldIntegrated
  ! Per-element yields. `atomIndexElement` is the atomic index of the element currently being integrated, and is read by
  ! `integrandYieldElement` below; it mirrors the module-scope `indexElement_` that the class' own integrand uses.
  integer                                                              :: atomIndexElement               , iElement                  , &
       &                                                                  iAgeTest
  double precision                                         , parameter :: agesTest(7)                    =[1.0d-2,3.0d-2,1.0d-1,3.0d-1,1.0d0,3.0d0,1.0d1]
  double precision                                                     :: recycledFractionInstantaneous  , yieldInstantaneous
  double precision                                                     :: yieldElementTabulated          , yieldElementIntegrated    , &
       &                                                                  yieldElementSum
  type            (varying_string                         )            :: nameElement                    , parameterFile
  ! Mass returned by Type Ia supernovae. The primaries of the binaries in the Nagashima et al. (2005) model have initial masses
  ! between half the minimum binary mass (3 M☉) and 6 M☉.
  double precision                                         , parameter :: massPrimaryMinimum             =1.5d0, massPrimaryMaximum=6.0d0
  integer                                                  , parameter :: countMassPrimary               =100
  integer                                                              :: iMassPrimary
  double precision                                                     :: numberTypeIa                   , massEjectedTypeIa         , &
       &                                                                  massPerEventTypeIa             , massPrimary               , &
       &                                                                  massWhiteDwarf                 , massWhiteDwarfMinimum     , &
       &                                                                  massWhiteDwarfMaximum

  call displayVerbositySet(verbosityLevelWorking)
  ! The parameter file declares only `elementsToTrack`; `Abundances_Initialize` reads it during
  ! `Node_Components_Initialize` below. Everything else is left at its default, as it was before the file existed.
  parameterFile='testSuite/parameters/stellarPopulationElementYields.xml'
  parameters=inputParameters(parameterFile)
  ! Establish only the global functions needed - establishing all of them would link in almost all of Galacticus.
  !![
  <functionsGlobal type="establish" modules="State"/>
  !!]
  call eventsHooksInitialize       (          )
  call nodeClassHierarchyInitialize(parameters)
  call Node_Components_Initialize  (parameters)
  call abundances_%metallicitySet  (metallicitySolar)
  fileNameCompilation      =inputPath(pathTypeDataStatic)//'stellarAstrophysics/stellarPropertiesCompilationStandard.xml'
  fileNameTracks           =inputPath(pathTypeDataStatic)//'stellarAstrophysics/Stellar_Tracks_Padova.hdf5'
  initialMassFunction_     =initialMassFunctionChabrier2001        (                                                                 &
       &                                                            massLower                            =+0.10d0                  , &
       &                                                            massTransition                       =+1.00d0                  , &
       &                                                            massUpper                            =+1.25d2                  , &
       &                                                            exponent                             =-2.30d0                  , &
       &                                                            massCharacteristic                   =+0.08d0                  , &
       &                                                            sigma                                =+0.69d0                    &
       &                                                           )
  stellarAstrophysics_     =stellarAstrophysicsFile                (                                                                 &
       &                                                            fileName                             =char(fileNameCompilation), &
       &                                                            initialMassForSupernovaeTypeII       =8.0d0                      &
       &                                                           )
  stellarTracks_           =stellarTracksFile                      (                                                                 &
       &                                                            fileName                             =char(fileNameTracks     )  &
       &                                                           )
  stellarWinds_            =stellarWindsLeitherer1992              (                                                                 &
       &                                                            stellarTracks_                       =stellarTracks_             &
       &                                                           )
  supernovaeTypeIa_        =supernovaeTypeIaNagashima2005          (                                                                 &
       &                                                            stellarAstrophysics_                 =stellarAstrophysics_     , &
       &                                                            fileName                             =char(inputPath(pathTypeDataStatic))//'stellarAstrophysics/Supernovae_Type_Ia_Yields.xml'  &
       &                                                           )
  supernovaePopulationIII_ =supernovaePopulationIIIHegerWoosley2002(                                                                 &
       &                                                            stellarAstrophysics_                 =stellarAstrophysics_       &
       &                                                           )
  stellarFeedback_         =stellarFeedbackStandard                (                                                                 &
       &                                                            supernovaEnergy                      =1.0d51                   , &
       &                                                            supernovaeTypeIa_                    =supernovaeTypeIa_        , &
       &                                                            supernovaePopulationIII_             =supernovaePopulationIII_ , &
       &                                                            stellarWinds_                        =stellarWinds_            , &
       &                                                            stellarAstrophysics_                 =stellarAstrophysics_       &
       &                                                           )
  stellarPopulationSpectra_=stellarPopulationSpectraFSPS           (                                                                 &
       &                                                            forceZeroMetallicity                 =.false.                  , &
       &                                                            initialMassFunction_                 =initialMassFunction_       &
       &                                                           )
  stellarPopulation_       =stellarPopulationStandard              (                                                                 &
       &                                                            instantaneousRecyclingApproximation  =.false.                  , &
       &                                                            instantaneousYieldApproximation      =.false.                  , &
       &                                                            instantaneousEnergyInputApproximation=.false.                  , &
       &                                                            massLongLived                        =1.0d0                    , &
       &                                                            ageEffective                         =1.0d1                    , &
       &                                                            initialMassFunction_                 =initialMassFunction_     , &
       &                                                            stellarAstrophysics_                 =stellarAstrophysics_     , &
       &                                                            stellarFeedback_                     =stellarFeedback_         , &
       &                                                            supernovaeTypeIa_                    =supernovaeTypeIa_        , &
       &                                                            stellarPopulationSpectra_            =stellarPopulationSpectra_  &
       &                                                           )
  call Unit_Tests_Begin_Group("Stellar population functions")
  ! Compute the recycled mass, yield etc. by getting the mean production rate in our time interval and multiplying by the size of
  ! the interval. This is compared to a previously computed value for the Chabrier (2001) IMF. (The metal yield was updated from
  ! 0.037 when `stellarAstrophysicsFile` changed from bivariate interpolation in the (mass, metallicity) plane to interpolation
  ! along initial mass at each tabulated metallicity, which neither extrapolates across gaps in the tabulated stars nor
  ! interpolates yields across the minimum mass for a Type II supernova.)
  recycledMass=stellarPopulation_%recycledFractionInstantaneous()
  call Assert('recycled fraction',recycledMass,4.60d-1,relTol=1.0d-2)
  yieldMetals =stellarPopulation_%yieldInstantaneous           ()
  call Assert('metal yield'      ,yieldMetals ,3.63d-2,relTol=1.0d-2)
  call Unit_Tests_End_Group  ()
  ! Recycled fraction and metal yield, integrated independently over the initial mass function and compared against the values
  ! the stellar population class returns.
  !
  ! The two assertions above compare against values recorded from a previous run of this code, so they test that the result has
  ! not changed, not that it is right. The assertions below instead assemble the same quantities from their definitions,
  !
  !   f_recycled = ∫ φ(M) M_ejected(M,Z) dM   over stars whose lifetime is less than the age,
  !   y_metals   = ∫ φ(M) M_yield  (M,Z) dM   over the same, plus the Type Ia contribution over *all* masses,
  !
  ! taking the ejected masses, yields and lifetimes from Galacticus itself. What is checked is therefore the assembly - the
  ! restriction to evolved stars, the weighting by the initial mass function, and the fact that the Type Ia term is deliberately
  ! *not* restricted to evolved stars - rather than the tabulated stellar data, which both sides share.
  !
  ! The comparison is made at a node of the age and metallicity grids, where the class performs no interpolation. This matters:
  ! the tables are coarse in metallicity, and at Solar metallicity - which falls 45% of the way through its interval - linear
  ! interpolation of the recycled fraction differs from a higher-order estimate by 2.2%, and of the yield by more. Comparing
  ! there would measure the metallicity grid rather than the physics. At a node the only difference expected is the quadrature
  ! itself, for which the tables are built to a relative tolerance of 10⁻⁴ (recycled fraction) and 10⁻⁵ (yields); the
  ! assertions below allow 10⁻³.
  call Unit_Tests_Begin_Group("Recycled fraction and yield, assembled independently")
  call abundancesNode%metallicitySet(metallicityNode)
  recycledFractionTabulated =stellarPopulation_%rateRecycling(abundancesNode,ageMinimum=0.0d0,ageMaximum=ageNode)*ageNode
  yieldTabulated            =stellarPopulation_%rateYield    (abundancesNode,ageMinimum=0.0d0,ageMaximum=ageNode)*ageNode
  call integrator_%initialize  (24    ,61    )
  call integrator_%toleranceSet(1.0d-3,1.0d-4)
  call integrator_%integrandSet(integrandRecycledFraction)
  recycledFractionIntegrated=integrator_%evaluate(initialMassFunction_%massMinimum(),initialMassFunction_%massMaximum())
  call integrator_%toleranceSet(1.0d-4,1.0d-5)
  call integrator_%integrandSet(integrandYield           )
  yieldIntegrated           =integrator_%evaluate(initialMassFunction_%massMinimum(),initialMassFunction_%massMaximum())
  call Assert('recycled fraction at a grid node',recycledFractionIntegrated,recycledFractionTabulated,relTol=1.0d-3)
  call Assert('metal yield at a grid node'      ,yieldIntegrated           ,yieldTabulated           ,relTol=1.0d-3)
  call Unit_Tests_End_Group  ()
  ! Per-element yields. `stellarPopulationStandard` builds one table per tracked element, none of which the assertions above
  ! touch - they exercise only the total metal yield, which is entry 1 of the abundances structure and the default when
  ! `elementIndex` is omitted. The elements are entries 2 and above, and reach the stellar data through a different path: for
  ! the total, `massYield` interpolates the metal yield table and the Type Ia class returns its total yield, while for an
  ! element both are indexed by *atomic* index, `massYield` interpolating a per-element table which is defined over a
  ! narrower range of initial mass and metallicity than the metal one.
  !
  ! Each element is assembled the same way as the total above, from the same definition, and compared at the same grid node
  ! and to the same tolerance. The assembly being checked is the part that differs: that the element requested is the element
  ! integrated, and that the Type Ia term is again included at every mass rather than only for evolved stars. As above, the
  ! tabulated stellar data is shared by both sides and is not what is under test.
  call Unit_Tests_Begin_Group("Per-element yields, assembled independently")
  yieldElementSum=0.0d0
  do iElement=2,Abundances_Property_Count()
     nameElement          =Abundances_Names      (iElement)
     atomIndexElement     =Abundances_Atomic_Index(iElement)
     yieldElementTabulated=stellarPopulation_%rateYield(abundancesNode,ageMinimum=0.0d0,ageMaximum=ageNode,elementIndex=iElement)*ageNode
     call integrator_%toleranceSet(1.0d-4,1.0d-5)
     call integrator_%integrandSet(integrandYieldElement)
     yieldElementIntegrated=integrator_%evaluate(initialMassFunction_%massMinimum(),initialMassFunction_%massMaximum())
     call Assert(char(nameElement)//' yield at a grid node',yieldElementIntegrated,yieldElementTabulated,relTol=1.0d-3)
     yieldElementSum=yieldElementSum+yieldElementTabulated
  end do
  ! The elements tracked are a subset of the metals, so their yields must sum to less than the total metal yield. This would
  ! not hold if an element index were mapped to the total by mistake - the failure mode that the comparisons above, each of
  ! which would then be consistently wrong on both sides, could not detect.
  call Assert('tracked element yields sum to less than the total metal yield',yieldElementSum < yieldTabulated,.true.)
  call Unit_Tests_End_Group  ()
  ! Mass returned by Type Ia supernovae. Their metals enter the yield, so the mass that carries them must also be returned to the
  ! interstellar medium - it is included in the recycled fraction assembled above. In the Nagashima et al. (2005) model the white
  ! dwarf formed by the primary accretes material lost by the secondary, which is already counted as ejected by the secondary, so
  ! the mass returned per event, beyond that, is the mass of the white dwarf. Its mean must therefore lie within the range of
  ! white dwarf masses left by the primaries, and below the total mass ejected per event (1.37 M☉ for the yields used here, which
  ! include the accreted material). For a delay time distribution model, which has no model of the progenitor binaries, the mass
  ! returned per event is the total mass of metals ejected.
  !
  ! The number of, and mass returned by, Type Ia supernovae are each evaluated by an integral over binary mass ratio accurate to
  ! a relative 10⁻³, so the integrals over the initial mass function here can be no more accurate than that. Requesting a
  ! tighter tolerance makes the integrator subdivide indefinitely. A relative tolerance of 10⁻² is ample for the assertions
  ! below, which test bounds that the mean mass per event lies well within.
  call Unit_Tests_Begin_Group("Mass returned by Type Ia supernovae")
  call integrator_%toleranceSet(1.0d-12,1.0d-2)
  call integrator_%integrandSet(integrandNumberTypeIa     )
  numberTypeIa         =integrator_%evaluate(initialMassFunction_%massMinimum(),initialMassFunction_%massMaximum())
  call integrator_%integrandSet(integrandMassEjectedTypeIa)
  massEjectedTypeIa    =integrator_%evaluate(initialMassFunction_%massMinimum(),initialMassFunction_%massMaximum())
  massPerEventTypeIa   =massEjectedTypeIa/numberTypeIa
  massWhiteDwarfMinimum=+huge(0.0d0)
  massWhiteDwarfMaximum=-huge(0.0d0)
  do iMassPrimary=0,countMassPrimary
     massPrimary          =+massPrimaryMinimum                                    &
          &                +(massPrimaryMaximum-massPrimaryMinimum)               &
          &                *dble(iMassPrimary)                                    &
          &                /dble(countMassPrimary)
     massWhiteDwarf       =+massPrimary                                           &
          &                -stellarAstrophysics_%massEjected(massPrimary,metallicityNode)
     massWhiteDwarfMinimum=min(massWhiteDwarfMinimum,massWhiteDwarf)
     massWhiteDwarfMaximum=max(massWhiteDwarfMaximum,massWhiteDwarf)
  end do
  call Assert('Type Ia supernovae occur'                                              ,numberTypeIa       >  0.0d0                ,.true.)
  call Assert('mean mass returned per event is at least the least massive white dwarf',massPerEventTypeIa >= massWhiteDwarfMinimum,.true.)
  call Assert('mean mass returned per event is at most the most massive white dwarf'  ,massPerEventTypeIa <= massWhiteDwarfMaximum,.true.)
  call Assert('mean mass returned per event is less than the total ejected'           ,massPerEventTypeIa <  supernovaeTypeIa_%yield(initialMassFunction_,2.0d0,ageNode,metallicityNode)/supernovaeTypeIa_%number(initialMassFunction_,2.0d0,ageNode,metallicityNode),.true.)
  supernovaeTypeIaPowerLawDTD_=supernovaeTypeIaPowerLawDTD(40.0d-3,-1.07d0,0.21d-3,char(inputPath(pathTypeDataStatic))//'stellarAstrophysics/Supernovae_Type_Ia_Yields.xml')
  call Assert(                                                                                              &
       &      'power-law delay time distribution: mass returned is the total metal yield'                 , &
       &      supernovaeTypeIaPowerLawDTD_%massEjected(initialMassFunction_,2.0d0,ageNode,metallicityNode), &
       &      supernovaeTypeIaPowerLawDTD_%yield      (initialMassFunction_,2.0d0,ageNode,metallicityNode), &
       &      relTol=1.0d-12                                                                                &
       &     )
  call Unit_Tests_End_Group()
  ! Tables built in the instantaneous recycling and yield approximations. In these approximations every star more massive than
  ! massLongLived is treated as evolved at all ages, and Solar metallicity is assumed, so the cumulative recycled fraction and
  ! yield must be the same at every tabulated age and metallicity. The tables are built in an OpenMP parallel region: this
  ! checks that every thread, not just the one that started the tabulation, applies the approximation. It discriminates only when
  ! more than one OpenMP thread is available, so at least two threads are requested here.
  stellarPopulationInstantaneous_=stellarPopulationStandard        (                                                                 &
       &                                                            instantaneousRecyclingApproximation  =.true.                   , &
       &                                                            instantaneousYieldApproximation      =.true.                   , &
       &                                                            instantaneousEnergyInputApproximation=.false.                  , &
       &                                                            massLongLived                        =1.0d0                    , &
       &                                                            ageEffective                         =1.0d1                    , &
       &                                                            initialMassFunction_                 =initialMassFunction_     , &
       &                                                            stellarAstrophysics_                 =stellarAstrophysics_     , &
       &                                                            stellarFeedback_                     =stellarFeedback_         , &
       &                                                            supernovaeTypeIa_                    =supernovaeTypeIa_        , &
       &                                                            stellarPopulationSpectra_            =stellarPopulationSpectra_  &
       &                                                           )
  !$ call OMP_Set_Num_Threads(max(2,OMP_Get_Max_Threads()))
  call Unit_Tests_Begin_Group("Instantaneous approximation tables are independent of age and metallicity")
  recycledFractionInstantaneous=stellarPopulationInstantaneous_%recycledFractionInstantaneous()
  yieldInstantaneous           =stellarPopulationInstantaneous_%yieldInstantaneous           ()
  do iAgeTest=1,size(agesTest)
     call Assert(                                                                                                                                 &
          &      'recycled fraction at age '//trim(adjustl(ageLabel(agesTest(iAgeTest))))//' Gyr, metallicity of grid node'                     , &
          &      stellarPopulationInstantaneous_%rateRecycling(abundancesNode,ageMinimum=0.0d0,ageMaximum=agesTest(iAgeTest))*agesTest(iAgeTest), &
          &      recycledFractionInstantaneous                                                                                                  , &
          &      relTol=1.0d-6                                                                                                                    &
          &     )
     call Assert(                                                                                                                                 &
          &      'metal yield at age '      //trim(adjustl(ageLabel(agesTest(iAgeTest))))//' Gyr, metallicity of grid node'                     , &
          &      stellarPopulationInstantaneous_%rateYield    (abundancesNode,ageMinimum=0.0d0,ageMaximum=agesTest(iAgeTest))*agesTest(iAgeTest), &
          &      yieldInstantaneous                                                                                                             , &
          &      relTol=1.0d-6                                                                                                                    &
          &     )
  end do
  call Unit_Tests_End_Group  ()
  call Unit_Tests_Finish     ()

contains

  double precision function integrandRecycledFraction(massInitial)
    !!{RST
    Integrand giving the mass returned to the interstellar medium per unit mass formed, by stars which have evolved off of the
    main sequence by the age under consideration, and by Type Ia supernovae. As for the yield, the Type Ia contribution is
    included at every mass, as it is returned per unit interval of secondary mass.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial

    if (stellarAstrophysics_%lifetime(massInitial,metallicityNode) < ageNode) then
       integrandRecycledFraction=+initialMassFunction_%phi        (massInitial                ) &
            &                    *stellarAstrophysics_%massEjected(massInitial,metallicityNode)
    else
       integrandRecycledFraction=+0.0d0
    end if
    integrandRecycledFraction   =+integrandRecycledFraction                                                                  &
         &                       +initialMassFunction_%phi        (                     massInitial                        ) &
         &                       *supernovaeTypeIa_   %massEjected(initialMassFunction_,massInitial,ageNode,metallicityNode)
    return
  end function integrandRecycledFraction

  double precision function integrandNumberTypeIa(massInitial)
    !!{RST
    Integrand giving the number of Type Ia supernovae per unit mass formed.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial

    integrandNumberTypeIa=+initialMassFunction_%phi   (                     massInitial                        ) &
         &                *supernovaeTypeIa_   %number(initialMassFunction_,massInitial,ageNode,metallicityNode)
    return
  end function integrandNumberTypeIa

  double precision function integrandMassEjectedTypeIa(massInitial)
    !!{RST
    Integrand giving the mass returned to the interstellar medium by Type Ia supernovae per unit mass formed.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial

    integrandMassEjectedTypeIa=+initialMassFunction_%phi        (                     massInitial                        ) &
         &                     *supernovaeTypeIa_   %massEjected(initialMassFunction_,massInitial,ageNode,metallicityNode)
    return
  end function integrandMassEjectedTypeIa

  double precision function integrandYield(massInitial)
    !!{RST
    Integrand giving the mass of metals returned to the interstellar medium per unit mass formed. Yields from isolated stars are
    included only for stars which have evolved off of the main sequence, but the Type Ia supernova contribution is included at
    every mass: it arises from binaries whose secondary has yet to evolve, and is returned per unit interval of secondary mass.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial

    if (stellarAstrophysics_%lifetime(massInitial,metallicityNode) < ageNode) then
       integrandYield=+initialMassFunction_%phi      (massInitial                ) &
            &         *stellarAstrophysics_%massYield(massInitial,metallicityNode)
    else
       integrandYield=+0.0d0
    end if
    integrandYield   =+integrandYield                                                                       &
         &            +initialMassFunction_%phi  (massInitial                                             ) &
         &            *supernovaeTypeIa_   %yield(initialMassFunction_,massInitial,ageNode,metallicityNode)
    return
  end function integrandYield

  double precision function integrandYieldElement(massInitial)
    !!{RST
    Integrand giving the mass of the element with atomic index ``atomIndexElement`` returned to the interstellar medium per
    unit mass formed. This is the counterpart of ``integrandYield`` for a single element: the isolated-star yield is again
    taken only from stars which have evolved off of the main sequence, and the Type Ia supernova contribution again at every
    mass, but both are now requested for a specific atom.
    !!}
    implicit none
    double precision, intent(in   ) :: massInitial

    if (stellarAstrophysics_%lifetime(massInitial,metallicityNode) < ageNode) then
       integrandYieldElement=+initialMassFunction_%phi      (massInitial                                 ) &
            &                *stellarAstrophysics_%massYield(massInitial,metallicityNode,atomIndexElement)
    else
       integrandYieldElement=+0.0d0
    end if
    integrandYieldElement   =+integrandYieldElement                                                                                 &
         &                   +initialMassFunction_%phi  (massInitial                                                              ) &
         &                   *supernovaeTypeIa_   %yield(initialMassFunction_,massInitial,ageNode,metallicityNode,atomIndexElement)
    return
  end function integrandYieldElement

  function ageLabel(age)
    !!{RST
    Format an age for use in an assertion label.
    !!}
    implicit none
    character       (len=16)                :: ageLabel
    double precision        , intent(in   ) :: age

    write (ageLabel,'(f6.2)') age
    return
  end function ageLabel

end program Test_Stellar_Populations


