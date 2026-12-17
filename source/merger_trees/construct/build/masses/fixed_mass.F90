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
  Implementation of a merger tree masses class which uses a fixed mass for trees.
  !!}
  use :: Cosmology_Parameters    , only : cosmologyParametersClass
  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScaleClass
  use :: Nodes_Operators         , only : nodeOperatorClass
  use :: Numerical_Random_Numbers, only : randomNumberGeneratorClass

  !![
  <mergerTreeBuildMasses name="mergerTreeBuildMassesFixedMass" docformat="rst">
   <description>
   A merger tree masses class which assigns fixed, user-specified halo masses to merger trees for galaxy formation modeling. Multiple mass values and tree counts can be provided, with ``[massTree]``, ``[treeCount]``, and, optionally, ``[radiusTree]`` controlling the halo mass, number of trees per mass, and the reference radius within which masses are defined.

   By default each tree is weighted by the number density of halos in the mass interval that it represents (computed from the halo
   mass function). If ``[weightsEqual]`` is true, every tree is instead given the same, unit weight (in units of
   Mpc\ :math:`^{-3}`). This is appropriate when the masses represent a probability distribution for the mass of a single halo
   (e.g. the measured mass of the Milky Way halo), rather than a sample of the halo population, and is meaningful only for
   analyses which normalize to the total weight of the host halos.
   </description>
  </mergerTreeBuildMasses>
  !!]
  type, extends(mergerTreeBuildMassesClass) :: mergerTreeBuildMassesFixedMass
     !!{RST
     Implementation of a merger tree masses class which assigns fixed, user-specified halo masses.
     !!}
     private
     class           (cosmologyParametersClass  ), pointer                   :: cosmologyParameters_   => null()
     class           (darkMatterHaloScaleClass  ), pointer                   :: darkMatterHaloScale_   => null()
     class           (nodeOperatorClass         ), pointer                   :: nodeOperator_          => null()
     class           (randomNumberGeneratorClass), pointer                   :: randomNumberGenerator_ => null()
     double precision                            , allocatable, dimension(:) :: massTree                        , radiusTree
     integer                                     , allocatable, dimension(:) :: treeCount
     double precision                                                        :: massIntervalFractional
     logical                                                                 :: weightsEqual
   contains
     final     ::              fixedMassDestructor
     procedure :: construct => fixedMassConstruct
  end type mergerTreeBuildMassesFixedMass

  interface mergerTreeBuildMassesFixedMass
     module procedure fixedMassConstructorParameters
     module procedure fixedMassConstructorInternal
  end interface mergerTreeBuildMassesFixedMass

contains

  function fixedMassConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`mergerTreeBuildMassesFixedMass` merger tree masses class which takes a parameter set as input.
    !!}
    use :: Error            , only : Error_Report
    use :: Input_Parameters , only : inputParameter, inputParameters
    implicit none
    type            (mergerTreeBuildMassesFixedMass)                            :: self
    type            (inputParameters               ), intent(inout)             :: parameters
    double precision                                , allocatable, dimension(:) :: massTree              , radiusTree
    integer                                         , allocatable, dimension(:) :: treeCount
    class           (cosmologyParametersClass      ), pointer                   :: cosmologyParameters_
    class           (darkMatterHaloScaleClass      ), pointer                   :: darkMatterHaloScale_
    class           (nodeOperatorClass             ), pointer                   :: nodeOperator_
    class           (randomNumberGeneratorClass    ), pointer                   :: randomNumberGenerator_
    double precision                                                            :: massIntervalFractional
    integer                                                                     :: fixedHalosCount
    logical                                                                     :: weightsEqual

    fixedHalosCount=-1
    if (parameters%isPresent('massTree' )) then
       if     (                                                       &
            &   fixedHalosCount /= -1                                 &
            &  .and.                                                  &
            &   fixedHalosCount /= parameters%count('massTree'  )     &
            & )                                                       &
            & call Error_Report(                                      &
            &                   'parameter cardinality mismatch'//    &
            &                   {introspection:location}              &
            &                  )
       if (fixedHalosCount == -1) fixedHalosCount=parameters%count('massTree' )
    end if
    if (parameters%isPresent('treeCount')) then
       if     (                                                       &
            &   fixedHalosCount /= -1                                 &
            &  .and.                                                  &
            &   fixedHalosCount /= parameters%count('treeCount' )     &
            & )                                                       &
            & call Error_Report(                                      &
            &                   'parameter cardinality mismatch'//    &
            &                   {introspection:location}              &
            &                  )
       if (fixedHalosCount == -1) fixedHalosCount=parameters%count('treeCount')
    end if
    if (parameters%isPresent('radiusTree')) then
       if     (                                                       &
            &   fixedHalosCount /= -1                                 &
            &  .and.                                                  &
            &   fixedHalosCount /= parameters%count('radiusTree')     &
            & )                                                       &
            & call Error_Report(                                      &
            &                   'parameter cardinality mismatch'//    &
            &                   {introspection:location}              &
            &                  )
       if (fixedHalosCount == -1) fixedHalosCount=parameters%count('radiusTree')
    end if
    if (fixedHalosCount == -1) fixedHalosCount=1
    allocate(massTree  (fixedHalosCount))
    allocate(treeCount (fixedHalosCount))
    allocate(radiusTree(fixedHalosCount))
    !![
    <inputParameter docformat="rst">
      <name>massTree</name>
      <defaultValue>spread(1.0d12,1,fixedHalosCount)</defaultValue>
      <description>
      Specifies the masses (in :math:`\mathrm{M}_\odot`) of halos to use when building halos.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>treeCount</name>
      <defaultValue>spread(1,1,fixedHalosCount)</defaultValue>
      <description>
      Specifies the number of halos to use when building halos.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusTree</name>
      <defaultValue>spread(-1.0d0,1,fixedHalosCount)</defaultValue>
      <description>
      The radii (in physical Mpc) within which the corresponding ``[massTree]`` are defined. Each such mass is the total (dark
      matter plus baryonic, assuming the universal baryon fraction) mass enclosed within that radius, and is converted to the
      virial mass of the halo. A non-positive value (the default) means that the corresponding ``[massTree]`` is the virial mass.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>massIntervalFractional</name>
      <defaultValue>0.1d0</defaultValue>
      <description>
      The fractional mass interval occupied by the trees. Where the intervals of trees of different mass would overlap this interval will be truncated.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>weightsEqual</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, every tree is given the same, unit weight, instead of a weight computed from the halo mass function. In that case
      ``[massIntervalFractional]`` is not used.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"   name="cosmologyParameters_"   source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"   name="darkMatterHaloScale_"   source="parameters"/>
    <objectBuilder class="nodeOperator"          name="nodeOperator_"          source="parameters"/>
    <objectBuilder class="randomNumberGenerator" name="randomNumberGenerator_" source="parameters"/>
    !!]
    self=mergerTreeBuildMassesFixedMass(massTree,radiusTree,treeCount,massIntervalFractional,weightsEqual,cosmologyParameters_,darkMatterHaloScale_,nodeOperator_,randomNumberGenerator_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"  />
    <objectDestructor name="darkMatterHaloScale_"  />
    <objectDestructor name="nodeOperator_"         />
    <objectDestructor name="randomNumberGenerator_"/>
    !!]
    return
  end function fixedMassConstructorParameters

  function fixedMassConstructorInternal(massTree,radiusTree,treeCount,massIntervalFractional,weightsEqual,cosmologyParameters_,darkMatterHaloScale_,nodeOperator_,randomNumberGenerator_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`mergerTreeBuildMassesFixedMass` merger tree masses class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (mergerTreeBuildMassesFixedMass)                              :: self
    double precision                                , intent(in   ), dimension(:) :: massTree              , radiusTree
    integer                                         , intent(in   ), dimension(:) :: treeCount
    double precision                                , intent(in   )               :: massIntervalFractional
    logical                                         , intent(in   )               :: weightsEqual
    class           (cosmologyParametersClass      ), intent(in   ), target       :: cosmologyParameters_
    class           (darkMatterHaloScaleClass      ), intent(in   ), target       :: darkMatterHaloScale_
    class           (nodeOperatorClass             ), intent(in   ), target       :: nodeOperator_
    class           (randomNumberGeneratorClass    ), intent(in   ), target       :: randomNumberGenerator_
    !![
    <constructorAssign variables="massTree, radiusTree, treeCount, massIntervalFractional, weightsEqual, *cosmologyParameters_, *darkMatterHaloScale_, *nodeOperator_, *randomNumberGenerator_"/>
    !!]

    if (any(treeCount < 0)) call Error_Report('[treeCount] must be non-negative'//{introspection:location})
    return
  end function fixedMassConstructorInternal

  subroutine fixedMassDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerTreeBuildMassesFixedMass` merger tree masses class.
    !!}
    implicit none
    type(mergerTreeBuildMassesFixedMass), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"  />
    <objectDestructor name="self%darkMatterHaloScale_"  />
    <objectDestructor name="self%nodeOperator_"         />
    <objectDestructor name="self%randomNumberGenerator_"/>
    !!]
    return
  end subroutine fixedMassDestructor

  subroutine fixedMassConstruct(self,time,mass,massMinimum,massMaximum,weight)
    !!{RST
    Construct a set of merger tree masses from the fixed, user-specified halo masses.
    !!}
    use :: Calculations_Resets, only : Calculations_Reset
    use :: Galacticus_Nodes   , only : nodeComponentBasic       , treeNode  , mergerTree
    use :: Root_Finder        , only : rangeExpandMultiplicative, rootFinder
    use :: Sorting            , only : sortIndex
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    implicit none
    class           (mergerTreeBuildMassesFixedMass), intent(inout)                            :: self
    double precision                                , intent(in   )                            :: time
    double precision                                , intent(  out), allocatable, dimension(:) :: mass         , weight      , &
         &                                                                                        massMinimum  , massMaximum
    double precision                                               , allocatable, dimension(:) :: massVirial   , massDistinct
    integer         (c_size_t                      )               , allocatable, dimension(:) :: order
    integer                                                        , allocatable, dimension(:) :: countDistinct
    type            (rootFinder                    )                                           :: finder
    type            (mergerTree                    )                                           :: tree
    type            (treeNode                      ), pointer                                  :: node
    class           (nodeComponentBasic            ), pointer                                  :: basic
    integer                                                                                    :: indexStart   , i           , &
         &                                                                                        distinctCount

    ! Build the root finder. This is done on every call (not once, and saved) because the root function is an internal procedure,
    ! which accesses variables of this host instance. A procedure pointer to it becomes undefined once this host returns, so a
    ! finder saved from an earlier call would call it in the context of that earlier (and no longer existing) instance.
    finder=rootFinder(                                               &
         &            rootFunction       =massEnclosed             , &
         &            toleranceAbsolute  =1.0d-6                   , &
         &            toleranceRelative  =1.0d-6                   , &
         &            rangeExpandUpward  =2.0d+0                   , &
         &            rangeExpandDownward=0.5d+0                   , &
         &            rangeExpandType    =rangeExpandMultiplicative  &
         &           )
    ! Create a random number generator for the temporary tree. Its sequence is restarted on each evaluation of the root function.
    tree%index=1
    allocate(tree%randomNumberGenerator_,mold=self%randomNumberGenerator_)
    !$omp critical(mergerTreeConstructBuildMassesFixedDeepCopyReset)
    !![
    <deepCopyReset variables="self%randomNumberGenerator_"/>
    <deepCopy source="self%randomNumberGenerator_" destination="tree%randomNumberGenerator_"/>
    <deepCopyFinalize variables="tree%randomNumberGenerator_"/>
    !!]
    !$omp end critical(mergerTreeConstructBuildMassesFixedDeepCopyReset)
    node          => treeNode      (hostTree  =tree  )
    tree%nodeBase => node
    basic         => node    %basic(autoCreate=.true.)
    call basic%timeSet            (time)
    call basic%timeLastIsolatedSet(time)
    ! Convert masses to virial masses where they are defined within a radius. The converted masses are kept in a local array, so
    ! that the masses given (which are the targets of the root finding) remain unchanged.
    massVirial=self%massTree
    do i=1,size(self%treeCount)
       if (self%radiusTree(i) > 0.0d0) then
          ! Set the halo mass.
          call Calculations_Reset(node)
          ! Convert masses to virial masses.
          massVirial(i)=finder%find(rootGuess=self%massTree(i))
       end if
    end do
    call tree%destroy()
    ! Sort the masses into ascending order, combining any repeated masses into a single entry. The mass intervals are built in
    ! this order below, so that the interval of each mass is truncated only against those of the adjacent distinct masses, and
    ! the build class (which pairs each mass with its interval, and shares an interval between trees of identical mass) receives
    ! masses and intervals in matching order.
    order=sortIndex(massVirial)
    allocate(massDistinct (size(massVirial)))
    allocate(countDistinct(size(massVirial)))
    distinctCount=0
    do i=1,size(order)
       if (self%treeCount(order(i)) <= 0) cycle
       if (distinctCount > 0) then
          if (massVirial(order(i)) == massDistinct(distinctCount)) then
             countDistinct(distinctCount)=countDistinct(distinctCount)+self%treeCount(order(i))
             cycle
          end if
       end if
       distinctCount               =distinctCount           +1
       massDistinct (distinctCount)=massVirial    (order(i))
       countDistinct(distinctCount)=self%treeCount(order(i))
    end do
    allocate(mass       (sum(countDistinct(1:distinctCount))))
    allocate(massMinimum(sum(countDistinct(1:distinctCount))))
    allocate(massMaximum(sum(countDistinct(1:distinctCount))))
    indexStart=1
    do i=1,distinctCount
       mass       (indexStart:indexStart+countDistinct(i)-1)=+massDistinct(i)
       massMinimum(indexStart:indexStart+countDistinct(i)-1)=+massDistinct(i)/sqrt(1.0d0+self%massIntervalFractional)
       massMaximum(indexStart:indexStart+countDistinct(i)-1)=+massDistinct(i)*sqrt(1.0d0+self%massIntervalFractional)
       if (i > 1) then
          if (massMinimum(indexStart) < massMaximum(indexStart-1)) then
             massMinimum(indexStart                   :indexStart+countDistinct(i)-1)=sqrt(                   &
                  &                                                                        +massDistinct(i-1) &
                  &                                                                        *massDistinct(i  ) &
                  &                                                                       )
             massMaximum(indexStart-countDistinct(i-1):indexStart                 -1)=sqrt(                   &
                  &                                                                        +massDistinct(i-1) &
                  &                                                                        *massDistinct(i  ) &
                  &                                                                       )
          end if
       end if
       indexStart=+countDistinct(i)+indexStart
    end do
    ! If equal weights are requested, give every tree unit weight. The mass intervals must then be left unallocated, as weights
    ! are computed from those intervals only if no weights are supplied.
    if (self%weightsEqual) then
       allocate(weight(size(mass)))
       weight=1.0d0
       deallocate(massMinimum)
       deallocate(massMaximum)
    end if
    return

  contains

    double precision function massEnclosed(massTree)
      !!{RST
      Root finding function used to set the halo mass given the halo radius.
      !!}
      use :: Display                   , only : displayGreen         , displayReset
      use :: Error                     , only : Error_Report
      use :: Galactic_Structure_Options, only : massTypeDark
      use :: Mass_Distributions        , only : massDistributionClass
      implicit none
      double precision                       , intent(in   ) :: massTree
      class           (massDistributionClass), pointer       :: massDistribution_
      double precision                                       :: massDark

      ! Restart the random number sequence. Node operators may draw random numbers when initializing the node (e.g. to add scatter
      ! to some property), and these can change the mass enclosed within the radius. Restarting the sequence on each evaluation
      ! ensures that the same random numbers are used for every trial mass, so that this function is a deterministic function of
      ! the trial mass (as required for root finding), and that every mass is converted using the same random numbers.
      call tree %randomNumberGenerator_%seedSet           (seed=tree%index,offset=.true.)
      call basic                       %massSet           (massTree                     )
      call self %nodeOperator_         %nodeTreeInitialize(node                         )
      call self %nodeOperator_         %nodeInitialize    (node                         )
      call Calculations_Reset(node)
      massDistribution_ =>    node                                  %massDistribution    (massType=     massTypeDark   )
      massDark          =     massDistribution_                     %massEnclosedBySphere(         self%radiusTree  (i))
      ! A halo of positive mass encloses a positive mass of dark matter within any positive radius. If it encloses none, the halo
      ! has no dark matter mass distribution at all, and the enclosed mass is independent of the halo mass - so no root can be found.
      if (massDark <= 0.0d0)                                                                                                     &
           & call Error_Report(                                                                                                  &
           &                   'the halo has no dark matter mass distribution, so [radiusTree] can not be converted to a mass'// &
           &                   char(10)//displayGreen()//'HELP:'//displayReset()                                              // &
           &                   ' a dark matter profile is given to each halo by a node operator - check that [nodeOperator]'  // &
           &                   ' includes one, such as [nodeOperator]=darkMatterProfileScaleSet'                              // &
           &                   {introspection:location}                                                                          &
           &                  )
      massEnclosed      =  +  massDark                                                                                           &
           &               *  self             %cosmologyParameters_%OmegaMatter()                                               &
           &               /(                                                                                                    &
           &                 +self             %cosmologyParameters_%OmegaMatter()                                               &
           &                 -self             %cosmologyParameters_%OmegaBaryon()                                               &
           &                )                                                                                                    &
           &               -                                                                       self%massTree    (i)
      !![
      <objectDestructor name="massDistribution_"/>
      !!]
      return
    end function massEnclosed

  end subroutine fixedMassConstruct
