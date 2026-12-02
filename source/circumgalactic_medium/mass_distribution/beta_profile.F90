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
An implementation of the hot halo mass distribution class for :math:`\beta`-profile distributions.
!!}

  use :: Circumgalactic_Medium_Mass_Distributions_Core_Radii, only : circumgalacticMediumCoreRadiusClass
  use :: Mass_Distributions                                 , only : massDistributionBetaProfile
  use :: Object_Pools                                       , only : objectPool

  !![
  <circumgalacticMediumMassDistribution name="circumgalacticMediumMassDistributionBetaProfile" docformat="rst">
   <description>
   A hot halo mass distribution class which adopts a spherically symmetric :math:`\beta`-profile density profile for the hot halo. Specifically,

   .. math::

      \rho_\mathrm{hot halo}(r) \propto \left[ 1 + (r/r_\mathrm{core})^2 \right]^{-3\beta/2},

   where the core radius, :math:`r_\mathrm{core}`, is set using the selected cored profile core radius method (see :galacticus-class:`circumgalacticMediumCoreRadius`). The value of :math:`\beta` is specified by the ``[beta]`` parameter. The profile is normalized such that the current mass in the hot gas profile is contained within the outer radius of the hot halo, :math:`r_\mathrm{hot, outer}`.
   </description>
   <deepCopy>
     <deallocate variables="pool"/>
   </deepCopy>
   <stateStorable>
    <!-- Not stored: pool - a pool of reusable scratch objects, holding no model state. -->
    <exclude variables="pool"/>
   </stateStorable>
  </circumgalacticMediumMassDistribution>
  !!]
  type, extends(circumgalacticMediumMassDistributionClass) :: circumgalacticMediumMassDistributionBetaProfile
     !!{RST
     A :math:`\beta`-profile implementation of the hot halo mass distribution class.
     !!}
     private
     double precision                                                   :: beta
     class           (circumgalacticMediumCoreRadiusClass), pointer     :: circumgalacticMediumCoreRadius_ => null()
     type            (objectPool                         ), allocatable :: pool
   contains
     final     ::        betaProfileDestructor
     procedure :: get => betaProfileGet
  end type circumgalacticMediumMassDistributionBetaProfile

  interface circumgalacticMediumMassDistributionBetaProfile
     !!{RST
     Constructors for the :math:`\beta`-profile hot halo mass distribution class.
     !!}
     module procedure betaProfileConstructorParameters
     module procedure betaProfileConstructorInternal
  end interface circumgalacticMediumMassDistributionBetaProfile

contains

  function betaProfileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumMassDistributionBetaProfile` hot halo mass distribution class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumMassDistributionBetaProfile    )                :: self
    type            (inputParameters                                    ), intent(inout) :: parameters
    logical                                                              , save          :: initialized                       =.false.
    class           (circumgalacticMediumCoreRadiusClass)                , pointer       :: circumgalacticMediumCoreRadius_
    double precision                                                                     :: beta

    if (.not.initialized) then
       !$omp critical(betaProfileInitialized)
       if (.not.initialized) then
          ! Check that required property is gettable.
          !![
          <componentPropertyAssert class="CGM" properties="mass outerRadius" require="gettable"/>
          !!]
          initialized=.true.
       end if
       !$omp end critical(betaProfileInitialized)
    end if

    !![
    <inputParameter docformat="rst">
      <name>beta</name>
      <defaultValue>2.0d0/3.0d0</defaultValue>
      <description>
      The value of :math:`\beta` in :math:`\beta`-profile hot halo mass distributions.
      </description>
      <source>parameters</source>
      <minimum inclusive="false">0.0</minimum>
    </inputParameter>
    <objectBuilder class="circumgalacticMediumCoreRadius" name="circumgalacticMediumCoreRadius_" source="parameters"/>
    !!]
    self=circumgalacticMediumMassDistributionBetaProfile(beta,circumgalacticMediumCoreRadius_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="circumgalacticMediumCoreRadius_"/>
    !!]
    return
  end function betaProfileConstructorParameters

  function betaProfileConstructorInternal(beta,circumgalacticMediumCoreRadius_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumMassDistributionBetaProfile` hot halo mass distribution class.
    !!}
    implicit none
    type            (circumgalacticMediumMassDistributionBetaProfile    )        :: self
    double precision                                     , intent(in   )         :: beta
    class           (circumgalacticMediumCoreRadiusClass), intent(in   ), target :: circumgalacticMediumCoreRadius_
    !![
    <constructorAssign variables="beta, *circumgalacticMediumCoreRadius_"/>
    !!]

    return
  end function betaProfileConstructorInternal

  subroutine betaProfileDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumMassDistributionBetaProfile` hot halo mass distribution class.
    !!}
    implicit none
    type(circumgalacticMediumMassDistributionBetaProfile), intent(inout) :: self

    ! Release any pooled mass distributions so that they are not leaked when this object is destroyed.
    if (allocated(self%pool)) call self%pool%destroy()
    !![
    <objectDestructor name="self%circumgalacticMediumCoreRadius_"/>
    !!]
    return
  end subroutine betaProfileDestructor

  function betaProfileGet(self,node,weightBy,weightIndex,untruncated) result(massDistribution_)
    !!{RST
    Return the :math:`\beta`-profile hot halo mass distribution for the given ``node``.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentCGM, treeNode
    use :: Galactic_Structure_Options, only : componentTypeCGM, massTypeGaseous, weightByMass
    implicit none
    class           (massDistributionClass                          ), pointer                 :: massDistribution_
    class           (circumgalacticMediumMassDistributionBetaProfile), intent(inout)           :: self
    type            (treeNode                                       ), intent(inout)           :: node
    type            (enumerationWeightByType                        ), intent(in   ), optional :: weightBy
    integer                                                          , intent(in   ), optional :: weightIndex
    logical                                                          , intent(in   ), optional :: untruncated
    class           (nodeComponentCGM              )                 , pointer                 :: CGM
    double precision                                                                           :: radiusScale      , radiusOuter, &
         &                                                                                        mass
    logical                                                                       ::              reused
    integer                                                                       ::              i
    !![
    <optionalArgument name="weightBy"    defaultsTo="weightByMass" />
    <optionalArgument name="untruncated" defaultsTo=".false."      />
    !!]

    ! Assume a null distribution by default.
    massDistribution_ => null()
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Get properties of the hot halo.
    radiusScale =  self   %circumgalacticMediumCoreRadius_%radius     (node)
    CGM         => node                                   %CGM        (    )
    radiusOuter =  CGM                                    %outerRadius(    )
    mass        =  CGM                                    %mass       (    )
    ! For an untruncated profile only the shape is required, so normalize an empty hot halo to unit mass.
    if (untruncated_ .and. mass <= 0.0d0) mass=1.0d0
    ! If outer radius is non-positive return a null profile.
    if (radiusOuter <= 0.0d0 .or. mass <= 0.0d0) return
    ! Acquire a pool slot, creating the pool itself on first use. If an existing object is available
    ! for re-use "reused" is returned true, otherwise we must create a new object.
    if (.not.allocated(self%pool)) allocate(self%pool)
    call self%pool%acquire(i,reused)
    if (.not.reused) allocate(massDistributionBetaProfile :: self%pool%slots(i)%object_)
    select type (massDistribution__ => self%pool%slots(i)%object_)
    type is (massDistributionBetaProfile)
       if (reused) then
          ! An existing distribution in the pool is available for re-use - update its properties for
          ! this node.
          call massDistribution__%initialize(                                         &
               &                             beta                 =     self%beta   , &
               &                             radiusCore           =     radiusScale , &
               &                             mass                 =     mass        , &
               &                             radiusOuter          =     radiusOuter , &
               &                             truncateAtOuterRadius=.not.untruncated_  &
               &                            )
       else
          ! No pool object was available - construct a new distribution.
          !![
          <referenceConstruct object="massDistribution__">
	    <constructor>
              massDistributionBetaProfile(                                                 &amp;
                &amp;                     beta                 =self%beta                , &amp;
                &amp;                     radiusCore           =     radiusScale         , &amp;
                &amp;                     mass                 =     mass                , &amp;
                &amp;                     radiusOuter          =     radiusOuter         , &amp;
                &amp;                     truncateAtOuterRadius=.not.untruncated_        , &amp;
                &amp;                     componentType        =     componentTypeCGM, &amp;
                &amp;                     massType             =     massTypeGaseous       &amp;
                &amp;                    )
	    </constructor>
          </referenceConstruct>
          !!]
       end if
       ! Increment the reference count since we are returning the object to a calling function which
       ! will therefore hold a reference to it.
       !![
       <referenceCountIncrement object="massDistribution__"/>
       !!]
       massDistribution_ => massDistribution__
    end select
    return
  end function betaProfileGet
