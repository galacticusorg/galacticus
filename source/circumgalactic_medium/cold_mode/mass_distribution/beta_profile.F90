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
An implementation of the hot halo cold mode mass distribution class for :math:`\beta`-profile distributions.
!!}

  use :: Circumgalactic_Medium_Cold_Mode_Density_Core_Radii, only : circumgalacticMediumColdModeCoreRadiusClass
  use :: Mass_Distributions                                , only : massDistributionBetaProfile

  !![
  <circumgalacticMediumColdModeMassDistribution name="circumgalacticMediumColdModeMassDistributionBetaProfile" docformat="rst">
   <description>
   A hot halo cold mode mass distribution class which adopts a spherically symmetric :math:`\beta`-profile density profile for the hot halo. Specifically,

   .. math::

      \rho_\mathrm{hot halo}(r) \propto \left[ r^2 + r_\mathrm{core}^2 \right]^{3\beta/2},

   where the core radius, :math:`r_\mathrm{core}`, is set using the selected cored profile core radius method (see :galacticus-class:`circumgalacticMediumColdModeCoreRadius`). The value of :math:`\beta` is specified by the ``[beta]`` parameter. The profile is normalized such that the current mass in the hot gas profile is contained within the outer radius of the hot halo, :math:`r_\mathrm{hot, outer}`.
   </description>
  </circumgalacticMediumColdModeMassDistribution>
  !!]
  type, extends(circumgalacticMediumColdModeMassDistributionClass) :: circumgalacticMediumColdModeMassDistributionBetaProfile
     !!{RST
     A :math:`\beta`-profile implementation of the hot halo mass distribution class.
     !!}
     private
     double precision                                                       :: beta
     class           (circumgalacticMediumColdModeCoreRadiusClass), pointer :: circumgalacticMediumColdModeCoreRadius_ => null()
   contains
     final     ::        betaProfileDestructor
     procedure :: get => betaProfileGet
  end type circumgalacticMediumColdModeMassDistributionBetaProfile

  interface circumgalacticMediumColdModeMassDistributionBetaProfile
     !!{RST
     Constructors for the :math:`\beta`-profile hot halo cold mode mass distribution class.
     !!}
     module procedure betaProfileConstructorParameters
     module procedure betaProfileConstructorInternal
  end interface circumgalacticMediumColdModeMassDistributionBetaProfile

contains

  function betaProfileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumColdModeMassDistributionBetaProfile` hot halo cold mode mass distribution class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumColdModeMassDistributionBetaProfile)                 :: self
    type            (inputParameters                                        ) , intent(inout) :: parameters
    logical                                                                   , save          :: initialized                            =.false.
    class           (circumgalacticMediumColdModeCoreRadiusClass             ), pointer       :: circumgalacticMediumColdModeCoreRadius_
    double precision                                                                          :: beta

    if (.not.initialized) then
       !$omp critical(betaProfileColdModeInitialized)
       if (.not.initialized) then
          ! Check that required property is gettable.
          !![
          <componentPropertyAssert class="CGM" properties="massCold outerRadius" require="gettable"/>
          !!]
          initialized=.true.
       end if
       !$omp end critical(betaProfileColdModeInitialized)
    end if

    !![
    <inputParameter docformat="rst">
      <name>beta</name>
      <defaultValue>2.0d0/3.0d0</defaultValue>
      <description>
      The value of :math:`\beta` in :math:`\beta`-profile hot halo cold mode mass distributions.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="circumgalacticMediumColdModeCoreRadius" name="circumgalacticMediumColdModeCoreRadius_" source="parameters"/>
    !!]
    self=circumgalacticMediumColdModeMassDistributionBetaProfile(beta,circumgalacticMediumColdModeCoreRadius_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="circumgalacticMediumColdModeCoreRadius_"/>
    !!]
    return
  end function betaProfileConstructorParameters

  function betaProfileConstructorInternal(beta,circumgalacticMediumColdModeCoreRadius_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumColdModeMassDistributionBetaProfile` hot halo cold mode mass distribution class.
    !!}
    implicit none
    type            (circumgalacticMediumColdModeMassDistributionBetaProfile)                         :: self
    double precision                                                          , intent(in   )         :: beta
    class           (circumgalacticMediumColdModeCoreRadiusClass             ), intent(in   ), target :: circumgalacticMediumColdModeCoreRadius_
    !![
    <constructorAssign variables="beta, *circumgalacticMediumColdModeCoreRadius_"/>
    !!]

    return
  end function betaProfileConstructorInternal

  subroutine betaProfileDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumColdModeMassDistributionBetaProfile` hot halo cold mode mass distribution class.
    !!}
    implicit none
    type(circumgalacticMediumColdModeMassDistributionBetaProfile), intent(inout) :: self

    !![
    <objectDestructor name="self%circumgalacticMediumColdModeCoreRadius_"/>
    !!]
    return
  end subroutine betaProfileDestructor

  function betaProfileGet(self,node,weightBy,weightIndex) result(massDistribution_)
    !!{RST
    Return the :math:`\beta`-profile hot halo mass distribution for the given ``node``.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentCGM    , treeNode
    use :: Galactic_Structure_Options, only : componentTypeCGMCold, massTypeGaseous, weightByMass
    implicit none
    class           (massDistributionClass                                  ), pointer                 :: massDistribution_
    class           (circumgalacticMediumColdModeMassDistributionBetaProfile), intent(inout)           :: self
    type            (treeNode                                               ), intent(inout)           :: node
    type            (enumerationWeightByType                                ), intent(in   ), optional :: weightBy
    integer                                                                  , intent(in   ), optional :: weightIndex
    class           (nodeComponentCGM                      )                 , pointer                 :: CGM
    double precision                                                                                   :: radiusScale      , radiusOuter, &
         &                                                                                                mass
    !![
    <optionalArgument name="weightBy" defaultsTo="weightByMass" />
    !!]

    ! Assume a null distribution by default.
    massDistribution_ => null()
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Get properties of the hot halo.
    radiusScale =  self   %circumgalacticMediumColdModeCoreRadius_%radius     (node)
    CGM         => node                                           %CGM        (    )
    radiusOuter =  CGM                                            %outerRadius(    )
    mass        =  CGM                                            %massCold   (    )
    ! If outer radius is non-positive return a null profile.
    if (radiusOuter <= 0.0d0 .or. mass <= 0.0d0) return
    ! Create the beta-profile distribution.
    allocate(massDistributionBetaProfile :: massDistribution_)
    select type(massDistribution_)
    type is (massDistributionBetaProfile)
       !![
       <referenceConstruct object="massDistribution_">
	 <constructor>
           massDistributionBetaProfile(                                                 &amp;
             &amp;                     beta                 =self%beta                , &amp;
             &amp;                     radiusCore           =     radiusScale         , &amp;
             &amp;                     mass                 =     mass                , &amp;
             &amp;                     radiusOuter          =     radiusOuter         , &amp;
             &amp;                     truncateAtOuterRadius=     .true.              , &amp;
             &amp;                     componentType        =     componentTypeCGMCold, &amp;
             &amp;                     massType             =     massTypeGaseous       &amp;
             &amp;                    )
	 </constructor>
       </referenceConstruct>
       !!]
    end select
    return
  end function betaProfileGet
