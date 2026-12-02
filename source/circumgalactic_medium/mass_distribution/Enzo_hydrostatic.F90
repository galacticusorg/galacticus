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
An implementation of the hot halo mass distribution class which uses the "hydrostatic" profile used by the Enzo simulation code.
!!}

  use :: Circumgalactic_Medium_Mass_Distributions_Core_Radii, only : circumgalacticMediumCoreRadiusClass
  use :: Circumgalactic_Medium_Temperature_Profiles         , only : circumgalacticMediumTemperatureProfile             , circumgalacticMediumTemperatureProfileClass

  !![
  <circumgalacticMediumMassDistribution name="circumgalacticMediumMassDistributionEnzoHydrostatic" docformat="rst">
   <description>
   A hot halo mass distribution class which adopts a spherically symmetric density profile for the hot halo motivated by the "hydrostatic" profile available in the :term:`ENZO` code. Specifically,

   .. math::

      \rho_\mathrm{hot halo}(r) \propto \left\{ \begin{array}{ll} T^{-1} r^{-1} &amp; \hbox{ if } r &gt; r_\mathrm{core} \\ T^{-1}
      r_\mathrm{core}^{-1} &amp; \hbox{ if } r \le r_\mathrm{core}, \end{array} \right.

   where the core radius, :math:`r_\mathrm{core}`, is set using the selected cored profile core radius method (see :galacticus-class:`circumgalacticMediumCoreRadius`). The profile is normalized such that the current mass in the hot gas profile is contained within the outer radius of the hot halo, :math:`r_\mathrm{hot, outer}`. Note that the :term:`ENZO` hydrostatic profile does not include this core, but without introducing this the profile mass can be divergent at small radii.
   </description>
  </circumgalacticMediumMassDistribution>
  !!]
  type, extends(circumgalacticMediumMassDistributionClass) :: circumgalacticMediumMassDistributionEnzoHydrostatic
     !!{RST
     An implementation of the hot halo mass distribution class which uses the "hydrostatic" profile used by the Enzo simulation code.
     !!}
     private
     class(circumgalacticMediumTemperatureProfileClass), pointer :: circumgalacticMediumTemperatureProfile_ => null()
     class(circumgalacticMediumCoreRadiusClass        ), pointer :: circumgalacticMediumCoreRadius_         => null()
   contains
     final     ::        enzoHydrostaticDestructor
     procedure :: get => enzoHydrostaticGet
  end type circumgalacticMediumMassDistributionEnzoHydrostatic

  interface circumgalacticMediumMassDistributionEnzoHydrostatic
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumMassDistributionEnzoHydrostatic` hot halo mass distribution class.
     !!}
     module procedure enzoHydrostaticConstructorParameters
     module procedure enzoHydrostaticConstructorInternal
  end interface circumgalacticMediumMassDistributionEnzoHydrostatic

contains

  function enzoHydrostaticConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``enzoHydrostatic`` hot halo mass distribution class.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumMassDistributionEnzoHydrostatic)                :: self
    type (inputParameters                                    ), intent(inout) :: parameters
    class(circumgalacticMediumTemperatureProfileClass        ), pointer       :: circumgalacticMediumTemperatureProfile_
    class(circumgalacticMediumCoreRadiusClass                ), pointer       :: circumgalacticMediumCoreRadius_

    !![
    <objectBuilder class="circumgalacticMediumTemperatureProfile" name="circumgalacticMediumTemperatureProfile_" source="parameters"/>
    <objectBuilder class="circumgalacticMediumCoreRadius"         name="circumgalacticMediumCoreRadius_"         source="parameters"/>
    !!]
    self=circumgalacticMediumMassDistributionEnzoHydrostatic(circumgalacticMediumTemperatureProfile_,circumgalacticMediumCoreRadius_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="circumgalacticMediumTemperatureProfile_"/>
    <objectDestructor name="circumgalacticMediumCoreRadius_"        />
    !!]
    return
  end function enzoHydrostaticConstructorParameters

  function enzoHydrostaticConstructorInternal(circumgalacticMediumTemperatureProfile_,circumgalacticMediumCoreRadius_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumMassDistributionEnzoHydrostatic` hot halo mass distribution class.
    !!}
    implicit none
    type (circumgalacticMediumMassDistributionEnzoHydrostatic)                        :: self
    class(circumgalacticMediumTemperatureProfileClass        ), intent(in   ), target :: circumgalacticMediumTemperatureProfile_
    class(circumgalacticMediumCoreRadiusClass                ), intent(in   ), target :: circumgalacticMediumCoreRadius_
    !![
    <constructorAssign variables="*circumgalacticMediumTemperatureProfile_, *circumgalacticMediumCoreRadius_"/>
    !!]

    return
  end function enzoHydrostaticConstructorInternal

  subroutine enzoHydrostaticDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumMassDistributionEnzoHydrostatic` hot halo mass distribution class.
    !!}
    implicit none
    type(circumgalacticMediumMassDistributionEnzoHydrostatic), intent(inout) :: self

    !![
    <objectDestructor name="self%circumgalacticMediumTemperatureProfile_"/>
    <objectDestructor name="self%circumgalacticMediumCoreRadius_"        />
    !!]
    return
  end subroutine enzoHydrostaticDestructor

  function enzoHydrostaticGet(self,node,weightBy,weightIndex,untruncated) result(massDistribution_)
    !!{RST
    Return the Enzo hydrostatic hot halo mass distribution for the given ``node``.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentCGM           , treeNode
    use :: Galactic_Structure_Options, only : componentTypeCGM           , massTypeGaseous, weightByMass
    use :: Mass_Distributions        , only : massDistributionEnzoHydrostatic
    implicit none
    class           (massDistributionClass                              ), pointer                 :: massDistribution_
    class           (circumgalacticMediumMassDistributionEnzoHydrostatic), intent(inout)           :: self
    type            (treeNode                                           ), intent(inout)           :: node
    type            (enumerationWeightByType                            ), intent(in   ), optional :: weightBy
    integer                                                              , intent(in   ), optional :: weightIndex
    logical                                                              , intent(in   ), optional :: untruncated
    class           (nodeComponentCGM                  )                 , pointer                 :: CGM
    double precision                                                                               :: radiusScale      , radiusOuter, &
         &                                                                                            mass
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
    ! Create the mass distribution.
    allocate(massDistributionEnzoHydrostatic :: massDistribution_)
    select type(massDistribution_)
    type is (massDistributionEnzoHydrostatic)
       !![
       <referenceConstruct object="massDistribution_">
	 <constructor>
           massDistributionEnzoHydrostatic(                                             &amp;
             &amp;                     mass                 =     mass                , &amp;
             &amp;                     radiusOuter          =     radiusOuter         , &amp;
             &amp;                     radiusScale          =     radiusScale         , &amp;
             &amp;                     truncateAtOuterRadius=.not.untruncated_        , &amp;
             &amp;                     componentType        =     componentTypeCGM, &amp;
             &amp;                     massType             =     massTypeGaseous       &amp;
             &amp;                    )
	 </constructor>
       </referenceConstruct>
       !!]
    end select
    return
  end function enzoHydrostaticGet
