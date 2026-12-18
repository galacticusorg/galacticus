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
An implementation of the CGM mass distribution class which uses the model of :cite:t:`ricotti_feedback_2000`.
!!}

  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass

  !![
  <circumgalacticMediumMassDistribution name="circumgalacticMediumMassDistributionRicotti2000" docformat="rst">
   <description>
   A CGM mass distribution class which adopts a spherically symmetric :math:`\beta`-profile density profile for the CGM with
   parameters selected using the fitting function of :cite:t:`ricotti_feedback_2000` who found these by solving for hydrostatic
   equilibrium in an :term:`NFW` density profile. Specifically, :math:`\beta = 0.9 b` where

   .. math::

      b = {2 c \over 9 \Gamma} \left[ \log(1+c) - {c\over 1+c}\right]^{-1},

   :math:`c` is the concentration parameter of the dark matter halo, and :math:`\Gamma` is the ratio of the gas temperature to
   the virial temperature as defined by :cite:t:`makino_x-ray_1998`, :math:`k T_\mathrm{vir} = \mu m_\mathrm{H} \mathrm{G}
   M_\mathrm{vir} / 3 r_\mathrm{vir}` (where :math:`M_\mathrm{vir}` and :math:`r_\mathrm{vir}` are the virial mass and radius of
   the halo, and :math:`\mu` is the mean atomic mass of the gas), from whose solution for isothermal gas in an :term:`NFW` halo
   this expression for :math:`b` is taken. :math:`\Gamma` is assumed to be unity, as by :cite:t:`ricotti_feedback_2000` (who
   describe it as the ratio of virial to gas temperatures, but use it as above). Note that this virial temperature is
   :math:`2/3` of that used elsewhere in Galacticus, :math:`k T_\mathrm{vir} = \mu m_\mathrm{H} \mathrm{G} M_\mathrm{vir} / 2
   r_\mathrm{vir}`. The core radius is :math:`r_\mathrm{core} = 0.22 r_\mathrm{s}` where
   :math:`r_\mathrm{s}` is the scale radius of the dark matter profile. The profile is normalized such that the current mass in
   the hot gas profile is contained within the outer radius of the CGM, :math:`r_\mathrm{hot, outer}`.
   </description>
  </circumgalacticMediumMassDistribution>
  !!]
  type, extends(circumgalacticMediumMassDistributionBetaProfile) :: circumgalacticMediumMassDistributionRicotti2000
     !!{RST
     An implementation of the CGM mass distribution class which uses the model of :cite:t:`ricotti_feedback_2000`.
     !!}
     private
     class(darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::        ricotti2000Destructor
     procedure :: get => ricotti2000Get
  end type circumgalacticMediumMassDistributionRicotti2000

  interface circumgalacticMediumMassDistributionRicotti2000
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumMassDistributionRicotti2000` CGM mass distribution class.
     !!}
     module procedure ricotti2000ConstructorParameters
     module procedure ricotti2000ConstructorInternal
  end interface circumgalacticMediumMassDistributionRicotti2000

contains

  function ricotti2000ConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``ricotti2000`` CGM mass distribution class.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumMassDistributionRicotti2000)                :: self
    type (inputParameters                                ), intent(inout) :: parameters
    class(darkMatterHaloScaleClass                       ), pointer       :: darkMatterHaloScale_

    !![
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    !!]
    self=circumgalacticMediumMassDistributionRicotti2000(darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function ricotti2000ConstructorParameters

  function ricotti2000ConstructorInternal(darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumMassDistributionRicotti2000` CGM mass distribution class.
    !!}
    implicit none
    type   (circumgalacticMediumMassDistributionRicotti2000)                        :: self
    class  (darkMatterHaloScaleClass                       ), intent(in   ), target :: darkMatterHaloScale_
    logical                                                 , save                  :: initialized         =.false.
    !![
    <constructorAssign variables="*darkMatterHaloScale_"/>
    !!]

    if (.not.initialized) then
       !$omp critical(ricotti2000Initialized)
       if (.not.initialized) then
          ! Check that required properties are gettable.
          !![
          <componentPropertyAssert class="CGM"               properties="mass outerRadius" require="gettable"/>
          <componentPropertyAssert class="darkMatterProfile" properties="scale"            require="gettable"/>
          !!]
          ! Record that implementation is now initialized.
          initialized=.true.
       end if
       !$omp end critical(ricotti2000Initialized)
    end if
    ! Set the value of β. This is arbitrary as it will be computed as needed, but avoids compiler complaints that this
    ! constructor is not initialized
    self%beta=-1.0d0
    return
  end function ricotti2000ConstructorInternal

  subroutine ricotti2000Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumMassDistributionRicotti2000` CGM mass distribution class.
    !!}
    implicit none
    type(circumgalacticMediumMassDistributionRicotti2000), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine ricotti2000Destructor

  function ricotti2000Get(self,node,weightBy,weightIndex,untruncated) result(massDistribution_)
    !!{RST
    Return the ``ricotti2000`` CGM mass distribution for the given ``node``.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentCGM   , nodeComponentDarkMatterProfile
    use :: Galactic_Structure_Options, only : componentTypeCGMHot, massTypeGaseous               , weightByMass
    implicit none
    class           (massDistributionClass                          ), pointer                 :: massDistribution_
    class           (circumgalacticMediumMassDistributionRicotti2000), intent(inout)           :: self
    type            (treeNode                                       ), intent(inout)           :: node
    type            (enumerationWeightByType                        ), intent(in   ), optional :: weightBy
    integer                                                          , intent(in   ), optional :: weightIndex
    logical                                                          , intent(in   ), optional :: untruncated
    class           (nodeComponentCGM                  )             , pointer                 :: CGM
    class           (nodeComponentDarkMatterProfile    )             , pointer                 :: darkMatterProfile
    double precision                                                 , parameter               :: gasToVirialTemperatureMakinoRatio=1.0d0
    double precision                                                                           :: mass                             , radiusOuter  , &
         &                                                                                        radiusScale                      , radiusVirial , &
         &                                                                                        radiusCore                       , concentration, &
         &                                                                                        b                                , beta
    !![
    <optionalArgument name="weightBy"    defaultsTo="weightByMass" />
    <optionalArgument name="untruncated" defaultsTo=".false."      />
    !!]

    ! Assume a null distribution by default.
    massDistribution_ => null()
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Compute parameters of the profile.
    CGM               =>  node                        %CGM              (    )
    darkMatterProfile =>  node                        %darkMatterProfile(    )
    radiusOuter       =   CGM                         %outerRadius      (    )
    mass              =   CGM                         %mass             (    )
    ! For an untruncated profile only the shape is required, so normalize an empty CGM to unit mass.
    if (untruncated_ .and. mass <= 0.0d0) mass=1.0d0
    ! If outer radius is non-positive return a null profile.
    if (radiusOuter <= 0.0d0 .or. mass <= 0.0d0) return
    radiusScale       =           darkMatterProfile   %scale            (    )
    radiusVirial      =   self   %darkMatterHaloScale_%radiusVirial     (node)
    concentration     =  +radiusVirial                  &
         &               /radiusScale
    b                 =  +(                                   &
         &                 +2.0d0                             &
         &                 *concentration                     &
         &                 /9.0d0                             &
         &                 /gasToVirialTemperatureMakinoRatio &
         &                )                                   &
         &               /(                                   &
         &                 +log(1.0d0+concentration)          &
         &                 -          concentration           &
         &                 /(                                 &
         &                   +1.0d0                           &
         &                   +concentration                   &
         &                  )                                 &
         &                )
    beta              =  +0.90d0      &
         &               *b
    radiusCore        =  +0.22d0      &
         &               *radiusScale
    ! Construct the mass distribution.
    allocate(massDistributionBetaProfile :: massDistribution_)
    select type(massDistribution_)
    type is (massDistributionBetaProfile)
       !![
       <referenceConstruct object="massDistribution_">
	 <constructor>
           massDistributionBetaProfile(                                                &amp;
             &amp;                     beta                 =     beta               , &amp;
             &amp;                     radiusCore           =     radiusCore         , &amp;
             &amp;                     mass                 =     mass               , &amp;
             &amp;                     radiusOuter          =     radiusOuter        , &amp;
             &amp;                     truncateAtOuterRadius=.not.untruncated_       , &amp;
             &amp;                     componentType        =     componentTypeCGMHot, &amp;
             &amp;                     massType             =     massTypeGaseous      &amp;
             &amp;                    )
	 </constructor>
       </referenceConstruct>
       !!]
    end select
    return
  end function ricotti2000Get
