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
An implementation of the hot halo mass distribution class which uses the model of :cite:t:`patej_simple_2015`.
!!}

  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOClass

  !![
  <circumgalacticMediumMassDistribution name="circumgalacticMediumMassDistributionPatejLoeb2015" docformat="rst">
   <description>
   Provides an implementation of the hot halo mass distribution class using the circumgalactic medium model of :cite:t:`patej_simple_2015`, in which the gas density follows a power-law profile tied to the dark matter distribution. The density slope is controlled by ``[gamma]``, and the shock radius by ``[radiusShock]``.
   </description>
  </circumgalacticMediumMassDistribution>
  !!]
  type, extends(circumgalacticMediumMassDistributionClass) :: circumgalacticMediumMassDistributionPatejLoeb2015
     !!{RST
     An implementation of the hot halo mass distribution class which uses the model of :cite:t:`patej_simple_2015`.
     !!}
     private
     class           (darkMatterProfileDMOClass), pointer :: darkMatterProfileDMO_ => null()
     class           (darkMatterHaloScaleClass ), pointer :: darkMatterHaloScale_  => null()
     double precision                                     :: gamma                          , radiusShock
   contains
     final     ::        patejLoeb2015Destructor
     procedure :: get => patejLoeb2015Get
  end type circumgalacticMediumMassDistributionPatejLoeb2015

  interface circumgalacticMediumMassDistributionPatejLoeb2015
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumMassDistributionPatejLoeb2015` hot halo mass distribution class.
     !!}
     module procedure patejLoeb2015ConstructorParameters
     module procedure patejLoeb2015ConstructorInternal
  end interface circumgalacticMediumMassDistributionPatejLoeb2015

contains

  function patejLoeb2015ConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``patejLoeb2015`` hot halo mass distribution class.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumMassDistributionPatejLoeb2015)                :: self
    type            (inputParameters                                  ), intent(inout) :: parameters
    class           (darkMatterProfileDMOClass                        ), pointer       :: darkMatterProfileDMO_
    class           (darkMatterHaloScaleClass                         ), pointer       :: darkMatterHaloScale_
    double precision                                                                   :: gamma               , radiusShock

    !![
    <inputParameter docformat="rst">
      <name>gamma</name>
      <defaultValue>1.15d0</defaultValue>
      <description>
      The parameter :math:`\Gamma` in the :cite:t:`patej_simple_2015` hot halo gas mass distribution model.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusShock</name>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The shock radius, :math:`s`, (in units of the halo virial radius) in the :cite:t:`patej_simple_2015` hot halo gas mass distribution model.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    !!]
    self=circumgalacticMediumMassDistributionPatejLoeb2015(gamma,radiusShock,darkMatterProfileDMO_,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterProfileDMO_"/>
    <objectDestructor name="darkMatterHaloScale_" />
    !!]
    return
  end function patejLoeb2015ConstructorParameters

  function patejLoeb2015ConstructorInternal(gamma,radiusShock,darkMatterProfileDMO_,darkMatterHaloScale_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumMassDistributionPatejLoeb2015` hot halo mass distribution class.
    !!}
    implicit none
    type            (circumgalacticMediumMassDistributionPatejLoeb2015)                        :: self
    double precision                                                   , intent(in   )         :: gamma                         , radiusShock
    class           (darkMatterProfileDMOClass                        ), intent(in   ), target :: darkMatterProfileDMO_
    class           (darkMatterHaloScaleClass                         ), intent(in   ), target :: darkMatterHaloScale_
    logical                                                            , save                  :: initialized           =.false.
    !![
    <constructorAssign variables="gamma, radiusShock, *darkMatterProfileDMO_, *darkMatterHaloScale_"/>
    !!]

    ! Check that required properties are gettable.
    if (.not.initialized) then
       !$omp critical(patejLoeb2015Initialized)
       if (.not.initialized) then
          !![
          <componentPropertyAssert class="CGM"               properties="mass outerRadius" require="gettable"/>
          <componentPropertyAssert class="darkMatterProfile" properties="scale"            require="gettable"/>
          !!]
          initialized=.true.
       end if
       !$omp end critical(patejLoeb2015Initialized)
    end if
    return
  end function patejLoeb2015ConstructorInternal

  subroutine patejLoeb2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumMassDistributionPatejLoeb2015` hot halo mass distribution class.
    !!}
    implicit none
    type(circumgalacticMediumMassDistributionPatejLoeb2015), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    <objectDestructor name="self%darkMatterHaloScale_" />
    !!]
    return
  end subroutine patejLoeb2015Destructor

  function patejLoeb2015Get(self,node,weightBy,weightIndex,untruncated) result(massDistribution_)
    !!{RST
    Return the :cite:t:`patej_simple_2015` hot halo mass distribution for the given ``node``.
    !!}
    use :: Mass_Distributions        , only : massDistributionPatejLoeb2015
    use :: Galacticus_Nodes          , only : nodeComponentCGM             , treeNode
    use :: Galactic_Structure_Options, only : componentTypeCGM             , massTypeGaseous, weightByMass
    implicit none
    class           (massDistributionClass                            ), pointer                 :: massDistribution_
    class           (circumgalacticMediumMassDistributionPatejLoeb2015), intent(inout)           :: self
    type            (treeNode                                         ), intent(inout)           :: node
    type            (enumerationWeightByType                          ), intent(in   ), optional :: weightBy
    integer                                                            , intent(in   ), optional :: weightIndex
    logical                                                            , intent(in   ), optional :: untruncated
    class           (nodeComponentCGM                    )             , pointer                 :: CGM
    class           (massDistributionClass               )             , pointer                 :: massDistributionDMO
    double precision                                                                             :: radiusOuter        , mass, &
         &                                                                                          radiusShock
    !![
    <optionalArgument name="weightBy"    defaultsTo="weightByMass"/>
    <optionalArgument name="untruncated" defaultsTo=".false."     />
    !!]

    ! Assume a null distribution by default.
    massDistribution_ => null()
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Get properties of the hot halo.
    CGM         => node%CGM        ()
    radiusOuter =  CGM %outerRadius()
    mass        =  CGM %mass       ()
    ! For an untruncated profile only the shape is required, so normalize an empty hot halo to unit mass.
    if (untruncated_ .and. mass <= 0.0d0) mass=1.0d0
    ! If outer radius is non-positive return a null profile.
    if (radiusOuter <= 0.0d0 .or. mass <= 0.0d0) return
    radiusShock         =  +self                      %radiusShock        &
         &                 *self%darkMatterHaloScale_ %radiusVirial(node)
    massDistributionDMO =>  self%darkMatterProfileDMO_%get         (node)
     ! Create the mass distribution.
    allocate(massDistributionPatejLoeb2015 :: massDistribution_)
    select type(massDistribution_)
    type is (massDistributionPatejLoeb2015)
       !![
       <referenceConstruct object="massDistribution_">
	 <constructor>
           massDistributionPatejLoeb2015(                                            &amp;
             &amp;                       mass             =     mass               , &amp;
             &amp;                       gamma            =self%gamma              , &amp;
	     &amp;                       radiusShock      =     radiusShock        , &amp;
             &amp;                       radiusOuter      =     radiusOuter        , &amp;
             &amp;                       massDistribution_=     massDistributionDMO, &amp;
             &amp;                       componentType    =     componentTypeCGM   , &amp;
             &amp;                       massType         =     massTypeGaseous      &amp;
             &amp;                      )
	 </constructor>
       </referenceConstruct>
       <objectDestructor name="massDistributionDMO"/>
       !!]
    end select
    return
  end function patejLoeb2015Get
