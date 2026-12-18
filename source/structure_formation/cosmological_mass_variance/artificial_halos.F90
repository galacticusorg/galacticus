!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023, 2024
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
  An implementation of cosmological density field mass variance which adds variance to mimic that associated with the formation of artificial halos.
  !!}
  use :: Cosmology_Functions, only : cosmologyFunctionsClass
  use :: Linear_Growth      , only : linearGrowthClass

  !![
  <cosmologicalMassVariance name="cosmologicalMassVarianceArtificialHalos" docformat="rst">
   <description>
   The mass variance of cosmological density fields is computed by adding to the variance of another class to mimic that associated with the formation of artificial halos. Specifically,

   .. math::

      \sigma^2(M,t) \rightarrow \sigma^2(M,t) + \left(\frac{M}{M_0}\right)^\alpha D^{2\beta}(t),

   where :math:`M_0=`\ ``[massZeroPoint]`` (the mass at which the variance due to artificial halos is 1 at :math:`z=0`),
   :math:`\alpha=`\ ``[exponentMass]``, :math:`\beta=`\ ``[exponentGrowthFactor]``.
   </description>
  </cosmologicalMassVariance>
  !!]
  type, extends(cosmologicalMassVarianceClass) :: cosmologicalMassVarianceArtificialHalos
     !!{RST
     A cosmological mass variance class that adds variance due to artificial halos to the variance from another class.
     !!}
     private
     class           (cosmologicalMassVarianceClass), pointer :: cosmologicalMassVariance_ => null()
     class           (cosmologyFunctionsClass      ), pointer :: cosmologyFunctions_       => null()
     class           (linearGrowthClass            ), pointer :: linearGrowth_             => null()
     double precision                                         :: massZeroPoint                      , exponentMass, &
          &                                                      exponentGrowthFactor
   contains
     final     ::                                        artificialHalosDestructor
     procedure :: sigma8                              => artificialHalosSigma8
     procedure :: rootVariance                        => artificialHalosRootVariance
     procedure :: rootVarianceLogarithmicGradient     => artificialHalosRootVarianceLogarithmicGradient
     procedure :: rootVarianceLogarithmicGradientTime => artificialHalosRootVarianceLogarithmicGradientTime
     procedure :: rootVarianceAndLogarithmicGradient  => artificialHalosRootVarianceAndLogarithmicGradient
     procedure :: mass                                => artificialHalosMass   
     procedure :: growthIsMassDependent               => artificialHalosGrowthIsMassDependent
  end type cosmologicalMassVarianceArtificialHalos

  interface cosmologicalMassVarianceArtificialHalos
     !!{RST
     Constructors for the ``artificialHalos`` cosmological mass variance class.
     !!}
     module procedure artificialHalosConstructorParameters
     module procedure artificialHalosConstructorInternal
  end interface cosmologicalMassVarianceArtificialHalos

  ! Module-scope variables used in root finding.
  class           (cosmologicalMassVarianceClass), pointer :: artificialHalosCosmologicalMassVariance_
  double precision                                         :: artificialHalosMassZeroPoint            , artificialHalosExponentMass   , &
       &                                                      artificialHalosVarianceNormalization    , artificialHalosVarianceTarget , &
       &                                                      artificialHalosTime
  !$omp threadprivate(artificialHalosCosmologicalMassVariance_,artificialHalosMassZeroPoint,artificialHalosExponentMass,artificialHalosVarianceNormalization,artificialHalosVarianceTarget,artificialHalosTime)

contains

  function artificialHalosConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the ``artificialHalos`` cosmological mass variance class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (cosmologicalMassVarianceArtificialHalos)                :: self
    type            (inputParameters                        ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass                ), pointer       :: cosmologyFunctions_
    class           (cosmologicalMassVarianceClass          ), pointer       :: cosmologicalMassVariance_
    class           (linearGrowthClass                      ), pointer       :: linearGrowth_
    double precision                                                         :: exponentGrowthFactor     , massZeroPoint, &
         &                                                                      exponentMass
    
    !![
    <inputParameter docformat="rst">
      <name>massZeroPoint</name>
      <source>parameters</source>
      <description>
      The mass, :math:`M_0`, in the artificial halo variance model.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentMass</name>
      <source>parameters</source>
      <description>
      The exponent of mass, :math:`\alpha`, in the artificial halo variance model.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentGrowthFactor</name>
      <source>parameters</source>
      <description>
      The exponent of growth factor, :math:`\beta`, in the artificial halo variance model.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <objectBuilder class="cosmologicalMassVariance" name="cosmologicalMassVariance_" source="parameters"/>
    <objectBuilder class="linearGrowth"             name="linearGrowth_"             source="parameters"/>
    !!]
    self=cosmologicalMassVarianceArtificialHalos(massZeroPoint,exponentMass,exponentGrowthFactor,cosmologicalMassVariance_,cosmologyFunctions_,linearGrowth_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologicalMassVariance_"/>
    <objectDestructor name="cosmologyFunctions_"      />
    <objectDestructor name="linearGrowth_"            />
    !!]    
    return
  end function artificialHalosConstructorParameters

  function artificialHalosConstructorInternal(massZeroPoint,exponentMass,exponentGrowthFactor,cosmologicalMassVariance_,cosmologyFunctions_,linearGrowth_) result(self)
    !!{RST
    Internal constructor for the ``artificialHalos`` cosmological mass variance class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (cosmologicalMassVarianceArtificialHalos)                        :: self
    class           (cosmologicalMassVarianceClass          ), intent(in   ), target :: cosmologicalMassVariance_
    class           (cosmologyFunctionsClass                ), intent(in   ), target :: cosmologyFunctions_
    class           (linearGrowthClass                      ), intent(in   ), target :: linearGrowth_
    double precision                                         , intent(in   )         :: exponentGrowthFactor     , massZeroPoint, &
         &                                                                              exponentMass
    !![
    <constructorAssign variables="massZeroPoint, exponentMass, exponentGrowthFactor, *cosmologicalMassVariance_, *cosmologyFunctions_, *linearGrowth_"/>
    !!]

    ! Validate parameters.
    if (massZeroPoint <= 0.0d0) call Error_Report('[massZeroPoint] must be positive'//{introspection:location})
    return
  end function artificialHalosConstructorInternal

  subroutine artificialHalosDestructor(self)
    !!{RST
    Destructor for the ``artificialHalos`` cosmological mass variance class.
    !!}
    implicit none
    type   (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologicalMassVariance_"/>
    <objectDestructor name="self%linearGrowth_"            />
    <objectDestructor name="self%cosmologyFunctions_"      />
    !!]
    return
  end subroutine artificialHalosDestructor

  double precision function artificialHalosSigma8(self)
    !!{RST
    Return the value of :math:`\sigma_8`. This is left unchanged by the presence of artificial halo.
    !!}
    implicit none
    class(cosmologicalMassVarianceArtificialHalos), intent(inout) :: self

    artificialHalosSigma8=self%cosmologicalMassVariance_%sigma8()
    return
  end function artificialHalosSigma8

  double precision function artificialHalosRootVariance(self,mass,time)
    !!{RST
    Return the root-variance of the cosmological density field in a spherical region containing the given  mass on average.
    !!}
    implicit none
    class           (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self
    double precision                                         , intent(in   ) :: mass, time

    artificialHalosRootVariance=+sqrt(                                                                                           &
         &                            +self%cosmologicalMassVariance_%rootVariance(mass,time)** 2                                &
         &                            +(                                                                                         &
         &                              +     mass                                                                               &
         &                              /self%massZeroPoint                                                                      &
         &                             )**self%exponentMass                                                                      &
         &                            *self%linearGrowth_            %value       (     time)**(2.0d0*self%exponentGrowthFactor) &
         &                            )
    return
  end function artificialHalosRootVariance

  double precision function artificialHalosRootVarianceLogarithmicGradient(self,mass,time)
    !!{RST
    Return the logarithmic gradient with respect to mass of the root-variance of the cosmological density field in a spherical region containing the given ``mass`` on average.
    !!}
    implicit none
    class           (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self
    double precision                                         , intent(in   ) :: mass            , time
    double precision                                                         :: varianceOriginal, varianceArtificial

    varianceOriginal                              =+self%cosmologicalMassVariance_%rootVariance(mass,time)** 2
    varianceArtificial                            =+(                                                                                         &
         &                                           +     mass                                                                               &
         &                                           /self%massZeroPoint                                                                      &
         &                                          )**self%exponentMass                                                                      &
         &                                         *self%linearGrowth_            %value       (     time)**(2.0d0*self%exponentGrowthFactor)
    artificialHalosRootVarianceLogarithmicGradient=+(                                                                                                    &
         &                                           +varianceOriginal  *self%cosmologicalMassVariance_%rootVarianceLogarithmicGradient(mass,time)       &
         &                                           +varianceArtificial*self%exponentMass                                                        /2.0d0 &
         &                                          )                                                                                                    &
         &                                         /(                                                                                                    &
         &                                           +varianceOriginal                                                                                   &
         &                                           +varianceArtificial                                                                                 &
         &                                          )
    return
  end function artificialHalosRootVarianceLogarithmicGradient

  double precision function artificialHalosRootVarianceLogarithmicGradientTime(self,mass,time)
    !!{RST
    Return the logarithmic gradient with respect to time of the root-variance of the cosmological density field in a spherical region containing the given ``mass`` on average.
    !!}
    implicit none
    class           (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self
    double precision                                         , intent(in   ) :: mass            , time
    double precision                                                         :: varianceOriginal, varianceArtificial

    varianceOriginal                              =+self%cosmologicalMassVariance_%rootVariance(mass,time)** 2
    varianceArtificial                            =+(                                                                                         &
         &                                           +     mass                                                                               &
         &                                           /self%massZeroPoint                                                                      &
         &                                          )**self%exponentMass                                                                      &
         &                                         *self%linearGrowth_            %value       (     time)**(2.0d0*self%exponentGrowthFactor)
    artificialHalosRootVarianceLogarithmicGradientTime=+(                                                                                                                                              &
         &                                               +varianceOriginal  *self%cosmologicalMassVariance_%rootVarianceLogarithmicGradientTime (mass,                                          time)  &
         &                                               +varianceArtificial*self%exponentGrowthFactor                                                                                                 &
         &                                                                  *self%linearGrowth_            %logarithmicDerivativeExpansionFactor(                                               time)  &
         &                                               *                   self%cosmologyFunctions_      %expansionRate                       (     self%cosmologyFunctions_ %expansionFactor(time)) &
         &                                               *                                                                                                                                      time   &
         &                                              )                                                                                                                                              &
         &                                             /(                                                                                                                                              &
         &                                               +varianceOriginal                                                                                                                             &
         &                                               +varianceArtificial                                                                                                                           &
         &                                              )
   return
  end function artificialHalosRootVarianceLogarithmicGradientTime

  subroutine artificialHalosRootVarianceAndLogarithmicGradient(self,mass,time,rootVariance,rootVarianceLogarithmicGradient)
    !!{RST
    Return the value and logarithmic gradient with respect to mass of the root-variance of the cosmological density field in a spherical region containing the given ``mass`` on average.
    !!}
    implicit none
    class           (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self
    double precision                                         , intent(in   ) :: mass            , time
    double precision                                         , intent(  out) :: rootVariance    , rootVarianceLogarithmicGradient
    double precision                                                         :: varianceOriginal, varianceArtificial

    call self%cosmologicalMassVariance_%rootVarianceAndLogarithmicGradient(mass,time,rootVariance,rootVarianceLogarithmicGradient)
    varianceOriginal              =+rootVariance**2
    varianceArtificial            =+(                                                                                         &
         &                           +     mass                                                                               &
         &                           /self%massZeroPoint                                                                      &
         &                          )**self%exponentMass                                                                      &
         &                         *self%linearGrowth_            %value       (     time)**(2.0d0*self%exponentGrowthFactor)
    rootVarianceLogarithmicGradient=+(                                                                                                    &
         &                            +varianceOriginal  *rootVarianceLogarithmicGradient                                                 &
         &                            +varianceArtificial*self%exponentMass                                                        /2.0d0 &
         &                           )                                                                                                    &
         &                          /(                                                                                                    &
         &                            +varianceOriginal                                                                                   &
         &                            +varianceArtificial                                                                                 &
         &                           )
    rootVariance                   =+sqrt(                    &
         &                                +varianceOriginal   &
         &                                +varianceArtificial &
         &                               )
    return
  end subroutine artificialHalosRootVarianceAndLogarithmicGradient

  double precision function artificialHalosMass(self,rootVariance,time)
    !!{RST
    Return the mass corresponding to the given root-variance of the cosmological density field. For :math:`\alpha<0` both the
    variance of the wrapped class and the artificial term decrease with mass, so the total variance decreases monotonically with
    mass, and the mass is found by solving

    .. math::

       \sigma^2_\mathrm{wrapped}(M,t) + \left(\frac{M}{M_0}\right)^\alpha D^{2\beta}(t) = \sigma^2

    in :math:`\log M`. The artificial term alone equals :math:`\sigma^2` at :math:`M_\mathrm{a} = M_0 [\sigma^2/D^{2\beta}(t)]^{1/\alpha}`,
    where the total variance is therefore at least :math:`\sigma^2`. The root so lies at masses no lower than :math:`M_\mathrm{a}`,
    and is bracketed by expanding upward from there. The wrapped class' own ``mass`` method is not used to bracket the root, as it
    may clamp its result to the range of a tabulation.
    !!}
    use :: Error      , only : Error_Report
    use :: Root_Finder, only : rangeExpandAdditive, rangeExpandSignExpectNegative, rangeExpandSignExpectPositive, rootFinder
    implicit none
    class           (cosmologicalMassVarianceArtificialHalos), intent(inout) :: self
    double precision                                         , intent(in   ) :: rootVariance             , time
    type            (rootFinder                             )                :: finder
    double precision                                                         :: massArtificialLogarithmic

    if (self%exponentMass >= 0.0d0)                                                                                                               &
         & call Error_Report('the mass is defined only for `exponentMass` < 0, for which σ(M) decreases monotonically'//{introspection:location})
    if (rootVariance      <= 0.0d0)                                                                                                               &
         & call Error_Report('the mass is defined only for positive root variance (σ(M) reaches zero only as M → ∞)' //{introspection:location})
    artificialHalosCosmologicalMassVariance_ =>  self%cosmologicalMassVariance_
    artificialHalosMassZeroPoint             =   self%massZeroPoint
    artificialHalosExponentMass              =   self%exponentMass
    artificialHalosVarianceNormalization     =   self%linearGrowth_%value(time)**(2.0d0*self%exponentGrowthFactor)
    artificialHalosVarianceTarget            =   rootVariance**2
    artificialHalosTime                      =   time
    massArtificialLogarithmic                =  +log(self%massZeroPoint                                                ) &
         &                                      +log(artificialHalosVarianceTarget/artificialHalosVarianceNormalization) &
         &                                      /self%exponentMass
    finder                                   =   rootFinder(                                                             &
         &                                                  rootFunction                 =artificialHalosMassRoot      , &
         &                                                  rangeExpandUpward            =+1.0d0                       , &
         &                                                  rangeExpandDownward          =-1.0d0                       , &
         &                                                  rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative, &
         &                                                  rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &
         &                                                  rangeExpandType              =rangeExpandAdditive          , &
         &                                                  toleranceAbsolute            =1.0d-6                       , &
         &                                                  toleranceRelative            =1.0d-9                         &
         &                                                )
    artificialHalosMass=exp(finder%find(rootRange=[massArtificialLogarithmic,massArtificialLogarithmic+1.0d0]))
    return
  end function artificialHalosMass

  double precision function artificialHalosMassRoot(massLogarithmic)
    !!{RST
    Root function used in finding the mass corresponding to a given root-variance.
    !!}
    implicit none
    double precision, intent(in   ) :: massLogarithmic
    double precision                :: mass

    mass                   =+exp(massLogarithmic)
    artificialHalosMassRoot=+artificialHalosCosmologicalMassVariance_%rootVariance(mass,artificialHalosTime)**2 &
         &                  +(                                                                                  &
         &                    +mass                                                                             &
         &                    /artificialHalosMassZeroPoint                                                     &
         &                   )**artificialHalosExponentMass                                                     &
         &                  *artificialHalosVarianceNormalization                                               &
         &                  -artificialHalosVarianceTarget
    return
  end function artificialHalosMassRoot

  logical function artificialHalosGrowthIsMassDependent(self)
    !!{RST
    Return true if the growth rate of the variance is mass-dependent. The artificial term grows as :math:`D^{2\beta}(t)`, while the
    variance of the decorated class (if its own growth is not mass-dependent) grows as :math:`D^2(t)`. As the two terms depend
    differently on mass, the growth of their sum is mass-dependent unless :math:`\beta=1`.
    !!}
    implicit none
    class(cosmologicalMassVarianceArtificialHalos), intent(inout) :: self

    artificialHalosGrowthIsMassDependent=     self%cosmologicalMassVariance_%growthIsMassDependent()        &
         &                               .or.                                                               &
         &                                    self                          %exponentGrowthFactor  /= 1.0d0
    return
  end function artificialHalosGrowthIsMassDependent
