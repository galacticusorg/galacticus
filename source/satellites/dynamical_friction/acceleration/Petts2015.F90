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
  Implementation of a satellite dynamical friction class which uses the model of :cite:t:`petts_semi-analytic_2015` for the Coulomb logarithm.
  !!}

  use :: Cosmology_Parameters, only : cosmologyParametersClass

  !![
  <satelliteDynamicalFriction name="satelliteDynamicalFrictionPetts2015" docformat="rst">
   <description>
   A satellite dynamical friction class which computes the Coulomb logarithm following the model of
   :cite:t:`petts_semi-analytic_2015`. The minimum impact parameter is taken to be :math:`b_\mathrm{min} =
   \max(r_{1/2,\mathrm{sat}}, G M_\mathrm{sat} / v_\mathrm{orbital}^2)`, where :math:`r_{1/2,\mathrm{sat}}` is the half-mass
   radius of the dark matter component of the satellite, and the maximum is :math:`b_\mathrm{max} = r_\mathrm{orbital}/|\gamma|`
   for :math:`|\gamma| &gt; 1`, or :math:`r_\mathrm{orbital}` otherwise. Here :math:`\gamma` is the logarithmic density slope at
   the satellite position. As an approximation, it is that of the dark matter only profile of the host halo (as given by the
   ``darkMatterProfileDMO`` object): any baryonic components of the host, and the response of the dark matter to them, are
   ignored. The Coulomb logarithm is evaluated as :math:`\frac{1}{2}\ln(1+\Lambda^2)`, where
   :math:`\Lambda=b_\mathrm{max}/b_\mathrm{min}`, unless the ``[logarithmCoulombApproximate]`` parameter is true, in which case
   its large-:math:`\Lambda` approximation, :math:`\ln\Lambda`, is used instead (set to zero for :math:`\Lambda &lt; 1`, the form
   used by :cite:t:`petts_semi-analytic_2015`). The ``[velocityDistributionInHostPotential]`` parameter has the same meaning as
   for the :galacticus-class:`satelliteDynamicalFrictionChandrasekhar1943` class.
   </description>
  </satelliteDynamicalFriction>
  !!]
  type, extends(satelliteDynamicalFrictionChandrasekhar1943) :: satelliteDynamicalFrictionPetts2015
     !!{RST
     Implementation of a satellite dynamical friction class which uses the model of :cite:t:`petts_semi-analytic_2015` for the Coulomb logarithm.
     !!}
     private
     class  (cosmologyParametersClass), pointer :: cosmologyParameters_        => null()
     logical                                    :: logarithmCoulombApproximate
   contains
     final     ::                     petts2015Destructor
     procedure :: coulombLogarithm => petts2015CoulombLogarithm
  end type satelliteDynamicalFrictionPetts2015

  interface satelliteDynamicalFrictionPetts2015
     !!{RST
     Constructors for the petts2015 satellite dynamical friction class.
     !!}
     module procedure petts2015ConstructorParameters
     module procedure petts2015ConstructorInternal
  end interface satelliteDynamicalFrictionPetts2015

contains

  function petts2015ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`satelliteDynamicalFrictionPetts2015` satellite dynamical friction class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (satelliteDynamicalFrictionPetts2015)                :: self
    type   (inputParameters                    ), intent(inout) :: parameters
    class  (darkMatterProfileDMOClass          ), pointer       :: darkMatterProfileDMO_
    class  (cosmologyParametersClass           ), pointer       :: cosmologyParameters_
    class  (dynamicalFrictionGaseousClass      ), pointer       :: dynamicalFrictionGaseous_
    logical                                                     :: logarithmCoulombApproximate, velocityDistributionInHostPotential

    !![
    <inputParameter docformat="rst">
      <name>logarithmCoulombApproximate</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, the Coulomb logarithm term is evaluated using the large-:math:`\Lambda` approximation, :math:`\log\Lambda`, for :math:`\Lambda \ge 1`, and set to zero otherwise (the form used by :cite:t:`petts_semi-analytic_2015`). Otherwise, it is evaluated as :math:`\frac{1}{2}\log(1+\Lambda^2)`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>velocityDistributionInHostPotential</name>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, the velocity distribution of each component of the host is computed in the potential of the whole host, in which
      its particles are in equilibrium. This requires a numerical solution of the Jeans equation for each spherical component, and
      so is expensive. If false, each component is treated as self-gravitating.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"      name="cosmologyParameters_"      source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO"     name="darkMatterProfileDMO_"     source="parameters"/>
    <objectBuilder class="dynamicalFrictionGaseous" name="dynamicalFrictionGaseous_" source="parameters"/>
    !!]
    self=satelliteDynamicalFrictionPetts2015(logarithmCoulombApproximate,velocityDistributionInHostPotential,cosmologyParameters_,darkMatterProfileDMO_,dynamicalFrictionGaseous_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterProfileDMO_"    />
    <objectDestructor name="cosmologyParameters_"     />
    <objectDestructor name="dynamicalFrictionGaseous_"/>
    !!]
    return
  end function petts2015ConstructorParameters

  function petts2015ConstructorInternal(logarithmCoulombApproximate,velocityDistributionInHostPotential,cosmologyParameters_,darkMatterProfileDMO_,dynamicalFrictionGaseous_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`satelliteDynamicalFrictionPetts2015` satellite dynamical friction class.
    !!}
    implicit none
    type   (satelliteDynamicalFrictionPetts2015)                        :: self
    class  (cosmologyParametersClass           ), intent(in   ), target :: cosmologyParameters_
    class  (darkMatterProfileDMOClass          ), intent(in   ), target :: darkMatterProfileDMO_
    class  (dynamicalFrictionGaseousClass      ), intent(in   ), target :: dynamicalFrictionGaseous_
    logical                                     , intent(in   )         :: logarithmCoulombApproximate, velocityDistributionInHostPotential
    !![
    <constructorAssign variables="logarithmCoulombApproximate, velocityDistributionInHostPotential, *cosmologyParameters_, *darkMatterProfileDMO_, *dynamicalFrictionGaseous_"/>
    !!]

    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position velocity" require="gettable"/>
    !!]
    return
  end function petts2015ConstructorInternal

  subroutine petts2015Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`satelliteDynamicalFrictionPetts2015` satellite dynamical friction class.
    !!}
    implicit none
    type(satelliteDynamicalFrictionPetts2015), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_" />
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine petts2015Destructor
  
  double precision function petts2015CoulombLogarithm(self,node) result(coulombLogarithm)
    !!{RST
    Evaluate the Coulomb logarithm for the :cite:t:`petts_semi-analytic_2015` dynamical friction model.
    !!}
    use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
    use :: Galacticus_Nodes                , only : nodeComponentBasic            , nodeComponentSatellite, treeNode
    use :: Galactic_Structure_Options      , only : componentTypeAll              , massTypeDark
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Vectors                         , only : Vector_Magnitude
    implicit none
    class           (satelliteDynamicalFrictionPetts2015), intent(inout) :: self
    type            (treeNode                           ), intent(inout) :: node
    class           (nodeComponentSatellite             ), pointer       :: satellite
    class           (nodeComponentBasic                 ), pointer       :: basic
    type            (treeNode                           ), pointer       :: nodeHost
    class           (massDistributionClass              ), pointer       :: massDistribution_
    double precision                                     , dimension(3)  :: position               , velocity    
    double precision                                                     :: speedOrbital           , radiusOrbital          , &
         &                                                                  impactParameterMinimum , impactParameterMaximum , &
         &                                                                  massSatellite          , densitySlopeLogarithmic, &
         &                                                                  radiusHalfMassSatellite, fractionDarkMatter     , &
         &                                                                  massHalfSatellite
    type            (coordinateSpherical                )                :: coordinates

    nodeHost                =>  node     %mergesWith(        )
    satellite               =>  node     %satellite (        )
    basic                   =>  node     %basic     (        )
    massSatellite           =   satellite%boundMass (        )
    position                =   satellite%position  (        )
    velocity                =   satellite%velocity  (        )
    radiusOrbital           =   Vector_Magnitude    (position )
    speedOrbital            =   Vector_Magnitude    (velocity )
    ! For zero speed the 90° deflection impact parameter (and so the minimum impact parameter) is infinite, so the Coulomb
    ! logarithm is zero.
    if (speedOrbital <= 0.0d0) then
       coulombLogarithm=0.0d0
       return
    end if
    fractionDarkMatter      =  +(                                          &
         &                        +self%cosmologyParameters_%OmegaMatter() &
         &                        -self%cosmologyParameters_%OmegaBaryon() &
         &                       )                                         &
         &                      /  self%cosmologyParameters_%OmegaMatter()
    massHalfSatellite       =  +0.50d0             &
         &                     *fractionDarkMatter &
         &                     *min(               &
         &                          massSatellite, &
         &                          basic%mass()   &
         &                         )
    massDistribution_       =>  node             %massDistribution   (componentType=componentTypeAll ,massType=massTypeDark)
    radiusHalfMassSatellite =   massDistribution_%radiusEnclosingMass(mass         =massHalfSatellite                      )
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    coordinates             =  [radiusOrbital,0.0d0,0.0d0]
    massDistribution_       =>     self             %darkMatterProfileDMO_%get                  (nodeHost                      )
    densitySlopeLogarithmic =  abs(massDistribution_                      %densityGradientRadial(coordinates,logarithmic=.true.))
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    ! Evaluate the minimum and maximum impact parameters.
    if (densitySlopeLogarithmic > 1.0d0) then
       impactParameterMaximum=radiusOrbital/densitySlopeLogarithmic
    else
       impactParameterMaximum=radiusOrbital
    end if
    impactParameterMinimum=max(radiusHalfMassSatellite,gravitationalConstant_internal*massSatellite/speedOrbital**2)
    ! Evaluate the Coulomb logarithm, using either the approximate (ln(Λ), floored at zero) or full (½ ln[1+Λ²]) expression.
    if (impactParameterMinimum <= 0.0d0) then
       coulombLogarithm=0.0d0
    else
       if (self%logarithmCoulombApproximate) then
          coulombLogarithm=      log(max(1.0d0, impactParameterMaximum/impactParameterMinimum)   )
       else
          coulombLogarithm=0.5d0*log(    1.0d0+(impactParameterMaximum/impactParameterMinimum)**2)
       end if
    end if
    return
  end function petts2015CoulombLogarithm
