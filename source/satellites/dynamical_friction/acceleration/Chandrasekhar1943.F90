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

  !+ Contributions to this file made by:  Anthony Pullen, Andrew Benson, Claude.

  !!{RST
  Implementation of a satellite dynamical friction class which uses the model of :cite:t:`chandrasekhar_dynamical_1943`.
  !!}

  use :: Dark_Matter_Halo_Scales             , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO            , only : darkMatterProfileDMOClass
  use :: Satellite_Dynamical_Friction_Gaseous, only : dynamicalFrictionGaseousClass

  !![
  <satelliteDynamicalFriction name="satelliteDynamicalFrictionChandrasekhar1943" docformat="rst">
   <description>
   A satellite dynamical friction class which uses the :cite:t:`chandrasekhar_dynamical_1943` formula to compute the acceleration of a satellite at radius :math:`r` from the center of the host due to dynamical friction:

   .. math::

      \mathbf{a}_{DF} = -\frac{4\pi \mathrm{G}^2M_\mathrm{sat}\rho_\mathrm{host}(r)}{v_\mathrm{sat}^3}\ln
      \Lambda\left[\mathrm{erf}(x)-\frac{2x}{\sqrt{\pi}}\exp(-x^2)\right]\mathbf{v}_\mathrm{sat},

   where :math:`M_\mathrm{sat}` and :math:`\mathbf{v}_\mathrm{sat}` are the satellite's mass and velocity, respectively, :math:`v_\mathrm{sat}=|\mathbf{v}_\mathrm{sat}|`, :math:`\rho_\mathrm{host}(r)` is the host's density profile, :math:`\ln\Lambda=`\ ``[logarithmCoulomb]`` is the Coulomb logarithm, and :math:`x\equiv v_\mathrm{sat}/\sqrt{2}\sigma(r)`, where :math:`\sigma(r)` is the local one-dimensional velocity dispersion of the host component at radius :math:`r`, given by the kinematics distribution of that component.

   The particles of each component of the host are in equilibrium in the potential of the whole host. If
   ``[velocityDistributionInHostPotential]`` is true, the velocity distribution of each component is computed in that potential.
   For a spherical component this requires a numerical solution of the Jeans equation, which is expensive: it can slow a galaxy
   formation model by more than an order of magnitude. If ``[velocityDistributionInHostPotential]`` is false
   (the default), each component's velocity distribution is instead computed as if that component were self-gravitating. This
   underestimates the velocity dispersion of each spherical component, and so overestimates the friction it exerts, most
   strongly at small radii where several components contribute comparably to the potential.

   For a disk component the option selects the rotation curve from which the disk's kinematics are computed: that of the whole
   host if ``[velocityDistributionInHostPotential]`` is true, or that of the disk alone if it is false. This rotation curve sets
   the bulk rotation velocity of the disk (relative to which the satellite's velocity is measured), and the circular and
   epicyclic frequencies, :math:`\Omega` and :math:`\kappa`. These in turn set the in-plane velocity dispersions: the radial
   dispersion is normalized so that the Toomre :math:`Q` parameter is 1.5 at the disk's half-mass radius (so
   :math:`\sigma_R\propto\Sigma/\kappa` there), and the azimuthal dispersion is :math:`\sigma_\phi=\sigma_R\kappa/2\Omega`. The vertical
   dispersion is set by the disk's own surface density and scale height in either case. For a gaseous disk only the bulk
   rotation velocity depends on the option. Disk kinematics are computed directly in both cases, so for a disk this option
   requires no solution of the Jeans equation and adds little cost.

   The acceleration is summed over the components of the host. For collisional (gaseous) components, such as the hot halo,
   the factor :math:`\ln\Lambda[\mathrm{erf}(x)-2x\exp(-x^2)/\sqrt{\pi}]` is replaced by the dimensionless drag force,
   :math:`\mathcal{I}(\mathcal{M},\ln\Lambda)`, for a gaseous medium given by a
   :galacticus-class:`dynamicalFrictionGaseousClass` object, where :math:`\mathcal{M}=v_\mathrm{sat}/c_\mathrm{s}` is the Mach
   number of the satellite relative to the sound speed, :math:`c_\mathrm{s}`, of the gas.
   </description>
  </satelliteDynamicalFriction>
  !!]
  type, extends(satelliteDynamicalFrictionClass) :: satelliteDynamicalFrictionChandrasekhar1943
     !!{RST
     Implementation of a satellite dynamical friction class which uses the model of :cite:t:`chandrasekhar_dynamical_1943`.
     !!}
     private
     class           (darkMatterHaloScaleClass     ), pointer :: darkMatterHaloScale_                => null()
     class           (darkMatterProfileDMOClass    ), pointer :: darkMatterProfileDMO_               => null()
     class           (dynamicalFrictionGaseousClass), pointer :: dynamicalFrictionGaseous_           => null()
     double precision                                         :: logarithmCoulomb
     logical                                                  :: velocityDistributionInHostPotential =  .false.
   contains
     !![
     <methods docformat="rst">
       <method description="Compute the Coulomb logarithm, :math:`\log \Lambda`, appearing in the :cite:t:`chandrasekhar_dynamical_1943` dynamical friction equation." method="coulombLogarithm" />
     </methods>
     !!]
     final     ::                     chandrasekhar1943Destructor
     procedure :: acceleration     => chandrasekhar1943Acceleration
     procedure :: coulombLogarithm => chandrasekhar1943CoulombLogarithm
  end type satelliteDynamicalFrictionChandrasekhar1943

  interface satelliteDynamicalFrictionChandrasekhar1943
     !!{RST
     Constructors for the chandrasekhar1943 satellite dynamical friction class.
     !!}
     module procedure chandrasekhar1943ConstructorParameters
     module procedure chandrasekhar1943ConstructorInternal
  end interface satelliteDynamicalFrictionChandrasekhar1943

contains

  function chandrasekhar1943ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`satelliteDynamicalFrictionChandrasekhar1943` satellite dynamical friction class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (satelliteDynamicalFrictionChandrasekhar1943)                :: self
    type            (inputParameters                            ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                   ), pointer       :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass                  ), pointer       :: darkMatterProfileDMO_
    class           (dynamicalFrictionGaseousClass              ), pointer       :: dynamicalFrictionGaseous_
    double precision                                                             :: logarithmCoulomb
    logical                                                                      :: velocityDistributionInHostPotential

    !![
    <inputParameter docformat="rst">
      <name>logarithmCoulomb</name>
      <defaultValue>2.0d0</defaultValue>
      <description>
      The Coulomb logarithm, :math:`\ln \Lambda`, appearing in the :cite:t:`chandrasekhar_dynamical_1943` formulation of the acceleration due to dynamical friction.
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
    <objectBuilder class="darkMatterHaloScale"      name="darkMatterHaloScale_"      source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO"     name="darkMatterProfileDMO_"     source="parameters"/>
    <objectBuilder class="dynamicalFrictionGaseous" name="dynamicalFrictionGaseous_" source="parameters"/>
    !!]
    self=satelliteDynamicalFrictionChandrasekhar1943(logarithmCoulomb,velocityDistributionInHostPotential,darkMatterHaloScale_,darkMatterProfileDMO_,dynamicalFrictionGaseous_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"     />
    <objectDestructor name="darkMatterProfileDMO_"    />
    <objectDestructor name="dynamicalFrictionGaseous_"/>
    !!]
    return
  end function chandrasekhar1943ConstructorParameters

  function chandrasekhar1943ConstructorInternal(logarithmCoulomb,velocityDistributionInHostPotential,darkMatterHaloScale_,darkMatterProfileDMO_,dynamicalFrictionGaseous_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`satelliteDynamicalFrictionChandrasekhar1943` satellite dynamical friction class.
    !!}
    implicit none
    type            (satelliteDynamicalFrictionChandrasekhar1943)                        :: self
    class           (darkMatterHaloScaleClass                   ), intent(in   ), target :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass                  ), intent(in   ), target :: darkMatterProfileDMO_
    class           (dynamicalFrictionGaseousClass              ), intent(in   ), target :: dynamicalFrictionGaseous_
    double precision                                             , intent(in   )         :: logarithmCoulomb
    logical                                                      , intent(in   )         :: velocityDistributionInHostPotential
    !![
    <constructorAssign variables="logarithmCoulomb, velocityDistributionInHostPotential, *darkMatterHaloScale_, *darkMatterProfileDMO_, *dynamicalFrictionGaseous_"/>
    !!]

    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position velocity" require="gettable"/>
    !!]
    return
  end function chandrasekhar1943ConstructorInternal

  subroutine chandrasekhar1943Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`satelliteDynamicalFrictionChandrasekhar1943` satellite dynamical friction class.
    !!}
    implicit none
    type(satelliteDynamicalFrictionChandrasekhar1943), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"     />
    <objectDestructor name="self%darkMatterProfileDMO_"    />
    <objectDestructor name="self%dynamicalFrictionGaseous_"/>
    !!]
    return
  end subroutine chandrasekhar1943Destructor

  function chandrasekhar1943Acceleration(self,node)
    !!{RST
    Return an acceleration for satellites due to dynamical friction using the formulation of :cite:t:`chandrasekhar_dynamical_1943`.
    !!}
    use :: Coordinates                     , only : coordinateCartesian      , assignment(=)
    use :: Error_Functions                 , only : Error_Function
    use :: Galactic_Structure_Options      , only : coordinateSystemCartesian, componentTypeDarkHalo         , componentTypeDarkMatterOnly, massTypeDark
    use :: Galacticus_Nodes                , only : nodeComponentSatellite   , nodeComponentBasic            , treeNode
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Numerical_Constants_Astronomical, only : gigaYear                 , gravitationalConstant_internal, megaParsec
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Prefixes    , only : kilo
    use :: Vectors                         , only : Vector_Magnitude
    implicit none
    double precision                                             , dimension(3)          :: chandrasekhar1943Acceleration
    double precision                                             , dimension(3)          :: chandrasekharIntegral
    class           (satelliteDynamicalFrictionChandrasekhar1943), intent(inout), target :: self
    type            (treeNode                                   ), intent(inout)         :: node
    class           (nodeComponentBasic                         ), pointer               :: basic
    class           (nodeComponentSatellite                     ), pointer               :: satellite
    type            (treeNode                                   ), pointer               :: nodeHost
    class           (massDistributionClass                      ), pointer               :: massDistribution_            , massDistributionHost_
    double precision                                                                     :: massSatellite
    type            (coordinateCartesian                        )                        :: position                     , velocity

    nodeHost                      =>  node     %mergesWith      ()
    basic                         =>  node     %basic           ()
    satellite                     =>  node     %satellite       ()
    massSatellite                 =   satellite%boundMass       ()
    position                      =   satellite%position        ()
    velocity                      =   satellite%velocity        ()
    ! Use the dark-matter-only mass distribution, which is normalized to the node's basic mass. This distribution supplies the
    ! enclosed mass in the extended-mass suppression factor of the Chandrasekhar integral, min(1,M(<r)/M), whose denominator is
    ! the satellite's bound mass - also a total mass. The default mass distribution is normalized to only the dark matter
    ! fraction of that mass, so the factor saturated at that fraction instead of at unity, suppressing the acceleration of every
    ! satellite by the baryon fraction regardless of how compact it was.
    massDistribution_             =>  node    %massDistribution(componentTypeDarkMatterOnly,massTypeDark)
    massDistributionHost_         =>  nodeHost%massDistribution(                                        )
    ! The Coulomb logarithm is passed into the Chandrasekhar integral since, for gaseous components, it does not appear as a
    ! simple multiplicative factor.
    chandrasekharIntegral         =   massDistributionHost_%chandrasekharIntegral(massDistributionHost_,massDistribution_,massSatellite,position,velocity,self%coulombLogarithm(node),self%dynamicalFrictionGaseous_,componentsEmbedded=self%velocityDistributionInHostPotential)
    chandrasekhar1943Acceleration =  +4.0d0                             &
            &                        *Pi                                &
            &                        *chandrasekharIntegral             &
            &                        *gravitationalConstant_internal**2 &
            &                        *massSatellite                     &
            &                        *kilo                              &
            &                        *gigaYear                          &
            &                        /megaParsec
    !![
    <objectDestructor name="massDistribution_"    />
    <objectDestructor name="massDistributionHost_"/>
    !!]
    return
  end function chandrasekhar1943Acceleration

  double precision function chandrasekhar1943CoulombLogarithm(self,node) result(coulombLogarithm)
    !!{RST
    Evaluate the Coulomb logarithm for the :cite:t:`chandrasekhar_dynamical_1943` dynamical friction model.
    !!}
    implicit none
    class(satelliteDynamicalFrictionChandrasekhar1943), intent(inout) :: self
    type (treeNode                                   ), intent(inout) :: node

    coulombLogarithm=self%logarithmCoulomb
    return
  end function chandrasekhar1943CoulombLogarithm
