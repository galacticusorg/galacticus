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

  !+    Contributions to this file made by: Yu Zhao, Andrew Benson, Claude.

  !!{RST
  Implementation of a satellite dynamical friction class which uses the model of :cite:t:`lancaster_dynamical_2020` for the Coulomb logarithm.
  !!}  

  use :: Cosmology_Parameters, only : cosmologyParametersClass

  !![
  <satelliteDynamicalFriction name="satelliteDynamicalFrictionLancaster2020" docformat="rst">
   <description>
   A satellite dynamical friction class which computes the Coulomb logarithm following the prescription of
   :cite:t:`lancaster_dynamical_2020`.  The Coulomb logarithm is evaluated as :math:`\ln\Lambda`, with :math:`\Lambda =
   r_\mathrm{orbital}/l_{90}`, where :math:`l_{90}=\mathrm{G}M_\mathrm{sat}/v_\mathrm{orbital}^2` is the impact parameter for an
   encounter causing a 90-degree deflection. Following :cite:t:`lancaster_dynamical_2020`, only impact parameters greater than
   :math:`l_{90}` contribute, so :math:`\ln\Lambda` is set to zero for :math:`\Lambda &lt; 1`. The
   ``[velocityDistributionInHostPotential]`` parameter has the same meaning as for the
   :galacticus-class:`satelliteDynamicalFrictionChandrasekhar1943` class.
   </description>
  </satelliteDynamicalFriction>
  !!]
  type, extends(satelliteDynamicalFrictionChandrasekhar1943) :: satelliteDynamicalFrictionLancaster2020
     !!{RST
     Implementation of a satellite dynamical friction class which uses the model of :cite:t:`lancaster_dynamical_2020` for the Coulomb logarithm.
     !!}
     private
   contains
     procedure :: coulombLogarithm => lancaster2020CoulombLogarithm
  end type satelliteDynamicalFrictionLancaster2020

  interface satelliteDynamicalFrictionLancaster2020
     !!{RST
     Constructors for the lancaster2020 satellite dynamical friction class.
     !!}
     module procedure lancaster2020ConstructorParameters
     module procedure lancaster2020ConstructorInternal
  end interface satelliteDynamicalFrictionLancaster2020

contains

  function lancaster2020ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`satelliteDynamicalFrictionLancaster2020` satellite dynamical friction class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (satelliteDynamicalFrictionlancaster2020)                :: self
    type   (inputParameters                        ), intent(inout) :: parameters
    class  (dynamicalFrictionGaseousClass          ), pointer       :: dynamicalFrictionGaseous_
    logical                                                         :: velocityDistributionInHostPotential

    !![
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
    <objectBuilder class="dynamicalFrictionGaseous" name="dynamicalFrictionGaseous_" source="parameters"/>
    !!]
    self=satelliteDynamicalFrictionLancaster2020(velocityDistributionInHostPotential,dynamicalFrictionGaseous_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="dynamicalFrictionGaseous_"/>
    !!]
    return
  end function lancaster2020ConstructorParameters

  function lancaster2020ConstructorInternal(velocityDistributionInHostPotential,dynamicalFrictionGaseous_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`satelliteDynamicalFrictionLancaster2020` satellite dynamical friction class.
    !!}
    implicit none
    type   (satelliteDynamicalFrictionLancaster2020)                        :: self
    class  (dynamicalFrictionGaseousClass          ), intent(in   ), target :: dynamicalFrictionGaseous_
    logical                                         , intent(in   )         :: velocityDistributionInHostPotential
    !![
    <constructorAssign variables="velocityDistributionInHostPotential, *dynamicalFrictionGaseous_"/>
    !!]

    ! Set the fixed (and unused by this class) `logarithmCoulomb` of the parent class to an
    ! unphysical value.
    self%logarithmCoulomb=-huge(0.0d0)
    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position velocity" require="gettable"/>
    !!]
    return
  end function lancaster2020ConstructorInternal
  
  double precision function lancaster2020CoulombLogarithm(self,node) result(coulombLogarithm)
    !!{RST
    Evaluate the Coulomb logarithm for the :cite:t:`lancaster_dynamical_2020` dynamical friction model.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentSatellite        , treeNode
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Vectors                         , only : Vector_Magnitude
    implicit none
    class           (satelliteDynamicalFrictionLancaster2020), intent   (inout) :: self
    type            (treeNode                               ), intent   (inout) :: node
    class           (nodeComponentSatellite                 ), pointer          :: satellite
    double precision                                         , dimension(3    ) :: position     , velocity    
    double precision                                                            :: speedOrbital , radiusOrbital          , &
         &                                                                         massSatellite, impactParameter90Degree

    satellite               =>  node     %satellite (        )
    massSatellite           =   satellite%boundMass (        )
    position                =   satellite%position  (        )
    velocity                =   satellite%velocity  (        )
    radiusOrbital           =   Vector_Magnitude    (position)
    speedOrbital            =   Vector_Magnitude    (velocity)
    ! For zero speed the 90° deflection impact parameter is infinite, so Λ=1 and the Coulomb logarithm is zero. For zero mass the
    ! Coulomb logarithm diverges, but the drag (proportional to the mass) is zero, so return zero.
    if (speedOrbital <= 0.0d0 .or. massSatellite <= 0.0d0) then
       coulombLogarithm=0.0d0
       return
    end if
    impactParameter90Degree =  +gravitationalConstant_internal    &
         &                     *massSatellite                     &
         &                     /speedOrbital                  **2
    ! Only impact parameters greater than l₉₀ contribute, so the Coulomb logarithm is zero (not negative) if r_orbital<l₉₀.
    coulombLogarithm        =  +log(                              &
         &                          max(                          &
         &                              +1.0d0                  , &
         &                              +radiusOrbital            &
         &                              /impactParameter90Degree  &
         &                             )                          &
         &                         )
    return
  end function lancaster2020CoulombLogarithm
