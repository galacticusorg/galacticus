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
  Implements a dark fermion cooling curve for self-interacting dark matter.
  !!}

  !![
  <coolingCurveSIDM name="coolingCurveSIDMDarkFermion" docformat="rst">
   <description>
   A cooling curve for self-interacting dark matter consisting of a dark fermion coupled to a massive dark photon, in which
   dissipation occurs through dark bremsstrahlung, suppressed at temperatures below the dark photon mass. The thermally
   averaged shape function is (eqn. 22 of :cite:t:`roy_cooling_2026`)

   .. math::

      g(x) = \exp\left(-x^{-2}\right),

   so that at high velocities :math:`\Lambda \propto v^3`. In terms of the dark fine structure constant,
   :math:`\alpha_\chi`, and the dark matter and dark photon masses, :math:`m_\chi` and :math:`m_{A^\prime}`, the effective
   dissipative cross section per unit mass (``[crossSectionDissipative]``) is :math:`\sigma_{m,\mathrm{diss}}=8\alpha_\chi^3/m_\chi^3`
   and the cutoff velocity (``[velocityLoss]``) is :math:`v_\mathrm{loss}=(m_{A^\prime}/m_\chi)^{1/2}` (in natural units; eqns. 20
   and 21 of :cite:t:`roy_cooling_2026`).
   </description>
  </coolingCurveSIDM>
  !!]
  type, extends(coolingCurveSIDMClass) :: coolingCurveSIDMDarkFermion
     !!{RST
     A dark fermion cooling curve for self-interacting dark matter.
     !!}
     private
     double precision :: crossSectionDissipative_, velocityLoss_
   contains
     procedure :: crossSectionDissipative => darkFermionCrossSectionDissipative
     procedure :: velocityLoss            => darkFermionVelocityLoss
     procedure :: functionShape           => darkFermionFunctionShape
  end type coolingCurveSIDMDarkFermion

  interface coolingCurveSIDMDarkFermion
     !!{RST
     Constructors for the :galacticus-class:`coolingCurveSIDMDarkFermion` cooling curve class.
     !!}
     module procedure darkFermionConstructorParameters
     module procedure darkFermionConstructorInternal
  end interface coolingCurveSIDMDarkFermion

  ! Largest value of 1/x² for which the exponential cutoff of the shape function is evaluated; above this it is zero to double precision.
  double precision, parameter :: darkFermionExponentMaximum=700.0d0

contains

  function darkFermionConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`coolingCurveSIDMDarkFermion` cooling curve class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (coolingCurveSIDMDarkFermion)                :: self
    type            (inputParameters            ), intent(inout) :: parameters
    double precision                                             :: crossSectionDissipative, velocityLoss

    !![
    <inputParameter docformat="rst">
      <name>crossSectionDissipative</name>
      <source>parameters</source>
      <description>
      The effective dissipative cross section per unit mass, :math:`\sigma_{m,\mathrm{diss}}`, in units of cm\ :math:`^2` g\
      :math:`^{-1}`.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>velocityLoss</name>
      <source>parameters</source>
      <description>
      The cutoff velocity, :math:`v_\mathrm{loss}`, of the cooling curve, in units of km s\ :math:`^{-1}`.
      </description>
    </inputParameter>
    !!]
    self=coolingCurveSIDMDarkFermion(crossSectionDissipative,velocityLoss)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function darkFermionConstructorParameters

  function darkFermionConstructorInternal(crossSectionDissipative,velocityLoss) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`coolingCurveSIDMDarkFermion` cooling curve class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (coolingCurveSIDMDarkFermion)                :: self
    double precision                             , intent(in   ) :: crossSectionDissipative, velocityLoss

    if (crossSectionDissipative <  0.0d0) call Error_Report('the dissipative cross section must be non-negative'//{introspection:location})
    if (velocityLoss            <= 0.0d0) call Error_Report('the cutoff velocity must be positive'              //{introspection:location})
    self%crossSectionDissipative_=crossSectionDissipative
    self%velocityLoss_           =velocityLoss
    return
  end function darkFermionConstructorInternal

  double precision function darkFermionCrossSectionDissipative(self)
    !!{RST
    Return the effective dissipative cross section per unit mass, in units of cm\ :math:`^2` g\ :math:`^{-1}`.
    !!}
    implicit none
    class(coolingCurveSIDMDarkFermion), intent(inout) :: self

    darkFermionCrossSectionDissipative=self%crossSectionDissipative_
    return
  end function darkFermionCrossSectionDissipative

  double precision function darkFermionVelocityLoss(self)
    !!{RST
    Return the cutoff velocity of the cooling curve, in units of km s\ :math:`^{-1}`.
    !!}
    implicit none
    class(coolingCurveSIDMDarkFermion), intent(inout) :: self

    darkFermionVelocityLoss=self%velocityLoss_
    return
  end function darkFermionVelocityLoss

  double precision function darkFermionFunctionShape(self,x)
    !!{RST
    Return the shape function, :math:`g(x)=\exp(-x^{-2})`, of the dark fermion cooling curve.
    !!}
    implicit none
    class           (coolingCurveSIDMDarkFermion), intent(inout) :: self
    double precision                             , intent(in   ) :: x
    double precision                                             :: xInverseSquared
    !$GLC attributes unused :: self

    ! For small x the cutoff is exponentially small. Return zero there, which also avoids division by zero at x=0.
    if (x <= 1.0d0/sqrt(darkFermionExponentMaximum)) then
       darkFermionFunctionShape=0.0d0
    else
       xInverseSquared         =1.0d0/x**2
       darkFermionFunctionShape=exp(-xInverseSquared)
    end if
    return
  end function darkFermionFunctionShape
