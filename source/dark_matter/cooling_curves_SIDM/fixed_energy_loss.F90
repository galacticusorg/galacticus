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
  Implements a fixed energy loss cooling curve for self-interacting dark matter.
  !!}

  !![
  <coolingCurveSIDM name="coolingCurveSIDMFixedEnergyLoss" docformat="rst">
   <description>
   A cooling curve for self-interacting dark matter in which each dissipative collision with a center-of-momentum kinetic
   energy above a threshold, :math:`E_\mathrm{loss}`, radiates away that fixed energy, as arises in two-state dark sectors
   with a mass splitting. The thermally averaged shape function is (eqn. 17 of :cite:t:`roy_cooling_2026`)

   .. math::

      g(x) = x^{-2} \left(1+x^{-2}\right) \exp\left(-x^{-2}\right),

   with :math:`v_\mathrm{loss}=\sqrt{E_\mathrm{loss}/m_\chi}` (``[velocityLoss]``). At high velocities :math:`\Lambda \propto v`.
   The effective dissipative cross section per unit mass, :math:`\sigma_{m,\mathrm{diss}}`, is given by
   ``[crossSectionDissipative]``. This is the fiducial model to which the collapse-time framework of
   :cite:t:`roy_cooling_2026` is calibrated.
   </description>
  </coolingCurveSIDM>
  !!]
  type, extends(coolingCurveSIDMClass) :: coolingCurveSIDMFixedEnergyLoss
     !!{RST
     A fixed energy loss cooling curve for self-interacting dark matter.
     !!}
     private
     double precision :: crossSectionDissipative_, velocityLoss_
   contains
     procedure :: crossSectionDissipative => fixedEnergyLossCrossSectionDissipative
     procedure :: velocityLoss            => fixedEnergyLossVelocityLoss
     procedure :: functionShape           => fixedEnergyLossFunctionShape
  end type coolingCurveSIDMFixedEnergyLoss

  interface coolingCurveSIDMFixedEnergyLoss
     !!{RST
     Constructors for the :galacticus-class:`coolingCurveSIDMFixedEnergyLoss` cooling curve class.
     !!}
     module procedure fixedEnergyLossConstructorParameters
     module procedure fixedEnergyLossConstructorInternal
  end interface coolingCurveSIDMFixedEnergyLoss

  ! Largest value of 1/x² for which the exponential cutoff of the shape function is evaluated; above this it is zero to double precision.
  double precision, parameter :: fixedEnergyLossExponentMaximum=700.0d0

contains

  function fixedEnergyLossConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`coolingCurveSIDMFixedEnergyLoss` cooling curve class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (coolingCurveSIDMFixedEnergyLoss)                :: self
    type            (inputParameters                ), intent(inout) :: parameters
    double precision                                                 :: crossSectionDissipative, velocityLoss

    !![
    <inputParameter docformat="rst">
      <name>crossSectionDissipative</name>
      <source>parameters</source>
      <description>
      The effective dissipative cross section per unit mass, :math:`\sigma_{m,\mathrm{diss}}`, in units of cm\ :math:`^2` g\ :math:`^{-1}`.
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
    self=coolingCurveSIDMFixedEnergyLoss(crossSectionDissipative,velocityLoss)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function fixedEnergyLossConstructorParameters

  function fixedEnergyLossConstructorInternal(crossSectionDissipative,velocityLoss) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`coolingCurveSIDMFixedEnergyLoss` cooling curve class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (coolingCurveSIDMFixedEnergyLoss)                :: self
    double precision                                 , intent(in   ) :: crossSectionDissipative, velocityLoss

    if (crossSectionDissipative <  0.0d0) call Error_Report('the dissipative cross section must be non-negative'//{introspection:location})
    if (velocityLoss            <= 0.0d0) call Error_Report('the cutoff velocity must be positive'              //{introspection:location})
    self%crossSectionDissipative_=crossSectionDissipative
    self%velocityLoss_           =velocityLoss
    return
  end function fixedEnergyLossConstructorInternal

  double precision function fixedEnergyLossCrossSectionDissipative(self)
    !!{RST
    Return the effective dissipative cross section per unit mass, in units of cm\ :math:`^2` g\ :math:`^{-1}`.
    !!}
    implicit none
    class(coolingCurveSIDMFixedEnergyLoss), intent(inout) :: self

    fixedEnergyLossCrossSectionDissipative=self%crossSectionDissipative_
    return
  end function fixedEnergyLossCrossSectionDissipative

  double precision function fixedEnergyLossVelocityLoss(self)
    !!{RST
    Return the cutoff velocity of the cooling curve, in units of km s\ :math:`^{-1}`.
    !!}
    implicit none
    class(coolingCurveSIDMFixedEnergyLoss), intent(inout) :: self

    fixedEnergyLossVelocityLoss=self%velocityLoss_
    return
  end function fixedEnergyLossVelocityLoss

  double precision function fixedEnergyLossFunctionShape(self,x)
    !!{RST
    Return the shape function, :math:`g(x)=x^{-2}(1+x^{-2})\exp(-x^{-2})`, of the fixed energy loss cooling curve.
    !!}
    implicit none
    class           (coolingCurveSIDMFixedEnergyLoss), intent(inout) :: self
    double precision                                 , intent(in   ) :: x
    double precision                                                 :: xInverseSquared
    !$GLC attributes unused :: self

    ! For small x the cutoff is exponentially small. Return zero there, which also avoids division by zero at x=0.
    if (x <= 1.0d0/sqrt(fixedEnergyLossExponentMaximum)) then
       fixedEnergyLossFunctionShape=0.0d0
    else
       xInverseSquared             =1.0d0/x**2
       fixedEnergyLossFunctionShape=xInverseSquared*(1.0d0+xInverseSquared)*exp(-xInverseSquared)
    end if
    return
  end function fixedEnergyLossFunctionShape
