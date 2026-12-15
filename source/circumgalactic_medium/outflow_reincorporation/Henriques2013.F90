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
An implementation of the CGM outflow reincorporation class which implements the reincorporation model of eq. 6 of
:cite:t:`henriques_simulations_2013`.
!!}

  use :: Cosmology_Functions    , only : cosmologyFunctions , cosmologyFunctionsClass
  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScale, darkMatterHaloScaleClass

  !![
  <circumgalacticMediumOutflowReincorporation name="circumgalacticMediumOutflowReincorporationHenriques2013" docformat="rst">
   <description>
   An implementation of the CGM outflow reincorporation class which implements the reincorporation model of eq. 6 of
   :cite:t:`henriques_simulations_2013`. (Their adopted model, eq. 7, in which the reincorporation time scales inversely with
   halo mass, is not implemented here.) Specifically, outflowed gas is returned at a rate:

   .. math::

      \dot{M}_\mathrm{return} = \gamma (1+z)^{-\delta_1} \left({V_\mathrm{vir}\over 200\hbox{km/s}}\right)^{\delta_2} {M_\mathrm{outflowed} \over \tau_\mathrm{dyn}},

   where :math:`\gamma=`\ ``[gamma]``, :math:`\delta_1=`\ ``[delta1]``, :math:`\delta_2=`\ ``[delta2]``, :math:`V_\mathrm{vir}` is
   the virial velocity of the halo, and :math:`\tau_\mathrm{dyn}=r_\mathrm{vir}/V_\mathrm{vir}` is the dynamical time of the halo
   (both from the :galacticus-class:`darkMatterHaloScaleClass`, and so dependent on the adopted virial density contrast). These
   choices differ from those of :cite:t:`henriques_simulations_2013`, who use :math:`\tau_\mathrm{dyn}=0.1/H(z)` (equal to
   :math:`r_\mathrm{vir}/V_\mathrm{vir}` only for a density contrast of 200 relative to the critical density) and do not state a
   velocity normalization for eq. 6. Any such differences are absorbed into :math:`\gamma`.
   </description>
  </circumgalacticMediumOutflowReincorporation>
  !!]
  type, extends(circumgalacticMediumOutflowReincorporationClass) :: circumgalacticMediumOutflowReincorporationHenriques2013
     !!{RST
     An implementation of the CGM outflow reincorporation class which implements the reincorporation model of eq. 6 of
     :cite:t:`henriques_simulations_2013`.
     !!}
     private
     double precision                                    :: gamma                         , delta1, &
          &                                                 delta2
     class           (cosmologyFunctionsClass ), pointer :: cosmologyFunctions_  => null()
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
   contains
     final     ::         henriques2013Destructor
     procedure :: rate => henriques2013Rate
  end type circumgalacticMediumOutflowReincorporationHenriques2013

  interface circumgalacticMediumOutflowReincorporationHenriques2013
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumOutflowReincorporationHenriques2013` CGM outflow reincorporation
     class.
     !!}
     module procedure henriques2013ConstructorParameters
     module procedure henriques2013ConstructorInternal
  end interface circumgalacticMediumOutflowReincorporationHenriques2013

contains

  function henriques2013ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumOutflowReincorporationHenriques2013` CGM outflow reincorporation
    class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumOutflowReincorporationHenriques2013)                :: self
    type            (inputParameters                                        ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass                                ), pointer       :: cosmologyFunctions_
    class           (darkMatterHaloScaleClass                               ), pointer       :: darkMatterHaloScale_
    double precision                                                                         :: gamma               , delta1, &
          &                                                                                     delta2

    !![
    <inputParameter docformat="rst">
      <name>gamma</name>
      <defaultValue>5.0d0</defaultValue>
      <description>
      The dimensionless parameter :math:`\gamma` which multiplies the rate at which reheated mass is returned to the hot phase.
      This is a free parameter: :cite:t:`henriques_simulations_2013` give no value for it for their eq. 6, and the default is
      not taken from their work.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>delta1</name>
      <defaultValue>2.40d0</defaultValue>
      <defaultSource>
      :cite:t:`henriques_simulations_2013`
      </defaultSource>
      <description>
      The exponent of the :math:`(1+z)` term, :math:`\delta_1`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>delta2</name>
      <defaultValue>3.07d0</defaultValue>
      <defaultSource>
      :cite:t:`henriques_simulations_2013`
      </defaultSource>
      <description>
      The exponent of the :math:`V_\mathrm{vir}` term, :math:`\delta_2`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    !!]
    self=circumgalacticMediumOutflowReincorporationHenriques2013(gamma,delta1,delta2,cosmologyFunctions_,darkMatterHaloScale_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_" />
    <objectDestructor name="darkMatterHaloScale_"/>
    !!]
    return
  end function henriques2013ConstructorParameters

  function henriques2013ConstructorInternal(gamma,delta1,delta2,cosmologyFunctions_,darkMatterHaloScale_) result(self)
    !!{RST
    Default constructor for the ``henriques2013`` CGM outflow reincorporation class.
    !!}
    implicit none
    type            (circumgalacticMediumOutflowReincorporationHenriques2013)                        :: self
    double precision                                                         , intent(in   )         :: gamma               , delta1, &
          &                                                                                             delta2
    class           (cosmologyFunctionsClass                                ), intent(in   ), target :: cosmologyFunctions_
    class           (darkMatterHaloScaleClass                               ), intent(in   ), target :: darkMatterHaloScale_
    !![
    <constructorAssign variables="gamma, delta1, delta2, *cosmologyFunctions_, *darkMatterHaloScale_"/>
    !!]

    return
  end function henriques2013ConstructorInternal

  subroutine henriques2013Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumOutflowReincorporationHenriques2013` CGM outflow reincorporation class.
    !!}
    implicit none
    type(circumgalacticMediumOutflowReincorporationHenriques2013), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_" />
    <objectDestructor name="self%darkMatterHaloScale_"/>
    !!]
    return
  end subroutine henriques2013Destructor

  double precision function henriques2013Rate(self,node)
    !!{RST
    Return the rate of mass reincorporation for outflowed gas in the CGM.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, nodeComponentCGM, treeNode
    implicit none
    class           (circumgalacticMediumOutflowReincorporationHenriques2013), intent(inout) :: self
    type            (treeNode                                               ), intent(inout) :: node
    class           (nodeComponentBasic                                     ), pointer       :: basic
    class           (nodeComponentCGM                                       ), pointer       :: CGM
    double precision                                                         , parameter     :: velocityNormalization=200.0d0 ! km/s.

    basic             =>    node%basic                                      (            )
    CGM               =>    node%CGM                                        (            )
    henriques2013Rate =  +  CGM %outflowedMass                              (            )             &
         &               *  self%gamma                                                                 &
         &               *  self%cosmologyFunctions_ %expansionFactor      (basic%time())**self%delta1 &
         &               *(                                                                            &
         &                 +self%darkMatterHaloScale_%velocityVirial       (node        )              &
         &                 /                          velocityNormalization                            &
         &                )                                                              **self%delta2 &
         &               /  self%darkMatterHaloScale_%timescaleDynamical   (node        )
    return
  end function henriques2013Rate
