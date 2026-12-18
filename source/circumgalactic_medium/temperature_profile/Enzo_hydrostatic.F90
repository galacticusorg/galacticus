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
An implementation of the CGM temperature class which uses the "hydrostatic" solution from the Enzo code.
!!}

  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOClass

  !![
  <circumgalacticMediumTemperatureProfile name="circumgalacticMediumTemperatureProfileEnzoHydrostatic" docformat="rst">
   <description>
   A CGM temperature profile class that implements the "hydrostatic" temperature profile available in the :term:`ENZO`
   code. Specifically,

   .. math::

      T(r) = \hbox{max}\left( {\mathrm{G} M(&lt;r) \mu m_\mathrm{H} \over 3 \mathrm{k_B} r} , T_\mathrm{min} \right),

   where :math:`M(&lt;r)` is the total mass enclosed within radius :math:`r`, :math:`\mu` is the primordial mean atomic mass, and
   :math:`T_\mathrm{min}=100` K is a temperature floor introduced so as to avoid the temperature reaching arbitrarily low values.
   </description>
  </circumgalacticMediumTemperatureProfile>
  !!]
  type, extends(circumgalacticMediumTemperatureProfileClass) :: circumgalacticMediumTemperatureProfileEnzoHydrostatic
     !!{RST
     An implementation of the CGM temperature profile class which uses the "hydrostatic" solution from the Enzo code.
     !!}
     private
     class(darkMatterProfileDMOClass), pointer :: darkMatterProfileDMO_ => null()
   contains
     final     ::        enzoHydrostaticDestructor
     procedure :: get => enzoHydrostaticGet
  end type circumgalacticMediumTemperatureProfileEnzoHydrostatic

  interface circumgalacticMediumTemperatureProfileEnzoHydrostatic
     !!{RST
     Constructors for the enzoHydrostatic CGM temperature profile class.
     !!}
     module procedure enzoHydrostaticConstructorParameters
     module procedure enzoHydrostaticConstructorInternal
  end interface circumgalacticMediumTemperatureProfileEnzoHydrostatic

contains

  function enzoHydrostaticConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumTemperatureProfileEnzoHydrostatic` CGM temperature profile class
    which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (circumgalacticMediumTemperatureProfileEnzoHydrostatic)                :: self
    type (inputParameters                                      ), intent(inout) :: parameters
    class(darkMatterProfileDMOClass                            ), pointer       :: darkMatterProfileDMO_

    !![
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=circumgalacticMediumTemperatureProfileEnzoHydrostatic(darkMatterProfileDMO_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function enzoHydrostaticConstructorParameters

  function enzoHydrostaticConstructorInternal(darkMatterProfileDMO_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumTemperatureProfileEnzoHydrostatic` CGM temperature profile
    class.
    !!}
    implicit none
    type (circumgalacticMediumTemperatureProfileEnzoHydrostatic)                        :: self
    class(darkMatterProfileDMOClass                            ), intent(in   ), target :: darkMatterProfileDMO_
    !![
    <constructorAssign variables="*darkMatterProfileDMO_"/>
    !!]

    return
  end function enzoHydrostaticConstructorInternal

  subroutine enzoHydrostaticDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumTemperatureProfileEnzoHydrostatic` CGM temperature profile class.
    !!}
    implicit none
    type(circumgalacticMediumTemperatureProfileEnzoHydrostatic), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine enzoHydrostaticDestructor

  function enzoHydrostaticGet(self,node) result(kinematicsDistribution_)
    !!{RST
    Return the hydrostatic CGM temperature distribution for the given ``node``.
    !!}
    use :: Mass_Distributions, only : massDistributionClass, kinematicsDistributionEnzoHydrostatic
    implicit none
    class(kinematicsDistributionClass                          ), pointer       :: kinematicsDistribution_
    class(circumgalacticMediumTemperatureProfileEnzoHydrostatic), intent(inout) :: self
    type (treeNode                                             ), intent(inout) :: node
    class(massDistributionClass                                ), pointer       :: massDistribution_
    
    ! Create a hydrostatic kinematics distribution.
    allocate(kinematicsDistributionEnzoHydrostatic :: kinematicsDistribution_)
    select type(kinematicsDistribution_)
    type is (kinematicsDistributionEnzoHydrostatic)
       massDistribution_ => self%darkMatterProfileDMO_%get(node)
       !![
       <referenceConstruct object="kinematicsDistribution_">
	 <constructor>
           kinematicsDistributionEnzoHydrostatic(massDistribution_=massDistribution_)
	 </constructor>
       </referenceConstruct>
       <objectDestructor name="massDistribution_"/>
       !!]
    end select
    return
  end function enzoHydrostaticGet
