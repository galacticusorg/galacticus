!! Copyright 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018,
!!           2019, 2020, 2021, 2022, 2023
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
Contains a module which implements a dark matter halo mass function class which modifies another mass function by multiplying it by a (possibly redshift-dependent) factor.
!!}

   use :: Cosmology_Functions, only : cosmologyFunctionsClass

  !![
  <haloMassFunction name="haloMassFunctionMultiplier" docformat="rst">
   <description>
   The halo mass function is computed by multiplying another halo mass function by a factor
   :math:`1+(m-1)(1+z)^\alpha`, where :math:`m=`\ ``[multiplier]`` and :math:`\alpha=`\ ``[exponentRedshift]``. The factor is
   therefore :math:`m` at :math:`z=0`, and is a constant, :math:`m`, at all redshifts if :math:`\alpha=0`.
   </description>
   <forwards object="massFunction_"/>
  </haloMassFunction>
  !!]
  type, extends(haloMassFunctionClass) :: haloMassFunctionMultiplier
     !!{RST
     A halo mass function class that modifies another mass function by multiplying it by a (possibly redshift-dependent) factor.
     !!}
     private
     double precision                                   :: multiplier                   , exponentRedshift
     class           (cosmologyFunctionsClass), pointer :: cosmologyFunctions_ => null()
     class           (haloMassFunctionClass  ), pointer :: massFunction_       => null()
   contains
     final     ::                                   multiplierDestructor
     procedure :: differential                   => multiplierDifferential
     procedure :: isCriticalOverdensityDependent => multiplierIsCriticalOverdensityDependent
     procedure :: integrated                     => multiplierIntegrated
  end type haloMassFunctionMultiplier

  interface haloMassFunctionMultiplier
     !!{RST
     Constructors for the ``multiplier`` halo mass function class.
     !!}
     module procedure multiplierConstructorParameters
     module procedure multiplierConstructorInternal
  end interface haloMassFunctionMultiplier

contains

  function multiplierConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the ``multiplier`` halo mass function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (haloMassFunctionMultiplier)                :: self
    type            (inputParameters           ), intent(inout) :: parameters
    class           (haloMassFunctionClass     ), pointer       :: massFunction_
    class           (cosmologyFunctionsClass   ), pointer       :: cosmologyFunctions_
    class           (cosmologyParametersClass  ), pointer       :: cosmologyParameters_
    double precision                                            :: multiplier          , exponentRedshift

    !![
    <inputParameter docformat="rst">
      <name>multiplier</name>
      <source>parameters</source>
      <description>
      The factor, :math:`m`, by which to multiply the halo mass function at :math:`z=0`. At other redshifts the multiplier is
      :math:`1+(m-1)(1+z)^\alpha`, where :math:`\alpha=`\ ``[exponentRedshift]``.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentRedshift</name>
      <source>parameters</source>
      <description>
      The exponent, :math:`\alpha`, of :math:`(1+z)` in the multiplier, :math:`1+(m-1)(1+z)^\alpha`, of the halo mass function, where
      :math:`m=`\ ``[multiplier]``. Set to zero for a constant multiplier.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    <objectBuilder class="cosmologyFunctions"  name="cosmologyFunctions_"  source="parameters"/>
    <objectBuilder class="haloMassFunction"    name="massFunction_"        source="parameters"/>
    !!]
    self=haloMassFunctionMultiplier(multiplier,exponentRedshift,massFunction_,cosmologyParameters_,cosmologyFunctions_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="massFunction_"       />
    <objectDestructor name="cosmologyParameters_"/>
    <objectDestructor name="cosmologyFunctions_" />
    !!]
    return
  end function multiplierConstructorParameters

  function multiplierConstructorInternal(multiplier,exponentRedshift,massFunction_,cosmologyParameters_,cosmologyFunctions_) result(self)
    !!{RST
    Internal constructor for the ``multiplier`` halo mass function class.
    !!}
    implicit none
    type            (haloMassFunctionMultiplier)                        :: self
    class           (haloMassFunctionClass     ), target, intent(in   ) :: massFunction_
    class           (cosmologyParametersClass  ), target, intent(in   ) :: cosmologyParameters_
    class           (cosmologyFunctionsClass   ), target, intent(in   ) :: cosmologyFunctions_
    double precision                                    , intent(in   ) :: multiplier          , exponentRedshift
    !![
    <constructorAssign variables="multiplier, exponentRedshift, *cosmologyParameters_, *cosmologyFunctions_, *massFunction_"/>
    !!]

    return
  end function multiplierConstructorInternal

  subroutine multiplierDestructor(self)
    !!{RST
    Destructor for the ``multiplier`` halo mass function class.
    !!}
    implicit none
    type(haloMassFunctionMultiplier), intent(inout) :: self

    !![
    <objectDestructor name="self%massFunction_"       />
    <objectDestructor name="self%cosmologyParameters_"/>
    <objectDestructor name="self%cosmologyFunctions_" />
    !!]
    return
  end subroutine multiplierDestructor

  double precision function multiplierDifferential(self,time,mass,node) result(massFunction)
    !!{RST
    Return the differential halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionMultiplier), intent(inout), target   :: self
    double precision                            , intent(in   )           :: time, mass
    type            (treeNode                  ), intent(inout), optional :: node

    massFunction=+(                                                                                   &
         &         +(                                                                                 &
         &           +self                    %multiplier                                             &
         &           -1.0d0                                                                           &
         &          )                                                                                 &
         &         /  self%cosmologyFunctions_%expansionFactor(time          )**self%exponentRedshift &
         &         +  1.0d0                                                                           &
         &        )                                                                                   &
         &       *    self%massFunction_      %differential   (time,mass,node)
    return
  end function multiplierDifferential

  logical function multiplierIsCriticalOverdensityDependent(self)
    !!{RST
    Return whether the differential halo mass function depends on the critical overdensity for
    collapse, by forwarding the query to the wrapped halo mass function.
    !!}
    implicit none
    class(haloMassFunctionMultiplier), intent(inout) :: self

    multiplierIsCriticalOverdensityDependent=self%massFunction_%isCriticalOverdensityDependent()
    return
  end function multiplierIsCriticalOverdensityDependent

  double precision function multiplierIntegrated(self,time,massLow,massHigh,node,status) result(massFunction)
    !!{RST
    Return the integrated halo mass function at the given time and mass.
    !!}
    implicit none
    class           (haloMassFunctionMultiplier), intent(inout), target           :: self
    double precision                            , intent(in   )                   :: time    , massLow, &
         &                                                                           massHigh
    type            (treeNode                  ), intent(inout), target, optional :: node 
    integer                                     , intent(  out)        , optional :: status

    massFunction=+(                                                                                   &
         &         +(                                                                                 &
         &           +self                    %multiplier                                             &
         &           -1.0d0                                                                           &
         &          )                                                                                 &
         &         /  self%cosmologyFunctions_%expansionFactor(time          )**self%exponentRedshift &
         &         +  1.0d0                                                                           &
         &        )                                                                                   &
         &       *self%massFunction_%integrated(time,massLow,massHigh,node,status)
    return
  end function multiplierIntegrated
  
