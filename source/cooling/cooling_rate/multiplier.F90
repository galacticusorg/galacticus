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
  Implementation of a cooling rate class which modifies another cooling rate by multiplying it by a constant factor.
  !!}


  !![
  <coolingRate name="coolingRateMultiplier" docformat="rst">
   <description>
   A cooling rate class which modifies the cooling rate from another class by multiplying it by a fixed constant factor specified via ``[multiplier]``. This allows a simple rescaling of any existing cooling rate model without altering its physical dependencies.
   </description>
  </coolingRate>
  !!]
  type, extends(coolingRateClass) :: coolingRateMultiplier
     !!{RST
     Implementation of cooling rate class which modifies another cooling rate by multiplying the rate by a fixed value.
     !!}
     private
     class           (coolingRateClass), pointer :: coolingRate_ => null()
     double precision                            :: multiplier
   contains
     final     ::         multiplierDestructor
     procedure :: rate => multiplierRate
  end type coolingRateMultiplier

  interface coolingRateMultiplier
     !!{RST
     Constructors for the multiplier cooling rate class.
     !!}
     module procedure multiplierConstructorParameters
     module procedure multiplierConstructorInternal
  end interface coolingRateMultiplier

contains

  function multiplierConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the multiplier cooling rate class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (coolingRateMultiplier)                :: self
    type            (inputParameters      ), intent(inout) :: parameters
    class           (coolingRateClass     ), pointer       :: coolingRate_
    double precision                                       :: multiplier

    !![
    <inputParameter docformat="rst">
     <name>multiplier</name>
     <source>parameters</source>
     <description>
     A constant multiplicative factor applied to cooling rates computed by the wrapped cooling rate object, allowing uniform
     rescaling of all cooling rates (e.g. to model suppressed or enhanced cooling).
     </description>
    </inputParameter>
    <objectBuilder class="coolingRate" name="coolingRate_" source="parameters"/>
    !!]
    self=coolingRateMultiplier(multiplier,coolingRate_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="coolingRate_"/>
    !!]
    return
  end function multiplierConstructorParameters

  function multiplierConstructorInternal(multiplier,coolingRate_) result(self)
    !!{RST
    Internal constructor for the multiplier cooling rate class.
    !!}
    type            (coolingRateMultiplier)                        :: self
    class           (coolingRateClass     ), intent(in   ), target :: coolingRate_
    double precision                       , intent(in   )         :: multiplier

    !![
    <constructorAssign variables="multiplier, *coolingRate_"/>
    !!]
    return
  end function multiplierConstructorInternal

  subroutine multiplierDestructor(self)
    !!{RST
    Destructor for the multiplier cooling rate class.
    !!}
    implicit none
    type(coolingRateMultiplier), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingRate_"/>
    !!]
    return
  end subroutine multiplierDestructor

  double precision function multiplierRate(self,node)
    !!{RST
    Returns the cooling rate (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`) in the hot atmosphere for a model in which this rate is multiplied by some fixed value.
    !!}
    implicit none
    class(coolingRateMultiplier), intent(inout) :: self
    type (treeNode             ), intent(inout) :: node

    multiplierRate=+self%multiplier              &
         &         *self%coolingRate_%rate(node)
    return
  end function multiplierRate

