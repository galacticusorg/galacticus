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
  Implementation of a cooling rate class which modifies another cooling rate by cutting off cooling side branches.
  !!}


  !![
  <coolingRate name="coolingRateMainBranchOnly" docformat="rst">
   <description>
   Wraps a :galacticus-class:`coolingRateClass` object and suppresses cooling in side branches of the merger tree, restricting gas cooling to the main progenitor branch only for studies of main branch evolution.
   </description>
  </coolingRate>
  !!]
  type, extends(coolingRateClass) :: coolingRateMainBranchOnly
     !!{RST
     Implementation of cooling rate class which modifies another cooling rate by cutting off cooling in side branches.
     !!}
     private
     class(coolingRateClass), pointer :: coolingRate_ => null()
   contains
     final     ::         mainBranchOnlyDestructor
     procedure :: rate => mainBranchOnlyRate
  end type coolingRateMainBranchOnly

  interface coolingRateMainBranchOnly
     !!{RST
     Constructors for the main branch only cooling rate class.
     !!}
     module procedure mainBranchOnlyConstructorParameters
     module procedure mainBranchOnlyConstructorInternal
  end interface coolingRateMainBranchOnly

contains

  function mainBranchOnlyConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the main branch only cooling rate class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (coolingRateMainBranchOnly)                :: self
    type (inputParameters          ), intent(inout) :: parameters
    class(coolingRateClass         ), pointer       :: coolingRate_

    !![
    <objectBuilder class="coolingRate" name="coolingRate_" source="parameters"/>
    !!]
    self=coolingRateMainBranchOnly(coolingRate_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="coolingRate_"/>
    !!]
    return
  end function mainBranchOnlyConstructorParameters

  function mainBranchOnlyConstructorInternal(coolingRate_) result(self)
    !!{RST
    Internal constructor for the main branch only cooling rate class.
    !!}
    type (coolingRateMainBranchOnly)                        :: self
    class(coolingRateClass         ), intent(in   ), target :: coolingRate_

    !![
    <constructorAssign variables="*coolingRate_"/>
    !!]
    return
  end function mainBranchOnlyConstructorInternal

  subroutine mainBranchOnlyDestructor(self)
    !!{RST
    Destructor for the main branch only cooling rate class.
    !!}
    implicit none
    type(coolingRateMainBranchOnly), intent(inout) :: self

    !![
    <objectDestructor name="self%coolingRate_"/>
    !!]
    return
  end subroutine mainBranchOnlyDestructor

  double precision function mainBranchOnlyRate(self,node)
    !!{RST
    Returns the cooling rate (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`) in the hot atmosphere for a model in which this rate is cut off in side branches.
    !!}
    implicit none
    class(coolingRateMainBranchOnly), intent(inout) :: self
    type (treeNode                 ), intent(inout) :: node

    if (node%isOnMainBranch()) then
       mainBranchOnlyRate=self%coolingRate_%rate(node)
    else
       mainBranchOnlyRate=0.0d0
    end if
    return
  end function mainBranchOnlyRate

