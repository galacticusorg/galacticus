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

!!{RST
Implements a null operator on merger trees.
!!}

  !![
  <mergerTreeOperator name="mergerTreeOperatorNull" docformat="rst">
   <description>
   A merger tree operator which does nothing: every operation leaves the tree unchanged.
   </description>
  </mergerTreeOperator>
  !!]
  type, extends(mergerTreeOperatorClass) :: mergerTreeOperatorNull
     !!{RST
     A null merger tree operator class.
     !!}
     private
   contains
  end type mergerTreeOperatorNull

  interface mergerTreeOperatorNull
     !!{RST
     Constructors for the null merger tree operator class.
     !!}
     module procedure nullConstructorParameters
  end interface mergerTreeOperatorNull

contains

  function nullConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the null merger tree operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type(mergerTreeOperatorNull)                :: self
    type(inputParameters       ), intent(inout) :: parameters

    self=mergerTreeOperatorNull()
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function nullConstructorParameters
