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
Implements an output analysis property operator class which converts cosmic time to redshift.
!!}

  use :: Cosmology_Functions, only : cosmologyFunctionsClass

  !![
  <outputAnalysisPropertyOperator name="outputAnalysisPropertyOperatorRedshiftFromTime" docformat="rst">
   <description>
   An output analysis property operator class which converts a cosmic time (in Gyr) to the corresponding redshift, :math:`z(t)`,
   for example to bin halo formation times in redshift.
   </description>
  </outputAnalysisPropertyOperator>
  !!]
  type, extends(outputAnalysisPropertyOperatorClass) :: outputAnalysisPropertyOperatorRedshiftFromTime
     !!{RST
     An output analysis property operator class which converts cosmic time to redshift.
     !!}
     private
     class(cosmologyFunctionsClass), pointer :: cosmologyFunctions_ => null()
   contains
     final     ::            redshiftFromTimeDestructor
     procedure :: operate => redshiftFromTimeOperate
  end type outputAnalysisPropertyOperatorRedshiftFromTime

  interface outputAnalysisPropertyOperatorRedshiftFromTime
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisPropertyOperatorRedshiftFromTime` output analysis property operator class.
     !!}
     module procedure redshiftFromTimeConstructorParameters
     module procedure redshiftFromTimeConstructorInternal
  end interface outputAnalysisPropertyOperatorRedshiftFromTime

contains

  function redshiftFromTimeConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisPropertyOperatorRedshiftFromTime` output analysis property operator class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameters
    implicit none
    type (outputAnalysisPropertyOperatorRedshiftFromTime)                :: self
    type (inputParameters                               ), intent(inout) :: parameters
    class(cosmologyFunctionsClass                       ), pointer       :: cosmologyFunctions_

    !![
    <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
    !!]
    self=outputAnalysisPropertyOperatorRedshiftFromTime(cosmologyFunctions_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"/>
    !!]
    return
  end function redshiftFromTimeConstructorParameters

  function redshiftFromTimeConstructorInternal(cosmologyFunctions_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`outputAnalysisPropertyOperatorRedshiftFromTime` output analysis property operator class.
    !!}
    implicit none
    type (outputAnalysisPropertyOperatorRedshiftFromTime)                        :: self
    class(cosmologyFunctionsClass                       ), intent(in   ), target :: cosmologyFunctions_
    !![
    <constructorAssign variables="*cosmologyFunctions_"/>
    !!]

    return
  end function redshiftFromTimeConstructorInternal

  subroutine redshiftFromTimeDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisPropertyOperatorRedshiftFromTime` output analysis property operator class.
    !!}
    implicit none
    type(outputAnalysisPropertyOperatorRedshiftFromTime), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"/>
    !!]
    return
  end subroutine redshiftFromTimeDestructor

  double precision function redshiftFromTimeOperate(self,propertyValue,node,propertyType,outputIndex)
    !!{RST
    Convert a cosmic time (in Gyr) to redshift.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    implicit none
    class           (outputAnalysisPropertyOperatorRedshiftFromTime), intent(inout)           :: self
    double precision                                                , intent(in   )           :: propertyValue
    type            (treeNode                                      ), intent(inout), optional :: node
    type            (enumerationOutputAnalysisPropertyTypeType     ), intent(inout), optional :: propertyType
    integer         (c_size_t                                      ), intent(in   ), optional :: outputIndex
    !$GLC attributes unused :: outputIndex, propertyType, node

    redshiftFromTimeOperate=self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(propertyValue))
    return
  end function redshiftFromTimeOperate
