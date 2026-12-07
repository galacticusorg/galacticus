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
Implements a random error output analysis distribution operator class which accounts for scatter in the conversion of
properties between initial mass functions.
!!}

  use :: Output_Analysis_Property_Operators, only : outputAnalysisPropertyOperatorClass, outputAnalysisPropertyOperatorIMFConversion
  use :: Output_Times                      , only : outputTimesClass

  !![
  <outputAnalysisDistributionOperator name="outputAnalysisDistributionOperatorRandomErrorIMF" docformat="rst">
   <description>
   An output analysis distribution operator which convolves a property distribution with a Gaussian random error whose root
   variance is the spread, at the time of the current output, of the conversion between initial mass functions computed by an
   :galacticus-class:`outputAnalysisPropertyOperatorIMFConversion` output analysis property operator. That spread arises from
   the range of star formation histories of galaxies, and so is a scatter in the conversion between galaxies. It should be
   applied to the property (e.g. :math:`\log_{10}` of stellar mass) to which the conversion is applied.
   </description>
  </outputAnalysisDistributionOperator>
  !!]
  type, extends(outputAnalysisDistributionOperatorRandomError) :: outputAnalysisDistributionOperatorRandomErrorIMF
     !!{RST
     A random error output distribution operator class which accounts for scatter in the conversion of properties between
     initial mass functions.
     !!}
     private
     class(outputAnalysisPropertyOperatorClass        ), pointer :: outputAnalysisPropertyOperatorIMFConversion_ => null()
     class(outputTimesClass                           ), pointer :: outputTimes_                                 => null()
   contains
     final     ::                 randomErrorIMFDestructor
     procedure :: rootVariance => randomErrorIMFRootVariance
  end type outputAnalysisDistributionOperatorRandomErrorIMF

  interface outputAnalysisDistributionOperatorRandomErrorIMF
     !!{RST
     Constructors for the :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` output analysis distribution
     operator class.
     !!}
     module procedure randomErrorIMFConstructorParameters
     module procedure randomErrorIMFConstructorInternal
  end interface outputAnalysisDistributionOperatorRandomErrorIMF

contains

  function randomErrorIMFConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` output analysis distribution
    operator class which takes a parameter set as input.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (outputAnalysisDistributionOperatorRandomErrorIMF)                :: self
    type (inputParameters                                 ), intent(inout) :: parameters
    class(outputAnalysisPropertyOperatorClass             ), pointer       :: outputAnalysisPropertyOperatorIMFConversion_
    class(outputTimesClass                                ), pointer       :: outputTimes_

    !![
    <objectBuilder class="outputAnalysisPropertyOperator" name="outputAnalysisPropertyOperatorIMFConversion_" source="parameters"/>
    <objectBuilder class="outputTimes"                    name="outputTimes_"                                 source="parameters"/>
    !!]
    select type (outputAnalysisPropertyOperatorIMFConversion_)
    type is (outputAnalysisPropertyOperatorIMFConversion)
       self=outputAnalysisDistributionOperatorRandomErrorIMF(outputAnalysisPropertyOperatorIMFConversion_,outputTimes_)
    class default
       call Error_Report('an "IMFConversion" output analysis property operator is required'//{introspection:location})
    end select
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="outputAnalysisPropertyOperatorIMFConversion_"/>
    <objectDestructor name="outputTimes_"                                />
    !!]
    return
  end function randomErrorIMFConstructorParameters

  function randomErrorIMFConstructorInternal(outputAnalysisPropertyOperatorIMFConversion_,outputTimes_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` output analysis
    distribution operator class.
    !!}
    implicit none
    type (outputAnalysisDistributionOperatorRandomErrorIMF)                        :: self
    type (outputAnalysisPropertyOperatorIMFConversion     ), intent(in   ), target :: outputAnalysisPropertyOperatorIMFConversion_
    class(outputTimesClass                                ), intent(in   ), target :: outputTimes_
    !![
    <constructorAssign variables="*outputAnalysisPropertyOperatorIMFConversion_, *outputTimes_"/>
    !!]

    return
  end function randomErrorIMFConstructorInternal

  subroutine randomErrorIMFDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`outputAnalysisDistributionOperatorRandomErrorIMF` output analysis distribution
    operator class.
    !!}
    implicit none
    type(outputAnalysisDistributionOperatorRandomErrorIMF), intent(inout) :: self

    !![
    <objectDestructor name="self%outputAnalysisPropertyOperatorIMFConversion_"/>
    <objectDestructor name="self%outputTimes_"                                />
    !!]
    return
  end subroutine randomErrorIMFDestructor

  double precision function randomErrorIMFRootVariance(self,propertyValue,node)
    !!{RST
    Return the root-variance in the IMF conversion random error distribution operator: the spread of the conversion at the
    output corresponding to the time of the ``node``.
    !!}
    use :: Error           , only : Error_Report
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class           (outputAnalysisDistributionOperatorRandomErrorIMF), intent(inout) :: self
    double precision                                                  , intent(in   ) :: propertyValue
    type            (treeNode                                        ), intent(inout) :: node
    class           (nodeComponentBasic                              ), pointer       :: basic
    !$GLC attributes unused :: propertyValue

    basic => node%basic()
    select type (outputAnalysisPropertyOperatorIMFConversion_ => self%outputAnalysisPropertyOperatorIMFConversion_)
    type is (outputAnalysisPropertyOperatorIMFConversion)
       randomErrorIMFRootVariance=outputAnalysisPropertyOperatorIMFConversion_%spread(self%outputTimes_%index(basic%time(),findClosest=.true.))
    class default
       randomErrorIMFRootVariance=0.0d0
       call Error_Report('an "IMFConversion" output analysis property operator is required'//{introspection:location})
    end select
    return
  end function randomErrorIMFRootVariance
