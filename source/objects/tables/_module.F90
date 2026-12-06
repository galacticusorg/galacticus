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
Contains a module which defines a ``table`` class with optimized interpolation operators.
!!}

module Tables
  !!{RST
  Defines a ``table`` class with optimized interpolation operators.
  !!}
  use :: Numerical_Interpolation, only : interpolator
  use :: Numerical_Ranges       , only : rangeLattice
  use :: Table_Labels           , only : enumerationExtrapolationTypeType
  private
  public :: table                              , table1D                                 , table1DGeneric                    , &
       &    table1DLinearLinear                , table1DLogarithmicLinear                , table1DNonUniformLinearLogarithmic, &
       &    table1DLinearCSpline               , table1DLogarithmicCSpline               , table2DLogLogLin                  , &
       &    table1DLinearMonotoneCSpline       , table1DLogarithmicMonotoneCSpline       , table2DLinLinLin                  , &
       &    tablesIntegrationWeightFunction    , table1DMonotoneCSpline                  , table2D                           , &
       &    table1DLinearMonotoneQuinticHermite, table1DLogarithmicMonotoneQuinticHermite

  !![
  <enumeration docformat="rst">
   <name>tableType</name>
   <description>
   Enumeration of table types.
   </description>
   <entry label="linearLinear1D"      />
   <entry label="logarithmicLinear1D" />
   <entry label="logLogLin2D"         />
   <entry label="linLinLin2D"         />
  </enumeration>
  !!]
  
  !![
  <stateStorable class="table">
   <table1DGeneric>
     <methodCall method="interpolatorReinitialize"/>
     <pointerStore variables="interpolators"/>
   </table1DGeneric>
   <table2DLinLinLin>
    <methodCall method="interpolatorReinitialize"/>
   </table2DLinLinLin>
  </stateStorable>
  <stateStorable class="table1dGenericObjects">
    <table1dGenericObjects/>
  </stateStorable>
  !!]

  !![
  <deepCopyActions class="table">
   <table1DGeneric>
    <methodCall method="interpolatorDeepCopy"/>
   </table1DGeneric>
   <table2DLinLinLin>
    <methodCall method="interpolatorReinitialize"/>
   </table2DLinLinLin>
  </deepCopyActions>
  !!]
    
  type, abstract :: table
     !!{RST
     Basic table type.
     !!}
   contains
     !![
     <methods docformat="rst">
      <method method="destroy" description="Destroy the table."/>
     </methods>
     !!]
     procedure(Table_Destroy), deferred :: destroy
  end type table

  interface
     subroutine Table_Destroy(self)
       !!{RST
       Interface to ``table`` destructor.
       !!}
       import table
       implicit none
       class(table), intent(inout) :: self
     end subroutine Table_Destroy
  end interface

  type, abstract, extends(table) :: table1D
     !!{RST
     Basic table type.
     !!}
     integer                                                                         :: xCount
     type            (enumerationExtrapolationTypeType)             , dimension(2  ) :: extrapolationType
     type            (rangeLattice                    )                              :: lattice
     double precision                                  , allocatable, dimension(:  ) :: xv
     double precision                                  , allocatable, dimension(:,:) :: yv
   contains
     !![
     <methods docformat="rst">
       <method description="Interpolate to ``x`` in the ``table``\ :math:`^\mathrm{th}` table." method="interpolate" />
       <method description="Interpolate the gradient to ``x`` in the ``table``\ :math:`^\mathrm{th}` table." method="interpolateGradient" />
       <method description="Reverse the table (i.e. swap :math:`x` and :math:`y` components) and return in ``reversedSelf``. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`y`-values, otherwise the first table is used. If the optional ``precise`` argument is set to ``true`` then the reversal must be precisely invertible---if this is not possible the method will abort." method="reverse" />
       <method description="Return true if the table :math:`y`-values are monotonic. Optionally, the direction of monotonicity can be specified via the ``direction`` argument---by default either direction is allowed. By default consecutive equal values are considered non-monotonic. This behavior can be changed via the optional ``allowEqual`` argument. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`y`-values, otherwise the first table is used." method="isMonotonic" />
       <method description="Return the size (i.e. number of :math:`x`-values) in the table." method="size" />
       <method description="Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value." method="x" />
       <method description="Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`y`-values, otherwise the first table is used." method="y" />
       <method description="Return an array of all :math:`x`-values." method="xs" />
       <method description="Return an array of all :math:`y`-values. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`y`-values, otherwise the first table is used." method="ys" />
       <method description="Return the effective value of :math:`x` to use in table interpolations. Both the argument and the result are in the internal coordinate of the table (i.e. :math:`\log x` for logarithmic tables)." method="xEffective"/>
       <method description="Return the weights to be applied to the table to integrate (using the trapezium rule) between ``x0`` and ``x1``." method="integrationWeights" />
       <method description="Extend the table onto the given absolute lattice (creating it if it does not yet exist), preserving any previously computed values. On return ``isComputed`` is true for those points whose values were preserved, and false for those which the caller must now evaluate. The new lattice must be commensurate with, and must contain, the lattice on which the table is currently tabulated." method="extend" />
       <method description="Assign ``table1d`` objects." method="assignment(=)" />
     </methods>
     !!]
     procedure(Table1D_Interpolate ), deferred :: interpolate
     procedure(Table1D_Interpolate ), deferred :: interpolateGradient
     procedure                                 :: destroy             => Table_1D_Destroy
     procedure                                 :: extend              => Table_1D_Extend
     procedure                                 :: reverse             => Table_1D_Reverse
     procedure                                 :: isMonotonic         => Table1D_Is_Monotonic
     procedure                                 :: size                => Table1D_Size
     procedure                                 :: x                   => Table1D_X
     procedure                                 :: y                   => Table1D_Y
     procedure                                 :: xs                  => Table1D_Xs
     procedure                                 :: ys                  => Table1D_Ys
     procedure                                 :: xEffective          => Table1D_Find_Effective_X
     procedure                                 :: integrationWeights  => Table1D_Integration_Weights
     procedure                                 ::                        Table1D_Assignment
     generic                                   :: assignment(=)       => Table1D_Assignment
  end type table1D

  interface
     double precision function Table1D_Interpolate(self,x,table,status)
       !!{RST
       Interface to ``table`` interpolator.
       !!}
       import table1D
       implicit none
       class           (table1D), intent(inout)           :: self
       double precision         , intent(in   )           :: x
       integer                  , intent(in   ), optional :: table
       integer                  , intent(  out), optional :: status
     end function Table1D_Interpolate
  end interface

  type :: table1dGenericObjects
     !!{RST
     Container type for interpolators used in 1D generic tables.
     !!}
     type   (interpolator), allocatable :: interpolator_
     logical                            :: interpolatorInitialized
   contains
     !![
     <methods docformat="rst">
       <method method="assignment(=)" description="Assign :galacticus-class:`table1dGenericObjects`."/>
     </methods>
     !!]
     final     ::                  table1dGenericObjectsDestructor
     procedure ::                  table1dGenericObjectsAssignment
     generic   :: assignment(=) => table1dGenericObjectsAssignment
  end type table1dGenericObjects
  
  type, extends(table1D) :: table1DGeneric
     !!{RST
     Table type supporting generic one dimensional tables.
     !!}
     !![
     <workaround type="gfortran" PR="123938" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=123938" docformat="rst">
       <description>
       gfortran causes a memory leak with allocatable components in nested derived-types.
       </description>
       <note>
	 Once fixed, the interpolators component could be allocatable and not a pointer, we could replace it with simple
	 allocatable arrays of interpolator and logical objects and remove the table1dGenericObjects type altogether.
       </note>
     </workaround>
     !!]
     type   (table1dGenericObjects), pointer, dimension(:) :: interpolators     => null()
     integer                                               :: interpolationType
   contains
     !![
     <methods docformat="rst">
       <method description="Create the object with the specified ``x`` values, and with ``tableCount`` tables." method="create" />
       <method description="Populate the ``table``\ :math:`^\mathrm{th}` table with elements ``y``. If ``y`` is a scalar, then the index, ``i``, of the element to set must also be specified." method="populate" />
       <method description="Reinitialize the interpolator." method="interpolatorReinitialize" />
       <method description="Deep copy the interpolators." method="interpolatorDeepCopy" />
       <method description="Initialize the interpolator." method="interpolatorInitialize" />
       <method description="Return the second derivative of the tabulated function." method="interpolateSecondGradient" />
     </methods>
     !!]
     final     ::                              Table_Generic_1D_Destructor
     procedure :: create                    => Table_Generic_1D_Create
     procedure :: destroy                   => Table_Generic_1D_Destroy
     procedure :: populate_                 => Table_Generic_1D_Populate
     procedure :: populateSingle_           => Table_Generic_1D_Populate_Single
     generic   :: populate                  => populate_                                   , &
          &                                    populateSingle_
     procedure :: interpolate               => Table_Generic_1D_Interpolate
     procedure :: interpolateGradient       => Table_Generic_1D_Interpolate_Gradient
     procedure :: interpolateSecondGradient => Table_Generic_1D_Interpolate_Second_Gradient
     procedure :: interpolatorInitialize    => Table_Generic_1D_Interpolator_Initialize
     procedure :: interpolatorReinitialize  => Table_Generic_1D_Interpolator_Reinitialize
     procedure :: interpolatorDeepCopy      => Table_Generic_1D_Interpolator_Deep_Copy
  end type table1DGeneric

  type, extends(table1D) :: table1DLinearLinear
     !!{RST
     Table type supporting one dimensional table with linear spacing in :math:`x`.
     !!}
     double precision :: dxPrevious    , dyPrevious   , inverseDeltaX, xPrevious, &
          &              yPrevious
     integer          :: dTablePrevious, tablePrevious
   contains
     !![
     <methods docformat="rst">
       <method description="Create the object with :math:`x`-values spanning the range ``xMinimum`` to ``xMaximum`` in ``xCount`` steps, and with ``tableCount`` tables." method="create" />
       <method description="Populate the ``table``\ :math:`^\mathrm{th}` table with elements ``y``. If ``y`` is a scalar, then the index, ``i``, of the element to set must also be specified." method="populate" />
     </methods>
     !!]
     procedure :: create              => Table_Linear_1D_Create
     procedure :: extend              => Table_Linear_1D_Extend
     procedure ::                        Table_Linear_1D_Populate
     procedure ::                        Table_Linear_1D_Populate_Single
     generic   :: populate            => Table_Linear_1D_Populate            , Table_Linear_1D_Populate_Single
     procedure :: interpolate         => Table_Linear_1D_Interpolate
     procedure :: interpolateGradient => Table_Linear_1D_Interpolate_Gradient
  end type table1DLinearLinear

  type, extends(table1DLinearLinear) :: table1DLogarithmicLinear
     !!{RST
     Table type supporting one dimensional table with logarithmic spacing in :math:`x`.
     !!}
     logical          :: previousSet
     double precision :: xLinearPrevious,xLogarithmicPrevious
   contains
     procedure :: create              => Table_Logarithmic_1D_Create
     procedure :: extend              => Table_Logarithmic_1D_Extend
     procedure :: interpolate         => Table_Logarithmic_1D_Interpolate
     procedure :: interpolateGradient => Table_Logarithmic_1D_Interpolate_Gradient
     procedure :: x                   => Table_Logarithmic_1D_X
     procedure :: xs                  => Table_Logarithmic_1D_Xs
     procedure :: integrationWeights  => Table_Logarithmic_Integration_Weights
     procedure :: reverse             => Table_Logarithmic_1D_Reverse
  end type table1DLogarithmicLinear

  type, extends(table1DGeneric) :: table1DNonUniformLinearLogarithmic
     !!{RST
     Table type supporting one dimensional table with non-uniform x-axis and logarithmic in :math:`y`.
     !!}
   contains
     procedure :: populate_           => Table_NonUniform_Linear_Logarithmic_1D_Populate
     procedure :: populateSingle_     => Table_NonUniform_Linear_Logarithmic_1D_Populate_Single
     procedure :: interpolate         => Table_NonUniform_Linear_Logarithmic_1D_Interpolate
     procedure :: interpolateGradient => Table_NonUniform_Linear_Logarithmic_1D_Interpolate_Gradient
     procedure :: y                   => Table_NonUniform_Linear_Logarithmic_1D_Y
     procedure :: ys                  => Table_NonUniform_Linear_Logarithmic_1D_Ys
     procedure :: integrationWeights  => Table_NonUniform_Linear_Logarithmic_Integration_Weights
  end type table1DNonUniformLinearLogarithmic

  type, extends(table1D) :: table1DLinearCSpline
     !!{RST
     Table type supporting one dimensional table with linear spacing in :math:`x` and cubic spline interpolation.
     !!}
     double precision, allocatable, dimension(:,:) :: sv            , av           , bv           , cv       , &
          &                                           dv
     integer                                       :: dTablePrevious, iPrevious    , tablePrevious
     double precision                              :: deltaX        , inverseDeltaX
     double precision                              :: aPrevious     , bPrevious    , cPrevious    , dPrevious, &
          &                                           dxPrevious    , dyPrevious   , xPrevious    , yPrevious
   contains
     !![
     <methods docformat="rst">
       <method description="Create the object with :math:`x`-values spanning the range ``xMinimum`` to ``xMaximum`` in ``xCount`` steps, and with ``tableCount`` tables." method="create" />
       <method description="Populate the ``table``\ :math:`^\mathrm{th}` table with elements ``y``. If ``y`` is a scalar, then the index, ``i``, of the element to set must also be specified." method="populate" />
     </methods>
     !!]
     procedure :: create              => Table_Linear_CSpline_1D_Create
     procedure :: extend              => Table_Linear_CSpline_1D_Extend
     procedure :: destroy             => Table_Linear_CSpline_1D_Destroy
     procedure :: populateArray       => Table_Linear_CSpline_1D_Populate
     procedure :: populateScalar      => Table_Linear_CSpline_1D_Populate_Single
     procedure :: interpolate         => Table_Linear_CSpline_1D_Interpolate
     procedure :: interpolateGradient => Table_Linear_CSpline_1D_Interpolate_Gradient
     procedure :: integrationWeights  => Table_Linear_CSpline_Integration_Weights
     generic   :: populate            => populateArray, populateScalar
  end type table1DLinearCSpline

  type, extends(table1DLinearCSpline) :: table1DLogarithmicCSpline
     !!{RST
     Table type supporting one dimensional table with logarithmic spacing in :math:`x` and cubic spline interpolation.
     !!}
     logical          :: previousSet
     double precision :: xLinearPrevious, xLogarithmicPrevious
     double precision :: xMinimum       , xMaximum
   contains
     procedure :: create              => Table_Logarithmic_CSpline_1D_Create
     procedure :: extend              => Table_Logarithmic_CSpline_1D_Extend
     procedure :: interpolate         => Table_Logarithmic_CSpline_1D_Interpolate
     procedure :: interpolateGradient => Table_Logarithmic_CSpline_1D_Interpolate_Gradient
     procedure :: x                   => Table_Logarithmic_CSpline_1D_X
     procedure :: xs                  => Table_Logarithmic_CSpline_1D_Xs
  end type table1DLogarithmicCSpline

  type, extends(table1DLinearCSpline) :: table1DLinearMonotoneCSpline
     !!{RST
     Table type supporting one dimensional table with linear spacing in :math:`x` and monotonic cubic spline interpolation.
     !!}
   contains
     procedure :: create              => Table_Linear_Monotone_CSpline_1D_Create
     procedure :: extend              => Table_Linear_Monotone_CSpline_1D_Extend
     procedure :: destroy             => Table_Linear_Monotone_CSpline_1D_Destroy
     procedure :: populateArray       => Table_Linear_Monotone_CSpline_1D_Populate
     procedure :: populateScalar      => Table_Linear_Monotone_CSpline_1D_Populate_Single
     procedure :: interpolate         => Table_Linear_Monotone_CSpline_1D_Interpolate
     procedure :: interpolateGradient => Table_Linear_Monotone_CSpline_1D_Interpolate_Gradient
     procedure :: integrationWeights  => Table_Linear_Monotone_CSpline_Integration_Weights
  end type table1DLinearMonotoneCSpline

  type, extends(table1DLinearMonotoneCSpline) :: table1DLogarithmicMonotoneCSpline
     !!{RST
     Table type supporting one dimensional table with logarithmic spacing in :math:`x` and monotonic cubic spline interpolation.
     !!}
     logical          :: previousSet
     double precision :: xLinearPrevious, xLogarithmicPrevious
     double precision :: xMinimum       , xMaximum
   contains
     procedure :: create              => Table_Logarithmic_Monotone_CSpline_1D_Create
     procedure :: extend              => Table_Logarithmic_Monotone_CSpline_1D_Extend
     procedure :: interpolate         => Table_Logarithmic_Monotone_CSpline_1D_Interpolate
     procedure :: interpolateGradient => Table_Logarithmic_Monotone_CSpline_1D_Interpolate_Gradient
     procedure :: x                   => Table_Logarithmic_Monotone_CSpline_1D_X
     procedure :: xs                  => Table_Logarithmic_Monotone_CSpline_1D_Xs
  end type table1DLogarithmicMonotoneCSpline

  type, extends(table1DLinearCSpline) :: table1DLinearMonotoneQuinticHermite
     !!{RST
     Table type supporting one dimensional table with linear spacing in :math:`x` and monotonicity-preserving, local, quintic
     Hermite interpolation.

     Each interval is interpolated by the quintic polynomial matching the tabulated values, and the first and second derivatives
     estimated at its two ends, so the interpolant is continuous in its value and in its first and second derivatives. The
     derivatives at each point are estimated from the tabulated values by sixth-order (seven-point) central differences, then
     limited to guarantee monotonicity:

     * where the tabulated values on either side of a point are equal, or change in opposite directions (a local extremum of the
       data), both derivatives are set to zero;
     * otherwise the first derivative, :math:`y^\prime`, is constrained to have the sign of the data, with :math:`|y^\prime|
       \le a \min(|\Delta_-|,|\Delta_+|)` where :math:`\Delta_\pm` are the slopes of the secants to the neighboring points, and
       the second derivative to :math:`|y^{\prime\prime}| \le \beta |y^\prime|/h`, where :math:`h` is the spacing of the table.

     With :math:`(a,\beta)=(1.75,3)` the interpolating quintic in an interval whose ends both satisfy these constraints is
     monotonic: its gradient is linear in the four end derivatives, each end is constrained to a triangle in the
     :math:`(y^\prime,y^{\prime\prime})` plane, and the gradient is non-negative (for increasing data) at every vertex of their
     product. For smooth data the constraints are far from binding---the derivatives of a smooth function sampled on a fine grid
     satisfy :math:`y^\prime\approx\Delta_\pm` and :math:`|y^{\prime\prime}|h \ll |y^\prime|`---so the limiter is then inactive,
     and does not degrade the accuracy of the interpolant.

     The interpolant is *local*: its value in the :math:`i^\mathrm{th}` interval depends only on points :math:`i-3` to
     :math:`i+4`. Points within three of either end of the table lack the full stencil, and use lower-order differences, so
     interpolation in the three intervals at each end depends on the extent of the table. Elsewhere, for a table built on an
     absolute lattice (via ``extend``), the interval is located from the lattice index, and the interpolated value is therefore
     bit-for-bit independent of the range over which the table extends.
     !!}
     double precision, allocatable, dimension(:,:,:) :: qv
     logical                                         :: latticeAnchored
     integer                                         :: latticeIndexMinimum
   contains
     procedure :: create              => Table_Linear_Monotone_QHermite_1D_Create
     procedure :: extend              => Table_Linear_Monotone_QHermite_1D_Extend
     procedure :: destroy             => Table_Linear_Monotone_QHermite_1D_Destroy
     procedure :: populateArray       => Table_Linear_Monotone_QHermite_1D_Populate
     procedure :: populateScalar      => Table_Linear_Monotone_QHermite_1D_Populate_Single
     procedure :: interpolate         => Table_Linear_Monotone_QHermite_1D_Interpolate
     procedure :: interpolateGradient => Table_Linear_Monotone_QHermite_1D_Interpolate_Gradient
     procedure :: integrationWeights  => Table_Linear_Monotone_QHermite_Integration_Weights
  end type table1DLinearMonotoneQuinticHermite

  type, extends(table1DLinearMonotoneQuinticHermite) :: table1DLogarithmicMonotoneQuinticHermite
     !!{RST
     Table type supporting one dimensional table with logarithmic spacing in :math:`x` and monotonicity-preserving, local,
     quintic Hermite interpolation (in :math:`\log x`)---see ``table1DLinearMonotoneQuinticHermite``.
     !!}
     logical          :: previousSet
     double precision :: xLinearPrevious, xLogarithmicPrevious
     double precision :: xMinimum       , xMaximum
   contains
     procedure :: create              => Table_Logarithmic_Monotone_QHermite_1D_Create
     procedure :: extend              => Table_Logarithmic_Monotone_QHermite_1D_Extend
     procedure :: interpolate         => Table_Logarithmic_Monotone_QHermite_1D_Interpolate
     procedure :: interpolateGradient => Table_Logarithmic_Monotone_QHermite_1D_Interpolate_Gradient
     procedure :: x                   => Table_Logarithmic_Monotone_QHermite_1D_X
     procedure :: xs                  => Table_Logarithmic_Monotone_QHermite_1D_Xs
  end type table1DLogarithmicMonotoneQuinticHermite

  type, extends(table1D) :: table1DMonotoneCSpline
     !!{RST
     Table type supporting one dimensional table with arbitrary spacing in :math:`x` and monotonic cubic spline interpolation.
     !!}
     double precision, allocatable, dimension(:,:) :: av            , bv           , cv
     integer                                       :: dTablePrevious, iPrevious    , tablePrevious
     double precision                              :: aPrevious     , bPrevious    , cPrevious    , dPrevious, &
          &                                           dxPrevious    , dyPrevious   , xPrevious    , yPrevious
   contains
     !![
     <methods docformat="rst">
       <method description="Create the object with ``xCount`` points, and with ``tableCount`` tables." method="create" />
       <method description="Populate the ``table``\ :math:`^\mathrm{th}` table with elements ``y``. If ``y`` is a scalar, then the index, ``i``, of the element to set must also be specified." method="populate" />
     </methods>
     !!]
     procedure :: create              => Table_Monotone_CSpline_1D_Create
     procedure :: destroy             => Table_Monotone_CSpline_1D_Destroy
     procedure :: populateArray       => Table_Monotone_CSpline_1D_Populate
     procedure :: populateScalar      => Table_Monotone_CSpline_1D_Populate_Single
     procedure :: interpolate         => Table_Monotone_CSpline_1D_Interpolate
     procedure :: interpolateGradient => Table_Monotone_CSpline_1D_Interpolate_Gradient
     procedure :: integrationWeights  => Table_Monotone_CSpline_Integration_Weights
     generic   :: populate            => populateArray, populateScalar
  end type table1DMonotoneCSpline
  
  abstract interface
     double precision function tablesIntegrationWeightFunction(x)
       double precision, intent(in   ) :: x
     end function tablesIntegrationWeightFunction
  end interface

  type, abstract, extends(table) :: table2D
     !!{RST
     Base type for two dimensional tables.

     The abscissae, ``xv`` and ``yv``, are stored in whatever internal coordinate the concrete type interpolates in---for a
     logarithmically-spaced axis these are the natural logarithms of the tabulation points. The accessors ``x``, ``y``, ``xs``,
     and ``ys`` return the tabulation points themselves, so a concrete type whose internal coordinate differs from the
     tabulation point must override them (as :galacticus-class:`table2DLogLogLin` does).
     !!}
     integer                                                                           :: xCount            , yCount
     type            (enumerationExtrapolationTypeType)                                :: extrapolationTypeX, extrapolationTypeY
     type            (rangeLattice                    )                                :: latticeX          , latticeY
     double precision                                  , allocatable, dimension(:    ) :: xv                , yv
     double precision                                  , allocatable, dimension(:,:,:) :: zv
   contains
     !![
     <methods docformat="rst">
       <method description="Interpolate to ``x``, ``y`` in the ``table``\ :math:`^\mathrm{th}` table." method="interpolate" />
       <method description="Interpolate the gradient with respect to dimension ``dim`` at ``x``, ``y`` in the ``table``\ :math:`^\mathrm{th}` table." method="interpolateGradient" />
       <method description="Return the size (i.e. number of :math:`x`- or :math:`y`-values) in the table along the given dimension." method="size" />
       <method description="Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value." method="x" />
       <method description="Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value." method="y" />
       <method description="Return the ``(i,j)``\ :math:`^\mathrm{th}` :math:`z`-value. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`z`-values, otherwise the first table is used." method="z" />
       <method description="Return an array of all :math:`x`-values." method="xs" />
       <method description="Return an array of all :math:`y`-values." method="ys" />
       <method description="Return an array of all :math:`z`-values. If ``table`` is specified then the ``table``\ :math:`^\mathrm{th}` table is used for the :math:`z`-values, otherwise the first table is used." method="zs" />
       <method description="Return true if the table is initialized (this means the table is created, it may not yet have been populated)." method="isInitialized" />
       <method description="Populate the ``table``\ :math:`^\mathrm{th}` table with elements ``z``. If ``z`` is a scalar, then the indices, ``i``, ``j``, of the element to set must also be specified." method="populate" />
       <method description="Extend the table onto the given pair of absolute lattices (creating it if it does not yet exist), preserving any previously computed values. On return ``isComputed`` is true for those points whose values were preserved, and false for those which the caller must now evaluate. Each new lattice must be commensurate with, and must contain, that on which the corresponding axis is currently tabulated." method="extend" />
       <method description="Reset any cached interpolation state. Called whenever the tabulated values change." method="interpolationReset" />
     </methods>
     !!]
     procedure(Table2D_Interpolate         ), deferred :: interpolate
     procedure(Table2D_Interpolate_Gradient), deferred :: interpolateGradient
     procedure                                         :: destroy            => Table_2D_Destroy
     procedure                                         :: extend             => Table_2D_Extend
     procedure                                         :: size               => Table_2D_Size
     procedure                                         :: x                  => Table_2D_X
     procedure                                         :: y                  => Table_2D_Y
     procedure                                         :: z                  => Table_2D_Z
     procedure                                         :: xs                 => Table_2D_Xs
     procedure                                         :: ys                 => Table_2D_Ys
     procedure                                         :: zs                 => Table_2D_Zs
     procedure                                         :: isInitialized      => Table_2D_Is_Initialized
     procedure                                         :: interpolationReset => Table_2D_Interpolation_Reset
     procedure                                         ::                       Table_2D_Populate
     procedure                                         ::                       Table_2D_Populate_Single
     generic                                           :: populate           => Table_2D_Populate       , &
          &                                                                     Table_2D_Populate_Single
  end type table2D

  interface
     double precision function Table2D_Interpolate(self,x,y,table)
       !!{RST
       Interface to ``table2D`` interpolator.
       !!}
       import table2D
       implicit none
       class           (table2D), intent(inout)           :: self
       double precision         , intent(in   )           :: x    , y
       integer                  , intent(in   ), optional :: table
     end function Table2D_Interpolate
  end interface

  interface
     double precision function Table2D_Interpolate_Gradient(self,x,y,dim,table)
       !!{RST
       Interface to ``table2D`` gradient interpolator.
       !!}
       import table2D
       implicit none
       class           (table2D), intent(inout)           :: self
       double precision         , intent(in   )           :: x    , y
       integer                  , intent(in   )           :: dim
       integer                  , intent(in   ), optional :: table
     end function Table2D_Interpolate_Gradient
  end interface

  type, extends(table2D) :: table2DLinLinLin
     !!{RST
     Two dimensional table type with linear spacing in the :math:`x` and :math:`y` dimensions, and linear interpolation in :math:`z`.
     !!}
     type(interpolator) :: interpolatorX, interpolatorY
   contains
     !![
     <methods docformat="rst">
       <method description="Create the object with the specified ``x`` and ``y`` values, and with ``tableCount`` tables." method="create" />
       <method description="Rebuild the interpolators from the abscissae and extrapolation types of the table." method="interpolatorRebuild" />
       <method description="Reinitialize the interpolators." method="interpolatorReinitialize" />
     </methods>
     !!]
     procedure :: create                   => Table_2D_LinLinLin_Create
     procedure :: extend                   => Table_2D_LinLinLin_Extend
     procedure :: interpolate              => Table_2D_LinLinLin_Interpolate
     procedure :: interpolateGradient      => Table_2D_LinLinLin_Interpolate_Gradient
     procedure :: interpolatorRebuild      => Table_2D_LinLinLin_Interpolator_Rebuild
     procedure :: interpolatorReinitialize => Table_2D_LinLinLin_Interpolator_Reinitialize
  end type table2DLinLinLin

  type, extends(table2D) :: table2DLogLogLin
     !!{RST
     Two dimensional table type with logarithmic spacing in the :math:`x` and :math:`y` dimensions, and linear interpolation in :math:`z`.

     The bracketing indices and interpolation factors are found by direct arithmetic on the uniformly-spaced internal
     abscissae (the natural logarithms of the tabulation points), and are memoized, so that interpolating repeatedly at the
     same point does not recompute them.

     The interpolated value and the interpolated gradient are memoized too, but each under a key entirely of its own---the
     point, table (and, for the gradient, dimension) at which it was computed. In particular neither may be keyed on the
     interpolation factors which the two share: evaluating either at a point advances those factors, so a key resting on them
     would report a hit for the other quantity at a point it was never computed at. The one dimensional types are keyed this
     way too, and are safe from the same trap only because they hold no shared factors at all, finding their bracketing index
     in a local variable each time.

     ``tablePrevious`` and ``dTablePrevious`` are negative unless the corresponding quantity has been computed, so
     ``interpolationReset`` invalidates both by setting them so.

     Beyond the tabulated range of an axis its extrapolation type is honored: ``fix`` holds the interpolant at its value on the
     boundary, ``zero`` makes it zero, and ``abort`` is an error. In the first two cases the interpolation factors record (in
     ``xClamped`` or ``yClamped``) that the gradient with respect to that axis is zero, and in the second (in ``xZeroed`` or
     ``yZeroed``) that the interpolant, and so every gradient, is zero.
     !!}
     integer          :: i                   , j                   , &
          &              tablePrevious       , dTablePrevious      , &
          &              dimPrevious
     double precision :: xLinearPrevious     , yLinearPrevious     , &
          &              xLogarithmicPrevious, yLogarithmicPrevious, &
          &              hx                  , hy                  , &
          &              inverseDeltaX       , inverseDeltaY       , &
          &              zPrevious           , dzPrevious          , &
          &              xPrevious           , yPrevious           , &
          &              dxPrevious          , dyPrevious
     logical          :: xPreviousSet        , yPreviousSet        , &
          &              xClamped            , yClamped            , &
          &              xZeroed             , yZeroed
   contains
     !![
     <methods docformat="rst">
       <method description="Compute and store interpolation factors to ``(x,y)``." method="interpolationFactors" />
       <method description="Create the object with :math:`x`-values spanning the range ``xMinimum`` to ``xMaximum`` in ``xCount`` steps, :math:`y`-values spanning the range ``yMinimum`` to ``yMaximum`` in ``yCount`` steps, and with ``tableCount`` tables." method="create" />
     </methods>
     !!]
     procedure :: create               => Table_2DLogLogLin_Create
     procedure :: extend               => Table_2DLogLogLin_Extend
     procedure :: interpolationFactors => Table_2DLogLogLin_Interpolation_Factors
     procedure :: interpolate          => Table_2DLogLogLin_Interpolate
     procedure :: interpolateGradient  => Table_2DLogLogLin_Interpolate_Gradient
     procedure :: interpolationReset   => Table_2DLogLogLin_Interpolation_Reset
     procedure :: x                    => Table_2DLogLogLin_X
     procedure :: y                    => Table_2DLogLogLin_Y
     procedure :: xs                   => Table_2DLogLogLin_Xs
     procedure :: ys                   => Table_2DLogLogLin_Ys
  end type table2DLogLogLin

  ! Generic type instances used to generate the spline computation for the monotone cubic spline tables.
  !![
  <generic identifier="splinetype">
   <instance label="Monotone"        intrinsic="type(table1DMonotoneCSpline      )"/>
   <instance label="Linear_Monotone" intrinsic="type(table1DLinearMonotoneCSpline)"/>
  </generic>
  !!]

contains

  subroutine Table_1D_Destroy(self)
    !!{RST
    Destroy a 1-D table.
    !!}
    use :: Numerical_Ranges, only : rangeLattice
    implicit none
    class(table1D), intent(inout) :: self

    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    self%lattice=rangeLattice()
    return
  end subroutine Table_1D_Destroy

  subroutine Table_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D table onto an absolute lattice. This is supported only for those table types which use uniformly-spaced
    internal abscissae---for all others this is an error.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice
    implicit none
    class  (table1D                         ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType
    !$GLC attributes unused :: self, lattice, tableCount, extrapolationType

    allocate(isComputed(0))
    call Error_Report('extension onto an absolute lattice is not supported for this table type'//{introspection:location})
    return
  end subroutine Table_1D_Extend

  subroutine Table_1D_Extend_Uniform(self,lattice,xValues,isComputed,tableCount,extrapolationType)
    !!{RST
    Worker used to extend 1-D tables which have uniformly-spaced *internal* abscissae. ``xValues`` must be the internal-coordinate
    abscissae of the points of ``lattice``---for example, for a logarithmically-spaced table these are the natural logarithms of
    the lattice points.

    This handles only the state held by ``table1D`` itself---the abscissae, the values, the lattice, and the extrapolation
    type. Each concrete table type must, on return, set its own spacing and reset any cached interpolation state.

    **The spacing must be taken from the lattice**, never evaluated as ``xValues(2)-xValues(1)``: the difference of two
    neighboring lattice points varies in its final bits with position along the lattice, so deriving the interpolation factor
    from it would change every interpolated value by of order one unit in the last place whenever the lower bound of the table
    moved---defeating the very reuse which extension exists to provide.

    Previously computed values are preserved by copying them into the index window which they occupy in the new table---the
    index offset is computed from the integer lattice indices, so no searching or floating-point comparison of abscissae is
    involved, and the preserved values (and their abscissae) are unchanged bit-for-bit.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice
    use :: Table_Labels    , only : extrapolationTypeExtrapolate
    implicit none
    class           (table1D                         ), intent(inout)                            :: self
    type            (rangeLattice                    ), intent(in   )                            :: lattice
    double precision                                  , intent(in   )             , dimension(:) :: xValues
    logical                                           , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                           , intent(in   ), optional                  :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional   , dimension(2) :: extrapolationType
    double precision                                  , allocatable             , dimension(:,:) :: yvPrevious
    integer                                                                                      :: tableCountActual, offset

    if (.not.lattice%isDefined()           ) call Error_Report('the lattice provided is not usable'      //{introspection:location})
    if (size(xValues) /= lattice%count     ) call Error_Report('abscissae provided do not match lattice' //{introspection:location})
    allocate(isComputed(lattice%count))
    isComputed=.false.
    offset    =0
    if     (                          &
         &   self%lattice%isDefined() &
         &  .and.                     &
         &   allocated(self%xv      ) &
         &  .and.                     &
         &   allocated(self%yv      ) &
         & ) then
       ! The table is already tabulated on a lattice. Verify that the new lattice is commensurate with, and contains, the
       ! existing one, and arrange to preserve the previously computed values.
       if (self%lattice%scheme    /= lattice%scheme   ) call Error_Report('table is tabulated using a different gridding scheme'                              //{introspection:location})
       if (self%lattice%pointsPer /= lattice%pointsPer) call Error_Report('table is tabulated using a different density of points'                            //{introspection:location})
       if (.not.lattice%covers(self%lattice)          ) call Error_Report('the new range does not contain the current range - tables can only be extended'    //{introspection:location})
       tableCountActual=size(self%yv,dim=2)
       if (present(tableCount)) then
          if (tableCount /= tableCountActual)           call Error_Report('the number of tables can not be changed when extending a table'                    //{introspection:location})
       end if
       offset                                        =self%lattice%indexMinimum-lattice%indexMinimum
       isComputed(offset+1:offset+self%lattice%count)=.true.
       call Move_Alloc(self%yv,yvPrevious)
    else
       tableCountActual=1
       if (present(tableCount)) tableCountActual=tableCount
       ! Nothing is being preserved, so reset the extrapolation type to the default.
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    ! Build the new table.
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    allocate(self%xv(lattice%count                 ))
    allocate(self%yv(lattice%count,tableCountActual))
    self%xv=xValues
    self%yv=0.0d0
    if (allocated(yvPrevious)) self%yv(offset+1:offset+size(yvPrevious,dim=1),:)=yvPrevious
    self%xCount        =lattice%count
    self%lattice       =lattice
    ! Set the extrapolation type if one was specified.
    if (present(extrapolationType)) self%extrapolationType=extrapolationType
    return
  end subroutine Table_1D_Extend_Uniform

  double precision function Table1D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a 1D table.
    !!}
    implicit none
    class  (table1D), intent(inout) :: self
    integer         , intent(in   ) :: i
    integer                         :: ii

    ii=i
    if (ii < 0) ii=ii+size(self%xv)+1
    Table1D_X=self%xv(ii)
    return
  end function Table1D_X

  function Table1D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 1D table.
    !!}
    implicit none
    class(table1D), intent(in   ) :: self
    double precision         , dimension(size(self%xv))  :: Table1D_Xs

    Table1D_Xs=self%xv
    return
  end function Table1D_Xs

  double precision function Table1D_Y(self,i,table)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value for a 1D table.
    !!}
    implicit none
    class  (table1D), intent(in   )           :: self
    integer         , intent(in   )           :: i
    integer         , intent(in   ), optional :: table
    integer                                   :: ii   , tableActual

    tableActual=1
    if (present(table)) tableActual=table
    ii=i
    if (ii < 0) ii=ii+size(self%xv)+1
    Table1D_Y=self%yv(ii,tableActual)
    return
  end function Table1D_Y

  function Table1D_Ys(self)
    !!{RST
    Return the :math:`y`-values for a 1D table.
    !!}
    implicit none
    class(table1D), intent(in   ) :: self
    double precision         , dimension(size(self%yv,dim=1),size(self%yv,dim=2)) :: Table1D_Ys

    Table1D_Ys=self%yv
    return
  end function Table1D_Ys

  subroutine Table_1D_Reverse(self,reversedSelf,table,precise)
    !!{RST
    Reverse a 1D table (i.e. swap :math:`x` and :math:`y` components). Optionally allows specification of which :math:`y` table to swap with.
    !!}
    use :: Array_Utilities        , only : Array_Is_Monotonic, Array_Reverse, directionDecreasing
    use :: Error                  , only : Error_Report
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    implicit none
    class  (table1D)             , intent(in   )           :: self
    class  (table1D), allocatable, intent(inout)           :: reversedSelf
    integer                      , intent(in   ), optional :: table
    logical                      , intent(in   ), optional :: precise
    integer                                                :: i           , tableActual

    if (present(precise).and.precise) call Error_Report('table cannot be precisely reversed'//{introspection:location})
    tableActual=1
    if (present(table)) tableActual=table
    if (.not.Array_Is_Monotonic(self%yv(:,tableActual))) call Error_Report('reversed table would not be monotonic'//{introspection:location})
    if (allocated(reversedSelf)) then
       call reversedSelf%destroy()
       deallocate(reversedSelf)
    end if
    allocate(table1DGeneric :: reversedSelf)
    select type (reversedSelf)
    type is (table1DGeneric)
       reversedSelf%xCount               =self        %xCount
       reversedSelf%yv                   =self        %ys    (             )
       reversedSelf%xv                   =reversedSelf%yv    (:,tableActual)
       reversedSelf%yv    (:,tableActual)=self        %xs    (             )
       ! If the table is monotonically decreasing when reversed, we will also need to switch the order.
       if (Array_Is_Monotonic(reversedSelf%xv,direction=directionDecreasing)) then
          reversedSelf%xv=Array_Reverse(reversedSelf%xv)
          do i=1,size(reversedSelf%yv,dim=2)
             reversedSelf%yv(:,i)=Array_Reverse(reversedSelf%yv(:,i))
          end do
       end if
       ! Copy the extrapolation option from the original table.
       reversedSelf%extrapolationType=self%extrapolationType
       ! Set linear interpolation.
       reversedSelf%interpolationType=GSL_Interp_Linear
       ! Build the interpolator.
       allocate(reversedSelf%interpolators(1)              )
       allocate(reversedSelf%interpolators(1)%interpolator_)
       reversedSelf%interpolators(1)%interpolator_          =interpolator(reversedSelf%xv,interpolationType=GSL_Interp_Linear,extrapolationType=self%extrapolationType(1))
       reversedSelf%interpolators(1)%interpolatorInitialized=.true.
    end select
    return
  end subroutine Table_1D_Reverse

  logical function Table1D_Is_Monotonic(self,direction,allowEqual,table)
    !!{RST
    Return true if a 1D table is monotonic. Optionally allows specification of the direction, and whether or not equal elements are allowed for monotonicity.
    !!}
    use :: Array_Utilities, only : Array_Is_Monotonic
    implicit none
    class  (table1D), intent(in   )           :: self
    integer         , intent(in   ), optional :: direction  , table
    logical         , intent(in   ), optional :: allowEqual
    integer                                   :: tableActual

    tableActual=1
    if (present(table)) tableActual=table
    Table1D_Is_Monotonic=Array_Is_Monotonic(self%yv(:,tableActual),direction,allowEqual)
    return
  end function Table1D_Is_Monotonic

  integer function Table1D_Size(self)
    !!{RST
    Return the size of a 1D table.
    !!}
    implicit none
    class(table1D), intent(in   ) :: self

    Table1D_Size=self%xCount
    return
  end function Table1D_Size

  function Table1D_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for trapezoidal integration on the table between limits ``x0`` and ``x1``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1D                        ), intent(inout)                               :: self
    double precision                                 , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction), intent(in   )           , pointer, optional :: integrand
    double precision                                 , dimension(size(self%xv))                    :: Table1D_Integration_Weights
    double precision                                                                               :: weight, lx0, lx1
    integer                                                                                        :: i

    if (x1 < x0           ) call Error_Report('inverted limits'//{introspection:location})
    if (present(integrand)) call Error_Report('integrands not supported'//{introspection:location})
    Table1D_Integration_Weights=0.0d0
    do i=2,size(self%xv)
       if (self%xv(i) <= x1 .and. self%xv(i-1) >= x0) then
          weight=self%xv(i)-self%xv(i-1)
       else if ((self%xv(i-1) < x1 .and. self%xv(i) > x1) .or. (self%xv(i) > x0 .and. self%xv(i-1) < x0)) then
          lx0=max(self%xv(i-1),x0)
          lx1=min(self%xv(i  ),x1)
          weight=lx1-lx0
       else
          weight=0.0d0
       end if
       Table1D_Integration_Weights(i-1:i)=Table1D_Integration_Weights(i-1:i)+0.5d0*weight
    end do
    return
  end function Table1D_Integration_Weights
  
  !![
  <workaround type="gfortran" PR="121537" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=121537" docformat="rst">
    <description>
    gfortran misses a defined-assignment of a component.
    </description>
  </workaround>
  !!]
  subroutine Table1D_Assignment(to,from)
    !!{RST
    Assignment operator for the ``table1D`` class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class  (table1D), intent(  out) :: to
    class  (table1D), intent(in   ) :: from
    integer                         :: i

    to%xCount           =from%xCount
    to%extrapolationType=from%extrapolationType
    to%lattice          =from%lattice
    if (allocated(from%xv)) then
       allocate(to%xv(size(from%xv)))
       to%xv=from%xv
    end if
    if (allocated(from%yv)) then
       allocate(to%yv(size(from%yv,dim=1),size(from%yv,dim=2)))
       to%yv=from%yv
    end if
    select type (from)
    class is (table1DGeneric)
       select type (to)
       class is (table1DGeneric)
          if (associated(to%interpolators)) deallocate(to%interpolators)
          if (associated(from%interpolators)) then
             allocate(to%interpolators(size(from%interpolators)))
             !![
	     <workaround type="gfortran" PR="57696" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=57696" docformat="rst">
	       <description>
	       Defined assignment for components not used when those are ALLOCATABLE
	       </description>
             !!]
             do i=1,size(from%interpolators)
                if (allocated(to%interpolators(i)%interpolator_)) deallocate(to%interpolators(i)%interpolator_)
                if (allocated(from%interpolators(i)%interpolator_)) then
                   allocate(to%interpolators(i)%interpolator_)
                   to%interpolators(i)%interpolator_          =from%interpolators(i)%interpolator_
                end if
                to   %interpolators(i)%interpolatorInitialized=from%interpolators(i)%interpolatorInitialized
             end do
             !![
	     </workaround>
             !!]
          end if
          to%xCount           =from%xCount
          to%extrapolationType=from%extrapolationType
          to%interpolationType=from%interpolationType
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLinearLinear)
       select type (to)
       class is (table1DLinearLinear)
          to%dxPrevious    =from%dxPrevious
          to%dyPrevious    =from%dyPrevious
          to%inverseDeltaX =from%inverseDeltaX
          to%xPrevious     =from%xPrevious
          to%yPrevious     =from%yPrevious
          to%dTablePrevious=from%dTablePrevious
          to%tablePrevious =from%tablePrevious
      class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLogarithmicLinear)
       select type (to)
       class is (table1DLogarithmicLinear)
          to%dxPrevious          =from%dxPrevious
          to%dyPrevious          =from%dyPrevious
          to%inverseDeltaX       =from%inverseDeltaX
          to%xPrevious           =from%xPrevious
          to%yPrevious           =from%yPrevious
          to%dTablePrevious      =from%dTablePrevious
          to%tablePrevious       =from%tablePrevious
          to%previousSet         =from%previousSet
          to%xLinearPrevious     =from%xLinearPrevious
          to%xLogarithmicPrevious=from%xLogarithmicPrevious
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLinearCSpline)
       select type (to)
       class is (table1DLinearCSpline)
          if (allocated(to%sv)) deallocate(to%sv)
          if (allocated(to%av)) deallocate(to%av)
          if (allocated(to%bv)) deallocate(to%bv)
          if (allocated(to%cv)) deallocate(to%cv)
          if (allocated(to%dv)) deallocate(to%dv)
          if (allocated(from%sv)) allocate(to%sv,source=from%sv)
          if (allocated(from%av)) allocate(to%av,source=from%av)
          if (allocated(from%bv)) allocate(to%bv,source=from%bv)
          if (allocated(from%cv)) allocate(to%cv,source=from%cv)
          if (allocated(from%dv)) allocate(to%dv,source=from%dv)
          to%dTablePrevious=from%dTablePrevious
          to%iPrevious     =from%iPrevious
          to%tablePrevious =from%tablePrevious
          to%deltaX        =from%deltaX
          to%inverseDeltaX =from%inverseDeltaX
          to%aPrevious     =from%aPrevious
          to%bPrevious     =from%bPrevious
          to%cPrevious     =from%cPrevious
          to%dPrevious     =from%dPrevious
          to%dxPrevious    =from%dxPrevious
          to%dyPrevious    =from%dyPrevious
          to%xPrevious     =from%xPrevious
          to%yPrevious     =from%yPrevious
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLogarithmicCSpline)
       select type (to)
       class is (table1DLogarithmicCSpline)
          if (allocated(to%sv)) deallocate(to%sv)
          if (allocated(to%av)) deallocate(to%av)
          if (allocated(to%bv)) deallocate(to%bv)
          if (allocated(to%cv)) deallocate(to%cv)
          if (allocated(to%dv)) deallocate(to%dv)
          if (allocated(from%sv)) allocate(to%sv,source=from%sv)
          if (allocated(from%av)) allocate(to%av,source=from%av)
          if (allocated(from%bv)) allocate(to%bv,source=from%bv)
          if (allocated(from%cv)) allocate(to%cv,source=from%cv)
          if (allocated(from%dv)) allocate(to%dv,source=from%dv)
          to%dTablePrevious      =from%dTablePrevious
          to%iPrevious           =from%iPrevious
          to%tablePrevious       =from%tablePrevious
          to%deltaX              =from%deltaX
          to%inverseDeltaX       =from%inverseDeltaX
          to%aPrevious           =from%aPrevious
          to%bPrevious           =from%bPrevious
          to%cPrevious           =from%cPrevious
          to%dPrevious           =from%dPrevious
          to%dxPrevious          =from%dxPrevious
          to%dyPrevious          =from%dyPrevious
          to%xPrevious           =from%xPrevious
          to%yPrevious           =from%yPrevious
          to%previousSet         =from%previousSet
          to%xLinearPrevious     =from%xLinearPrevious
          to%xLogarithmicPrevious=from%xLogarithmicPrevious
          to%xMinimum            =from%xMinimum
          to%xMaximum            =from%xMaximum
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLogarithmicMonotoneCSpline)
       select type (to)
       class is (table1DLogarithmicMonotoneCSpline)
          if (allocated(to%sv)) deallocate(to%sv)
          if (allocated(to%av)) deallocate(to%av)
          if (allocated(to%bv)) deallocate(to%bv)
          if (allocated(to%cv)) deallocate(to%cv)
          if (allocated(to%dv)) deallocate(to%dv)
          if (allocated(from%sv)) allocate(to%sv,source=from%sv)
          if (allocated(from%av)) allocate(to%av,source=from%av)
          if (allocated(from%bv)) allocate(to%bv,source=from%bv)
          if (allocated(from%cv)) allocate(to%cv,source=from%cv)
          if (allocated(from%dv)) allocate(to%dv,source=from%dv)
          to%dTablePrevious      =from%dTablePrevious
          to%iPrevious           =from%iPrevious
          to%tablePrevious       =from%tablePrevious
          to%deltaX              =from%deltaX
          to%inverseDeltaX       =from%inverseDeltaX
          to%aPrevious           =from%aPrevious
          to%bPrevious           =from%bPrevious
          to%cPrevious           =from%cPrevious
          to%dPrevious           =from%dPrevious
          to%dxPrevious          =from%dxPrevious
          to%dyPrevious          =from%dyPrevious
          to%xPrevious           =from%xPrevious
          to%yPrevious           =from%yPrevious
          to%previousSet         =from%previousSet
          to%xLinearPrevious     =from%xLinearPrevious
          to%xLogarithmicPrevious=from%xLogarithmicPrevious
          to%xMinimum            =from%xMinimum
          to%xMaximum            =from%xMaximum
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLinearMonotoneQuinticHermite)
       select type (to)
       class is (table1DLinearMonotoneQuinticHermite)
          call Table1D_Assignment_Monotone_Quintic_Hermite(to,from)
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DLogarithmicMonotoneQuinticHermite)
       select type (to)
       class is (table1DLogarithmicMonotoneQuinticHermite)
          call Table1D_Assignment_Monotone_Quintic_Hermite(to,from)
          to%previousSet         =from%previousSet
          to%xLinearPrevious     =from%xLinearPrevious
          to%xLogarithmicPrevious=from%xLogarithmicPrevious
          to%xMinimum            =from%xMinimum
          to%xMaximum            =from%xMaximum
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class is (table1DMonotoneCSpline)
       select type (to)
       class is (table1DMonotoneCSpline)
          if (allocated(to%av)) deallocate(to%av)
          if (allocated(to%bv)) deallocate(to%bv)
          if (allocated(to%cv)) deallocate(to%cv)
          if (allocated(from%av)) allocate(to%av,source=from%av)
          if (allocated(from%bv)) allocate(to%bv,source=from%bv)
          if (allocated(from%cv)) allocate(to%cv,source=from%cv)
          to%dTablePrevious      =from%dTablePrevious
          to%iPrevious           =from%iPrevious
          to%tablePrevious       =from%tablePrevious
          to%aPrevious           =from%aPrevious
          to%bPrevious           =from%bPrevious
          to%cPrevious           =from%cPrevious
          to%dPrevious           =from%dPrevious
          to%dxPrevious          =from%dxPrevious
          to%dyPrevious          =from%dyPrevious
          to%xPrevious           =from%xPrevious
          to%yPrevious           =from%yPrevious
       class default
          call Error_Report('mismatched types in assignment'//{introspection:location})
       end select
    class default
       call Error_Report('unsupported type in assignment'//{introspection:location})
    end select
    return
  end subroutine Table1D_Assignment

  subroutine Table1D_Assignment_Monotone_Quintic_Hermite(to,from)
    !!{RST
    Assign the components of a ``table1DLinearMonotoneQuinticHermite`` (other than those of ``table1D``, which
    ``Table1D_Assignment`` has already assigned).
    !!}
    implicit none
    class(table1DLinearMonotoneQuinticHermite), intent(inout) :: to
    class(table1DLinearMonotoneQuinticHermite), intent(in   ) :: from

    if (allocated(to  %qv)) deallocate(to%qv               )
    if (allocated(from%qv)) allocate  (to%qv,source=from%qv)
    to%latticeAnchored    =from%latticeAnchored
    to%latticeIndexMinimum=from%latticeIndexMinimum
    to%dTablePrevious     =from%dTablePrevious
    to%tablePrevious      =from%tablePrevious
    to%deltaX             =from%deltaX
    to%inverseDeltaX      =from%inverseDeltaX
    to%dxPrevious         =from%dxPrevious
    to%dyPrevious         =from%dyPrevious
    to%xPrevious          =from%xPrevious
    to%yPrevious          =from%yPrevious
    return
  end subroutine Table1D_Assignment_Monotone_Quintic_Hermite

  elemental subroutine table1dGenericObjectsDestructor(self)
    !!{RST
    Destructor for :galacticus-class:`table1dGenericObjects` objects.
    !!}
    implicit none
    type(table1dGenericObjects), intent(inout) :: self
    
    if (allocated(self%interpolator_)) deallocate(self%interpolator_)
    return
  end subroutine table1dGenericObjectsDestructor
  
  !![
  <workaround type="gfortran" PR="57696" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=57696" docformat="rst">
    <description>
    gfortran does not call the defined assignment of an allocatable component in an intrinsic assignment, so the
    ``interpolator_`` component would be copied without it. This procedure does the assignment by hand; once the PR is
    fixed, it can be removed and intrinsic assignment used.
    </description>
  </workaround>
  !!]
  subroutine table1dGenericObjectsAssignment(to,from)
    !!{RST
    Assignment operator for :galacticus-class:`table1dGenericObjects` objects.
    !!}
    implicit none
    class(table1dGenericObjects), intent(inout) :: to
    class(table1dGenericObjects), intent(in   ) :: from

    if (allocated(to%interpolator_)) deallocate(to%interpolator_)
    if (allocated(from%interpolator_)) then
       allocate(to%interpolator_)
       to%interpolator_=from%interpolator_
    end if
    to%interpolatorInitialized=from%interpolatorInitialized
    return
  end subroutine table1dGenericObjectsAssignment

  subroutine Table_Generic_1D_Destructor(self)
    !!{RST
    Destructor for 1-D generic tables.
    !!}
    implicit none
    type   (table1DGeneric), intent(inout) :: self
    integer                                :: i

    if (associated(self%interpolators)) then
       do i=1,size(self%interpolators)
          if (allocated(self%interpolators(i)%interpolator_)) deallocate(self%interpolators(i)%interpolator_)
       end do
       deallocate(self%interpolators)
       nullify   (self%interpolators)
    end if
    return
  end subroutine Table_Generic_1D_Destructor
  
  subroutine Table_Generic_1D_Create(self,x,tableCount,extrapolationType,interpolationType)
    !!{RST
    Create a 1-D generic table.
    !!}
    use :: Error                  , only : Error_Report
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    use :: Table_Labels           , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DGeneric                  )              , intent(inout)           :: self
    double precision                                  , dimension(:), intent(in   )           :: x
    integer                                                         , intent(in   ), optional :: interpolationType, tableCount
    type            (enumerationExtrapolationTypeType), dimension(2), intent(in   ), optional :: extrapolationType
    integer                                                                                   :: i
    !![
    <optionalArgument name="tableCount"        defaultsTo="1"                           />
    <optionalArgument name="extrapolationType" defaultsTo="extrapolationTypeExtrapolate"/>
    <optionalArgument name="interpolationType" defaultsTo="GSL_Interp_Linear"           />
    !!]
    
    ! Allocate arrays and construct the x-range.
    self%xCount=size(x)
    allocate(self%xv(size(x)            ))
    allocate(self%yv(size(x),tableCount_))
    self%xv               =x
    self%interpolationType=interpolationType_
    self%extrapolationType=extrapolationType_
    ! Validate extrapolation type.
    if (any(extrapolationType_ == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
    ! Allocate interpolators, and build if possible.
    if (interpolationType_ == GSL_Interp_Linear) then
       allocate(self%interpolators(1)              )
       allocate(self%interpolators(1)%interpolator_)
       self%interpolators(1)%interpolator_          =interpolator(self%xv,extrapolationType=self%extrapolationType,interpolationType=self%interpolationType)
       self%interpolators(1)%interpolatorInitialized=.true.
    else
       allocate(self%interpolators(tableCount_))
       do i=1,tableCount_
          self%interpolators(i)%interpolatorInitialized=.false.
       end do
    end if
    return
  end subroutine Table_Generic_1D_Create

  subroutine Table_Generic_1D_Destroy(self)
    !!{RST
    Destroy a generic 1-D table.
    !!}
    implicit none
    class(table1DGeneric), intent(inout) :: self

    if (associated(self%interpolators)) then
       deallocate(self%interpolators)
       nullify   (self%interpolators)
    end if
    call Table_1D_Destroy(self)
    return
  end subroutine Table_Generic_1D_Destroy

  subroutine Table_Generic_1D_Populate(self,y,table)
    !!{RST
    Populate a 1-D generic table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DGeneric)              , intent(inout)           :: self
    double precision                , dimension(:), intent(in   )           :: y
    integer                                       , intent(in   ), optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Validate the input.
    if (.not.allocated(self%yv)       ) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y)) call Error_Report("provided y array is of wrong size"    //{introspection:location})
    ! Store the y values.
    self%yv(:,table_)=y
    return
  end subroutine Table_Generic_1D_Populate

  subroutine Table_Generic_1D_Populate_Single(self,y,i,table)
    !!{RST
    Populate a single element of a 1-D generic table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DGeneric), intent(inout)           :: self
    double precision                , intent(in   )           :: y
    integer                         , intent(in   )           :: i
    integer                         , intent(in   ), optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Validate the input.
    if (.not.allocated(self%yv)           ) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})
    ! Store the y values.
    self%yv(i,table_)=y
    return
  end subroutine Table_Generic_1D_Populate_Single

  subroutine Table_Generic_1D_Interpolator_Initialize(self,table)
    !!{RST
    Initialize an interpolator.
    !!}
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    implicit none
    class  (table1DGeneric), intent(inout) :: self
    integer                , intent(in   ) :: table

    if (self%interpolationType == GSL_Interp_Linear) return
    if (.not.self%interpolators(table)%interpolatorInitialized) then
       allocate(self%interpolators(table)%interpolator_)
       self%interpolators(table)%interpolator_          =interpolator(self%xv,self%yv(:,table),extrapolationType=self%extrapolationType,interpolationType=self%interpolationType)
       self%interpolators(table)%interpolatorInitialized=.true.
    end if
    return
  end subroutine Table_Generic_1D_Interpolator_Initialize
  
  double precision function Table_Generic_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform generic interpolation in a generic 1D table.
    !!}
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    implicit none
    class           (table1DGeneric), intent(inout)           :: self
    double precision                , intent(in   )           :: x
    integer                         , intent(in   ), optional :: table
    integer                         , intent(  out), optional :: status
    integer                                                   :: interpolator_
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    call self%interpolatorInitialize(table_)
    if (self%interpolationType == GSL_Interp_Linear) then
       interpolator_=1
    else
       interpolator_=table_
    end if
    Table_Generic_1D_Interpolate=self%interpolators(interpolator_)%interpolator_%interpolate(self%xEffective(x,status),self%yv(:,table_))
    return
  end function Table_Generic_1D_Interpolate
  
  double precision function Table_Generic_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform generic interpolation in a generic 1D table.
    !!}
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    implicit none
    class           (table1DGeneric), intent(inout)           :: self
    double precision                , intent(in   )           :: x
    integer                         , intent(in   ), optional :: table
    integer                         , intent(  out), optional :: status
    integer                                                   :: interpolator_
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]
    
    ! Beyond the range of the table, with "fix" or "zero" extrapolation, the gradient is zero. This is tested before the memoized
    ! result is used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Generic_1D_Interpolate_Gradient=0.0d0
       return
    end if
    call self%interpolatorInitialize(table_)
    if (self%interpolationType == GSL_Interp_Linear) then
       interpolator_=1
    else
       interpolator_=table_
    end if
    Table_Generic_1D_Interpolate_Gradient=self%interpolators(interpolator_)%interpolator_%derivative(self%xEffective(x,status),self%yv(:,table_))
    return
  end function Table_Generic_1D_Interpolate_Gradient

  double precision function Table_Generic_1D_Interpolate_Second_Gradient(self,x,table)
    !!{RST
    Perform generic interpolation in a generic 1D table.
    !!}
    use :: Numerical_Interpolation, only : GSL_Interp_Linear
    implicit none
    class           (table1DGeneric), intent(inout)           :: self
    double precision                , intent(in   )           :: x
    integer                         , intent(in   ), optional :: table
    integer                                                   :: interpolator_
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]
    
    call self%interpolatorInitialize(table_)
    if (self%interpolationType == GSL_Interp_Linear) then
       interpolator_=1
    else
       interpolator_=table_
    end if
    Table_Generic_1D_Interpolate_Second_Gradient=self%interpolators(interpolator_)%interpolator_%secondDerivative(self%xEffective(x),self%yv(:,table_))
    return
  end function Table_Generic_1D_Interpolate_Second_Gradient

  subroutine Table_Generic_1D_Interpolator_Reinitialize(self)
    !!{RST
    Reinitialize the interpolator.
    !!}
    implicit none
    class  (table1DGeneric), intent(inout) :: self
    integer                                :: i

    if (.not.associated(self%interpolators)) return
    do i=1,size(self%interpolators)
       if (allocated(self%interpolators(i)%interpolator_)) call self%interpolators(i)%interpolator_%GSLReallocate()
    end do
    return
  end subroutine Table_Generic_1D_Interpolator_Reinitialize

  subroutine Table_Generic_1D_Interpolator_Deep_Copy(self)
    !!{RST
    Deep copy the interpolator.
    !!}
    implicit none
    class  (table1DGeneric       ), intent(inout)               :: self
    type   (table1dGenericObjects), pointer      , dimension(:) :: interpolators
    integer                                                     :: i
    
    if (.not.associated(self%interpolators)) return
    interpolators => self%interpolators
    nullify(self%interpolators)
    allocate(self%interpolators(size(interpolators)))
    do i=1,size(interpolators)
       allocate(self%interpolators(i)%interpolator_)
       self%interpolators(i)=interpolators(i)
    end do
    call self%interpolatorReinitialize()
    do i=1,size(interpolators)
       if (allocated(interpolators(i)%interpolator_)) deallocate(interpolators(i)%interpolator_)
    end do
    deallocate(interpolators)
    return
  end subroutine Table_Generic_1D_Interpolator_Deep_Copy

  subroutine Table_Linear_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D linear table.
    !!}
    use :: Error            , only : Error_Report
    use :: Numerical_Ranges , only : Make_Range                  , rangeTypeLinear      , rangeLattice
    use :: Table_Labels     , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DLinearLinear             ), intent(inout)                         :: self
    double precision                                  , intent(in   )                         :: xMaximum         , xMinimum
    integer                                           , intent(in   )                         :: xCount
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                                                   :: tableCountActual

    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Discard any lattice on which the table was previously tabulated - the abscissae are being rebuilt from the given range.
    self%lattice=rangeLattice()
    ! Allocate arrays and construct the x-range.
    self%xCount=xCount
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    allocate(self%xv(xCount                 ))
    allocate(self%yv(xCount,tableCountActual))
    self%xv            =Make_Range(xMinimum,xMaximum,xCount,rangeType=rangeTypeLinear)
    self%inverseDeltaX =1.0d0/(self%xv(2)-self%xv(1))
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    ! Set extrapolation type.
    if (present(extrapolationType)) then
       self%extrapolationType=extrapolationType
    else
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_Linear_1D_Create

  subroutine Table_Linear_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D linear table onto an absolute lattice. Since the abscissae of such a table are uniformly spaced in :math:`x`,
    only the ``perUnit`` gridding scheme is applicable.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerUnit
    implicit none
    class  (table1DLinearLinear             ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if (lattice%scheme /= gridSchemePerUnit) call Error_Report('a linearly-spaced table requires a `perUnit` gridding scheme'//{introspection:location})
    call Table_1D_Extend_Uniform(self,lattice,lattice%values(),isComputed,tableCount,extrapolationType)
    ! The spacing comes from the lattice - see `Table_1D_Extend_Uniform`.
    self%inverseDeltaX =1.0d0/lattice%step()
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    return
  end subroutine Table_Linear_1D_Extend

  subroutine Table_Linear_1D_Populate(self,y,table)
    !!{RST
    Populate a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearLinear)              , intent(inout)           :: self
    double precision                     , dimension(:), intent(in   )           :: y
    integer                                            , intent(in   ), optional :: table
    integer                                                                      :: tableActual

    ! Validate the input.
    if (.not.allocated(self%yv)       ) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y)) call Error_Report("provided y array is of wrong size"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Reset all previously stored values.
    self% tablePrevious=-1
    self%dTablePrevious=-1

    ! Store the y values.
    self%yv(:,tableActual)=y
    return
  end subroutine Table_Linear_1D_Populate

  subroutine Table_Linear_1D_Populate_Single(self,y,i,table)
    !!{RST
    Populate a single element of a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearLinear), intent(inout)           :: self
    double precision                     , intent(in   )           :: y
    integer                              , intent(in   )           :: i
    integer                              , intent(in   ), optional :: table
    integer                                                        :: tableActual

    ! Validate the input.
    if (.not.allocated(self%yv)           ) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Reset all previously stored values.
    self% tablePrevious=-1
    self%dTablePrevious=-1

    ! Store the y values.
    self%yv(i,tableActual)=y
    return
  end subroutine Table_Linear_1D_Populate_Single

  integer function Table_Uniform_Interval(coordinate,abscissae,inverseDelta,lattice) result(i)
    !!{RST
    Return the index, ``i``, of the interval, :math:`[x_i,x_{i+1})`, of a table with uniformly-spaced (internal) ``abscissae``,
    and inverse spacing ``inverseDelta``, which contains ``coordinate``. The coordinate must lie within the tabulated range; the
    interval found is limited to those which exist, so that the upper end of the range falls in the final interval.

    Where the table is built on an absolute ``lattice`` the interval is *not* found from the offset relative to the first point
    of the table, :math:`x-x_1`, since the rounding of that offset depends on the lower limit of the table. When the coordinate
    is (within rounding) a tabulated point it could then be placed at :math:`h\approx 1` in the interval below in one table, and
    at :math:`h=0` in its own interval in another table on the same lattice which happens to begin elsewhere. The interpolated
    value then differs in its final bits, and the interpolated gradient may be that of a different interval altogether. Such
    coincidences are not rare: another tabulation on a commensurate lattice evaluates this one at exactly its tabulated points.
    Instead the interval is found from the absolute lattice index of the coordinate, and then corrected against the tabulated
    points themselves (to account for the product :math:`x/\Delta x` rounding to either side of an integer). The tabulated
    points are bit-identical in any table on the same lattice, so the interval found depends only on the coordinate, and not on
    the range spanned by the table.
    !!}
    implicit none
    double precision              , intent(in   )               :: coordinate, inverseDelta
    double precision              , intent(in   ), dimension(:) :: abscissae
    type            (rangeLattice), intent(in   )               :: lattice
    integer                                                     :: count

    count=size(abscissae)
    if (lattice%isDefined()) then
       i=floor(coordinate*inverseDelta)-lattice%indexMinimum+1
       i=max(min(i,count-1),1)
       if      (i < count-1 .and. coordinate >= abscissae(i+1)) then
          i=i+1
       else if (i > 1       .and. coordinate <  abscissae(i  )) then
          i=i-1
       end if
    else
       i=max(min(int((coordinate-abscissae(1))*inverseDelta)+1,count-1),1)
    end if
    return
  end function Table_Uniform_Interval

  double precision function Table_Linear_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    use :: Table_Labels, only : extrapolationTypeZero
    implicit none
    class           (table1DLinearLinear), intent(inout)           :: self
    double precision                     , intent(in   )           :: x
    integer                              , intent(in   ), optional :: table
    integer                              , intent(  out), optional :: status
    integer                                                        :: i    , tableActual
    double precision                                               :: h    , xEffective

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    xEffective=self%xEffective(x,status)
    if (xEffective /= self%xPrevious .or. tableActual /= self%tablePrevious) then
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          if (self%extrapolationType(1) == extrapolationTypeZero) then
             Table_Linear_1D_Interpolate=0.0d0
             return
          end if
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          if (self%extrapolationType(2) == extrapolationTypeZero) then
             Table_Linear_1D_Interpolate=0.0d0
             return
          end if
          i=self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Compute the interpolating factor.
       h=(xEffective-self%xv(i))*self%inverseDeltaX
       ! Interpolate in the table.
       self%xPrevious    =xEffective
       self%tablePrevious=tableActual
       self%    yPrevious=self%yv(i,tableActual)*(1.0d0-h)+self%yv(i+1,tableActual)*h
    end if
    ! Interpolate in the table.
    Table_Linear_1D_Interpolate=self%yPrevious
    return
  end function Table_Linear_1D_Interpolate

  double precision function Table_Linear_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    use :: Table_Labels, only : extrapolationTypeZero
    implicit none
    class           (table1DLinearLinear), intent(inout)           :: self
    double precision                     , intent(in   )           :: x
    integer                              , intent(in   ), optional :: table
    integer                              , intent(  out), optional :: status
    integer                                                        :: i         , tableActual
    double precision                                               :: xEffective

    ! Determine which table to use.
    ! Beyond the range of the table, with "fix" or "zero" extrapolation, the gradient is zero. This is tested before the memoized
    ! result is used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Linear_1D_Interpolate_Gradient=0.0d0
       return
    end if
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    xEffective=self%xEffective(x,status)
    if (xEffective /= self%dxPrevious .or. tableActual /= self%dTablePrevious) then
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          if (self%extrapolationType(1) == extrapolationTypeZero) then
             Table_Linear_1D_Interpolate_Gradient=0.0d0
             return
          end if
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          if (self%extrapolationType(2) == extrapolationTypeZero) then
             Table_Linear_1D_Interpolate_Gradient=0.0d0
             return
          end if
          i=self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Interpolate in the table.
       self%dxPrevious    =xEffective
       self%dTablePrevious=tableActual
       self%    dyPrevious=(self%yv(i+1,tableActual)-self%yv(i,tableActual))*self%inverseDeltaX
    end if
    Table_Linear_1D_Interpolate_Gradient=self%dyPrevious
    return
  end function Table_Linear_1D_Interpolate_Gradient

  subroutine Table_Logarithmic_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D logarithmic table.
    !!}
    implicit none
    class           (table1DLogarithmicLinear        ), intent(inout)                         :: self
    double precision                                  , intent(in   )                         :: xMaximum         , xMinimum
    integer                                           , intent(in   )                         :: xCount
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType

    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    ! Call the creator for linear tables with the logarithms of the input x range.
    call self%table1DLinearLinear%create(log(xMinimum),log(xMaximum),xCount,tableCount,extrapolationType)
    return
  end subroutine Table_Logarithmic_1D_Create

  subroutine Table_Logarithmic_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D logarithmic table onto an absolute lattice. Since the abscissae of such a table are uniformly spaced in
    :math:`\log x`, only the logarithmic gridding schemes are applicable.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerDecade, gridSchemePerOctave
    implicit none
    class  (table1DLogarithmicLinear        ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if     (                                       &
         &   lattice%scheme /= gridSchemePerDecade &
         &  .and.                                  &
         &   lattice%scheme /= gridSchemePerOctave &
         & ) call Error_Report('a logarithmically-spaced table requires a `perDecade` or `perOctave` gridding scheme'//{introspection:location})
    ! The internal abscissae of this table type are the natural logarithms of the tabulation points.
    call Table_1D_Extend_Uniform(self,lattice,lattice%valuesLogarithmic(),isComputed,tableCount,extrapolationType)
    ! The spacing comes from the lattice - see `Table_1D_Extend_Uniform`.
    self%inverseDeltaX       =1.0d0/lattice%stepLogarithmic()
    self%tablePrevious       =-1
    self%dTablePrevious      =-1
    self%xPrevious           =-1.0d0
    self%dxPrevious          =-1.0d0
    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    return
  end subroutine Table_Logarithmic_1D_Extend

  double precision function Table_Logarithmic_1D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a logarithmic 1D table.
    !!}
    implicit none
    class  (table1DLogarithmicLinear), intent(inout) :: self
    integer                          , intent(in   ) :: i

    Table_Logarithmic_1D_X=exp(self%table1DLinearLinear%x(i))
    return
  end function Table_Logarithmic_1D_X

  function Table_Logarithmic_1D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicLinear), intent(in   )             :: self
    double precision                          , dimension(size(self%xv))  :: Table_Logarithmic_1D_Xs

    Table_Logarithmic_1D_Xs=exp(self%table1DLinearLinear%xs())
    return
  end function Table_Logarithmic_1D_Xs

  double precision function Table_Logarithmic_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicLinear), intent(inout)           :: self
    double precision                          , intent(in   )           :: x
    integer                                   , intent(in   ), optional :: table
    integer                                   , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_1D_Interpolate=self%table1DLinearLinear%interpolate(self%xLogarithmicPrevious,table,status)
    return
  end function Table_Logarithmic_1D_Interpolate

  double precision function Table_Logarithmic_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicLinear), intent(inout)           :: self
    double precision                          , intent(in   )           :: x
    integer                                   , intent(in   ), optional :: table
    integer                                   , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_1D_Interpolate_Gradient=self%table1DLinearLinear%interpolateGradient(self%xLogarithmicPrevious,table,status)/x
    return
  end function Table_Logarithmic_1D_Interpolate_Gradient

  function Table_Logarithmic_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for trapezoidal integration on the table between limits ``x0`` and ``x1``.
    !!}
    use :: Error     , only : Error_Report
    use :: Numerical_Integration, only : integrator
    implicit none
    class           (table1DLogarithmicLinear       ), intent(inout)                               :: self
    double precision                                 , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction), intent(in   )           , pointer, optional :: integrand
    double precision                                 , dimension(size(self%xv))                    :: Table_Logarithmic_Integration_Weights
    double precision                                 , parameter                                   :: logTolerance                         =1.0d-12
    double precision                                                                               :: gradientTerm                                 , lx0        , &
         &                                                                                            lx1                                          , factor0    , &
         &                                                                                            factor1
    integer                                                                                        :: i
    type            (integrator                     )                                              :: integrator0                                  , integrator1

    if (x1 < x0) call Error_Report('inverted limits'//{introspection:location})
    integrator0=integrator(factor0Integrand,toleranceRelative=1.0d-4)
    integrator1=integrator(factor1Integrand,toleranceRelative=1.0d-4)
    Table_Logarithmic_Integration_Weights=0.0d0
    do i=2,size(self%xv)
       ! Evaluate integration range for this interval of the table.
       if (self%xv(i) <= log(x1) .and. self%xv(i-1) >= log(x0)) then
          lx0=self%xv(i-1)
          lx1=self%xv(i  )
       else if ((self%xv(i-1) < log(x1) .and. self%xv(i) > log(x1)) .or. (self%xv(i) > log(x0) .and. self%xv(i-1) < log(x0))) then
          lx0=max(self%xv(i-1),log(x0))
          lx1=min(self%xv(i  ),log(x1))
       else
          cycle
       end if
       ! Proceed only for non-zero ranges. Add some tolerance to avoid attempting to evaluate for tiny ranges which arise from
       ! numerical imprecision.
       if (lx1 > lx0+logTolerance) then
          if (present(integrand)) then
             ! An integrand is given, numerically integrate the relevant terms over the integrand.
             factor0=integrator0%integrate(lx0,lx1)
             factor1=integrator1%integrate(lx0,lx1)
             Table_Logarithmic_Integration_Weights        (i-1) &
                  & =Table_Logarithmic_Integration_Weights(i-1) &
                  & +factor0                                    &
                  & -factor1
             Table_Logarithmic_Integration_Weights        (i  ) &
                  & =Table_Logarithmic_Integration_Weights(i  ) &
                  & +factor1
          else
             ! No additional integrand, use analytic solution.
             gradientTerm=(exp(lx1)*((lx1-lx0)-1.0d0)+exp(lx0))/(lx1-lx0)
             Table_Logarithmic_Integration_Weights(i-1)=Table_Logarithmic_Integration_Weights(i-1)+max((exp(lx1)-exp(lx0))-gradientTerm,0.0d0)
             Table_Logarithmic_Integration_Weights(i  )=Table_Logarithmic_Integration_Weights(i  )+max(                   +gradientTerm,0.0d0)
          end if
       end if
    end do
    return

  contains

    double precision function factor0Integrand(logx)
      !!{RST
      Integrand used to evaluate integration weights over logarithmically spaced tables
      !!}
      implicit none
      double precision, intent(in   ) :: logx
      double precision                :: x

      x=exp(logx)
      factor0Integrand=x*integrand(x)
      return
    end function factor0Integrand

    double precision function factor1Integrand(logx)
      !!{RST
      Integrand used to evaluate integration weights over logarithmically spaced tables
      !!}
      implicit none
      double precision, intent(in   ) :: logx
      double precision                :: x

      x=exp(logx)
      factor1Integrand=x*integrand(x)*(logx-self%xv(i-1))/(self%xv(i)-self%xv(i-1))
      return
    end function factor1Integrand

  end function Table_Logarithmic_Integration_Weights

  subroutine Table_Logarithmic_1D_Reverse(self,reversedSelf,table,precise)
    !!{RST
    Reverse a 1D logarithmic-linear table (i.e. swap :math:`x` and :math:`y` components). Optionally allows specification of which :math:`y` table to swap with.
    !!}
    use :: Array_Utilities, only : Array_Is_Monotonic, Array_Reverse, directionDecreasing
    use :: Error          , only : Error_Report
    implicit none
    class  (table1DLogarithmicLinear)             , intent(in   )           :: self
    class  (table1D                 ), allocatable, intent(inout)           :: reversedSelf
    integer                                       , intent(in   ), optional :: table
    logical                                       , intent(in   ), optional :: precise
    integer                                                                 :: i           , tableActual
    !$GLC attributes unused :: precise

    tableActual=1
    if (present(table)) tableActual=table
    if (.not.Array_Is_Monotonic(self%yv(:,tableActual))) call Error_Report('reversed table would not be monotonic'//{introspection:location})
    if (allocated(reversedSelf)) then
       call reversedSelf%destroy()
       deallocate(reversedSelf)
    end if
    allocate(table1DNonUniformLinearLogarithmic :: reversedSelf)
    select type (reversedSelf)
    type is (table1DNonUniformLinearLogarithmic)
       call reversedSelf%create(self%yv(:,tableActual),size(self%yv,dim=2),extrapolationType=self%extrapolationType)
       reversedSelf%yv               =self%yv
       reversedSelf%yv(:,tableActual)=self%xv
        ! If the table is monotonically decreasing when reversed, we will also need to switch the order.
       if (Array_Is_Monotonic(reversedSelf%xv,direction=directionDecreasing)) then
          reversedSelf%xv(:)=Array_Reverse(reversedSelf%xv(:))
          do i=1,size(reversedSelf%yv,dim=2)
             reversedSelf%yv(:,i)=Array_Reverse(reversedSelf%yv(:,i))
          end do
       end if
    end select
    return
  end subroutine Table_Logarithmic_1D_Reverse

  subroutine Table_Linear_CSpline_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D linear table.
    !!}
    use :: Error            , only : Error_Report
    use :: Numerical_Ranges , only : Make_Range                  , rangeTypeLinear      , rangeLattice
    use :: Table_Labels     , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DLinearCSpline            ), intent(inout)                         :: self
    double precision                                  , intent(in   )                         :: xMaximum         , xMinimum
    integer                                           , intent(in   )                         :: xCount
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                                                   :: tableCountActual

    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Discard any lattice on which the table was previously tabulated - the abscissae are being rebuilt from the given range.
    self%lattice=rangeLattice()
    ! Allocate arrays and construct the x-range.
    self%xCount=xCount
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    if (allocated(self%sv)) deallocate(self%sv)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    if (allocated(self%dv)) deallocate(self%dv)
    allocate(self%xv(xCount                   ))
    allocate(self%yv(xCount  ,tableCountActual))
    allocate(self%sv(xCount  ,tableCountActual))
    allocate(self%av(xCount-1,tableCountActual))
    allocate(self%bv(xCount-1,tableCountActual))
    allocate(self%cv(xCount-1,tableCountActual))
    allocate(self%dv(xCount-1,tableCountActual))
    self%xv            =Make_Range(xMinimum,xMaximum,xCount,rangeType=rangeTypeLinear)
    self%       deltaX =self%xv(2)-self%xv(1)
    self%inverseDeltaX =1.0d0/self%deltaX
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%iPrevious     =-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    ! Set extrapolation type.
    if (present(extrapolationType)) then
       if (any(extrapolationType == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
       self%extrapolationType=extrapolationType
    else
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_Linear_CSpline_1D_Create

  subroutine Table_1D_CSpline_Extend_Uniform(self,lattice,xValues,deltaX,isComputed,tableCount,extrapolationType)
    !!{RST
    Worker used to extend cubic-spline 1-D tables which have uniformly-spaced *internal* abscissae, onto an absolute lattice.

    Note what is and is not preserved here. The tabulated values *are* preserved, and they are the expensive part---this is what
    makes extension worthwhile. The spline coefficients are **not**: a cubic spline is not local, so every coefficient depends on
    every tabulated value, and adding points at either end changes the interpolant everywhere. They are therefore discarded and
    reallocated, to be rebuilt when the table is next populated. The consequence, which callers must accept, is that extending a
    cubic-spline table preserves its tabulated values exactly but *not* the values it interpolates between them---unlike a
    linearly-interpolated table, where interpolation is local and extension changes nothing on the overlap.
    !!}
    use :: Numerical_Ranges, only : rangeLattice
    implicit none
    class           (table1DLinearCSpline            ), intent(inout)                            :: self
    type            (rangeLattice                    ), intent(in   )                            :: lattice
    double precision                                  , intent(in   )             , dimension(:) :: xValues
    double precision                                  , intent(in   )                            :: deltaX
    logical                                           , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                           , intent(in   ), optional                  :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional   , dimension(2) :: extrapolationType

    call Table_1D_Extend_Uniform(self,lattice,xValues,isComputed,tableCount,extrapolationType)
    ! The spacing comes from the lattice - see `Table_1D_Extend_Uniform`. Note that the creator for this type takes it as
    ! `xv(2)-xv(1)`, which is exactly what must not be done here.
    self%       deltaX =      deltaX
    self%inverseDeltaX =1.0d0/deltaX
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%iPrevious     =-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    return
  end subroutine Table_1D_CSpline_Extend_Uniform

  subroutine Table_1D_CSpline_Coefficients(self)
    !!{RST
    Discard and reallocate the spline coefficients of a cubic-spline table after its range has changed---see
    ``Table_1D_CSpline_Extend_Uniform`` for why they are not preserved. The shapes here must match those used by the creator of
    the corresponding table type exactly: ``Table_Linear_Monotone_CSpline_1D_Compute_Spline`` writes to ``av`` one element
    beyond the number of intervals, so a monotonic table allocates ``av`` with one row *more* than the others, and uses neither
    ``sv`` nor ``dv``. This is why the monotonic variants have their own allocator below rather than sharing this one.
    !!}
    implicit none
    class  (table1DLinearCSpline), intent(inout) :: self
    integer                                      :: countPoints, countTables

    countPoints=size(self%yv,dim=1)
    countTables=size(self%yv,dim=2)
    if (allocated(self%sv)) deallocate(self%sv)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    if (allocated(self%dv)) deallocate(self%dv)
    allocate(self%sv(countPoints  ,countTables))
    allocate(self%av(countPoints-1,countTables))
    allocate(self%bv(countPoints-1,countTables))
    allocate(self%cv(countPoints-1,countTables))
    allocate(self%dv(countPoints-1,countTables))
    return
  end subroutine Table_1D_CSpline_Coefficients

  subroutine Table_1D_Monotone_CSpline_Coefficients(self)
    !!{RST
    As ``Table_1D_CSpline_Coefficients``, but using the array shapes of the monotonic cubic-spline creator: ``av`` carries one
    entry per point rather than per interval, and ``sv`` and ``dv`` are unused.
    !!}
    implicit none
    class  (table1DLinearMonotoneCSpline), intent(inout) :: self
    integer                                              :: countPoints, countTables

    countPoints=size(self%yv,dim=1)
    countTables=size(self%yv,dim=2)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    allocate(self%av(countPoints  ,countTables))
    allocate(self%bv(countPoints-1,countTables))
    allocate(self%cv(countPoints-1,countTables))
    return
  end subroutine Table_1D_Monotone_CSpline_Coefficients

  subroutine Table_Linear_CSpline_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D linearly-spaced cubic-spline table onto an absolute lattice. Since the abscissae of such a table are uniformly
    spaced in :math:`x`, only the ``perUnit`` gridding scheme is applicable.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerUnit
    implicit none
    class  (table1DLinearCSpline            ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if (lattice%scheme /= gridSchemePerUnit) call Error_Report('a linearly-spaced table requires a `perUnit` gridding scheme'//{introspection:location})
    call Table_1D_CSpline_Extend_Uniform(self,lattice,lattice%values(),lattice%step(),isComputed,tableCount,extrapolationType)
    call Table_1D_CSpline_Coefficients   (self)
    return
  end subroutine Table_Linear_CSpline_1D_Extend

  subroutine Table_Linear_Monotone_CSpline_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D linearly-spaced monotonic cubic-spline table onto an absolute lattice. This differs from
    ``Table_Linear_CSpline_1D_Extend`` only in the shapes of the spline coefficient arrays.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerUnit
    implicit none
    class  (table1DLinearMonotoneCSpline    ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if (lattice%scheme /= gridSchemePerUnit) call Error_Report('a linearly-spaced table requires a `perUnit` gridding scheme'//{introspection:location})
    call Table_1D_CSpline_Extend_Uniform      (self,lattice,lattice%values(),lattice%step(),isComputed,tableCount,extrapolationType)
    call Table_1D_Monotone_CSpline_Coefficients(self)
    return
  end subroutine Table_Linear_Monotone_CSpline_1D_Extend

  subroutine Table_Logarithmic_CSpline_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D logarithmically-spaced cubic-spline table onto an absolute lattice.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerDecade, gridSchemePerOctave
    implicit none
    class  (table1DLogarithmicCSpline       ), intent(inout)                            :: self
    type   (rangeLattice                    ), intent(in   )                            :: lattice
    logical                                  , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                  , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if     (                                       &
         &   lattice%scheme /= gridSchemePerDecade &
         &  .and.                                  &
         &   lattice%scheme /= gridSchemePerOctave &
         & ) call Error_Report('a logarithmically-spaced table requires a `perDecade` or `perOctave` gridding scheme'//{introspection:location})
    ! The internal abscissae of this table type are the natural logarithms of the tabulation points.
    call Table_1D_CSpline_Extend_Uniform(self,lattice,lattice%valuesLogarithmic(),lattice%stepLogarithmic(),isComputed,tableCount,extrapolationType)
    call Table_1D_CSpline_Coefficients   (self)
    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    ! The end points are cached for rapid look-up. They are evaluated from the stored internal abscissae, exactly as the creator
    ! does, and deliberately *not* from `lattice%minimum()`/`%maximum()`: the internal abscissae of this table type are the
    ! natural logarithms of the lattice points, so `x(i)` returns exp(xv(i)) for every interior point, and 2**(k/N) is not
    ! bit-identical to exp((k/N)ln2). Taking the end points from the lattice would make them disagree with the same points seen
    ! from a table whose range extends past them - which is precisely the invariance extension exists to provide.
    self%xMinimum            =exp(self%xv(          1))
    self%xMaximum            =exp(self%xv(self%xCount))
    return
  end subroutine Table_Logarithmic_CSpline_1D_Extend

  subroutine Table_Logarithmic_Monotone_CSpline_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D logarithmically-spaced monotonic cubic-spline table onto an absolute lattice. This duplicates
    ``Table_Logarithmic_CSpline_1D_Extend`` because the monotonic variant descends from ``table1DLinearMonotoneCSpline`` rather
    than from ``table1DLogarithmicCSpline``, exactly as their creators are duplicated for the same reason.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerDecade, gridSchemePerOctave
    implicit none
    class  (table1DLogarithmicMonotoneCSpline), intent(inout)                            :: self
    type   (rangeLattice                     ), intent(in   )                            :: lattice
    logical                                   , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                   , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType ), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if     (                                       &
         &   lattice%scheme /= gridSchemePerDecade &
         &  .and.                                  &
         &   lattice%scheme /= gridSchemePerOctave &
         & ) call Error_Report('a logarithmically-spaced table requires a `perDecade` or `perOctave` gridding scheme'//{introspection:location})
    ! The internal abscissae of this table type are the natural logarithms of the tabulation points.
    call Table_1D_CSpline_Extend_Uniform       (self,lattice,lattice%valuesLogarithmic(),lattice%stepLogarithmic(),isComputed,tableCount,extrapolationType)
    call Table_1D_Monotone_CSpline_Coefficients(self)
    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    ! See `Table_Logarithmic_CSpline_1D_Extend` for why the end points come from the stored abscissae, not from the lattice.
    self%xMinimum            =exp(self%xv(          1))
    self%xMaximum            =exp(self%xv(self%xCount))
    return
  end subroutine Table_Logarithmic_Monotone_CSpline_1D_Extend

  subroutine Table_Linear_CSpline_1D_Destroy(self)
    !!{RST
    Destroy a linear cubic-spline 1-D table.
    !!}
    implicit none
    class(table1DLinearCSpline), intent(inout) :: self

    call Table_1D_Destroy(self)
    if (allocated(self%sv)) deallocate(self%sv)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    if (allocated(self%dv)) deallocate(self%dv)
    return
  end subroutine Table_Linear_CSpline_1D_Destroy

  subroutine Table_Linear_CSpline_1D_Populate(self,y,table,computeSpline)
    !!{RST
    Populate a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearCSpline)              , intent(inout)           :: self
    double precision                      , dimension(:), intent(in   )           :: y
    integer                                             , intent(in   ), optional :: table
    logical                                             , intent(in   ), optional :: computeSpline
    integer                                                                       :: tableActual
    logical                                                                       :: computeSplineActual

    ! Validate the input.
    if (.not.(allocated(self%yv).and.allocated(self%sv))) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y)                  ) call Error_Report("provided y array is of wrong size"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(:,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Linear_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Linear_CSpline_1D_Populate

  subroutine Table_Linear_CSpline_1D_Populate_Single(self,y,i,table,computeSpline)
    !!{RST
    Populate a single element of a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearCSpline), intent(inout)           :: self
    double precision                      , intent(in   )           :: y
    integer                               , intent(in   )           :: i
    integer                               , intent(in   ), optional :: table
    logical                               , intent(in   ), optional :: computeSpline
    integer                                                         :: tableActual
    logical                                                         :: computeSplineActual

    ! Validate the input.
    if (.not.(allocated(self%yv).and.allocated(self%sv))) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)              ) call Error_Report("provided i value is out of bounds"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(i,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Linear_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Linear_CSpline_1D_Populate_Single

  subroutine Table_Linear_CSpline_1D_Compute_Spline(self,table)
    !!{RST
    Compute the interpolating spline factors for a 1-D linear spline.
    !!}
    implicit none
    type            (table1DLinearCSpline), intent(inout)               :: self
    integer                               , intent(in   )               :: table
    double precision                      , allocatable  , dimension(:) :: b    , u, v
    integer                                                             :: i
    double precision                                                    :: h

    ! Reset all previously stored values.
    self% tablePrevious=-1
    self%dTablePrevious=-1
    self%     iPrevious=-1
    ! Compute the spline interpolation factors.
    allocate(b(size(self%xv)))
    allocate(u(size(self%xv)))
    allocate(v(size(self%xv)))
    h=self%deltaX
    forall(i=1:size(self%xv)-1)
       b(i)=(self%yv(i+1,table)-self%yv(i,table))/h
    end forall
    u(2)=4.0d0*h
    v(2)=6.0d0*(b(2)-b(1))
    do i=3,size(self%xv)-1
       u(i)=4.0d0*h-h**2/u(i-1)
       v(i)=6.0d0*(b(i)-b(i-1))-h*v(i-1)/u(i-1)
    end do
    self%sv(size(self%xv),table)=0.0d0
    do i=size(self%xv)-1,2,-1
       self%sv(i,table)=(v(i)-h*self%sv(i+1,table))/u(i)
    end do
    self%sv(            1,table)=0.0d0
    deallocate(b,u,v)
    ! Compute polynomial coefficients.
    do i=1,size(self%xv)-1
       self%av(i,table)=                      self%yv(i  ,table)
       self%bv(i,table)=-self%       deltaX*  self%sv(i+1,table)/6.0d0 &
            &           -self%       deltaX*  self%sv(i  ,table)/3.0d0 &
            &           +self%inverseDeltaX*( self%yv(i+1,table)       &
            &                                -self%yv(i  ,table)       &
            &                             )
       self%cv(i,table)=                      self%sv(i  ,table)/2.0d0
       self%dv(i,table)= self%inverseDeltaX*(                          &
            &                                 self%sv(i+1,table)       &
            &                                -self%sv(i  ,table)       &
            &                               )                   /6.0d0
    end do
    return
  end subroutine Table_Linear_CSpline_1D_Compute_Spline

  double precision function Table_Linear_CSpline_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearCSpline), intent(inout)           :: self
    double precision                      , intent(in   )           :: x
    integer                               , intent(in   ), optional :: table
    integer                               , intent(  out), optional :: status
    integer                                                         :: i         , tableActual
    double precision                                                :: xEffective, dx

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%xPrevious .or. tableActual /= self%tablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=                                                    1
       else if (xEffective >= self%xv(self%xCount)) then
          i=                                                      self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%xPrevious    =x
       self%tablePrevious=tableActual
       self%    yPrevious=self%av(i,tableActual)+dx*(self%bv(i,tableActual)+dx*(self%cv(i,tableActual)+dx*self%dv(i,tableActual)))
    end if
    Table_Linear_CSpline_1D_Interpolate=self%yPrevious
    return
  end function Table_Linear_CSpline_1D_Interpolate

  double precision function Table_Linear_CSpline_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearCSpline), intent(inout)           :: self
    double precision                      , intent(in   )           :: x
    integer                               , intent(in   ), optional :: table
    integer                               , intent(  out), optional :: status
    integer                                                         :: i         , tableActual
    double precision                                                :: xEffective, dx

    ! Determine which table to use.
    ! Beyond the range of the table, with "fix" or "zero" extrapolation, the gradient is zero. This is tested before the memoized
    ! result is used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Linear_CSpline_1D_Interpolate_Gradient=0.0d0
       return
    end if
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%dxPrevious .or. tableActual /= self%dTablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=                                                    1
       else if (xEffective >= self%xv(self%xCount)) then
          i=                                                      self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%dxPrevious    =x
       self%dTablePrevious=tableActual
       self%    dyPrevious=self%bv(i,tableActual)+dx*(2.0d0*self%cv(i,tableActual)+dx*3.0d0*self%dv(i,tableActual))
    end if
    Table_Linear_CSpline_1D_Interpolate_Gradient=self%dyPrevious
    return
  end function Table_Linear_CSpline_1D_Interpolate_Gradient

  subroutine Table_Logarithmic_CSpline_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D logarithmic table.
    !!}
    implicit none
    class           (table1DLogarithmicCSpline       ), intent(inout)                         :: self
    double precision                                  , intent(in   )                         :: xMaximum         , xMinimum
    integer                                           , intent(in   )                         :: xCount
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType

    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    ! Call the creator for linear tables with the logarithms of the input x range.
    call self%table1DLinearCSpline%create(log(xMinimum),log(xMaximum),xCount,tableCount,extrapolationType)
    ! Store the minimum and maximum x-values for rapid look-up.
    self%xMinimum=exp(self%xv(     1))
    self%xMaximum=exp(self%xv(xCount))
    return
  end subroutine Table_Logarithmic_CSpline_1D_Create

  double precision function Table_Logarithmic_CSpline_1D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a logarithmic 1D table.
    !!}
    implicit none
    class  (table1DLogarithmicCSpline), intent(inout) :: self
    integer                           , intent(in   ) :: i

    ! Check for end-points, and return stored values if possible.
    if      (i ==  1                      ) then
       Table_Logarithmic_CSpline_1D_X=self%xMinimum
    else if (i == -1 .or. i == self%xCount) then
       Table_Logarithmic_CSpline_1D_X=self%xMaximum
    else
       ! No stored value is available - simply look up the required value.
       Table_Logarithmic_CSpline_1D_X=exp(self%table1DLinearCSpline%x(i))
    end if
    return
  end function Table_Logarithmic_CSpline_1D_X

  function Table_Logarithmic_CSpline_1D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicCSpline), intent(in   )            :: self
    double precision                           , dimension(size(self%xv)) :: Table_Logarithmic_CSpline_1D_Xs

    Table_Logarithmic_CSpline_1D_Xs=exp(self%table1DLinearCSpline%xs())
    return
  end function Table_Logarithmic_CSpline_1D_Xs

  double precision function Table_Logarithmic_CSpline_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicCSpline), intent(inout)           :: self
    double precision                           , intent(in   )           :: x
    integer                                    , intent(in   ), optional :: table
    integer                                    , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_CSpline_1D_Interpolate=self%table1DLinearCSpline%interpolate(self%xLogarithmicPrevious,table,status)
    return
  end function Table_Logarithmic_CSpline_1D_Interpolate

  double precision function Table_Logarithmic_CSpline_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicCSpline), intent(inout)           :: self
    double precision                           , intent(in   )           :: x
    integer                                    , intent(in   ), optional :: table
    integer                                    , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_CSpline_1D_Interpolate_Gradient=self%table1DLinearCSpline%interpolateGradient(self%xLogarithmicPrevious,table,status)/x
    return
  end function Table_Logarithmic_CSpline_1D_Interpolate_Gradient

  function Table_Linear_CSpline_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for trapezoidal integration on the table between limits ``x0`` and ``x1``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearCSpline           ), intent(inout)                               :: self
    double precision                                 , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction), intent(in   )           , pointer, optional :: integrand
    double precision                                 , dimension(size(self%xv))                    :: Table_Linear_CSpline_Integration_Weights
    !$GLC attributes unused :: self, x0, x1, integrand

    Table_Linear_CSpline_Integration_Weights=0.0d0
    call Error_Report('integration weights not supported'//{introspection:location})
    return
  end function Table_Linear_CSpline_Integration_Weights

  subroutine Table_Monotone_CSpline_1D_Create(self,x,tableCount,extrapolationType)
    !!{RST
    Create a 1-D monotone cubic spline table.
    !!}
    use :: Error            , only : Error_Report
    use :: Table_Labels     , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DMonotoneCSpline          ), intent(inout)                         :: self
    double precision                                  , intent(in   )          , dimension(:) :: x
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                                                   :: tableCountActual

    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Allocate arrays and construct the x-range.
    self%xCount=size(x)
    allocate(self%xv(self%xCount                   ))
    allocate(self%yv(self%xCount  ,tableCountActual))
    allocate(self%av(self%xCount  ,tableCountActual))
    allocate(self%bv(self%xCount-1,tableCountActual))
    allocate(self%cv(self%xCount-1,tableCountActual))
    self%xv            =x
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%iPrevious     =-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    ! Set extrapolation type.
    if (present(extrapolationType)) then
       if (any(extrapolationType == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
       self%extrapolationType=extrapolationType
    else
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_Monotone_CSpline_1D_Create

  subroutine Table_Monotone_CSpline_1D_Destroy(self)
    !!{RST
    Destroy a monotone cubic-spline 1-D table.
    !!}
    implicit none
   class(table1DMonotoneCSpline), intent(inout) :: self

    call Table_1D_Destroy(self)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    return
  end subroutine Table_Monotone_CSpline_1D_Destroy

  subroutine Table_Monotone_CSpline_1D_Populate(self,y,table,computeSpline)
    !!{RST
    Populate a 1-D monotone cubic spline table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DMonotoneCSpline)              , intent(inout)           :: self
    double precision                        , dimension(:), intent(in   )           :: y
    integer                                               , intent(in   ), optional :: table
    logical                                               , intent(in   ), optional :: computeSpline
    integer                                                                         :: tableActual
    logical                                                                         :: computeSplineActual

    ! Validate the input.
    if (.not.(allocated(self%yv))) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y) ) call Error_Report("provided y array is of wrong size"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(:,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Monotone_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Monotone_CSpline_1D_Populate

  subroutine Table_Monotone_CSpline_1D_Populate_Single(self,y,i,table,computeSpline)
    !!{RST
    Populate a single element of a 1-D monotone cubic spline table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DMonotoneCSpline), intent(inout)           :: self
    double precision                        , intent(in   )           :: y
    integer                                 , intent(in   )           :: i
    integer                                 , intent(in   ), optional :: table
    logical                                 , intent(in   ), optional :: computeSpline
    integer                                                           :: tableActual
    logical                                                           :: computeSplineActual

    ! Validate the input.
    if (.not.(allocated(self%yv))) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(i,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Monotone_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Monotone_CSpline_1D_Populate_Single

  subroutine Table_{splinetype¦label}_CSpline_1D_Compute_Spline(self,table)
    !!{RST
    Compute the interpolating spline factors for a 1-D monotone cubic spline.
    !!}
    implicit none
    {splinetype¦intrinsic}, intent(inout)               :: self
    integer               , intent(in   )               :: table
    double precision      , allocatable  , dimension(:) :: dx   , dy    , m
    integer                                             :: i
    double precision                                    :: dxSum, factor

    ! Reset all previously stored values.
    self% tablePrevious=-1
    self%dTablePrevious=-1
    self%     iPrevious=-1
    ! Allocate workspace.
    allocate(dx(size(self%xv)-1))
    allocate(dy(size(self%xv)-1))
    allocate( m(size(self%xv)-1))
    ! Get consecutive differences and slopes.
    do i=1,size(self%xv)-1
       dx(i)=self%xv(i+1      )-self%xv(i      )
       dy(i)=self%yv(i+1,table)-self%yv(i,table)
       m (i)=dy(i)/dx(i)
    end do
    ! Get degree-1 coefficients.
    self%av(1,table)=m(1)
    do i=1,size(dx)-1
       if (m(i)*m(i+1) <= 0.0d0) then
          self%av(i+1,table)=0.0d0
       else
          dxSum=dx(i)+dx(i+1)
          self%av(i+1,table)=3.0d0*dxSum/((dxSum+dx(i+1))/m(i)+(dxSum+dx(i))/m(i+1))
       end if
    end do
    self%av(size(dx)+1,table)=m(size(m))
    ! Get degree-2 and degree-3 coefficients, one set per interval of this table.
    do i=1,size(dx)
       factor=self%av(i,table)+self%av(i+1,table)-2.0d0*m(i)
       self%bv(i,table)=(m(i)-self%av(i,table)-factor)/dx(i)
       self%cv(i,table)=factor/dx(i)**2
    end do
    ! Destroy workspace.
    deallocate(dx)
    deallocate(dy)
    deallocate( m)
    return
  end subroutine Table_{splinetype¦label}_CSpline_1D_Compute_Spline

  double precision function Table_Monotone_CSpline_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform monotonic cubic spline interpolation in a 1D table.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: Arrays_Search, only : searchArray
    implicit none
    class           (table1DMonotoneCSpline), intent(inout)           :: self
    double precision                        , intent(in   )           :: x
    integer                                 , intent(in   ), optional :: table
    integer                                 , intent(  out), optional :: status
    integer                                                           :: tableActual
    integer         (c_size_t              )                          :: i
    double precision                                                  :: dx   , xEffective

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%xPrevious .or. tableActual /= self%tablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          i=self%xCount-1
       else
          i=searchArray(self%xv,xEffective)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%xPrevious    =x
       self%tablePrevious=tableActual
       self%    yPrevious=self%yv(i,tableActual)+self%av(i,tableActual)*dx+self%bv(i,tableActual)*dx**2+self%cv(i,tableActual)*dx**3
    end if
    Table_Monotone_CSpline_1D_Interpolate=self%yPrevious
    return
  end function Table_Monotone_CSpline_1D_Interpolate

  double precision function Table_Monotone_CSpline_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform monotonic cubic spline interpolation in a 1D table and return the gradient.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: Arrays_Search, only : searchArray
    implicit none
    class           (table1DMonotoneCSpline), intent(inout)           :: self
    double precision                        , intent(in   )           :: x
    integer                                 , intent(in   ), optional :: table
    integer                                 , intent(  out), optional :: status
    integer                                                           :: tableActual
    integer         (c_size_t              )                          :: i
    double precision                                                  :: dx   , xEffective

    ! Determine which table to use.
    ! Beyond the range of the table, with "fix" or "zero" extrapolation, the gradient is zero. This is tested before the memoized
    ! result is used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Monotone_CSpline_1D_Interpolate_Gradient=0.0d0
       return
    end if
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%dxPrevious .or. tableActual /= self%dTablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          i=self%xCount-1
       else
          i=searchArray(self%xv,xEffective)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%dxPrevious    =x
       self%dTablePrevious=tableActual
       self%    dyPrevious=self%av(i,tableActual)+2.0d0*self%bv(i,tableActual)*dx+3.0d0*self%cv(i,tableActual)*dx**2
    end if
    Table_Monotone_CSpline_1D_Interpolate_Gradient=self%dyPrevious
    return
  end function Table_Monotone_CSpline_1D_Interpolate_Gradient

  function Table_Monotone_CSpline_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for trapezoidal integration on the table between limits ``x0`` and ``x1``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DMonotoneCSpline         ), intent(inout)                               :: self
    double precision                                 , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction), intent(in   )           , pointer, optional :: integrand
    double precision                                 , dimension(size(self%xv))                    :: Table_Monotone_CSpline_Integration_Weights
    !$GLC attributes unused :: self, x0, x1, integrand

    Table_Monotone_CSpline_Integration_Weights=0.0d0
    call Error_Report('integration weights not supported'//{introspection:location})
    return
  end function Table_Monotone_CSpline_Integration_Weights
  
  logical function Table1D_Gradient_Vanishes(self,x,status)
    !!{RST
    Return true if ``x`` (in the internal coordinate of the table) lies beyond the range of the table on a side where the table
    is extrapolated as "fix" or "zero". The value of the table is constant there, so its gradient is zero.
    !!}
    use :: Error       , only : errorStatusSuccess
    use :: Table_Labels, only : extrapolationTypeFix, extrapolationTypeZero
    implicit none
    class           (table1D), intent(in   )           :: self
    double precision         , intent(in   )           :: x
    integer                  , intent(  out), optional :: status

    if (present(status)) status=errorStatusSuccess
    Table1D_Gradient_Vanishes= (x < self%xv(1          ) .and. (self%extrapolationType(1) == extrapolationTypeFix .or. self%extrapolationType(1) == extrapolationTypeZero)) &
         &                    .or.                                                                                                                                       &
         &                     (x > self%xv(self%xCount) .and. (self%extrapolationType(2) == extrapolationTypeFix .or. self%extrapolationType(2) == extrapolationTypeZero))
    return
  end function Table1D_Gradient_Vanishes

  double precision function Table_Logarithmic_Coordinate(x,abscissae)
    !!{RST
    Return :math:`\log x`, the internal coordinate of a table tabulated in :math:`\log x` with the given ``abscissae``. Where
    :math:`x` itself lies within the range of the table (between the exponentials of the first and last abscissae) but rounding
    places :math:`\log x` just beyond that range, the end abscissa is returned instead. This matters for :math:`x` precisely at an
    end point of the table, :math:`x = \exp(x_\mathrm{i})`, for which :math:`\log(\exp(x_\mathrm{i}))` can differ from
    :math:`x_\mathrm{i}` by one unit in the last place. Under "fix" extrapolation the gradient would then be (wrongly) zero, and
    under "zero" extrapolation the value would be zero.
    !!}
    implicit none
    double precision, intent(in   )               :: x
    double precision, intent(in   ), dimension(:) :: abscissae

    Table_Logarithmic_Coordinate=log(x)
    ! The exponentials are needed only in the rare case that the logarithm is beyond the tabulated range.
    if      (Table_Logarithmic_Coordinate < abscissae(              1)) then
       if (x >= exp(abscissae(              1))) Table_Logarithmic_Coordinate=abscissae(              1)
    else if (Table_Logarithmic_Coordinate > abscissae(size(abscissae))) then
       if (x <= exp(abscissae(size(abscissae)))) Table_Logarithmic_Coordinate=abscissae(size(abscissae))
    end if
    return
  end function Table_Logarithmic_Coordinate

  double precision function Table1D_Find_Effective_X(self,x,status)
    !!{RST
    Return the effective value of :math:`x` to use in table interpolations.
    !!}
    use :: Error       , only : Error_Report                , errorStatusOutOfRange, errorStatusSuccess
    use :: Table_Labels, only : extrapolationTypeExtrapolate, extrapolationTypeFix , extrapolationTypeZero, extrapolationTypeAbort
    implicit none
    class           (table1D), intent(inout)           :: self
    double precision         , intent(in   )           :: x
    integer                  , intent(  out), optional :: status

    if (present(status)) status=errorStatusSuccess
    if      (x < self%xv(1         )) then
       select case (self%extrapolationType(1)%ID)
       case (extrapolationTypeExtrapolate%ID,extrapolationTypeZero%ID)
          Table1D_Find_Effective_X=     x
       case (extrapolationTypeFix        %ID)
          Table1D_Find_Effective_X=self%xv(1          )
       case (extrapolationTypeAbort      %ID)
          Table1D_Find_Effective_X=     x
          if (present(status)) then
             status=errorStatusOutOfRange
          else
             call Error_Report('x is below range - extrapolation type "abort" forbids extrapolation'//{introspection:location})
          end if
       case default
          Table1D_Find_Effective_X=0.0d0
          call    Error_Report('x is below range - unknown extrapolation method'                    //{introspection:location})
       end select
    else if (x > self%xv(self%xCount)) then
       select case (self%extrapolationType(2)%ID)
       case (extrapolationTypeExtrapolate%ID,extrapolationTypeZero%ID)
          Table1D_Find_Effective_X=     x
       case (extrapolationTypeFix        %ID)
          Table1D_Find_Effective_X=self%xv(self%xCount)
       case (extrapolationTypeAbort      %ID)
          Table1D_Find_Effective_X=     x
          if (present(status)) then
             status=errorStatusOutOfRange
          else
             call Error_Report('x is above range - extrapolation type "abort" forbids extrapolation'//{introspection:location})
          end if
       case default
          Table1D_Find_Effective_X=0.0d0
          call    Error_Report('x is above range - unknown extrapolation method'                    //{introspection:location})      
       end select
    else
       Table1D_Find_Effective_X=x
    end if
    return
  end function Table1D_Find_Effective_X

  subroutine Table_NonUniform_Linear_Logarithmic_1D_Populate(self,y,table)
    !!{RST
    Populate a 1-D linear-logarithmic table.
    !!}
    implicit none
    class           (table1DNonUniformLinearLogarithmic)              , intent(inout)           :: self
    double precision                                    , dimension(:), intent(in   )           :: y
    integer                                                           , intent(in   ), optional :: table

    call self%table1DGeneric%populate(log(y),table)
    return
  end subroutine Table_NonUniform_Linear_Logarithmic_1D_Populate

  subroutine Table_NonUniform_Linear_Logarithmic_1D_Populate_Single(self,y,i,table)
    !!{RST
    Populate a single element of a 1-D linear table.
    !!}
    implicit none
    class           (table1DNonUniformLinearLogarithmic), intent(inout)           :: self
    double precision                                    , intent(in   )           :: y
    integer                                             , intent(in   )           :: i
    integer                                             , intent(in   ), optional :: table

    call self%table1DGeneric%populate(log(y),i,table)
    return
  end subroutine Table_NonUniform_Linear_Logarithmic_1D_Populate_Single

  double precision function Table_NonUniform_Linear_Logarithmic_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear-logarithmic 1D table.
    !!}
    implicit none
    class           (table1DNonUniformLinearLogarithmic), intent(inout)           :: self
    double precision                                    , intent(in   )           :: x
    integer                                             , intent(in   ), optional :: table
    integer                                             , intent(  out), optional :: status

    Table_NonUniform_Linear_Logarithmic_1D_Interpolate=exp(self%table1DGeneric%interpolate(x,table,status))
    return
  end function Table_NonUniform_Linear_Logarithmic_1D_Interpolate

  double precision function Table_NonUniform_Linear_Logarithmic_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear-logarithmic 1D table.
    !!}
    implicit none
    class           (table1DNonUniformLinearLogarithmic), intent(inout)           :: self
    double precision                                    , intent(in   )           :: x
    integer                                             , intent(in   ), optional :: table
    integer                                             , intent(  out), optional :: status

    Table_NonUniform_Linear_Logarithmic_1D_Interpolate_Gradient=self%interpolate(x,table,status)*self%table1DGeneric%interpolateGradient(x,table,status)
    return
  end function Table_NonUniform_Linear_Logarithmic_1D_Interpolate_Gradient

  function Table_NonUniform_Linear_Logarithmic_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for integration on a linear-logarithmic table between limits ``x0`` and ``x1``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DNonUniformLinearLogarithmic ), intent(inout)                               :: self
    double precision                                     , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction    ), intent(in   )           , pointer, optional :: integrand
    double precision                                     , dimension(size(self%xv))                    :: Table_NonUniform_Linear_Logarithmic_Integration_Weights
    !$GLC attributes unused :: self, x0, x1, integrand

    Table_NonUniform_Linear_Logarithmic_Integration_Weights=0.0d0
    call Error_Report('integrand is not linear in y'//{introspection:location})
    return
  end function Table_NonUniform_Linear_Logarithmic_Integration_Weights

  double precision function Table_NonUniform_Linear_Logarithmic_1D_Y(self,i,table)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value for a 1D table.
    !!}
    implicit none
    class  (table1DNonUniformLinearLogarithmic), intent(in   )           :: self
    integer                                    , intent(in   )           :: i
    integer                                    , intent(in   ), optional :: table
    integer                                                              :: ii   , tableActual

    tableActual=1
    if (present(table)) tableActual=table
    ii=i
    if (ii < 0) ii=ii+size(self%xv)+1
    Table_NonUniform_Linear_Logarithmic_1D_Y=exp(self%yv(ii,tableActual))
    return
  end function Table_NonUniform_Linear_Logarithmic_1D_Y

  function Table_NonUniform_Linear_Logarithmic_1D_Ys(self)
    !!{RST
    Return the :math:`y`-values for a 1D table.
    !!}
    implicit none
    class           (table1DNonUniformLinearLogarithmic), intent(in   )                                      :: self
    double precision                                    , dimension(size(self%yv,dim=1),size(self%yv,dim=2)) :: Table_NonUniform_Linear_Logarithmic_1D_Ys

    Table_NonUniform_Linear_Logarithmic_1D_Ys=exp(self%yv)
    return
  end function Table_NonUniform_Linear_Logarithmic_1D_Ys
  
  subroutine Table_2D_Destroy(self)
    !!{RST
    Destroy a 2-D table. Any memoized interpolation state is discarded along with the values from which it was computed - were
    it kept, a subsequent interpolation could be answered from the memo instead of failing on the deallocated table.
    !!}
    use :: Numerical_Ranges, only : rangeLattice
    implicit none
    class(table2D), intent(inout) :: self

    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    if (allocated(self%zv)) deallocate(self%zv)
    self%latticeX=rangeLattice()
    self%latticeY=rangeLattice()
    call self%interpolationReset()
    return
  end subroutine Table_2D_Destroy

  subroutine Table_2D_Extend(self,latticeX,latticeY,isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Extend a 2-D table onto a pair of absolute lattices. This is supported only for those table types which use
    uniformly-spaced internal abscissae---for all others this is an error.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice
    implicit none
    class  (table2D                         ), intent(inout)                              :: self
    type   (rangeLattice                    ), intent(in   )                              :: latticeX          , latticeY
    logical                                  , intent(  out), allocatable, dimension(:,:) :: isComputed
    integer                                  , intent(in   ), optional                    :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional                    :: extrapolationTypeX, extrapolationTypeY
    !$GLC attributes unused :: self, latticeX, latticeY, tableCount, extrapolationTypeX, extrapolationTypeY

    allocate(isComputed(0,0))
    call Error_Report('extension onto absolute lattices is not supported for this table type'//{introspection:location})
    return
  end subroutine Table_2D_Extend

  subroutine Table_2D_Extend_Uniform(self,latticeX,latticeY,xValues,yValues,isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Worker used to extend 2-D tables which have uniformly-spaced *internal* abscissae. ``xValues`` and ``yValues`` must be the
    internal-coordinate abscissae of the points of ``latticeX`` and ``latticeY``---for example, for a logarithmically-spaced
    axis these are the natural logarithms of the lattice points.

    This is the two-dimensional counterpart of ``Table_1D_Extend_Uniform``, and handles only the state held by ``table2D``
    itself---the abscissae, the values, the lattices, and the extrapolation types. Each concrete table type must, on return,
    set its own spacings and reset any cached interpolation state. **The spacings must be taken from the lattices**, never
    evaluated as ``xValues(2)-xValues(1)``---see ``Table_1D_Extend_Uniform`` for why.

    Each axis is pinned independently, so the extended table spans the product of the two lattice ranges. Previously computed
    values therefore occupy a rectangular block of the extended table, and are copied into it at index offsets computed from
    the integer lattice indices; the returned ``isComputed`` mask is true over that block and false over the L-shaped
    remainder which the caller must evaluate.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice
    use :: Table_Labels    , only : extrapolationTypeExtrapolate
    implicit none
    class           (table2D                         ), intent(inout)                              :: self
    type            (rangeLattice                    ), intent(in   )                              :: latticeX          , latticeY
    double precision                                  , intent(in   )              , dimension(:)  :: xValues           , yValues
    logical                                           , intent(  out), allocatable, dimension(:,:) :: isComputed
    integer                                           , intent(in   ), optional                    :: tableCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional                    :: extrapolationTypeX, extrapolationTypeY
    double precision                                  ,               allocatable, dimension(:,:,:):: zvPrevious
    integer                                                                                        :: tableCountActual  , offsetX  , &
         &                                                                                            offsetY

    if (.not.latticeX%isDefined() .or. .not.latticeY%isDefined()) call Error_Report('the lattices provided are not usable'   //{introspection:location})
    if (size(xValues) /= latticeX%count                         ) call Error_Report('abscissae provided do not match lattice'//{introspection:location})
    if (size(yValues) /= latticeY%count                         ) call Error_Report('abscissae provided do not match lattice'//{introspection:location})
    allocate(isComputed(latticeX%count,latticeY%count))
    isComputed=.false.
    offsetX   =0
    offsetY   =0
    if     (                           &
         &   self%latticeX%isDefined() &
         &  .and.                      &
         &   self%latticeY%isDefined() &
         &  .and.                      &
         &   allocated(self%zv       ) &
         & ) then
       ! The table is already tabulated. Verify that each new lattice is commensurate with, and contains, the corresponding
       ! existing one, and arrange to preserve the previously computed values.
       if (self%latticeX%scheme    /= latticeX%scheme    .or. self%latticeY%scheme    /= latticeY%scheme   ) &
            & call Error_Report('table is tabulated using a different gridding scheme'                          //{introspection:location})
       if (self%latticeX%pointsPer /= latticeX%pointsPer .or. self%latticeY%pointsPer /= latticeY%pointsPer) &
            & call Error_Report('table is tabulated using a different density of points'                        //{introspection:location})
       if (.not.latticeX%covers(self%latticeX) .or. .not.latticeY%covers(self%latticeY))                     &
            & call Error_Report('the new range does not contain the current range - tables can only be extended'//{introspection:location})
       tableCountActual=size(self%zv,dim=3)
       if (present(tableCount)) then
          if (tableCount /= tableCountActual)                                                                &
               & call Error_Report('the number of tables can not be changed when extending a table'             //{introspection:location})
       end if
       offsetX                                                                                =self%latticeX%indexMinimum-latticeX%indexMinimum
       offsetY                                                                                =self%latticeY%indexMinimum-latticeY%indexMinimum
       isComputed(offsetX+1:offsetX+self%latticeX%count,offsetY+1:offsetY+self%latticeY%count)=.true.
       call Move_Alloc(self%zv,zvPrevious)
    else
       tableCountActual=1
       if (present(tableCount)) tableCountActual=tableCount
       ! Nothing is being preserved, so reset the extrapolation types to the default.
       self%extrapolationTypeX=extrapolationTypeExtrapolate
       self%extrapolationTypeY=extrapolationTypeExtrapolate
    end if
    ! Build the new table.
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    if (allocated(self%zv)) deallocate(self%zv)
    allocate(self%xv(latticeX%count                                ))
    allocate(self%yv(               latticeY%count                 ))
    allocate(self%zv(latticeX%count,latticeY%count,tableCountActual))
    self%xv=xValues
    self%yv=yValues
    self%zv=0.0d0
    if (allocated(zvPrevious))                                                                                     &
         & self%zv(offsetX+1:offsetX+size(zvPrevious,dim=1),offsetY+1:offsetY+size(zvPrevious,dim=2),:)=zvPrevious
    self%xCount  =latticeX%count
    self%yCount  =latticeY%count
    self%latticeX=latticeX
    self%latticeY=latticeY
    ! Set the extrapolation types if specified.
    if (present(extrapolationTypeX)) self%extrapolationTypeX=extrapolationTypeX
    if (present(extrapolationTypeY)) self%extrapolationTypeY=extrapolationTypeY
    return
  end subroutine Table_2D_Extend_Uniform

  integer function Table_2D_Size(self,dim)
    !!{RST
    Return the size of a 2D table along the given dimension.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class  (table2D), intent(in   ) :: self
    integer         , intent(in   ) :: dim

    select case (dim)
    case (1)
       Table_2D_Size=self%xCount
    case (2)
       Table_2D_Size=self%yCount
    case default
       Table_2D_Size=0
       call Error_Report('1 ≤ dim ≤ 2 is required'//{introspection:location})
    end select
    return
  end function Table_2D_Size

  double precision function Table_2D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a 2D table.
    !!}
    implicit none
    class  (table2D), intent(inout) :: self
    integer         , intent(in   ) :: i

    Table_2D_X=self%xv(i)
    return
  end function Table_2D_X

  double precision function Table_2D_Y(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value for a 2D table.
    !!}
    implicit none
    class  (table2D), intent(inout) :: self
    integer         , intent(in   ) :: i

    Table_2D_Y=self%yv(i)
    return
  end function Table_2D_Y

  double precision function Table_2D_Z(self,i,j,table)
    !!{RST
    Return the ``(i,j)``\ :math:`^\mathrm{th}` :math:`z`-value for a 2D table.
    !!}
    implicit none
    class  (table2D), intent(inout)           :: self
    integer         , intent(in   )           :: i    , j
    integer         , intent(in   ), optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    Table_2D_Z=self%zv(i,j,table_)
    return
  end function Table_2D_Z

  function Table_2D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 2D table.
    !!}
    implicit none
    class           (table2D), intent(in   )            :: self
    double precision         , dimension(size(self%xv)) :: Table_2D_Xs

    Table_2D_Xs=self%xv
    return
  end function Table_2D_Xs

  function Table_2D_Ys(self)
    !!{RST
    Return the :math:`y`-values for a 2D table.
    !!}
    implicit none
    class           (table2D), intent(in   )            :: self
    double precision         , dimension(size(self%yv)) :: Table_2D_Ys

    Table_2D_Ys=self%yv
    return
  end function Table_2D_Ys

  function Table_2D_Zs(self,table)
    !!{RST
    Return the :math:`z`-values for a 2D table.
    !!}
    implicit none
    class           (table2D), intent(in   )                                    :: self
    double precision         , dimension(size(self%xv),size(self%yv))           :: Table_2D_Zs
    integer                  , intent(in   )                         , optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    Table_2D_Zs=self%zv(:,:,table_)
    return
  end function Table_2D_Zs

  logical function Table_2D_Is_Initialized(self)
    !!{RST
    Return true if a 2D table has been created.
    !!}
    implicit none
    class(table2D), intent(in   ) :: self

    Table_2D_Is_Initialized=allocated(self%zv)
    return
  end function Table_2D_Is_Initialized

  subroutine Table_2D_Interpolation_Reset(self)
    !!{RST
    Reset any cached interpolation state of a 2D table. Table types which memoize nothing---such as
    :galacticus-class:`table2DLinLinLin`, whose bracketing indices are found by the interpolators which it owns---need do
    nothing here.
    !!}
    implicit none
    class(table2D), intent(inout) :: self
    !$GLC attributes unused :: self

    return
  end subroutine Table_2D_Interpolation_Reset

  subroutine Table_2D_Populate(self,z,table)
    !!{RST
    Populate a 2-D table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table2D)                , intent(inout)           :: self
    double precision         , dimension(:,:), intent(in   )           :: z
    integer                                  , intent(in   ), optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Validate the input.
    if (.not.allocated(self%zv)             ) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%zv,dim=1) /= size(z,dim=1)) call Error_Report("provided z array is of wrong size"    //{introspection:location})
    if (size(self%zv,dim=2) /= size(z,dim=2)) call Error_Report("provided z array is of wrong size"    //{introspection:location})
    ! Store the z values, discarding any interpolation state cached from the values which they replace.
    self%zv(:,:,table_)=z
    call self%interpolationReset()
    return
  end subroutine Table_2D_Populate

  subroutine Table_2D_Populate_Single(self,z,i,j,table)
    !!{RST
    Populate a single element of a 2-D table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table2D), intent(inout)           :: self
    double precision         , intent(in   )           :: z
    integer                  , intent(in   )           :: i    , j
    integer                  , intent(in   ), optional :: table
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Validate the input.
    if (.not.allocated(self%zv)           ) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%zv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})
    if (j < 1 .or. j > size(self%zv,dim=2)) call Error_Report("provided j value is out of bounds"    //{introspection:location})
    ! Store the z value, discarding any interpolation state cached from the value which it replaces.
    self%zv(i,j,table_)=z
    call self%interpolationReset()
    return
  end subroutine Table_2D_Populate_Single

  subroutine Table_2DLogLogLin_Create(self,xMinimum,xMaximum,xCount,yMinimum,yMaximum,yCount,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Create a 2-D log-log-linear table.
    !!}
    use :: Numerical_Ranges , only : Make_Range                  , rangeTypeLinear, rangeLattice
    use :: Table_Labels     , only : extrapolationTypeExtrapolate
    implicit none
    class           (table2DLogLogLin                ), intent(inout)           :: self
    double precision                                  , intent(in   )           :: xMaximum          , xMinimum          , &
         &                                                                         yMaximum          , yMinimum
    integer                                           , intent(in   )           :: xCount            , yCount
    type            (enumerationExtrapolationTypeType), intent(in   ), optional :: extrapolationTypeX, extrapolationTypeY
    integer                                           , intent(in   ), optional :: tableCount
    integer                                                                     :: tableCountActual

    ! Discard any lattices on which the table was previously tabulated - the abscissae are being rebuilt from the given ranges.
    self%latticeX=rangeLattice()
    self%latticeY=rangeLattice()
    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Allocate arrays and construct the ranges.
    self%xCount=xCount
    self%yCount=yCount
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    if (allocated(self%zv)) deallocate(self%zv)
    allocate(self%xv(xCount                        ))
    allocate(self%yv(       yCount                 ))
    allocate(self%zv(xCount,yCount,tableCountActual))
    ! Initialize the values. A caller is expected to populate every point before interpolating in the table, but a caller which
    ! omits one - and at least one has - would otherwise read whatever the allocation happened to return, which is not merely
    ! arbitrary but can differ between one run and the next, and between one point of the table and another.
    self%zv           =0.0d0
    self%xv           =Make_Range(log(xMinimum),log(xMaximum),xCount,rangeType=rangeTypeLinear)
    self%yv           =Make_Range(log(yMinimum),log(yMaximum),yCount,rangeType=rangeTypeLinear)
    self%inverseDeltaX=1.0d0/(self%xv(2)-self%xv(1))
    self%inverseDeltaY=1.0d0/(self%yv(2)-self%yv(1))
    call self%interpolationReset()
    ! Set extrapolation type.
    if (present(extrapolationTypeX)) then
       self%extrapolationTypeX=extrapolationTypeX
    else
       self%extrapolationTypeX=extrapolationTypeExtrapolate
    end if
    if (present(extrapolationTypeY)) then
       self%extrapolationTypeY=extrapolationTypeY
    else
       self%extrapolationTypeY=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_2DLogLogLin_Create

  double precision function Table_2DLogLogLin_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a 2D log-log table.
    !!}
    implicit none
    class  (table2DLogLogLin), intent(inout) :: self
    integer                  , intent(in   ) :: i

    Table_2DLogLogLin_X=exp(self%xv(i))
    return
  end function Table_2DLogLogLin_X

  double precision function Table_2DLogLogLin_Y(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`y`-value for a 2D log-log table.
    !!}
    implicit none
    class  (table2DLogLogLin), intent(inout) :: self
    integer                  , intent(in   ) :: i

    Table_2DLogLogLin_Y=exp(self%yv(i))
    return
  end function Table_2DLogLogLin_Y

  function Table_2DLogLogLin_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 2D log-log table.
    !!}
    implicit none
    class(table2DLogLogLin), intent(in   )             :: self
    double precision       , dimension(size(self%xv))  :: Table_2DLogLogLin_Xs

    Table_2DLogLogLin_Xs=exp(self%xv)
    return
  end function Table_2DLogLogLin_Xs

  function Table_2DLogLogLin_Ys(self)
    !!{RST
    Return the :math:`y`-values for a 2D log-log table.
    !!}
    implicit none
    class(table2DLogLogLin), intent(in   )             :: self
    double precision       , dimension(size(self%yv))  :: Table_2DLogLogLin_Ys

    Table_2DLogLogLin_Ys=exp(self%yv)
    return
  end function Table_2DLogLogLin_Ys

  subroutine Table_2DLogLogLin_Extend(self,latticeX,latticeY,isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Extend a 2-D log-log-linear table onto a pair of absolute lattices, creating it if it does not yet exist. Since the
    abscissae of such a table are uniformly spaced in :math:`\log x` and :math:`\log y`, only the logarithmic gridding schemes
    are applicable.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerDecade, gridSchemePerOctave
    implicit none
    class  (table2DLogLogLin                ), intent(inout)                              :: self
    type   (rangeLattice                    ), intent(in   )                              :: latticeX          , latticeY
    logical                                  , intent(  out), allocatable, dimension(:,:) :: isComputed
    integer                                  , intent(in   ), optional                    :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional                    :: extrapolationTypeX, extrapolationTypeY

    if     (                                                                                       &
         &   (latticeX%scheme /= gridSchemePerDecade .and. latticeX%scheme /= gridSchemePerOctave) &
         &  .or.                                                                                   &
         &   (latticeY%scheme /= gridSchemePerDecade .and. latticeY%scheme /= gridSchemePerOctave) &
         & ) call Error_Report('a logarithmically-spaced table requires a `perDecade` or `perOctave` gridding scheme'//{introspection:location})
    ! The internal abscissae of this table type are the natural logarithms of the tabulation points.
    call Table_2D_Extend_Uniform(self,latticeX,latticeY,latticeX%valuesLogarithmic(),latticeY%valuesLogarithmic(),isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    ! The spacings come from the lattices - see `Table_2D_Extend_Uniform`.
    self%inverseDeltaX=1.0d0/latticeX%stepLogarithmic()
    self%inverseDeltaY=1.0d0/latticeY%stepLogarithmic()
    call self%interpolationReset()
    return
  end subroutine Table_2DLogLogLin_Extend

  double precision function Table_2DLogLogLin_Interpolate(self,x,y,table)
    !!{RST
    Perform bilinear interpolation in a 2D log-log-linear table.
    !!}
    implicit none
    class           (table2DLogLogLin), intent(inout)           :: self
    double precision                  , intent(in   )           :: x          , y
    integer                           , intent(in   ), optional :: table
    integer                                                     :: tableActual

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Test for being recalled with same values.
    if (.not.(x == self%xPrevious .and. y == self%yPrevious .and. tableActual == self%tablePrevious)) then
       ! Update interpolation factors.
       call self%interpolationFactors(x,y)
       ! Perform the interpolation, recording the point at which it was made.
       self%xPrevious    =x
       self%yPrevious    =y
       self%tablePrevious=tableActual
       if (self%xZeroed .or. self%yZeroed) then
          ! Beyond the range of an axis with "zero" extrapolation the interpolant is zero.
          self%zPrevious=0.0d0
       else
          self%zPrevious=                                                                                                               &
               & +(self%zv(self%i,self%j  ,tableActual)*(1.0d0-self%hx)+self%zv(self%i+1,self%j  ,tableActual)*self%hx)*(1.0d0-self%hy) &
               & +(self%zv(self%i,self%j+1,tableActual)*(1.0d0-self%hx)+self%zv(self%i+1,self%j+1,tableActual)*self%hx)*       self%hy
       end if
    end if
    ! Return the stored value.
    Table_2DLogLogLin_Interpolate=self%zPrevious
    return
  end function Table_2DLogLogLin_Interpolate

  double precision function Table_2DLogLogLin_Interpolate_Gradient(self,x,y,dim,table)
    !!{RST
    Perform bilinear interpolation of the gradient with respect to dimension ``dim`` in a 2D log-log-linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table2DLogLogLin), intent(inout)           :: self
    double precision                  , intent(in   )           :: x          , y
    integer                           , intent(in   )           :: dim
    integer                           , intent(in   ), optional :: table
    integer                                                     :: tableActual

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Test for being recalled with same values.
    if (.not.(x == self%dxPrevious .and. y == self%dyPrevious .and. tableActual == self%dTablePrevious .and. dim == self%dimPrevious)) then
       ! Update interpolation factors.
       call self%interpolationFactors(x,y)
       ! Perform the interpolation. Beyond the range of an axis with "fix" or "zero" extrapolation the interpolant is independent
       ! of that coordinate, so the gradient with respect to it is zero, and the interpolation factors have already been pinned
       ! to the boundary so the gradient with respect to the other coordinate needs no such treatment. Under "zero" extrapolation
       ! the interpolant is zero, and so is its gradient with respect to either coordinate. (A zeroed axis is always clamped too.)
       select case (dim)
       case (1)
          if (self%xClamped .or. self%yZeroed) then
             self%dzPrevious=0.0d0
          else
             self%dzPrevious=                                                                                         &
                  & +(                                                                                                &
                  &   +(-self%zv(self%i,self%j  ,tableActual)+self%zv(self%i+1,self%j  ,tableActual))*(1.0d0-self%hy) &
                  &   +(-self%zv(self%i,self%j+1,tableActual)+self%zv(self%i+1,self%j+1,tableActual))*       self%hy  &
                  &  )                                                                                                &
                  & *self%inverseDeltaX                                                                               &
                  & /self%xLinearPrevious
          end if
       case (2)
          if (self%yClamped .or. self%xZeroed) then
             self%dzPrevious=0.0d0
          else
             self%dzPrevious=                                                                                         &
                  & +(                                                                                                &
                  &   +(-self%zv(self%i  ,self%j,tableActual)+self%zv(self%i  ,self%j+1,tableActual))*(1.0d0-self%hx) &
                  &   +(-self%zv(self%i+1,self%j,tableActual)+self%zv(self%i+1,self%j+1,tableActual))*       self%hx  &
                  &  )                                                                                                &
                  & *self%inverseDeltaY                                                                               &
                  & /self%yLinearPrevious
          end if
       case default
          call Error_Report('1 ≤ dim ≤ 2 is required'//{introspection:location})
       end select
       ! Record the point at which the gradient was computed.
       self%dxPrevious    =x
       self%dyPrevious    =y
       self%dTablePrevious=tableActual
       self%dimPrevious   =dim
    end if
    ! Return the stored value.
    Table_2DLogLogLin_Interpolate_Gradient=self%dzPrevious
    return
  end function Table_2DLogLogLin_Interpolate_Gradient

  subroutine Table_2DLogLogLin_Interpolation_Factors(self,x,y)
    ! Update interpolation factors for x if necessary.
    implicit none
    class           (table2DLogLogLin), intent(inout)           :: self
    double precision                  , intent(in   )           :: x    , y

    ! Update interpolation factors for x if necessary.
    if (.not.self%xPreviousSet .or. x /= self%xLinearPrevious) then
       self%xPreviousSet        =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
       call Table_2DLogLogLin_Axis_Factors(self%xLogarithmicPrevious,self%xv,self%inverseDeltaX,self%latticeX,self%extrapolationTypeX,'x',self%i,self%hx,self%xClamped,self%xZeroed)
    end if
    ! Update interpolation factors for y if necessary.
    if (.not.self%yPreviousSet .or. y /= self%yLinearPrevious) then
       self%yPreviousSet        =.true.
       self%yLinearPrevious     =    y
       self%yLogarithmicPrevious=Table_Logarithmic_Coordinate(y,self%yv)
       call Table_2DLogLogLin_Axis_Factors(self%yLogarithmicPrevious,self%yv,self%inverseDeltaY,self%latticeY,self%extrapolationTypeY,'y',self%j,self%hy,self%yClamped,self%yZeroed)
    end if
    return
  end subroutine Table_2DLogLogLin_Interpolation_Factors

  subroutine Table_2DLogLogLin_Axis_Factors(coordinate,abscissae,inverseDelta,lattice,extrapolationType,label,i,h,isClamped,isZeroed)
    !!{RST
    Find the bracketing index, ``i``, and interpolation factor, ``h``, along one axis of a 2D log-log-linear table at internal
    coordinate ``coordinate``, on (if defined) the absolute ``lattice`` of that axis (see ``Table_Uniform_Interval``), applying
    the extrapolation type of that axis beyond its tabulated range. ``isClamped`` is returned true if the interpolant is
    independent of the coordinate there (under ``fix`` or ``zero`` extrapolation), and ``isZeroed`` if it is zero (under
    ``zero`` extrapolation).
    !!}
    use :: Error       , only : Error_Report
    use :: Table_Labels, only : extrapolationTypeExtrapolate, extrapolationTypeFix, extrapolationTypeZero, extrapolationTypeAbort
    implicit none
    double precision                                  , intent(in   )               :: coordinate       , inverseDelta
    double precision                                  , intent(in   ), dimension(:) :: abscissae
    type            (rangeLattice                    ), intent(in   )               :: lattice
    type            (enumerationExtrapolationTypeType), intent(in   )               :: extrapolationType
    character       (len=1                           ), intent(in   )               :: label
    integer                                           , intent(  out)               :: i
    double precision                                  , intent(  out)               :: h
    logical                                           , intent(  out)               :: isClamped        , isZeroed
    integer                                                                         :: count

    count    =size(abscissae)
    isClamped=.false.
    isZeroed =.false.
    ! Determine the location in the table. Within the range the index is limited so that the upper end of the range falls in
    ! the final interval.
    if      (coordinate < abscissae(    1)) then
       i=1
    else if (coordinate > abscissae(count)) then
       i=count-1
    else
       i=Table_Uniform_Interval(coordinate,abscissae,inverseDelta,lattice)
    end if
    ! Compute interpolation factor.
    h=(coordinate-abscissae(i))*inverseDelta
    ! Apply the extrapolation type beyond the range.
    if (coordinate < abscissae(1) .or. coordinate > abscissae(count)) then
       select case (extrapolationType%ID)
       case (extrapolationTypeExtrapolate%ID)
          ! Nothing to do - the interpolation factor extrapolates linearly from the final interval.
       case (extrapolationTypeFix        %ID,extrapolationTypeZero%ID)
          ! Pin the interpolation factor to the boundary.
          if (coordinate < abscissae(1)) then
             h=0.0d0
          else
             h=1.0d0
          end if
          isClamped=.true.
          isZeroed =extrapolationType == extrapolationTypeZero
       case (extrapolationTypeAbort      %ID)
          if (coordinate < abscissae(1)) then
             call Error_Report(label//' is below range - extrapolation type "abort" forbids extrapolation'//{introspection:location})
          else
             call Error_Report(label//' is above range - extrapolation type "abort" forbids extrapolation'//{introspection:location})
          end if
       case default
          call Error_Report(label//' is out of range - unknown extrapolation method'//{introspection:location})
       end select
    end if
    return
  end subroutine Table_2DLogLogLin_Axis_Factors

  subroutine Table_2DLogLogLin_Interpolation_Reset(self)
    !!{RST
    Discard every memoized quantity of a 2D log-log-linear table---the bracketing indices and interpolation factors, and the
    interpolated value and gradient computed from them.
    !!}
    implicit none
    class(table2DLogLogLin), intent(inout) :: self

    self%tablePrevious       =-1
    self%dTablePrevious      =-1
    self%dimPrevious         =-1
    self%xPrevious           =-1.0d0
    self%yPrevious           =-1.0d0
    self%dxPrevious          =-1.0d0
    self%dyPrevious          =-1.0d0
    self%xPreviousSet        =.false.
    self%yPreviousSet        =.false.
    self%hx                  =-1.0d0
    self%hy                  =-1.0d0
    self%xLinearPrevious     =-1.0d0
    self%yLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    self%yLogarithmicPrevious=-1.0d0
    return
  end subroutine Table_2DLogLogLin_Interpolation_Reset

  subroutine Table_Linear_Monotone_CSpline_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D linear table.
    !!}
    use :: Error            , only : Error_Report
    use :: Numerical_Ranges , only : Make_Range                  , rangeTypeLinear      , rangeLattice
    use :: Table_Labels     , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DLinearMonotoneCSpline    ), intent(inout)                         :: self
    double precision                                  , intent(in   )                         :: xMaximum         , xMinimum
    integer                                           , intent(in   )                         :: xCount
    integer                                           , intent(in   ), optional               :: tableCount
    type            (enumerationextrapolationTypeType), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                                                   :: tableCountActual

    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Discard any lattice on which the table was previously tabulated - the abscissae are being rebuilt from the given range.
    self%lattice=rangeLattice()
    ! Allocate arrays and construct the x-range.
    self%xCount=xCount
    allocate(self%xv(xCount                   ))
    allocate(self%yv(xCount  ,tableCountActual))
    allocate(self%av(xCount  ,tableCountActual))
    allocate(self%bv(xCount-1,tableCountActual))
    allocate(self%cv(xCount-1,tableCountActual))
    self%xv           =Make_Range(xMinimum,xMaximum,xCount,rangeType=rangeTypeLinear)
    self%       deltaX=self%xv(2)-self%xv(1)
    self%inverseDeltaX=1.0d0/self%deltaX
    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%iPrevious     =-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    ! Set extrapolation type.
    if (present(extrapolationType)) then
       if (any(extrapolationType == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
       self%extrapolationType=extrapolationType
    else
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_Linear_Monotone_CSpline_1D_Create

  subroutine Table_Linear_Monotone_CSpline_1D_Destroy(self)
    !!{RST
    Destroy a linear cubic-spline 1-D table.
    !!}
    implicit none
    class(table1DLinearMonotoneCSpline), intent(inout) :: self

    call Table_1D_Destroy(self)
    if (allocated(self%av)) deallocate(self%av)
    if (allocated(self%bv)) deallocate(self%bv)
    if (allocated(self%cv)) deallocate(self%cv)
    return
  end subroutine Table_Linear_Monotone_CSpline_1D_Destroy

  subroutine Table_Linear_Monotone_CSpline_1D_Populate(self,y,table,computeSpline)
    !!{RST
    Populate a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneCSpline)              , intent(inout)           :: self
    double precision                              , dimension(:), intent(in   )           :: y
    integer                                                     , intent(in   ), optional :: table
    logical                                                     , intent(in   ), optional :: computeSpline
    integer                                                                               :: tableActual
    logical                                                                               :: computeSplineActual

    ! Validate the input.
    if (.not.allocated(self%yv)       ) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y)) call Error_Report("provided y array is of wrong size"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(:,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Linear_Monotone_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Linear_Monotone_CSpline_1D_Populate

  subroutine Table_Linear_Monotone_CSpline_1D_Populate_Single(self,y,i,table,computeSpline)
    !!{RST
    Populate a single element of a 1-D linear table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneCSpline), intent(inout)           :: self
    double precision                              , intent(in   )           :: y
    integer                                       , intent(in   )           :: i
    integer                                       , intent(in   ), optional :: table
    logical                                       , intent(in   ), optional :: computeSpline
    integer                                                                 :: tableActual
    logical                                                                 :: computeSplineActual

    ! Validate the input.
    if (.not.allocated(self%yv)           ) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table

    ! Store the y values.
    self%yv(i,tableActual)=y

    ! Compute the spline interpolation for this table.
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Linear_Monotone_CSpline_1D_Compute_Spline(self,tableActual)
    return
  end subroutine Table_Linear_Monotone_CSpline_1D_Populate_Single

  double precision function Table_Linear_Monotone_CSpline_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearMonotoneCSpline), intent(inout)           :: self
    double precision                              , intent(in   )           :: x
    integer                                       , intent(in   ), optional :: table
    integer                                       , intent(  out), optional :: status
    integer                                                                 :: i     , tableActual
    double precision                                                        :: dx    , xEffective

    ! Determine which table to use.
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%xPrevious .or. tableActual /= self%tablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          i=self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%xPrevious    =x
       self%tablePrevious=tableActual
       self%    yPrevious=self%yv(i,tableActual)+self%av(i,tableActual)*dx+self%bv(i,tableActual)*dx**2+self%cv(i,tableActual)*dx**3
    end if
    Table_Linear_Monotone_CSpline_1D_Interpolate=self%yPrevious
    return
  end function Table_Linear_Monotone_CSpline_1D_Interpolate

  double precision function Table_Linear_Monotone_CSpline_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearMonotoneCSpline), intent(inout)           :: self
    double precision                              , intent(in   )           :: x
    integer                                       , intent(in   ), optional :: table
    integer                                       , intent(  out), optional :: status
    integer                                                                 :: i     , tableActual
    double precision                                                        :: dx    , xEffective

    ! Determine which table to use.
    ! Beyond the range of the table, with "fix" or "zero" extrapolation, the gradient is zero. This is tested before the memoized
    ! result is used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Linear_Monotone_CSpline_1D_Interpolate_Gradient=0.0d0
       return
    end if
    tableActual=1
    if (present(table)) tableActual=table
    ! Check for recall with same value as previous call.
    if (x /= self%dxPrevious .or. tableActual /= self%dTablePrevious) then
       xEffective=self%xEffective(x,status)
       ! Determine the location in the table.
       if      (xEffective <  self%xv(          1)) then
          i=1
       else if (xEffective >= self%xv(self%xCount)) then
          i=self%xCount-1
       else
          i=Table_Uniform_Interval(xEffective,self%xv,self%inverseDeltaX,self%lattice)
       end if
       ! Compute offset from tabulated point.
       dx=xEffective-self%xv(i)
       ! Interpolate in the table.
       self%dxPrevious    =x
       self%dTablePrevious=tableActual
       self%    dyPrevious=self%av(i,tableActual)+2.0d0*self%bv(i,tableActual)*dx+3.0d0*self%cv(i,tableActual)*dx**2
    end if
    Table_Linear_Monotone_CSpline_1D_Interpolate_Gradient=self%dyPrevious
    return
  end function Table_Linear_Monotone_CSpline_1D_Interpolate_Gradient

  function Table_Linear_Monotone_CSpline_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Returns a set of weights for trapezoidal integration on the table between limits ``x0`` and ``x1``.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneCSpline   ), intent(inout)                               :: self
    double precision                                 , intent(in   )                               :: x0, x1
    procedure       (tablesIntegrationWeightFunction), intent(in   )           , pointer, optional :: integrand
    double precision                                 , dimension(size(self%xv))                    :: Table_Linear_Monotone_CSpline_Integration_Weights
    !$GLC attributes unused :: self, x0, x1, integrand

    Table_Linear_Monotone_CSpline_Integration_Weights=0.0d0
    call Error_Report('integration weights not supported'//{introspection:location})
    return
  end function Table_Linear_Monotone_CSpline_Integration_Weights

  subroutine Table_Logarithmic_Monotone_CSpline_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D logarithmic table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneCSpline), intent(inout)                         :: self
    double precision                                   , intent(in   )                         :: xMaximum         , xMinimum
    integer                                            , intent(in   )                         :: xCount
    type            (enumerationExtrapolationTypeType ), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                            , intent(in   ), optional               ::  tableCount

    self%previousSet         =.false.
    self%xLinearPrevious     =-1.0d0
    self%xLogarithmicPrevious=-1.0d0
    ! Call the creator for linear tables with the logarithms of the input x range.
    call self%table1DLinearMonotoneCSpline%create(log(xMinimum),log(xMaximum),xCount,tableCount,extrapolationType)
    ! Store the minimum and maximum x-values for rapid look-up.
    self%xMinimum=exp(self%xv(     1))
    self%xMaximum=exp(self%xv(xCount))
    return
  end subroutine Table_Logarithmic_Monotone_CSpline_1D_Create

  double precision function Table_Logarithmic_Monotone_CSpline_1D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a logarithmic 1D table.
    !!}
    implicit none
    class  (table1DLogarithmicMonotoneCSpline), intent(inout) :: self
    integer                                   , intent(in   ) :: i

    ! Check for end-points, and return stored values if possible.
    if      (i ==  1                      ) then
       Table_Logarithmic_Monotone_CSpline_1D_X=self%xMinimum
    else if (i == -1 .or. i == self%xCount) then
       Table_Logarithmic_Monotone_CSpline_1D_X=self%xMaximum
    else
       ! No stored value is available - simply look up the required value.
       Table_Logarithmic_Monotone_CSpline_1D_X=exp(self%table1DLinearMonotoneCSpline%x(i))
    end if
    return
  end function Table_Logarithmic_Monotone_CSpline_1D_X

  function Table_Logarithmic_Monotone_CSpline_1D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneCSpline), intent(in   )            :: self
    double precision                                   , dimension(size(self%xv)) :: Table_Logarithmic_Monotone_CSpline_1D_Xs

    Table_Logarithmic_Monotone_CSpline_1D_Xs=exp(self%table1DLinearMonotoneCSpline%xs())
    return
  end function Table_Logarithmic_Monotone_CSpline_1D_Xs

  double precision function Table_Logarithmic_Monotone_CSpline_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneCSpline), intent(inout)           :: self
    double precision                                   , intent(in   )           :: x
    integer                                            , intent(in   ), optional :: table
    integer                                            , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_Monotone_CSpline_1D_Interpolate=self%table1DLinearMonotoneCSpline%interpolate(self%xLogarithmicPrevious,table,status)
    return
  end function Table_Logarithmic_Monotone_CSpline_1D_Interpolate

  double precision function Table_Logarithmic_Monotone_CSpline_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform linear interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneCSpline), intent(inout)           :: self
    double precision                                   , intent(in   )           :: x
    integer                                            , intent(in   ), optional :: table
    integer                                            , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_Monotone_CSpline_1D_Interpolate_Gradient=self%table1DLinearMonotoneCSpline%interpolateGradient(self%xLogarithmicPrevious,table,status)/x
    return
  end function Table_Logarithmic_Monotone_CSpline_1D_Interpolate_Gradient

  subroutine Table_Linear_Monotone_QHermite_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D linear table with monotonic quintic Hermite interpolation.
    !!}
    use :: Error            , only : Error_Report
    use :: Numerical_Ranges , only : Make_Range                  , rangeTypeLinear
    use :: Table_Labels     , only : extrapolationTypeExtrapolate, extrapolationTypeZero
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)                         :: self
    double precision                                     , intent(in   )                         :: xMaximum         , xMinimum
    integer                                              , intent(in   )                         :: xCount
    integer                                              , intent(in   ), optional               :: tableCount
    type            (enumerationextrapolationTypeType   ), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                                                      :: tableCountActual

    if (xCount < 2) call Error_Report('at least two points are required'//{introspection:location})
    ! Determine number of tables.
    tableCountActual=1
    if (present(tableCount)) tableCountActual=tableCount
    ! Allocate arrays and construct the x-range.
    self%xCount=xCount
    allocate(self%xv(    xCount                   ))
    allocate(self%yv(    xCount  ,tableCountActual))
    allocate(self%qv(0:5,xCount-1,tableCountActual))
    self%xv             =Make_Range(xMinimum,xMaximum,xCount,rangeType=rangeTypeLinear)
    self%       deltaX  =self%xv(2)-self%xv(1)
    self%inverseDeltaX  =1.0d0/self%deltaX
    self%latticeAnchored    =.false.
    self%latticeIndexMinimum=0
    call Table_Monotone_QHermite_1D_Reset(self)
    ! Set extrapolation type.
    if (present(extrapolationType)) then
       if (any(extrapolationType == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
       self%extrapolationType=extrapolationType
    else
       self%extrapolationType=extrapolationTypeExtrapolate
    end if
    return
  end subroutine Table_Linear_Monotone_QHermite_1D_Create

  subroutine Table_Monotone_QHermite_1D_Reset(self)
    !!{RST
    Reset the memoized interpolation state of a monotonic quintic Hermite table.
    !!}
    implicit none
    class(table1DLinearMonotoneQuinticHermite), intent(inout) :: self

    self%tablePrevious =-1
    self%dTablePrevious=-1
    self%xPrevious     =-1.0d0
    self%dxPrevious    =-1.0d0
    select type (self)
    class is (table1DLogarithmicMonotoneQuinticHermite)
       self%previousSet         =.false.
       self%xLinearPrevious     =-1.0d0
       self%xLogarithmicPrevious=-1.0d0
    end select
    return
  end subroutine Table_Monotone_QHermite_1D_Reset

  subroutine Table_Monotone_QHermite_1D_Extend_(self,lattice,xValues,deltaX,isComputed,tableCount,extrapolationType)
    !!{RST
    Worker used to extend monotonic quintic Hermite tables onto an absolute lattice. The tabulated values are preserved; the
    interpolating coefficients are discarded, to be rebuilt when the table is next populated (those of the intervals near the
    former ends of the table change, as the derivatives there are now estimated from the full stencil).
    !!}
    use :: Numerical_Ranges, only : rangeLattice
    use :: Table_Labels    , only : extrapolationTypeZero
    use :: Error           , only : Error_Report
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)                            :: self
    type            (rangeLattice                       ), intent(in   )                            :: lattice
    double precision                                     , intent(in   )             , dimension(:) :: xValues
    double precision                                     , intent(in   )                            :: deltaX
    logical                                              , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                              , intent(in   ), optional                  :: tableCount
    type            (enumerationExtrapolationTypeType   ), intent(in   ), optional   , dimension(2) :: extrapolationType

    if (lattice%count < 2) call Error_Report('at least two points are required'//{introspection:location})
    if (present(extrapolationType)) then
       if (any(extrapolationType == extrapolationTypeZero)) call Error_Report('zero extrapolation is not supported'//{introspection:location})
    end if
    call Table_1D_Extend_Uniform(self,lattice,xValues,isComputed,tableCount,extrapolationType)
    if (allocated(self%qv)) deallocate(self%qv)
    allocate(self%qv(0:5,size(self%yv,dim=1)-1,size(self%yv,dim=2)))
    self%qv=0.0d0
    ! The spacing comes from the lattice - see `Table_1D_Extend_Uniform`.
    self%       deltaX      =      deltaX
    self%inverseDeltaX      =1.0d0/deltaX
    self%latticeAnchored    =.true.
    self%latticeIndexMinimum=lattice%indexMinimum
    call Table_Monotone_QHermite_1D_Reset(self)
    return
  end subroutine Table_Monotone_QHermite_1D_Extend_

  subroutine Table_Linear_Monotone_QHermite_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D linearly-spaced monotonic quintic Hermite table onto an absolute lattice.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerUnit
    implicit none
    class  (table1DLinearMonotoneQuinticHermite), intent(inout)                            :: self
    type   (rangeLattice                       ), intent(in   )                            :: lattice
    logical                                     , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                     , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType   ), intent(in   ), optional  , dimension(2)  :: extrapolationType

    if (lattice%scheme /= gridSchemePerUnit) call Error_Report('a linearly-spaced table requires a `perUnit` gridding scheme'//{introspection:location})
    call Table_Monotone_QHermite_1D_Extend_(self,lattice,lattice%values(),lattice%step(),isComputed,tableCount,extrapolationType)
    return
  end subroutine Table_Linear_Monotone_QHermite_1D_Extend

  subroutine Table_Linear_Monotone_QHermite_1D_Destroy(self)
    !!{RST
    Destroy a monotonic quintic Hermite 1-D table.
    !!}
    implicit none
    class(table1DLinearMonotoneQuinticHermite), intent(inout) :: self

    call Table_1D_Destroy(self)
    if (allocated(self%qv)) deallocate(self%qv)
    return
  end subroutine Table_Linear_Monotone_QHermite_1D_Destroy

  subroutine Table_Linear_Monotone_QHermite_1D_Populate(self,y,table,computeSpline)
    !!{RST
    Populate a 1-D monotonic quintic Hermite table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneQuinticHermite)              , intent(inout)           :: self
    double precision                                     , dimension(:), intent(in   )           :: y
    integer                                                            , intent(in   ), optional :: table
    logical                                                            , intent(in   ), optional :: computeSpline
    integer                                                                                      :: tableActual
    logical                                                                                      :: computeSplineActual

    if (.not.allocated(self%yv)       ) call Error_Report("create the table before populating it"//{introspection:location})
    if (size(self%yv,dim=1) /= size(y)) call Error_Report("provided y array is of wrong size"    //{introspection:location})
    tableActual=1
    if (present(table)) tableActual=table
    self%yv(:,tableActual)=y
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Monotone_QHermite_1D_Coefficients(self,tableActual)
    return
  end subroutine Table_Linear_Monotone_QHermite_1D_Populate

  subroutine Table_Linear_Monotone_QHermite_1D_Populate_Single(self,y,i,table,computeSpline)
    !!{RST
    Populate a single element of a 1-D monotonic quintic Hermite table.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)           :: self
    double precision                                     , intent(in   )           :: y
    integer                                              , intent(in   )           :: i
    integer                                              , intent(in   ), optional :: table
    logical                                              , intent(in   ), optional :: computeSpline
    integer                                                                        :: tableActual
    logical                                                                        :: computeSplineActual

    if (.not.allocated(self%yv)           ) call Error_Report("create the table before populating it"//{introspection:location})
    if (i < 1 .or. i > size(self%yv,dim=1)) call Error_Report("provided i value is out of bounds"    //{introspection:location})
    tableActual=1
    if (present(table)) tableActual=table
    self%yv(i,tableActual)=y
    computeSplineActual=.true.
    if (present(computeSpline)) computeSplineActual=computeSpline
    if (computeSplineActual) call Table_Monotone_QHermite_1D_Coefficients(self,tableActual)
    return
  end subroutine Table_Linear_Monotone_QHermite_1D_Populate_Single

  subroutine Table_Monotone_QHermite_1D_Coefficients(self,table)
    !!{RST
    Compute the coefficients of the interpolating quintic in each interval of the ``table``\ :math:`^\mathrm{th}` table. The
    first and second derivatives are estimated at each point by central differences of the highest order (up to sixth) for
    which the table has the points, and by second-order one-sided differences at the end points, then limited to guarantee
    monotonicity (see ``table1DLinearMonotoneQuinticHermite``). Each interval is then interpolated, in the variable
    :math:`t=(x-x_i)/h\in[0,1]`, by the quintic

    .. math::
       p(t) = \sum_{k=0}^5 q_k t^k,

    which matches the values, :math:`y_{i,i+1}`, and the scaled first, :math:`h y^\prime_{i,i+1}`, and second,
    :math:`h^2 y^{\prime\prime}_{i,i+1}`, derivatives at its two ends.
    !!}
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)                  :: self
    integer                                              , intent(in   )                  :: table
    ! Limits on the first and second derivatives which guarantee monotonicity - see `table1DLinearMonotoneQuinticHermite`.
    double precision                                     , parameter                      :: slopeRatioMaximum=1.75d0, curvatureRatioMaximum=3.0d0
    double precision                                     , dimension(size(self%yv,dim=1)) :: derivativeFirst         , derivativeSecond
    integer                                                                               :: i                       , n
    double precision                                                                      :: secantLeft              , secantRight                , &
         &                                                                                   secantMinimum           , signData                   , &
         &                                                                                   changeY

    n=size(self%yv,dim=1)
    ! Estimate derivatives - working with derivatives scaled by the spacing, h, throughout: `derivativeFirst` holds h y′,
    ! `derivativeSecond` holds h² y″.
    associate (y => self%yv(:,table))
      do i=1,n
         if      (i >= 4 .and. i <= n-3) then
            derivativeFirst (i)=(-      y(i-3)+ 9.0d0*y(i-2)- 45.0d0*y(i-1)             + 45.0d0*y(i+1)- 9.0d0*y(i+2)+      y(i+3))/ 60.0d0
            derivativeSecond(i)=(+2.0d0*y(i-3)-27.0d0*y(i-2)+270.0d0*y(i-1)-490.0d0*y(i)+270.0d0*y(i+1)-27.0d0*y(i+2)+2.0d0*y(i+3))/180.0d0
         else if (i >= 3 .and. i <= n-2) then
            derivativeFirst (i)=(             +       y(i-2)-  8.0d0*y(i-1)             +  8.0d0*y(i+1)-       y(i+2)             )/ 12.0d0
            derivativeSecond(i)=(             -       y(i-2)+ 16.0d0*y(i-1)- 30.0d0*y(i)+ 16.0d0*y(i+1)-       y(i+2)             )/ 12.0d0
         else if (i >= 2 .and. i <= n-1) then
            derivativeFirst (i)=(                           -        y(i-1)             +        y(i+1)                           )/  2.0d0
            derivativeSecond(i)=(                           +        y(i-1)-  2.0d0*y(i)+        y(i+1)                           )
         else if (n == 2) then
            derivativeFirst (i)=y(2)-y(1)
            derivativeSecond(i)=0.0d0
         else if (i == 1) then
            derivativeFirst (i)=(-3.0d0*y(1)+4.0d0*y(  2)-y(  3))/2.0d0
            derivativeSecond(i)=(+      y(1)-2.0d0*y(  2)+y(  3))
         else
            derivativeFirst (i)=(+3.0d0*y(n)-4.0d0*y(n-1)+y(n-2))/2.0d0
            derivativeSecond(i)=(+      y(n)-2.0d0*y(n-1)+y(n-2))
         end if
      end do
      ! Limit the derivatives to guarantee monotonicity.
      do i=1,n
         if (i > 1) then
            secantLeft =y(i  )-y(i-1)
         else
            secantLeft =y(i+1)-y(i  )
         end if
         if (i < n) then
            secantRight=y(i+1)-y(i  )
         else
            secantRight=y(i  )-y(i-1)
         end if
         if (secantLeft == 0.0d0 .or. secantRight == 0.0d0 .or. sign(1.0d0,secantLeft) /= sign(1.0d0,secantRight)) then
            ! The data are flat to one side of this point, or it is a local extremum - the interpolant must be stationary here.
            derivativeFirst (i)=0.0d0
            derivativeSecond(i)=0.0d0
         else
            signData           =sign(1.0d0,secantLeft)
            secantMinimum      =min(abs(secantLeft),abs(secantRight))
            derivativeFirst (i)=signData*min(max(signData*derivativeFirst(i),0.0d0),slopeRatioMaximum*secantMinimum)
            derivativeSecond(i)=max(min(derivativeSecond(i),+curvatureRatioMaximum*abs(derivativeFirst(i))),-curvatureRatioMaximum*abs(derivativeFirst(i)))
         end if
      end do
      ! Compute the coefficients of the quintic in each interval.
      do i=1,n-1
         changeY           =y(i+1)-y(i)
         self%qv(0,i,table)=+      y(i)
         self%qv(1,i,table)=               +      derivativeFirst(i)
         self%qv(2,i,table)=                                                                   +0.5d0*derivativeSecond(i)
         self%qv(3,i,table)=+10.0d0*changeY-6.0d0*derivativeFirst(i)-4.0d0*derivativeFirst(i+1)-1.5d0*derivativeSecond(i)+0.5d0*derivativeSecond(i+1)
         self%qv(4,i,table)=-15.0d0*changeY+8.0d0*derivativeFirst(i)+7.0d0*derivativeFirst(i+1)+1.5d0*derivativeSecond(i)-      derivativeSecond(i+1)
         self%qv(5,i,table)=+ 6.0d0*changeY-3.0d0*derivativeFirst(i)-3.0d0*derivativeFirst(i+1)-0.5d0*derivativeSecond(i)+0.5d0*derivativeSecond(i+1)
      end do
    end associate
    ! Reset memoized values, which may refer to the previous coefficients.
    call Table_Monotone_QHermite_1D_Reset(self)
    return
  end subroutine Table_Monotone_QHermite_1D_Coefficients

  subroutine Table_Monotone_QHermite_1D_Locate(self,x,i,t)
    !!{RST
    Locate the interval, ``i``, of a monotonic quintic Hermite table containing the internal coordinate ``x``, and the position,
    ``t``, within it. For a table built on an absolute lattice the interval is found from the lattice index of ``x``, so that
    both ``i`` (relative to the lattice) and ``t`` are independent of the range of the table. Beyond the ends of the table the
    end intervals are used (with ``t`` outside of :math:`[0,1]`).
    !!}
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(in   ) :: self
    double precision                                     , intent(in   ) :: x
    integer                                              , intent(  out) :: i
    double precision                                     , intent(  out) :: t

    if      (x <  self%xv(          1)) then
       i=1
    else if (x >= self%xv(self%xCount)) then
       i=self%xCount-1
    else if (self%latticeAnchored) then
       ! Note that the interval is *not* found from the offset relative to the first point of the table, `x-xv(1)`, as the result
       ! would then depend (in its final bits) on the lower limit of the table.
       i=floor(x*self%inverseDeltaX)-self%latticeIndexMinimum+1
       i=max(min(i,self%xCount-1),1)
       ! The product x/h may round to either side of an integer when x is (within rounding) a tabulated point, which would place
       ! that point at t≈1 in the interval below rather than at t=0 in its own interval. Since the interval below may lie at the
       ! end of the table (and so depend on its range), correct the index against the tabulated points themselves - these are
       ! bit-identical in any table on the same lattice, so the result remains independent of the range.
       if      (i < self%xCount-1 .and. x >= self%xv(i+1)) then
          i=i+1
       else if (i > 1             .and. x <  self%xv(i  )) then
          i=i-1
       end if
    else
       i=int((x-self%xv(1))*self%inverseDeltaX)+1
       i=max(min(i,self%xCount-1),1)
    end if
    t=(x-self%xv(i))*self%inverseDeltaX
    return
  end subroutine Table_Monotone_QHermite_1D_Locate

  double precision function Table_Linear_Monotone_QHermite_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform monotonic quintic Hermite interpolation in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)           :: self
    double precision                                     , intent(in   )           :: x
    integer                                              , intent(in   ), optional :: table
    integer                                              , intent(  out), optional :: status
    integer                                                                        :: i     , tableActual
    double precision                                                               :: t
    double precision                                     , dimension(0:5)          :: q

    tableActual=1
    if (present(table)) tableActual=table
    if (x /= self%xPrevious .or. tableActual /= self%tablePrevious) then
       call Table_Monotone_QHermite_1D_Locate(self,self%xEffective(x,status),i,t)
       self%xPrevious    =x
       self%tablePrevious=tableActual
       ! Note that the coefficients are copied to a local array: an `associate` to the section would renumber its index from 1.
       q             =self%qv(:,i,tableActual)
       self%yPrevious=q(0)+t*(q(1)+t*(q(2)+t*(q(3)+t*(q(4)+t*q(5)))))
    end if
    Table_Linear_Monotone_QHermite_1D_Interpolate=self%yPrevious
    return
  end function Table_Linear_Monotone_QHermite_1D_Interpolate

  double precision function Table_Linear_Monotone_QHermite_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform monotonic quintic Hermite interpolation of the gradient in a linear 1D table.
    !!}
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)           :: self
    double precision                                     , intent(in   )           :: x
    integer                                              , intent(in   ), optional :: table
    integer                                              , intent(  out), optional :: status
    integer                                                                        :: i     , tableActual
    double precision                                                               :: t
    double precision                                     , dimension(0:5)          :: q

    ! Beyond the range of the table, with "fix" extrapolation, the gradient is zero. This is tested before the memoized result is
    ! used, as all points beyond the range share the same effective x.
    if (Table1D_Gradient_Vanishes(self,x,status)) then
       Table_Linear_Monotone_QHermite_1D_Interpolate_Gradient=0.0d0
       return
    end if
    tableActual=1
    if (present(table)) tableActual=table
    if (x /= self%dxPrevious .or. tableActual /= self%dTablePrevious) then
       call Table_Monotone_QHermite_1D_Locate(self,self%xEffective(x,status),i,t)
       self%dxPrevious    =x
       self%dTablePrevious=tableActual
       q              =self%qv(:,i,tableActual)
       self%dyPrevious=(q(1)+t*(2.0d0*q(2)+t*(3.0d0*q(3)+t*(4.0d0*q(4)+t*5.0d0*q(5)))))*self%inverseDeltaX
    end if
    Table_Linear_Monotone_QHermite_1D_Interpolate_Gradient=self%dyPrevious
    return
  end function Table_Linear_Monotone_QHermite_1D_Interpolate_Gradient

  function Table_Linear_Monotone_QHermite_Integration_Weights(self,x0,x1,integrand)
    !!{RST
    Integration weights are not supported for monotonic quintic Hermite tables.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (table1DLinearMonotoneQuinticHermite), intent(inout)                               :: self
    double precision                                     , intent(in   )                               :: x0                                                , x1
    procedure       (tablesIntegrationWeightFunction    ), intent(in   )           , pointer, optional :: integrand
    double precision                                     , dimension(size(self%xv))                    :: Table_Linear_Monotone_QHermite_Integration_Weights
    !$GLC attributes unused :: self, x0, x1, integrand

    Table_Linear_Monotone_QHermite_Integration_Weights=0.0d0
    call Error_Report('integration weights not supported'//{introspection:location})
    return
  end function Table_Linear_Monotone_QHermite_Integration_Weights

  subroutine Table_Logarithmic_Monotone_QHermite_1D_Create(self,xMinimum,xMaximum,xCount,tableCount,extrapolationType)
    !!{RST
    Create a 1-D logarithmic table with monotonic quintic Hermite interpolation.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneQuinticHermite), intent(inout)                         :: self
    double precision                                          , intent(in   )                         :: xMaximum         , xMinimum
    integer                                                   , intent(in   )                         :: xCount
    type            (enumerationExtrapolationTypeType        ), intent(in   ), optional, dimension(2) :: extrapolationType
    integer                                                   , intent(in   ), optional               :: tableCount

    call self%table1DLinearMonotoneQuinticHermite%create(log(xMinimum),log(xMaximum),xCount,tableCount,extrapolationType)
    self%xMinimum=exp(self%xv(     1))
    self%xMaximum=exp(self%xv(xCount))
    return
  end subroutine Table_Logarithmic_Monotone_QHermite_1D_Create

  subroutine Table_Logarithmic_Monotone_QHermite_1D_Extend(self,lattice,isComputed,tableCount,extrapolationType)
    !!{RST
    Extend a 1-D logarithmically-spaced monotonic quintic Hermite table onto an absolute lattice.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerDecade, gridSchemePerOctave
    implicit none
    class  (table1DLogarithmicMonotoneQuinticHermite), intent(inout)                            :: self
    type   (rangeLattice                            ), intent(in   )                            :: lattice
    logical                                          , intent(  out), allocatable, dimension(:) :: isComputed
    integer                                          , intent(in   ), optional                  :: tableCount
    type   (enumerationExtrapolationTypeType        ), intent(in   ), optional   , dimension(2) :: extrapolationType

    if     (                                       &
         &   lattice%scheme /= gridSchemePerDecade &
         &  .and.                                  &
         &   lattice%scheme /= gridSchemePerOctave &
         & ) call Error_Report('a logarithmically-spaced table requires a `perDecade` or `perOctave` gridding scheme'//{introspection:location})
    ! The internal abscissae of this table type are the natural logarithms of the tabulation points.
    call Table_Monotone_QHermite_1D_Extend_(self,lattice,lattice%valuesLogarithmic(),lattice%stepLogarithmic(),isComputed,tableCount,extrapolationType)
    ! See `Table_Logarithmic_CSpline_1D_Extend` for why the end points come from the stored abscissae, not from the lattice.
    self%xMinimum=exp(self%xv(          1))
    self%xMaximum=exp(self%xv(self%xCount))
    return
  end subroutine Table_Logarithmic_Monotone_QHermite_1D_Extend

  double precision function Table_Logarithmic_Monotone_QHermite_1D_X(self,i)
    !!{RST
    Return the ``i``\ :math:`^\mathrm{th}` :math:`x`-value for a logarithmic 1D table.
    !!}
    implicit none
    class  (table1DLogarithmicMonotoneQuinticHermite), intent(inout) :: self
    integer                                          , intent(in   ) :: i

    if      (i ==  1                      ) then
       Table_Logarithmic_Monotone_QHermite_1D_X=self%xMinimum
    else if (i == -1 .or. i == self%xCount) then
       Table_Logarithmic_Monotone_QHermite_1D_X=self%xMaximum
    else
       Table_Logarithmic_Monotone_QHermite_1D_X=exp(self%table1DLinearMonotoneQuinticHermite%x(i))
    end if
    return
  end function Table_Logarithmic_Monotone_QHermite_1D_X

  function Table_Logarithmic_Monotone_QHermite_1D_Xs(self)
    !!{RST
    Return the :math:`x`-values for a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneQuinticHermite), intent(in   )            :: self
    double precision                                          , dimension(size(self%xv)) :: Table_Logarithmic_Monotone_QHermite_1D_Xs

    Table_Logarithmic_Monotone_QHermite_1D_Xs=exp(self%table1DLinearMonotoneQuinticHermite%xs())
    return
  end function Table_Logarithmic_Monotone_QHermite_1D_Xs

  double precision function Table_Logarithmic_Monotone_QHermite_1D_Interpolate(self,x,table,status)
    !!{RST
    Perform monotonic quintic Hermite interpolation in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneQuinticHermite), intent(inout)           :: self
    double precision                                          , intent(in   )           :: x
    integer                                                   , intent(in   ), optional :: table
    integer                                                   , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_Monotone_QHermite_1D_Interpolate=self%table1DLinearMonotoneQuinticHermite%interpolate(self%xLogarithmicPrevious,table,status)
    return
  end function Table_Logarithmic_Monotone_QHermite_1D_Interpolate

  double precision function Table_Logarithmic_Monotone_QHermite_1D_Interpolate_Gradient(self,x,table,status)
    !!{RST
    Perform monotonic quintic Hermite interpolation of the gradient in a logarithmic 1D table.
    !!}
    implicit none
    class           (table1DLogarithmicMonotoneQuinticHermite), intent(inout)           :: self
    double precision                                          , intent(in   )           :: x
    integer                                                   , intent(in   ), optional :: table
    integer                                                   , intent(  out), optional :: status

    if (.not.self%previousSet .or. x /= self%xLinearPrevious) then
       self%previousSet         =.true.
       self%xLinearPrevious     =    x
       self%xLogarithmicPrevious=Table_Logarithmic_Coordinate(x,self%xv)
    end if
    Table_Logarithmic_Monotone_QHermite_1D_Interpolate_Gradient=self%table1DLinearMonotoneQuinticHermite%interpolateGradient(self%xLogarithmicPrevious,table,status)/x
    return
  end function Table_Logarithmic_Monotone_QHermite_1D_Interpolate_Gradient

  subroutine Table_2D_LinLinLin_Create(self,x,y,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Create a 2-D linear-linear-linear table.

    Extrapolation beyond the tabulated abscissae defaults to ``extrapolationTypeAbort``---a table created over an explicit set
    of abscissae has no defined behavior outside them, so a caller which wants one must ask for it. (A table built by
    ``extend`` instead takes the default of every table built on an absolute lattice, ``extrapolationTypeExtrapolate``.)
    !!}
    use :: Numerical_Ranges, only : rangeLattice
    use :: Table_Labels    , only : extrapolationTypeAbort
    implicit none
    class           (table2DLinLinLin                )              , intent(inout)           :: self
    double precision                                  , dimension(:), intent(in   )           :: x                 , y
    integer                                                         , intent(in   ), optional :: tableCount
    type            (enumerationExtrapolationTypeType)              , intent(in   ), optional :: extrapolationTypeX, extrapolationTypeY
    !![
    <optionalArgument name="tableCount"         defaultsTo="1"                     />
    <optionalArgument name="extrapolationTypeX" defaultsTo="extrapolationTypeAbort"/>
    <optionalArgument name="extrapolationTypeY" defaultsTo="extrapolationTypeAbort"/>
    !!]

    ! Discard any lattices on which the table was previously tabulated - the abscissae are being rebuilt from those given.
    self%latticeX          =rangeLattice()
    self%latticeY          =rangeLattice()
    ! Set the extrapolation types.
    self%extrapolationTypeX=extrapolationTypeX_
    self%extrapolationTypeY=extrapolationTypeY_
    ! Allocate arrays and construct the x- and y-ranges.
    self%xCount=size(x)
    self%yCount=size(y)
    if (allocated(self%xv)) deallocate(self%xv)
    if (allocated(self%yv)) deallocate(self%yv)
    if (allocated(self%zv)) deallocate(self%zv)
    allocate(self%xv(size(x)                    ))
    allocate(self%yv(        size(y)            ))
    allocate(self%zv(size(x),size(y),tableCount_))
    self%xv=x
    self%yv=y
    self%zv=0.0d0
    ! Build the interpolators.
    call self%interpolatorRebuild()
    return
  end subroutine Table_2D_LinLinLin_Create

  subroutine Table_2D_LinLinLin_Extend(self,latticeX,latticeY,isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    !!{RST
    Extend a 2-D linear-linear-linear table onto a pair of absolute lattices, creating it if it does not yet exist. Since the
    abscissae of such a table are uniformly spaced in :math:`x` and :math:`y`, only the ``perUnit`` gridding scheme is
    applicable.
    !!}
    use :: Error           , only : Error_Report
    use :: Numerical_Ranges, only : rangeLattice, gridSchemePerUnit
    implicit none
    class  (table2DLinLinLin                ), intent(inout)                              :: self
    type   (rangeLattice                    ), intent(in   )                              :: latticeX          , latticeY
    logical                                  , intent(  out), allocatable, dimension(:,:) :: isComputed
    integer                                  , intent(in   ), optional                    :: tableCount
    type   (enumerationExtrapolationTypeType), intent(in   ), optional                    :: extrapolationTypeX, extrapolationTypeY

    if (latticeX%scheme /= gridSchemePerUnit .or. latticeY%scheme /= gridSchemePerUnit) &
         & call Error_Report('a linearly-spaced table requires a `perUnit` gridding scheme'//{introspection:location})
    call Table_2D_Extend_Uniform(self,latticeX,latticeY,latticeX%values(),latticeY%values(),isComputed,tableCount,extrapolationTypeX,extrapolationTypeY)
    ! The interpolators hold their own copies of the abscissae and of the extrapolation types, so must be rebuilt from those
    ! which the extension has just installed.
    call self%interpolatorRebuild()
    return
  end subroutine Table_2D_LinLinLin_Extend

  subroutine Table_2D_LinLinLin_Interpolator_Rebuild(self)
    !!{RST
    Build the interpolators of a 2-D linear-linear-linear table from its abscissae and extrapolation types.
    !!}
    implicit none
    class(table2DLinLinLin), intent(inout) :: self

    self%interpolatorX=interpolator(self%xv,extrapolationType=self%extrapolationTypeX)
    self%interpolatorY=interpolator(self%yv,extrapolationType=self%extrapolationTypeY)
    return
  end subroutine Table_2D_LinLinLin_Interpolator_Rebuild

  double precision function Table_2D_LinLinLin_Interpolate(self,x,y,table)
    !!{RST
    Perform bilinear interpolation in a 2D linear-linear-linear table.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    implicit none
    class           (table2DLinLinLin), intent(inout)            :: self
    double precision                  , intent(in   )            :: x    , y
    integer                           , intent(in   ) , optional :: table
    integer         (c_size_t        )                           :: i    , j , &
         &                                                          ii   , jj
    double precision                  , dimension(0:1)           :: hi   , hj
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Compute interpolating factors.
    call self%interpolatorX%linearFactors(x,i,hi)
    call self%interpolatorY%linearFactors(y,j,hj)
    ! Perform the interpolation.
    Table_2D_LinLinLin_Interpolate=0.0d0
    do ii=0,1
       do jj=0,1
          Table_2D_LinLinLin_Interpolate=Table_2D_LinLinLin_Interpolate+self%zv(i+ii,j+jj,table_)*hi(ii)*hj(jj)
       end do
    end do
    return
  end function Table_2D_LinLinLin_Interpolate

  double precision function Table_2D_LinLinLin_Interpolate_Gradient(self,x,y,dim,table)
    !!{RST
    Perform bilinear interpolation of the gradient with respect to dimension ``dim`` in a 2D linear-linear-linear table.
    !!}
    use, intrinsic :: ISO_C_Binding, only : c_size_t
    use            :: Error        , only : Error_Report
    use            :: Table_Labels , only : extrapolationTypeFix
    implicit none
    class           (table2DLinLinLin), intent(inout)            :: self
    double precision                  , intent(in   )            :: x    , y
    integer                           , intent(in   )            :: dim
    integer                           , intent(in   ) , optional :: table
    integer         (c_size_t        )                           :: i    , j
    double precision                  , dimension(0:1)           :: hi   , hj
    !![
    <optionalArgument name="table" defaultsTo="1"/>
    !!]

    ! Compute interpolating factors.
    call self%interpolatorX%linearFactors(x,i,hi)
    call self%interpolatorY%linearFactors(y,j,hj)
    ! An axis which has been extrapolated to zero returns null weights - the function, and therefore its gradient, is zero
    ! there. Every other case returns weights which sum to unity.
    if (hi(0)+hi(1) <= 0.0d0 .or. hj(0)+hj(1) <= 0.0d0) then
       Table_2D_LinLinLin_Interpolate_Gradient=0.0d0
       return
    end if
    ! Beyond the tabulated range under `fix` extrapolation the interpolant is independent of the coordinate which is out of
    ! range, so its gradient with respect to that coordinate is zero. `linearFactors` has already pinned the interpolating
    ! factors of that axis to the boundary, so the gradient with respect to the *other* coordinate needs no such treatment.
    if     (                                                                                                                       &
         &   (dim == 1 .and. self%extrapolationTypeX == extrapolationTypeFix .and. (x < self%xv(1) .or. x > self%xv(self%xCount))) &
         &  .or.                                                                                                                   &
         &   (dim == 2 .and. self%extrapolationTypeY == extrapolationTypeFix .and. (y < self%yv(1) .or. y > self%yv(self%yCount))) &
         & ) then
       Table_2D_LinLinLin_Interpolate_Gradient=0.0d0
       return
    end if
    select case (dim)
    case (1)
       Table_2D_LinLinLin_Interpolate_Gradient=+(                                                        &
            &                                    +(-self%zv(i,j  ,table_)+self%zv(i+1,j  ,table_))*hj(0) &
            &                                    +(-self%zv(i,j+1,table_)+self%zv(i+1,j+1,table_))*hj(1) &
            &                                   )                                                        &
            &                                  /  (-self%xv(i           )+self%xv(i+1            ))
    case (2)
       Table_2D_LinLinLin_Interpolate_Gradient=+(                                                        &
            &                                    +(-self%zv(i  ,j,table_)+self%zv(i  ,j+1,table_))*hi(0) &
            &                                    +(-self%zv(i+1,j,table_)+self%zv(i+1,j+1,table_))*hi(1) &
            &                                   )                                                        &
            &                                  /  (-self%yv(    j       )+self%yv(    j+1       ))
    case default
       Table_2D_LinLinLin_Interpolate_Gradient=0.0d0
       call Error_Report('1 ≤ dim ≤ 2 is required'//{introspection:location})
    end select
    return
  end function Table_2D_LinLinLin_Interpolate_Gradient

  subroutine Table_2D_LinLinLin_Interpolator_Reinitialize(self)
    !!{RST
    Reinitialize the interpolators.
    !!}
    implicit none
    class(table2DLinLinLin), intent(inout) :: self

    call self%interpolatorX%GSLReallocate()
    call self%interpolatorY%GSLReallocate()
    return
  end subroutine Table_2D_LinLinLin_Interpolator_Reinitialize

end module Tables
