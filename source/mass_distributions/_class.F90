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
Contains a module which implements a class that provides mass distributions.
!!}

module Mass_Distributions
  !!{RST
  Implements a class that provides mass distributions.
  !!}
  use, intrinsic :: ISO_C_Binding, only : c_intptr_t
  use            :: Coordinates                         , only : coordinate                     , coordinateCartesian
  use            :: Galactic_Structure_Options          , only : enumerationComponentTypeType   , enumerationMassTypeType, massTypeAll           , massTypeDark                     , &
       &                                                         massTypeBaryonic               , massTypeGalactic       , massTypeGaseous       , massTypeStellar                  , &
       &                                                         massTypeBlackHole              , componentTypeAll       , componentTypeUnknown  , massTypeUnknown                  , &
       &                                                         componentTypeDisk              , componentTypeSpheroid  , componentTypeBlackHole, enumerationStructureErrorCodeType, &
       &                                                         componentTypeNuclearStarCluster
  use            :: Numerical_Random_Numbers            , only : randomNumberGeneratorClass
  use            :: Tensors                             , only : tensorRank2Dimension3Symmetric
  use            :: Numerical_Interpolation             , only : interpolator
  use            :: Root_Finder                         , only : rootFinder
  use            :: Satellite_Dynamical_Friction_Gaseous, only : dynamicalFrictionGaseousClass
  private
  public  :: massDistributionMatches_, massDistributionListAcquire, massDistributionListRelease
  
  !![
  <functionClass docformat="rst">
   <name>massDistribution</name>
   <descriptiveName>Mass Distributions</descriptiveName>
   <description>
   Class providing mass distributions---fully general descriptions of the spatial distribution of mass (dark matter, gas, stars, or black holes) in a galaxy or halo. Implementations provide the density profile :math:`\rho(\mathbf{x})`, gravitational potential :math:`\Phi(\mathbf{x})`, enclosed mass :math:`M(r)`, surface density, rotation curve, and velocity dispersion via the Jeans equation. The class also tracks the component and mass type of the distribution and supports arbitrary geometries, enabling self-consistent multi-component dynamical models of galaxies and halos.
   </description>
   <destructor>
    <code>
     call kinematicsDistributionDestructor(self)
    </code>
   </destructor>
   <method name="setKinematicsDistribution">
     <description>
     Set the kinematics distribution for this mass distribution.
     </description>
     <type>void</type>
     <pass>yes</pass>
     <argument>class(kinematicsDistributionClass), intent(in   ) :: kinematicsDistribution_</argument>
     <code>
       call kinematicsDistributionAcquire(self,kinematicsDistribution_)
     </code>
   </method>
   <method name="kinematicsDistribution">
     <description>
     Get a pointer to the kinematics distribution for this mass distribution.
     </description>
     <type>class(kinematicsDistributionClass)</type>
     <pass>yes</pass>
     <code>
      massDistributionKinematicsDistribution => self%kinematicsDistribution_
      call kinematicsDistributionIncrement(self)
     </code>
   </method>
   <method name="setTypes">
     <description>
     Set the component and mass types of the mass distribution.
     </description>
     <type>void</type>
     <pass>yes</pass>
     <argument>type(enumerationComponentTypeType), intent(in   ), optional :: componentType</argument>
     <argument>type(enumerationMassTypeType     ), intent(in   ), optional :: massType     </argument>
     <code>
       if (present(componentType)) self%componentType=componentType
       if (present(     massType)) self%     massType=     massType
     </code>
   </method>
   <method name="subset">
      <description>
      Return the subset of the mass distribution matching the given ``componentType`` and ``massType``.
      </description>
      <type>class(massDistributionClass)</type>
      <pass>yes</pass>
      <argument>type(enumerationComponentTypeType), intent(in   ), optional :: componentType</argument>
      <argument>type(enumerationMassTypeType     ), intent(in   ), optional :: massType     </argument>
      <code>
        if (self%matches(componentType,massType)) then
           call selfAcquire(self,massDistributionSubset)
        else
           massDistributionSubset => null()
        end if
      </code>
   </method>
   <method name="describe" >
    <description>
    Display a description of the mass distribution.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <modules>Display</modules>
    <code>
     call displayMessage('unknown')
    </code>
   </method>
   <method name="matches" >
    <description>
    Return true if this mass distribution matches the specified component and mass type.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <argument>type(enumerationComponentTypeType), intent(in   ), optional :: componentType</argument>
    <argument>type(enumerationMassTypeType     ), intent(in   ), optional :: massType     </argument>
    <code>
     massDistributionMatches=massDistributionMatches_(self%componentType,self%massType,componentType,massType)
    </code>
   </method>
   <method name="symmetry" >
    <description>
    Return the symmetry of the distribution.
    </description>
    <type>type(enumerationMassDistributionSymmetryType)</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      massDistributionSymmetry=massDistributionSymmetryNone
    </code>
   </method>
   <method name="isSphericallySymmetric" >
    <description>
    Return true if the distribution is spherically symmetric.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
     massDistributionIsSphericallySymmetric=.false.
    </code>
   </method>
   <method name="assumeMonotonicDecreasingSurfaceDensity" >
    <description>
    Return true if the distribution can be assumed to have a monotonically decreasing surface density.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
     massDistributionAssumeMonotonicDecreasingSurfaceDensity=.false.
    </code>
   </method>
   <method name="isDimensionless" >
    <description>
    Return true if the distribution is dimensionless. All gravitational quantities of a dimensionless distribution (potential,
    rotation curve, acceleration, tidal tensor, potential and kinetic energies, freefall radii and their rates of increase,
    specific angular momenta, and the velocity dispersions of its kinematics distribution) are computed in units with
    :math:`\mathrm{G}=1`, and times are in the corresponding dimensionless units. A dimensionless distribution is made
    dimensionful by wrapping it in a scaler (e.g. :galacticus-class:`massDistributionSphericalScaler`), which applies the
    appropriate factors of :math:`\mathrm{G}`.
    </description>
    <type>logical</type>
    <pass>yes</pass>
    <code>
     massDistributionIsDimensionless=self%dimensionless
    </code>
   </method>
   <method name="massTotal" >
    <description>
    Return the total mass of the distribution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
   <method name="acceleration" >
    <description>
    Return the gravitational acceleration due to the distribution at the given coordinates.
    </description>
    <type>type(coordinateCartesian)</type>
    <pass>yes</pass>
    <argument>class(coordinate), intent(in   ) :: coordinates  </argument>
   </method>
   <method name="tidalTensor" >
    <description>
    Return the gravitational tidal tensor due to the distribution at the given coordinates.
    </description>
    <type>type(tensorRank2Dimension3Symmetric)</type>
    <pass>yes</pass>
    <argument>class(coordinate), intent(in   ) :: coordinates  </argument>
   </method>
   <method name="density" >
    <description>
    Return the density of the distribution at the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate), intent(in   ) :: coordinates  </argument>
   </method>
   <method name="densitySphericalAverage" >
    <description>
    Return the average density on a spherical shell of the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: radius </argument>
   </method>
   <method name="densityGradientRadial" >
    <description>
    Return the radial gradient of density of the distribution at the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>class  (coordinate), intent(in   )           :: coordinates</argument>
    <argument>logical            , intent(in   ), optional :: logarithmic</argument>
   </method>
   <method name="densitySlopeLogarithmicGradient" >
    <description>
    Return the logarithmic gradient of the logarithmic density slope, :math:`\mathrm{d}(\mathrm{d}\ln\rho/\mathrm{d}\ln
    r)/\mathrm{d}\ln r`, at the given coordinates---that is, the second logarithmic derivative of the density.

    There is no default implementation: a distribution which does not provide one raises an error. The quantity is needed
    only where a calculation differentiates a function of the density slope itself, as
    :galacticus-class:`massDistributionHeatingTidal` does when its second-order coefficient depends on the slope, so
    implementing it is deferred to the distributions which such a calculation reaches.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Error</modules>
    <argument>class(coordinate), intent(in   ) :: coordinates</argument>
    <code>
     !$GLC attributes unused :: coordinates
     massDistributionDensitySlopeLogarithmicGradient=0.0d0
     call Error_Report(&apos;the logarithmic gradient of the density slope is not implemented for this mass distribution&apos;//{introspection:location})
    </code>
   </method>
   <method name="densitySlopeLogarithmicCentral" >
    <description>
    Return the logarithmic slope of the density profile, :math:`\mathrm{d}\ln\rho/\mathrm{d}\ln r`, in the limit :math:`r
    \rightarrow 0`. The sign convention matches that of the ``densityGradientRadial`` method---an :term:`NFW` profile returns
    :math:`-1`, a profile with a constant density core returns :math:`0`.

    The default implementation returns ``-huge(0.0d0)``, indicating that the central slope is *unknown* for this
    distribution. Since the slope is used to decide whether a quantity can be evaluated at zero radius---the density is finite
    there only if the slope is non-negative, and the surface density only if it exceeds :math:`-1`---an unknown slope behaves
    as an infinitely steep one, and so is rejected by any such test. Consumers must therefore only *compare* the returned
    value, never perform arithmetic on it.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
     !$GLC attributes unused :: self
     massDistributionDensitySlopeLogarithmicCentral=-huge(0.0d0)
    </code>
   </method>
   <method name="potential" >
    <description>
    Return the gravitational potential of the distribution at the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>class(coordinate                       ), intent(in   )           :: coordinates  </argument>
    <argument>type (enumerationStructureErrorCodeType), intent(  out), optional :: status       </argument>
   </method>
   <method name="potentialIsAnalytic" >
     <description>
     Return true if the gravitational potential for this distribution has an analytic form.
     </description>
     <type>logical</type>
     <pass>yes</pass>
     <code>
       massDistributionPotentialIsAnalytic=.false.
     </code>
   </method>
   <method name="potentialDifference" >
    <description>
    Return the difference in that gravitational potential of the distribution between the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Galactic_Structure_Options</modules>
    <argument>class(coordinate                       ), intent(in   )           :: coordinates1, coordinates2</argument>
    <argument>type (enumerationStructureErrorCodeType), intent(  out), optional :: status                    </argument>
    <code>
      double precision :: potential1, potential2

      massDistributionPotentialDifference=0.0d0
      if (self%potentialIsAnalytic()) then
         potential1=self%potential(coordinates1,status)
         if (present(status)) then
            if (status /= structureErrorCodeSuccess) return
         end if
         potential2=self%potential(coordinates2,status)
         if (present(status)) then
            if (status /= structureErrorCodeSuccess) return
         end if
         massDistributionPotentialDifference=potential1-potential2
      else
         massDistributionPotentialDifference=self%potentialDifferenceNumerical(coordinates1,coordinates2,status)
      end if
    </code>
   </method>
   <method name="potentialDifferenceNumerical" >
    <description>
    Return the difference in that gravitational potential of the distribution between the given coordinates using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Galactic_Structure_Options</modules>
    <argument>class(coordinate                       ), intent(in   )           :: coordinates1, coordinates2</argument>
    <argument>type (enumerationStructureErrorCodeType), intent(  out), optional :: status                    </argument>
    <code>
      massDistributionPotentialDifferenceNumerical=massDistributionPotentialDifferenceNumerical_(self,coordinates1,coordinates2,status)
    </code>
   </method>
   <method name="massEnclosedBySphere" >
    <description>
    Return the mass enclosed in the distribution by a sphere of given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ) :: radius</argument>
   </method>
   <method name="massEnclosedByCylinder" >
    <description>
    Return the mass enclosed in the distribution by a cylinder of given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ) :: radius</argument>
   </method>
   <method name="radiusEnclosingMass" >
    <description>
    Return the radius enclosing a specified mass.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ), optional :: mass, massFractional</argument>
    <code>
      massDistributionRadiusEnclosingMass=self%radiusEnclosingMassNumerical(mass,massFractional)
    </code>
   </method>
   <method name="radiusEnclosingMassNumerical" >
    <description>
    Return the radius enclosing a specified mass using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <argument>double precision, intent(in   ), optional :: mass, massFractional</argument>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d0, toleranceRelative=1.0d-6
      double precision                        :: massTarget

      if      (present(mass          )) then
       massTarget=     mass
      else if (present(massFractional)) then
       massTarget=self%massTotal()*massFractional
      else
       massTarget=0.0d0
       call Error_Report('either "mass" or "massFractional" must be provided'//{introspection:location})
      end if
      if (massTarget &lt;= 0.0d0 .or. self%massEnclosedBySphere(0.0d0) &gt;= massTarget) then
       massDistributionRadiusEnclosingMassNumerical=0.0d0
       return
      end if
      call self%solverSet  (massTarget=massTarget)
      if (.not.associated(massSolvers(massSolversCount)%finderMassEnclosed)) then
         allocate(massSolvers(massSolversCount)%finderMassEnclosed,source=rootFinder(                         &amp;
               &amp;                             rootFunction                 =massEnclosedRoot             , &amp;
               &amp;                             toleranceAbsolute            =toleranceAbsolute            , &amp;
               &amp;                             toleranceRelative            =toleranceRelative            , &amp;
               &amp;                             solverType                   =GSL_Root_fSolver_Brent       , &amp;
               &amp;                             rangeExpandUpward            =2.0d0                        , &amp;
               &amp;                             rangeExpandDownward          =0.5d0                        , &amp;
               &amp;                             rangeExpandType              =rangeExpandMultiplicative    , &amp;
               &amp;                             rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &amp;
               &amp;                             rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive  &amp;
               &amp;                            ))
      end if
      finder => massSolvers(massSolversCount)%finderMassEnclosed
      massDistributionRadiusEnclosingMassNumerical=finder%find(rootGuess=1.0d0)
      call self%solverUnset(                     )
    </code>
   </method>
   <method name="radiusCylindricalEnclosingMass" >
    <description>
    Return the cylindrical radius enclosing a specified mass.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ), optional :: mass, massFractional</argument>
    <code>
      massDistributionRadiusCylindricalEnclosingMass=self%radiusCylindricalEnclosingMassNumerical(mass,massFractional)
    </code>
   </method>
   <method name="radiusCylindricalEnclosingMassNumerical" >
    <description>
    Return the cylindrical radius enclosing a specified mass using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <argument>double precision, intent(in   ), optional :: mass, massFractional</argument>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d0, toleranceRelative=1.0d-6
      double precision                        :: massTarget

      if      (present(mass          )) then
       massTarget=     mass
      else if (present(massFractional)) then
       massTarget=self%massTotal()*massFractional
      else
       massTarget=0.0d0
       call Error_Report('either "mass" or "massFractional" must be provided'//{introspection:location})
      end if
      if (massTarget &lt;= 0.0d0 .or. self%massEnclosedByCylinder(0.0d0) &gt;= massTarget) then
       massDistributionRadiusCylindricalEnclosingMassNumerical=0.0d0
       return
      end if
      call self%solverSet  (massTarget=massTarget)
      if (.not.associated(massSolvers(massSolversCount)%finderMassEnclosedCylindrical)) then
         allocate(massSolvers(massSolversCount)%finderMassEnclosedCylindrical,source=rootFinder(              &amp;
               &amp;                             rootFunction                 =massEnclosedCylindricalRoot  , &amp;
               &amp;                             toleranceAbsolute            =toleranceAbsolute            , &amp;
               &amp;                             toleranceRelative            =toleranceRelative            , &amp;
               &amp;                             solverType                   =GSL_Root_fSolver_Brent       , &amp;
               &amp;                             rangeExpandUpward            =2.0d0                        , &amp;
               &amp;                             rangeExpandDownward          =0.5d0                        , &amp;
               &amp;                             rangeExpandType              =rangeExpandMultiplicative    , &amp;
               &amp;                             rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &amp;
               &amp;                             rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive  &amp;
               &amp;                            ))
      end if
      finder => massSolvers(massSolversCount)%finderMassEnclosedCylindrical
      massDistributionRadiusCylindricalEnclosingMassNumerical=finder%find(rootGuess=1.0d0)
      call self%solverUnset(                     )
    </code>
   </method>
   <method name="radiusEnclosingDensity" >
    <description>
    Return the radius enclosing a specified density.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   )           :: density    </argument>
    <argument>double precision, intent(in   ), optional :: radiusGuess</argument>
    <code>
      massDistributionRadiusEnclosingDensity=self%radiusEnclosingDensityNumerical(density,radiusGuess)
    </code>
   </method>
   <method name="radiusEnclosingDensityNumerical" >
    <description>
    Return the radius enclosing a specified density using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <argument>double precision, intent(in   )           :: density    </argument>
    <argument>double precision, intent(in   ), optional :: radiusGuess</argument>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d0, toleranceRelative=1.0d-3
      double precision                        :: radiusGuess_

      radiusGuess_                          =self%radiusEnclosingDensityPrevious__
      if (present(radiusGuess)) radiusGuess_=     radiusGuess
      call self%solverSet  (densityTarget=density)
      if (.not.associated(massSolvers(massSolversCount)%finderDensityEnclosed)) then
         allocate(massSolvers(massSolversCount)%finderDensityEnclosed,source=rootFinder(                    &amp;
              &amp;                            rootFunction                 =densityEnclosedRoot          , &amp;
              &amp;                            toleranceAbsolute            =toleranceAbsolute            , &amp;
              &amp;                            toleranceRelative            =toleranceRelative            , &amp;
              &amp;                            solverType                   =GSL_Root_fSolver_Brent       , &amp;
              &amp;                            rangeExpandUpward            =2.0d0                        , &amp;
              &amp;                            rangeExpandDownward          =0.5d0                        , &amp;
              &amp;                            rangeExpandType              =rangeExpandMultiplicative    , &amp;
              &amp;                            rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &amp;
              &amp;                            rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative  &amp;
              &amp;                           ))
      end if
      finder => massSolvers(massSolversCount)%finderDensityEnclosed
      massDistributionRadiusEnclosingDensityNumerical =     finder%find(rootGuess=radiusGuess_)
      call self%solverUnset(                     )
      self%radiusEnclosingDensityPrevious__           =     massDistributionRadiusEnclosingDensityNumerical
    </code>
   </method>
   <method name="radiusEnclosingSurfaceDensity" >
    <description>
    Return the radius enclosing a specified surface density.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   )           :: densitySurface</argument>
    <argument>double precision, intent(in   ), optional :: radiusGuess   </argument>
    <code>
      massDistributionRadiusEnclosingSurfaceDensity=self%radiusEnclosingSurfaceDensityNumerical(densitySurface,radiusGuess)
    </code>
   </method>
   <method name="radiusEnclosingSurfaceDensityNumerical" >
    <description>
    Return the radius enclosing a specified surface density using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <argument>double precision, intent(in   )           :: densitySurface</argument>
    <argument>double precision, intent(in   ), optional :: radiusGuess   </argument>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d0, toleranceRelative=1.0d-3
      double precision                        :: radiusGuess_

      radiusGuess_                          =self%radiusEnclosingDensitySurfacePrevious__
      if (present(radiusGuess)) radiusGuess_=     radiusGuess
      call self%solverSet  (densitySurfaceTarget=densitySurface)
      if (.not.associated(massSolvers(massSolversCount)%finderDensitySurfaceEnclosed)) then
         allocate(massSolvers(massSolversCount)%finderDensitySurfaceEnclosed,source=rootFinder(              &amp;
              &amp;                             rootFunction                 =densitySurfaceEnclosedRoot   , &amp;
              &amp;                             toleranceAbsolute            =toleranceAbsolute            , &amp;
              &amp;                             toleranceRelative            =toleranceRelative            , &amp;
              &amp;                             solverType                   =GSL_Root_fSolver_Brent       , &amp;
              &amp;                             rangeExpandUpward            =2.0d0                        , &amp;
              &amp;                             rangeExpandDownward          =0.5d0                        , &amp;
              &amp;                             rangeExpandType              =rangeExpandMultiplicative    , &amp;
              &amp;                             rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &amp;
              &amp;                             rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative  &amp;
              &amp;                            ))
      end if
      finder => massSolvers(massSolversCount)%finderDensitySurfaceEnclosed
      massDistributionRadiusEnclosingSurfaceDensityNumerical=finder%find(rootGuess=radiusGuess_)
      call self%solverUnset(                                   )
      self%radiusEnclosingDensitySurfacePrevious__          =massDistributionRadiusEnclosingSurfaceDensityNumerical
    </code>
   </method>
   <method name="radiusFromSpecificAngularMomentum" >
    <description>
    Return the radius corresponding to a given specific angular momentum.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ) :: angularMomentumSpecific</argument>
    <code>
      massDistributionRadiusFromSpecificAngularMomentum=self%radiusFromSpecificAngularMomentumNumerical(angularMomentumSpecific)
    </code>
   </method>
   <method name="radiusFromSpecificAngularMomentumNumerical" >
    <description>
    Return the radius corresponding to a given specific angular momentum using a numerical calculation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <argument>double precision, intent(in   ) :: angularMomentumSpecific</argument>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d0, toleranceRelative=1.0d-6

      if (angularMomentumSpecific &lt;= 0.0d0) then
         massDistributionRadiusFromSpecificAngularMomentumNumerical=+0.0d0
      else         
         call self%solverSet  (angularMomentumSpecificTarget=angularMomentumSpecific)
         if (.not.associated(massSolvers(massSolversCount)%finderAngularMomentumSpecific)) then
            allocate(massSolvers(massSolversCount)%finderAngularMomentumSpecific,source=rootFinder(             &amp;
                 &amp;                             rootFunction                 =specificAngularMomentumRoot  , &amp;
                 &amp;                             toleranceAbsolute            =toleranceAbsolute            , &amp;
                 &amp;                             toleranceRelative            =toleranceRelative            , &amp;
                 &amp;                             solverType                   =GSL_Root_fSolver_Brent       , &amp;
                 &amp;                             rangeExpandUpward            =2.0d0                        , &amp;
                 &amp;                             rangeExpandDownward          =0.5d0                        , &amp;
                 &amp;                             rangeExpandType              =rangeExpandMultiplicative    , &amp;
                 &amp;                             rangeExpandDownwardSignExpect=rangeExpandSignExpectNegative, &amp;
                 &amp;                             rangeExpandUpwardSignExpect  =rangeExpandSignExpectPositive  &amp;
                 &amp;                            ))
         end if
         finder => massSolvers(massSolversCount)%finderAngularMomentumSpecific
         massDistributionRadiusFromSpecificAngularMomentumNumerical =     finder%find(rootGuess=1.0d0)
         call self%solverUnSet(                                                     )
      end if
    </code>
   </method>
   <method name="rotationCurve" >
    <description>
    Return the rotation curve at the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: radius</argument>
   </method>
   <method name="rotationCurveGradient" >
    <description>
    Return the rotation curve gradient, :math:`\mathrm{d}V^2/\mathrm{d}r`, at the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: radius</argument>
   </method>
   <method name="velocityRotationCurveMaximum" >
    <description>
    Return the maximum velocity in the rotation curve.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <code>
      massDistributionVelocityRotationCurveMaximum=self%rotationCurve(self%radiusRotationCurveMaximum())
    </code>
   </method>
   <method name="radiusRotationCurveMaximum" >
    <description>
    Return the radius of the maximum velocity in the rotation curve.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder</modules>
    <code>
      massDistributionRadiusRotationCurveMaximum=self%radiusRotationCurveMaximumNumerical()
    </code>
   </method>
   <method name="radiusRotationCurveMaximumNumerical" >
    <description>
    Return the radius of the maximum velocity in the rotation curve.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <modules>Root_Finder Error</modules>
    <code>
      type            (rootFinder), pointer   :: finder
      double precision            , parameter :: toleranceAbsolute=0.0d+0, toleranceRelative=1.0d-06, &amp;
         &amp;                                   radiusTiny       =1.0d-9, radiusHuge       =1.0d+30
      integer                                 :: status
      
      call self%solverSet  ()
      if (.not.associated(massSolvers(massSolversCount)%finderRotationCurveMaximum)) then
         allocate(massSolvers(massSolversCount)%finderRotationCurveMaximum,source=rootFinder(                 &amp;
              &amp;                             rootFunction                 =rotationCurveMaximumRoot      , &amp;
              &amp;                             toleranceAbsolute            =toleranceAbsolute             , &amp;
              &amp;                             toleranceRelative            =toleranceRelative             , &amp;
              &amp;                             solverType                   =GSL_Root_fSolver_Brent        , &amp;
              &amp;                             rangeExpandUpward            =2.0d0                         , &amp;
              &amp;                             rangeExpandDownward          =0.5d0                         , &amp;
              &amp;                             rangeExpandType              =rangeExpandMultiplicative     , &amp;
              &amp;                             rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive , &amp;
              &amp;                             rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative , &amp;
              &amp;                             rangeDownwardLimit           =radiusTiny                    , &amp;
              &amp;                             rangeUpwardLimit             =radiusHuge                      &amp;
              &amp;                            ))
      end if
      finder => massSolvers(massSolversCount)%finderRotationCurveMaximum
      massDistributionRadiusRotationCurveMaximumNumerical =     finder%find(rootGuess=1.0d0,status=status)
      call self%solverUnset()
      if (status /= errorStatusSuccess .and. .not.self%tolerateVelocityMaximumFailure) &amp;
            &amp; call Error_Report('failed to find radius of maximum circular velocity'//{introspection:location})
    </code>
   </method>
   <method name="surfaceDensity" >
     <description>
     Return the surface density at the given coordinates.
     </description>
     <type>double precision</type>
     <pass>yes</pass>
     <argument>class(coordinate), intent(in   ) :: coordinates  </argument>
   </method>
   <method name="surfaceDensityRadialMoment" >
     <description>
     Return the surface density at the given coordinates.
     </description>
     <type>double precision</type>
     <pass>yes</pass>
     <argument>double precision, intent(in   )           :: moment                      </argument>
     <argument>double precision, intent(in   ), optional :: radiusMinimum, radiusMaximum</argument>
     <argument>logical         , intent(  out), optional :: isInfinite                  </argument>
   </method>
   <method name="densityRadialMoment" >
    <description>
    Return the radial moment of the distribution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   )           :: moment                      </argument>
    <argument>double precision, intent(in   ), optional :: radiusMinimum, radiusMaximum</argument>
    <argument>logical         , intent(  out), optional :: isInfinite                  </argument>
   </method>
   <method name="densitySquareIntegral" >
    <description>
    Return the integral over the square of the density of the distribution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ), optional :: radiusMinimum, radiusMaximum</argument>
    <argument>logical         , intent(  out), optional :: isInfinite                  </argument>
   </method>
   <method name="chandrasekharIntegral" >
    <description>
    Return the Chandrasekhar integral of the distribution, including the Coulomb logarithm, ``logarithmCoulomb``. The
    ``velocity`` is a Cartesian velocity vector (a ``coordinateCartesian`` object); this is the only representation the
    implementations support and typing it explicitly avoids the silent, incorrect point-transformation of a velocity
    expressed in a non-Cartesian basis (see issue #75). For collisional (gaseous) distributions the drag is computed
    using ``dynamicalFrictionGaseous_`` in place of the collisionless :cite:t:`chandrasekhar_dynamical_1943` formula. For a
    composite distribution, if ``componentsEmbedded`` is true, the velocity distribution of each component is computed in the
    potential of ``massDistributionEmbedding``. Otherwise (the default) each component is treated as self-gravitating, an
    approximation which often avoids a numerical solution of the Jeans equation for each component.
    </description>
    <type>type(coordinateCartesian)</type>
    <pass>yes</pass>
    <argument>class           (massDistributionClass        ), intent(inout)           :: massDistributionEmbedding, massDistributionPerturber</argument>
    <argument>double precision                               , intent(in   )           :: massPerturber                                       </argument>
    <argument>class           (coordinate                   ), intent(in   )           :: coordinates                                         </argument>
    <argument>type            (coordinateCartesian          ), intent(in   )           :: velocity                                            </argument>
    <argument>double precision                               , intent(in   )           :: logarithmCoulomb                                    </argument>
    <argument>class           (dynamicalFrictionGaseousClass), intent(inout)           :: dynamicalFrictionGaseous_                           </argument>
    <argument>logical                                        , intent(in   ), optional :: componentsEmbedded                                  </argument>
   </method>
   <method name="radiusFreefall" >
    <description>
    Return the radius at which the freefall time to the center equals the given ``time``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: time</argument>
   </method>
   <method name="radiusFreefallIncreaseRate" >
    <description>
    Return the rate of increase of the freefall radius corresponding to the given ``time``.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: time</argument>
   </method>
   <method name="fourierTransform" >
    <description>
    Return the spherically-symmetrized Fourier transform of the density profile at the given wavenumber.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: radiusOuter  , wavenumber</argument>
   </method>
   <method name="energy" >
    <description>
    Return the total energy of the distribution within the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision                       , intent(in   )         :: radiusOuter              </argument>
    <argument>class           (massDistributionClass), intent(inout), target :: massDistributionEmbedding</argument>
   </method>
   <method name="positionSample" >
    <description>
    Return a position sampled from the distribution.
    </description>
    <type>type(coordinateCartesian)</type>
    <pass>yes</pass>
    <argument>class(randomNumberGeneratorClass  ), intent(inout) :: randomNumberGenerator_</argument>
   </method>
   <method name="solverSet" >
    <description>
    Set a sub-module scope pointers on a stack to allow recursive calls to functions.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>double precision, intent(in   ), dimension(3), optional :: position1 , position2    , vectorUnit                                                     </argument>
    <argument>double precision, intent(in   )              , optional :: massTarget, densityTarget, angularMomentumSpecificTarget, densitySurfaceTarget, separation</argument>
    <code>
      integer                                        :: i
      type   (massSolver), allocatable, dimension(:) :: solvers_
      if (allocated(massSolvers)) then
         if (massSolversCount == size(massSolvers)) then
            call move_alloc(massSolvers,solvers_)
            allocate(massSolvers(size(solvers_)+massSolversIncrement))
            massSolvers(1:size(solvers_))=solvers_
            do i=1,size(solvers_)
               nullify(solvers_(i)%self)
            end do
            deallocate(solvers_)
         end if
      else
         allocate(massSolvers(massSolversIncrement))
      end if
      massSolversCount=massSolversCount+1
                                                  massSolvers(massSolversCount)%self                          => self
      if (present(separation                   )) massSolvers(massSolversCount)%separation                    =  separation
      if (present(position1                    )) massSolvers(massSolversCount)%position1                     =  position1
      if (present(position2                    )) massSolvers(massSolversCount)%position2                     =  position2
      if (present(vectorUnit                   )) massSolvers(massSolversCount)%vectorUnit                    =  vectorUnit
      if (present(massTarget                   )) massSolvers(massSolversCount)%massTarget                    =  massTarget
      if (present(densityTarget                )) massSolvers(massSolversCount)%densityTarget                 =  densityTarget
      if (present(angularMomentumSpecificTarget)) massSolvers(massSolversCount)%angularMomentumSpecificTarget =  angularMomentumSpecificTarget
      if (present(densitySurfaceTarget         )) massSolvers(massSolversCount)%densitySurfaceTarget          =  densitySurfaceTarget
    </code>
   </method>
   <method name="solverUnset" >
    <description>
    Unset a sub-module scope pointers on the stack.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      massSolvers(massSolversCount)%self => null()
      massSolversCount=massSolversCount-1
    </code>
   </method>
   <data>class           (kinematicsDistributionClass ), pointer :: kinematicsDistribution_                 => null()              </data>
   <data>logical                                                 :: dimensionless                           =  .false.             </data>
   <data>logical                                                 :: tolerateVelocityMaximumFailure          =  .false.             </data>
   <data>type            (enumerationComponentTypeType)          :: componentType                           =  componentTypeUnknown</data>
   <data>type            (enumerationMassTypeType     )          :: massType                                =  massTypeUnknown     </data>
   <data>double precision                                        :: radiusEnclosingDensityPrevious__        =  1.0d0               </data>
   <data>double precision                                        :: radiusEnclosingDensitySurfacePrevious__ =  1.0d0               </data>
   </functionClass>
  !!]

  !![
  <functionClass docformat="rst">
   <name>kinematicsDistribution</name>
   <descriptiveName>Kinematics Distributions</descriptiveName>
   <description>
   Class providing kinematics distributions for mass distribution components---the temperature, velocity dispersion, and mean radial velocity of particles (or fluid elements) as a function of position. For collisional (gaseous) components the temperature profile enters the cooling and feedback calculations; for collisionless (stellar and dark matter) components the velocity dispersion is computed by solving the spherical Jeans equation given the mass distribution and its potential.
   </description>
   <method name="isCollisional" >
    <description>
    Return true if the kinematics is collisional.
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
   <method name="temperature" >
    <description>
    Return the temperature of the distribution at the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate), intent(in   ) :: coordinates</argument>
    <code>
      !$GLC attributes unused :: self, coordinates
      kinematicsDistributionTemperature=0.0d0
    </code>
   </method>
   <method name="temperatureGradientLogarithmic" >
    <description>
    Return the logarithmic gradient of the temperature of the distribution at the given coordinates.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate), intent(in   ) :: coordinates</argument>
    <code>
      !$GLC attributes unused :: self, coordinates
      kinematicsDistributionTemperatureGradientLogarithmic=0.0d0
    </code>
   </method>
   <method name="soundSpeed" >
    <description>
    Return the sound speed of the distribution at the given coordinates. By default this is the sound speed of an ideal gas at
    the temperature of the distribution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <modules>Ideal_Gases_Thermodynamics</modules>
    <argument>class(coordinate), intent(in   ) :: coordinates</argument>
    <code>
      kinematicsDistributionSoundSpeed=Ideal_Gas_Sound_Speed(self%temperature(coordinates))
    </code>
   </method>
   <method name="velocityRadial" >
    <description>
    Return the mean radial velocity at the given coordinate.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate           ), intent(in   ) :: coordinates              </argument>
    <argument>class(massDistributionClass), intent(inout) :: massDistributionEmbedding</argument>
    <code>
      !$GLC attributes unused :: self, coordinates, massDistributionEmbedding
      kinematicsDistributionVelocityRadial=0.0d0
    </code>
   </method>
   <method name="velocityDispersion1D" >
    <description>
    Return the 1D velocity dispersion at the given coordinate.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate           ), intent(in   )         :: coordinates                                 </argument>
    <argument>class(massDistributionClass), intent(inout), target :: massDistribution_, massDistributionEmbedding</argument>
    <code>
      kinematicsDistributionVelocityDispersion1D=self%velocityDispersion1DNumerical(coordinates,massDistribution_,massDistributionEmbedding)
    </code>
   </method>
   <method name="velocityDispersion1DNumerical" >
    <description>
    Return the 1D velocity dispersion at the given coordinate by numerically solving the Jeans equation.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate           ), intent(in   )         :: coordinates                                 </argument>
    <argument>class(massDistributionClass), intent(inout), target :: massDistribution_, massDistributionEmbedding</argument>
    <code>
      call jeansEquationSolver(self,coordinates%rSpherical(),massDistribution_,massDistributionEmbedding)
      kinematicsDistributionVelocityDispersion1DNumerical=self%velocityDispersion1D__%interpolate(log(coordinates%rSpherical()))
    </code>
   </method>
   <method name="velocityDispersion1DGradientLogarithmic" >
    <description>
    Return the logarithmic gradient, :math:`\mathrm{d}\log \sigma_\mathrm{r}/\mathrm{d}\log r`, of the 1D velocity dispersion at the given coordinate. The default implementation assumes that the velocity dispersion is the solution of the spherical Jeans equation with anisotropy parameter :math:`\beta=0` (see ``jeansEquationGradientLogarithmic()``). Classes whose velocity dispersion is not the solution of that equation must override this method.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>class(coordinate           ), intent(in   )         :: coordinates                                 </argument>
    <argument>class(massDistributionClass), intent(inout), target :: massDistribution_, massDistributionEmbedding</argument>
    <code>
      kinematicsDistributionVelocityDispersion1DGradientLogarithmic=self%jeansEquationGradientLogarithmic(coordinates,massDistribution_,massDistributionEmbedding,self%velocityDispersion1D(coordinates,massDistribution_,massDistributionEmbedding))
    </code>
   </method>
   <method name="jeansEquationGradientLogarithmic" >
    <description>
    Return the logarithmic gradient, :math:`\mathrm{d}\log \sigma_\mathrm{r}/\mathrm{d}\log r`, of a 1D velocity dispersion, :math:`\sigma_\mathrm{r}=`\ ``velocityDispersion``, which is the solution of the spherical Jeans equation with anisotropy parameter :math:`\beta=0`, :math:`\mathrm{d}(\rho \sigma_\mathrm{r}^2)/\mathrm{d}r = -\rho \mathrm{G} M(r)/r^2`, at the given coordinate:

    .. math::

       \frac{\mathrm{d}\log \sigma_\mathrm{r}}{\mathrm{d}\log r} = -\frac{1}{2} \frac{\mathrm{d}\log \rho}{\mathrm{d}\log r} - \frac{1}{2} \frac{\mathrm{G} M(r)}{r \sigma_\mathrm{r}^2},

    where :math:`\rho` is the density of ``massDistribution_``, and :math:`M(r)` is the mass enclosed by ``massDistributionEmbedding``. The velocity dispersion is passed in, rather than computed here, so that classes which override ``velocityDispersion1DGradientLogarithmic()`` can apply this result in regions where their velocity dispersion is the Jeans solution.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <modules>Numerical_Constants_Astronomical</modules>
    <argument>class           (coordinate           ), intent(in   ) :: coordinates                                 </argument>
    <argument>class           (massDistributionClass), intent(inout) :: massDistribution_, massDistributionEmbedding</argument>
    <argument>double precision                       , intent(in   ) :: velocityDispersion                          </argument>
    <code>
      double precision :: radius, gravitationalConstant_
      !$GLC attributes unused :: self
      radius=coordinates%rSpherical()
      if (radius > 0.0d0 .and. velocityDispersion > 0.0d0) then
         ! Use G=1 for dimensionless mass distributions.
         if (massDistributionEmbedding%isDimensionless()) then
            gravitationalConstant_=1.0d0
         else
            gravitationalConstant_=gravitationalConstant_internal
         end if
         kinematicsDistributionJeansEquationGradientLogarithmic=-0.5d0                                                                           &amp;
              &amp;                                             *massDistribution_        %densityGradientRadial(coordinates,logarithmic=.true.) &amp;
              &amp;                                             -0.5d0                                                                           &amp;
              &amp;                                             *gravitationalConstant_                                                          &amp;
              &amp;                                             *massDistributionEmbedding%massEnclosedBySphere (radius                        ) &amp;
              &amp;                                             /                                                radius                          &amp;
              &amp;                                             /velocityDispersion**2
      else
         kinematicsDistributionJeansEquationGradientLogarithmic=+0.0d0
      end if
    </code>
   </method>
   <method name="jeansEquationRadius" >
    <description>
    Return the radius variable used in solving the Jeans equation that corresponds to a given physical radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision                       , intent(in   ) :: radius                   </argument>
    <argument>class           (massDistributionClass), intent(inout) :: massDistributionEmbedding</argument>
    <code>
      !$GLC attributes unused :: massDistributionEmbedding
      kinematicsDistributionJeansEquationRadius=radius
    </code>
   </method>
   <method name="jeansEquationIntegrand" >
    <description>
    Evaluate the integrand of the Jeans equation at the given ``radius``, returning :math:`\mathrm{G}M(r)\rho(r)/r^2` needed for numerical integration of the spherical Jeans equation to obtain the line-of-sight velocity dispersion.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <modules>Numerical_Constants_Astronomical Coordinates</modules>
    <argument>double precision                       , intent(in   ) :: radius                                      </argument>
    <argument>class           (massDistributionClass), intent(inout) :: massDistribution_, massDistributionEmbedding</argument>
    <code>
      type(coordinateSpherical) :: coordinates
      if (radius > 0.0d0) then
        coordinates                                 = [radius,0.0d0,0.0d0]
        kinematicsDistributionJeansEquationIntegrand=+massDistributionEmbedding%massEnclosedBySphere(radius     )    &amp;
             &amp;                                   *massDistribution_        %density             (coordinates)    &amp;
             &amp;                                   /                                               radius      **2
        ! Convert to dimensionful units.
        if (.not.massDistributionEmbedding%isDimensionless())                                                        &amp;
             &amp; kinematicsDistributionJeansEquationIntegrand=+gravitationalConstant_internal                      &amp;
             &amp;                                              *kinematicsDistributionJeansEquationIntegrand
      else
        kinematicsDistributionJeansEquationIntegrand=+0.0d0
      end if
    </code>
   </method>
   <method name="solverSet" >
    <description>
    Set a sub-module scope pointers on a stack to allow recursive calls to functions.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <selfTarget>yes</selfTarget>
    <argument>class           (massDistributionClass), intent(in   ), target :: massDistribution_, massDistributionEmbedding</argument>
    <code>
      integer                                              :: i
      type   (kinematicsSolver), allocatable, dimension(:) :: solvers_
      if (allocated(solvers)) then
         if (solversCount == size(solvers)) then
            call move_alloc(solvers,solvers_)
            allocate(solvers(size(solvers_)+solversIncrement))
            solvers(1:size(solvers_))=solvers_
            do i=1,size(solvers_)
               nullify(solvers_(i)%self                     )
               nullify(solvers_(i)%massDistribution_        )
               nullify(solvers_(i)%massDistributionEmbedding)
            end do
            deallocate(solvers_)
         end if
      else
         allocate(solvers(solversIncrement))
      end if
      solversCount=solversCount+1
      solvers(solversCount)%self                      => self
      solvers(solversCount)%massDistribution_         => massDistribution_
      solvers(solversCount)%massDistributionEmbedding => massDistributionEmbedding
    </code>
   </method>
   <method name="solverUnset" >
    <description>
    Unset a sub-module scope pointers on the stack.
    </description>
    <type>void</type>
    <pass>yes</pass>
    <code>
      !$GLC attributes unused :: self
      solvers(solversCount)%self                      => null()
      solvers(solversCount)%massDistribution_         => null()
      solvers(solversCount)%massDistributionEmbedding => null()
      solversCount=solversCount-1
    </code>
   </method>
   <method name="reset" >
    <description>Reset memoized (cached) velocity-dispersion state, so that a kinematics distribution attached to a re-initialized (e.g. pooled) mass distribution never returns stale results.</description>
    <type>void</type>
    <pass>yes</pass>
    <code>
      if (allocated(self%velocityDispersion1D__            )) deallocate(self%velocityDispersion1D__            )
      if (allocated(self%velocityDispersionRadialRadius__  )) deallocate(self%velocityDispersionRadialRadius__  )
      if (allocated(self%velocityDispersionRadialVelocity__)) deallocate(self%velocityDispersionRadialVelocity__)
      self%velocityDispersionRadialRadiusMinimum__=+huge(0.0d0)
      self%velocityDispersionRadialRadiusMaximum__=-huge(0.0d0)
      self%velocityDispersionRadialRadiusOuter__  =+huge(0.0d0)
      self%velocityDispersionDistributionKey__    =0_c_intptr_t
      self%velocityDispersionEmbeddingKey__       =0_c_intptr_t
    </code>
   </method>
   <data>type            (interpolator), allocatable               :: velocityDispersion1D__                                                                                       </data>
   <data>double precision              , allocatable, dimension(:) :: velocityDispersionRadialVelocity__                     , velocityDispersionRadialRadius__                    </data>
   <data>double precision                                          :: velocityDispersionRadialRadiusMinimum__   =+huge(0.0d0), velocityDispersionRadialRadiusMaximum__=-huge(0.0d0)</data>
   <data>double precision                                          :: velocityDispersionRadialRadiusOuter__     =+huge(0.0d0)                                                      </data>
   <data>integer         (c_intptr_t  )                            :: velocityDispersionDistributionKey__       =0_c_intptr_t , velocityDispersionEmbeddingKey__      =0_c_intptr_t</data>
   <data>double precision                                          :: toleranceRelativeVelocityDispersion       =1.0d-6                                                            </data>
   <data>double precision                                          :: toleranceRelativeVelocityDispersionMaximum=1.0d-3                                                            </data>
   <data>logical                                                   :: tolerateVelocityDispersionFailure         =.false.                                                           </data>
  </functionClass>
  !!]

  !![
  <functionClass docformat="rst">
   <name>massDistributionHeating</name>
   <descriptiveName>Heating of Mass Distributions</descriptiveName>
   <description>
   Class providing heating models for mass distributions---the specific energy deposited into the dark matter or stellar distribution as a function of radius, arising from processes such as tidal heating, dynamical friction, or baryonic feedback. The specific energy and its radial gradient are used to modify the density profile of the mass distribution, capturing the effect of non-gravitational energy injection on the structure of halos and galaxies.
   </description>
   <method name="specificEnergy" >
    <description>
    Return the specific energy at the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision                       , intent(in   ) :: radius           </argument>
    <argument>class           (massDistributionClass), intent(inout) :: massDistribution_</argument>
   </method>
   <method name="specificEnergyGradient" >
    <description>
    Return the radial gradient of the specific energy at the given radius.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision                       , intent(in   ) :: radius           </argument>
    <argument>class           (massDistributionClass), intent(inout) :: massDistribution_</argument>
   </method>
   <method name="specificEnergyIsEverywhereZero" >
    <description>
    Return true if the specific energy is zero everywhere (i.e. no heating).
    </description>
    <type>logical</type>
    <pass>yes</pass>
   </method>
  </functionClass>
  !!]

  ! Enumeration of mass distribution symmetries.
  !![
  <enumeration docformat="rst">
   <name>massDistributionSymmetry</name>
   <description>
   Specifies the symmetry of ``massDistribution`` objects.
   </description>
   <visibility>public</visibility>
   <entry label="none"        />
   <entry label="cylindrical" />
   <entry label="spherical"   />
  </enumeration>
  !!]

  ! Enumeration of non-analytic solver options.
  !![
  <enumeration docformat="rst">
   <name>nonAnalyticSolvers</name>
   <description>
   Used to specify the type of solution to use when no analytic solution is available.
   </description>
   <encodeFunction>yes</encodeFunction>
   <validator>yes</validator>
   <visibility>public</visibility>
   <entry label="fallThrough"/>
   <entry label="numerical"  />
  </enumeration>
  !!]

  ! Module-scope pointers used in integrand functions and root finding.
  type :: kinematicsSolver
     class(kinematicsDistributionClass), pointer :: self              => null()
     class(massDistributionClass      ), pointer :: massDistribution_ => null(), massDistributionEmbedding => null()
  end type kinematicsSolver
  type   (kinematicsSolver), allocatable, dimension(:) :: solvers
  integer                  , parameter                 :: solversIncrement=10
  integer                                              :: solversCount    = 0
  !$omp threadprivate(solvers,solversCount)
  
  ! Module-scope pointers used in integrand functions and root finding. The root finders are built on first use at each depth of
  ! the stack and then retained (they are not released by "solverUnset"), so that the numerical radius solvers do not construct
  ! and destroy a root finder (and its GSL solver) on every call. A finder is only ever used at its own depth, so this is safe
  ! under recursion. They are held by pointer so that they remain at fixed addresses when the stack is grown. They are created
  ! using "allocate(...,source=rootFinder(...))" (see the workaround below). The bitwise copy made by "source=" bypasses
  ! reference counting, which is safe here as a newly-constructed root finder holds no managed resources (its GSL objects are
  ! created on first use).
  !![
  <workaround type="gfortran" PR="128833" issue="2236" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=128833" docformat="rst">
  <description>
  Intrinsic assignment of a constructor result to a scalar pointer of this type writes through a null pointer (the
  compiler-generated temporary copy of the old value is itself a pointer that is never allocated), so
  ``allocate(...,source=rootFinder(...))`` is used instead.
  </description>
  </workaround>
  !!]
  type :: massSolver
     class           (massDistributionClass), pointer      :: self                          => null()
     double precision                       , dimension(3) :: position1                               , position2                              , &
          &                                                   vectorUnit
     double precision                                      :: massTarget                              , densityTarget                          , &
          &                                                   angularMomentumSpecificTarget           , densitySurfaceTarget                   , &
          &                                                   separation
     type            (rootFinder           ), pointer      :: finderMassEnclosed            => null(), finderMassEnclosedCylindrical  => null(), &
          &                                                   finderDensityEnclosed         => null(), finderDensitySurfaceEnclosed   => null(), &
          &                                                   finderAngularMomentumSpecific => null(), finderRotationCurveMaximum     => null()
  end type massSolver
  type   (massSolver), allocatable, dimension(:) :: massSolvers
  integer            , parameter                 :: massSolversIncrement=10
  integer                                        :: massSolversCount    = 0
  !$omp threadprivate(massSolvers,massSolversCount)

  ! Linked-list node type for composite mass distributions. Defined here (rather than in
  ! composite.F90) so that the node free-list below and its acquire/release helpers - shared by the
  ! composite class, the disk/spheroid component getters, and the treeNodeMassDistribution builder -
  ! can be declared and used. Placed after massDistributionClass (defined above) and before the
  ! composite class type (which references it).
  type, public :: massDistributionList
     class(massDistributionClass), pointer :: massDistribution_ => null()
     type (massDistributionList ), pointer :: next              => null()
  end type massDistributionList

  ! Thread-private free-list of recycled massDistributionList nodes, shared by all producers of
  ! composite member lists (the composite class, the disk/spheroid component getters, and the
  ! per-node treeNodeMassDistribution builder). Building these lists and tearing them down would
  ! otherwise allocate/deallocate one node per member per call - a dominant source of allocation
  ! churn in baryonic models. Recycling the node containers (not the objects they reference) removes
  ! that churn. Per-thread, so no locking and no cross-thread node migration. BOUNDED: releases beyond
  ! the maximum are deallocated (releases - every composite teardown - vastly outnumber acquires, so
  ! an uncapped list would grow without bound).
  integer                      , parameter :: massDistributionListFreeMaximum =  1024
  type   (massDistributionList), pointer   :: massDistributionListFree        => null()
  integer                                  :: massDistributionListFreeCount   =     0
  !$omp threadprivate(massDistributionListFree,massDistributionListFreeCount)

contains

  function massDistributionListAcquire() result(node)
    !!{RST
    Return a ``massDistributionList`` node, reusing one from the thread-private free-list if
    available, otherwise allocating a new one. The returned node has both pointers nullified.
    !!}
    implicit none
    type(massDistributionList), pointer :: node

    if (associated(massDistributionListFree)) then
       node                          => massDistributionListFree
       massDistributionListFree      => node%next
       massDistributionListFreeCount =  massDistributionListFreeCount-1
       node%next                     => null()
       node%massDistribution_        => null()
    else
       allocate(node)
    end if
    return
  end function massDistributionListAcquire

  subroutine massDistributionListRelease(node)
    !!{RST
    Return a ``massDistributionList`` node to the thread-private free-list for re-use, nullifying
    the caller's pointer. The caller must already have released (e.g. via an ``objectDestructor``)
    any object referenced by ``node%massDistribution_``.
    !!}
    implicit none
    type(massDistributionList), pointer, intent(inout) :: node

    node%massDistribution_ => null()
    if (massDistributionListFreeCount < massDistributionListFreeMaximum) then
       node%next                     => massDistributionListFree
       massDistributionListFree      => node
       massDistributionListFreeCount =  massDistributionListFreeCount+1
       node                          => null()
    else
       deallocate(node)
    end if
    return
  end subroutine massDistributionListRelease

  subroutine kinematicsDistributionDestructor(self)
    !!{RST
    Destroy a kinematics distribution.
    !!}
    implicit none
    type(massDistributionClass ), intent(inout) :: self

    !![
    <objectDestructor name="self%kinematicsDistribution_"/>
    !!]
    return
  end subroutine kinematicsDistributionDestructor
  
  subroutine selfAcquire(self,self_)
    !!{RST
    Acquire a reference to a mass distribution.
    !!}
    implicit none
    class(massDistributionClass), intent(inout), target  :: self
    class(massDistributionClass), intent(  out), pointer :: self_

    !![
    <referenceAcquire target="self_" source="self"/>
    !!]
    return
  end subroutine selfAcquire

  subroutine kinematicsDistributionAcquire(self,kinematicsDistribution_)
    !!{RST
    Acquire a reference to a kinematics distribution.
    !!}
    implicit none
    class(massDistributionClass      ), intent(inout)         :: self
    class(kinematicsDistributionClass), intent(in   ), target :: kinematicsDistribution_

    !![
    <objectDestructor name="self%kinematicsDistribution_"/>
    <referenceAcquire owner="self" target="kinematicsDistribution_" source="kinematicsDistribution_"/>
    !!]
    return
  end subroutine kinematicsDistributionAcquire
  
  subroutine kinematicsDistributionIncrement(self)
    !!{RST
    Increment the reference count to a kinematics distribution.
    !!}
    implicit none
    class(massDistributionClass), intent(inout) :: self

    !![
    <referenceCountIncrement owner="self" object="kinematicsDistribution_"/>
    !!]
    return
  end subroutine kinematicsDistributionIncrement

  logical function massDistributionMatches_(componentTypeTarget,massTypeTarget,componentType,massType)
    !!{RST
    Determine if the requested mass and component types match that of the target mass distribution.
    !!}
    implicit none
    type(enumerationComponentTypeType), intent(in   )           :: componentTypeTarget
    type(enumerationMassTypeType     ), intent(in   )           :: massTypeTarget
    type(enumerationComponentTypeType), intent(in   ), optional :: componentType
    type(enumerationMassTypeType     ), intent(in   ), optional :: massType
    
    if (present(componentType)) then
       massDistributionMatches_   = componentType == componentTypeAll                                                                                                                                                                     &
            &                      .or.                                                                                                                                                                                                   &
            &                       componentType == componentTypeTarget
       if (massDistributionMatches_.and.present(massType)) then
          massDistributionMatches_= (massType      == massTypeAll                                                                                                                                                                       ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeDark       .and.       massTypeTarget      == massTypeDark                                                                                                                ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeGaseous    .and.       massTypeTarget      == massTypeGaseous                                                                                                             ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeStellar    .and.                                                          massTypeTarget      == massTypeStellar                                                          ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeBlackHole  .and.                                                                                                                     massTypeTarget  == massTypeBlackHole ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeBaryonic   .and. (     massTypeTarget      == massTypeGaseous        .or. massTypeTarget      == massTypeStellar                                                         )) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeGalactic   .and. (     massTypeTarget      == massTypeGaseous        .or. massTypeTarget      == massTypeStellar                 .or. massTypeTarget == massTypeBlackHole ) &
               &                                                         .and. (     componentTypeTarget == componentTypeDisk      .or. componentTypeTarget == componentTypeSpheroid                                                      &
               &                                                                .or. componentTypeTarget == componentTypeBlackHole .or. componentTypeTarget == componentTypeNuclearStarCluster)) 
       end if
    else
       if (present(massType)) then
          ! Match on mass distribution only.
          massDistributionMatches_= (massType      == massTypeAll                                                                                                                                                                       ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeDark       .and.       massTypeTarget      == massTypeDark                                                                                                                ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeGaseous    .and.       massTypeTarget      == massTypeGaseous                                                                                                             ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeStellar    .and.                                                          massTypeTarget      == massTypeStellar                                                          ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeBlackHole  .and.                                                                                                                      massTypeTarget == massTypeBlackHole ) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeBaryonic   .and. (     massTypeTarget      == massTypeGaseous        .or. massTypeTarget      == massTypeStellar                                                         )) &
               &                   .or.                                                                                                                                                                                                   &
               &                    (massType      == massTypeGalactic   .and. (     massTypeTarget      == massTypeGaseous        .or. massTypeTarget      == massTypeStellar                 .or. massTypeTarget == massTypeBlackHole ) &
               &                                                         .and. (     componentTypeTarget == componentTypeDisk      .or. componentTypeTarget == componentTypeSpheroid&
               &                                                                .or. componentTypeTarget == componentTypeBlackHole .or. componentTypeTarget == componentTypeNuclearStarCluster))
       else
          ! No selection was requested, so we always match.
          massDistributionMatches_=.true.
       end if
    end if
    return
  end function massDistributionMatches_
  
  double precision function massEnclosedRoot(radius)
    !!{RST
    Root function used in finding radii enclosing a target mass.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    massEnclosedRoot=+massSolvers(massSolversCount)%self%massEnclosedBySphere(radius) &
         &           -massSolvers(massSolversCount)     %massTarget
    return
  end function massEnclosedRoot
  
  double precision function massEnclosedCylindricalRoot(radius)
    !!{RST
    Root function used in finding cylindrical radii enclosing a target mass.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    massEnclosedCylindricalRoot=+massSolvers(massSolversCount)%self%massEnclosedByCylinder(radius) &
         &                      -massSolvers(massSolversCount)     %massTarget
    return
  end function massEnclosedCylindricalRoot
  
  double precision function densityEnclosedRoot(radius)
    !!{RST
    Root function used in finding radii enclosing a target density.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    double precision, intent(in   ) :: radius

    densityEnclosedRoot=+3.0d0                                                              &
         &              /4.0d0                                                              &
         &              /Pi                                                                 &
         &              *massSolvers(massSolversCount)%self%massEnclosedBySphere(radius)    &
         &              /                                   radius                      **3 &
         &              -massSolvers(massSolversCount)%     densityTarget
    return
  end function densityEnclosedRoot
  
  double precision function densitySurfaceEnclosedRoot(radius)
    !!{RST
    Root function used in finding radii enclosing a target surface density.
    !!}
    use :: Coordinates, only : coordinateCylindrical, assignment(=)
    implicit none
    double precision                       , intent(in   ) :: radius
    type            (coordinateCylindrical)                :: coordinates

    coordinates               =[radius,0.0d0,0.0d0]
    densitySurfaceEnclosedRoot=+massSolvers(massSolversCount)%self%surfaceDensity      (coordinates) &
         &                     -massSolvers(massSolversCount)     %densitySurfaceTarget
    return
  end function densitySurfaceEnclosedRoot
  
  double precision function specificAngularMomentumRoot(radius)
    !!{RST
    Root function used in finding radii corresponding to a target specific angular momentum.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    specificAngularMomentumRoot=+massSolvers(massSolversCount)%self%rotationCurve                (radius) &
         &                      *                                   radius                                &
         &                      -massSolvers(massSolversCount)     %angularMomentumSpecificTarget
    return
  end function specificAngularMomentumRoot
  
  double precision function rotationCurveMaximumRoot(radius)
    !!{RST
    Root function used in finding the radius corresponding to the peak of the rotation curve.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    rotationCurveMaximumRoot=massSolvers(massSolversCount)%self%rotationCurveGradient(radius)
    return
  end function rotationCurveMaximumRoot

  double precision function massDistributionPotentialDifferenceNumerical_(self,coordinates1,coordinates2,status) result(potentialDifference)
    !!{RST
    Numerically calculate the potential difference between the provided coordinates.
    !!}
    use :: Coordinates               , only : coordinateCartesian      , assignment(=)
    use :: Vectors                   , only : Vector_Magnitude
    use :: Numerical_Integration     , only : integrator
    use :: Galactic_Structure_Options, only : structureErrorCodeSuccess, structureErrorCodeIntegration
    use :: Error                     , only : Error_Report             , errorStatusSuccess
    implicit none
    class           (massDistributionClass            ), intent(inout), target   :: self
    class           (coordinate                       ), intent(in   )           :: coordinates1 , coordinates2
    type            (enumerationStructureErrorCodeType), intent(  out), optional :: status
    type            (coordinateCartesian              )                          :: coordinates1_, coordinates2_
    double precision                                   , dimension(3)            :: position1    , position2    , &
         &                                                                          vectorUnit
    double precision                                                             :: separation
    type            (integrator                       )                          :: integrator_
    integer                                                                      :: status_
    
    if (present(status)) status=structureErrorCodeSuccess
    coordinates1_=coordinates1
    coordinates2_=coordinates2
    position1    =coordinates1_
    position2    =coordinates2_
    separation   =Vector_Magnitude(position1-position2)
    if (separation == 0.0d0) then
       potentialDifference=0.0d0
    else
       vectorUnit   =+(            &
            &          +position1  &
            &          -position2  &
            &         )            &
            &        /  separation
       integrator_=integrator(potentialDifferenceIntegrand,toleranceRelative=1.0d-3)
       call self%solverSet  (position1=position1,position2=position2,vectorUnit=vectorUnit,separation=separation)
       potentialDifference=integrator_%integrate(0.0d0,separation,status=status_)
       call self%solverUnset(                                         )
       if (status_ /= errorStatusSuccess) then
          if (present(status)) then
             status=structureErrorCodeIntegration
          else
             call Error_Report("integration of potential difference failed"//{introspection:location})
          end if
       end if
    end if
    return
  end function massDistributionPotentialDifferenceNumerical_

  double precision function potentialDifferenceIntegrand(distance)
    !!{RST
    Integrand used in computing potential differences.
    !!}
    use :: Coordinates                     , only : coordinateCartesian, assignment(=)
    use :: Numerical_Constants_Astronomical, only : MpcPerKmPerSToGyr
    implicit none
    double precision                     , intent(in   ) :: distance
    double precision                     , dimension(3)  :: position   , acceleration
    type            (coordinateCartesian)                :: coordinates
    
    position                    =+massSolvers(massSolversCount)    %position2                &
         &                       +massSolvers(massSolversCount)    %vectorUnit               &
         &                       *                                  distance
    coordinates                 =                                   position
    acceleration                =massSolvers(massSolversCount)%self%acceleration(coordinates)
    potentialDifferenceIntegrand=-Dot_Product(acceleration,massSolvers(massSolversCount)%vectorUnit)
    ! Convert from acceleration units (km s⁻¹ Gyr⁻¹) to potential units (km² s⁻²) for dimensionful distributions. (Dimensionless
    ! distributions have accelerations and potentials in units with G=1.)
    if (.not.massSolvers(massSolversCount)%self%isDimensionless())    &
         & potentialDifferenceIntegrand=+potentialDifferenceIntegrand &
         &                              *MpcPerKmPerSToGyr
    return
  end function potentialDifferenceIntegrand
  
  subroutine jeansEquationSolver(self,radius,massDistribution_,massDistributionEmbedding)
    !!{RST
    Solve the Jeans equation numerically to find the 1D velocity dispersion.
    !!}
    use, intrinsic :: ISO_C_Binding          , only : c_size_t
    use            :: Display                , only : displayIndent       , displayUnindent     , displayMessage
    use            :: Error                  , only : Error_Report        , errorStatusSuccess  , GSL_Error_Details
    use            :: Numerical_Integration  , only : integrator
    use            :: Numerical_Ranges       , only : Range_Pinned        , rangeLattice        , gridSchemePerOctave
    use            :: Table_Labels           , only : extrapolationTypeFix
    use            :: Numerical_Interpolation, only : gsl_interp_linear
    use            :: String_Handling        , only : operator(//)
    use            :: Coordinates            , only : coordinateSpherical , assignment(=)
    implicit none
    class           (kinematicsDistributionClass), intent(inout)              :: self
    double precision                             , intent(in   )              :: radius
    class           (massDistributionClass      ), intent(inout), target      :: massDistribution_               , massDistributionEmbedding
    double precision                                            , parameter   :: radiusTinyFactor        =1.0d-9 , factorDensityLarge       =1.0d+5
    integer                                                     , parameter   :: countPointsPerOctave    =2
    double precision                                            , parameter   :: toleranceFactor         =2.0d0
    double precision                             , dimension(:) , allocatable :: velocityDispersions             , radii
    type            (rangeLattice               )                             :: lattice
    double precision                                                          :: radiusMinimum                   , radiusMaximum                   , &
         &                                                                       toleranceRelative               , density                         , &
         &                                                                       jeansIntegral                   , radiusOuter_                    , &
         &                                                                       radiusLower                     , radiusUpper                     , &
         &                                                                       radiusLowerJeansEquation        , radiusUpperJeansEquation        , &
         &                                                                       densityMaximum                  , densityOuter_                   , &
         &                                                                       jeansIntegralPrevious           , toleranceRelativePrevious
    integer         (c_size_t                   )                             :: countRadii                      , iMinimum                        , &
         &                                                                       iMaximum                        , i
    integer                                                                   :: status
    type            (coordinateSpherical        )                             :: coordinates
    type            (integrator                 )                             :: integrator_
    logical                                                                   :: remakeTable

    ! The tabulated solution depends on both the mass distribution and the embedding mass distribution, so it can not be reused for
    ! other mass distributions (for example, by a caller that requests the velocity dispersion of a self-gravitating distribution,
    ! after another has requested it for the same distribution embedded in a total mass distribution). The table is keyed on the
    ! addresses of the two mass distributions, and is discarded if either differs from those for which it was built.
    if (allocated(self%velocityDispersionRadialVelocity__)) then
       if     (                                                                            &
            &   loc(massDistribution_        ) /= self%velocityDispersionDistributionKey__ &
            &  .or.                                                                        &
            &   loc(massDistributionEmbedding) /= self%velocityDispersionEmbeddingKey__    &
            & ) call self%reset()
    end if
    ! Determine if the table must be rebuilt.
    remakeTable=.false.
    if (.not.allocated(self%velocityDispersionRadialVelocity__)) then
       remakeTable=.true.
    else
       remakeTable= radius < self%velocityDispersionRadialRadiusMinimum__ &
            &      .or.                                                   &
            &       radius > self%velocityDispersionRadialRadiusMaximum__
    end if
    if (remakeTable) then
       integrator_=integrator(jeansEquationIntegrand_,toleranceRelative=self%toleranceRelativeVelocityDispersion,intervalsMaximum=10000_c_size_t)
       toleranceRelativePrevious=self%toleranceRelativeVelocityDispersion
       ! Find the range of radii at which to compute the velocity dispersion, and construct the arrays.
       call self%solverSet(massDistribution_,massDistributionEmbedding)
       !! Find the range of radii to tabulate, pinned to an absolute lattice of whole octaves. This is what the bracketing by a
       !! factor of two, the rounding to powers of two, and the expansion to encompass any pre-existing range did by hand: the
       !! default safety margin is a factor of two at each end, and anchoring defaults to whole octaves, so the bounds are the
       !! same ones - now obtained from the shared helper rather than reproduced here.
       if (allocated(self%velocityDispersionRadialRadius__)) then
          lattice=Range_Pinned(                                                                                       &
               &                              radius                                                                , &
               &                              countPointsPerOctave                                                  , &
               &                              gridSchemePerOctave                                                   , &
               &               rangeCurrent  =[self%velocityDispersionRadialRadiusMinimum__,                           &
               &                               self%velocityDispersionRadialRadiusMaximum__]                          &
               &              )
       else
          lattice=Range_Pinned(                                                                                       &
               &                              radius                                                                , &
               &                              countPointsPerOctave                                                  , &
               &                              gridSchemePerOctave                                                     &
               &              )
       end if
       radiusMinimum=lattice%minimum()
       radiusMaximum=lattice%maximum()
       !! Set a suitable outer radius for integration. We require that the density at the outer radius be much smaller than that
       !! at the maximum radius. This should ensure that any constribution to the Jeans integral from beyond this outer radius is
       !! negligible.
       !!! Start at the maximum radius and gradually increase the outer radius until the density is sufficiently small.
       coordinates    =[radiusMaximum,0.0d0,0.0d0]
       densityMaximum=massDistribution_%density(coordinates)
       radiusOuter_  =radiusMaximum
       densityOuter_ =densityMaximum
       do while (densityOuter_ > densityMaximum/factorDensityLarge)
          radiusOuter_ =radiusOuter_*2.0d0
          coordinates  =[radiusOuter_,0.0d0,0.0d0]
          densityOuter_=massDistribution_%density(coordinates)
       end do
       !! Construct arrays.
       countRadii=lattice%count
       allocate(radii              (countRadii))
       allocate(velocityDispersions(countRadii))
       !! Take the abscissae from the lattice rather than by subdividing the range, so that they are bit-identical to those of
       !! any other tabulation built on the same lattice.
       radii=lattice%values()
       ! Copy in any usable results from any previous solution.
       !! Assume by default that no previous solutions are usable.
       iMinimum=+huge(0_c_size_t)
       iMaximum=-huge(0_c_size_t)
       !! Check that a pre-existing solution exists.
       if (allocated(self%velocityDispersionRadialRadius__)) then
          !! Check that the outer radius for integration has not changed - if it has we need to recompute the full solution for
          !! consistency.
          if (radiusOuter_ == self%velocityDispersionRadialRadiusOuter__) then
             iMinimum=nint(log(self%velocityDispersionRadialRadiusMinimum__/radiusMinimum)/log(2.0d0)*countPointsPerOctave)+1_c_size_t
             iMaximum=nint(log(self%velocityDispersionRadialRadiusMaximum__/radiusMinimum)/log(2.0d0)*countPointsPerOctave)+1_c_size_t
             velocityDispersions(iMinimum:iMaximum)=self%velocityDispersionRadialVelocity__
          end if
       end if
       ! Solve for the velocity dispersion where old results were unavailable.
       jeansIntegralPrevious=0.0d0
       do i=countRadii,1,-1
          ! Skip cases for which we have a pre-existing solution.
          if (i >= iMinimum .and. i <= iMaximum) cycle
          ! Find the limits for the integral.
          if (i == countRadii) then
             radiusUpper=radiusOuter_
          else
             radiusUpper=radii(i+1)
          end if
          radiusLower   =radii(i  )
          ! Reset the accumulated Jeans integral if necessary.
          if (i == iMinimum-1) then
             coordinates          = [radii(iMinimum),0.0d0,0.0d0]
             jeansIntegralPrevious=+                  velocityDispersions(iMinimum   )**2 &
                  &                *massDistribution_%density            (coordinates)
          end if
          ! If the interval is wholly outside of the outer radius, the integral is zero.
          if (radiusLower > radiusOuter_) then
             jeansIntegral         =0.0d0
             velocityDispersions(i)=0.0d0
          else
             ! Evaluate the integral.
             coordinates             =[radiusLower,0.0d0,0.0d0]
             density                 =massDistribution_%density            (coordinates                                                                )
             radiusLowerJeansEquation=self             %jeansEquationRadius(radiusLower                                      ,massDistributionEmbedding)
             radiusUpperJeansEquation=self             %jeansEquationRadius(radiusUpper                                      ,massDistributionEmbedding)
             jeansIntegral           =integrator_      %integrate          (radiusLowerJeansEquation,radiusUpperJeansEquation,status                   )
             if (status /= errorStatusSuccess) then
                ! Integration failed.
                toleranceRelative=+     toleranceFactor                     &
                     &            *self%toleranceRelativeVelocityDispersion
                do while (toleranceRelative <= self%toleranceRelativeVelocityDispersionMaximum)
                   call integrator_%toleranceSet(toleranceRelative=toleranceRelative)
                   toleranceRelativePrevious=toleranceRelative
                   jeansIntegral=integrator_%integrate(radiusLowerJeansEquation,radiusUpperJeansEquation,status)
                   if (status == errorStatusSuccess) then
                      exit
                   else
                      if (toleranceRelative >= self%toleranceRelativeVelocityDispersionMaximum) then
                         exit
                      else
                         toleranceRelative=min(                                                  &
                              &                +     toleranceFactor                             &
                              &                *     toleranceRelative                         , &
                              &                +self%toleranceRelativeVelocityDispersionMaximum  &
                              &               )
                      end if
                   end if
                end do
                if (status /= errorStatusSuccess .and. self%tolerateVelocityDispersionFailure) then
                   ! Tolerate the failure, taking this interval to contribute nothing to the Jeans integral.
                   jeansIntegral=0.0d0
                else if (status /= errorStatusSuccess) then
                   block
                     integer                   :: line
                     type     (varying_string) :: reason, file
                     character(len=24        ) :: label
                     call GSL_Error_Details(reason,file,line,status)
                     call integrator_%toleranceSet(toleranceRelative=toleranceRelativePrevious)
                     call displayIndent('Jeans equation integration failure report')
                     call displayMessage(var_str('radius ')//i//' of '//countRadii)
                     write (label,'(e24.16)') radiusLowerJeansEquation
                     call displayMessage('radiusLowerJeansEquation = '//trim(label)//' Mpc'             )
                     write (label,'(e24.16)') radiusUpperJeansEquation
                     call displayMessage('radiusUpperJeansEquation = '//trim(label)//' Mpc'             )
                     write (label,'(e24.16)') radiusOuter_
                     call displayMessage('radiusOuter              = '//trim(label)//' Mpc'             )
                     write (label,'(e24.16)') toleranceRelative
                     call displayMessage('toleranceRelative        = '//trim(label)                     )
                     write (label,'(e24.16)') jeansIntegral
                     call displayMessage('jeansIntegral            = '//trim(label)//' M☉ Mpc⁻³ km² s⁻²')
                     call displayIndent('Mass distribution properties:')
                     call displayMessage('Type: '//massDistribution_%objectType())
                     call massDistribution_        %describe()
                     call displayUnindent('done')
                     call displayIndent('Mass distribution embedding properties:')
                     call displayMessage('Type: '//massDistributionEmbedding%objectType())
                     call massDistributionEmbedding%describe()
                     call displayUnindent('done')
                     call displayUnindent('done')
                     call Error_Report(var_str('integration of Jeans equation failed - GSL Error ')//status//': "'//reason//'" at line '//line//' of file "'//file//'"'//{introspection:location})
                   end block
                end if
                call integrator_%toleranceSet(toleranceRelative=self%toleranceRelativeVelocityDispersion)
                toleranceRelativePrevious=self%toleranceRelativeVelocityDispersion
             end if
             if (density <= 0.0d0) then
                ! Density is zero - the velocity dispersion is undefined. If the Jeans integral is also zero this is acceptable - we've
                ! been asked for the velocity dispersion in a region of zero density, so we simply return zero dispersion as it should have
                ! no consequence. If the Jeans integral is non-zero however, then something has gone wrong.
                velocityDispersions(i)=0.0d0
                if (jeansIntegral+jeansIntegralPrevious > 0.0d0 .and. .not.self%tolerateVelocityDispersionFailure) call Error_Report('undefined velocity dispersion'//{introspection:location})
             else
                velocityDispersions(i)=sqrt(                         &
                     &                      +(                       &
                     &                        +jeansIntegral         &
                     &                        +jeansIntegralPrevious &
                     &                       )                       &
                     &                      /density                 &
                     &                     )
             end if
          end if
          jeansIntegralPrevious=+jeansIntegralPrevious &
               &                +jeansIntegral
       end do
       call self%solverUnset()
       ! Build the interpolator.
       if (allocated(self%velocityDispersion1D__)) deallocate(self%velocityDispersion1D__)
       allocate(self%velocityDispersion1D__)
       self%velocityDispersion1D__=interpolator(log(radii),velocityDispersions,interpolationType=gsl_interp_linear,extrapolationType=extrapolationTypeFix)
       ! Store the current results for future re-use.
       if (allocated(self%velocityDispersionRadialRadius__  )) deallocate(self%velocityDispersionRadialRadius__  )
       if (allocated(self%velocityDispersionRadialVelocity__)) deallocate(self%velocityDispersionRadialVelocity__)
       allocate(self%velocityDispersionRadialRadius__  (countRadii))
       allocate(self%velocityDispersionRadialVelocity__(countRadii))
       self%velocityDispersionRadialRadius__       =radii
       self%velocityDispersionRadialVelocity__     =velocityDispersions
       self%velocityDispersionRadialRadiusMinimum__=radiusMinimum
       self%velocityDispersionRadialRadiusMaximum__=radiusMaximum
       self%velocityDispersionRadialRadiusOuter__  =radiusOuter_
       self%velocityDispersionDistributionKey__    =loc(massDistribution_        )
       self%velocityDispersionEmbeddingKey__       =loc(massDistributionEmbedding)
    end if
    return
  end subroutine jeansEquationSolver

  double precision function jeansEquationIntegrand_(radius)
    !!{RST
    Integrand for the Jeans equation.
    !!}
    implicit none
    double precision, intent(in   ) :: radius

    jeansEquationIntegrand_=solvers(solversCount)%self%jeansEquationIntegrand(radius,solvers(solversCount)%massDistribution_,solvers(solversCount)%massDistributionEmbedding)
    return
  end function jeansEquationIntegrand_
  
end module Mass_Distributions
