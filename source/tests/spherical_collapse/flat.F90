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
Contains a program which tests spherical collapse calculations for a flat Universe.
!!}

program Tests_Spherical_Collapse_Flat
  !!{RST
  Tests spherical collapse calculations for a flat Universe. Compares results to the fitting formula of :cite:t:`bryan_statistical_1998`,
  and compares the ratio of turnaround to virial radii to independently computed values.
  !!}
  use :: Cosmology_Functions     , only : cosmologyFunctionsMatterLambda
  use :: Cosmology_Parameters    , only : cosmologyParametersSimple
  use :: Display                 , only : displayVerbositySet                                           , verbosityLevelStandard
  use :: Numerical_Constants_Math, only : Pi
  use :: Unit_Tests              , only : Assert                                                        , Unit_Tests_Begin_Group              , Unit_Tests_End_Group, Unit_Tests_Finish
  use :: Virial_Density_Contrast , only : virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt, virialDensityContrastBryanNorman1998
  implicit none
  double precision                                                               , dimension(7) :: redshift              =[0.0d0,1.0d0,3.0d0,7.0d0,15.0d0,31.0d0,63.0d0]
  type           (cosmologyParametersSimple                                     )               :: cosmologyParameters_
  type           (cosmologyFunctionsMatterLambda                                )               :: cosmologyFunctions_
  type           (virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt)               :: virialDensityContrast_
  type           (virialDensityContrastBryanNorman1998                          )               :: virialDensityContrastBryanNorman_
  ! Ratios of turnaround to virial radii for Ωₘ=0.1, Ω_Λ=0.9 at z=0, 1 and 3. Computed independently by integrating the equation of
  ! motion of a spherical shell (with cosmological constant) to turnaround at half of the age of the Universe, and then solving
  ! the virialization condition 2ηx³-(2+η)x+1=0 (Percival 2005) for x, the ratio of virial to turnaround radii.
  double precision                                                               , dimension(3) :: radiusRatioTarget     =[2.138509d0,2.037817d0,2.006042d0]
  double precision                                                               , parameter    :: mass                  =1.0d12
  character       (len=1024                                                     )               :: message
  integer                                                                                       :: iExpansion
  double precision                                                                              :: age                                                                  , bryanNormanFit , &
       &                                                                                           densityContrast                                                      , expansionFactor, &
       &                                                                                           x

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Spherical collapse: flat cosmology")
  ! Test spherical collapse in a flat universe.
  !![
  <referenceConstruct object="cosmologyParameters_"  >
   <constructor>
    cosmologyParametersSimple                                     (                                                &amp;
     &amp;                                                         OmegaMatter         = 0.1d0                   , &amp;
     &amp;                                                         OmegaBaryon         = 0.0d0                   , &amp;
     &amp;                                                         OmegaDarkEnergy     = 0.9d0                   , &amp;
     &amp;                                                         temperatureCMB      = 2.7d0                   , &amp;
     &amp;                                                         HubbleConstant      =70.0d0                     &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctions_"   >
   <constructor>
    cosmologyFunctionsMatterLambda                                (                                                &amp;
     &amp;                                                         cosmologyParameters_=cosmologyParameters_       &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="virialDensityContrast_">
   <constructor>
    virialDensityContrastSphericalCollapseClsnlssMttrCsmlgclCnstnt(                                                &amp;
     &amp;                                                         cosmologyFunctions_ =cosmologyFunctions_      , &amp;
     &amp;                                                         tableStore          =.true.                     &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="virialDensityContrastBryanNorman_">
   <constructor>
    virialDensityContrastBryanNorman1998                          (                                                &amp;
     &amp;                                                         allowUnsupportedCosmology=.false.             , &amp;
     &amp;                                                         cosmologyParameters_     =cosmologyParameters_, &amp;
     &amp;                                                         cosmologyFunctions_      =cosmologyFunctions_   &amp;
     &amp;                                                        )
   </constructor>
  </referenceConstruct>
  !!]
  do iExpansion=1,size(redshift)
     expansionFactor=cosmologyFunctions_%expansionFactorFromRedshift(redshift(iExpansion))
     age            =cosmologyFunctions_%cosmicTime(expansionFactor)
     densityContrast=virialDensityContrast_%densityContrast(mass,age)
     x              =cosmologyFunctions_%omegaMatterEpochal(age)-1.0d0
     bryanNormanFit =(18.0d0*Pi**2+82.0d0*x-39.0d0*x**2)/cosmologyFunctions_%omegaMatterEpochal(age)
     write (message,'(a,f6.1,a,f6.4,a)') "virial density contrast [z=",redshift(iExpansion),";Ωₘ=",cosmologyFunctions_%omegaMatterEpochal(age),"]"
     call Assert(trim(message),densityContrast,bryanNormanFit,relTol=1.1d-2)
  end do
  ! Test the ratio of turnaround to virial radii.
  do iExpansion=1,size(radiusRatioTarget)
     expansionFactor=cosmologyFunctions_%expansionFactorFromRedshift(redshift(iExpansion))
     age            =cosmologyFunctions_%cosmicTime(expansionFactor)
     write (message,'(a,f3.1,a)') "turnaround/virial radius ratio [spherical collapse; z=",redshift(iExpansion),"]"
     call Assert(trim(message),virialDensityContrast_           %turnAroundOverVirialRadii(mass,age),radiusRatioTarget(iExpansion),relTol=1.0d-3)
     write (message,'(a,f3.1,a)') "turnaround/virial radius ratio [Bryan & Norman; z="    ,redshift(iExpansion),"]"
     call Assert(trim(message),virialDensityContrastBryanNorman_%turnAroundOverVirialRadii(mass,age),radiusRatioTarget(iExpansion),relTol=1.0d-3)
  end do
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Spherical_Collapse_Flat
