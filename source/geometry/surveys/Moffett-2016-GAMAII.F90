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

!+    Contributions to this file made by: Claude.

!!{RST
Implements the geometry of the GAMA-II sample used by :cite:t:`moffett_galaxy_2016_1`.
!!}

  !![
  <surveyGeometry name="surveyGeometryMoffett2016GAMAII" docformat="rst">
   <description>
   Implements the geometry of the :term:`GAMA`-II visual morphology sample of :cite:t:`moffett_galaxy_2016_1`: galaxies in the three
   equatorial fields (G09, G12, and G15) with :math:`0.002 &lt; z &lt; 0.06` and :math:`r &lt; 19.8`. :cite:t:`moffett_galaxy_2016_1`
   define a volume-limited subsample using a stellar mass limit which is a smooth function of redshift,

   .. math::

      \log_{10}(M_\mathrm{lim}/\mathrm{M}_\odot) = 4.45 + 207.2 z - 3339 z^2 + 18981 z^3,

   which increases monotonically over the redshift range of the sample. The maximum redshift at which a galaxy of stellar mass
   :math:`M_\star` is included is therefore found by solving :math:`M_\mathrm{lim}(z) = M_\star`, limited to the range of the
   sample. All three fields have the same depth. The angular mask is inherited from :galacticus-class:`surveyGeometryBaldry2012GAMA`,
   and so describes the (smaller) :term:`GAMA`-I extents of the three fields. This does not affect the weighting of output times,
   which depends only on the depth of each field.
   </description>
  </surveyGeometry>
  !!]
  type, extends(surveyGeometryBaldry2012GAMA) :: surveyGeometryMoffett2016GAMAII
     !!{RST
     A survey geometry class for the :term:`GAMA`-II visual morphology sample of :cite:t:`moffett_galaxy_2016_1`.
     !!}
     private
     double precision :: distanceMinimumSurvey
   contains
     procedure :: distanceMinimum => moffett2016GAMAIIDistanceMinimum
     procedure :: distanceMaximum => moffett2016GAMAIIDistanceMaximum
  end type surveyGeometryMoffett2016GAMAII

  interface surveyGeometryMoffett2016GAMAII
     !!{RST
     Constructors for the :cite:t:`moffett_galaxy_2016_1` survey geometry class.
     !!}
     module procedure moffett2016GAMAIIConstructorParameters
     module procedure moffett2016GAMAIIConstructorInternal
  end interface surveyGeometryMoffett2016GAMAII

  ! Redshift limits of the sample.
  double precision, parameter :: moffett2016GAMAIIRedshiftMinimum=0.002d0, moffett2016GAMAIIRedshiftMaximum=0.060d0

contains

  function moffett2016GAMAIIConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :cite:t:`moffett_galaxy_2016_1` survey geometry class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type (surveyGeometryMoffett2016GAMAII)                :: self
    type (inputParameters                ), intent(inout) :: parameters
    class(cosmologyFunctionsClass        ), pointer       :: cosmologyFunctions_

    !![
    <objectBuilder class="cosmologyFunctions" name="cosmologyFunctions_" source="parameters"/>
    !!]
    self=surveyGeometryMoffett2016GAMAII(cosmologyFunctions_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"/>
    !!]
    return
  end function moffett2016GAMAIIConstructorParameters

  function moffett2016GAMAIIConstructorInternal(cosmologyFunctions_) result (self)
    !!{RST
    Internal constructor for the :cite:t:`moffett_galaxy_2016_1` survey geometry class.
    !!}
    use :: Cosmology_Functions_Options, only : distanceTypeComoving
    implicit none
    type (surveyGeometryMoffett2016GAMAII)                        :: self
    class(cosmologyFunctionsClass        ), intent(in   ), target :: cosmologyFunctions_
    !![
    <constructorAssign variables="*cosmologyFunctions_"/>
    !!]

    call self%initialize()
    self%distanceMinimumSurvey=self%cosmologyFunctions_%distanceComovingConvert(distanceTypeComoving,redshift=moffett2016GAMAIIRedshiftMinimum)
    self%distanceMaximumSurvey=self%cosmologyFunctions_%distanceComovingConvert(distanceTypeComoving,redshift=moffett2016GAMAIIRedshiftMaximum)
    return
  end function moffett2016GAMAIIConstructorInternal

  double precision function moffett2016GAMAIIDistanceMinimum(self,mass,magnitudeAbsolute,luminosity,starFormationRate,field)
    !!{RST
    Compute the minimum distance at which a galaxy is included in the survey.
    !!}
    implicit none
    class           (surveyGeometryMoffett2016GAMAII), intent(inout)           :: self
    double precision                                 , intent(in   ), optional :: mass      , magnitudeAbsolute, &
         &                                                                        luminosity, starFormationRate
    integer                                          , intent(in   ), optional :: field
    !$GLC attributes unused :: mass, field, magnitudeAbsolute, luminosity, starFormationRate

    moffett2016GAMAIIDistanceMinimum=self%distanceMinimumSurvey
    return
  end function moffett2016GAMAIIDistanceMinimum

  double precision function moffett2016GAMAIIDistanceMaximum(self,mass,magnitudeAbsolute,luminosity,starFormationRate,field)
    !!{RST
    Compute the maximum distance at which a galaxy is included in the survey.
    !!}
    use :: Cosmology_Functions_Options, only : distanceTypeComoving
    use :: Error                      , only : Error_Report
    implicit none
    class           (surveyGeometryMoffett2016GAMAII), intent(inout)           :: self
    double precision                                 , intent(in   ), optional :: mass                     , magnitudeAbsolute, &
         &                                                                        luminosity               , starFormationRate
    integer                                          , intent(in   ), optional :: field
    integer                                          , parameter               :: iterationCount   =60
    double precision                                                           :: logarithmicMass          , redshiftLower    , &
         &                                                                        redshiftUpper            , redshift
    integer                                                                    :: i

    ! Validate field.
    if (present(field).and.(field < 1 .or. field > 3)) call Error_Report('1 ≤ field ≤ 3 required'//{introspection:location})
    ! Validate arguments.
    if (present(magnitudeAbsolute)) call Error_Report('`magnitudeAbsolute` is not supported'//{introspection:location})
    if (present(luminosity       )) call Error_Report(       '`luminosity` is not supported'//{introspection:location})
    if (present(starFormationRate)) call Error_Report('`starFormationRate` is not supported'//{introspection:location})
    if (present(mass)) then
       ! Find the redshift at which the mass limit equals the given mass. The mass limit increases monotonically with redshift
       ! (its derivative has no real roots), so bisection over the redshift range of the sample is reliable.
       logarithmicMass=log10(mass)
       if      (logarithmicMass <= moffett2016GAMAIIMassLimit(moffett2016GAMAIIRedshiftMinimum)) then
          redshift=moffett2016GAMAIIRedshiftMinimum
       else if (logarithmicMass >= moffett2016GAMAIIMassLimit(moffett2016GAMAIIRedshiftMaximum)) then
          redshift=moffett2016GAMAIIRedshiftMaximum
       else
          redshiftLower=moffett2016GAMAIIRedshiftMinimum
          redshiftUpper=moffett2016GAMAIIRedshiftMaximum
          do i=1,iterationCount
             redshift=0.5d0*(redshiftLower+redshiftUpper)
             if (moffett2016GAMAIIMassLimit(redshift) < logarithmicMass) then
                redshiftLower=redshift
             else
                redshiftUpper=redshift
             end if
          end do
          redshift=0.5d0*(redshiftLower+redshiftUpper)
       end if
       moffett2016GAMAIIDistanceMaximum=self%cosmologyFunctions_%distanceComovingConvert(distanceTypeComoving,redshift=redshift)
    else
       moffett2016GAMAIIDistanceMaximum=self%distanceMaximumSurvey
    end if
    return
  end function moffett2016GAMAIIDistanceMaximum

  double precision function moffett2016GAMAIIMassLimit(redshift)
    !!{RST
    Return the logarithm of the limiting stellar mass of the :cite:t:`moffett_galaxy_2016_1` volume-limited sample at the given
    ``redshift``.
    !!}
    implicit none
    double precision, intent(in   ) :: redshift

    moffett2016GAMAIIMassLimit=+    4.45d0            &
         &                     +  207.20d0*redshift    &
         &                     - 3339.00d0*redshift**2 &
         &                     +18981.00d0*redshift**3
    return
  end function moffett2016GAMAIIMassLimit
