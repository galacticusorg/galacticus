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
Implements the geometry of the VIPERS survey used by :cite:t:`davidzon_vimos_2013`.
!!}

  use :: Cosmology_Functions, only : cosmologyFunctionsClass

  !![
  <surveyGeometry name="surveyGeometryDavidzon2013VIPERS" docformat="rst">
   <description>
   A survey geometry class that describes the survey geometry of :cite:t:`davidzon_vimos_2013`.

   For the angular mask, we make use of ``mangle`` polygon files provided by I. Davidzon (private communication) corresponding to the VIPERS fields. The solid angle of each mask is computed using the ``mangle`` ``harmonize`` command.

   The redshift bins are those of Table 1 of :cite:t:`davidzon_vimos_2013`: :math:`0.5&lt;z&lt;0.6`, :math:`0.6&lt;z&lt;0.7`,
   :math:`0.7&lt;z&lt;0.8`, :math:`0.8&lt;z&lt;0.9`, and :math:`0.9&lt;z&lt;1.1` (``redshiftBin`` 0 to 4 respectively). The mass
   functions in that table were found using the :math:`1/V_\mathrm{max}` estimator, which corrects for incompleteness above the
   mass completeness limit, :math:`\mathcal{M}_\mathrm{lim}`, of each bin. Only data above that limit are used, so the depth of
   the sample is taken to be the full redshift bin at all stellar masses.
   </description>
  </surveyGeometry>
  !!]
  type, extends(surveyGeometryMangle) :: surveyGeometryDavidzon2013VIPERS
     private
     class           (cosmologyFunctionsClass), pointer :: cosmologyFunctions_ => null()
     integer                                            :: redshiftBin
     double precision                                   :: binDistanceMinimum           , binDistanceMaximum
   contains
     final     ::                              davidzon2013VIPERSDestructor
     procedure :: fieldCount                => davidzon2013VIPERSFieldCount
     procedure :: distanceMinimum           => davidzon2013VIPERSDistanceMinimum
     procedure :: distanceMaximum           => davidzon2013VIPERSDistanceMaximum
     procedure :: volumeMaximum             => davidzon2013VIPERSVolumeMaximum
     procedure :: angularPowerMaximumDegree => davidzon2013VIPERSAngularPowerMaximumDegree
     procedure :: mangleDirectory           => davidzon2013VIPERSMangleDirectory
     procedure :: mangleFiles               => davidzon2013VIPERSMangleFiles
   end type surveyGeometryDavidzon2013VIPERS

  interface surveyGeometryDavidzon2013VIPERS
     !!{RST
     Constructors for the :cite:t:`davidzon_vimos_2013` survey geometry class.
     !!}
     module procedure davidzon2013VIPERSConstructorParameters
     module procedure davidzon2013VIPERSConstructorInternal
  end interface surveyGeometryDavidzon2013VIPERS

  ! Number of fields.
  integer, parameter :: countFields         =  1

  ! Angular power spectra.
  integer, parameter :: angularPowerMaximumL=720

contains

  function davidzon2013VIPERSConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :cite:t:`davidzon_vimos_2013` conditional mass function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type   (surveyGeometryDavidzon2013VIPERS)                :: self
    type   (inputParameters                 ), intent(inout) :: parameters
    class  (cosmologyFunctionsClass         ), pointer       :: cosmologyFunctions_
    class  (randomNumberGeneratorClass      ), pointer       :: randomNumberGenerator_
    integer                                                  :: redshiftBin

    ! Check and read parameters.
    !![
    <objectBuilder class="cosmologyFunctions"    name="cosmologyFunctions_"    source="parameters"/>
    <objectBuilder class="randomNumberGenerator" name="randomNumberGenerator_" source="parameters"/>
    <inputParameter docformat="rst">
      <name>redshiftBin</name>
      <source>parameters</source>
      <description>
      The redshift bin (0, 1, 2, 3, 4) of the :cite:t:`davidzon_vimos_2013` mass function to use.
      </description>
    </inputParameter>
    !!]
    self=surveyGeometryDavidzon2013VIPERS(redshiftBin,cosmologyFunctions_,randomNumberGenerator_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"   />
    <objectDestructor name="randomNumberGenerator_"/>
    !!]
    return
  end function davidzon2013VIPERSConstructorParameters

  function davidzon2013VIPERSConstructorInternal(redshiftBin,cosmologyFunctions_,randomNumberGenerator_) result(self)
    !!{RST
    Internal constructor for the :cite:t:`davidzon_vimos_2013` mass function class.
    !!}
    use :: Cosmology_Functions        , only : cosmologyFunctionsClass
    use :: Cosmology_Functions_Options, only : distanceTypeComoving
    use :: Error                      , only : Error_Report
    implicit none
    type            (surveyGeometryDavidzon2013VIPERS)                                  :: self
    integer                                           , intent(in   )                   :: redshiftBin
    class           (cosmologyFunctionsClass         ), intent(in   ), target           :: cosmologyFunctions_
    class           (randomNumberGeneratorClass      ), intent(in   ), target, optional :: randomNumberGenerator_
    double precision                                                                    :: redshiftMinimum       , redshiftMaximum
    !![
    <constructorAssign variables="redshiftBin, *cosmologyFunctions_, *randomNumberGenerator_"/>
    !!]

    ! Find distance limits for this redshift bin.
    select case (redshiftBin)
    case(0)
       redshiftMinimum=0.50d0
       redshiftMaximum=0.60d0
    case(1)
       redshiftMinimum=0.60d0
       redshiftMaximum=0.70d0
    case(2)
       redshiftMinimum=0.70d0
       redshiftMaximum=0.80d0
    case(3)
       redshiftMinimum=0.80d0
       redshiftMaximum=0.90d0
    case(4)
       redshiftMinimum=0.90d0
       redshiftMaximum=1.10d0
    case default
       call Error_Report('0≤redshiftBin≤4 is required'//{introspection:location})
    end select
    self%binDistanceMinimum                                                                 &
         & =self%cosmologyFunctions_%distanceComovingConvert(                               &
         &                                                   output  =distanceTypeComoving, &
         &                                                   redshift=redshiftMinimum       &
         &                                                  )
    self%binDistanceMaximum                                                                 &
         & =self%cosmologyFunctions_%distanceComovingConvert(                               &
         &                                                   output  =distanceTypeComoving, &
         &                                                   redshift=redshiftMaximum       &
         &                                                  )
    call self%initialize()
    return
  end function davidzon2013VIPERSConstructorInternal

  subroutine davidzon2013VIPERSDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`surveyGeometryDavidzon2013VIPERS` survey geometry class.
    !!}
    implicit none
    type(surveyGeometryDavidzon2013VIPERS), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"   />
    <objectDestructor name="self%randomNumberGenerator_"/>
    !!]
    return
  end subroutine davidzon2013VIPERSDestructor

  integer function davidzon2013VIPERSFieldCount(self)
    !!{RST
    Return the number of fields in this sample.
    !!}
    implicit none
    class(surveyGeometryDavidzon2013VIPERS), intent(inout) :: self
    !$GLC attributes unused :: self

    davidzon2013VIPERSFieldCount=countFields
    return
  end function davidzon2013VIPERSFieldCount

  double precision function davidzon2013VIPERSDistanceMinimum(self,mass,magnitudeAbsolute,luminosity,starFormationRate,field)
    !!{RST
    Compute the minimum distance at which a galaxy is included.
    !!}
    implicit none
    class           (surveyGeometryDavidzon2013VIPERS), intent(inout)           :: self
    double precision                                  , intent(in   ), optional :: mass      , magnitudeAbsolute, &
         &                                                                         luminosity, starFormationRate
    integer                                           , intent(in   ), optional :: field
    !$GLC attributes unused :: mass, field, magnitudeAbsolute, luminosity, starFormationRate

    davidzon2013VIPERSDistanceMinimum=self%binDistanceMinimum
    return
  end function davidzon2013VIPERSDistanceMinimum

  double precision function davidzon2013VIPERSDistanceMaximum(self,mass,magnitudeAbsolute,luminosity,starFormationRate,field)
    !!{RST
    Compute the maximum distance at which a galaxy is visible.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (surveyGeometryDavidzon2013VIPERS), intent(inout)           :: self
    double precision                                  , intent(in   ), optional :: mass      , magnitudeAbsolute, &
         &                                                                         luminosity, starFormationRate
    integer                                           , intent(in   ), optional :: field
    !$GLC attributes unused :: mass, field

    ! Validate arguments.
    if (present(magnitudeAbsolute)) call Error_Report('`magnitudeAbsolute` is not supported'//{introspection:location})
    if (present(luminosity       )) call Error_Report(       '`luminosity` is not supported'//{introspection:location})
    if (present(starFormationRate)) call Error_Report('`starFormationRate` is not supported'//{introspection:location})
    ! The 1/Vmax mass functions are complete above the mass completeness limit, and only data above that limit are used, so
    ! galaxies of all masses are included out to the upper limit of the redshift bin.
    davidzon2013VIPERSDistanceMaximum=self%binDistanceMaximum
    return
  end function davidzon2013VIPERSDistanceMaximum

  double precision function davidzon2013VIPERSVolumeMaximum(self,mass,field)
    !!{RST
    Compute the maximum volume within which a galaxy is visible.
    !!}
    implicit none
    class           (surveyGeometryDavidzon2013VIPERS), intent(inout)           :: self
    double precision                                  , intent(in   )           :: mass
    integer                                           , intent(in   ), optional :: field

     ! Compute the volume.
    davidzon2013VIPERSVolumeMaximum                              &
         & =max(                                                 &
         &       0.0d0                                         , &
         &       self%solidAngle()                               &
         &      *(                                               &
         &        +self%distanceMaximum   (mass,field=field)**3  &
         &        -self%binDistanceMinimum                  **3  &
         &       )                                               &
         &      /3.0d0                                           &
         &     )
    return
  end function davidzon2013VIPERSVolumeMaximum

  function davidzon2013VIPERSMangleDirectory(self)
    !!{RST
    Return the path to the directory containing :term:`mangle` files.
    !!}
    use :: Input_Paths, only : inputPath, pathTypeDataStatic
    implicit none
    class(surveyGeometryDavidzon2013VIPERS), intent(inout) :: self
    type (varying_string                  )                :: davidzon2013VIPERSMangleDirectory
    !$GLC attributes unused :: self

    davidzon2013VIPERSMangleDirectory=inputPath(pathTypeDataStatic)//"surveyGeometry/VIPERS/"
    return
  end function davidzon2013VIPERSMangleDirectory

  subroutine davidzon2013VIPERSMangleFiles(self,mangleFiles)
    !!{RST
    Return a list of :term:`mangle` files.
    !!}
    implicit none
    class(surveyGeometryDavidzon2013VIPERS)                           , intent(inout) :: self
    type (varying_string                  ), allocatable, dimension(:), intent(inout) :: mangleFiles

    allocate(mangleFiles(1))
    mangleFiles(1)="+"//self%mangleDirectory()//"/maskCombinedBU.ply:"// &
         &         "-"//self%mangleDirectory()//"/photoW1.BU2.ply:"   // &
         &         "-"//self%mangleDirectory()//"/photoW4.BU2.ply"
    return
  end subroutine davidzon2013VIPERSMangleFiles

  integer function davidzon2013VIPERSAngularPowerMaximumDegree(self)
    !!{RST
    Return the maximum degree for which angular power is computed for the :cite:t:`davidzon_vimos_2013` survey.
    !!}
    implicit none
    class(surveyGeometryDavidzon2013VIPERS), intent(inout) :: self
    !$GLC attributes unused :: self

    davidzon2013VIPERSAngularPowerMaximumDegree=angularPowerMaximumL
    return
  end function davidzon2013VIPERSAngularPowerMaximumDegree

