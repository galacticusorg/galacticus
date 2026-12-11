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
  An implementation of dark matter halo virial density contrasts based on spherical collapse in a universe containing baryons, dark matter, and dark energy.
  !!}

  use :: Cosmology_Functions                  , only : cosmologyFunctions                          , cosmologyFunctionsClass
  use :: Cosmology_Parameters                 , only : cosmologyParameters                         , cosmologyParametersClass
  use :: Intergalactic_Medium_Filtering_Masses, only : intergalacticMediumFilteringMass            , intergalacticMediumFilteringMassClass
  use :: Spherical_Collapse_Solvers           , only : enumerationCollisionlessMatterDarkEnergyFixedAtType, sphericalCollapseSolverBaryonsDarkMatterDarkEnergy
  use :: Tables                               , only : table1D

  !![
  <virialDensityContrast name="virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy" alias="sphericalCollapseBaryonsDarkMatterDarkEnergy" docformat="rst">
   <description>
   Dark matter halo virial density contrasts based on the spherical collapse in a matter plus cosmological constant universe.
   </description>
   <deepCopy>
    <functionClass variables="sphericalCollapseSolverClustered_, sphericalCollapseSolverUnclustered_"/>
   </deepCopy>
   <stateStorable>
    <functionClass variables="sphericalCollapseSolverClustered_, sphericalCollapseSolverUnclustered_"/>
   </stateStorable>
  </virialDensityContrast>
  !!]
  type, extends(virialDensityContrastClass) :: virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy
     !!{RST
     A dark matter halo virial density contrast class based on spherical collapse in a matter plus cosmological constant universe.
     !!}
     private
     logical                                                                           :: tableInitialized                  =  .false., turnaroundInitialized              =  .false.
     integer                                                                           :: tablePointsPerOctave
     double precision                                                                  :: perturbationSmall
     logical                                                                           :: tableStore
     type            (enumerationCollisionlessMatterDarkEnergyFixedAtType      )              :: energyFixedAt
     class           (table1D                                           ), allocatable :: deltaVirialClustered                        , deltaVirialUnclustered                       , &
          &                                                                               turnaroundClustered                         , turnaroundUnclustered
     class           (cosmologyParametersClass                          ), pointer     :: cosmologyParameters_              => null()
     class           (cosmologyFunctionsClass                           ), pointer     :: cosmologyFunctions_               => null()
     class           (intergalacticMediumFilteringMassClass             ), pointer     :: intergalacticMediumFilteringMass_ => null()
     type            (sphericalCollapseSolverBaryonsDarkMatterDarkEnergy), pointer     :: sphericalCollapseSolverClustered_ => null(), sphericalCollapseSolverUnclustered_ => null()
   contains
     !![
     <methods docformat="rst">
       <method description="Tabulate spherical collapse virial density contrast." method="retabulate" />
       <method description="Tabulate spherical collapse turnaround radius." method="retabulateTurnaround" />
     </methods>
     !!]
     final     ::                                sphericalCollapseBrynsDrkMttrDrkEnrgyDestructor
     procedure :: densityContrast             => sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrast
     procedure :: densityContrastRateOfChange => sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrastRtChng
     procedure :: turnAroundOverVirialRadii   => sphericalCollapseBrynsDrkMttrDrkEnrgyTurnAroundOverVirialRadii
     procedure :: isMassDependent             => sphericalCollapseBrynsDrkMttrDrkEnrgyIsMassDependent
     procedure :: retabulate                  => sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulate
     procedure :: retabulateTurnaround        => sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulateTurnaround
  end type virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy

  interface virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy
     !!{RST
     Constructors for the :galacticus-class:`virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy` dark matter halo virial density contrast class.
     !!}
     module procedure sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorParameters
     module procedure sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorInternal
  end interface virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy

contains

  function sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy` dark matter halo virial density contrast class that takes a parameter set as input.
    !!}
    use :: Input_Parameters          , only : inputParameter                                , inputParameters
    use :: Spherical_Collapse_Solvers, only : enumerationCollisionlessMatterDarkEnergyFixedAtEncode
    implicit none
    type   (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy)                :: self
    type   (inputParameters                                           ), intent(inout) :: parameters
    class  (cosmologyParametersClass                                  ), pointer       :: cosmologyParameters_
    class  (cosmologyFunctionsClass                                   ), pointer       :: cosmologyFunctions_
    class  (intergalacticMediumFilteringMassClass                     ), pointer       :: intergalacticMediumFilteringMass_
    logical                                                                            :: tableStore
    type   (varying_string                                            )                :: energyFixedAt
    integer                                                                            :: tablePointsPerOctave
    double precision                                                                   :: perturbationSmall

    !![
    <inputParameter docformat="rst">
      <name>tableStore</name>
      <source>parameters</source>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, store/restore the tabulated solution to/from file when possible.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>energyFixedAt</name>
      <defaultValue>var_str('turnaround')</defaultValue>
      <description>
      Selects the epoch at which the energy of a spherical top hat perturbation in a dark energy cosmology should be "fixed" for the purposes of computing virial density contrasts. (See the discussion in :cite:author:`percival_cosmological_2005` :cite:year:`percival_cosmological_2005`; Section 8.)
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tablePointsPerOctave</name>
      <source>parameters</source>
      <defaultValue>300</defaultValue>
      <description>
      The number of points per octave of time at which to tabulate solutions.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>perturbationSmall</name>
      <source>parameters</source>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The largest initial perturbation considered to be sufficiently small. Larger initial perturbations will trigger an error.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"              name="cosmologyParameters_"              source="parameters"/>
    <objectBuilder class="cosmologyFunctions"               name="cosmologyFunctions_"               source="parameters"/>
    <objectBuilder class="intergalacticMediumFilteringMass" name="intergalacticMediumFilteringMass_" source="parameters"/>
    !!]
    self=virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy(tableStore,tablePointsPerOctave,enumerationCollisionlessMatterDarkEnergyFixedAtEncode(char(energyFixedAt),includesPrefix=.false.),perturbationSmall,cosmologyParameters_,cosmologyFunctions_,intergalacticMediumFilteringMass_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"             />
    <objectDestructor name="cosmologyFunctions_"              />
    <objectDestructor name="intergalacticMediumFilteringMass_"/>
    !!]
    return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorParameters

  function sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorInternal(tableStore,tablePointsPerOctave,energyFixedAt,perturbationSmall,cosmologyParameters_,cosmologyFunctions_,intergalacticMediumFilteringMass_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy` dark matter halo virial density contrast class.
    !!}
    implicit none
    type   (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy)                        :: self
    class  (cosmologyParametersClass                                  ), intent(in   ), target :: cosmologyParameters_
    class  (cosmologyFunctionsClass                                   ), intent(in   ), target :: cosmologyFunctions_
    class  (intergalacticMediumFilteringMassClass                     ), intent(in   ), target :: intergalacticMediumFilteringMass_
    type   (enumerationCollisionlessMatterDarkEnergyFixedAtType              ), intent(in   )         :: energyFixedAt
    double precision                                                  , intent(in   )         :: perturbationSmall
    logical                                                            , intent(in   )         :: tableStore
    integer                                                            , intent(in   )         :: tablePointsPerOctave
    !![
    <constructorAssign variables="tableStore, tablePointsPerOctave, energyFixedAt, perturbationSmall, *cosmologyParameters_, *cosmologyFunctions_, *intergalacticMediumFilteringMass_"/>
    !!]

    self%tableInitialized=.false.
    allocate(self%sphericalCollapseSolverClustered_  )
    allocate(self%sphericalCollapseSolverUnclustered_)
    !![
    <referenceConstruct isResult="yes" owner="self" object="sphericalCollapseSolverClustered_"   constructor="sphericalCollapseSolverBaryonsDarkMatterDarkEnergy(.true. ,self%tablePointsPerOctave,self%energyFixedAt,self%perturbationSmall,self%cosmologyParameters_,self%cosmologyFunctions_)"/>
    <referenceConstruct isResult="yes" owner="self" object="sphericalCollapseSolverUnclustered_" constructor="sphericalCollapseSolverBaryonsDarkMatterDarkEnergy(.false.,self%tablePointsPerOctave,self%energyFixedAt,self%perturbationSmall,self%cosmologyParameters_,self%cosmologyFunctions_)"/>
    !!]
    return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyConstructorInternal

  subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy` dark matter halo virial density contrast class.
    !!}
    implicit none
    type (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout) :: self

    if (self%tableInitialized) then
       call self%deltaVirialClustered  %destroy()
       call self%deltaVirialUnclustered%destroy()
       deallocate(self%deltaVirialClustered  )
       deallocate(self%deltaVirialUnclustered)
    end if
    if (self%turnaroundInitialized) then
       call self%turnaroundClustered  %destroy()
       call self%turnaroundUnclustered%destroy()
       deallocate(self%turnaroundClustered  )
       deallocate(self%turnaroundUnclustered)
    end if
    !![
    <objectDestructor name="self%cosmologyParameters_"               />
    <objectDestructor name="self%cosmologyFunctions_"                />
    <objectDestructor name="self%intergalacticMediumFilteringMass_"  />
    <objectDestructor name="self%sphericalCollapseSolverClustered_"  />
    <objectDestructor name="self%sphericalCollapseSolverUnclustered_"/>
    !!]
    return
  end subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyDestructor

  subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulate(self,time)
    !!{RST
    Recompute the look-up tables for virial density contrast.
    !!}
    implicit none
    class           (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout) :: self
    double precision                                                            , intent(in   ) :: time
    logical                                                                                     :: remakeTable

    ! Check if we need to recompute our table.
    if (self%tableInitialized) then
       ! Test the request against the tabulations' own bounds - see the critical overdensity variant of this class for why a
       ! copy of them is not kept here.
       remakeTable=(                                                                &
            &        time < self%deltaVirialClustered  %x(+1)&
            &       .or.                                                            &
            &        time > self%deltaVirialClustered  %x(-1)&
            &       .or.                                                            &
            &        time < self%deltaVirialUnclustered%x(+1)&
            &       .or.                                                            &
            &        time > self%deltaVirialUnclustered%x(-1)&
            &      )
    else
       remakeTable=.true.
    end if
    if (remakeTable) then
       call self%sphericalCollapseSolverUnclustered_%virialDensityContrast(time,self%tableStore,self%deltaVirialUnclustered)
       call self%sphericalCollapseSolverClustered_  %virialDensityContrast(time,self%tableStore,self%deltaVirialClustered  )
       self%tableInitialized=.true.
    end if
    return
  end subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulate

  double precision function sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrast(self,mass,time,expansionFactor,collapsing)
    !!{RST
    Return the virial density contrast at the given epoch, based spherical collapse in a matter plus cosmological constant universe.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout)           :: self
    double precision                                                            , intent(in   )           :: mass
    double precision                                                            , intent(in   ), optional :: time      , expansionFactor
    logical                                                                     , intent(in   ), optional :: collapsing
    double precision                                                                                      :: time_     , interpolator

    ! Determine cosmological time.
    call self%cosmologyFunctions_%epochValidate(time,expansionFactor,collapsing,timeOut=time_)
    ! Remake the table if necessary.
    call self%retabulate(time_)
    ! Construct an interpolation between the cases where baryons are clustered and unclustered. We use the same factor that
    ! appears in the suppression of baryonic accretion as a reasonable measure.
    interpolator=self%intergalacticMediumFilteringMass_%fractionBaryons(mass,time_)
    ! Interpolate the virial density contrast between the clustered and unclustered baryons case.
    sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrast=+self%deltaVirialClustered  %interpolate(time_)*       interpolator  &
         &                                               +self%deltaVirialUnclustered%interpolate(time_)*(1.0d0-interpolator)
    return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrast

  double precision function sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrastRtChng(self,mass,time,expansionFactor,collapsing)
    !!{RST
    Return the virial density contrast at the given epoch, based spherical collapse in a matter plus cosmological constant universe.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout)           :: self
    double precision                                                            , intent(in   )           :: mass
    double precision                                                            , intent(in   ), optional :: time                    , expansionFactor
    logical                                                                     , intent(in   ), optional :: collapsing
    double precision                                                                                      :: time_                   , interpolator   , &
         &                                                                                                   interpolatorRateOfChange

    ! Determine cosmological time.
    call self%cosmologyFunctions_%epochValidate(time,expansionFactor,collapsing,timeOut=time_)
    ! Remake the table if necessary.
    call self%retabulate(time_)
    ! Construct an interpolation between the cases where baryons are clustered and unclustered. We use the same factor that
    ! appears in the suppression of baryonic accretion as a reasonable measure.
    interpolator            =self%intergalacticMediumFilteringMass_%fractionBaryons            (mass,time_)
    interpolatorRateOfChange=self%intergalacticMediumFilteringMass_%fractionBaryonsRateOfChange(mass,time_)
    ! Interpolate the virial density contrast rate of change between the clustered and unclustered baryons case.
    sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrastRtChng=+  self%deltaVirialClustered  %interpolateGradient(time_)*       interpolator              &
         &                                                     +  self%deltaVirialUnclustered%interpolateGradient(time_)*(1.0d0-interpolator            ) &
         &                                                     +(                                                                                         &
         &                                                       +self%deltaVirialClustered  %interpolate        (time_)                                  &
         &                                                       -self%deltaVirialUnclustered%interpolate        (time_)                                  &
         &                                                      )                                                                                         &
         &                                                     *                                                                interpolatorRateOfChange
   return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyDensityContrastRtChng

  subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulateTurnaround(self,time)
    !!{RST
    Recompute the look-up tables for virial density contrast.
    !!}
    implicit none
    class           (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout) :: self
    double precision                                                            , intent(in   ) :: time
    logical                                                                                     :: remakeTable

    ! Check if we need to recompute our table.
    if (self%turnaroundInitialized) then
       remakeTable=(                                                                &
            &        time < self%turnaroundClustered  %x(+1)&
            &       .or.                                                            &
            &        time > self%turnaroundClustered  %x(-1)&
            &       .or.                                                            &
            &        time < self%turnaroundUnclustered%x(+1)&
            &       .or.                                                            &
            &        time > self%turnaroundUnclustered%x(-1)&
            &      )
    else
       remakeTable=.true.
    end if
    if (remakeTable) then
       call self%sphericalCollapseSolverUnclustered_%radiusTurnaround(time,self%tableStore,self%turnaroundUnclustered)
       call self%sphericalCollapseSolverClustered_  %radiusTurnaround(time,self%tableStore,self%turnaroundClustered  )
       self%turnaroundInitialized=.true.
    end if
    return
  end subroutine sphericalCollapseBrynsDrkMttrDrkEnrgyRetabulateTurnaround

  double precision function sphericalCollapseBrynsDrkMttrDrkEnrgyTurnAroundOverVirialRadii(self,mass,time,expansionFactor,collapsing)
    !!{RST
    Return the ratio of turnaround and virial radii at the given epoch, based spherical collapse in a matter plus cosmological constant universe.
    !!}
    use :: Error, only : Error_Report
    implicit none
    class           (virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout)           :: self
    double precision                                                            , intent(in   )           :: mass
    double precision                                                            , intent(in   ), optional :: time      , expansionFactor
    logical                                                                     , intent(in   ), optional :: collapsing
    double precision                                                                                      :: time_      , interpolator

    ! Determine cosmological time.
    call self%cosmologyFunctions_%epochValidate(time,expansionFactor,collapsing,timeOut=time_)
    ! Remake the table if necessary.
    call self%retabulateTurnaround(time_)
    ! Construct an interpolation between the cases where baryons are clustered and unclustered. We use the same factor that
    ! appears in the suppression of baryonic accretion as a reasonable measure.
    interpolator=self%intergalacticMediumFilteringMass_%fractionBaryons(mass,time_)
    ! Interpolate the virial density contrast between the clustered and unclustered baryons case.
    sphericalCollapseBrynsDrkMttrDrkEnrgyTurnAroundOverVirialRadii=+self%turnaroundClustered  %interpolate(time_)*       interpolator  &
         &                                                         +self%turnaroundUnclustered%interpolate(time_)*(1.0d0-interpolator)
    return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyTurnAroundOverVirialRadii

  logical function sphericalCollapseBrynsDrkMttrDrkEnrgyIsMassDependent(self)
    !!{RST
    Return whether the virial density contrast is mass dependent. It is, as it interpolates between the clustered and unclustered
    baryon solutions using the fraction of baryons accreted, which depends on halo mass.
    !!}
    implicit none
    class(virialDensityContrastSphericalCollapseBrynsDrkMttrDrkEnrgy), intent(inout) :: self
    !$GLC attributes unused :: self

    sphericalCollapseBrynsDrkMttrDrkEnrgyIsMassDependent=.true.
    return
  end function sphericalCollapseBrynsDrkMttrDrkEnrgyIsMassDependent
