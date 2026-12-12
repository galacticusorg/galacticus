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
  Implements attenuation of young stellar populations by the dust of their birth clouds.
  !!}

  !![
  <dustAttenuation name="dustAttenuationBirthCloud" docformat="rst">
   <description>
   Attenuation of stellar populations which remain embedded in the dense clouds from which they formed. Stars younger
   than ``timescale`` are attenuated by a screen of :math:`V`-band optical depth

   .. math::

      \tau_\mathrm{V} = \kappa_\mathrm{V} \, f_\mathrm{dust:metals} \, Z \, \Sigma_\mathrm{cloud},

   the column of dust through a birth cloud of gas surface density :math:`\Sigma_\mathrm{cloud}` (``densitySurfaceGas``)
   whose metallicity :math:`Z` is that of the gas of the component in which the stars formed. The :math:`V`-band
   extinction opacity per unit mass of dust, :math:`\kappa_\mathrm{V}`, and the dust-to-metals ratio,
   :math:`f_\mathrm{dust:metals}`, are supplied by a :galacticus-class:`dustPropertiesClass` object---normally the same
   one which sets the dust content of the diffuse interstellar medium. Stars older than ``timescale`` are not
   attenuated at all by this class. This is the birth cloud term of the :cite:t:`charlot_simple_2000` model.

   The default column, :math:`\Sigma_\mathrm{cloud} \approx 22.8\,M_\odot\,\hbox{pc}^{-2}`, is the one for which a cloud of
   local interstellar medium metallicity has :math:`\tau_\mathrm{V}=1` with the default
   :galacticus-class:`dustPropertiesSimple`.

   Note that the optical depth depends only on the metallicity of the host component, not on its surface density: a
   birth cloud is a local structure, and its column is not set by the global structure of the galaxy.

   A parcel of emission whose age is unresolved spans all ages, and is therefore treated as old and left unattenuated
   rather than being attenuated as though it were entirely young. Emission from the central black hole is not
   surrounded by birth clouds, and is also left unattenuated. Combine this class with a
   :galacticus-class:`dustAttenuationScreenClass` through :galacticus-class:`dustAttenuationSequence` to obtain the
   full two-component model.

   The dust of a birth cloud includes that of the HII region embedded within it. Emission which already includes absorption
   by that dust---stellar light postprocessed by :galacticus-class:`stellarPopulationSpectraPostprocessorHIIRegionAbsorption`
   with a tabulated transmission, for example---must therefore count it as part of the optical depth of the birth cloud
   (by setting ``couplingBirthCloud``), with the same lifetime and extinction curve as given here, or the same dust is
   counted twice. :galacticus-class:`nodePropertyExtractorDustAttenuation` checks this.
   </description>
  </dustAttenuation>
  !!]
  type, extends(dustAttenuationClass) :: dustAttenuationBirthCloud
     !!{RST
     Attenuation of young stellar populations by their birth clouds.
     !!}
     private
     class           (dustExtinctionCurveClass), pointer :: dustExtinctionCurve_ => null()
     class           (dustPropertiesClass     ), pointer :: dustProperties_      => null()
     double precision                                    :: densitySurfaceGas             , timescale
   contains
     final     ::                         birthCloudDestructor
     procedure :: transmission         => birthCloudTransmission
     procedure :: request              => birthCloudRequest
     procedure :: birthCloudProperties => birthCloudBirthCloudProperties
  end type dustAttenuationBirthCloud

  interface dustAttenuationBirthCloud
     !!{RST
     Constructors for the :galacticus-class:`dustAttenuationBirthCloud` dust attenuation class.
     !!}
     module procedure birthCloudConstructorParameters
     module procedure birthCloudConstructorInternal
  end interface dustAttenuationBirthCloud

contains

  function birthCloudConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`dustAttenuationBirthCloud` dust attenuation class which takes a parameter
    set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (dustAttenuationBirthCloud)                :: self
    type            (inputParameters          ), intent(inout) :: parameters
    class           (dustExtinctionCurveClass ), pointer       :: dustExtinctionCurve_
    class           (dustPropertiesClass      ), pointer       :: dustProperties_
    double precision                                           :: densitySurfaceGas   , timescale

    !![
    <inputParameter docformat="rst">
      <name>densitySurfaceGas</name>
      <defaultValue>densitySurfaceGasDepthOpticalVUnitMilkyWay</defaultValue>
      <defaultSource>The column for which a cloud of local interstellar medium metallicity has unit :math:`V`-band optical depth with the default dust properties.</defaultSource>
      <description>
      The surface density of gas through a stellar birth cloud, in :math:`M_\odot\,\hbox{pc}^{-2}`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>timescale</name>
      <defaultValue>1.0d-2</defaultValue>
      <defaultSource>:cite:t:`charlot_simple_2000`</defaultSource>
      <description>
      The lifetime of a stellar birth cloud, in Gyr. Stellar populations younger than this are attenuated by their
      birth cloud; older populations are not.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="dustExtinctionCurve" name="dustExtinctionCurve_" source="parameters"/>
    <objectBuilder class="dustProperties"      name="dustProperties_"      source="parameters"/>
    !!]
    self=dustAttenuationBirthCloud(densitySurfaceGas,timescale,dustExtinctionCurve_,dustProperties_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="dustExtinctionCurve_"/>
    <objectDestructor name="dustProperties_"     />
    !!]
    return
  end function birthCloudConstructorParameters

  function birthCloudConstructorInternal(densitySurfaceGas,timescale,dustExtinctionCurve_,dustProperties_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`dustAttenuationBirthCloud` dust attenuation class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (dustAttenuationBirthCloud)                        :: self
    double precision                           , intent(in   )         :: densitySurfaceGas   , timescale
    class           (dustExtinctionCurveClass ), intent(in   ), target :: dustExtinctionCurve_
    class           (dustPropertiesClass      ), intent(in   ), target :: dustProperties_
    !![
    <constructorAssign variables="densitySurfaceGas, timescale, *dustExtinctionCurve_, *dustProperties_"/>
    !!]

    if (self%densitySurfaceGas < 0.0d0) call Error_Report('`densitySurfaceGas` must be non-negative'//{introspection:location})
    return
  end function birthCloudConstructorInternal

  subroutine birthCloudDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`dustAttenuationBirthCloud` dust attenuation class.
    !!}
    implicit none
    type(dustAttenuationBirthCloud), intent(inout) :: self

    !![
    <objectDestructor name="self%dustExtinctionCurve_"/>
    <objectDestructor name="self%dustProperties_"     />
    !!]
    return
  end subroutine birthCloudDestructor

  function birthCloudTransmission(self,node,descriptors,inclination) result(transmission)
    !!{RST
    Return the transmission through the dust of a stellar birth cloud.
    !!}
    use :: Galactic_Structure_Options      , only : componentTypeBlackHole, componentTypeMax, componentTypeMin
    use :: Numerical_Constants_Astronomical, only : massSolar             , parsec
    use :: Numerical_Constants_Prefixes    , only : hecto                 , kilo
    implicit none
    class           (dustAttenuationBirthCloud), intent(inout)                                               :: self
    type            (treeNode                 ), intent(inout), target                                       :: node
    type            (emissionDescriptor       ), intent(in   ), dimension(:                                ) :: descriptors
    double precision                           , intent(in   ), optional                                     :: inclination
    double precision                                          , dimension(size(descriptors)                ) :: transmission
    double precision                                          , dimension(componentTypeMin:componentTypeMax) :: depthOpticalV
    logical                                                   , dimension(componentTypeMin:componentTypeMax) :: computed
    integer                                                                                                  :: i            , indexComponent
    double precision                                                                                         :: massGas      , radius        , &
         &                                                                                                      metallicity
    !$GLC attributes unused :: inclination

    computed=.false.
    do i=1,size(descriptors)
       ! Populations older than the birth cloud lifetime have escaped their birth clouds. A parcel whose age is
       ! unresolved spans all ages and so falls here, and is left unattenuated.
       if (descriptors(i)%ageMaximum > self%timescale) then
          transmission(i)=1.0d0
          cycle
       end if
       ! Emission from the central black hole is not surrounded by birth clouds.
       if (descriptors(i)%componentType == componentTypeBlackHole) then
          transmission(i)=1.0d0
          cycle
       end if
       indexComponent=descriptors(i)%componentType%ID
       if (.not.computed(indexComponent)) then
          call componentGasProperties(node,descriptors(i)%componentType,massGas,radius,metallicity)
          ! The column of the cloud is converted from M☉/pc² to g/cm², the units of the opacity.
          depthOpticalV(indexComponent)=+self%dustProperties_%opacityExtinctionV(                                 ) &
               &                        *self%dustProperties_%dustToMetalsRatio (node,descriptors(i)%componentType) &
               &                        *metallicity                                                                &
               &                        *self                %densitySurfaceGas                                     &
               &                        *massSolar                                                                  &
               &                        *kilo                                                                       &
               &                        /(                                                                          &
               &                          +parsec                                                                   &
               &                          *hecto                                                                    &
               &                         )**2
          computed     (indexComponent)=.true.
       end if
       transmission(i)=exp(                                                                          &
            &              -depthOpticalV(indexComponent)                                            &
            &              *self%dustExtinctionCurve_%attenuationRelative(descriptors(i)%wavelength) &
            &             )
    end do
    return
  end function birthCloudTransmission

  function birthCloudRequest(self) result(request)
    !!{RST
    Return a decomposition request splitting populations at the birth cloud lifetime.
    !!}
    implicit none
    type (decompositionRequest      )                :: request
    class(dustAttenuationBirthCloud ), intent(inout) :: self

    request%ageBoundaries    =[self%timescale]
    request%resolveComponents=.true.
    return
  end function birthCloudRequest

  logical function birthCloudBirthCloudProperties(self,timescale,descriptorExtinctionCurve) result(hasBirthClouds)
    !!{RST
    Return true, and the lifetime and the hashed descriptor of the extinction curve of the birth clouds.
    !!}
    implicit none
    class           (dustAttenuationBirthCloud), intent(inout) :: self
    double precision                           , intent(  out) :: timescale
    type            (varying_string           ), intent(  out) :: descriptorExtinctionCurve

    timescale                =self                     %timescale
    descriptorExtinctionCurve=self%dustExtinctionCurve_%hashedDescriptor()
    hasBirthClouds           =.true.
    return
  end function birthCloudBirthCloudProperties
