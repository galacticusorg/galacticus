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
  Implements a property extractor class for the SED of a component.
  !!}
  use :: Cosmology_Functions                   , only : cosmologyFunctionsClass
  use :: Galactic_Structure_Options            , only : enumerationComponentTypeType
  use :: Output_Times                          , only : outputTimesClass
  use :: Stellar_Population_Spectra            , only : stellarPopulationSpectraClass
  use :: Stellar_Population_Spectra_Postprocess, only : stellarPopulationSpectraPostprocessorClass
  use :: Star_Formation_Histories              , only : starFormationHistoryClass
  use :: Stellar_Luminosities_Structure        , only : enumerationFrameType

  type :: sedTemplate
     !!{RST
     Type used to store SED templates.
     !!}
     private
     integer         (c_size_t)                                  :: countWavelengths=-1_c_size_t
     double precision          , allocatable, dimension(:      ) :: wavelength
     double precision          , allocatable, dimension(:,:,:,:) :: sed
  end type sedTemplate
     
  !![
  <nodePropertyExtractor name="nodePropertyExtractorSED" docformat="rst">
    <description>
    A property extractor that returns the spectral energy distribution (SED) of a galaxy component (disk, spheroid, or total) at a
    grid of wavelengths, computed by convolving the star formation history with stellar population spectral templates. Parameters
    include ``component`` (the galaxy component), ``frame`` (``rest`` or ``observed``), ``wavelengthMinimum`` and
    ``wavelengthMaximum`` (in Å), ``resolution`` (:math:`\lambda/\Delta\lambda`; negative for full template resolution), and
    ``toleranceRelative`` for the spectral integration. The SED is returned as a 2D array over wavelength and output time.

    If the stellar population spectra are tabulated in :math:`[\alpha/\mathrm{Fe}]` (see
    :galacticus-class:`stellarPopulationSpectraFile`), templates are computed at each tabulated :math:`[\alpha/\mathrm{Fe}]`, and
    the stars formed in each bin of the star formation history are given the spectrum interpolated linearly to the
    mass-weighted mean :math:`[\alpha/\mathrm{Fe}]` of that bin (clamped to the tabulated range), which requires that the star
    formation history class tracks :math:`[\alpha/\mathrm{Fe}]` (see, for example,
    :galacticus-class:`starFormationHistoryAdaptive`). As spectra are linear in the tabulated luminosity and are interpolated
    linearly in :math:`[\alpha/\mathrm{Fe}]`, this is exact if all of the stars in a bin fall within one interval of the
    tabulation. If the history does not track :math:`[\alpha/\mathrm{Fe}]`, :math:`[\alpha/\mathrm{Fe}]=0` is used for all
    stars, and a warning is given. Each bin of the history counts as an evaluation, of known mass, in the statistics of
    :math:`[\alpha/\mathrm{Fe}]` beyond the tabulated range which are reported at the end of the run (see
    :galacticus-class:`stellarPopulationSpectraFile`).
    </description>
   <stateStorable>
    <!-- Not stored: templates - templates built on demand, and each records whether it has been built, so a restored object
         rebuilds them when needed. -->
    <exclude variables="templates"/>
   </stateStorable>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorSED
     !!{RST
     A property extractor class for the SED of a component.
     !!}
     private
     class           (stellarPopulationSpectraClass             ), pointer                   :: stellarPopulationSpectra_              => null()
     class           (stellarPopulationSpectraPostprocessorClass), pointer                   :: stellarPopulationSpectraPostprocessor_ => null()
     class           (starFormationHistoryClass                 ), pointer                   :: starFormationHistory_                  => null()
     class           (outputTimesClass                          ), pointer                   :: outputTimes_                           => null()
     class           (cosmologyFunctionsClass                   ), pointer                   :: cosmologyFunctions_                    => null()
     type            (enumerationComponentTypeType              )                            :: component
     type            (varying_string                            )                            :: parametersGroupPath
     integer                                                                                 :: countWavelengths
     double precision                                            , allocatable, dimension(:) :: wavelengths_                                    , metallicityBoundaries
     type            (sedTemplate                               ), allocatable, dimension(:) :: templates
     double precision                                                                        :: metallicityPopulationMinimum                    , metallicityPopulationMaximum, &
          &                                                                                     wavelengthMinimum                               , wavelengthMaximum           , &
          &                                                                                     agePopulationMaximum                            , resolution                  , &
          &                                                                                     factorWavelength                                , toleranceRelative
     integer                                                                                 :: abundanceIndex
     type            (enumerationFrameType                      )                            :: frame
     ! Set once an age boundary requested by a dust model has been found to fall inside a star formation history bin,
     ! so that the resulting warning is issued once per object rather than once per node.
     logical                                                                                 :: warnedAgeBoundary                      =.false.
     ! The tabulation of [α/Fe] of the stellar population spectra. Templates are computed at each tabulated value. (Subclasses
     ! which do not use stellar population spectra have a single, zero, value.)
     integer                                                                                 :: alphaToIronCount                       =1
     double precision                                            , allocatable, dimension(:) :: alphaToIron_
     ! Set once it has been reported that [α/Fe] is not tracked by the star formation history.
     logical                                                                                 :: warnedAlphaToIron                      =.false.
   contains
     !![
     <methods docformat="rst">
       <method description="Return the index of the template SEDs to use."                                                                                       method="indexTemplateTime"         />
       <method description="Return the index of the template SEDs to use."                                                                                       method="indexTemplateNode"         />
       <method description="Compute the mean luminosity of the stellar population in the given bin of the star formation history."                               method="luminosityMean"            />
       <method description="Return the spectral luminosity (per unit mass of stars formed) of a population of given abundances and age at the given wavelength." method="luminositySpectral"        />
       <method description="Return a hashed descriptor of the object which incorporates the time and metallicity binning of the star formation history."         method="historyHashedDescriptor"   />
       <method description="Return an array of the wavelengths at which the SED is computed."                                                                    method="wavelengths"               />
       <method description="Return true if the SED is computed in the rest frame."                                                                               method="isRestFrame"               />
       <method description="Return the range of wavelengths requested for the SED."                                                                              method="wavelengthRange"           />
       <method description="Return true if a redshift-independent template SED can be used with the redshift-dependent postprocessing applied separately."       method="isRedshiftSeparable"       />
       <method description="Return the SED computed with only the redshift-independent factor of its postprocessing applied."                                    method="extractRedshiftIndependent"/>
       <method description="Return the redshift-dependent factor of the postprocessing of the SED."                                                              method="multiplierRedshift"        />
       <method description="Return the SED, optionally computed with only the redshift-independent factor of its postprocessing applied."                        method="extractSED"                />
       <method description="Return the masses formed in each bin of the star formation history, divided between the tabulated values of [α/Fe]."               method="massesAlphaToIron"           />
       <method description="Return the [α/Fe] assumed for all stars if the star formation history does not track [α/Fe]."                                        method="alphaToIronUntracked"        />
     </methods>
     !!]
     final     ::                               sedDestructor
     procedure :: historyHashedDescriptor    => sedHistoryHashedDescriptor
     procedure :: wavelengths                => sedWavelengths
     procedure :: columnDescriptions         => sedColumnDescriptions
     procedure :: size                       => sedSize
     procedure :: elementCount               => sedElementCount
     procedure :: extract                    => sedExtract
     procedure :: names                      => sedNames
     procedure :: descriptions               => sedDescriptions
     procedure :: unitsInSI                  => sedUnitsInSI
     procedure :: luminosityMean             => sedLuminosityMean
     procedure :: luminositySpectral         => sedLuminositySpectral
     procedure :: indexTemplateTime          => sedIndexTemplateTime
     procedure :: indexTemplateNode          => sedIndexTemplateNode
     procedure :: units                      => sedUnits
     procedure :: supportsAttenuation        => sedSupportsAttenuation
     procedure :: decompose                  => sedDecompose
     procedure :: hiiRegionDustCoupling      => sedHIIRegionDustCoupling
     procedure :: isRestFrame                => sedIsRestFrame
     procedure :: wavelengthRange            => sedWavelengthRange
     procedure :: isRedshiftSeparable        => sedIsRedshiftSeparable
     procedure :: extractRedshiftIndependent => sedExtractRedshiftIndependent
     procedure :: multiplierRedshift         => sedMultiplierRedshift
     procedure :: extractSED                 => sedExtractSED
     procedure :: massesAlphaToIron          => sedMassesAlphaToIron
     procedure :: alphaToIronUntracked       => sedAlphaToIronUntracked
  end type nodePropertyExtractorSED
  
  interface nodePropertyExtractorSED
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorSED` property extractor class.
     !!}
     module procedure sedConstructorParameters
     module procedure sedConstructorInternal
  end interface nodePropertyExtractorSED
      
contains

  function sedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorSED` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters              , only : inputParameters
    use :: Galactic_Structure_Options    , only : enumerationComponentTypeEncode
    use :: Stellar_Luminosities_Structure, only : enumerationFrameEncode
    use :: IO_HDF5                       , only : hdf5Group
    implicit none
    type            (nodePropertyExtractorSED                  )                         :: self
    type            (inputParameters                           ), intent(inout), target  :: parameters
    class           (stellarPopulationSpectraClass             )               , pointer :: stellarPopulationSpectra_
    class           (stellarPopulationSpectraPostprocessorClass)               , pointer :: stellarPopulationSpectraPostprocessor_
    class           (starFormationHistoryClass                 )               , pointer :: starFormationHistory_
    class           (outputTimesClass                          )               , pointer :: outputTimes_
    class           (cosmologyFunctionsClass                   )               , pointer :: cosmologyFunctions_
    type            (hdf5Group                                 )                         :: parametersGroup
    type            (varying_string                            )                         :: component                             , frame
    double precision                                                                     :: wavelengthMinimum                     , wavelengthMaximum, &
         &                                                                                  resolution                            , toleranceRelative
    
    !![
    <inputParameter docformat="rst">
      <name>component</name>
      <source>parameters</source>
      <description>
      The component from which to extract star formation rate.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>frame</name>
      <source>parameters</source>
      <defaultValue>var_str('rest')</defaultValue>
      <description>
      The frame (``rest`` or ``observed``) for which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>wavelengthMinimum</name>
      <source>parameters</source>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The minimum wavelength at which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>wavelengthMaximum</name>
      <source>parameters</source>
      <defaultValue>huge(0.0d0)</defaultValue>
      <description>
      The maximum wavelength at which to compute the SED.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>resolution</name>
      <source>parameters</source>
      <defaultValue>-1.0d0</defaultValue>
      <description>
      The resolution, :math:`\lambda/\Delta\lambda`, at which to compute the SED. If a negative value is given the SED will be
      computed at the full resolution provided by the stellar population spectra class. In the observed frame the wavelengths of a
      full-resolution SED depend on the time, so it can be output only at output times: lightcone and trajectory output of an
      observed-frame SED require a positive resolution.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <source>parameters</source>
      <defaultValue>1.0d-3</defaultValue>
      <description>
      The relative tolerance used in integration over stellar population spectra.
      </description>
    </inputParameter>
    <objectBuilder class="stellarPopulationSpectraPostprocessor" name="stellarPopulationSpectraPostprocessor_" source="parameters"/>
    <objectBuilder class="stellarPopulationSpectra"              name="stellarPopulationSpectra_"              source="parameters"/>
    <objectBuilder class="starFormationHistory"                  name="starFormationHistory_"                  source="parameters"/>
    <objectBuilder class="outputTimes"                           name="outputTimes_"                           source="parameters"/>
    <objectBuilder class="cosmologyFunctions"                    name="cosmologyFunctions_"                    source="parameters"/>
    !!]
    self=nodePropertyExtractorSED(enumerationComponentTypeEncode(char(component),includesPrefix=.false.),enumerationFrameEncode(char(frame),includesPrefix=.false.),wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectra_,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_)
    parametersGroup=parameters%parametersGroup()
    self%parametersGroupPath=parametersGroup%pathTo(includeFileName=.false.)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="stellarPopulationSpectra_"             />
    <objectDestructor name="stellarPopulationSpectraPostprocessor_"/>
    <objectDestructor name="starFormationHistory_"                 />
    <objectDestructor name="outputTimes_"                          />
    <objectDestructor name="cosmologyFunctions_"                   />
    !!]
    return
  end function sedConstructorParameters

  function sedConstructorInternal(component,frame,wavelengthMinimum,wavelengthMaximum,resolution,toleranceRelative,stellarPopulationSpectra_,stellarPopulationSpectraPostprocessor_,starFormationHistory_,outputTimes_,cosmologyFunctions_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorSED` property extractor class.
    !!}
    use :: Atomic_Data                     , only : Abundance_Pattern_Lookup
    use :: Galactic_Structure_Options      , only : componentTypeDisk       , componentTypeSpheroid, componentTypeNuclearStarCluster
    use :: Error                           , only : Error_Report
    use :: Numerical_Constants_Astronomical, only : metallicitySolar
    implicit none
    type            (nodePropertyExtractorSED                  )                              :: self
    type            (enumerationComponentTypeType              ), intent(in   )               :: component
    type            (enumerationFrameType                      ), intent(in   )               :: frame
    class           (stellarPopulationSpectraClass             ), intent(in   ), target       :: stellarPopulationSpectra_
    class           (stellarPopulationSpectraPostprocessorClass), intent(in   ), target       :: stellarPopulationSpectraPostprocessor_
    class           (starFormationHistoryClass                 ), intent(in   ), target       :: starFormationHistory_
    class           (outputTimesClass                          ), intent(in   ), target       :: outputTimes_
    class           (cosmologyFunctionsClass                   ), intent(in   ), target       :: cosmologyFunctions_
    double precision                                            , intent(in   )               :: wavelengthMinimum                     , wavelengthMaximum, &
         &                                                                                       resolution                            , toleranceRelative
    double precision                                            , allocatable  , dimension(:) :: ages                                  , metallicities
    integer                                                                                   :: agesCount                             , metallicitiesCount
    !![
    <constructorAssign variables="component, frame, wavelengthMinimum, wavelengthMaximum, resolution, toleranceRelative, *stellarPopulationSpectra_, *stellarPopulationSpectraPostprocessor_, *starFormationHistory_, *outputTimes_, *cosmologyFunctions_"/>
    !!]
    
    if     (                                                                                                                          &
         &   component /= componentTypeDisk                                                                                           &
         &  .and.                                                                                                                     &
         &   component /= componentTypeSpheroid                                                                                       &
         &  .and.                                                                                                                     &
         &   component /= componentTypeNuclearStarCluster                                                                             &
         & ) call Error_Report("only 'disk', 'spheroid' and 'nuclearStarCluster' components are supported"//{introspection:location})
    call self%stellarPopulationSpectra_%wavelengths          (self%countWavelengths                   ,self%wavelengths_              )
    call self%stellarPopulationSpectra_%tabulation           (     agesCount       ,metallicitiesCount,     ages        ,metallicities)    
    call self%stellarPopulationSpectra_%tabulationAlphaToIron(self%alphaToIronCount                   ,self%alphaToIron_              )
    self%metallicityBoundaries       =self%starFormationHistory_%metallicityBoundaries()
    self%agePopulationMaximum        =ages         (agesCount         )
    self%metallicityPopulationMaximum=metallicities(metallicitiesCount)/metallicitySolar
    self%metallicityPopulationMinimum=metallicities(                 1)/metallicitySolar
    self%abundanceIndex              =Abundance_Pattern_Lookup(abundanceName="solar")
    self%parametersGroupPath         =""
    ! Compute the factor by which the minimum/maximum wavelength in a resolution element differ from the central wavelength.
    if (resolution > 0.0d0) self%factorWavelength=(1.0d0+sqrt(1.0d0+4.0d0*resolution**2))/2.0d0/resolution
    return
  end function sedConstructorInternal

  subroutine sedDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorSED` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorSED), intent(inout) :: self
    
    !![
    <objectDestructor name="self%stellarPopulationSpectra_"             />
    <objectDestructor name="self%stellarPopulationSpectraPostprocessor_"/>
    <objectDestructor name="self%starFormationHistory_"                 />
    <objectDestructor name="self%outputTimes_"                          />
    <objectDestructor name="self%cosmologyFunctions_"                   />
    !!]
    return
  end subroutine sedDestructor

  integer function sedElementCount(self,time)
    !!{RST
    Return the number of elements in the ``sed`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorSED), intent(inout) :: self
    double precision                          , intent(in   ) :: time
    !$GLC attributes unused :: time

    sedElementCount=1
    return
  end function sedElementCount

  function sedSize(self,time)
    !!{RST
    Return the number of array elements in the ``sed`` property extractors.
    !!}
    use :: Error                         , only : Error_Report
    use :: Stellar_Luminosities_Structure, only : frameRest   , frameObserved 
    implicit none
    integer         (c_size_t                )                              :: sedSize
    class           (nodePropertyExtractorSED), intent(inout)               :: self
    double precision                          , intent(in   )               :: time
    logical                                   , allocatable  , dimension(:) :: selection
    integer         (c_size_t                )                              :: indexTemplate  , countTemplates, &
         &                                                                     i
    double precision                                                        :: expansionFactor

    if (self%resolution < 0.0d0) then
       ! Full resolution, so the number of wavelengths is simply the total number available within the wavelength range.
       allocate(selection(self%countWavelengths))
       select case (self%frame%ID)
       case (frameRest    %ID)
          expansionFactor=1.0d0
          selection      =                                                             &
               &           self%wavelengths_                 >= self%wavelengthMinimum &
               &          .and.                                                        &
               &           self%wavelengths_                 <= self%wavelengthMaximum
       case (frameObserved%ID)
          expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
          selection      =                                                             &
               &           self%wavelengths_/expansionFactor >= self%wavelengthMinimum &
               &          .and.                                                        &
               &           self%wavelengths_/expansionFactor <= self%wavelengthMaximum
       case default
          expansionFactor=1.0d0
          sedSize        =0_c_size_t
          call Error_Report('unknown frame'//{introspection:location})
       end select
       sedSize      =count(selection)
       indexTemplate=self%indexTemplateTime(time,countTemplates)
       if (indexTemplate > 0) then
          if (.not.allocated(self%templates)) allocate(self%templates(countTemplates))
          if (self%templates(indexTemplate)%countWavelengths < 0_c_size_t) then
             self%templates(indexTemplate)%countWavelengths=sedSize
             allocate(self%templates(indexTemplate)%wavelength(sedSize))
             self%templates(indexTemplate)%wavelength=+pack(self%wavelengths_   ,mask=selection) &
                  &                                   /          expansionFactor
          end if
       end if
    else
       ! The number of wavelengths must be computed, or retrieved from a template.
       indexTemplate=self%indexTemplateTime(time,countTemplates)
       if (indexTemplate > 0) then
          ! A template can be used. If the result is already computed for this template, use it.
          if (.not.allocated(self%templates)) allocate(self%templates(countTemplates))
          if (self%templates(indexTemplate)%countWavelengths > -1_c_size_t) then
             sedSize=self%templates(indexTemplate)%countWavelengths
             return
          end if
       end if
       ! Compute the number of wavelengths.
       sedSize=int(log(self%wavelengthMaximum/self%wavelengthMinimum)/log(self%factorWavelength)/2.0d0)+1
       ! Store the result for future re-use if possible.
       if (indexTemplate > 0) then
          self%templates(indexTemplate)%countWavelengths=sedSize
          allocate(self%templates(indexTemplate)%wavelength(sedSize))
          self%templates(indexTemplate)%wavelength(1)=+self%wavelengthMinimum &
               &                                      *self%factorWavelength
          if (sedSize > 1_c_size_t) then
             do i=2_c_size_t,sedSize
                self%templates(indexTemplate)%wavelength(i)=+self%templates(indexTemplate)%wavelength      (i-1)    &
                     &                                      *self                         %factorWavelength     **2
             end do
          end if
       end if
    end if
    return
  end function sedSize

  function sedExtract(self,node,time,instance)
    !!{RST
    Implement a ``sed`` property extractor.
    !!}
    implicit none
    double precision                          , dimension(:,:), allocatable :: sedExtract
    class           (nodePropertyExtractorSED), intent(inout) , target      :: self
    type            (treeNode                ), intent(inout) , target      :: node
    double precision                          , intent(in   )               :: time
    type            (multiCounter            ), intent(inout) , optional    :: instance
    !$GLC attributes unused :: instance

    sedExtract=self%extractSED(node,time,redshiftIndependent=.false.)
    return
  end function sedExtract

  function sedExtractRedshiftIndependent(self,node,time) result(sed)
    !!{RST
    Return the SED computed with only the redshift-independent factor, :math:`M_\tau(\lambda,\tau)`, of its postprocessing
    applied. Multiplying the result by ``multiplierRedshift`` gives the SED. Where ``isRedshiftSeparable`` is true, this SED
    is computed from a single template which serves galaxies at all redshifts.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision                          , dimension(:,:), allocatable :: sed
    class           (nodePropertyExtractorSED), intent(inout) , target      :: self
    type            (treeNode                ), intent(inout) , target      :: node
    double precision                          , intent(in   )               :: time

    if (.not.self%stellarPopulationSpectraPostprocessor_%isSeparable()) call Error_Report('postprocessing of the SED is not separable'//{introspection:location})
    sed=self%extractSED(node,time,redshiftIndependent=.true.)
    return
  end function sedExtractRedshiftIndependent

  function sedExtractSED(self,node,time,redshiftIndependent) result(sed)
    !!{RST
    Return the SED, optionally (if ``redshiftIndependent`` is true) computed with only the redshift-independent factor of
    its postprocessing applied.
    !!}
    use :: Galacticus_Nodes          , only : nodeComponentDisk, nodeComponentSpheroid, nodeComponentNSC
    use :: Galactic_Structure_Options, only : componentTypeDisk, componentTypeSpheroid, componentTypeNuclearStarCluster
    use :: Histories                 , only : history
    implicit none
    double precision                          , dimension(:,:    )         , allocatable :: sed
    class           (nodePropertyExtractorSED), intent(inout)     , target               :: self
    type            (treeNode                ), intent(inout)     , target               :: node
    double precision                          , intent(in   )                            :: time
    logical                                   , intent(in   )                            :: redshiftIndependent
    class           (nodeComponentDisk       )                    , pointer              :: disk
    class           (nodeComponentSpheroid   )                    , pointer              :: spheroid
    class           (nodeComponentNSC        )                    , pointer              :: nuclearStarCluster
    double precision                          , dimension(:,:,:,:), pointer              :: sedTemplate_
    double precision                          , dimension(:,:,:,:), target , allocatable :: sedTemplate
    double precision                          , dimension(  :,:,:)         , allocatable :: masses
    type            (history                 )                                           :: starFormationHistory
    integer         (c_size_t                )                                           :: countTemplates      , indexTemplate
    integer                                                                              :: iWavelength

    allocate(sed(self%size(time),1))
    sed=0.0d0
    ! Get the relevant star formation history.
    select case (self%component%ID)
    case (componentTypeDisk               %ID)
       disk                 => node              %disk                ()
       starFormationHistory =  disk              %starFormationHistory()
    case (componentTypeSpheroid           %ID)
       spheroid             => node              %spheroid            ()
       starFormationHistory =  spheroid          %starFormationHistory()
     case (componentTypeNuclearStarCluster%ID)
       nuclearStarCluster   => node              %NSC                 ()
       starFormationHistory =  nuclearStarCluster%starFormationHistory()
    end select
    if (.not.starFormationHistory%exists()) return
    ! Get the index of the template to use.
    indexTemplate=self%indexTemplateNode(node,starFormationHistory,countTemplates,redshiftIndependent)
    if (indexTemplate > 0) then
       ! Stored templates can be used, so point to the relevant set.
       sedTemplate_ => self%templates(indexTemplate)%sed
    else
       ! Stored templates can not be used, get the templates for this specific case, and point to them.
       sedTemplate  =  self%luminosityMean(time,node,indexTemplate,starFormationHistory,redshiftIndependent=redshiftIndependent)
       sedTemplate_ => sedTemplate
    end if
    masses=self%massesAlphaToIron(node,starFormationHistory)
    do iWavelength=1,size(sed,dim=1)
       sed(iWavelength,1)=sum(sedTemplate_(iWavelength,:,:,:)*masses(:,:,:))
    end do
    return
  end function sedExtractSED

  function sedMassesAlphaToIron(self,node,starFormationHistory) result(masses)
    !!{RST
    Return the masses of stars formed in each bin (of time and metallicity) of ``starFormationHistory``, divided between the
    tabulated values of :math:`[\alpha/\mathrm{Fe}]` of the templates (the third index) such that summing the templates
    weighted by these masses interpolates them linearly to the mean :math:`[\alpha/\mathrm{Fe}]` of each bin. With no
    tabulation in :math:`[\alpha/\mathrm{Fe}]` this is simply the masses.
    !!}
    use :: Histories                                  , only : history
    use :: Stellar_Population_Alpha_To_Iron_Statistics, only : alphaToIronMassesDivide
    implicit none
    double precision                          , dimension(:,:,:), allocatable :: masses
    class           (nodePropertyExtractorSED), intent(inout)                 :: self
    type            (treeNode                ), intent(inout)                 :: node
    type            (history                 ), intent(in   )                 :: starFormationHistory
    double precision                          , dimension(:,:  ), allocatable :: massesTotal         , massesAlphaToIron

    massesTotal=self%starFormationHistory_%masses(node,starFormationHistory,allowTruncation=.false.)
    if (self%alphaToIronCount == 1) then
       allocate(masses(size(massesTotal,dim=1),size(massesTotal,dim=2),1))
       masses(:,:,1)=massesTotal
       return
    end if
    ! Get the sums of mass times [α/Fe]. If these are not tracked, a single [α/Fe] is assumed for all stars (see
    ! `alphaToIronUntracked`).
    if (self%starFormationHistory_%tracksAlphaToIron()) then
       massesAlphaToIron=self%starFormationHistory_%massesAlphaToIron(node,starFormationHistory,allowTruncation=.false.)
    else
       massesAlphaToIron=+massesTotal                         &
            &            *self%alphaToIronUntracked(node)
    end if
    masses=alphaToIronMassesDivide(massesTotal,massesAlphaToIron,self%alphaToIron_)
    return
  end function sedMassesAlphaToIron

  double precision function sedAlphaToIronUntracked(self,node) result(alphaToIron)
    !!{RST
    Return the :math:`[\alpha/\mathrm{Fe}]` assumed for all stars of ``node`` if the star formation history does not track
    :math:`[\alpha/\mathrm{Fe}]`. Here this is zero, and a warning is given (once).
    !!}
    use :: Display, only : displayMessage, verbosityLevelWarn
    implicit none
    class(nodePropertyExtractorSED), intent(inout) :: self
    type (treeNode                ), intent(inout) :: node
    !$GLC attributes unused :: node

    alphaToIron=0.0d0
    if (.not.self%warnedAlphaToIron) then
       self%warnedAlphaToIron=.true.
       call displayMessage('WARNING: the stellar population spectra are tabulated in [α/Fe], but the star formation history does not track [α/Fe] — [α/Fe]=0 is assumed for all stars; set [trackAlphaToIron]=true for the star formation history to use the [α/Fe] of each population',verbosityLevelWarn)
    end if
    return
  end function sedAlphaToIronUntracked

  subroutine sedNames(self,names,time)
    !!{RST
    Return the names of the ``sed`` properties.
    !!}
    use :: Galactic_Structure_Options, only : enumerationComponentTypeDecode
    implicit none
    class           (nodePropertyExtractorSED), intent(inout)                             :: self
    double precision                          , intent(in   ), optional                   :: time
    type            (varying_string          ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(1))
    names(1)=enumerationComponentTypeDecode(self%component,includePrefix=.false.)//"StellarSED:"//self%stellarPopulationSpectraPostprocessor_%objectType(short=.true.)
    return
  end subroutine sedNames

  subroutine sedDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``sed`` property.
    !!}
    use :: Galactic_Structure_Options, only : enumerationComponentTypeDecode
    implicit none
    class           (nodePropertyExtractorSED), intent(inout)                             :: self
    double precision                          , intent(in   ), optional                   :: time
    type            (varying_string          ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: time

    allocate(descriptions(1))
    descriptions(1)="Spectral energy density (SED), dL/dν for the "//enumerationComponentTypeDecode(self%component,includePrefix=.false.)//" [L☉ Hz⁻¹]."
    return
  end subroutine sedDescriptions

  function sedWavelengths(self,time)
    !!{RST
    Return wavelengths at which the SED is tabulated.
    !!}
    use :: Error                         , only : Error_Report
    use :: Stellar_Luminosities_Structure, only : frameRest   , frameObserved
    implicit none
    double precision                          , dimension(:) , allocatable :: sedWavelengths
    class           (nodePropertyExtractorSED), intent(inout)              :: self
    double precision                          , intent(in   )              :: time
    integer         (c_size_t                )                             :: i             , j              , &
         &                                                                    indexTemplate , countTemplates
    double precision                                                       :: wavelength    , expansionFactor

    allocate(sedWavelengths(self%size(time)))
    indexTemplate  =self%indexTemplateTime(time,countTemplates)
    j              =0
    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=0.0d0
       call Error_Report('unknown frame'//{introspection:location})
    end select
    do i=1,size(sedWavelengths)
       if (indexTemplate > 0) then
          ! Use wavelength from the pre-computed template.
          wavelength=self%templates(indexTemplate)%wavelength(i)
       else if (self%resolution < 0.0d0) then
          ! Full resolution SED.
          j=j+1
          do while (self%wavelengths_(j)/expansionFactor < self%wavelengthMinimum)
             j=j+1
          end do
          wavelength=self%wavelengths_(j)/expansionFactor
       else
          ! Finite resolution SED.
          if (i == 1) then
             wavelength=+self%wavelengthMinimum    &
                  &     *self%factorWavelength
          else
             wavelength=+     wavelength           &
                  &     *self%factorWavelength **2
          end if
       end if
       sedWavelengths(i)=wavelength
    end do
    return
  end function sedWavelengths

  subroutine sedColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``sed`` property.
    !!}
    use            :: Error                         , only : Error_Report
    use            :: Numerical_Comparison          , only : Values_Agree
    use            :: Numerical_Constants_Units     , only : metersToAngstroms
    use            :: Stellar_Luminosities_Structure, only : frameObserved
    use            :: Units_MetaData                , only : unitType
    use, intrinsic :: ISO_C_Binding                 , only : c_int
    implicit none
    class           (nodePropertyExtractorSED), intent(inout)                            :: self
    double precision                          , intent(in   ), optional                  :: time
    type            (varying_string          ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                          , intent(inout), dimension(:), allocatable :: values 
    type            (varying_string          ), intent(  out)                            :: valuesDescription
    type            (unitType                ), intent(  out)                            :: valuesUnits
    integer         (c_size_t                )                                           :: i                , indexOutput
    character       (len=18                  )                                           :: label
    
    ! At full resolution in the observed frame the SED is tabulated at those of the wavelengths of the stellar population spectra
    ! which, shifted to the observed frame, lie in the requested range. Both these wavelengths and their number therefore depend
    ! on the time. Where nodes are output at times other than an output time (as for lightcone and trajectory output) no single
    ! set of columns can describe every node, so this is reported as an error.
    if (self%frame == frameObserved .and. self%resolution < 0.0d0 .and. present(time)) then
       indexOutput=self%outputTimes_%index(time,findClosest=.true.)
       if (.not.Values_Agree(time,self%outputTimes_%time(indexOutput),relTol=1.0d-6))                                                     &
            & call Error_Report(                                                                                                          &
            &                   'an observed-frame SED at full resolution can be output only at an output time, as the wavelengths at '// &
            &                   'which it is tabulated depend on the time - for lightcone or trajectory output set a positive '        // &
            &                   '`resolution`'//{introspection:location}                                                                  &
            &                  )
    end if
    allocate(descriptions(self%size(time)))
    allocate(values      (self%size(time)))
    values=self%wavelengths(time)
    do i=1,size(descriptions)      
       write (label,'(a2,1x,e12.6,1x,a1)') "λ=",values(i),"Å"
       descriptions(i)=trim(label)
    end do
    valuesDescription=var_str('Wavelengths at which the SED is tabulated [in units of Å].')
    valuesUnits      =unitType(1.0d0/metersToAngstroms,"Angstroms","angstrom")
    return
  end subroutine sedColumnDescriptions

  function sedUnitsInSI(self,time)
    !!{RST
    Return the units of the ``sed`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    implicit none
    double precision                          , allocatable  , dimension(:) :: sedUnitsInSI
    class           (nodePropertyExtractorSED), intent(inout)               :: self
    double precision                          , intent(in   ), optional     :: time
    !$GLC attributes unused :: self, time

    allocate(sedUnitsInSI(1))
    sedUnitsInSI(1)=luminositySolar
    return
  end function sedUnitsInSI

  function SEDUnits(self,time) result(units)
    !!{RST
    Return the units of the SED properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                ), dimension(:), allocatable :: units
    class           (nodePropertyExtractorSED), intent(inout)             :: self
    double precision                          , intent(in   ), optional   :: time
    !$GLC attributes unused :: self, time

    allocate(units(1))
    units(1)=unitType(luminositySolar,description='L☉',quantity='solLum')
    return
  end function SEDUnits

  integer function sedIndexTemplateTime(self,time,countTemplates) result(indexTemplate)
    !!{RST
    Find the index of the template SEDs to use.
    !!}
    use :: Numerical_Comparison          , only : Values_Agree
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixed, starFormationHistoryAgesFixedPerOutput
    use :: Stellar_Luminosities_Structure, only : frameRest
    implicit none
    class           (nodePropertyExtractorSED), intent(inout) :: self
    double precision                          , intent(in   ) :: time
    integer         (c_size_t                ), intent(  out) :: countTemplates 
    integer         (c_size_t                )                :: indexOutput

    if      (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed         ) then
       ! Ages are fixed. A single template can be used if we are computing rest-frame SEDs, and postprocessing is redshift independent.
       if (self%frame == frameRest .and. .not.self%stellarPopulationSpectraPostprocessor_%isRedshiftDependent()) then
          indexTemplate =+1
          countTemplates=+1
       else
          indexTemplate =-1
          countTemplates=-1
       end if
    else if (self%starFormationHistory_%ageDistribution() ==starFormationHistoryAgesFixedPerOutput) then
       ! Check that the time is an output time.
       indexOutput=self%outputTimes_%index(time,findClosest=.true.)
       if (Values_Agree(time,self%outputTimes_%time(indexOutput),relTol=1.0d-6)) then
          ! The time corresponds to an output time - use a template.
          indexTemplate=int(indexOutput)
       else
          ! The time does not correspond to an output time - a template can not be used.
          indexTemplate=-1
       end if
       countTemplates=self%outputTimes_%count()
    else
       ! Templates can not be used.
       indexTemplate =-1
       countTemplates=-1
    end if
    return
  end function sedIndexTemplateTime

  function sedIndexTemplateNode(self,node,starFormationHistory,countTemplates,redshiftIndependent) result(indexTemplate)
    !!{RST
    Find the index of the template SEDs to use, and also compute the template. If ``redshiftIndependent`` is true the template
    is computed with only the redshift-independent factor of the postprocessing applied.

    Templates of both kinds share the same storage. This is safe because they never coexist with different contents: where
    the postprocessing is independent of redshift the two kinds of template are identical, while where it is dependent on
    redshift a template of the first kind can not be used with fixed ages. A template of the second kind is used only with
    fixed ages---with ages fixed per output the postprocessing is already evaluated at the redshift of the output.
    !!}
    use :: Display                       , only : displayMessage               , verbosityLevelWorking
    use :: Galacticus_Nodes              , only : nodeComponentBasic
    use :: Histories                     , only : history
    use :: ISO_Varying_String            , only : var_str
    use :: HDF5_Access                   , only : hdf5Access
    use :: IO_HDF5                       , only : hdf5File, hdf5Group
    use :: Output_HDF5                   , only : outputFile
    use :: Numerical_Comparison          , only : Values_Agree
    use :: File_Utilities                , only : File_Exists                  , File_Lock                             , File_Unlock, lockDescriptor, &
         &                                        Directory_Make               , File_Path
    use :: String_Handling               , only : operator(//)
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixed, starFormationHistoryAgesFixedPerOutput
    use :: Stellar_Luminosities_Structure, only : frameRest
    use :: Input_Paths                   , only : inputPath                    , pathTypeDataDynamic
    implicit none
    integer         (c_size_t                )                              :: indexTemplate
    class           (nodePropertyExtractorSED), intent(inout)               :: self
    type            (treeNode                ), intent(inout)               :: node
    type            (history                 ), intent(in   )               :: starFormationHistory
    integer         (c_size_t                ), intent(  out)               :: countTemplates 
    logical                                   , intent(in   ), optional     :: redshiftIndependent
    class           (nodeComponentBasic      ), pointer                     :: basic
    double precision                          , allocatable  , dimension(:) :: times               , wavelengths
    type            (hdf5Group               ), allocatable  , dimension(:) :: parametersGroups
    integer         (c_size_t                )                              :: indexOutput
    character       (len=16                  )                              :: label
    !![
    <optionalArgument name="redshiftIndependent" defaultsTo=".false." />
    !!]

    if      (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed         ) then
       ! Ages are fixed. A single template can be used if we are computing rest-frame SEDs, and postprocessing is redshift
       ! independent, or is separable and only its redshift-independent factor is to be applied.
       if     (                                                                          &
            &   self%frame == frameRest                                                  &
            &  .and.                                                                     &
            &   (                                                                        &
            &     .not.self%stellarPopulationSpectraPostprocessor_%isRedshiftDependent() &
            &    .or.                                                                    &
            &     (                                                                      &
            &           redshiftIndependent_                                             &
            &      .and.                                                                 &
            &           self%stellarPopulationSpectraPostprocessor_%isSeparable       () &
            &     )                                                                      &
            &   )                                                                        &
            & ) then
          indexTemplate =+1
          countTemplates=+1
       else
          indexTemplate =-1
          countTemplates=-1
       end if
    else if (redshiftIndependent_) then
       ! Templates with only the redshift-independent factor of the postprocessing applied are supported only for fixed ages.
       indexTemplate =-1
       countTemplates=-1
    else if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixedPerOutput) then
       ! Check that the node exists at at output time.
       basic       => node             %basic(                               )
       indexOutput =  self%outputTimes_%index(basic%time(),findClosest=.true.)
       if (Values_Agree(basic%time(),self%outputTimes_%time(indexOutput),relTol=1.0d-6)) then
          ! The time corresponds to an output time - use a template.
          indexTemplate=int(indexOutput)
       else
          ! The time does not correspond to an output time - a template can not be used.
          indexTemplate=-1
       end if
       countTemplates=self%outputTimes_%count()
    else
       ! Templates can not be used.
       indexTemplate =-1
       countTemplates=-1
    end if
    ! Return if a template can not be used.
    if (indexTemplate < 0) return
    ! Ensure that the templates have been built for this index.
    if (.not.allocated(self%templates)) allocate(self%templates(countTemplates))
    if (.not.allocated(self%templates(indexTemplate)%sed)) then
       coldPathScope: block
         type            (lockDescriptor          )                              :: fileLock
         type            (hdf5File                )                              :: file
         type            (varying_string          )                              :: fileName
         ! Construct the file name.
         fileName=inputPath(pathTypeDataDynamic)                                                               // &
              &        'stellarPopulations/'                                                                   // &
              &        self%objectType             (                                                          )// &
              &        '_'                                                                                     // &
              &        self%historyHashedDescriptor(node,indexOutput,starFormationHistory,redshiftIndependent_)// &
              &        '_'                                                                                     // &
              &        indexTemplate                                                                           // &
              &        '.hdf5'
         ! Store the file name used to the output file parameters group for this object.
         !$ call hdf5Access%set()
         if (self%parametersGroupPath /= "") then
            call outputFile%openGroupPath(char(self%parametersGroupPath),parametersGroups)
            call parametersGroups(size(parametersGroups))%writeAttribute(fileName,char(var_str('meta:sedMatrixFileName')//indexTemplate))
         end if
         !$ call hdf5Access%unset()
         ! Check if the templates can be retrieved from file.
         !! Always obtain the file lock before the hdf5Access lock to avoid deadlocks between OpenMP threads.
         call Directory_Make(File_Path(fileName))
         call File_Lock(fileName,fileLock,lockIsShared=.false.)
         if (File_Exists(fileName)) then
            !$ call hdf5Access%set()
            file=hdf5File(fileName)
            if (file%hasDataset('sedTemplate')) then
               if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed) then
                  call displayMessage("reading SED tabulation from file '"                                        //fileName//"'",verbosityLevelWorking)
               else
                  !$omp critical(gfortranInternalIO)
                  write (label,'(f12.8)') self%outputTimes_%time(indexOutput)
                  !$omp end critical(gfortranInternalIO)
                  call displayMessage("reading SED tabulation for time "//trim(adjustl(label))//" Gyr from file '"//fileName//"'",verbosityLevelWorking)
               end if
               call file%readDataset('sedTemplate',self%templates(indexTemplate)%sed)
            end if
            !$ call hdf5Access%unset()
         end if
         if (.not.allocated(self%templates(indexTemplate)%sed)) then
            basic                              => node%basic         (                                                                                                                             )
            self %templates(indexTemplate)%sed =  self%luminosityMean(basic%time(),node,indexTemplate,starFormationHistory,parallelize=.true.,times_=times,redshiftIndependent=redshiftIndependent_)
            ! Get the wavelengths of the template. (These are not stored with templates having only the redshift-independent
            ! factor of the postprocessing applied, as `size()` and `wavelengths()` do not use such templates.)
            wavelengths                        =  self%wavelengths   (basic%time()                                                                                                                 )
            if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed) then
               call displayMessage("storing SED tabulation to file '"                                        //fileName//"'",verbosityLevelWorking)
            else
               !$omp critical(gfortranInternalIO)
               write (label,'(f12.8)') self%outputTimes_%time(indexOutput)
               !$omp end critical(gfortranInternalIO)
               call displayMessage("storing SED tabulation for time "//trim(adjustl(label))//" Gyr to file '"//fileName//"'",verbosityLevelWorking)
            end if
            !$ call hdf5Access%set()
            file=hdf5File(fileName,overWrite=.false.,readOnly=.false.)
            call    file%writeDataset(self %templates            (indexTemplate)%sed       ,'sedTemplate','A matrix mapping star formation history to SED.'                        )
            call    file%writeDataset(      wavelengths                                    ,'wavelength' ,'The wavelengths at which the SED is tabulated [Å]'                      )
            call    file%writeDataset(self %metallicityBoundaries                          ,'metallicity','The metallicities at which the star formation history is tabulated [Z☉]')
            if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed) then
               call file%writeDataset(basic%time                 (             )    -times ,'ages'       ,'The ages at which the star formation history is tabulated [Gyr]'        )
            else
               call file%writeDataset(      times                                          ,'time'       ,'The times at which the star formation history is tabulated [Gyr]'       )
            end if
            !$ call hdf5Access%unset()
         end if
         call File_Unlock(fileLock)
       end block coldPathScope
    end if
    return
  end function sedIndexTemplateNode

  double precision function sedLuminosityMean(self,time,node,indexOutput,starFormationHistory,parallelize,times_,redshiftIndependent)
    !!{RST
    Compute the mean luminosity of the stellar population in each bin of the star formation history. If
    ``redshiftIndependent`` is true only the redshift-independent factor of the postprocessing is applied.
    !!}
    use :: Abundances_Structure          , only : abundances                   , metallicityTypeLinearByMassSolar     , adjustElementsReset
    use :: Display                       , only : displayIndent                , displayUnindent                      , displayCounter     , displayCounterClear, &
         &                                        verbosityLevelWorking        , displayMessage
    use :: Error                         , only : Error_Report                 , errorStatusSuccess
    use :: Histories                     , only : history
    use :: Numerical_Integration         , only : integrator
    use :: Numerical_Constants_Prefixes  , only : siFormat
    use :: Multi_Counters                , only : multiCounter
    use :: Locks                         , only : ompLock
    use :: Stellar_Luminosities_Structure, only : frameRest                    , frameObserved
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixed, starFormationHistoryAgesFixedPerOutput
    use :: Timers                        , only : timer
    implicit none
    double precision                                            , dimension(:,:,:,:)                          , allocatable :: sedLuminosityMean
    class           (nodePropertyExtractorSED                  ), intent(inout)                                             :: self
    double precision                                            , intent(in   )                                             :: time
    type            (treeNode                                  ), intent(inout)                                             :: node
    integer         (c_size_t                                  ), intent(in   )                                             :: indexOutput
    type            (history                                   ), intent(in   )                                             :: starFormationHistory
    logical                                                     , intent(in   )   , optional                                :: parallelize                           , redshiftIndependent
    double precision                                            , intent(  out)   , optional, dimension(:    ), allocatable :: times_
    class           (stellarPopulationSpectraClass             ), pointer         , save                                    :: stellarPopulationSpectra_
    class           (stellarPopulationSpectraPostprocessorClass), pointer         , save                                    :: stellarPopulationSpectraPostprocessor_
    class           (cosmologyFunctionsClass                   ), pointer         , save                                    :: cosmologyFunctions_
    type            (integrator                                ), allocatable     , save                                    :: integratorTime                        , integratorMetallicity, &
         &                                                                                                                     integratorWavelength
    integer         (c_size_t                                  )                            , dimension(:    ), allocatable :: jWavelength
    double precision                                                                        , dimension(:    ), allocatable :: wavelengthMinima                      , wavelengthMaxima     , &
         &                                                                                                                     times
    double precision                                                                        , dimension(  :,:), allocatable :: masses
    integer         (c_size_t                                  )                                                            :: iWavelength                           , iTime                , &
         &                                                                                                                     iMetallicity                          , kWavelength          , &
         &                                                                                                                     counter                               , counterMaximum       , &
         &                                                                                                                     iterator                              , iAlphaToIron
    double precision                                                                                                        :: metallicityMinimum                    , metallicityMaximum   , &
         &                                                                                                                     expansionFactor                       , timeStart
    double precision                                                              , save                                    :: timeMinimum                           , timeMaximum          , &
         &                                                                                                                     wavelength                            , wavelengthMinimum    , &
         &                                                                                                                     wavelengthMaximum                     , age                  , &
         &                                                                                                                     redshift                              , alphaToIron
    double precision                                                              , save                                    :: multiplierHoisted
    logical                                                                       , save                                    :: multiplierIsHoisted
    type            (abundances                                )                  , save                                    :: abundancesStellar
    integer                                                                       , save                                    :: status
    character       (len=12                                    )                                                            :: label
    type            (multiCounter                              )                                                            :: state
    type            (ompLock                                   )                                                            :: stateLock
    type            (timer                                     )                                                            :: timer_
    !$omp threadprivate(stellarPopulationSpectra_,stellarPopulationSpectraPostprocessor_,cosmologyFunctions_,integratorTime,integratorWavelength,integratorMetallicity,abundancesStellar,wavelength,wavelengthMinimum,wavelengthMaximum,timeMinimum,timeMaximum,age,redshift,alphaToIron,multiplierHoisted,multiplierIsHoisted,status)
    !$GLC attributes initialized :: masses
    !![
    <optionalArgument name="parallelize"         defaultsTo=".false." />
    <optionalArgument name="redshiftIndependent" defaultsTo=".false." />
    !!]

    ! Request the times using whichever of `indexOutput` and `node` applies to the star formation history class in use - the base
    ! class permits only one of the two to be given. Where ages are fixed per output the tabulation is a function of the output
    ! alone, while otherwise it must be read from the history of this node.
    if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixedPerOutput) then
       times =self%starFormationHistory_%times (indexOutput=indexOutput                                          ,allowTruncation=.false.,timeStart=timeStart)
    else
       times =self%starFormationHistory_%times (node       =node       ,starFormationHistory=starFormationHistory,allowTruncation=.false.,timeStart=timeStart)
    end if
    masses=self%starFormationHistory_%masses(node=node,starFormationHistory=starFormationHistory,allowTruncation=.false.)
    ! Each column of the masses must correspond to one metallicity bin. (This is not the case for star formation history classes,
    ! such as "inSitu", which store more than one history.)
    if (size(masses,dim=2) /= size(self%metallicityBoundaries)) call Error_Report('the number of columns in the star formation history does not match the number of metallicity bins - the star formation history class may not be supported'//{introspection:location})
    if (present(times_)) times_=times
    allocate(sedLuminosityMean(self%size(time),size(masses,dim=1),size(masses,dim=2),self%alphaToIronCount))
    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=0.0d0
       call Error_Report('unknown frame'//{introspection:location})
    end select
    if (self%resolution < 0.0d0) then
       allocate(jWavelength(size(sedLuminosityMean,dim=1)))
       kWavelength=0
       do iWavelength=1,self%countWavelengths
          if     (                                                                          &
               &   self%wavelengths_(iWavelength)/expansionFactor >= self%wavelengthMinimum &
               &  .and.                                                                     &
               &   self%wavelengths_(iWavelength)/expansionFactor <= self%wavelengthMaximum &
               & ) then
             kWavelength             =kWavelength+1
             jWavelength(kWavelength)=iWavelength
          end if
       end do
    else
       allocate(wavelengthMinima(size(sedLuminosityMean,dim=1)))
       allocate(wavelengthMaxima(size(sedLuminosityMean,dim=1)))
       wavelengthMinima(1)=self%wavelengthMinimum
       wavelengthMaxima(1)=wavelengthMinima(1)*self%factorWavelength**2
       do iWavelength=2,size(wavelengthMinima)
          wavelengthMinima(iWavelength)=wavelengthMaxima(iWavelength-1)
          wavelengthMaxima(iWavelength)=wavelengthMinima(iWavelength  )*self%factorWavelength**2
       end do
    end if
    counter       =-1
    counterMaximum=product     ([size(sedLuminosityMean,dim=1              ),size(masses,dim=1              ),size(masses,dim=2              ),size(sedLuminosityMean,dim=4              )])
    state         =multiCounter([size(sedLuminosityMean,dim=1,kind=c_size_t),size(masses,dim=1,kind=c_size_t),size(masses,dim=2,kind=c_size_t),size(sedLuminosityMean,dim=4,kind=c_size_t)])
    stateLock     =ompLock     (                                                                                                                                                           )
    !$omp parallel private (iWavelength,iTime,iMetallicity,iAlphaToIron,metallicityMinimum,metallicityMaximum)
    allocate(integratorTime       )
    allocate(integratorMetallicity)
    allocate(integratorWavelength )
    integratorTime       =integrator(sedIntegrandTime       ,toleranceRelative=self%toleranceRelative)
    integratorMetallicity=integrator(sedIntegrandMetallicity,toleranceRelative=self%toleranceRelative)
    integratorWavelength =integrator(sedIntegrandWavelength ,toleranceRelative=self%toleranceRelative)
    if (parallelize_) then
       allocate(stellarPopulationSpectraPostprocessor_,mold=self%stellarPopulationSpectraPostprocessor_)
       allocate(cosmologyFunctions_                   ,mold=self%cosmologyFunctions_                   )
       !$omp critical(nodePropertyExtractSEDDeepCopy)
       ! Stellar population spectra are not used by all subclasses (which may compute spectra by other means), so copy them only
       ! if they are present.
       if (associated(self%stellarPopulationSpectra_)) then
          allocate(stellarPopulationSpectra_,mold=self%stellarPopulationSpectra_)
          !![
          <deepCopyReset variables="self%stellarPopulationSpectra_"/>
          <deepCopy source="self%stellarPopulationSpectra_" destination="stellarPopulationSpectra_"/>
          <deepCopyFinalize variables="stellarPopulationSpectra_"/>
          !!]
       else
          stellarPopulationSpectra_ => null()
       end if
       !![
       <deepCopyReset variables="self%stellarPopulationSpectraPostprocessor_ self%cosmologyFunctions_"/>
       !!]
       !![
       <deepCopy source="self%stellarPopulationSpectraPostprocessor_" destination="stellarPopulationSpectraPostprocessor_"/>
       <deepCopy source="self%cosmologyFunctions_"                    destination="cosmologyFunctions_"                   />
       !!]
       !![
       <deepCopyFinalize variables="stellarPopulationSpectraPostprocessor_ cosmologyFunctions_"/>
       !!]
       !$omp end critical(nodePropertyExtractSEDDeepCopy)
       !$omp barrier
    end if
    ! The redshift depends only on the time at which the SED is being computed, which is fixed here, so evaluate it once per
    ! thread rather than on every evaluation of the integrands below. It is not needed at all if only the redshift-independent
    ! factor of the postprocessing is to be applied.
    if      (redshiftIndependent_) then
       redshift           =-1.0d0
    else if (parallelize_        ) then
       redshift           =     cosmologyFunctions_%redshiftFromExpansionFactor(     cosmologyFunctions_%expansionFactor(time))
    else
       redshift           =self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(time))
    end if
    ! Where the postprocessing multiplier is independent of the age and metallicity of the stellar population it is constant
    ! across the integrals over birth time and metallicity. For a full resolution SED the wavelength is fixed within each
    ! (wavelength,time,metallicity) cell also, so the multiplier is then constant across the whole of each cell and can be hoisted
    ! out of the integrals and applied just once per cell. This is worthwhile because the multiplier can dominate the cost of the
    ! integrand: the IGM attenuation of `inoue2014`, for example, costs several times as much as the stellar spectrum lookup which
    ! it multiplies.
    if (parallelize_) then
       multiplierIsHoisted=self%resolution < 0.0d0 .and. .not.     stellarPopulationSpectraPostprocessor_%isAgeDependent() .and. .not.     stellarPopulationSpectraPostprocessor_%isMetallicityDependent()
    else
       multiplierIsHoisted=self%resolution < 0.0d0 .and. .not.self%stellarPopulationSpectraPostprocessor_%isAgeDependent() .and. .not.self%stellarPopulationSpectraPostprocessor_%isMetallicityDependent()
    end if
    !$omp masked
    if (parallelize_) then
       if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixed) then
          call displayIndent("computing template SEDs"                                        ,verbosityLevelWorking)
       else
          !$omp critical(gfortranInternalIO)
          write (label,'(f12.8)') time
          !$omp end critical(gfortranInternalIO)
          call displayIndent("computing template SEDs for time "//trim(adjustl(label))//" Gyr",verbosityLevelWorking)
       end if
       call timer_%start()
    end if
    !$omp end masked
    ! Iterate over (wavelength,time,metallicity,[α/Fe]).
    !$omp do
    do iterator=0,counterMaximum-1
       call stateLock%  set()
       if (state%increment()) then
          iWavelength =state%state(1_c_size_t)
          iTime       =state%state(2_c_size_t)
          iMetallicity=state%state(3_c_size_t)
          iAlphaToIron=state%state(4_c_size_t)
       else
          iWavelength =0_c_size_t
          iTime       =0_c_size_t
          iMetallicity=0_c_size_t
          iAlphaToIron=0_c_size_t
          call Error_Report('unable to increment counter'//{introspection:location})
       end if
       call stateLock%unset()
       ! Set the [α/Fe] of this template.
       if (self%alphaToIronCount > 1) then
          alphaToIron=self%alphaToIron_(iAlphaToIron)
       else
          alphaToIron=0.0d0
       end if
       if (parallelize_) then
          !$omp atomic
          counter=counter+1
          call displayCounter(percentageComplete=int(100.0d0*dble(counter)/dble(counterMaximum)),isNew=counter==0,verbosity=verbosityLevelWorking)
       end if
       ! Determine the wavelength.
       if (self%resolution < 0.0d0) then
          ! Full resolution SED.
          wavelength=self%wavelengths_(jWavelength(iWavelength))
       else
          ! Finite resolution SED.
          wavelengthMinimum=wavelengthMinima(iWavelength)*expansionFactor
          wavelengthMaximum=wavelengthMaxima(iWavelength)*expansionFactor
       end if
       ! Determine times.
       if (iTime == 1) then
          timeMinimum=    timeStart
       else
          timeMinimum=    times(iTime-1)
       end if
       timeMaximum   =min(times(iTime  ),time)
       if (timeMaximum <= timeMinimum) then
          sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron)=0.0d0
          cycle
       end if
       ! Evaluate the postprocessing multiplier for this cell where it has been hoisted out of the integrals below. Any age (and
       ! metallicity) may be used, as the multiplier is known to be independent of both in this case. Where the multiplier is zero
       ! so is the cell: the integrals are skipped, as the integrand was identically zero before the multiplier was hoisted out of
       ! it, and would otherwise now be integrated in full only to be multiplied by zero.
       if (multiplierIsHoisted) then
          multiplierHoisted=sedMultiplier(wavelength,self%agePopulationMaximum)
          if (multiplierHoisted == 0.0d0) then
             sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron)=0.0d0
             cycle
          end if
       end if
       ! Determine metallicities.
       if (iMetallicity == 1) then
          metallicityMinimum=                                                   self%metallicityPopulationMinimum
       else
          metallicityMinimum=min(max(self%metallicityBoundaries(iMetallicity-1),self%metallicityPopulationMinimum),self%metallicityPopulationMaximum)
       end if
       metallicityMaximum   =min(max(self%metallicityBoundaries(iMetallicity  ),self%metallicityPopulationMinimum),self%metallicityPopulationMaximum)
       if (metallicityMaximum > metallicityMinimum) then
          sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron)=+integratorMetallicity%integrate(metallicityMinimum,metallicityMaximum,status=status) &
               &                                                         /                               (timeMaximum       -timeMinimum                     ) &
               &                                                         /                               (metallicityMaximum-metallicityMinimum              )
          if (status /= errorStatusSuccess) call reportIntegrationError(status)
       else
          call abundancesStellar%metallicitySet(                                                       &
               &                                metallicity    =     metallicityMinimum              , &
               &                                metallicityType=     metallicityTypeLinearByMassSolar, &
               &                                adjustElements =     adjustElementsReset             , &
               &                                abundanceIndex =self%abundanceIndex                    &
               &                               )
          sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron)=+integratorTime%integrate(timeMinimum,timeMaximum) &
               &                                                         /                        (timeMaximum-timeMinimum)
       end if
       ! Apply the postprocessing multiplier where it has been hoisted out of the integrals above.
       if (multiplierIsHoisted)                                                                                    &
            & sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron)=+sedLuminosityMean(iWavelength,iTime,iMetallicity,iAlphaToIron) &
            &                                                                *multiplierHoisted
    end do
    !$omp end do
    !$omp masked
    if (parallelize_) then
       call timer_%stop()
       call displayCounterClear(                                                                                          verbosityLevelWorking)
       call displayMessage     ("table is "//trim(adjustl(siFormat(dble(sizeof(sedLuminosityMean)),'f9.3')))//"B in size",verbosityLevelWorking)
       call displayUnindent    ("done in " //trim(adjustl(timer_%reportText()                             ))             ,verbosityLevelWorking)
    end if
    !$omp end masked
    !![
    <objectDestructor name="stellarPopulationSpectra_"             />
    <objectDestructor name="stellarPopulationSpectraPostprocessor_"/>
    <objectDestructor name="cosmologyFunctions_"                   />
    !!]
    deallocate(integratorTime       )
    deallocate(integratorMetallicity)
    deallocate(integratorWavelength )
    !$omp end parallel
    return

  contains

    subroutine reportIntegrationError(status)
      !!{RST
      Report an integration failure.
      !!}
      use :: Display        , only : displayGreen   , displayReset
      use :: Error          , only : Error_Report   , GSL_Error_Details, errorStatusRound
      use :: String_Handling, only : stringXMLFormat
      implicit none
      integer                  , intent(in   ) :: status
      character(len=12        )                :: label
      type     (varying_string)                :: message, reason , &
           &                                      file
      integer                                  :: line   , status_
 
      write (label,'(e12.6)') self%toleranceRelative
      message="Integration of SED template failed"//char(10)
      select case (status)
      case (errorStatusRound)
         message=message//displayGreen()//'HELP:'//displayReset()//' try increasing the integration tolerance in the highlighted option in your input parameter file as shown below (current value is as shown): '//char(10)//char(10)// &
              & stringXMLFormat('<nodePropertyExtractor value="'//self%objectType(short=.true.)//'">**B<toleranceRelative value="'//label//'"/>**C</nodePropertyExtractor>',indentInitial=3)//char(10)
      case default
         call GSL_Error_Details(reason,file,line,status_)
         message=message//displayGreen()//'HELP:'//displayReset()//' GSL reason was "'//reason//'"'
      end select
      call Error_Report(message//{introspection:location})
      return
    end subroutine reportIntegrationError
    
    double precision function sedIntegrandMetallicity(metallicity)
      !!{RST
      Integrand over metallicity of the stellar population.
      !!}
      implicit none
      double precision, intent(in   ) :: metallicity
      integer                         :: status

      call abundancesStellar%metallicitySet(                                                       &
           &                                metallicity    =     metallicity                     , &
           &                                metallicityType=     metallicityTypeLinearByMassSolar, &
           &                                adjustElements =     adjustElementsReset             , &
           &                                abundanceIndex =self%abundanceIndex                    &
           &                               )
      sedIntegrandMetallicity=integratorTime%integrate(timeMinimum,timeMaximum,status)
      if (status /= errorStatusSuccess) call reportIntegrationError(status)
      return
    end function sedIntegrandMetallicity

    double precision function sedIntegrandTime(timeBirth)
      !!{RST
      Integrand over birth time of the stellar population.
      !!}
      implicit none
      double precision, intent(in   ) :: timeBirth
      integer                         :: status

      age             =min(                            &
           &               +     time                  &
           &               -     timeBirth           , &
           &               +self%agePopulationMaximum  &
           &              )
      if (self%resolution < 0.0d0) then
         ! Full resolution - evaluate at the given wavelength.
         if (parallelize_) then
            sedIntegrandTime=+self%luminositySpectral(     stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron)
         else
            sedIntegrandTime=+self%luminositySpectral(self%stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron)
         end if
         ! Apply the postprocessing multiplier unless it is independent of age, in which case it has been hoisted out of this
         ! integral and is applied once per cell by our caller.
         if (.not.multiplierIsHoisted)                          &
              & sedIntegrandTime=+sedIntegrandTime              &
              &                  *sedMultiplier(wavelength,age)
      else
         ! Finite resolution - integrate over wavelength.
         sedIntegrandTime=integratorWavelength%integrate(wavelengthMinimum,wavelengthMaximum,status)
         if (status /= errorStatusSuccess) call reportIntegrationError(status)
      end if
      return
    end function sedIntegrandTime

    double precision function sedIntegrandWavelength(wavelength)
      !!{RST
      Integrand over wavelength of the stellar population. The assumption made here is that we have a photon-counting detector (such as a CCD). So, we integrate the photon rate over the wavelength range, and then multiply by the energy at the central wavelength :math:`\bar{\lambda} = \mathrm{c}/\bar{\nu}`, to find the luminosity in the wavelength range. We then divide by the width of the range in frequency to get our SED. Specifically,

      .. math::

         \langle L_\nu \rangle = \frac{\mathrm{h} \bar{\nu}}{\Delta \nu} \int_{\lambda_\mathrm{min}}^{\lambda_\mathrm{max}} \mathrm{d}\nu \frac{L_\nu}{\mathrm{h}\nu}.

      Using the fact that :math:`\Delta\nu = \nu_1-\nu_2 = (\mathrm{c}/\bar{\lambda})(f-f^{-1})` this can be written as

      .. math::

         \langle L_\nu \rangle = (f-f^{-1})^{-1} \int_{\lambda_\mathrm{min}}^{\lambda_\mathrm{max}} \frac{\mathrm{d}\lambda}{\lambda} L_\nu.
      !!}
      implicit none
      double precision, intent(in   ) :: wavelength

      if (parallelize_) then
         sedIntegrandWavelength=+self%luminositySpectral(     stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron) &
                 &              *sedMultiplier(wavelength,age)
      else
         sedIntegrandWavelength=+self%luminositySpectral(self%stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron) &
                 &              *sedMultiplier(wavelength,age)
      end if
      sedIntegrandWavelength=+sedIntegrandWavelength        &
           &                 /wavelength                    &
           &                 /(                             &
           &                   +1.0d0*self%factorWavelength &
           &                   -1.0d0/self%factorWavelength &
           &                 )
      return
    end function sedIntegrandWavelength

    double precision function sedMultiplier(wavelength,age_)
      !!{RST
      Return the postprocessing multiplier for the stellar population at the given age (and the current metallicity and
      :math:`[\alpha/\mathrm{Fe}]`), and the redshift at which the SED is being computed---or, if only the redshift-independent
      factor is to be applied, that factor alone.
      !!}
      implicit none
      double precision, intent(in   ) :: wavelength , age_
      double precision                :: metallicity

      metallicity=abundancesStellar%metallicity()
      if (parallelize_) then
         if (redshiftIndependent_) then
            sedMultiplier=     stellarPopulationSpectraPostprocessor_%multiplierAge(wavelength,age_,metallicity         ,alphaToIron=alphaToIron)
         else
            sedMultiplier=     stellarPopulationSpectraPostprocessor_%multiplier   (wavelength,age_,metallicity,redshift,alphaToIron=alphaToIron)
         end if
      else
         if (redshiftIndependent_) then
            sedMultiplier=self%stellarPopulationSpectraPostprocessor_%multiplierAge(wavelength,age_,metallicity         ,alphaToIron=alphaToIron)
         else
            sedMultiplier=self%stellarPopulationSpectraPostprocessor_%multiplier   (wavelength,age_,metallicity,redshift,alphaToIron=alphaToIron)
         end if
      end if
      return
    end function sedMultiplier

  end function sedLuminosityMean

  double precision function sedLuminositySpectral(self,stellarPopulationSpectra_,abundancesStellar,age,wavelength,alphaToIron) result(luminosity)
    !!{RST
    Return the spectral luminosity, :math:`L_\nu` (in units of :math:`\mathrm{L}_\odot` Hz\ :math:`^{-1}` per
    :math:`\mathrm{M}_\odot` of stars formed), of a stellar population with the given abundances, age (in Gyr), and
    :math:`[\alpha/\mathrm{Fe}]` at the given wavelength (in Å). Here this is simply the luminosity given by the stellar
    population spectra class. (The :math:`[\alpha/\mathrm{Fe}]` is used only if the spectra are tabulated in it.) Subclasses
    may override this to compute the SED of some other emission arising from the stellar population. Such subclasses need not
    set ``stellarPopulationSpectra_``, in which case it is passed here disassociated.
    !!}
    use :: Abundances_Structure, only : abundances
    implicit none
    class           (nodePropertyExtractorSED     ), intent(inout)          :: self
    class           (stellarPopulationSpectraClass), intent(in   ), pointer :: stellarPopulationSpectra_
    type            (abundances                   ), intent(in   )          :: abundancesStellar
    double precision                               , intent(in   )          :: age                      , wavelength, &
         &                                                                     alphaToIron

    if (self%alphaToIronCount > 1) then
       luminosity=stellarPopulationSpectra_%luminosity(abundancesStellar,age,wavelength,alphaToIron=alphaToIron)
    else
       luminosity=stellarPopulationSpectra_%luminosity(abundancesStellar,age,wavelength                        )
    end if
    return
  end function sedLuminositySpectral

  function sedHistoryHashedDescriptor(self,node,indexOutput,starFormationHistory,redshiftIndependent)
    !!{RST
    Return an input parameter list descriptor which could be used to recreate this object. If ``redshiftIndependent`` is true
    the descriptor is for a template with only the redshift-independent factor of the postprocessing applied.
    !!}
    use :: Galacticus_Nodes              , only : treeNode
    use :: Input_Parameters              , only : inputParameters
    use :: String_Handling               , only : String_C_To_Fortran
    use :: Hashes_Cryptographic          , only : Hash_MD5
    use :: FoX_DOM                       , only : setLiveNodeLists
    use :: Histories                     , only : history
    use :: Stellar_Luminosities_Structure, only : enumerationFrameDecode
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixed, starFormationHistoryAgesFixedPerOutput
    implicit none
    type            (varying_string          )                              :: sedHistoryHashedDescriptor
    class           (nodePropertyExtractorSED), intent(in   )               :: self
    type            (treeNode                ), intent(inout)               :: node
    integer         (c_size_t                ), intent(in   )               :: indexOutput
    type            (history                 ), intent(in   )               :: starFormationHistory
    logical                                   , intent(in   )               :: redshiftIndependent
    double precision                          , allocatable  , dimension(:) :: times
    character       (len=18                  )                              :: parameterLabel
    type            (inputParameters         )                              :: descriptor
    type            (varying_string          )                              :: descriptorString          , values
    integer                                                                 :: i
    !![
    <workaround type="gfortran" PR="102845" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=102845" docformat="rst">
      <description>
      Memory leak possibly due to OpenMP parallelism, or some failing of gfortran.
      </description>
    </workaround>
    !!]
    ! type     (varying_string          ), save          :: descriptorStringPrevious  , hashedDescriptorPrevious
    ! !$omp threadprivate(descriptorStringPrevious,hashedDescriptorPrevious)
    
    descriptor=inputParameters()
    call setLiveNodeLists(descriptor%document%document,.false.)
    call descriptor%addParameter('frame'            ,char(enumerationFrameDecode(self%frame,includePrefix=.false.)))
    !$omp critical(gfortranInternalIO)
    write (parameterLabel,'(e17.10)') self%wavelengthMinimum
    !$omp end critical(gfortranInternalIO)
    call descriptor%addParameter('wavelengthMinimum',trim(adjustl(parameterLabel)))
    !$omp critical(gfortranInternalIO)
    write (parameterLabel,'(e17.10)') self%wavelengthMaximum
    !$omp end critical(gfortranInternalIO)
    call descriptor%addParameter('wavelengthMaximum',trim(adjustl(parameterLabel)))
    !$omp critical(gfortranInternalIO)
    write (parameterLabel,'(e17.10)') self%resolution
    !$omp end critical(gfortranInternalIO)
    call descriptor%addParameter('resolution'       ,trim(adjustl(parameterLabel)))
    !$omp critical(gfortranInternalIO)
    write (parameterLabel,'(e17.10)') self%toleranceRelative
    !$omp end critical(gfortranInternalIO)
    call descriptor%addParameter('toleranceRelative',trim(adjustl(parameterLabel)))
    if (associated(self%stellarPopulationSpectra_))                    &
         & call self%stellarPopulationSpectra_  %descriptor(descriptor)
    call self%stellarPopulationSpectraPostprocessor_%descriptor(descriptor)
    call self%starFormationHistory_                 %descriptor(descriptor)
    call self%outputTimes_                          %descriptor(descriptor)
    call self%cosmologyFunctions_                   %descriptor(descriptor)
    values=""
    do i=1,size(self%metallicityBoundaries)
       !$omp critical(gfortranInternalIO)
       write (parameterLabel,'(e17.10)') self                %metallicityBoundaries(i)
       !$omp end critical(gfortranInternalIO)
       values=values//trim(adjustl(parameterLabel))
       if (i < size(self%metallicityBoundaries)) values=values//":"
    end do
    call descriptor%addParameter('metallicity',char(values))
    ! Distinguish templates with only the redshift-independent factor of the postprocessing applied. This is needed only where
    ! the postprocessing depends on redshift, as otherwise the two kinds of template are identical and can share a file.
    if (redshiftIndependent .and. self%stellarPopulationSpectraPostprocessor_%isRedshiftDependent()) &
         & call descriptor%addParameter('postprocessing','redshiftIndependent')
    ! Times are only added if ages are not fixed. For fixed ages, the history is the same (for our purposes) always.
    if (self%starFormationHistory_%ageDistribution() /= starFormationHistoryAgesFixed) then
       values=""
       ! Request the times using whichever of `indexOutput` and `node` applies to the star formation history class in use - the
       ! base class permits only one of the two to be given. Where ages are fixed per output the tabulation is a function of the
       ! output alone, while for arbitrary ages it must be read from the history of this node.
       if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixedPerOutput) then
          times=self%starFormationHistory_%times(indexOutput=indexOutput                                          )
       else
          times=self%starFormationHistory_%times(node       =node       ,starFormationHistory=starFormationHistory)
       end if
       do i=1,size(times)
          !$omp critical(gfortranInternalIO)
          write (parameterLabel,'(e17.10)') times(i)
          !$omp end critical(gfortranInternalIO)
          values=values//trim(adjustl(parameterLabel))
          if (i < size(times)) values=values//":"
       end do
       call descriptor%addParameter('time',char(values))
    end if
    descriptorString=descriptor%serializeToString()
    call descriptor%destroy()
    descriptorString=descriptorString//":sourceDigest{"//String_C_To_Fortran(nodePropertyExtractorSED5)//"}"
    !![
    <workaround type="gfortran" PR="102845" url="https:&#x2F;&#x2F;gcc.gnu.org&#x2F;bugzilla&#x2F;show_bug.cgi?id=102845" docformat="rst">
     <description>
     Memory leak possibly due to OpenMP parallelism, or some failing of gfortran.
     </description>
    </workaround>
    !!]
    !if (descriptorString /= descriptorStringPrevious) then
    !   descriptorStringPrevious=         descriptorString
    !   hashedDescriptorPrevious=Hash_MD5(descriptorString)
    !end if
    !sedHistoryHashedDescriptor=hashedDescriptorPrevious
    sedHistoryHashedDescriptor=Hash_MD5(descriptorString)
    return
  end function sedHistoryHashedDescriptor

  logical function sedSupportsAttenuation(self) result(supportsAttenuation)
    !!{RST
    Return true: a spectral energy distribution can be decomposed for attenuation by dust.
    !!}
    implicit none
    class(nodePropertyExtractorSED), intent(inout) :: self
    !$GLC attributes unused :: self

    supportsAttenuation=.true.
    return
  end function sedSupportsAttenuation

  function sedDecompose(self,node,time,request) result(decomposition)
    !!{RST
    Decompose a spectral energy distribution into parcels of emission which may be attenuated separately.

    The spectrum is built by convolving the star formation history with template spectra, giving a luminosity for
    every combination of wavelength, star formation history time bin, and metallicity, which ``extract`` then sums.
    Decomposition simply stops short of part of that sum: metallicity is always summed over---dust does not care about
    the metallicity of the *stars*---and the time bins are retained only if the attenuator distinguishes populations by
    age. An age-independent attenuator therefore receives one parcel per wavelength rather than one per (wavelength,
    time) pair.

    Each parcel spanning a single star formation history bin carries the true range of ages of the stars in it, which
    is set by the binning of the history rather than by the dust model. Where an age boundary the attenuator asks for
    falls strictly *inside* a bin, that bin can not be split here: the template has already been integrated over the
    bin's whole time range, and splitting it exactly would require redoing that integration. Such a bin is passed
    with its full age range, which attenuators treat as old---so birth cloud attenuation is not applied to it. This
    under-attenuates young light, by an amount which shrinks as the history's time resolution is refined, and is
    reported once per object so that it can not pass unnoticed.
    !!}
    use :: Display                       , only : displayMessage                        , verbosityLevelWarn
    use :: Dust_Attenuation_Descriptors  , only : emissionSourceStellar
    use :: Galactic_Structure_Options    , only : componentTypeDisk                     , componentTypeNuclearStarCluster, componentTypeSpheroid
    use :: Galacticus_Nodes              , only : nodeComponentDisk                     , nodeComponentNSC               , nodeComponentSpheroid
    use :: Histories                     , only : history
    use :: ISO_Varying_String            , only : operator(//)                          , var_str
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixedPerOutput
    use :: Stellar_Luminosities_Structure, only : frameObserved                         , frameRest
    implicit none
    type            (luminosityDecomposition )                                           :: decomposition
    class           (nodePropertyExtractorSED), intent(inout)                  , target  :: self
    type            (treeNode                ), intent(inout)                  , target  :: node
    double precision                          , intent(in   )                            :: time
    type            (decompositionRequest    ), intent(in   )                            :: request
    class           (nodeComponentDisk       )                                 , pointer :: disk
    class           (nodeComponentSpheroid   )                                 , pointer :: spheroid
    class           (nodeComponentNSC        )                                 , pointer :: nuclearStarCluster
    double precision                          , dimension(:,:,:,:)             , pointer :: sedTemplate_
    double precision                          , dimension(:,:,:,:), allocatable, target  :: sedTemplate
    double precision                          , dimension(:,:,:  ), allocatable          :: masses
    double precision                          , dimension(:      ), allocatable          :: times               , wavelengths_
    type            (history                 )                                           :: starFormationHistory
    integer         (c_size_t                )                                           :: countTemplates      , indexTemplate    , &
         &                                                                                  countWavelengths
    integer                                                                              :: iWavelength         , iTime            , &
         &                                                                                  countTimes          , countParcels     , &
         &                                                                                  indexParcel         , i
    double precision                                                                     :: timeStart           , timeBinMinimum   , &
         &                                                                                  timeBinMaximum      , ageMinimum       , &
         &                                                                                  ageMaximum          , expansionFactor  , &
         &                                                                                  wavelengthRest
    logical                                                                              :: resolveAges         , boundaryInsideBin

    countWavelengths=self%size(time)
    ! Determine the rest-frame wavelength scaling. `wavelengths` reports observed-frame wavelengths when that frame is
    ! selected, whereas dust acts in the rest frame of the emitting galaxy.
    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=1.0d0
    end select
    ! Get the relevant star formation history.
    select case (self%component%ID)
    case (componentTypeDisk              %ID)
       disk                 => node              %disk                ()
       starFormationHistory =  disk              %starFormationHistory()
    case (componentTypeSpheroid          %ID)
       spheroid             => node              %spheroid            ()
       starFormationHistory =  spheroid          %starFormationHistory()
    case (componentTypeNuclearStarCluster%ID)
       nuclearStarCluster   => node              %NSC                 ()
       starFormationHistory =  nuclearStarCluster%starFormationHistory()
    end select
    ! A component with no star formation history emits nothing, but must still report the shape of the output it would
    ! have produced so that the attenuated result has the right size.
    if (.not.starFormationHistory%exists()) then
       call decomposition%initialize(0,int(countWavelengths)*self%elementCount(time))
       return
    end if
    ! Get the template spectra, exactly as `extract` does.
    indexTemplate=self%indexTemplateNode(node,starFormationHistory,countTemplates)
    if (indexTemplate > 0) then
       sedTemplate_ => self%templates(indexTemplate)%sed
    else
       sedTemplate  =  self%luminosityMean(time,node,indexTemplate,starFormationHistory)
       sedTemplate_ => sedTemplate
    end if
    masses=self%massesAlphaToIron(node,starFormationHistory)
    ! Request the times using whichever of `indexOutput` and `node` applies to the star formation history class in use - the base
    ! class permits only one of the two to be given. Where ages are fixed per output the template index *is* the output index, and
    ! the tabulation is a function of that output alone; otherwise the times must be read from the history of this node.
    if (self%starFormationHistory_%ageDistribution() == starFormationHistoryAgesFixedPerOutput) then
       times =self%starFormationHistory_%times (indexOutput=indexTemplate                                          ,allowTruncation=.false.,timeStart=timeStart)
    else
       times =self%starFormationHistory_%times (node       =node         ,starFormationHistory=starFormationHistory,allowTruncation=.false.,timeStart=timeStart)
    end if
    countTimes =size(masses,dim=1)
    ! Fetch the wavelengths once: `wavelengths` rebuilds the whole array on each call.
    wavelengths_=self%wavelengths(time)
    resolveAges =request%countAgeBins() > 1
    if (resolveAges) then
       countParcels=int(countWavelengths)*countTimes
    else
       countParcels=int(countWavelengths)
    end if
    call decomposition%initialize(countParcels,int(countWavelengths)*self%elementCount(time))
    ! Report, once, any age boundary which falls inside a star formation history bin and so can not be resolved here.
    if (resolveAges .and. .not.self%warnedAgeBoundary) then
       boundaryInsideBin=.false.
       do iTime=1,countTimes
          if (iTime == 1) then
             timeBinMinimum=timeStart
          else
             timeBinMinimum=times(iTime-1)
          end if
          timeBinMaximum=min(times(iTime),time)
          do i=1,request%countAgeBins()-1
             if     (                                                &
                  &   request%ageBoundaries(i) > time-timeBinMaximum &
                  &  .and.                                           &
                  &   request%ageBoundaries(i) < time-timeBinMinimum &
                  & ) boundaryInsideBin=.true.
          end do
       end do
       if (boundaryInsideBin) then
          self%warnedAgeBoundary=.true.
          call displayMessage(                                                                                       &
               &              var_str('WARNING: the dust model splits stellar populations at an age which falls'  // &
               &                      ' inside a star formation history bin. That bin can not be split here, and' // &
               &                      ' is treated as old, so young light is under-attenuated. Refine the time'   // &
               &                      ' resolution of the star formation history to reduce this.'                ) , &
               &              verbosityLevelWarn                                                                     &
               &             )
       end if
    end if
    ! Build the parcels. Metallicity is always summed over: dust attenuation does not depend on the metallicity of the
    ! stars whose light it absorbs.
    indexParcel=0
    do iWavelength=1,int(countWavelengths)
       wavelengthRest=wavelengths_(iWavelength)*expansionFactor
       if (resolveAges) then
          do iTime=1,countTimes
             if (iTime == 1) then
                timeBinMinimum=timeStart
             else
                timeBinMinimum=times(iTime-1)
             end if
             timeBinMaximum=min(times(iTime),time)
             ageMinimum    =max(time-timeBinMaximum,0.0d0)
             ageMaximum    =max(time-timeBinMinimum,0.0d0)
             indexParcel   =indexParcel+1
             decomposition%luminosities(indexParcel)              =sum(sedTemplate_(iWavelength,iTime,:,:)*masses(iTime,:,:))
             decomposition%elementIndex(indexParcel)              =iWavelength
             decomposition%descriptors (indexParcel)%wavelength   =wavelengthRest
             decomposition%descriptors (indexParcel)%componentType=self%component
             decomposition%descriptors (indexParcel)%sourceType   =emissionSourceStellar
             decomposition%descriptors (indexParcel)%ageMinimum   =ageMinimum
             decomposition%descriptors (indexParcel)%ageMaximum   =ageMaximum
          end do
       else
          indexParcel=indexParcel+1
          decomposition%luminosities(indexParcel)              =sum(sedTemplate_(iWavelength,:,:,:)*masses(:,:,:))
          decomposition%elementIndex(indexParcel)              =iWavelength
          decomposition%descriptors (indexParcel)%wavelength   =wavelengthRest
          decomposition%descriptors (indexParcel)%componentType=self%component
          decomposition%descriptors (indexParcel)%sourceType   =emissionSourceStellar
       end if
    end do
    return
  end function sedDecompose

  function sedHIIRegionDustCoupling(self,timescale,descriptorExtinctionCurve) result(coupling)
    !!{RST
    Return how the SED accounts for absorption by dust within HII regions, which is as its postprocessing does.
    !!}
    use :: Dust_Attenuation_Descriptors, only : enumerationHiiRegionDustCouplingType
    implicit none
    type            (enumerationHiiRegionDustCouplingType)                :: coupling
    class           (nodePropertyExtractorSED            ), intent(inout) :: self
    double precision                                      , intent(  out) :: timescale
    type            (varying_string                      ), intent(  out) :: descriptorExtinctionCurve

    coupling=self%stellarPopulationSpectraPostprocessor_%hiiRegionDustCoupling(timescale,descriptorExtinctionCurve)
    return
  end function sedHIIRegionDustCoupling

  logical function sedIsRestFrame(self) result(isRestFrame)
    !!{RST
    Return true if the SED is computed in the rest frame.
    !!}
    use :: Stellar_Luminosities_Structure, only : frameRest
    implicit none
    class(nodePropertyExtractorSED), intent(inout) :: self

    isRestFrame=self%frame == frameRest
    return
  end function sedIsRestFrame

  subroutine sedWavelengthRange(self,wavelengthMinimum,wavelengthMaximum)
    !!{RST
    Return the range of wavelengths, in Å, requested for the SED, in the frame in which it is computed.
    !!}
    implicit none
    class           (nodePropertyExtractorSED), intent(inout) :: self
    double precision                          , intent(  out) :: wavelengthMinimum, wavelengthMaximum

    wavelengthMinimum=self%wavelengthMinimum
    wavelengthMaximum=self%wavelengthMaximum
    return
  end subroutine sedWavelengthRange

  logical function sedIsRedshiftSeparable(self) result(isRedshiftSeparable)
    !!{RST
    Return true if the SED can be computed from a single template, independent of redshift, provided that the
    redshift-dependent factor of its postprocessing is applied separately---that is, if ``extractRedshiftIndependent`` uses a
    template, and the SED is the product of its result and ``multiplierRedshift``.

    This requires a star formation history with fixed ages (so that the history, measured back from the time of the galaxy,
    is the same for all galaxies), a rest-frame SED (so that the wavelengths are the same for all galaxies), and postprocessing
    which is separable (see the ``isSeparable`` method of :galacticus-class:`stellarPopulationSpectraPostprocessorClass`).
    !!}
    use :: Star_Formation_Histories      , only : starFormationHistoryAgesFixed
    use :: Stellar_Luminosities_Structure, only : frameRest
    implicit none
    class(nodePropertyExtractorSED), intent(inout) :: self

    isRedshiftSeparable= self%starFormationHistory_                 %ageDistribution() == starFormationHistoryAgesFixed &
         &              .and.                                                                                           &
         &               self%frame                                                    == frameRest                     &
         &              .and.                                                                                           &
         &               self%stellarPopulationSpectraPostprocessor_%isSeparable    ()
    return
  end function sedIsRedshiftSeparable

  double precision function sedMultiplierRedshift(self,wavelength,redshift) result(multiplier)
    !!{RST
    Return the redshift-dependent factor, :math:`M_z(\lambda,z)`, of the postprocessing of the SED at the given rest-frame
    wavelength (in Å) and redshift.
    !!}
    implicit none
    class           (nodePropertyExtractorSED), intent(inout) :: self
    double precision                          , intent(in   ) :: wavelength, redshift

    multiplier=self%stellarPopulationSpectraPostprocessor_%multiplierRedshift(wavelength,redshift)
    return
  end function sedMultiplierRedshift
