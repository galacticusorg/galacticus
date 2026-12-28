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

  !+    Contributions to this file made by: Sachi Weerasooriya, Andrew Benson, Claude.

  !!{RST
  Implements an emission line luminosity for AGN node property extractor class.
  !!}

  use :: Numerical_Interpolation             , only : interpolator
  use :: ISO_Varying_String                  , only : varying_string
  use :: Black_Hole_Accretion_Rates          , only : blackHoleAccretionRateClass
  use :: Accretion_Disks                     , only : accretionDisksClass
  use :: Atomic_Rates_Recombination_Radiative, only : atomicRecombinationRateRadiativeClass
  use :: Abundances_Structure                , only : alphaToIronReference
  !![
  <nodePropertyExtractor name="nodePropertyExtractorLuminosityEmissionLineAGN" docformat="rst">
    <description>
    An emission line luminosity property extractor class for AGN narrow line regions. The luminosity of the named emission lines
    (given by the ``lineNames`` parameter) are computed, largely following the model of :cite:t:`feltre_nuclear_2016`. A host
    galaxy with no gas (a disk plus spheroid gas mass below :math:`10^{-6}\,\mathrm{M}_\odot`, or a size below :math:`1\,\mathrm{pc}`) has no
    narrow line region, and so has zero emission line luminosities.

    The metallicity axis of the tabulation is relative to the metallicity (as a mass fraction) of the reference abundances with which
    the tabulation was made. That is given by the ``metallicityReference`` attribute of the ``metallicity`` dataset of the tabulation.
    If the attribute is not present the value for the abundances of :cite:t:`gutkin_modelling_2016`, 0.01508, is assumed. The
    tabulation is evaluated at the metallicity which has the same mass fraction of metals as the gas of the host galaxy.

    If the tabulation has an :math:`[\alpha/\mathrm{Fe}]` axis (see the ``HII_Region_Cloudy_Tabulations`` module), the
    luminosities are also interpolated linearly in the :math:`[\alpha/\mathrm{Fe}]` of the gas of the host galaxy (the disk plus
    spheroid), measured relative to the zero point of the gas of the tabulation, and clamped to the tabulated range. As the
    :math:`[\alpha/\mathrm{Fe}]` of the gas can be found only if iron and some :math:`\alpha` elements are tracked (see
    ``[elementsToTrack]``), it is otherwise taken to be zero.
    </description>
    <stateStorable>
     <!-- Not stored: referenceGas - set by the constructor, and never changed. -->
     <exclude variables="referenceGas"/>
    </stateStorable>
    <runTimeFileDependencies paths="cloudyTableFileName"/>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorTuple) :: nodePropertyExtractorLuminosityEmissionLineAGN
     !!{RST
     A stellar luminosity output analysis property extractor class.
     !!}
     private
     class           (accretionDisksClass                  ), pointer                             :: accretionDisks_                   => null()
     class           (blackHoleAccretionRateClass          ), pointer                             :: blackHoleAccretionRate_           => null()
     class           (atomicRecombinationRateRadiativeClass), pointer                             :: atomicRecombinationRateRadiative_ => null()
     type            (varying_string                       ), allocatable, dimension(:          ) :: lineNames                                  , names_                  , &
          &                                                                                          descriptions_
     integer                                                                                      :: countLines
     integer         (c_size_t                             )                                      :: indexDensityHydrogen                       , indexIonizationParameter, &
          &                                                                                          indexMetallicity                           , indexSpectralIndex
     double precision                                       , allocatable, dimension(:          ) :: metallicity                                , densityHydrogen         , &
          &                                                                                          spectralIndex                              , ionizationParameter     , &
          &                                                                                          wavelengths                                , alphaToIron
     double precision                                       , allocatable, dimension(:,:,:,:,:,:) :: luminosity
     ! The zero point of [α/Fe] of the gas of the tabulation.
     type            (alphaToIronReference                 )                                      :: referenceGas
     type            (interpolator                         ), allocatable, dimension(:          ) :: interpolator_
     double precision                                                                             :: indexSpectralShortWavelength               , factorFillingVolume     , &
          &                                                                                          densityHydrogen_                           , temperature             , &
          &                                                                                          metallicityReference
     type            (varying_string                       )                                      :: cloudyTableFileName
   contains
     final     ::                        luminosityEmissionLineAGNDestructor
     procedure :: elementCount        => luminosityEmissionLineAGNElementCount
     procedure :: extract             => luminosityEmissionLineAGNExtract
     procedure :: names               => luminosityEmissionLineAGNNames
     procedure :: descriptions        => luminosityEmissionLineAGNDescriptions
     procedure :: unitsInSI           => luminosityEmissionLineAGNUnitsInSI
     procedure :: metaData            => luminosityEmissionLineAGNMetaData
     procedure :: units               => luminosityEmissionLineAGNUnits
     procedure :: quantity            => luminosityEmissionLineAGNQuantity
     procedure :: supportsAttenuation => luminosityEmissionLineAGNSupportsAttenuation
     procedure :: decompose           => luminosityEmissionLineAGNDecompose
  end type nodePropertyExtractorLuminosityEmissionLineAGN

  interface nodePropertyExtractorLuminosityEmissionLineAGN
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorLuminosityEmissionLineAGN` property extractor class.
     !!}
     module procedure luminosityEmissionLineAGNConstructorParameters
     module procedure luminosityEmissionLineAGNConstructorInternal
  end interface nodePropertyExtractorLuminosityEmissionLineAGN

  ! Enumeration for interpolants in the AGN emission line table.
  !![
  <enumeration docformat="rst">
   <name>interpolants</name>
   <description>
   Specifies the different interpolants for AGN emission line calculations.
   </description>
   <indexing>1</indexing>
   <entry label="density"            />
   <entry label="ionizationParameter"/>
   <entry label="metallicity"        />
   <entry label="spectralIndex"      />
  </enumeration>
  !!]
  ! The mass fraction of metals in the reference abundances of Gutkin, Charlot & Bruzual (2016; MNRAS; 462; 1757), assumed for
  ! tabulations which do not give the reference metallicity.
  double precision, parameter :: metallicityReferenceGutkin2016=0.015082007d0

contains
  function luminosityEmissionLineAGNConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorLuminosityEmissionLineAGN` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nodePropertyExtractorLuminosityEmissionLineAGN)                              :: self
    type            (inputParameters                               ), intent(inout)               :: parameters
    type            (varying_string                                ), allocatable  , dimension(:) :: lineNames
    class           (accretionDisksClass                           ), pointer                     :: accretionDisks_
    class           (blackHoleAccretionRateClass                   ), pointer                     :: blackHoleAccretionRate_
    class           (atomicRecombinationRateRadiativeClass         ), pointer                     :: atomicRecombinationRateRadiative_
    type            (varying_string                                )                              :: cloudyTableFileName
    double precision                                                                              :: indexSpectralShortWavelength     , factorFillingVolume, &
         &                                                                                           densityHydrogen                  , temperature

    allocate(lineNames(parameters%count('lineNames')))
    !![
    <inputParameter docformat="rst">
      <name>cloudyTableFileName</name>
      <defaultValue>var_str('%DATASTATICPATH%/hiiRegions/emissionLineLuminosities_AGN.hdf5')</defaultValue>
      <source>parameters</source>
      <description>
      The file of emission line luminosities to use.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>lineNames</name>
      <source>parameters</source>
      <description>
      The names of the emission lines to extract.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>indexSpectralShortWavelength</name>
      <defaultValue>-1.7d0</defaultValue>
      <source>parameters</source>
      <description>
      The index, :math:`\alpha`, of the power-law spectrum at wavelengths shortward of 0.25\ :math:`\mu`\ m: :math:`S_\nu \propto \nu^\alpha` :cite:p:`feltre_nuclear_2016`.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>factorFillingVolume</name>
      <defaultValue>0.01d0</defaultValue>
      <source>parameters</source>
      <description>
      The volume-filling factor, i.e. the ratio of the volume-averaged hydrogen density to the hydrogen density.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>densityHydrogen</name>
      <defaultValue>1.0d3</defaultValue>
      <source>parameters</source>
      <description>
      Density of hydrogen in narrow line region clouds in units of cm\ :math:`^{-3}`.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>temperature</name>
      <defaultValue>1.0d4</defaultValue>
      <source>parameters</source>
      <description>
      Temperature of narrow line region clouds in units of K.
      </description>
    </inputParameter>
    <objectBuilder class="accretionDisks"                   name="accretionDisks_"                   source="parameters"/>
    <objectBuilder class="blackHoleAccretionRate"           name="blackHoleAccretionRate_"           source="parameters"/>
    <objectBuilder class="atomicRecombinationRateRadiative" name="atomicRecombinationRateRadiative_" source="parameters"/>
    !!]
    self=nodePropertyExtractorLuminosityEmissionLineAGN(cloudyTableFileName,accretionDisks_,blackHoleAccretionRate_,atomicRecombinationRateRadiative_,lineNames,indexSpectralShortWavelength,factorFillingVolume,densityHydrogen,temperature)
    !![
    <inputParametersValidate source="parameters"              />
    <objectDestructor name="accretionDisks_"                  />
    <objectDestructor name="blackHoleAccretionRate_"          />
    <objectDestructor name="atomicRecombinationRateRadiative_"/>
    !!]
    return
  end function luminosityEmissionLineAGNConstructorParameters

  function luminosityEmissionLineAGNConstructorInternal(cloudyTableFileName,accretionDisks_,blackHoleAccretionRate_,atomicRecombinationRateRadiative_,lineNames,indexSpectralShortWavelength,factorFillingVolume,densityHydrogen_,temperature,outputMask) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorLuminosityEmissionLineAGN` property extractor class.
    !!}
    use            :: Array_Utilities              , only : Array_Is_Monotonic             , Array_Reverse     , directionDecreasing, directionIncreasing
    use            :: Error                        , only : Error_Report
    use            :: Input_Paths                  , only : inputPath                      , pathTypeDataStatic
    use            :: HDF5_Access                  , only : hdf5Access
    use            :: IO_HDF5                      , only : hdf5File                       , hdf5Group         , hdf5Dataset
    use, intrinsic :: ISO_C_Binding                , only : c_size_t
    use            :: Instruments_Filters          , only : Filter_Extent                  , Filter_Get_Index
    use            :: String_Handling              , only : String_Join                    , char
    use            :: Galacticus_Nodes             , only : nodeComponentBlackHole
    use            :: HII_Region_Cloudy_Tabulations, only : hiiRegionCloudyTableAlphaToIron
    use            :: Table_Labels                 , only : extrapolationTypeFix
    implicit none
    type            (nodePropertyExtractorLuminosityEmissionLineAGN)                                                :: self
    type            (varying_string                                ), intent(in   )                                 :: cloudyTableFileName
    double precision                                                , intent(in   )                                 :: indexSpectralShortWavelength     , factorFillingVolume, &
         &                                                                                                             densityHydrogen_                 , temperature
    type            (varying_string                                ), intent(in   ), dimension(:        )           :: lineNames
    logical                                                         , intent(in   ), dimension(:        ), optional :: outputMask
    class           (accretionDisksClass                           ), intent(in   ), target                         :: accretionDisks_
    class           (blackHoleAccretionRateClass                   ), intent(in   ), target                         :: blackHoleAccretionRate_
    class           (atomicRecombinationRateRadiativeClass         ), intent(in   ), target                         :: atomicRecombinationRateRadiative_
    type            (hdf5File                                      )                                                :: emissionLinesFile
    type            (hdf5Group                                     )                                                :: lines
    type            (hdf5Dataset                                   )                                                :: lineDataset, dataset
    integer                                                                                                         :: i                                , indexAlphaToIron
    logical                                                                                                         :: hasAxisAlphaToIron
    integer         (c_size_t)                                                     , dimension(6          )         :: shapeLines                       , permutation        , &
         &                                                                                                             order
    double precision                                                , allocatable  , dimension(:,:,:,:,:,:)         :: luminosity
    !![
    <constructorAssign variables="cloudyTableFileName, lineNames, indexSpectralShortWavelength, factorFillingVolume, densityHydrogen_, temperature, *accretionDisks_, *blackHoleAccretionRate_, *atomicRecombinationRateRadiative_"/>
    !!]
    
    ! Read the table of emission line luminosities.
    !$ call hdf5Access%set()
    emissionLinesFile=hdf5File(self%cloudyTableFileName,readOnly=.true.)
    lines=emissionLinesFile%openGroup('lines')
    do i=1,size(lineNames)
       if (.not.lines%hasDataset(char(self%lineNames(i)))) call Error_Report('line "'//char(self%lineNames(i))//'" not found'//{introspection:location})
    end do
    ! Read the [α/Fe] axis (if any) of the tabulation.
    call hiiRegionCloudyTableAlphaToIron(emissionLinesFile,self%alphaToIron,indexAlphaToIron,self%referenceGas)
    hasAxisAlphaToIron=indexAlphaToIron > 0
    ! For a tabulation with no [α/Fe] axis, treat [α/Fe] as a fifth dimension of size one.
    if (.not.hasAxisAlphaToIron) indexAlphaToIron=5
    call emissionLinesFile%readDataset('densityHydrogen'    ,self%densityHydrogen    )
    call emissionLinesFile%readDataset('ionizationParameter',self%ionizationParameter)
    call emissionLinesFile%readDataset('metallicity'        ,self%metallicity        )
    call emissionLinesFile%readDataset('spectralIndex'      ,self%spectralIndex      )
    ! Extract indexing into the lines arrays.
    dataset=emissionLinesFile%openDataset('densityHydrogen'    )
    call dataset%readAttribute('index',self%indexDensityHydrogen    )
    dataset=emissionLinesFile%openDataset('ionizationParameter')
    call dataset%readAttribute('index',self%indexIonizationParameter)
    dataset=emissionLinesFile%openDataset('metallicity'        )
    call dataset%readAttribute('index',self%indexMetallicity        )
    ! Get the mass fraction of metals to which the metallicities of the tabulation are relative.
    if (dataset%hasAttribute('metallicityReference')) then
       call dataset%readAttribute('metallicityReference',self%metallicityReference)
    else
       self%metallicityReference=metallicityReferenceGutkin2016
    end if
    dataset=emissionLinesFile%openDataset('spectralIndex'      )
    call dataset%readAttribute('index',self%indexSpectralIndex      )
    ! Offset indexing to Fortran standard (i.e. starting from 1 instead of 0).
    self%indexDensityHydrogen    =self%indexDensityHydrogen    +1
    self%indexIonizationParameter=self%indexIonizationParameter+1
    self%indexMetallicity        =self%indexMetallicity        +1
    self%indexSpectralIndex      =self%indexSpectralIndex      +1
    ! Establish arrays.
    shapeLines(self%indexDensityHydrogen    )=size(self%densityHydrogen    )
    shapeLines(self%indexIonizationParameter)=size(self%ionizationParameter)
    shapeLines(self%indexMetallicity        )=size(self%metallicity        )
    shapeLines(self%indexSpectralIndex      )=size(self%spectralIndex      )
    shapeLines(     indexAlphaToIron        )=size(self%alphaToIron        )
    shapeLines(     6                       )=size(     lineNames          )
    ! Allocate a temporary luminosities array into which we will read data from the table. The dimension ordering here is whatever
    ! ordering was used in the table file. This will be reordered into our preferred, internal order later.
    allocate(luminosity(shapeLines(1),shapeLines(2),shapeLines(3),shapeLines(4),shapeLines(5),shapeLines(6)))
    allocate(self%wavelengths(size(self%lineNames)))
    do i=1,size(self%lineNames)
       if (hasAxisAlphaToIron) then
          call lines%readDatasetStatic(char(self%lineNames(i)),luminosity(:,:,:,:,:,i))
       else
          call lines%readDatasetStatic(char(self%lineNames(i)),luminosity(:,:,:,:,1,i))
       end if
       lineDataset=lines%openDataset(char(self%lineNames(i)))
       call lineDataset%readAttribute('wavelength',self%wavelengths(i))
    end do
    !$ call hdf5Access%unset()
    ! Re-order the luminosities table into our preferred order.
    !! First, allocate our final table array with our preferred ordering of dimensions.
    allocate(                                 &
         &   self%luminosity                  &
         &   (                                &
         &    size(self%spectralIndex      ), &
         &    size(self%metallicity        ), &
         &    size(self%ionizationParameter), &
         &    size(self%densityHydrogen    ), &
         &    size(self%alphaToIron        ), &
         &    size(self%lineNames          )  &
         &   )                                &
         &  )
    !! Construct a permutation - giving, for each dimension of our internal table, the corresponding dimension in the file.
    permutation=[                                &
         &       self%indexSpectralIndex       , &
         &       self%indexMetallicity         , &
         &       self%indexIonizationParameter , &
         &       self%indexDensityHydrogen     , &
         &       int(indexAlphaToIron,c_size_t), &
         &       6_c_size_t                      &
         &      ]
    !! Reorder the table read from file into our internal table. The "order" argument of "reshape()" gives, for each dimension
    !! of the source (i.e. the table read from file), the corresponding dimension of the result (i.e. our internal table). This
    !! is the inverse of the permutation constructed above.
    do i=1,6
       order(permutation(i))=i
    end do
    self%luminosity=reshape(luminosity,shape(self%luminosity),order=order)
    !! Ensure that every axis of the table is in ascending order, as the interpolators require. (The spectral index axis of the
    !! bundled tables is descending.) A descending axis is reversed, along with the corresponding dimension of the table.
    if (Array_Is_Monotonic(self%spectralIndex      ,direction=directionDecreasing)) then
       self%spectralIndex      =Array_Reverse(self%spectralIndex      )
       self%luminosity         =self%luminosity         (size(self%spectralIndex      ):1:-1,:,:,:,:,:)
    end if
    if (Array_Is_Monotonic(self%metallicity        ,direction=directionDecreasing)) then
       self%metallicity        =Array_Reverse(self%metallicity        )
       self%luminosity         =self%luminosity         (:,size(self%metallicity        ):1:-1,:,:,:,:)
    end if
    if (Array_Is_Monotonic(self%ionizationParameter,direction=directionDecreasing)) then
       self%ionizationParameter=Array_Reverse(self%ionizationParameter)
       self%luminosity         =self%luminosity         (:,:,size(self%ionizationParameter):1:-1,:,:,:)
    end if
    if (Array_Is_Monotonic(self%densityHydrogen    ,direction=directionDecreasing)) then
       self%densityHydrogen    =Array_Reverse(self%densityHydrogen    )
       self%luminosity         =self%luminosity         (:,:,:,size(self%densityHydrogen    ):1:-1,:,:)
    end if
    if     (                                                                                &
         &  .not.Array_Is_Monotonic(self%spectralIndex      ,direction=directionIncreasing) &
         &  .or.                                                                            &
         &  .not.Array_Is_Monotonic(self%metallicity        ,direction=directionIncreasing) &
         &  .or.                                                                            &
         &  .not.Array_Is_Monotonic(self%ionizationParameter,direction=directionIncreasing) &
         &  .or.                                                                            &
         &  .not.Array_Is_Monotonic(self%densityHydrogen    ,direction=directionIncreasing) &
         & ) call Error_Report('table axes must be strictly monotonic'//{introspection:location})
    ! Convert parameters and luminosities to logarithmic form.
    self%densityHydrogen    =log10(self%densityHydrogen    )
    self%ionizationParameter=log10(self%ionizationParameter)
    self%metallicity        =log10(self%metallicity        )
    ! Initialize interpolators.
    allocate(self%interpolator_(4))
    self%interpolator_(interpolantsDensity            %ID)=interpolator(self%densityHydrogen    ,extrapolationType=extrapolationTypeFix)
    self%interpolator_(interpolantsIonizationParameter%ID)=interpolator(self%ionizationParameter,extrapolationType=extrapolationTypeFix)
    self%interpolator_(interpolantsMetallicity        %ID)=interpolator(self%metallicity        ,extrapolationType=extrapolationTypeFix)
    self%interpolator_(interpolantsSpectralIndex      %ID)=interpolator(self%spectralIndex      ,extrapolationType=extrapolationTypeFix)
    ! Construct names and descriptions.
    allocate(self%names_       (size(lineNames)))
    allocate(self%descriptions_(size(lineNames)))
    do i=1,size(lineNames)
       self%names_       (i)="luminosityEmissionLineAGN:"//lineNames(i)
       self%descriptions_(i)="Luminosity of the "        //lineNames(i)//" AGN emission line [ergs/s]"
    end do
    self%countLines=size(lineNames)
    return
  end function luminosityEmissionLineAGNConstructorInternal

  subroutine luminosityEmissionLineAGNDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorLuminosityEmissionLineAGN` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout) :: self

    !![
    <objectDestructor name="self%accretionDisks_"                  />
    <objectDestructor name="self%blackHoleAccretionRate_"          />
    <objectDestructor name="self%atomicRecombinationRateRadiative_"/>
    !!]
    return
  end subroutine luminosityEmissionLineAGNDestructor

  function luminosityEmissionLineAGNExtract(self,node,time,instance)
    !!{RST
    Implement an emission line output analysis property extractor.
    !!}
    use            :: Atomic_Rates_Recombination_Radiative, only : recombinationCaseB
    use            :: HII_Region_Cloudy_Tabulations       , only : hiiRegionCloudyAlphaToIronFactors
    use            :: Abundances_Structure                , only : abundances                               , metallicityTypeLogarithmicByMassSolar
    use            :: Galacticus_Nodes                    , only : nodeComponentDisk                        , nodeComponentSpheroid                , nodeComponentBlackHole, treeNode
    use, intrinsic :: ISO_C_Binding                       , only : c_size_t
    use            :: Numerical_Constants_Astronomical    , only : massSolar                                , gigaYear                             , metallicitySolar
    use            :: Numerical_Constants_Atomic          , only : lymanSeriesLimitWavelengthHydrogen_atomic
    use            :: Numerical_Constants_Math            , only : Pi
    use            :: Numerical_Constants_Physical        , only : plancksConstant                          , speedLight
    use            :: Numerical_Constants_Prefixes        , only : hecto                                    , mega                                 , micro
    use            :: Numerical_Constants_Units           , only : metersToAngstroms
    implicit none
    double precision                                                , dimension(:) , allocatable :: luminosityEmissionLineAGNExtract
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout), target      :: self
    type            (treeNode                                      ), intent(inout), target      :: node
    double precision                                                , intent(in   )              :: time
    type            (multiCounter                                  ), intent(inout), optional    :: instance
    class           (nodeComponentDisk                             ), pointer                    :: disk
    class           (nodeComponentSpheroid                         ), pointer                    :: spheroid
    class           (nodeComponentBlackHole                        ), pointer                    :: blackHole
    double precision                                                , parameter                  :: massMinimum          =+1.00d-06
    double precision                                                , parameter                  :: radiusMinimum        =+1.00d-06
    double precision                                                , parameter                  :: frequency0p001Microns=speedLight/( 0.001d0*micro) ! Frequency at  0.001μm in Hz.
    double precision                                                , parameter                  :: frequency0p250Microns=speedLight/( 0.250d0*micro) ! Frequency at  0.250μm in Hz.
    double precision                                                , parameter                  :: frequency10p00Microns=speedLight/(10.000d0*micro) ! Frequency at 10.000μm in Hz.
    double precision                                                , parameter                  :: frequencyLymanLimit  =speedLight/(lymanSeriesLimitWavelengthHydrogen_atomic/metersToAngstroms) ! Frequency at the Lyman limit in Hz.
    type            (abundances                                    ),                            :: abundancesGas
    logical                                                         ,                            :: isPhysical
    integer         (c_size_t                                      ), dimension(0:1,4)           :: interpolateIndex
    double precision                                                , dimension(0:1,4)           :: interpolateFactor
    integer                                                                                      :: indexAlphaToIron
    double precision                                                , dimension(0:1  )           :: factorAlphaToIron
    double precision                                                                             :: weight                                                 
    double precision                                                                             :: luminosityBolometricUnnormalized       , recombinationCoefficient, &
         &                                                                                          rateMassAccretionSpheroid              , rateMassAccretionCGM    , &
         &                                                                                          rateAccretionNuclearStarCluster        , luminosityBolometricAGN , &
         &                                                                                          normalization                          , radiusStromgren         , &
         &                                                                                          radiativeEfficiency                    , rateAccretionBlackHole  , &
         &                                                                                          densityHydrogenLogarithmic             , rateIonizingPhotons     , &
         &                                                                                          ionizationParameterLogarithmic         , massGas                 , &
         &                                                                                          radiusGalaxy                           , metallicityGas          , &
         &                                                                                          ionizationParameterLogarithmicTruncated
    integer                                                                                      :: i                                      , j                       , &
         &                                                                                          k                                      , l                       , &
         &                                                                                          m                                      , line
    !$GLC attributes unused :: instance

    ! Initialize luminosities
    allocate(luminosityEmissionLineAGNExtract(self%countLines))
    luminosityEmissionLineAGNExtract=0.0d0
    ! Retrieve components.
    disk      => node%disk     ()
    spheroid  => node%spheroid ()
    blackHole => node%blackHole()
    ! Extract all required properties.
    abundancesGas  =(disk%abundancesGas()+spheroid%abundancesGas())
    massGas        =(disk%massGas      ()+spheroid%massGas      ())
    radiusGalaxy   =(disk%radius       ()+spheroid%radius       ())
    ! Determine if the host galaxy is physically reasonable. A host with no gas has no narrow line region, so return zero
    ! luminosities.
    isPhysical= massGas      > massMinimum   &
         &     .and.                         &
         &      radiusGalaxy > radiusMinimum
    if (.not.isPhysical) return
    ! Compute the logarithmic metallicity of the gas, relative to the reference metallicity of the tabulation (which differs from the
    ! Solar metallicity used elsewhere in Galacticus).
    call abundancesGas%massToMassFraction(massGas)
    metallicityGas=+abundancesGas%metallicity         (metallicityTypeLogarithmicByMassSolar) &
         &         +log10(                                                                    &
         &                +               metallicitySolar                                    &
         &                /self          %metallicityReference                                &
         &               )
    ! Compute the integral over all frequencies of the unnormalized AGN spectrum. The spectrum is taken from Feltre, Gutkin &
    ! Charlot (2016; MNRAS; 456; 3354; https://ui.adsabs.harvard.edu/abs/2016MNRAS.456.3354F), their equation 5.
    luminosityBolometricUnnormalized=+  frequency0p250Microns**(self%indexSpectralShortWavelength+0.50d0) & ! ⎫ Match normalization of piecewise-power-law at 10.0μm.
         &                           *  frequency10p00Microns**                                  -2.50d0  & ! ⎭ 
         &                           *  frequency10p00Microns**                                  +3.00d0  & ! ⎫ Integral of ν²...
         &                           /                                                            3.00d0  & ! ⎭ ...from 0μm to 10.0μm.
         &                           +  frequency0p250Microns**(self%indexSpectralShortWavelength+0.50d0) & ! } Match normalization of piecewise-power-law at 0.25μm.
         &                           *(                                                                   & ! ⎫ Integral of ν^{-0.5}...
         &                             +frequency0p250Microns**                                   +0.5d0  & ! ⎪ ...from 0.250μm...
         &                             -frequency10p00Microns**                                   +0.5d0  & ! ⎬ ...to 10.0μm.
         &                            )                                                                   & ! ⎪
         &                           /                                                             0.5d0  & ! ⎭
         &                           +(                                                                   & ! ⎫ Integral of ν^α...
         &                             +frequency0p001Microns**(self%indexSpectralShortWavelength+1.00d0) & ! ⎪ ...from 0.001μm...
         &                             -frequency0p250Microns**(self%indexSpectralShortWavelength+1.00d0) & ! ⎬ ...to 0.250μm.
         &                            )                                                                   & ! ⎪
         &                           /                         (self%indexSpectralShortWavelength+1.00d0)   ! ⎭
    ! Find the corresponding normalization constant to unit bolometric luminosity
    normalization=+1.0d0                            &
         &        /luminosityBolometricUnnormalized
    ! Get the hydrogen recombination coefficient (in m³ s⁻¹).
    recombinationCoefficient=+self%atomicRecombinationRateRadiative_%rate(1,1,self%temperature,recombinationCaseB) &
         &                   *micro
    ! Get black hole accretion rates.
    call self%blackHoleAccretionRate_%rateAccretion(blackHole,rateMassAccretionSpheroid,rateMassAccretionCGM,rateAccretionNuclearStarCluster)
    ! Find the total black hole accretion rate in kg s⁻¹.
    rateAccretionBlackHole=+massSolar                         &
         &                 /gigaYear                          &
         &                 *(                                 &
         &                   +rateMassAccretionCGM            &
         &                   +rateMassAccretionSpheroid       &
         &                   +rateAccretionNuclearStarCluster &
         &                 )
    ! Get the radiative efficiency of black hole.
    radiativeEfficiency=self%accretionDisks_%efficiencyRadiative(blackHole,rateMassAccretionSpheroid+rateMassAccretionCGM+rateAccretionNuclearStarCluster)
    ! Compute the bolometric luminosity of AGN in W.
    luminosityBolometricAGN=+rateAccretionBlackHole    &
         &                  *speedLight            **2 &
         &                  *radiativeEfficiency
    ! Return zero luminosities if the bolometric luminosity is non-positive.
    if (luminosityBolometricAGN <= 0.0d0) return
    ! Find the emission rate of ionizing photons, Q_H, in s⁻¹. This is done by integrating over the AGN spectrum: 
    ! ∫_vLy^ν(0.001μm) S_ν/hν dν, where νLy is the frequency at the Lyman limit.
    rateIonizingPhotons=+normalization                                              &
         &              *luminosityBolometricAGN                                    &
         &              /plancksConstant                                            &
         &              *(                                                          &
         &                +frequency0p001Microns**self%indexSpectralShortWavelength &
         &                -frequencyLymanLimit  **self%indexSpectralShortWavelength &
         &               )                                                          &
         &              /                         self%indexSpectralShortWavelength
    ! Calculate the Strömgren radius (equation 3 of Feltre, Gutkin & Charlot (2016; MNRAS; 456; 3354;
    ! https://ui.adsabs.harvard.edu/abs/2016MNRAS.456.3354F), in m.
    radiusStromgren=+(                                   &
         &            +3.0d0                             &
         &            *rateIonizingPhotons               &
         &            /(                                 &
         &              +4.0d0                           &
         &              *Pi                              &
         &              *(self%densityHydrogen_*mega)**2 &
         &              *self%factorFillingVolume        &
         &              *recombinationCoefficient        &
         &             )                                 &
         &           )**(1.0d0/3.0d0)
    ! Compute the ionization parameter.
    ionizationParameterLogarithmic=log10(                       &
         &                               +rateIonizingPhotons   &
         &                               /4.0d0                 &
         &                               /Pi                    &
         &                               /radiusStromgren**2    &
         &                               /self%densityHydrogen_ &
         &                               /mega                  &
         &                               /speedLight            &
         &                              )
    ! Find the logarithmic density.
    densityHydrogenLogarithmic=log10(self%densityHydrogen_)
    ! Truncate properties to table bounds where necessary to avoid unphysical extrapolations.
    if      (metallicityGas                  < self%metallicity       (1                             )) then
      metallicityGas                 =self%metallicity        (1                             )
    else if (metallicityGas                  > self%metallicity       (size(self%metallicity        ))) then
       metallicityGas                =self%metallicity        (size(self%metallicity        ))
    end if
    if      (ionizationParameterLogarithmic < self%ionizationParameter(1                             )) then
       ionizationParameterLogarithmicTruncated=self%ionizationParameter(1                             )
    else if (ionizationParameterLogarithmic > self%ionizationParameter(size(self%ionizationParameter))) then
       ionizationParameterLogarithmicTruncated=self%ionizationParameter(size(self%ionizationParameter))
    else
       ionizationParameterLogarithmicTruncated=ionizationParameterLogarithmic
    end if
    ! Find interpolating factors in all four interpolants, preventing extrapolation beyond the tabulated ranges.
    call self%interpolator_(interpolantsDensity            %ID)%linearFactors(densityHydrogenLogarithmic             ,interpolateIndex(0,interpolantsDensity            %ID),interpolateFactor(:,interpolantsDensity            %ID))
    call self%interpolator_(interpolantsIonizationParameter%ID)%linearFactors(ionizationParameterLogarithmicTruncated,interpolateIndex(0,interpolantsIonizationParameter%ID),interpolateFactor(:,interpolantsIonizationParameter%ID))
    call self%interpolator_(interpolantsMetallicity        %ID)%linearFactors(metallicityGas                         ,interpolateIndex(0,interpolantsMetallicity        %ID),interpolateFactor(:,interpolantsMetallicity        %ID))
    call self%interpolator_(interpolantsSpectralIndex      %ID)%linearFactors(self%indexSpectralShortWavelength      ,interpolateIndex(0,interpolantsSpectralIndex      %ID),interpolateFactor(:,interpolantsSpectralIndex      %ID))
    interpolateIndex (1,:)=interpolateIndex(0,:)+1
    interpolateFactor     =max(min(interpolateFactor,1.0d0),0.0d0)
    ! Find interpolating factors in [α/Fe] (clamped to the tabulated range), using the [α/Fe] of the gas. With no [α/Fe] axis
    ! the gas reference pattern is not constructed (and is not needed).
    if (size(self%alphaToIron) > 1) then
       call hiiRegionCloudyAlphaToIronFactors(self%alphaToIron,abundancesGas%ratioAlphaToIron(self%referenceGas),indexAlphaToIron,factorAlphaToIron)
    else
       call hiiRegionCloudyAlphaToIronFactors(self%alphaToIron,0.0d0                                            ,indexAlphaToIron,factorAlphaToIron)
    end if
    ! Iterate over lines.
    do line=1,size(self%luminosity,dim=6)
       ! Interpolate in all five interpolants.
       do m=0,1
          if (factorAlphaToIron(m) == 0.0d0) cycle
          do i=0,1
             do j=0,1
                do k=0,1
                   do l=0,1
                      weight                                =+                interpolateFactor(i   ,1)         &
                           &                                 *                interpolateFactor(j   ,2)         &
                           &                                 *                interpolateFactor(k   ,3)         &
                           &                                 *                interpolateFactor(l   ,4)         &
                           &                                 *                factorAlphaToIron(m     )
                      luminosityEmissionLineAGNExtract(line)=+luminosityEmissionLineAGNExtract (line  )         &
                           &                                 +weight                                            &
                           &                                 *4.0d0*Pi*(radiusStromgren*hecto)**2               & ! The tabulated quantity is the energy radiated by a unit area
                           &                                 *10.0d0**(                                         & ! of cloud into 4π sr (erg cm⁻² s⁻¹). Multiply by the area of
                           &                                           +ionizationParameterLogarithmic          & ! the Strömgren sphere, 4π r², to convert to luminosity.
                           &                                           -ionizationParameterLogarithmicTruncated &
                           &                                          )                                         &
                           &                                 *self%luminosity(                                  &
                           &                                                  interpolateIndex (l   ,4),        &
                           &                                                  interpolateIndex (k   ,3),        &
                           &                                                  interpolateIndex (j   ,2),        &
                           &                                                  interpolateIndex (i   ,1),        &
                           &                                                  indexAlphaToIron+m       ,        &
                           &                                                  line                              &
                           &                                                 )
                   end do
                end do
             end do
          end do
       end do
    end do
    return
  end function luminosityEmissionLineAGNExtract

  integer function luminosityEmissionLineAGNElementCount(self,time)
    !!{RST
    Return the number of elements in the ``luminosityEmissionLineAGN`` property extractor.
    !!}
    implicit none
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout) :: self
    double precision                                         , intent(in   ) :: time
    !$GLC attributes unused :: time

    luminosityEmissionLineAGNElementCount=self%countLines
    return
  end function luminosityEmissionLineAGNElementCount

  subroutine luminosityEmissionLineAGNNames(self,time,names)
    !!{RST
    Return the names of the ``emissionLines``.
    !!}
    use :: Galactic_Structure_Options, only : enumerationComponentTypeDecode
    implicit none
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout)                            :: self
    double precision                                         , intent(in   )                            :: time
    type            (varying_string                         ), intent(inout), dimension(:), allocatable :: names
    !$GLC attributes unused :: time

    allocate(names(self%countLines))
    names=self%names_
    return
  end subroutine luminosityEmissionLineAGNNames

  subroutine luminosityEmissionLineAGNDescriptions(self,time,descriptions)
    !!{RST
    Return descriptions of the ``emission line luminosity`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout)                             :: self
    double precision                                         , intent(in   )                             :: time
    type            (varying_string                         ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: self, time

    allocate(descriptions(self%countLines))
    descriptions=self%descriptions_
    return
  end subroutine luminosityEmissionLineAGNDescriptions

  function luminosityEmissionLineAGNUnitsInSI(self,time) result(unitsInSI)
    !!{RST
    Return the units of the ``luminosityEmissionLineAGN`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Units, only : ergs
    implicit none
    double precision                                         , allocatable  , dimension(:) :: unitsInSI
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout)               :: self
    double precision                                         , intent(in   )               :: time
    !$GLC attributes unused :: time

    allocate(unitsInSI(self%countLines))
    unitsInSI=ergs
    return
  end function luminosityEmissionLineAGNUnitsInSI
 
  subroutine luminosityEmissionLineAGNMetaData(self,node,indexProperty,metaDataRank0,metaDataRank1)
    !!{RST
    Interface for tuple property meta-data.
    !!}
    implicit none
    class  (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout) :: self
    type   (treeNode                               ), intent(inout) :: node
    integer                                         , intent(in   ) :: indexProperty
    type   (doubleDictionary                       ), intent(inout) :: metaDataRank0
    type   (rank1DoubleDictionary                  ), intent(inout) :: metaDataRank1
    !$GLC attributes unused :: node, metaDataRank1

    call metaDataRank0%set('wavelength',self%wavelengths(indexProperty))
    return
  end subroutine luminosityEmissionLineAGNMetaData

  function luminosityEmissionLineAGNUnits(self,time) result(units)
    !!{RST
    Return the units of the luminosityEmissionLineAGN properties.
    !!}
    use :: Units_MetaData, only : unitType
    implicit none
    type            (unitType                               ), dimension(:), allocatable :: units
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout)             :: self
    double precision                                         , intent(in   )             :: time
    double precision                                         , dimension(:), allocatable :: siValues
    integer                                                                              :: i

    siValues=self%unitsInSI(time)
    allocate(units(size(siValues)))
    do i=1,size(siValues)
       units(i)=unitType(siValues(i),description='erg s⁻¹',quantity='erg/s')
    end do
    return
  end function luminosityEmissionLineAGNUnits

  function luminosityEmissionLineAGNQuantity(self) result(quantity)
    !!{RST
    Return the class of the emission line luminosity property: a luminosity, as for the emission line luminosities of star
    forming regions, so that the two may be combined (e.g. attenuated together by dust).
    !!}
    use :: Output_Analyses_Options, only : outputAnalysisPropertyQuantityLuminosity
    implicit none
    type (enumerationOutputAnalysisPropertyQuantityType )                :: quantity
    class(nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout) :: self
    !$GLC attributes unused :: self

    quantity=outputAnalysisPropertyQuantityLuminosity
    return
  end function luminosityEmissionLineAGNQuantity

  logical function luminosityEmissionLineAGNSupportsAttenuation(self) result(supportsAttenuation)
    !!{RST
    Return true: active galactic nucleus emission line luminosities can be decomposed for attenuation by dust.
    !!}
    implicit none
    class(nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout) :: self
    !$GLC attributes unused :: self

    supportsAttenuation=.true.
    return
  end function luminosityEmissionLineAGNSupportsAttenuation

  function luminosityEmissionLineAGNDecompose(self,node,time,request) result(decomposition)
    !!{RST
    Decompose active galactic nucleus emission line luminosities into parcels of emission which may be attenuated
    separately---one parcel per line.

    The parcels are attributed to the black hole component and marked as nebular in origin: the lines are
    recombination lines from gas photoionized by the accretion disk, but the emitting gas lies at the very center of
    the galaxy. That placement is what distinguishes them for the purposes of dust attenuation, since light from the
    center traverses the whole column of the host rather than the fraction a typical star sees, and it is why an
    attenuator which derives its optical depth from the properties of a *stellar* component will decline to attenuate
    them.

    Age is not meaningful for this emission---it is not powered by a stellar population---so each parcel is marked as
    arising at zero age, which subjects it to any birth cloud component of the attenuator. That is the conservative
    choice: emission from the nucleus is at least as obscured as that from young stars.
    !!}
    use :: Dust_Attenuation_Descriptors, only : emissionSourceNebular
    use :: Galactic_Structure_Options  , only : componentTypeBlackHole
    implicit none
    type            (luminosityDecomposition                )                              :: decomposition
    class           (nodePropertyExtractorLuminosityEmissionLineAGN), intent(inout), target       :: self
    type            (treeNode                               ), intent(inout), target       :: node
    double precision                                         , intent(in   )               :: time
    type            (decompositionRequest                   ), intent(in   )               :: request
    double precision                                         , allocatable  , dimension(:) :: luminosity
    integer                                                                                :: iLine
    !$GLC attributes unused :: request

    luminosity=self%extract(node,time)
    call decomposition%initialize(self%countLines,self%countLines)
    do iLine=1,self%countLines
       decomposition%luminosities(iLine)              =luminosity     (iLine)
       decomposition%elementIndex(iLine)              =iLine
       decomposition%descriptors (iLine)%wavelength   =self%wavelengths(iLine)
       decomposition%descriptors (iLine)%componentType=componentTypeBlackHole
       decomposition%descriptors (iLine)%sourceType   =emissionSourceNebular
       decomposition%descriptors (iLine)%ageMinimum   =0.0d0
       decomposition%descriptors (iLine)%ageMaximum   =0.0d0
    end do
    return
  end function luminosityEmissionLineAGNDecompose
