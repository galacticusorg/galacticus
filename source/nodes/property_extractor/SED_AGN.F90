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
  Implements a property extractor class for the SED of the AGN.
  !!}
  use :: Cosmology_Functions   , only : cosmologyFunctionsClass
  use :: Accretion_Disk_Spectra, only : accretionDiskSpectraClass
  use :: Output_Times          , only : outputTimesClass

  !![
  <nodePropertyExtractor name="nodePropertyExtractorSEDAGN" docformat="rst">
    <description>
    A property extractor class for the SED of the AGN. The spectrum is computed using the provided :galacticus-class:`accretionDiskSpectraClass` object, and will be output between wavelengths ``[wavelengthMinimum]`` and ``[wavelengthMaximum]``. If ``[resolution]`` is set to a positive value then this specifies the resolution, :math:`\lambda/\Delta\lambda`, at which to compute the SED. If ``[resolution]`` is non-positive then the SED will be output at the full native resolution provided by the :galacticus-class:`accretionDiskSpectraClass` object. The frame for the SED, ``rest`` or ``observed``, is specified by ``[frame]``. Note that using ``observed`` merely means that the extracted spectrum is evaluated at wavelength :math:`\lambda_\mathrm{r} = \lambda_\mathrm{o} / (1+z)` where :math:`\lambda_\mathrm{o}` is the observed wavelength (and is the wavelength returned by the `columnDescriptions` method), :math:`\lambda_\mathrm{r}` is the rest-frame wavelength, and :math:`z` is redshift---*no adjustment* is made for the boost in observed flux due to the :math:`\mathrm{d}\lambda_\mathrm{o}/\mathrm{d}\lambda_\mathrm{r}` term which appears when computing observed-frame fluxes.
    </description>
  </nodePropertyExtractor>
  !!]
  type, extends(nodePropertyExtractorArray) :: nodePropertyExtractorSEDAGN
     !!{RST
     A property extractor class for the SED of the AGN.
     !!}
     private
     class           (cosmologyFunctionsClass  ), pointer                   :: cosmologyFunctions_   => null()
     class           (accretionDiskSpectraClass), pointer                   :: accretionDiskSpectra_ => null()
     class           (outputTimesClass         ), pointer                   :: outputTimes_          => null()
     integer                                                                :: countWavelengths
     double precision                           , allocatable, dimension(:) :: wavelengths_
     double precision                                                       :: wavelengthMinimum              , wavelengthMaximum, &
          &                                                                    resolution                     , factorWavelength
     type            (enumerationFrameType     )                            :: frame
   contains
     !![
     <methods docformat="rst">
       <method description="Return an array of the wavelengths at which the SED is computed." method="wavelengths"          />
       <method description="Return true if the SED is computed in the rest frame."            method="isRestFrame"          />
       <method description="Return true if the SED includes the emission of the dusty torus." method="includesTorusEmission"/>
     </methods>
     !!]
     final     ::                          sedAGNDestructor
     procedure :: wavelengths           => sedAGNWavelengths
     procedure :: columnDescriptions    => sedAGNColumnDescriptions
     procedure :: size                  => sedAGNSize
     procedure :: elementCount          => sedAGNElementCount
     procedure :: extract               => sedAGNExtract
     procedure :: names                 => sedAGNNames
     procedure :: descriptions          => sedAGNDescriptions
     procedure :: unitsInSI             => sedAGNUnitsInSI
     procedure :: units                 => sedAGNUnits
     procedure :: isRestFrame           => sedAGNIsRestFrame
     procedure :: supportsAttenuation   => sedAGNSupportsAttenuation
     procedure :: includesTorusEmission => sedAGNIncludesTorusEmission
     procedure :: decompose             => sedAGNDecompose
  end type nodePropertyExtractorSEDAGN
  
  interface nodePropertyExtractorSEDAGN
     !!{RST
     Constructors for the :galacticus-class:`nodePropertyExtractorSEDAGN` property extractor class.
     !!}
     module procedure sedAGNConstructorParameters
     module procedure sedAGNConstructorInternal
  end interface nodePropertyExtractorSEDAGN
      
contains

  function sedAGNConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`nodePropertyExtractorSEDAGN` property extractor class which takes a parameter set as input.
    !!}
    use :: Input_Parameters              , only : inputParameters
    use :: Stellar_Luminosities_Structure, only : enumerationFrameEncode
    implicit none
    type            (nodePropertyExtractorSEDAGN)                :: self
    type            (inputParameters            ), intent(inout) :: parameters
    class           (cosmologyFunctionsClass    ), pointer       :: cosmologyFunctions_
    class           (accretionDiskSpectraClass  ), pointer       :: accretionDiskSpectra_
    class           (outputTimesClass           ), pointer       :: outputTimes_
    type            (varying_string             )                :: frame
    double precision                                             :: wavelengthMinimum    , wavelengthMaximum, &
         &                                                          resolution
    
    !![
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
      computed at the full resolution provided by the :galacticus-class:`accretionDiskSpectraClass` object. In the observed frame
      the wavelengths of a full-resolution SED depend on the time, so it can be output only at output times: lightcone and
      trajectory output of an observed-frame SED require a positive resolution.
      </description>
    </inputParameter>
    <objectBuilder class="accretionDiskSpectra" name="accretionDiskSpectra_" source="parameters"/>
    <objectBuilder class="cosmologyFunctions"   name="cosmologyFunctions_"   source="parameters"/>
    <objectBuilder class="outputTimes"          name="outputTimes_"          source="parameters"/>
    !!]
    self=nodePropertyExtractorSEDAGN(enumerationFrameEncode(char(frame),includesPrefix=.false.),wavelengthMinimum,wavelengthMaximum,resolution,cosmologyFunctions_,accretionDiskSpectra_,outputTimes_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"  />
    <objectDestructor name="accretionDiskSpectra_"/>
    <objectDestructor name="outputTimes_"         />
    !!]
    return
  end function sedAGNConstructorParameters

  function sedAGNConstructorInternal(frame,wavelengthMinimum,wavelengthMaximum,resolution,cosmologyFunctions_,accretionDiskSpectra_,outputTimes_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`nodePropertyExtractorSEDAGN` property extractor class.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (nodePropertyExtractorSEDAGN)                        :: self
    type            (enumerationFrameType       ), intent(in   )         :: frame
    class           (accretionDiskSpectraClass  ), intent(in   ), target :: accretionDiskSpectra_
    class           (cosmologyFunctionsClass    ), intent(in   ), target :: cosmologyFunctions_
    class           (outputTimesClass           ), intent(in   ), target :: outputTimes_
    double precision                             , intent(in   )         :: wavelengthMinimum    , wavelengthMaximum, &
         &                                                                  resolution
    !![
    <constructorAssign variables="frame, wavelengthMinimum, wavelengthMaximum, resolution, *cosmologyFunctions_, *accretionDiskSpectra_, *outputTimes_"/>
    !!]
    
    if (resolution > 0.0d0) then
       ! Compute the factor by which the minimum/maximum wavelength in a resolution element differ from the central wavelength.
       self%factorWavelength=(1.0d0+sqrt(1.0d0+4.0d0*resolution**2))/2.0d0/resolution
    else
       ! Get lists of all wavelengths available for the spectrum.
       call self%accretionDiskSpectra_%wavelengths(self%countWavelengths,self%wavelengths_)
    end if
    return
  end function sedAGNConstructorInternal

  subroutine sedAGNDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`nodePropertyExtractorSEDAGN` property extractor class.
    !!}
    implicit none
    type(nodePropertyExtractorSEDAGN), intent(inout) :: self
    
    !![
    <objectDestructor name="self%accretionDiskSpectra_"/>
    <objectDestructor name="self%cosmologyFunctions_"  />
    <objectDestructor name="self%outputTimes_"         />
    !!]
    return
  end subroutine sedAGNDestructor

  integer function sedAGNElementCount(self,time)
    !!{RST
    Return the number of elements in the ``sedAGN`` property extractors.
    !!}
    implicit none
    class           (nodePropertyExtractorSEDAGN), intent(inout) :: self
    double precision                             , intent(in   ) :: time
    !$GLC attributes unused :: self, time

    sedAGNElementCount=1
    return
  end function sedAGNElementCount

  function sedAGNSize(self,time) result(size)
    !!{RST
    Return the number of array elements in the ``sedAGN`` property extractors.
    !!}
    use :: Error                         , only : Error_Report
    use :: Stellar_Luminosities_Structure, only : frameRest   , frameObserved 
    implicit none
    integer         (c_size_t                   )                              :: size
    class           (nodePropertyExtractorSEDAGN), intent(inout)               :: self
    double precision                             , intent(in   )               :: time
    logical                                      , allocatable  , dimension(:) :: selection
    double precision                                                           :: expansionFactor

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
          size           =0_c_size_t
          call Error_Report('unknown frame'//{introspection:location})
       end select
       size=count(selection)
    else
       ! The number of wavelengths must be computed.
       size=int(log(self%wavelengthMaximum/self%wavelengthMinimum)/log(self%factorWavelength)/2.0d0)+1
    end if
    return
  end function sedAGNSize

  function sedAGNExtract(self,node,time,instance) result(sed)
    !!{RST
    Implement a ``sedAGN`` property extractor.
    !!}
    use :: Error                         , only : Error_Report
    use :: Stellar_Luminosities_Structure, only : frameRest   , frameObserved
    implicit none
    double precision                             , dimension(:,:), allocatable :: sed
    class           (nodePropertyExtractorSEDAGN), intent(inout) , target      :: self
    type            (treeNode                   ), intent(inout) , target      :: node
    double precision                             , intent(in   )               :: time
    type            (multiCounter               ), intent(inout) , optional    :: instance
    double precision                             , dimension(:  ), allocatable :: wavelengths
    integer         (c_size_t                   )                              :: countWavelengths, i
    double precision                                                           :: expansionFactor
    !$GLC attributes unused :: instance

    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=0.0d0
       call Error_Report('unknown frame'//{introspection:location})
    end select
    countWavelengths=self%size(time)
    allocate(sed        (countWavelengths,1))
    allocate(wavelengths(countWavelengths  ))
    ! Get wavelengths and shift them to the rest frame of the AGN if necessary.
    wavelengths=+self%wavelengths    (time) &
         &      *     expansionFactor
    ! Evaluate the SEDAGN at each wavelength.
    do i=1,countWavelengths
       sed(i,1)=self%accretionDiskSpectra_%spectrum(node,wavelengths(i))
    end do
    return
  end function sedAGNExtract

  subroutine sedAGNNames(self,names,time)
    !!{RST
    Return the names of the ``sedAGN`` properties.
    !!}
    implicit none
    class           (nodePropertyExtractorSEDAGN), intent(inout)                             :: self
    double precision                             , intent(in   ), optional                   :: time
    type            (varying_string             ), intent(inout), dimension(:) , allocatable :: names
    !$GLC attributes unused :: self, time

    allocate(names(1))
    names(1)="agnSED"
    return
  end subroutine sedAGNNames

  subroutine sedAGNDescriptions(self,descriptions,time)
    !!{RST
    Return descriptions of the ``agnSED`` property.
    !!}
    implicit none
    class           (nodePropertyExtractorSEDAGN), intent(inout)                             :: self
    double precision                             , intent(in   ), optional                   :: time
    type            (varying_string             ), intent(inout), dimension(:) , allocatable :: descriptions
    !$GLC attributes unused :: self, time

    allocate(descriptions(1))
    descriptions(1)="Spectral energy density (SED), dL/dν for the AGN [L☉ Hz⁻¹]."
    return
  end subroutine sedAGNDescriptions

  function sedAGNWavelengths(self,time) result(wavelengths)
    !!{RST
    Return wavelengths at which the SED is tabulated.
    !!}
    use :: Error                         , only : Error_Report
    use :: Stellar_Luminosities_Structure, only : frameRest   , frameObserved
    implicit none
    double precision                             , dimension(:) , allocatable :: wavelengths
    class           (nodePropertyExtractorSEDAGN), intent(inout)              :: self
    double precision                             , intent(in   )              :: time
    integer         (c_size_t                   )                             :: i          , j
    double precision                                                          :: wavelength , expansionFactor

    allocate(wavelengths(self%size(time)))
    j=0
    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=0.0d0
       call Error_Report('unknown frame'//{introspection:location})
    end select
    do i=1,size(wavelengths)
       if (self%resolution < 0.0d0) then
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
       wavelengths(i)=wavelength
    end do
    return
  end function sedAGNWavelengths

  subroutine sedAGNColumnDescriptions(self,descriptions,values,valuesDescription,valuesUnits,time)
    !!{RST
    Return column descriptions of the ``sedAGN`` property.
    !!}
    use :: Error                         , only : Error_Report
    use :: Numerical_Comparison          , only : Values_Agree
    use :: Numerical_Constants_Units     , only : metersToAngstroms
    use :: Stellar_Luminosities_Structure, only : frameObserved
    implicit none
    class           (nodePropertyExtractorSEDAGN), intent(inout)                            :: self
    double precision                             , intent(in   ), optional                  :: time
    type            (varying_string             ), intent(inout), dimension(:), allocatable :: descriptions
    double precision                             , intent(inout), dimension(:), allocatable :: values 
    type            (varying_string             ), intent(  out)                            :: valuesDescription
    type            (unitType                   ), intent(  out)                            :: valuesUnits
    integer         (c_size_t                   )                                           :: i                , indexOutput
    character       (len=18                     )                                           :: label

    ! At full resolution in the observed frame the SED is tabulated at those of the wavelengths of the accretion disk spectra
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
    valuesUnits      =unitType(1.0d0/metersToAngstroms,"Angstroms","angstroms",.false.)
    return
  end subroutine sedAGNColumnDescriptions

  function sedAGNUnitsInSI(self,time) result(unitsInSI)
    !!{RST
    Return the units of the ``sedAGN`` properties in the SI system.
    !!}
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    implicit none
    double precision                             , allocatable  , dimension(:) :: unitsInSI
    class           (nodePropertyExtractorSEDAGN), intent(inout)               :: self
    double precision                             , intent(in   ), optional     :: time
    !$GLC attributes unused :: self, time

    allocate(unitsInSI(1))
    unitsInSI(1)=luminositySolar
    return
  end function sedAGNUnitsInSI

  logical function sedAGNIsRestFrame(self) result(isRestFrame)
    !!{RST
    Return true if the SED is computed in the rest frame.
    !!}
    use :: Stellar_Luminosities_Structure, only : frameRest
    implicit none
    class(nodePropertyExtractorSEDAGN), intent(inout) :: self

    isRestFrame=self%frame == frameRest
    return
  end function sedAGNIsRestFrame

  logical function sedAGNSupportsAttenuation(self) result(supportsAttenuation)
    !!{RST
    Return true, since the SED of the AGN can be decomposed into parcels of emission which dust may attenuate.
    !!}
    implicit none
    class(nodePropertyExtractorSEDAGN), intent(inout) :: self
    !$GLC attributes unused :: self

    supportsAttenuation=.true.
    return
  end function sedAGNSupportsAttenuation

  logical function sedAGNIncludesTorusEmission(self) result(includesTorusEmission)
    !!{RST
    Return true if the spectrum of the accretion disk already includes the emission of the dusty torus around the AGN, in
    which case it must not be attenuated by a model of that torus.
    !!}
    implicit none
    class(nodePropertyExtractorSEDAGN), intent(inout) :: self

    includesTorusEmission=self%accretionDiskSpectra_%includesTorusEmission()
    return
  end function sedAGNIncludesTorusEmission

  function sedAGNDecompose(self,node,time,request) result(decomposition)
    !!{RST
    Decompose the SED of the AGN into parcels of emission which may be attenuated by dust: one parcel at each wavelength,
    emitted by the accretion disk of the black hole. The age of the emission is left unresolved, so attenuators which
    distinguish young populations---birth clouds, for example---treat it as old.
    !!}
    use :: Dust_Attenuation_Descriptors  , only : emissionSourceAccretionDisk
    use :: Error                         , only : Error_Report
    use :: Galactic_Structure_Options    , only : componentTypeBlackHole
    use :: Stellar_Luminosities_Structure, only : frameObserved              , frameRest
    implicit none
    type            (luminosityDecomposition    )                             :: decomposition
    class           (nodePropertyExtractorSEDAGN), intent(inout), target      :: self
    type            (treeNode                   ), intent(inout), target      :: node
    double precision                             , intent(in   )              :: time
    type            (decompositionRequest       ), intent(in   )              :: request
    double precision                             , dimension(:) , allocatable :: wavelengths
    double precision                                                          :: expansionFactor
    integer         (c_size_t                   )                             :: countWavelengths
    integer                                                                   :: i
    !$GLC attributes unused :: request

    select case (self%frame%ID)
    case (frameRest    %ID)
       expansionFactor=1.0d0
    case (frameObserved%ID)
       expansionFactor=self%cosmologyFunctions_%expansionFactor(time)
    case default
       expansionFactor=1.0d0
       call Error_Report('unknown frame'//{introspection:location})
    end select
    countWavelengths=self%size(time)
    ! Dust acts in the rest frame of the emitting galaxy.
    wavelengths=self%wavelengths(time)*expansionFactor
    call decomposition%initialize(int(countWavelengths),int(countWavelengths))
    do i=1,int(countWavelengths)
       decomposition%luminosities(i)              =self%accretionDiskSpectra_%spectrum(node,wavelengths(i))
       decomposition%elementIndex(i)              =i
       decomposition%descriptors (i)%wavelength   =wavelengths(i)
       decomposition%descriptors (i)%componentType=componentTypeBlackHole
       decomposition%descriptors (i)%sourceType   =emissionSourceAccretionDisk
    end do
    return
  end function sedAGNDecompose

  function sEDAGNUnits(self,time) result(units)
    !!{RST
    Return the units of the sEDAGN properties.
    !!}
    use :: Numerical_Constants_Astronomical, only : luminositySolar
    use :: Units_MetaData                  , only : unitType
    implicit none
    type            (unitType                   ), dimension(:), allocatable :: units
    class           (nodePropertyExtractorSEDAGN), intent(inout)             :: self
    double precision                             , intent(in   ), optional   :: time
    !$GLC attributes unused :: self, time

    allocate(units(1))
    units(1)=unitType(luminositySolar,description='L☉',quantity='solLum')
    return
  end function sEDAGNUnits
