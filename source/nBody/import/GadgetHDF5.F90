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

!!{RST
Implements an N-body data importer for Gadget HDF5 files.
!!}

  use :: Cosmology_Parameters, only : cosmologyParametersClass
  use :: IO_HDF5             , only : hdf5File                , hdf5Group, hdf5Dataset

  !![
  <nbodyImporter name="nbodyImporterGadgetHDF5" docformat="rst">
   <description>
   An importer for N-body simulation data in Gadget HDF5 format, reading particle positions, velocities, and masses for a selected particle type from a structured HDF5 file. The input file is set by ``[fileName]``, with physical unit conversions via ``[unitMassInSI]``, ``[unitLengthInSI]``, and ``[unitVelocityInSI]``, and particle type by ``[particleType]``.
   </description>
   <runTimeFileDependencies paths="fileName"/>
  </nbodyImporter>
  !!]
  type, extends(nbodyImporterClass) :: nbodyImporterGadgetHDF5
     !!{RST
     An importer for Gadget HDF5 files.
     !!}
     private
     class           (cosmologyParametersClass), pointer :: cosmologyParameters_ => null()
     type            (varying_string          )          :: fileName                      , label
     type            (hdf5File                )          :: file
     integer                                             :: particleType
     double precision                                    :: lengthSoftening               , unitMassInSI    , &
          &                                                 unitLengthInSI                , unitVelocityInSI
     logical                                             :: isCosmological
   contains
     final     ::           gadgetHDF5Destructor
     procedure :: import => gadgetHDF5Import
     procedure :: isHDF5 => gadgetHDF5IsHDF5
  end type nbodyImporterGadgetHDF5

  interface nbodyImporterGadgetHDF5
     !!{RST
     Constructors for the :galacticus-class:`nbodyImporterGadgetHDF5` N-body importer class.
     !!}
     module procedure gadgetHDF5ConstructorParameters
     module procedure gadgetHDF5ConstructorInternal
  end interface nbodyImporterGadgetHDF5

contains

  function gadgetHDF5ConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`nbodyImporterGadgetHDF5` N-body importer class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nbodyImporterGadgetHDF5 )                :: self
    class           (cosmologyParametersClass), pointer       :: cosmologyParameters_
    type            (inputParameters         ), intent(inout) :: parameters
    integer                                                   :: particleType
    double precision                                          :: lengthSoftening     , unitMassInSI    , &
         &                                                       unitLengthInSI      , unitVelocityInSI
    type            (varying_string          )                :: fileName            , label
    logical                                                   :: isCosmological

    !![
    <inputParameter docformat="rst">
      <name>fileName</name>
      <source>parameters</source>
      <description>
      The name of the file to read.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>label</name>
      <source>parameters</source>
      <description>
      A label for the simulation
      </description>
      <defaultValue>var_str('primary')</defaultValue>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>particleType</name>
      <source>parameters</source>
      <description>
      The particle type to read from the Gadget HDF5 file.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>lengthSoftening</name>
      <source>parameters</source>
      <description>
      The gravitational softening length of the simulation, in the units set by ``[unitLengthInSI]`` (times :math:`h^{-1}` if
      ``[isCosmological]`` is true). It is converted to Mpc and stored as the ``lengthSoftening`` attribute of the imported
      simulation.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>unitMassInSI</name>
      <source>parameters</source>
      <description>
      The mass unit expressed in the SI system.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>unitLengthInSI</name>
      <source>parameters</source>
      <description>
      The length unit expressed in the SI system.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>unitVelocityInSI</name>
      <source>parameters</source>
      <description>
      The velocity unit expressed in the SI system.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>isCosmological</name>
      <source>parameters</source>
      <description>
      Set to true if this is a cosmological simulation, false otherwise.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nbodyImporterGadgetHDF5(fileName,label,particleType,lengthSoftening,unitMassInSI,unitLengthInSI,unitVelocityInSI,isCosmological,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function gadgetHDF5ConstructorParameters

  function gadgetHDF5ConstructorInternal(fileName,label,particleType,lengthSoftening,unitMassInSI,unitLengthInSI,unitVelocityInSI,isCosmological,cosmologyParameters_) result (self)
    !!{RST
    Internal constructor for the :galacticus-class:`nbodyImporterGadgetHDF5` N-body importer class.
    !!}
    implicit none
    type            (nbodyImporterGadgetHDF5 )                        :: self
    type            (varying_string          ), intent(in   )         :: fileName            , label
    integer                                   , intent(in   )         :: particleType
    double precision                          , intent(in   )         :: lengthSoftening     , unitMassInSI   , &
         &                                                               unitLengthInSI      ,unitVelocityInSI
    logical                                   , intent(in   )         :: isCosmological
    class           (cosmologyParametersClass), intent(in   ), target :: cosmologyParameters_
    !![
    <constructorAssign variables="fileName, label, particleType, lengthSoftening, unitMassInSI, unitLengthInSI, unitVelocityInSI, isCosmological, *cosmologyParameters_"/>
    !!]

    return
  end function gadgetHDF5ConstructorInternal

  subroutine gadgetHDF5Destructor(self)
    !!{RST
    Destructor for Gadget HDF5 importer class.
    !!}
    implicit none
    type(nbodyImporterGadgetHDF5), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine gadgetHDF5Destructor

  subroutine gadgetHDF5Import(self,simulations)
    !!{RST
    Import data from a Gadget HDF5 file.
    !!}
    use :: Cosmology_Parameters            , only : hubbleUnitsLittleH
    use :: Error                           , only : Error_Report                  , Error_Report_Allocation_Failure
    use :: Dictionaries                    , only : rank1IntegerSizeTPtrDictionary, rank2IntegerSizeTPtrDictionary , rank1DoublePtrDictionary, rank2DoublePtrDictionary, &
         &                                          doubleDictionary              , varyingStringDictionary        , integerSizeTDictionary  , genericDictionary
    use :: Numerical_Constants_Astronomical, only : massSolar                     , megaParsec
    use :: Numerical_Constants_Prefixes    , only : kilo
    implicit none
    class           (nbodyImporterGadgetHDF5), intent(inout)                              :: self
    type            (nBodyData              ), intent(  out), allocatable, dimension(:  ) :: simulations
    double precision                                                     , dimension(6  ) :: massParticleType
    double precision                                        , pointer    , dimension(:,:) :: position             , velocity            , &
         &                                                                                   sampleWeight
    integer         (c_size_t               )               , allocatable, dimension(:,:) :: weight
    integer         (c_size_t               )               , pointer    , dimension(:,:) :: boundStatus
    integer         (c_size_t               )               , pointer    , dimension(:  ) :: particleID
    integer         (c_size_t               )                                             :: countParticles       , countBootstrapSample
    integer                                                                               :: allocErr
    character       (len=9                  )                                             :: particleGroupName
    type            (hdf5Group              )                                             :: header
    type            (hdf5Dataset            )                                             :: dataset
    double precision                                                                      :: lengthSoftening      , massParticle        , &
         &                                                                                   hubbleConstantLittleH, redshift

    allocate(simulations(1))
    simulations(1)%label=self%label
    ! Determine the Hubble parameter factor for unit conversion.
    if (self%isCosmological) then
       hubbleConstantLittleH=self%cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)
    else
       hubbleConstantLittleH=1.0d0
    end if
    ! Open the data file of the current snapshot.
    self%file=hdf5File(self%fileName,objectsOverwritable=.true.)
    ! Construct the particle type group to read and verify that it exists.
    write (particleGroupName,'(a8,i1)') "PartType",self%particleType
    if (.not.self%file%hasGroup(particleGroupName)) call Error_Report('particle group does not exist'//{introspection:location})
    ! Read values from header.
    header=self%file%openGroup('Header')
    call header%readAttribute      ('Redshift' ,redshift        )
    call header%readAttributeStatic('MassTable',massParticleType)
    ! Compute softening length and particle mass.
    lengthSoftening=+self%lengthSoftening                  &
         &          *self%unitLengthInSI                   &
         &          /hubbleConstantLittleH                 &
         &          /megaParsec
    massParticle   =+massParticleType(self%particleType+1) &
         &          *self%unitMassInSI                     &
         &          /hubbleConstantLittleH                 &
         &          /massSolar
    ! Open the particle group - this group will be used for analysis output.
    simulations(1)%analysis=self%file%openGroup(particleGroupName)
    ! Import the particle positions, velocities and IDs. Optionally import also
    ! the bound status of particles.
    dataset=simulations(1)%analysis%openDataset('ParticleIDs')
    countParticles=dataset%size(1)
    allocate(particleID(  countParticles),stat=allocErr)
    if (allocErr /= 0) call Error_Report_Allocation_Failure('particleID',  countParticles,{introspection:location})
    allocate(position  (3,countParticles),stat=allocErr)
    if (allocErr /= 0) call Error_Report_Allocation_Failure('position'  ,3*countParticles,{introspection:location})
    allocate(velocity  (3,countParticles),stat=allocErr)
    if (allocErr /= 0) call Error_Report_Allocation_Failure('velocity'  ,3*countParticles,{introspection:location})
    call simulations(1)%analysis%readDatasetStatic('Coordinates',position  )
    call simulations(1)%analysis%readDatasetStatic('Velocities' ,velocity  )
    call simulations(1)%analysis%readDatasetStatic('ParticleIDs',particleID)
    ! Convert position and velocities to internal units.
    position=+position                    &
         &   *self      %unitLengthInSI   &
         &   /hubbleConstantLittleH       &
         &   /megaParsec
    velocity=+velocity                    &
         &   *self      %unitVelocityInSI &
         &   /kilo
    if (simulations(1)%analysis%hasDataset('selfBoundStatus')) then
       dataset=simulations(1)%analysis%openDataset('selfBoundStatus')
       countBootstrapSample=dataset%size(2)
       allocate(boundStatus (countParticles,countBootstrapSample),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('boundStatus' ,countParticles*countBootstrapSample,{introspection:location})
       allocate(sampleWeight(countParticles,countBootstrapSample),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('sampleWeight',countParticles*countBootstrapSample,{introspection:location})
       allocate(weight      (countParticles,countBootstrapSample),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('weight'      ,countParticles*countBootstrapSample,{introspection:location})
       call simulations(1)%analysis%readDatasetStatic('selfBoundStatus',boundStatus )
       call simulations(1)%analysis%readDatasetStatic('weight'         ,weight      )
       sampleWeight=dble(weight)
       deallocate(weight)
    end if
    !! For cosmological simulations velocities are in internal Gadget units and must be multiplied by √a to get peculiar velocity.
    if (self%isCosmological) then
       velocity=+velocity         &
            &        *sqrt(            &
            &              +  1.0d0    &
            &              /(          &
            &                +1.0d0    &
            &                +redshift &
            &               )          &
            &             )
    end if
    ! Store the data.
    simulations(1)%propertiesInteger     =rank1IntegerSizeTPtrDictionary()
    simulations(1)%propertiesIntegerRank1=rank2IntegerSizeTPtrDictionary()
    simulations(1)%propertiesReal        =rank1DoublePtrDictionary      ()
    simulations(1)%propertiesRealRank1   =rank2DoublePtrDictionary      ()
    simulations(1)%attributesReal        =doubleDictionary              ()
    simulations(1)%attributesText        =varyingStringDictionary       ()
    simulations(1)%attributesInteger     =integerSizeTDictionary        ()
    simulations(1)%attributesGeneric     =genericDictionary             ()
    call simulations(1)%propertiesRealRank1%set('position'       ,position       )
    call simulations(1)%propertiesRealRank1%set('velocity'       ,velocity       )
    call simulations(1)%propertiesInteger  %set('particleID'     ,particleID     )
    call simulations(1)%attributesReal     %set('massParticle'   ,massParticle   )
    call simulations(1)%attributesReal     %set('lengthSoftening',lengthSoftening)
    if (simulations(1)%analysis%hasDataset('selfBoundStatus')) then
       call simulations(1)%propertiesIntegerRank1%set('isBound'     ,boundStatus )
       call simulations(1)%propertiesRealRank1   %set('sampleWeight',sampleWeight)
    end if
    return
  end subroutine gadgetHDF5Import

  logical function gadgetHDF5IsHDF5(self)
    !!{RST
    Return whether or not the imported data is from an HDF5 file.
    !!}
    implicit none
    class(nbodyImporterGadgetHDF5), intent(inout) :: self

    gadgetHDF5IsHDF5=.true.
    return
  end function gadgetHDF5IsHDF5
