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
Implements an N-body data importer for Gadget binary files.
!!}

  use :: Cosmology_Parameters, only : cosmologyParametersClass
  use :: ISO_Varying_String  , only : varying_string

  !![
  <nbodyImporter name="nbodyImporterGadgetBinary" docformat="rst">
   <description>
   An importer for N-body simulation data in Gadget binary format, reading particle positions, velocities, and masses for a specified particle type. The input file is set by ``[fileName]``, with physical unit conversions specified by ``[unitMassInSI]``, ``[unitLengthInSI]``, and ``[unitVelocityInSI]``, and the particle type selected by ``[particleType]``.
   </description>
   <runTimeFileDependencies paths="fileName"/>
  </nbodyImporter>
  !!]
  type, extends(nbodyImporterClass) :: nbodyImporterGadgetBinary
     !!{RST
     An importer for Gadget HDF5 files.
     !!}
     private
     class           (cosmologyParametersClass), pointer :: cosmologyParameters_ => null()
     type            (varying_string          )          :: fileName                      , label
     integer                                             :: particleType
     double precision                                    :: lengthSoftening               , unitMassInSI    , &
          &                                                 unitLengthInSI                , unitVelocityInSI
     logical                                             :: isCosmological                , setParticleType
   contains
     final     ::           gadgetBinaryDestructor
     procedure :: import => gadgetBinaryImport
     procedure :: isHDF5 => gadgetBinaryIsHDF5
  end type nbodyImporterGadgetBinary

  interface nbodyImporterGadgetBinary
     !!{RST
     Constructors for the :galacticus-class:`nbodyImporterGadgetBinary` N-body importer class.
     !!}
     module procedure gadgetBinaryConstructorParameters
     module procedure gadgetBinaryConstructorInternal
  end interface nbodyImporterGadgetBinary
  
contains

  function gadgetBinaryConstructorParameters(parameters) result (self)
    !!{RST
    Constructor for the :galacticus-class:`nbodyImporterGadgetBinary` N-body importer class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (nbodyImporterGadgetBinary)                :: self
    type            (inputParameters          ), intent(inout) :: parameters
    class           (cosmologyParametersClass ), pointer       :: cosmologyParameters_
    type            (varying_string           )                :: fileName            , label
    integer                                                    :: particleType
    double precision                                           :: lengthSoftening     , unitMassInSI    , &
         &                                                        unitLengthInSI      , unitVelocityInSI
    logical                                                    :: isCosmological      , setParticleType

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
      The particle type to read from the Gadget binary file.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>lengthSoftening</name>
      <source>parameters</source>
      <description>
      The gravitational softening length of the simulation, in the units set by ``[unitLengthInSI]`` (times :math:`h^{-1}` if
      ``[isCosmological]`` is true). It is not currently used by this importer.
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
    <inputParameter docformat="rst">
      <name>setParticleType</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, particle type values will be set.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    !!]
    self=nbodyImporterGadgetBinary(fileName,label,particleType,lengthSoftening,unitMassInSI,unitLengthInSI,unitVelocityInSI,isCosmological,setParticleType,cosmologyParameters_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>
    !!]
    return
  end function gadgetBinaryConstructorParameters

  function gadgetBinaryConstructorInternal(fileName,label,particleType,lengthSoftening,unitMassInSI,unitLengthInSI,unitVelocityInSI,isCosmological,setParticleType,cosmologyParameters_) result (self)
    !!{RST
    Internal constructor for the :galacticus-class:`nbodyImporterGadgetBinary` N-body importer class.
    !!}
    implicit none
    type            (nbodyImporterGadgetBinary)                        :: self
    type            (varying_string           ), intent(in   )         :: fileName            , label
    integer                                    , intent(in   )         :: particleType
    double precision                           , intent(in   )         :: lengthSoftening     , unitMassInSI    , &
         &                                                                unitLengthInSI      , unitVelocityInSI
    logical                                    , intent(in   )         :: isCosmological      , setParticleType
    class           (cosmologyParametersClass ), intent(in   ), target :: cosmologyParameters_
    !![
    <constructorAssign variables="fileName, label, particleType, lengthSoftening, unitMassInSI, unitLengthInSI, unitVelocityInSI, isCosmological, setParticleType, *cosmologyParameters_"/>
    !!]

    return
  end function gadgetBinaryConstructorInternal

  subroutine gadgetBinaryDestructor(self)
    !!{RST
    Destructor for the Gadget binary N-body importer class.
    !!}
    implicit none
    type(nbodyImporterGadgetBinary), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"/>
    !!]
    return
  end subroutine gadgetBinaryDestructor

  subroutine gadgetBinaryImport(self,simulations)
    !!{RST
    Import data from a Gadget HDF5 file.
    !!}
    use, intrinsic :: ISO_Fortran_Env                 , only : int32
    use, intrinsic :: ISO_C_Binding                   , only : c_size_t
    use            :: Display                         , only : displayIndent                  , displayUnindent               , verbosityLevelStandard
    use            :: Cosmology_Parameters            , only : hubbleUnitsLittleH
    use            :: File_Utilities                  , only : File_Exists
    use            :: Dictionaries                    , only : rank1IntegerSizeTPtrDictionary , rank2IntegerSizeTPtrDictionary, rank1DoublePtrDictionary    , rank2DoublePtrDictionary, &
         &                                                     doubleDictionary               , varyingStringDictionary       , integerSizeTDictionary      , genericDictionary
    use            :: Numerical_Constants_Astronomical, only : massSolar                      , megaParsec
    use            :: Numerical_Constants_Prefixes    , only : kilo
    use            :: Error                           , only : Error_Report_Allocation_Failure
    implicit none
    class           (nbodyImporterGadgetBinary), intent(inout)                                 :: self
    type            (nBodyData                ), intent(  out), allocatable  , dimension( :  ) :: simulations
    integer                                                                  , dimension( 6  ) :: numberParticleType     , numberParticleTypeFile
    integer                                                                                    :: numberParticleTotal    , numberParticleTotalFile, &
         &                                                                                        numberParticleTotalRead, numberParticleStartRead, &
         &                                                                                        numberMassStartRead    , numberTypeAssigned     , &
         &                                                                                        allocErr
    real                                                      , allocatable  , dimension( :,:) :: position               , velocity
    double precision                                          , pointer      , dimension( :,:) :: position_              , velocity_
    double precision                                                         , dimension( 6  ) :: massParticleType
    real                                                      , allocatable  , dimension( :  ) :: mass
    double precision                                          , pointer      , dimension( :  ) :: mass_
    integer                                                   , allocatable  , dimension( :  ) :: id
    integer         (c_size_t                 )               , pointer      , dimension( :  ) :: id_                    , type_
    integer         (int32                    )                                                :: recordMarker
    double precision                                                                           :: time                   , redshift               , &
         &                                                                                        hubbleConstantLittleH  , boxSize
    integer                                                                                    :: file                   , flagSFR                , &
         &                                                                                        flagFeedback           , flagCooling            , &
         &                                                                                        numberFiles            , fileNumber             , &
         &                                                                                        i                      , j
    integer                                                                  , dimension(30)   :: buffer
    character       (len=6                    )                                                :: fileNumberText
    logical                                                                                    :: particleTypeAll        , massesDiffer           , &
         &                                                                                        readMasses

    call displayIndent('import simulation from Gadget binary file',verbosityLevelStandard)
    allocate(simulations(1))
    simulations(1)%label   =self%label
    particleTypeAll        =self%particleType < 0
    numberFiles            =huge(0)
    fileNumber             =     0
    numberParticleTotalRead=     0
    numberParticleTotal    =     0
    massesDiffer           =.false.
    readMasses             =.false.
    if (self%isCosmological) then
       hubbleConstantLittleH=self%cosmologyParameters_%HubbleConstant(hubbleUnitsLittleH)
    else
       hubbleConstantLittleH=1.0d0
    end if
    readMasses  =.false.
    massesDiffer=.false.
    do while (fileNumber < numberFiles)
       ! Check for the existence of the named file with no subfile suffix. This can occur, for example, if reading initial conditions files.
       !
       !! Note that, in the following, we open the files using "stream" access. Gadget binary files are written in Fortran
       !! unformatted form. This should mean that we can access them using the standard, record-block based approach. However,
       !! Fortran (specifically gfortran) uses a 32-bit integer to store the prefix and suffix record size for each record
       !! block. Integers in Fortran are always signed. But, often these Gadget files have been written by C code, with an
       !! unsigned int used for the record size prefix and suffix. This can cause problems, as the record size (which would be a
       !! valid number if interpretted as an unsigned int) is read by Fortran as a negative number, leading to failed reads.
       !!
       !! To avoid this, we use stream access, read the record size prefix and suffix directly, and then ignore it - assuming that
       !! we know the size of the data in each record (which we do, providing that the Gadget format has been followed correctly).
       if (fileNumber == 0 .and. File_Exists(self%fileName)) then
          ! Open the file with no subfile suffix.
          open(newUnit=file,file=char(self%fileName)                                    ,status='old',form='unformatted',access='stream')
       else
          ! Append the appropriate subfile suffix and open the file.
          write (fileNumberText,'(i4)') fileNumber
          open(newUnit=file,file=char(self%fileName)//"."//trim(adjustl(fileNumberText)),status='old',form='unformatted',access='stream')
       end if
       read (file) recordMarker
       read (file) numberParticleTypeFile, massParticleType, time, redshift, flagSFR, flagFeedback, numberParticleType, flagCooling, numberFiles, boxSize, buffer
       read (file) recordMarker
       if (fileNumber == 0) then
          if (particleTypeAll) then
             numberParticleTotal=sum(numberParticleType                     )
             massesDiffer       =any(massParticleType                      == 0.0d0 .and. numberParticleType > 0) .or. any(massParticleType /= massParticleType(1))
          else
             numberParticleTotal=    numberParticleType(self%particleType+1)
             massesDiffer       =    massParticleType(self%particleType+1) == 0.0d0 
          end if
          readMasses=massesDiffer .and. any(massParticleType == 0.0d0)
          allocate       (position_(3,numberParticleTotal),stat=allocErr)
          if (allocErr /= 0) call Error_Report_Allocation_Failure('position_',3*numberParticleTotal,{introspection:location})
          allocate       (velocity_(3,numberParticleTotal),stat=allocErr)
          if (allocErr /= 0) call Error_Report_Allocation_Failure('velocity_',3*numberParticleTotal,{introspection:location})
          allocate       (id_      (  numberParticleTotal),stat=allocErr)
          if (allocErr /= 0) call Error_Report_Allocation_Failure('id_'      ,  numberParticleTotal,{introspection:location})
          if (massesDiffer) then
             allocate(mass_(  numberParticleTotal),stat=allocErr)
             if (allocErr /= 0) call Error_Report_Allocation_Failure('mass_' ,  numberParticleTotal,{introspection:location})
          end if
          if (self%setParticleType) then
             allocate    (type_    (  numberParticleTotal),stat=allocErr)
             if (allocErr /= 0) call Error_Report_Allocation_Failure('type_' ,  numberParticleTotal,{introspection:location})
          else
             allocate    (type_    (                    0))
          end if
       end if
       if (particleTypeAll) then
          numberParticleTotalFile   =sum(numberParticleTypeFile                       )
          numberParticleStartRead   =0
       else
          numberParticleTotalFile   =    numberParticleTypeFile(  self%particleType+1)
          if (self%particleType > 0) then
             numberParticleStartRead=sum(numberParticleTypeFile(1:self%particleType  ))
          else
             numberParticleStartRead=0
          end if
       end if
       allocate       (position(3,sum(numberParticleTypeFile)),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('position',3*sum(numberParticleTypeFile                               ),{introspection:location})
       allocate       (velocity(3,sum(numberParticleTypeFile)),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('velocity',3*sum(numberParticleTypeFile                               ),{introspection:location})
       allocate       (id      (  sum(numberParticleTypeFile)),stat=allocErr)
       if (allocErr /= 0) call Error_Report_Allocation_Failure('id'      ,  sum(numberParticleTypeFile                               ),{introspection:location})
       if (readMasses) then
          allocate(mass(  sum(numberParticleTypeFile,mask=massParticleType == 0.0d0)),stat=allocErr)
          if (allocErr /= 0) call Error_Report_Allocation_Failure('mass' ,  sum(numberParticleTypeFile,mask=massParticleType == 0.0d0),{introspection:location})
       end if
       read        (file) recordMarker,position,recordMarker
       read        (file) recordMarker,velocity,recordMarker
       read        (file) recordMarker,id      ,recordMarker
       if (readMasses .and. size(mass) > 0) &
            & read (file) recordMarker,mass,recordMarker
       close(file)
       position_(:,numberParticleTotalRead+1:numberParticleTotalRead+numberParticleTotalFile)=position(:,numberParticleStartRead+1:numberParticleStartRead+numberParticleTotalFile)
       velocity_(:,numberParticleTotalRead+1:numberParticleTotalRead+numberParticleTotalFile)=velocity(:,numberParticleStartRead+1:numberParticleStartRead+numberParticleTotalFile)
       id_      (  numberParticleTotalRead+1:numberParticleTotalRead+numberParticleTotalFile)=id      (  numberParticleStartRead+1:numberParticleStartRead+numberParticleTotalFile)
       if (massesDiffer) then
          if (particleTypeAll) then
             j                  =0
             numberMassStartRead=0
             do i=1,6
                if (numberParticleTypeFile(i) == 0) cycle
                if (readMasses .and. massParticleType(i) == 0.0d0) then
                   mass_              (numberParticleTotalRead+j+1:numberParticleTotalRead+j+numberParticleTypeFile(i))=                    mass                  (numberMassStartRead+1:numberMassStartRead+numberParticleTypeFile  (i))
                   numberMassStartRead                                                                                 =numberMassStartRead+numberParticleTypeFile(i)
                else
                   mass_              (numberParticleTotalRead+j+1:numberParticleTotalRead+j+numberParticleTypeFile(i))=                    massParticleType      (                                                                   i )
                end if
                j                                                                                                      =j                  +numberParticleTypeFile(                                                                   i )
             end do
          else
             if (readMasses) then
                if (self%particleType > 0) then
                   numberMassStartRead=sum(numberParticleTypeFile(1:self%particleType),mask=massParticleType(1:self%particleType) == 0.0d0)
                else
                   numberMassStartRead=0
                end if
                mass_                 (numberParticleTotalRead  +1:numberParticleTotalRead  +numberParticleTotalFile   )=                    mass                  (numberMassStartRead+1:numberMassStartRead+numberParticleTotalFile   )
             else
                mass_                 (numberParticleTotalRead  +1:numberParticleTotalRead  +numberParticleTotalFile   )=                    massParticleType      (self%particleType  +1                                               )
             end if
          end if
       end if
       if (self%setParticleType) then
          if (particleTypeAll) then
             numberTypeAssigned=0
             do i=1,6
                type_(numberParticleTotalRead+numberTypeAssigned+1:numberParticleTotalRead+numberTypeAssigned+numberParticleTypeFile (i))=i-1
                numberTypeAssigned=numberTypeAssigned+numberParticleTypeFile(i)
             end do
          else
             type_   (numberParticleTotalRead                   +1:numberParticleTotalRead                   +numberParticleTotalFile   )=self%particleType
          end if
       end if
       deallocate     (position)
       deallocate     (velocity)
       deallocate     (id      )
       if (readMasses) &
            deallocate(mass    )
       if (particleTypeAll) then
          numberParticleTotalRead=numberParticleTotalRead+sum(numberParticleTypeFile                     )
       else
          numberParticleTotalRead=numberParticleTotalRead+    numberParticleTypeFile(self%particleType+1)
       end if
       fileNumber=fileNumber+1
    end do
    ! Convert position and velocities to internal units.
    position_=+position_                   &
         &    *self      %unitLengthInSI   &
         &    /hubbleConstantLittleH       &
         &    /megaParsec
    velocity_=+velocity_                   &
         &    *self      %unitVelocityInSI &
         &    /kilo
    boxSize  =+boxSize                     &
         &    *self      %unitLengthInSI   &
         &    /hubbleConstantLittleH       &
         &    /megaParsec
    !! For cosmological simulations velocities are in internal Gadget units and must be multiplied by √a to get peculiar velocity.
    if (self%isCosmological)         &
         velocity_=+velocity_        &
         &         *sqrt(            &
         &               +  1.0d0    &
         &               /(          &
         &                 +1.0d0    &
         &                 +redshift &
         &                )          &
         &              )
    ! Set the properties.
    simulations(1)%propertiesInteger     =rank1IntegerSizeTPtrDictionary()
    simulations(1)%propertiesIntegerRank1=rank2IntegerSizeTPtrDictionary()
    simulations(1)%propertiesReal        =rank1DoublePtrDictionary      ()
    simulations(1)%propertiesRealRank1   =rank2DoublePtrDictionary      ()
    simulations(1)%attributesReal        =doubleDictionary              ()
    simulations(1)%attributesText        =varyingStringDictionary       ()
    simulations(1)%propertiesRealRank1   =rank2DoublePtrDictionary      ()
    simulations(1)%attributesGeneric     =genericDictionary             ()
    call simulations(1)%attributesReal     %set('boxSize'     ,boxSize  )
    call simulations(1)%attributesReal     %set('redshift'    ,redshift )
    call simulations(1)%propertiesRealRank1%set('position'    ,position_)
    call simulations(1)%propertiesRealRank1%set('velocity'    ,velocity_)
    call simulations(1)%propertiesInteger  %set('particleID'  ,id_      )
    call simulations(1)%propertiesInteger  %set('particleType',type_    )
    ! Set particle mass.
    if (massesDiffer) then
       mass_  =+mass_                  &
            &  *self     %unitMassInSI &
            &  /hubbleConstantLittleH  &
            &  /massSolar
       call simulations(1)%propertiesReal%set(                                        &
            &                                 'massParticle'                        , &
            &                                  mass_                                  &
            &                                )
       call simulations(1)%attributesReal%set(                                        &
            &                                 'massParticle'                        , &
            &                                 -1.0d0                                  &
            &                                )
    else
       call simulations(1)%attributesReal%set(                                        &
            &                                 'massParticle'                        , &
            &                                 +massParticleType(self%particleType+1)  &
            &                                 *self%unitMassInSI                      &
            &                                 /hubbleConstantLittleH                  &
            &                                 /massSolar                              &
            &                                )
    end if
    call displayUnindent('done',verbosityLevelStandard)
    return
  end subroutine gadgetBinaryImport

  logical function gadgetBinaryIsHDF5(self)
    !!{RST
    Return whether or not the imported data is from an HDF5 file.
    !!}
    implicit none
    class(nbodyImporterGadgetBinary), intent(inout) :: self

    gadgetBinaryIsHDF5=.false.
    return
  end function gadgetBinaryIsHDF5
