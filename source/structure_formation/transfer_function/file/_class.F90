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
  Implements a file-based transfer function class.
  !!}

  use :: Cosmology_Functions , only : cosmologyFunctions , cosmologyFunctionsClass
  use :: Cosmology_Parameters, only : cosmologyParameters, cosmologyParametersClass
  use :: Tables              , only : table1DGeneric

  !![
  <enumeration docformat="rst">
   <name>transferFunctionType</name>
   <description>
   Enumerates the types of transfer function to read from file.
   </description>
   <encodeFunction>yes</encodeFunction>
   <validator>yes</validator>
   <entry label="darkMatter"/>
   <entry label="total"     />
  </enumeration>
  !!]

  !![
  <transferFunction name="transferFunctionFile" docformat="rst">
   <description>
   Provides a transfer function from a tabulation given in an HDF5 file with the following structure:

   .. code-block:: none

      HDF5 "transferFunction.hdf5" {
      GROUP "/" {
         ATTRIBUTE "description" {
            DATATYPE  H5T_STRING {
               STRSIZE 71;
               STRPAD H5T_STR_NULLTERM;
               CSET H5T_CSET_ASCII;
               CTYPE H5T_C_S1;
            }
            DATASPACE  SCALAR
         }
         ATTRIBUTE "fileFormat" {
            DATATYPE  H5T_STD_I32LE
            DATASPACE  SCALAR
         }
         GROUP "extrapolation" {
            GROUP "wavenumber" {
               ATTRIBUTE "high" {
                  DATATYPE  H5T_STRING {
                     STRSIZE 11;
                     STRPAD H5T_STR_NULLTERM;
                     CSET H5T_CSET_ASCII;
                     CTYPE H5T_C_S1;
                  }
                  DATASPACE  SCALAR
               }
               ATTRIBUTE "low" {
                  DATATYPE  H5T_STRING {
                     STRSIZE 3;
                     STRPAD H5T_STR_NULLTERM;
                     CSET H5T_CSET_ASCII;
                     CTYPE H5T_C_S1;
                  }
                  DATASPACE  SCALAR
               }
            }
         }
         GROUP "parameters" {
            ATTRIBUTE "HubbleConstant" {
               DATATYPE  H5T_STRING {
                  STRSIZE 4;
                  STRPAD H5T_STR_NULLTERM;
                  CSET H5T_CSET_ASCII;
                  CTYPE H5T_C_S1;
               }
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaBaryon" {
               DATATYPE  H5T_STRING {
                  STRSIZE 6;
                  STRPAD H5T_STR_NULLTERM;
                  CSET H5T_CSET_ASCII;
                  CTYPE H5T_C_S1;
               }
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaDarkEnergy" {
               DATATYPE  H5T_STRING {
                  STRSIZE 5;
                  STRPAD H5T_STR_NULLTERM;
                  CSET H5T_CSET_ASCII;
                  CTYPE H5T_C_S1;
               }
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaMatter" {
               DATATYPE  H5T_STRING {
                  STRSIZE 5;
                  STRPAD H5T_STR_NULLTERM;
                  CSET H5T_CSET_ASCII;
                  CTYPE H5T_C_S1;
               }
               DATASPACE  SCALAR
            }
         }
         GROUP "darkMatter" {
            DATASET "transferFunctionZ0.0000" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SIMPLE { ( 1000 ) / ( 1000 ) }
            }
         }
         DATASET "wavenumber" {
            DATATYPE  H5T_IEEE_F64LE
            DATASPACE  SIMPLE { ( 1000 ) / ( 1000 ) }
         }
      }
      }

   The tabulated transfer function may have an arbitrary normalization (for example, that output by CAMB or CLASS includes the
   growth factor at the epoch of the tabulation). It is normalized to unity at the smallest tabulated wavenumber, which is assumed
   to lie on the large-scale plateau of the transfer function. A warning is issued if the logarithmic slope of the tabulated
   transfer function there exceeds :math:`10^{-2}` in magnitude, suggesting that the plateau has not been reached.

   A warning is also issued if the transfer function, as extrapolated beyond the largest tabulated wavenumber, falls more slowly
   than :math:`T(k) \propto k^{-3/2}`. For a primordial spectral index :math:`n_\mathrm{s} \approx 1` the power spectrum then
   falls more slowly than :math:`k^{-2}`, so that :math:`\sigma(M)` grows rapidly toward small masses (as :math:`\sigma^2 \propto
   M^{-(n_\mathrm{s}+2\alpha+3)/3}` for :math:`T(k) \propto k^\alpha`). This usually indicates that the high-wavenumber tail of
   the tabulation is dominated by numerical noise (as in the noise floor of some tabulations from Boltzmann codes for strongly
   suppressed power spectra), and that the tabulation should be truncated before that noise.

   In a universe with non-zero curvature the tabulated transfer function (that is, :math:`\delta(k)/k^2`, as output by CAMB or
   CLASS) includes a factor :math:`1-3K/k^2` arising from the curvature term in the Poisson equation, where :math:`K=-\Omega_k
   H_0^2/\mathrm{c}^2` (computed from the cosmological parameters given in the file). This factor diverges on the curvature scale,
   :math:`k \sim |K|^{1/2}`, so that the tabulation never reaches a plateau. It is therefore divided out of the tabulated transfer
   function prior to normalization, as is required of all transfer functions.

   If an optional :galacticus-class:`transferFunctionClass` object named ``transferFunctionReference`` is supplied then that
   transfer function is multiplied by the tabulated transfer function. In this case half and quarter-mode masses relative to
   ``transferFunctionReference`` are also computed.
   </description>
   <runTimeFileDependencies paths="fileName"/>
  </transferFunction>
  !!]
  type, extends(transferFunctionClass) :: transferFunctionFile
     !!{RST
     A transfer function class which interpolates a transfer function given in a file.
     !!}
     private
     type            (enumerationTransferFunctionTypeType)                            :: transferFunctionType
     class           (cosmologyFunctionsClass            ), pointer                   :: cosmologyFunctions_                 => null()
     class           (transferFunctionClass              ), pointer                   :: transferFunctionReference           => null()
     type            (varying_string                     )                            :: fileName
     type            (table1DGeneric                     )                            :: transfer
     logical                                                                          :: massHalfModeAvailable                        , massQuarterModeAvailable, &
          &                                                                              transferFunctionReferenceAvailable           , extrapolateSmooth       , &
          &                                                                              acceptNegativeValues                         , useLock                 , &
          &                                                                              acceptNegativeValuesIsParameter
     double precision                                                                 :: time                                         , redshift                , &
          &                                                                              massHalfMode                                 , massQuarterMode         , &
          &                                                                              factorWavenumberSmoothExtrapolation          , slopeSmooth             , &
          &                                                                              wavenumberLogarithmicSmooth                  , transferLogarithmicSmooth
     double precision                                     , allocatable, dimension(:) :: wavenumbersLocalMinima_
   contains
     !![
     <methods docformat="rst">
       <method description="Read the named transfer function file." method="readFile" />
     </methods>
     !!]
     final     ::                           fileDestructor
     procedure :: readFile               => fileReadFile
     procedure :: value                  => fileValue
     procedure :: logarithmicDerivative  => fileLogarithmicDerivative
     procedure :: wavenumbersLocalMinima => fileWavenumbersLocalMinima
     procedure :: halfModeMass           => fileHalfModeMass
     procedure :: quarterModeMass        => fileQuarterModeMass
     procedure :: fractionModeMass       => fileFractionModeMass
     procedure :: epochTime              => fileEpochTime
  end type transferFunctionFile

  interface transferFunctionFile
     !!{RST
     Constructors for the file transfer function class.
     !!}
     module procedure fileConstructorParameters
     module procedure fileConstructorInternal
  end interface transferFunctionFile

  ! Current file format version for transfer function files. Note that this file format matches that used by the CAMB interface
  ! module.
  integer, parameter :: fileFormatVersionCurrent=2

  ! Cached copies of tabulated solutions. These are used to avoid re-reading from file if the same transfer function is requested multiple times.
  type :: cachedTransferFunction
     type            (varying_string                  )                            :: hashedDescriptor        , fileName
     type            (enumerationExtrapolationTypeType)                            :: extrapolateWavenumberLow, extrapolateWavenumberHigh
     double precision                                  , allocatable, dimension(:) :: wavenumber              , transfer
  end type cachedTransferFunction

  integer                        , parameter            :: sizeCache              =25
  integer                                               :: countCache             = 0, lastCache=0
  type   (cachedTransferFunction), dimension(sizeCache) :: cachedTransferFunctions

contains

  function fileConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the file transfer function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (transferFunctionFile    )                :: self
    type            (inputParameters         ), intent(inout) :: parameters
    class           (cosmologyParametersClass), pointer       :: cosmologyParameters_
    class           (cosmologyFunctionsClass ), pointer       :: cosmologyFunctions_
    class           (transferFunctionClass   ), pointer       :: transferFunctionReference
    type            (varying_string          )                :: fileName                 , transferFunctionType
    double precision                                          :: redshift                 , factorWavenumberSmoothExtrapolation
    logical                                                   :: acceptNegativeValues

    !![
    <inputParameter docformat="rst">
      <name>transferFunctionType</name>
      <source>parameters</source>
      <defaultValue>var_str('darkMatter')</defaultValue>
      <description>
      Specifies whether to use the ``darkMatter`` or ``total`` transfer function.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fileName</name>
      <source>parameters</source>
      <description>
      The name of the file from which to read a tabulated transfer function.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>redshift</name>
      <source>parameters</source>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The redshift of the transfer function to read.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>factorWavenumberSmoothExtrapolation</name>
      <source>parameters</source>
      <defaultValue>0.0d0</defaultValue>
      <description>
      If positive, and extrapolation is used at high wavenumbers, the slope for extrapolation will be set by averaging over wavenumbers from :math:`k_\mathrm{max}/f` to :math:`k_\mathrm{max}`, where :math:`f=`\ ``[factorWavenumberSmoothExtrapolation]`` and :math:`k_\mathrm{max}` is the highest wavenumber tabulated. This avoids spurious extrapolation for highly oscillatory transfer functions.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>acceptNegativeValues</name>
      <source>parameters</source>
      <defaultValue>.false.</defaultValue>
      <description>
      If true, negative values in the transfer function are allowed (and the absolute value is taken prior to
      interpolation). Otherwise, negative values result in an error. For a ``total`` transfer function this applies to the total:
      its dark matter and baryon components are combined with their signs, so a baryon component which passes through zero is
      accepted as long as the total stays positive.
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    <objectBuilder class="cosmologyFunctions"  name="cosmologyFunctions_"  source="parameters"/>
    !!]
    if (parameters%isPresent('transferFunctionReference')) then
       !![
       <objectBuilder class="transferFunction" name="transferFunctionReference" source="parameters" parameterName="transferFunctionReference"/>
       !!]
    else
       transferFunctionReference => null()
    end if
    !![
    <conditionalCall>
      <call>self=transferFunctionFile(char(fileName),enumerationTransferFunctionTypeEncode(char(transferFunctionType),includesPrefix=.false.),redshift,acceptNegativeValues,factorWavenumberSmoothExtrapolation,cosmologyParameters_,cosmologyFunctions_{conditions})</call>
      <argument name="transferFunctionReference" value="transferFunctionReference" parameterPresent="parameters"/>
    </conditionalCall>
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>
    <objectDestructor name="cosmologyFunctions_" />
    !!]
    if (parameters%isPresent('transferFunctionReference')) then
       !![
       <objectDestructor name="transferFunctionReference"/>
       !!]
    end if
    return
  end function fileConstructorParameters

  function fileConstructorInternal(fileName,transferFunctionType,redshift,acceptNegativeValues,factorWavenumberSmoothExtrapolation,cosmologyParameters_,cosmologyFunctions_,transferFunctionReference) result(self)
    !!{RST
    Internal constructor for the file transfer function class.
    !!}
    implicit none
    type            (transferFunctionFile               )                                  :: self
    character       (len=*                              ), intent(in   )                   :: fileName
    type            (enumerationTransferFunctionTypeType), intent(in   )                   :: transferFunctionType
    double precision                                     , intent(in   )                   :: redshift                 , factorWavenumberSmoothExtrapolation
    logical                                              , intent(in   )                   :: acceptNegativeValues
    class           (cosmologyParametersClass           ), intent(in   ), target           :: cosmologyParameters_
    class           (cosmologyFunctionsClass            ), intent(in   ), target           :: cosmologyFunctions_
    class           (transferFunctionClass              ), intent(in   ), target, optional :: transferFunctionReference
    integer                                                                                :: status
    !![
    <constructorAssign variables="fileName, transferFunctionType, redshift, acceptNegativeValues, factorWavenumberSmoothExtrapolation, *cosmologyParameters_, *cosmologyFunctions_, *transferFunctionReference"/>
    !!]
    
    self%useLock                        =.false.
    self%acceptNegativeValuesIsParameter=.true.
    self%time                           =self%cosmologyFunctions_%cosmicTime(self%cosmologyFunctions_%expansionFactorFromRedshift(redshift))
    call self%readFile(fileName)
    ! Compute half and quarter-mode masses.
    self%transferFunctionReferenceAvailable=present(transferFunctionReference)
    self%massHalfModeAvailable             =.false.
    self%massQuarterModeAvailable          =.false.
    if (self%transferFunctionReferenceAvailable) then
       self%massHalfMode            =self%fractionModeMass(fraction=0.50d0,status=status)
       self%massHalfModeAvailable   =status == errorStatusSuccess
       self%massQuarterMode         =self%fractionModeMass(fraction=0.25d0,status=status)
       self%massQuarterModeAvailable=status == errorStatusSuccess
    end if
    return
  end function fileConstructorInternal

  subroutine fileReadFile(self,fileName,invalidateCache,lockCache)
    !!{RST
    Internal constructor for the file transfer function class.
    !!}    
    use :: Cosmology_Parameters        , only : cosmologyParametersSimple
    use :: Display                     , only : displayReset                    , displayGreen                      , displayMagenta, &
         &                                      displayMessage
    use :: Error                       , only : Error_Report
    use :: HDF5_Access                 , only : hdf5Access
    use :: IO_HDF5                     , only : hdf5File                        , hdf5Group
    use :: Numerical_Comparison        , only : Values_Differ
    use :: Numerical_Interpolation     , only : GSL_Interp_cSpline
    use :: File_Utilities              , only : File_Name_Expand                , File_Lock                         , File_Unlock
    use :: Table_Labels                , only : enumerationExtrapolationTypeType, enumerationExtrapolationTypeEncode, extrapolationTypeExtrapolate
    use :: String_Handling             , only : stringXMLFormat
    use :: ISO_Varying_String          , only : assignment(=)
    use :: Numerical_Constants_Physical, only : speedLight
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (transferFunctionFile            ), intent(inout)               :: self
    character       (len=*                           ), intent(in   )               :: fileName
    logical                                           , intent(in   ), optional     :: invalidateCache                  , lockCache
    double precision                                  , allocatable  , dimension(:) :: transfer                         , wavenumber                     , &
         &                                                                             transferLogarithmic              , wavenumberLogarithmic          , &
         &                                                                             transferDarkMatter               , transferBaryons
    character       (len=11                          )                              :: label
    class           (cosmologyParametersClass        ), pointer                     :: cosmologyParametersFile
    double precision                                  , parameter                   :: toleranceUniformity      =+1.0d-6, toleranceSlopeLargeScale=1.0d-2, &
         &                                                                             slopeExtrapolationMaximum=-1.5d+0
    double precision                                                                :: HubbleConstant                   , OmegaBaryon                    , &
         &                                                                             OmegaMatter                      , OmegaDarkEnergy                , &
         &                                                                             temperatureCMB                   , slopeLargeScale                , &
         &                                                                             curvature                        , slopeExtrapolation
    type            (enumerationExtrapolationTypeType)                              :: extrapolateWavenumberLow         , extrapolateWavenumberHigh
    integer                                                                         :: versionNumber                    , i                              , &
         &                                                                             countLocalMinima                 , useCache
    logical                                                                         :: isNewlyRead
    character       (len=32                          )                              :: datasetName                      , label
    type            (varying_string                  )                              :: limitTypeVar                     , hashedDescriptor
    type            (lockDescriptor                  )                              :: fileLock
    !$GLC attributes initialized :: wavenumber, transfer
    !![
    <optionalArgument name="invalidateCache" defaultsTo=".false."/>
    <optionalArgument name="lockCache"       defaultsTo=".true." />
    !!]

    if (lockCache_) then
       !$omp critical(transferFunctionFileCache)
       call restoreFromCache()
       !$omp end critical(transferFunctionFileCache)
    else
       call restoreFromCache()
    end if
    isNewlyRead=useCache == 0
    if (useCache == 0) then
       ! Open and read the HDF5 data file.
       if (self%useLock) call File_Lock(fileName,fileLock,lockIsShared=.true.)
       !$ call hdf5Access%set()
       hdf5FileScope: block
         type(hdf5Group) :: darkMatterGroup    , parametersObject, &
              &             extrapolationObject, wavenumberObject, &
              &             baryonsGroup
         type(hdf5File ) :: fileObject
         fileObject=hdf5File(fileName,readOnly=.true.)
         ! Check that the file has the correct format version number.
         call fileObject%readAttribute('fileFormat',versionNumber,allowPseudoScalar=.true.)
         if (versionNumber /= fileFormatVersionCurrent) call Error_Report("file '"//char(File_Name_Expand(fileName))//"' has the incorrect version number"//{introspection:location})
         ! Check that parameters match if any are present.
         parametersObject=fileObject%openGroup('parameters')
         allocate(cosmologyParametersSimple :: cosmologyParametersFile)
         select type (cosmologyParametersFile)
         type is (cosmologyParametersSimple)
            call parametersObject%readAttribute('OmegaMatter'    ,OmegaMatter    )
            call parametersObject%readAttribute('OmegaDarkEnergy',OmegaDarkEnergy)
            call parametersObject%readAttribute('OmegaBaryon'    ,OmegaBaryon    )
            call parametersObject%readAttribute('HubbleConstant' ,HubbleConstant )
            call parametersObject%readAttribute('temperatureCMB' ,temperatureCMB )
            cosmologyParametersFile=cosmologyParametersSimple(OmegaMatter,OmegaBaryon,OmegaDarkEnergy,temperatureCMB,HubbleConstant)
            if (Values_Differ(cosmologyParametersFile%OmegaBaryon    (),self%cosmologyParameters_%OmegaBaryon    (),absTol=1.0d-3)) &
                 & call displayMessage(displayMagenta()//'WARNING: '//displayReset()//'OmegaBaryon from transfer function file does not match internal value'    )
            if (Values_Differ(cosmologyParametersFile%OmegaMatter    (),self%cosmologyParameters_%OmegaMatter    (),absTol=1.0d-3)) &
                 & call displayMessage(displayMagenta()//'WARNING: '//displayReset()//'OmegaMatter from transfer function file does not match internal value'    )
            if (Values_Differ(cosmologyParametersFile%OmegaDarkEnergy(),self%cosmologyParameters_%OmegaDarkEnergy(),absTol=1.0d-3)) &
                 & call displayMessage(displayMagenta()//'WARNING: '//displayReset()//'OmegaDarkEnergy from transfer function file does not match internal value')
            if (Values_Differ(cosmologyParametersFile%HubbleConstant (),self%cosmologyParameters_%HubbleConstant (),relTol=1.0d-3)) &
                 & call displayMessage(displayMagenta()//'WARNING: '//displayReset()//'HubbleConstant from transfer function file does not match internal value' )
            if (Values_Differ(cosmologyParametersFile%temperatureCMB (),self%cosmologyParameters_%temperatureCMB (),relTol=1.0d-3)) &
                 & call displayMessage(displayMagenta()//'WARNING: '//displayReset()//'temperatureCMB from transfer function file does not match internal value' )
         end select
         deallocate(cosmologyParametersFile)
         ! Get extrapolation methods.
         extrapolationObject=fileObject         %openGroup('extrapolation')
         wavenumberObject   =extrapolationObject%openGroup('wavenumber'   )
         call wavenumberObject%readAttribute('low' ,limitTypeVar)
         extrapolateWavenumberLow =enumerationExtrapolationTypeEncode(char(limitTypeVar),includesPrefix=.false.)
         call wavenumberObject%readAttribute('high',limitTypeVar)
         extrapolateWavenumberHigh=enumerationExtrapolationTypeEncode(char(limitTypeVar),includesPrefix=.false.)
         ! Read wavenumbers.
         call fileObject%readDataset('wavenumber',wavenumber)
         ! Read the transfer function from file.
         write (datasetName,'(f9.4)') self%redshift
         select case (self%transferFunctionType%ID)
         case (transferFunctionTypeDarkMatter%ID,transferFunctionTypeTotal%ID)
            darkMatterGroup=fileObject%openGroup('darkMatter')
            call darkMatterGroup%readDataset('transferFunctionZ'//trim(adjustl(datasetName)),transferDarkMatter)
         end select
         select case (self%transferFunctionType%ID)
         case (transferFunctionTypeTotal%ID)
            baryonsGroup   =fileObject%openGroup('baryons'   )
            call baryonsGroup   %readDataset('transferFunctionZ'//trim(adjustl(datasetName)),transferBaryons   )
         end select
       end block hdf5FileScope
       !$ call hdf5Access%unset()
       if (self%useLock) call File_Unlock(fileLock)
       ! Construct the final transfer function. The components of the total transfer function are combined with their signs: the
       ! baryon transfer function can oscillate through zero on scales below the baryonic Jeans scale while the total (dominated by
       ! the dark matter) remains positive, so only the combined transfer function is required to be positive.
       select case (self%transferFunctionType%ID)
       case (transferFunctionTypeDarkMatter%ID)
          transfer=+ transferDarkMatter
          label   ='dark matter'
       case (transferFunctionTypeTotal     %ID)
          transfer=+(                                               &
               &     +transferDarkMatter*(+OmegaMatter-OmegaBaryon) &
               &     +transferBaryons    *             OmegaBaryon  &
               &    )                                               &
               &   /                       OmegaMatter
          label   ='total'
       case default
          call Error_Report('unknown transfer function type'//{introspection:location})
       end select
       ! Validate the transfer function.
       if (any(transfer == 0.0d0)) call Error_Report('tabulated '//trim(label)//' transfer function contains points at which T(k) = 0 - all points must be non-zero'//{introspection:location})
       if (any(transfer <  0.0d0)) then
          if (self%acceptNegativeValues) then
             transfer=abs(transfer)
          else if (self%acceptNegativeValuesIsParameter) then
             call Error_Report(                                                                                                                                                                                           &
                  &            'tabulated '//trim(label)//' transfer function contains points at which T(k) < 0 - all points must be positive'                                                     //char(10)          // &
                  &            displayGreen()//"HELP: "//displayReset()//'set the highlighted option in your input parameter file as shown below:'                                                 //char(10)//char(10)// &
                  &            stringXMLFormat('<transferFunction value="'//char(self%objectType(short=.true.))//'">**B<acceptNegativeValues value="true"/>**C</transferFunction>',indentInitial=6)//char(10)//char(10)// &
                  &            'to interpolate in |T(k)| such that negative values are acceptable'                                                                                                                     // &
                  &            {introspection:location}                                                                                                                                                                   &
                  &           )
          else
             call Error_Report('tabulated '//trim(label)//' transfer function contains points at which T(k) < 0 - all points must be positive'//{introspection:location})
          end if
       end if
       ! In a curved universe, remove the factor 1-3K/k² (arising from the curvature term in the Poisson equation) from the
       ! transfer function. Here K is the curvature (in units of Mpc⁻²) of the cosmology in which the transfer function was
       ! computed.
       curvature=-(                                       &
            &      +1.0d0                                 &
            &      -OmegaMatter                           &
            &      -OmegaDarkEnergy                       &
            &     )                                       &
            &    *(                                       &
            &      +HubbleConstant                        &
            &      /(speedLight/kilo)                     &
            &     )**2
       if (curvature /= 0.0d0) then
          if (any(1.0d0-3.0d0*curvature/wavenumber**2 <= 0.0d0)) call Error_Report('tabulated transfer function includes wavenumbers at which the curvature factor 1-3K/k^2 is not positive'//{introspection:location})
          transfer=+transfer                        &
               &   /(                               &
               &     +1.0d0                         &
               &     -3.0d0*curvature/wavenumber**2 &
               &    )
       end if
       ! Normalize the transfer function to unity on large scales. Tabulated transfer functions (e.g. those output by CAMB or
       ! CLASS) typically carry an arbitrary normalization (which may also include the growth factor at the epoch of the
       ! tabulation). We take the value at the smallest tabulated wavenumber to be the large-scale limit, and warn if the
       ! tabulation does not appear to have reached a plateau there.
       if (size(transfer) > 1) then
          slopeLargeScale=+log(transfer  (2)/transfer  (1)) &
               &          /log(wavenumber(2)/wavenumber(1))
          if (abs(slopeLargeScale) > toleranceSlopeLargeScale) then
             write (label,'(e10.3)') slopeLargeScale
             call displayMessage(                                                                                                                                                            &
                  &              displayMagenta()//'WARNING: '//displayReset()//'transfer function in file "'//trim(fileName)//'" does not appear to reach a plateau at small wavenumbers'// &
                  &              ' (d log T / d log k = '//trim(adjustl(label))//') - normalizing to unity at the smallest tabulated wavenumber'                                             &
                  &             )
          end if
       end if
       transfer=+transfer    &
            &   /transfer(1)
       ! Cache this transfer function for possible later reuse.
       !$omp critical(transferFunctionFileCache)
       useCache=0
       if (countCache > 0) then
          do i=1,countCache
             hashedDescriptor=self%hashedDescriptor()
             if (cachedTransferFunctions(i)%hashedDescriptor == hashedDescriptor) then
                useCache=i
                exit
             end if
          end do
       end if
       if (useCache == 0) then
          lastCache=lastCache+1
          if (lastCache > sizeCache) lastCache=1
          countCache=max(countCache,lastCache)
          useCache  =lastCache
       else
          deallocate(cachedTransferFunctions(useCache)%wavenumber)
          deallocate(cachedTransferFunctions(useCache)%transfer  )
       end if
       cachedTransferFunctions(useCache)%hashedDescriptor         =self%hashedDescriptor()
       cachedTransferFunctions(useCache)%fileName                 =fileName
       cachedTransferFunctions(useCache)%wavenumber               =wavenumber
       cachedTransferFunctions(useCache)%transfer                 =transfer
       cachedTransferFunctions(useCache)%extrapolateWavenumberLow =extrapolateWavenumberLow
       cachedTransferFunctions(useCache)%extrapolateWavenumberHigh=extrapolateWavenumberHigh
       !$omp end critical(transferFunctionFileCache)
    end if
    ! Construct the tabulated transfer function.
    call self%transfer%destroy()
    wavenumberLogarithmic=log(wavenumber)
    transferLogarithmic  =log(transfer  )
    ! If smooth extrapolation to high wavenumbers is required, find the wavenumbers over which to average the slope.
    self%extrapolateSmooth=extrapolateWavenumberHigh == extrapolationTypeExtrapolate .and. self%factorWavenumberSmoothExtrapolation > 0.0d0
    if (self%extrapolateSmooth) then
       do i=size(wavenumber),1,-1
          if (wavenumber(i) < wavenumber(size(wavenumber))/self%factorWavenumberSmoothExtrapolation) exit
       end do
       self%slopeSmooth                =+log(transfer  (size(wavenumber))/transfer  (i)) &
            &                           /log(wavenumber(size(wavenumber))/wavenumber(i))
       self%wavenumberLogarithmicSmooth=+log(wavenumber(size(wavenumber))              )
       self%transferLogarithmicSmooth  =+log(transfer  (size(wavenumber))              )
    end if
    ! Create the table.
    call self%transfer%create  (                                                    &
         &                      wavenumberLogarithmic                             , &
         &                      extrapolationType=[                                 &
         &                                         extrapolateWavenumberLow       , &
         &                                         extrapolateWavenumberHigh        &
         &                                        ]                               , &
         &                      interpolationType= GSL_Interp_cSpline               &
         &                     )
    call self%transfer%populate(                                                    &
         &                      transferLogarithmic                                 &
         &                     )    
    ! Warn if the transfer function, as extrapolated beyond the largest tabulated wavenumber, falls too slowly. For T(k) ∝ k^α the
    ! power spectrum is P(k) ∝ k^{nₛ+2α}, and σ²(M) ∝ M^{-(nₛ+2α+3)/3} at small masses: it grows without limit toward small masses
    ! unless α < -(3+nₛ)/2 ≈ -2. Cold dark matter transfer functions fall as α ≈ -2 (with a logarithmic correction) at large
    ! wavenumbers, and so are close to this limit - we therefore warn only if α > -3/2, for which σ²(M) grows at least as fast as
    ! M^{-1/3} (for nₛ ≈ 1). This most often occurs when the high-wavenumber tail of the tabulation is numerical noise (e.g. the
    ! noise floor of a Boltzmann code's output for a strongly suppressed power spectrum), from which the slope of the extrapolation
    ! is then determined. Only a newly-read tabulation is checked, so that the warning is not repeated for cached tabulations.
    !
    ! Only extrapolation is checked. A tabulation that is instead held fixed beyond its largest wavenumber also gives a power
    ! spectrum falling more slowly than k⁻², but such tabulations (e.g. those from AxionCAMB) typically extend to wavenumbers at
    ! which the transfer function is already negligibly small, so that the resulting σ(M) is affected only at irrelevantly small
    ! masses.
    if (isNewlyRead .and. size(wavenumber) > 1 .and. extrapolateWavenumberHigh == extrapolationTypeExtrapolate) then
       if (self%extrapolateSmooth) then
          slopeExtrapolation=self%slopeSmooth
       else
          slopeExtrapolation=self%transfer%interpolateGradient(wavenumberLogarithmic(size(wavenumber)))
       end if
       ! If a reference transfer function multiplies the tabulated one, include its slope also.
       if (associated(self%transferFunctionReference))                                                               &
            & slopeExtrapolation=+slopeExtrapolation                                                                 &
            &                    +self%transferFunctionReference%logarithmicDerivative(wavenumber(size(wavenumber)))
       if (slopeExtrapolation > slopeExtrapolationMaximum) then
          block
            character(len=11) :: labelSlope, labelWavenumber
            write (labelSlope     ,'(f11.3)') slopeExtrapolation
            write (labelWavenumber,'(e11.4)') wavenumber(size(wavenumber))
            call displayMessage(                                                                                                                                                               &
                 &              displayMagenta()//'WARNING: '//displayReset()//'transfer function in file "'//trim(fileName)//'" is extrapolated beyond the largest tabulated wavenumber'//    &
                 &              ' (k = '//trim(adjustl(labelWavenumber))//' Mpc⁻¹) as T(k) ~ k^α with α = '//trim(adjustl(labelSlope))//'.'//char(10)//                                        &
                 &              '         The power spectrum then falls more slowly than k⁻², so σ(M) grows rapidly toward small masses.'//char(10)//                                          &
                 &              '         This usually means that the high-wavenumber tail of the tabulation is numerical noise: consider truncating the tabulation before that noise begins.' &
                 &             )
          end block
       end if
    end if
    ! Determine local minima of the transfer function.
    if (size(transferLogarithmic) > 2) then
       countLocalMinima=0
       do i=2,size(transferLogarithmic)-1
          if     (                                                   &
               &   transferLogarithmic(i) < transferLogarithmic(i-1) &
               &  .and.                                              &
               &   transferLogarithmic(i) < transferLogarithmic(i+1) &
               & ) countLocalMinima=countLocalMinima+1
       end do
       if (allocated(self%wavenumbersLocalMinima_)) deallocate(self%wavenumbersLocalMinima_)
       allocate(self%wavenumbersLocalMinima_(countLocalMinima))
       countLocalMinima=0
       do i=2,size(transferLogarithmic)-1
          if     (                                                   &
               &   transferLogarithmic(i) < transferLogarithmic(i-1) &
               &  .and.                                              &
               &   transferLogarithmic(i) < transferLogarithmic(i+1) &
               & ) then
             countLocalMinima=countLocalMinima+1
             self%wavenumbersLocalMinima_(countLocalMinima)=wavenumber(i)
          end if
       end do
    else
       allocate(self%wavenumbersLocalMinima_(               0))
    end if
    return

  contains

    subroutine restoreFromCache()
      !!{RST
      Attempt to restore the transfer function from cache.
      !!}
      implicit none
      type(varying_string) :: hashedDescriptor
      
      useCache=0
      if (.not.invalidateCache_ .and. countCache > 0) then
         do i=1,countCache
            hashedDescriptor=self%hashedDescriptor()
            if (cachedTransferFunctions(i)%hashedDescriptor == hashedDescriptor) then
               useCache=i
               exit
            end if
         end do
      end if
      if (useCache /= 0) then
         wavenumber               =cachedTransferFunctions(useCache)%wavenumber
         transfer                 =cachedTransferFunctions(useCache)%transfer
         extrapolateWavenumberLow =cachedTransferFunctions(useCache)%extrapolateWavenumberLow
         extrapolateWavenumberHigh=cachedTransferFunctions(useCache)%extrapolateWavenumberHigh
      end if
      return
    end subroutine restoreFromCache
    
  end subroutine fileReadFile

  subroutine fileDestructor(self)
    !!{RST
    Destructor for the file transfer function class.
    !!}
    implicit none
    type(transferFunctionFile), intent(inout) :: self

    call self%transfer%destroy()
    !![
    <objectDestructor name="self%cosmologyParameters_"     />
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%transferFunctionReference"/>
    !!]
    return
  end subroutine fileDestructor

  double precision function fileValue(self,wavenumber)
    !!{RST
    Return the transfer function at the given wavenumber.
    !!}
    use :: Error             , only : errorStatusOutOfRange               , errorStatusSuccess, Error_Report
    use :: Table_Labels      , only : enumerationExtrapolationTypeDescribe
    use :: ISO_Varying_String, only : var_str
    implicit none
    class           (transferFunctionFile), intent(inout) :: self
    double precision                      , intent(in   ) :: wavenumber
    integer                                               :: status
    double precision                                      :: wavenumberLogarithmic
    
    wavenumberLogarithmic=log(wavenumber)
    if (self%extrapolateSmooth .and. wavenumberLogarithmic > self%wavenumberLogarithmicSmooth) then
       fileValue=exp(self%transferLogarithmicSmooth+self%slopeSmooth*(wavenumberLogarithmic-self%wavenumberLogarithmicSmooth))
       status   =errorStatusSuccess
    else
       fileValue=exp(self%transfer%interpolate(wavenumberLogarithmic,status=status))
    end if
    select case (status)
    case (errorStatusSuccess)
       ! Success - nothing to do.
    case (errorStatusOutOfRange)
       call Error_Report(                                                                                                                                                                   &
            &            var_str('wavenumber is outside tabulated range:')                                                                                                     //char(10)// &
            &            'an extrapolation option "abort" was chosen - either extend the range of your tabulated transfer function or choose a different interpolation method:'          // &
            &            enumerationExtrapolationTypeDescribe()                                                                                                                          // &
            &            {introspection:location}                                                                                                                                           &
            &            )
    case default
       call Error_Report('transfer function interpolation failed for unknown reason'//{introspection:location})
    end select
    if (self%transferFunctionReferenceAvailable)                           &
         & fileValue=+                               fileValue             &
         &           *self%transferFunctionReference%    value(wavenumber)
    return
  end function fileValue

  double precision function fileLogarithmicDerivative(self,wavenumber)
    !!{RST
    Return the logarithmic derivative of the transfer function at the given wavenumber.
    !!}
    use :: Error             , only : errorStatusOutOfRange               , errorStatusSuccess, Error_Report
    use :: Table_Labels      , only : enumerationExtrapolationTypeDescribe
    use :: ISO_Varying_String, only : var_str
    implicit none
    class           (transferFunctionFile), intent(inout) :: self
    double precision                      , intent(in   ) :: wavenumber
    double precision                                      :: wavenumberLogarithmic
    integer                                               :: status

    wavenumberLogarithmic=log(wavenumber)
    if (self%extrapolateSmooth .and. wavenumberLogarithmic > self%wavenumberLogarithmicSmooth) then
       fileLogarithmicDerivative=+self%slopeSmooth
       status                   =errorStatusSuccess
    else
       fileLogarithmicDerivative=+self%transfer%interpolateGradient(log(wavenumber),status=status)
    end if
    select case (status)
    case (errorStatusSuccess)
       ! Success - nothing to do.
    case (errorStatusOutOfRange)
       call Error_Report(                                                                                                                                                                   &
            &            var_str('wavenumber is outside tabulated range:')                                                                                                     //char(10)// &
            &            'an extrapolation option "abort" was chosen - either extend the range of your tabulated transfer function or choose a different interpolation method:'          // &
            &            enumerationExtrapolationTypeDescribe()                                                                                                                          // &
            &            {introspection:location}                                                                                                                                           &
            &            )
    case default
       call Error_Report('transfer function interpolation failed for unknown reason'//{introspection:location})
    end select
    if (self%transferFunctionReferenceAvailable) &
         & fileLogarithmicDerivative=+                               fileLogarithmicDerivative             &
         &                           +self%transferFunctionReference%    logarithmicDerivative(wavenumber)
    return
  end function fileLogarithmicDerivative
  
  subroutine fileWavenumbersLocalMinima(self,wavenumbers)
    !!{RST
    Return a list of wavenumbers corresponding to local minima in the transfer function.
    !!}
    implicit none
    class           (transferFunctionFile), intent(inout)                            :: self
    double precision                      , intent(  out), allocatable, dimension(:) :: wavenumbers

    wavenumbers=self%wavenumbersLocalMinima_
    return
  end subroutine fileWavenumbersLocalMinima
  
  double precision function fileHalfModeMass(self,status)
    !!{RST
    Compute the mass corresponding to the wavenumber at which the transfer function is suppressed by a factor of two relative to a :term:`CDM` transfer function.
    !!}
    use :: Error, only : Error_Report, errorStatusFail, errorStatusSuccess
    implicit none
    class  (transferFunctionFile), intent(inout), target   :: self
    integer                      , intent(  out), optional :: status

    if (self%massHalfModeAvailable) then
       fileHalfModeMass=self%massHalfMode
       if (present(status)) status=errorStatusSuccess
    else
       fileHalfModeMass=0.0d0
       if (present(status)) then
          status=errorStatusFail
       else
          call Error_Report('not supported by this implementation'//{introspection:location})
       end if
    end if
    return
  end function fileHalfModeMass

  double precision function fileQuarterModeMass(self,status)
    !!{RST
    Compute the mass corresponding to the wavenumber at which the transfer function is suppressed by a factor of four relative to a :term:`CDM` transfer function.
    !!}
    use :: Error, only : Error_Report, errorStatusFail
    implicit none
    class  (transferFunctionFile), intent(inout), target   :: self
    integer                      , intent(  out), optional :: status
    
    if (self%massQuarterModeAvailable) then
       fileQuarterModeMass=self%massQuarterMode
       if (present(status)) status=errorStatusSuccess
    else
       fileQuarterModeMass=0.0d0
       if (present(status)) then
          status=errorStatusFail
       else
          call Error_Report('not supported by this implementation'//{introspection:location})
       end if
    end if
    return
  end function fileQuarterModeMass

  double precision function fileFractionModeMass(self,fraction,status)
    !!{RST
    Compute the mass corresponding to the wavenumber at which the transfer function is reduced by ``fraction`` relative to a :term:`CDM` transfer function.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    use :: Error                   , only : Error_Report, errorStatusFail
    implicit none
    class           (transferFunctionFile), intent(inout), target   :: self
    double precision                      , intent(in   )           :: fraction
    integer                               , intent(  out), optional :: status
    double precision                                                :: fractionCurrent, fractionPrevious, &
         &                                                             wavenumber     , matterDensity
    integer                                                         :: j
    logical                                                         :: modeFound
    
    if (present(status)) status=errorStatusSuccess
    if (self%transferFunctionReferenceAvailable) then
       matterDensity          =+self%cosmologyParameters_%OmegaMatter    () &
            &                  *self%cosmologyParameters_%densityCritical()
       ! Step from large to small scales until the target fraction is reached.
       fractionCurrent =0.0d0
       fractionPrevious=0.0d0
       modeFound       =.false.
       do j=1,self%transfer%size()
          fractionPrevious=+fractionCurrent
          fractionCurrent =+exp(self%transfer%y(j))
          if (fractionCurrent < fraction) then
             if (j > 1) then            
                ! Interpolate to find the exact wavenumber.
                wavenumber=+exp(                                                                      &
                     &          +(+              fraction          -              fractionPrevious  ) &
                     &          /(+              fractionCurrent   -              fractionPrevious  ) &
                     &          *(+self%transfer%x              (j)-self%transfer%x            (j-1)) &
                     &          +                                   self%transfer%x            (j-1)  &
                     &         )
                ! Compute the mode mass. As a default choice, the wavenumber is converted to a length scale assuming
                ! R = λ/2 = π/k [see Eq.(9) of Schneider et al. (2012; http://adsabs.harvard.edu/abs/2012MNRAS.424..684S)].
                modeFound           =.true.
                fileFractionModeMass=+4.0d0         &
                     &               *Pi            &
                     &               /3.0d0         &
                     &               *matterDensity &
                     &               *(             &
                     &                 +Pi          &
                     &                 /wavenumber  &
                     &                )**3
             end if
             exit
          end if
       end do
       if (.not.modeFound) then
          fileFractionModeMass=0.0d0
          if (present(status)) then
             status=errorStatusFail
          else
             call Error_Report('not supported by this implementation'//{introspection:location})
          end if
       end if
    else
       fileFractionModeMass=0.0d0
       if (present(status)) then
          status=errorStatusFail
       else
          call Error_Report('not supported by this implementation'//{introspection:location})
       end if
    end if
    return
  end function fileFractionModeMass

  double precision function fileEpochTime(self)
    !!{RST
    Return the cosmic time at the epoch at which this transfer function is defined.
    !!}
    implicit none
    class(transferFunctionFile), intent(inout) :: self

    fileEpochTime=self%time
    return
  end function fileEpochTime
