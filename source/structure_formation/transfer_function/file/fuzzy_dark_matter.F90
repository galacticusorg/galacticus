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

!+    Contributions to this file made by: Andrew Benson, Xiaolong Du, Claude.

  !!{RST
  Implements a file-based transfer function class for fuzzy dark matter.
  !!}

  use :: Dark_Matter_Particles, only : darkMatterParticleClass, darkMatterParticleFuzzyDarkMatter

  !![
  <transferFunction name="transferFunctionFileFuzzyDarkMatter" docformat="rst">
   <description>
   Provides a fuzzy dark matter transfer function from a tabulation given in an HDF5 file with the following structure:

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
         GROUP "darkMatter" {
            DATASET "transferFunctionZ0.0000" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SIMPLE { ( 1000 ) / ( 1000 ) }
            }
         }
         GROUP "parameters" {
            ATTRIBUTE "HubbleConstant" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaBaryon" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaDarkEnergy" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "OmegaMatter" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "temperatureCMB" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "fuzzyDMMass" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
            ATTRIBUTE "fuzzyDMDensityFraction" {
               DATATYPE  H5T_IEEE_F64LE
               DATASPACE  SCALAR
            }
         }
         DATASET "wavenumber" {
            DATATYPE  H5T_IEEE_F64LE
            DATASPACE  SIMPLE { ( 1000 ) / ( 1000 ) }
         }
      }
      }

   The transfer function at redshift :math:`z` is read from the dataset in the ``darkMatter`` group named ``transferFunctionZ``
   followed by :math:`z` written with four decimal places (e.g. ``transferFunctionZ0.0000``). If ``[transferFunctionType]=total``, a ``baryons`` group holding
   the matching baryon transfer function is also required. The ``fuzzyDMMass`` attribute is the particle mass in keV.
   </description>
  </transferFunction>
  !!]
  type, extends(transferFunctionFile) :: transferFunctionFileFuzzyDarkMatter
     !!{RST
     A transfer function class which interpolates a fuzzy dark matter transfer function given in a file.
     !!}
     private
     class(darkMatterParticleClass), pointer :: darkMatterParticle_ => null()
   contains
     final     ::                    fileFuzzyDarkMatterDestructor
     procedure :: readFile        => fileFuzzyDarkMatterReadFile
     procedure :: halfModeMass    => fileFuzzyDarkMatterHalfModeMass
     procedure :: quarterModeMass => fileFuzzyDarkMatterQuarterModeMass
  end type transferFunctionFileFuzzyDarkMatter

  interface transferFunctionFileFuzzyDarkMatter
     !!{RST
     Constructors for the fileFuzzyDarkMatter transfer function class.
     !!}
     module procedure fileFuzzyDarkMatterConstructorParameters
     module procedure fileFuzzyDarkMatterConstructorInternal
  end interface transferFunctionFileFuzzyDarkMatter

contains

  function fileFuzzyDarkMatterConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the fileFuzzyDarkMatter transfer function class which takes a parameter set as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (transferFunctionFileFuzzyDarkMatter)                :: self
    type            (inputParameters                    ), intent(inout) :: parameters
    class           (cosmologyParametersClass           ), pointer       :: cosmologyParameters_
    class           (cosmologyFunctionsClass            ), pointer       :: cosmologyFunctions_
    class           (darkMatterParticleClass            ), pointer       :: darkMatterParticle_
    type            (varying_string                     )                :: fileName            , transferFunctionType
    double precision                                                     :: redshift            , factorWavenumberSmoothExtrapolation
    logical                                                              :: acceptNegativeValues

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
      <defaultValue>2.0d0</defaultValue>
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
    <objectBuilder class="darkMatterParticle"  name="darkMatterParticle_"  source="parameters"/>
    !!]
    self=transferFunctionFileFuzzyDarkMatter(char(fileName),enumerationTransferFunctionTypeEncode(char(transferFunctionType),includesPrefix=.false.),redshift,acceptNegativeValues,factorWavenumberSmoothExtrapolation,cosmologyParameters_,cosmologyFunctions_,darkMatterParticle_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>
    <objectDestructor name="cosmologyFunctions_" />
    <objectDestructor name="darkMatterParticle_" />
    !!]
    return
  end function fileFuzzyDarkMatterConstructorParameters

  function fileFuzzyDarkMatterConstructorInternal(fileName,transferFunctionType,redshift,acceptNegativeValues,factorWavenumberSmoothExtrapolation,cosmologyParameters_,cosmologyFunctions_,darkMatterParticle_) result(self)
    !!{RST
    Internal constructor for the fileFuzzyDarkMatter transfer function class.
    !!}
    implicit none
    type            (transferFunctionFileFuzzyDarkMatter)                        :: self
    character       (len=*                              ), intent(in   )         :: fileName
    type            (enumerationTransferFunctionTypeType), intent(in   )         :: transferFunctionType
    double precision                                     , intent(in   )         :: redshift            , factorWavenumberSmoothExtrapolation
    logical                                              , intent(in   )         :: acceptNegativeValues
    class           (cosmologyParametersClass           ), intent(in   ), target :: cosmologyParameters_
    class           (cosmologyFunctionsClass            ), intent(in   ), target :: cosmologyFunctions_
    class           (darkMatterParticleClass            ), intent(in   ), target :: darkMatterParticle_
    !![
    <constructorAssign variables="fileName, transferFunctionType, redshift, acceptNegativeValues, factorWavenumberSmoothExtrapolation, *cosmologyParameters_, *cosmologyFunctions_, *darkMatterParticle_"/>
    !!]

    ! The transfer function is read from a file supplied by the user, so no locking is needed (and the file's directory may
    ! not be writable, as locking would require). Subclasses which create the file on the fly must set useLock themselves.
    self%useLock                           =.false.
    ! No reference transfer function is used.
    self%transferFunctionReferenceAvailable=.false.
    ! Negative values can be accepted through a parameter.
    self%acceptNegativeValuesIsParameter   =.true.
    self%time                              =self%cosmologyFunctions_%cosmicTime(self%cosmologyFunctions_%expansionFactorFromRedshift(redshift))
    call self%readFile(fileName)
    return
  end function fileFuzzyDarkMatterConstructorInternal

  subroutine fileFuzzyDarkMatterDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`transferFunctionFileFuzzyDarkMatter` transfer function class.
    !!}
    implicit none
    type(transferFunctionFileFuzzyDarkMatter), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterParticle_"/>
    !!]
    return
  end subroutine fileFuzzyDarkMatterDestructor

  subroutine fileFuzzyDarkMatterReadFile(self,fileName,invalidateCache,lockCache)
    !!{RST
    Read in the transfer function data from a file.
    !!}
    use :: Display             , only : displayMessage
    use :: Error               , only : Error_Report
    use :: File_Utilities      , only : File_Lock     , File_Unlock
    use :: HDF5_Access         , only : hdf5Access
    use :: IO_HDF5             , only : hdf5File      , hdf5Group
    use :: Numerical_Comparison, only : Values_Differ
    implicit none
    class           (transferFunctionFileFuzzyDarkMatter), intent(inout)           :: self
    character       (len=*                              ), intent(in   )           :: fileName
    logical                                              , intent(in   ), optional :: invalidateCache, lockCache
    double precision                                                               :: fuzzyDMMass    , fuzzyDMDensityFraction
    type            (lockDescriptor                     )                          :: fileLock
    
    ! Open and read the HDF5 data file. The file is only read here, so a shared lock suffices (if locking is used).
    if (self%useLock) call File_Lock(fileName,fileLock,lockIsShared=.true.)
    !$ call hdf5Access%set()
    hdf5ReadScope: block
      type(hdf5File ) :: fileObject
      type(hdf5Group) :: parametersObject
      fileObject=hdf5File(fileName,readOnly=.true.)
      ! Check that the fuzzy dark matter parameters match.
      parametersObject=fileObject%openGroup('parameters')
      call parametersObject%readAttribute('fuzzyDMMass'           ,fuzzyDMMass           )
      call parametersObject%readAttribute('fuzzyDMDensityFraction',fuzzyDMDensityFraction)
      select type (darkMatterParticle_ => self%darkMatterParticle_)
      class is (darkMatterParticleFuzzyDarkMatter)
         if (Values_Differ(fuzzyDMMass           ,darkMatterParticle_%mass           (),relTol=1.0d-3)) &
              & call displayMessage('fuzzyDMMass from transfer function file does not match internal value'           )
         if (Values_Differ(fuzzyDMDensityFraction,darkMatterParticle_%densityFraction(),absTol=1.0d-3)) &
              & call displayMessage('fuzzyDMDensityFraction from transfer function file does not match internal value')
      class default
         call Error_Report('transfer function expects a fuzzy dark matter particle'//{introspection:location})
      end select
    end block hdf5ReadScope
    !$ call hdf5Access%unset()
    if (self%useLock) call File_Unlock(fileLock)
    ! Read the data file, passing on the cache options.
    call self%transferFunctionFile%readFile(fileName,invalidateCache,lockCache)
    return
  end subroutine fileFuzzyDarkMatterReadFile

  double precision function fileFuzzyDarkMatterHalfModeMass(self,status)
    !!{RST
    Compute the mass corresponding to the wavenumber at which the transfer function is suppressed by a factor of two relative to a :term:`CDM` transfer function. Here the fitting function from :cite:t:`hu_fuzzy_2000` has been used. Note that: (1) In :cite:t:`hu_fuzzy_2000`, the half-mode wavenumber is defined as the scale at which the matter power spectrum, instead of the transfer function, is suppressed by a factor of two. A correction factor has been added in the calculations to be consistent with the common definition. (2) For a mixed :term:`CDM` and :term:`FDM` model, the half-mode wavenumber is not well defined.
    !!}
    use :: Error                       , only : errorStatusFail, errorStatusSuccess
    use :: Numerical_Constants_Math    , only : Pi
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (transferFunctionFileFuzzyDarkMatter), intent(inout), target   :: self
    integer                                              , intent(  out), optional :: status
    double precision                                                               :: matterDensity, wavenumberHalfMode
    double precision                                                               :: m22

    fileFuzzyDarkMatterHalfModeMass=0.0d0
    select type (darkMatterParticle_ => self%darkMatterParticle_)
    class is (darkMatterParticleFuzzyDarkMatter)
       if (darkMatterParticle_%densityFraction() == 1.0d0) then
          matterDensity=+self%cosmologyParameters_%OmegaMatter    () &
               &        *self%cosmologyParameters_%densityCritical()
          ! Particle mass in units of $10^{-22}$~eV.
          m22                            =+darkMatterParticle_%mass() &
               &                          *kilo                       &
               &                          /1.0d-22
          wavenumberHalfMode             =+1.108d0              &
               &                          *4.5d0                &
               &                          *m22**(4.0d0/9.0d0)
          ! Compute corresponding mass scale. As a default choice, the wavenumber is converted to a length scale assuming
          ! R = λ/2 = π/k [see Eq.(9) of Schneider et al. (2012; http://adsabs.harvard.edu/abs/2012MNRAS.424..684S)].
          fileFuzzyDarkMatterHalfModeMass=+4.0d0                &
               &                          *Pi                   &
               &                          /3.0d0                &
               &                          *matterDensity        &
               &                          *(                    &
               &                            +Pi                 &
               &                            /wavenumberHalfMode &
               &                           )**3
       else
          ! The half-mode mass is not defined for a mixed model. Report this to the caller if a status was requested, otherwise abort.
          if (present(status)) then
             status=errorStatusFail
             return
          end if
          call Error_Report('half-mode mass is not well defined for a mixed CDM and fuzzy dark matter model'//{introspection:location})
       end if
    class default
       call Error_Report('transfer function expects a fuzzy dark matter particle'//{introspection:location})
    end select
    if (present(status)) status=errorStatusSuccess
    return
  end function fileFuzzyDarkMatterHalfModeMass

  double precision function fileFuzzyDarkMatterQuarterModeMass(self,status)
    !!{RST
    Compute the mass corresponding to the wavenumber at which the transfer function is suppressed by a factor of four relative to a :term:`CDM` transfer function.
    !!}
    use :: Error                       , only : errorStatusFail, errorStatusSuccess
    use :: Numerical_Constants_Math    , only : Pi
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    class           (transferFunctionFileFuzzyDarkMatter), intent(inout), target   :: self
    integer                                              , intent(  out), optional :: status
    double precision                                                               :: matterDensity, wavenumberQuarterMode
    double precision                                                               :: m22

    fileFuzzyDarkMatterQuarterModeMass=0.0d0
    select type (darkMatterParticle_ => self%darkMatterParticle_)
    class is (darkMatterParticleFuzzyDarkMatter)
       if (darkMatterParticle_%densityFraction() == 1.0d0) then
          matterDensity=+self%cosmologyParameters_%OmegaMatter    () &
               &        *self%cosmologyParameters_%densityCritical()
          ! Particle mass in units of $10^{-22}$~eV.
          m22                               =+darkMatterParticle_%mass() &
               &                             *kilo                       &
               &                             /1.0d-22
          wavenumberQuarterMode             =+1.230d0                 &
               &                             *4.5d0                   &
               &                             *m22**(4.0d0/9.0d0)
          ! Compute corresponding mass scale. As a default choice, the wavenumber is converted to a length scale assuming
          ! R = λ/2 = π/k [see Eq.(9) of Schneider et al. (2012; http://adsabs.harvard.edu/abs/2012MNRAS.424..684S)].
          fileFuzzyDarkMatterQuarterModeMass=+4.0d0                   &
               &                             *Pi                      &
               &                             /3.0d0                   &
               &                             *matterDensity           &
               &                             *(                       &
               &                               +Pi                    &
               &                               /wavenumberQuarterMode &
               &                              )**3
       else
          ! The quarter-mode mass is not defined for a mixed model. Report this to the caller if a status was requested, otherwise abort.
          if (present(status)) then
             status=errorStatusFail
             return
          end if
          call Error_Report('quarter-mode mass is not well defined for a mixed CDM and fuzzy dark matter model'//{introspection:location})
       end if
    class default
       call Error_Report('transfer function expects a fuzzy dark matter particle'//{introspection:location})
    end select
    if (present(status)) status=errorStatusSuccess
    return
  end function fileFuzzyDarkMatterQuarterModeMass
