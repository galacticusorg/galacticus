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

!+    Contributions to this file made by: Yu Zhao, Andrew Benson, Claude, ChatGPT.

  !!{RST
  An implementation of fuzzy dark matter halo profiles using the soliton and NFW mass distribution.
  !!}

  use :: Dark_Matter_Halo_Scales            , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Particles              , only : darkMatterParticleClass
  use :: Dark_Matter_Profiles_Soliton_Status, only : enumerationSolitonStatusType     , solitonStatusUninitialized     , solitonStatusSolitonNFW, &
       &                                             solitonStatusSolitonOnly         , solitonStatusNfwOnly
  use :: Mass_Distributions                 , only : enumerationNonAnalyticSolversType, massDistributionSphericalHeated
  use :: Cosmology_Parameters               , only : cosmologyParametersClass
  use :: Cosmology_Functions                , only : cosmologyFunctionsClass
  use :: Virial_Density_Contrast            , only : virialDensityContrastClass
  use :: Statistics_Distributions           , only : distributionFunction1DNormal
  !![
  <darkMatterProfileDMO name="darkMatterProfileDMOSolitonNFWHeated" docformat="rst">
   <description>
   A dark matter profile DMO class which builds :galacticus-class:`massDistributionSolitonNFWHeated` objects to implement the
   :term:`FDM` profile. The inner region follows the soliton solution, while the outer region transitions to a heated NFW
   envelope. The core-halo mass relation and core radius are computed following :cite:t:`chan_diversity_2022`, while the core
   density normalization follows :cite:t:`schive_understanding_2014`.

   Note that tidal heating is applied to the NFW envelope only, and never to the solitonic core: the core is a coherent ground
   state of the wave equation governing the fuzzy dark matter field, rather than a collection of particles on orbits, and so does
   not respond to tidal heating in the way that a collisionless profile does. In consequence a halo which has been stripped down
   to its core, and which is therefore described by :galacticus-class:`massDistributionSoliton` alone, carries no heating at all.

   The structural state of each halo is recorded in the ``solitonStatus`` meta-property. A halo is determined, once, to be either
   soliton+NFW or NFW-only, and is never afterwards reconsidered---so that it can not move back and forth between the two
   descriptions as its properties evolve, which would be unphysical and would present the ODE solver with discontinuous changes in
   the density profile. A soliton+NFW halo may subsequently become soliton-only, if tidal stripping removes its NFW envelope; that
   state, too, is permanent.
   </description>
   <deepCopy>
    <functionClass variables="massDistributionHeated_"/>
   </deepCopy>
   <stateStorable>
    <functionClass variables="massDistributionHeated_"/>
   </stateStorable>
  </darkMatterProfileDMO>
  !!]
  type, extends(darkMatterProfileDMOClass) :: darkMatterProfileDMOSolitonNFWHeated
     !!{RST
     A dark matter halo profile class implementing :term:`FDM` dark matter halos.
     !!}
     private
     double precision                                             :: massParticle
     class           (darkMatterHaloScaleClass         ), pointer :: darkMatterHaloScale_                => null()
     class           (darkMatterProfileDMOClass        ), pointer :: darkMatterProfileDMO_               => null()
     class           (darkMatterProfileHeatingClass    ), pointer :: darkMatterProfileHeating_           => null()
     type            (massDistributionSphericalHeated  ), pointer :: massDistributionHeated_             => null()
     class           (cosmologyParametersClass         ), pointer :: cosmologyParameters_                => null()
     class           (cosmologyFunctionsClass          ), pointer :: cosmologyFunctions_                 => null()
     class           (darkMatterParticleClass          ), pointer :: darkMatterParticle_                 => null()
     class           (virialDensityContrastClass       ), pointer :: virialDensityContrast_              => null()
     type            (distributionFunction1DNormal     )          :: massCoreScatter
     type            (enumerationNonAnalyticSolversType)          :: nonAnalyticSolver
     logical                                                      :: tolerateVelocityMaximumFailure               , tolerateEnclosedMassIntegrationFailure    , &
          &                                                          toleratePotentialIntegrationFailure          , velocityDispersionApproximate
     double precision                                             :: toleranceRelativeVelocityDispersion          , toleranceRelativeVelocityDispersionMaximum, &
          &                                                          fractionRadiusFinalSmall                     , toleranceRelativePotential
     double precision                                             :: radiusVirialPrevious                         , radiusScalePrevious                       , &
          &                                                          radiusCorePrevious                           , radiusSolitonPrevious                     , &
          &                                                          densityCorePrevious                          , densityScalePrevious                      , &
          &                                                          massCorePrevious                             , scatterFractional
     integer          (kind_int8                      )           :: lastUniqueID
     integer                                                      :: randomOffsetID                               , densityCoreID                             , &
          &                                                          radiusCoreID                                 , radiusSolitonID                           , &
          &                                                          massCoreNormalID                             , massCoreID                                , &
          &                                                          zetaID                                       , solitonStatusID
   contains
     !![
     <methods docformat="rst">
       <method method="computeProperties" description="Compute properties of the mass distribution."/>
       <method method="calculationReset"  description="Reset memoized calculations."                />
     </methods>
     !!]
     final     ::                      solitonNFWHeatedDestructor
     procedure :: get               => solitonNFWHeatedGet
     procedure :: autoHook          => solitonNFWHeatedAutoHook
     procedure :: calculationReset  => solitonNFWHeatedCalculationReset
     procedure :: computeProperties => solitonNFWHeatedComputeProperties
  end type darkMatterProfileDMOSolitonNFWHeated

  interface darkMatterProfileDMOSolitonNFWHeated
     !!{RST
     Constructors for the ``solitonNFWHeated`` dark matter halo profile class.
     !!}
     module procedure solitonNFWHeatedConstructorParameters
     module procedure solitonNFWHeatedConstructorInternal
  end interface darkMatterProfileDMOSolitonNFWHeated

  ! Sub-module scope variable used in root finding.
  class           (darkMatterProfileDMOSolitonNFWHeated), pointer  :: self_       => null()
  double precision                                                 :: radiusCore_ , densityCore_
  !$omp threadprivate(self_, radiusCore_, densityCore_)

contains

  function solitonNFWHeatedConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`darkMatterProfileDMOSolitonNFWHeated` dark matter halo profile class which takes a parameter set as input.
    !!}
    use :: Mass_Distributions, only : enumerationNonAnalyticSolversEncode
    use :: Input_Parameters  , only : inputParameter                     , inputParameters
    implicit none
    type            (darkMatterProfileDMOSolitonNFWHeated)                :: self
    type            (inputParameters                     ), intent(inout) :: parameters
    class           (darkMatterProfileHeatingClass       ), pointer       :: darkMatterProfileHeating_
    class           (darkMatterHaloScaleClass            ), pointer       :: darkMatterHaloScale_
    class           (darkMatterParticleClass             ), pointer       :: darkMatterParticle_
    class           (cosmologyFunctionsClass             ), pointer       :: cosmologyFunctions_
    class           (cosmologyParametersClass            ), pointer       :: cosmologyParameters_
    class           (virialDensityContrastClass          ), pointer       :: virialDensityContrast_
    type            (varying_string                      )                :: nonAnalyticSolver
    logical                                                               :: tolerateVelocityMaximumFailure     , tolerateEnclosedMassIntegrationFailure    , &
         &                                                                   toleratePotentialIntegrationFailure, velocityDispersionApproximate
    double precision                                                      :: toleranceRelativeVelocityDispersion, toleranceRelativeVelocityDispersionMaximum, &
         &                                                                   fractionRadiusFinalSmall           , toleranceRelativePotential                , &
         &                                                                   scatterFractional

    !![
    <inputParameter docformat="rst">
      <name>nonAnalyticSolver</name>
      <defaultValue>var_str('fallThrough')</defaultValue>
      <source>parameters</source>
      <description>
      Selects how solutions are computed when no analytic solution is available. If set to "``fallThrough``" then the solution ignoring heating is used, while if set to "``numerical``" then numerical solvers are used to find solutions.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tolerateEnclosedMassIntegrationFailure</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, tolerate failures to find the mass enclosed as a function of radius.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>tolerateVelocityMaximumFailure</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, tolerate failures to find the radius of the maximum circular velocity.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleratePotentialIntegrationFailure</name>
      <defaultValue>.false.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, tolerate numerical failures when computing the gravitational potential of the heated soliton-NFW dark matter profile (e.g. due to extreme heating), allowing the calculation to proceed with a fallback result.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>velocityDispersionApproximate</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If ``true``, radial velocity dispersion is computed using an approximate method in which we assume that :math:`\sigma_\mathrm{r}^2(r) \rightarrow \sigma_\mathrm{r}^2(r) - (2/3) \epsilon(r)`, where :math:`\epsilon(r)` is the specific heating energy. If ``false`` then radial velocity dispersion is computed by numerically solving the Jeans equation.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelativeVelocityDispersion</name>
      <defaultValue>1.0d-6</defaultValue>
      <source>parameters</source>
      <description>
      The relative tolerance to use in numerical solutions for the velocity dispersion.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelativeVelocityDispersionMaximum</name>
      <defaultValue>1.0d-3</defaultValue>
      <source>parameters</source>
      <description>
      The maximum relative tolerance to use in numerical solutions for the velocity dispersion.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>fractionRadiusFinalSmall</name>
      <defaultValue>1.0d-3</defaultValue>
      <source>parameters</source>
      <description>
      The initial radius is limited to be no smaller than this fraction of the final radius. This can help avoid problems in profiles that are extremely close to being disrupted.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelativePotential</name>
      <defaultValue>1.0d-3</defaultValue>
      <source>parameters</source>
      <description>
      The maximum allowed relative tolerance to use in numerical solutions for the gravitational potential in dark-matter-only density profiles before aborting.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>scatterFractional</name>
      <defaultValue>0.5d0</defaultValue>
      <source>parameters</source>
      <description>
      The fractional scatter in the solitonic core-halo mass relation (default corresponds to a 50% fractional scatter).
      </description>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"      name="darkMatterHaloScale_"      source="parameters"/>
    <objectBuilder class="darkMatterParticle"       name="darkMatterParticle_"       source="parameters"/>
    <objectBuilder class="darkMatterProfileHeating" name="darkMatterProfileHeating_" source="parameters"/>
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <objectBuilder class="cosmologyParameters"      name="cosmologyParameters_"      source="parameters"/>
    <objectBuilder class="virialDensityContrast"    name="virialDensityContrast_"    source="parameters"/>
    !!]
    self = darkMatterProfileDMOSolitonNFWHeated(enumerationNonAnalyticSolversEncode(char(nonAnalyticSolver),includesPrefix=.false.),darkMatterHaloScale_,darkMatterParticle_,darkMatterProfileHeating_,cosmologyFunctions_,cosmologyParameters_,virialDensityContrast_,toleranceRelativeVelocityDispersion,toleranceRelativeVelocityDispersionMaximum,tolerateEnclosedMassIntegrationFailure,tolerateVelocityMaximumFailure,toleratePotentialIntegrationFailure,velocityDispersionApproximate,fractionRadiusFinalSmall,toleranceRelativePotential,scatterFractional)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"     />
    <objectDestructor name="darkMatterParticle_"      />
    <objectDestructor name="darkMatterProfileHeating_"/>
    <objectDestructor name="cosmologyFunctions_"      />
    <objectDestructor name="cosmologyParameters_"     />
    <objectDestructor name="virialDensityContrast_"   />
    !!]
    return
  end function solitonNFWHeatedConstructorParameters

  function solitonNFWHeatedConstructorInternal(nonAnalyticSolver,darkMatterHaloScale_,darkMatterParticle_,darkMatterProfileHeating_,cosmologyFunctions_,cosmologyParameters_,virialDensityContrast_,toleranceRelativeVelocityDispersion,toleranceRelativeVelocityDispersionMaximum,tolerateEnclosedMassIntegrationFailure,tolerateVelocityMaximumFailure,toleratePotentialIntegrationFailure,velocityDispersionApproximate,fractionRadiusFinalSmall,toleranceRelativePotential,scatterFractional) result(self)
    !!{RST
    Generic constructor for the :galacticus-class:`darkMatterProfileDMOSolitonNFWHeated` dark matter halo profile class.
    !!}
    use :: Mass_Distributions          , only : enumerationNonAnalyticSolversIsValid
    use :: Error                       , only : Error_Report
    use :: Dark_Matter_Particles       , only : darkMatterParticleFuzzyDarkMatter
    use :: Numerical_Constants_Prefixes, only : kilo
    implicit none
    type            (darkMatterProfileDMOSolitonNFWHeated)                     :: self
    class           (darkMatterProfileHeatingClass       ), intent(in), target :: darkMatterProfileHeating_
    class           (darkMatterHaloScaleClass            ), intent(in), target :: darkMatterHaloScale_
    class           (darkMatterParticleClass             ), intent(in), target :: darkMatterParticle_
    class           (cosmologyFunctionsClass             ), intent(in), target :: cosmologyFunctions_
    class           (cosmologyParametersClass            ), intent(in), target :: cosmologyParameters_
    class           (virialDensityContrastClass          ), intent(in), target :: virialDensityContrast_
    type            (enumerationNonAnalyticSolversType   ), intent(in)         :: nonAnalyticSolver
    logical                                               , intent(in)         :: tolerateVelocityMaximumFailure        , toleratePotentialIntegrationFailure       , &
         &                                                                        tolerateEnclosedMassIntegrationFailure, velocityDispersionApproximate
    double precision                                      , intent(in)         :: toleranceRelativeVelocityDispersion   , toleranceRelativeVelocityDispersionMaximum, &
         &                                                                        fractionRadiusFinalSmall              , toleranceRelativePotential                , &
         &                                                                        scatterFractional
    !![
    <constructorAssign variables="nonAnalyticSolver,*darkMatterHaloScale_,*darkMatterParticle_,*darkMatterProfileHeating_,*cosmologyFunctions_,*cosmologyParameters_,*virialDensityContrast_,toleranceRelativeVelocityDispersion,toleranceRelativeVelocityDispersionMaximum,tolerateEnclosedMassIntegrationFailure,tolerateVelocityMaximumFailure,toleratePotentialIntegrationFailure,velocityDispersionApproximate,fractionRadiusFinalSmall,toleranceRelativePotential,scatterFractional"/>
    <addMetaProperty component="darkMatterProfile" name="solitonRandomOffset"   id="self%randomOffsetID"   isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonStatus"         id="self%solitonStatusID"  type="integer"    isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonDensityCore"    id="self%densityCoreID"    isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonRadiusCore"     id="self%radiusCoreID"     isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonRadiusSoliton"  id="self%radiusSolitonID"  isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonMassCoreNormal" id="self%massCoreNormalID" isEvolvable="yes" isCreator="no"/>
    <addMetaProperty component="darkMatterProfile" name="solitonMassCore"       id="self%massCoreID"       isEvolvable="no"  isCreator="yes"/>
    <addMetaProperty component="darkMatterProfile" name="solitonZeta"           id="self%zetaID"           isEvolvable="no"  isCreator="yes"/>
    !!]

    self%lastUniqueID   =-huge(1_kind_int8)
    self%massCoreScatter=distributionFunction1DNormal(mean=0.0d0,variance=log10(1.0d0+scatterFractional)**2)
    select type (darkMatterParticle_ => self%darkMatterParticle_)
    class is (darkMatterParticleFuzzyDarkMatter)
       self%massParticle=+darkMatterParticle_%mass()*kilo
    class default
       call Error_Report('expected a `darkMatterParticleFuzzyDarkMatter` dark matter particle object'//{introspection:location})
    end select
    !![
    <componentPropertyAssert class="darkMatterProfile" properties="scale" require="gettable"/>
    !!]
    ! Validate.
    if (.not.enumerationNonAnalyticSolversIsValid(nonAnalyticSolver)) call Error_Report('invalid non-analytic solver type'//{introspection:location})
    ! Construct an NFW profile.
    allocate(darkMatterProfileDMONFW :: self%darkMatterProfileDMO_)
    select type (darkMatterProfileDMO_ => self%darkMatterProfileDMO_)
    type is (darkMatterProfileDMONFW)
       !![
       <referenceConstruct isResult="yes" owner="self" nameAssociated="darkMatterProfileDMO_"  object="darkMatterProfileDMO_">
	 <constructor>
	   darkMatterProfileDMONFW(                                                           &amp;
	    &amp;                  velocityDispersionUseSeriesExpansion=.true.              , &amp;
	    &amp;                  darkMatterHaloScale_                =darkMatterHaloScale_  &amp;
	    &amp;                 )
	 </constructor>
       </referenceConstruct>
       !!]
    end select
    return
  end function solitonNFWHeatedConstructorInternal

  subroutine solitonNFWHeatedAutoHook(self)
    !!{RST
    Attach to the calculation reset event.
    !!}
    use :: Events_Hooks, only : calculationResetEvent, openMPThreadBindingAllLevels
    implicit none
    class(darkMatterProfileDMOSolitonNFWHeated), intent(inout) :: self

    call calculationResetEvent%attach(self,solitonNFWHeatedCalculationReset,openMPThreadBindingAllLevels,label='darkMatterProfileDMOSolitonNFWHeated')
    return
  end subroutine solitonNFWHeatedAutoHook

  subroutine solitonNFWHeatedDestructor(self)
    !!{RST
    Destructor for the ``solitonNFWHeated`` dark matter halo profile class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(darkMatterProfileDMOSolitonNFWHeated), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"     />
    <objectDestructor name="self%darkMatterParticle_"      />
    <objectDestructor name="self%darkMatterProfileDMO_"    />
    <objectDestructor name="self%darkMatterProfileHeating_"/>
    <objectDestructor name="self%massDistributionHeated_"  />
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%cosmologyParameters_"     />
    <objectDestructor name="self%virialDensityContrast_"   />
    !!]
    if (calculationResetEvent%isAttached(self,solitonNFWHeatedCalculationReset)) call calculationResetEvent%detach(self,solitonNFWHeatedCalculationReset)
    return
  end subroutine solitonNFWHeatedDestructor

  subroutine solitonNFWHeatedCalculationReset(self,node,uniqueID)
    !!{RST
    Reset the dark matter profile calculation.
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class  (darkMatterProfileDMOSolitonNFWHeated), intent(inout) :: self
    type   (treeNode                            ), intent(inout) :: node
    integer(kind_int8                           ), intent(in   ) :: uniqueID
    !$GLC attributes unused :: node

    self%lastUniqueID         =uniqueID
    self%radiusVirialPrevious =-huge(0.0d0)
    self%radiusScalePrevious  =-huge(0.0d0)
    self%radiusCorePrevious   =-huge(0.0d0)
    self%radiusSolitonPrevious=-huge(0.0d0)
    self%densityCorePrevious  =-huge(0.0d0)
    self%densityScalePrevious =-huge(0.0d0)
    self%massCorePrevious     =-huge(0.0d0)
    return
  end subroutine solitonNFWHeatedCalculationReset

  function solitonNFWHeatedGet(self,node,weightBy,weightIndex) result(massDistribution_)
    !!{RST
    Return the soliton plus NFW fuzzy dark matter mass distribution for the given ``node``.
    !!}
    use :: Error                     , only : Error_Report
    use :: Galacticus_Nodes          , only : nodeComponentBasic              , nodeComponentDarkMatterProfile
    use :: Galactic_Structure_Options, only : componentTypeDarkHalo           , massTypeDark                          , weightByMass
    use :: Mass_Distributions        , only : massDistributionSoliton         , kinematicsDistributionSoliton, &
         &                                    massDistributionSolitonNFWHeated, kinematicsDistributionSolitonNFWHeated, kinematicsDistributionNFW   , &
         &                                    kinematicsDistributionClass     , massDistributionSpherical             , massDistributionNFW         , &
         &                                    kinematicsDistributionHeated    , massDistributionSphericalHeated       , massDistributionHeatingClass
    implicit none
    class           (darkMatterProfileDMOSolitonNFWHeated), intent(inout)           :: self
    class           (massDistributionClass               ), pointer                 :: massDistribution_
    class           (kinematicsDistributionClass         ), pointer                 :: kinematicsDistribution_ , kinematicsDistributionNFW_
    class           (massDistributionClass               ), pointer                 :: massDistributionNFW_
    class           (massDistributionHeatingClass        ), pointer                 :: massDistributionHeating_
    type            (treeNode                            ), intent(inout)           :: node
    class           (nodeComponentBasic                  ), pointer                 :: basic
    class           (nodeComponentDarkMatterProfile      ), pointer                 :: darkMatterProfile
    type            (enumerationWeightByType             ), intent(in   ), optional :: weightBy
    integer                                               , intent(in   ), optional :: weightIndex
    type            (enumerationWeightByType             )                          :: weightBy_
    double precision                                                                :: radiusCore              , radiusScale               , &
         &                                                                             radiusSoliton           , radiusVirial              , &
         &                                                                             densityScale            , densityCore               , &
         &                                                                             massCore
    type            (enumerationSolitonStatusType        )                          :: solitonStatus
    !![
    <optionalArgument name="weightBy" defaultsTo="weightByMass" />
    !!]

    ! Return a null distribution if weighting is not by mass.
    massDistribution_ => null()
    if (weightBy_ /= weightByMass) return
    ! Compute properties of the distribution.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    basic             => node%basic            ()
    darkMatterProfile => node%darkMatterProfile()
    solitonStatus     =  enumerationSolitonStatusType(darkMatterProfile%integerRank0MetaPropertyGet(self%solitonStatusID))
    ! Cache the initial halo structure and record the halo state. A halo initialized as soliton+NFW may evolve into either
    ! soliton-only or NFW. Once the halo is in the soliton-only or NFW-only state, the status remains fixed.
    if     (solitonStatus == solitonStatusSolitonOnly) then
        call solitonComputeProperties(self,node,radiusCore,densityCore)
        self%radiusCorePrevious   =radiusCore
        self%densityCorePrevious  =densityCore
    else if (                                            &
         &   solitonStatus == solitonStatusUninitialized &
         &  .or.                                         &
         &   solitonStatus == solitonStatusSolitonNFW    &
         & ) then
       if (self%radiusCorePrevious < 0.0d0) then
           call self%computeProperties(node,radiusVirial,radiusScale,radiusCore,radiusSoliton,densityCore,densityScale,massCore)
           self%radiusVirialPrevious =radiusVirial
           self%radiusScalePrevious  =radiusScale
           self%radiusCorePrevious   =radiusCore
           self%radiusSolitonPrevious=radiusSoliton
           self%densityCorePrevious  =densityCore
           self%densityScalePrevious =densityScale
           self%massCorePrevious     =massCore
       end if
    else
       self%radiusVirialPrevious=+self%darkMatterHaloScale_%radiusVirial        (node)
       self%radiusScalePrevious =+self                     %scaleRadiusValidated(node)
    end if
    radiusVirial =self             %radiusVirialPrevious
    radiusScale  =self             %radiusScalePrevious
    radiusCore   =self             %radiusCorePrevious
    radiusSoliton=self             %radiusSolitonPrevious
    densityCore  =self             %densityCorePrevious
    densityScale =self             %densityScalePrevious
    massCore     =self             %massCorePrevious
    ! Re-read the state: `computeProperties` above may have found that no soliton solution exists for this halo and so changed
    ! it since it was read on entry to this function.
    solitonStatus=enumerationSolitonStatusType(darkMatterProfile%integerRank0MetaPropertyGet(self%solitonStatusID))
    ! Construct the distribution.
    if (solitonStatus == solitonStatusSolitonOnly) then
       ! Build a soliton only mass distribution.
       allocate(massDistributionSoliton       :: massDistribution_      )
       allocate(kinematicsDistributionSoliton :: kinematicsDistribution_)
       select type(massDistribution_)
       type is (massDistributionSoliton)
          !![
          <referenceConstruct object="massDistribution_">
            <constructor>
              massDistributionSoliton(                                                  &amp;
               &amp;                  radiusCore             = radiusCore             , &amp;
               &amp;                  densitySolitonCentral  = densityCore            , &amp;
               &amp;                  componentType          = componentTypeDarkHalo  , &amp;
               &amp;                  massType               = massTypeDark             &amp;
               &amp;                  )
            </constructor>
          </referenceConstruct>
          !!]
       end select
       select type (kinematicsDistribution_)
       type is (kinematicsDistributionSoliton)
          !![
          <referenceConstruct object="kinematicsDistribution_">
            <constructor>
              kinematicsDistributionSoliton(                                                                                            &amp;
              &amp;                         toleranceRelativeVelocityDispersion       =self%toleranceRelativeVelocityDispersion       , &amp;
              &amp;                         toleranceRelativeVelocityDispersionMaximum=self%toleranceRelativeVelocityDispersionMaximum  &amp;
              &amp;                         )
            </constructor>
          </referenceConstruct>
          !!]
       end select
       call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
       !![
       <objectDestructor name="kinematicsDistribution_"/>
       !!]
    else if (solitonStatus == solitonStatusNfwOnly) then
       ! No soliton - build a simple NFW mass distribution.
       allocate(massDistributionNFW :: massDistributionNFW_)
       select type(massDistributionNFW_)
       type is (massDistributionNFW)
          basic => node%basic()
          !![
	  <referenceConstruct object="massDistributionNFW_">
	    <constructor>
              massDistributionNFW(                                             &amp;
               &amp;              mass         =basic%mass                 (), &amp;
               &amp;              radiusVirial =      radiusVirial           , &amp;
               &amp;              scaleLength  =      radiusScale            , &amp;
               &amp;              componentType=      componentTypeDarkHalo  , &amp;
               &amp;              massType     =      massTypeDark             &amp;
               &amp;             )
	    </constructor>
	  </referenceConstruct>
          !!]
       end select
       allocate(kinematicsDistributionNFW :: kinematicsDistributionNFW_)
       select type(kinematicsDistributionNFW_)
       type is (kinematicsDistributionNFW)
          !![
	  <referenceConstruct object="kinematicsDistributionNFW_">
	    <constructor>
              kinematicsDistributionNFW(                              &amp;
	          &amp;                     useSeriesApproximation=.true. &amp;
	          &amp;                    )
	    </constructor>
	  </referenceConstruct>
          !!]
       end select
       call massDistributionNFW_%setKinematicsDistribution(kinematicsDistributionNFW_)
       !![
       <objectDestructor name="kinematicsDistributionNFW_"/>
       !!]
       allocate(massDistributionSphericalHeated :: massDistribution_)
       allocate(kinematicsDistributionHeated :: kinematicsDistribution_)
       select type(massDistribution_)
       type is (massDistributionSphericalHeated)
          massDistributionHeating_  => self%darkMatterProfileHeating_%get(node)
          select type (massDistributionNFW_)
          class is (massDistributionSpherical)
             !![
             <referenceConstruct object="massDistribution_">
                <constructor>
                 massDistributionSphericalHeated(                                                                                    &amp;
                 &amp;                           nonAnalyticSolver                     =self%nonAnalyticSolver                     , &amp;
                 &amp;                           tolerateVelocityMaximumFailure        =self%tolerateVelocityMaximumFailure        , &amp;
                 &amp;                           tolerateEnclosedMassIntegrationFailure=self%tolerateEnclosedMassIntegrationFailure, &amp;
                 &amp;                           toleratePotentialIntegrationFailure   =self%toleratePotentialIntegrationFailure   , &amp;
                 &amp;                           fractionRadiusFinalSmall              =self%fractionRadiusFinalSmall              , &amp;
                 &amp;                           toleranceRelativePotential            =self%toleranceRelativePotential            , &amp;
                 &amp;                           massDistribution_                     =     massDistributionNFW_                  , &amp;
                 &amp;                           massDistributionHeating_              =     massDistributionHeating_                &amp;
                 &amp;                          )
                </constructor>
             </referenceConstruct>
             !!]
          class default
             call Error_Report('expected a spherical mass distribution'//{introspection:location})
          end select
       end select
       !![
       <objectDestructor name="massDistributionNFW_"    />
       <objectDestructor name="massDistributionHeating_"/>
       !!]
       select type (kinematicsDistribution_)
       type is (kinematicsDistributionHeated)
          !![
          <referenceConstruct object="kinematicsDistribution_">
            <constructor>
               kinematicsDistributionHeated(                                                                                            &amp;
               &amp;                        nonAnalyticSolver                         =self%nonAnalyticSolver                         , &amp;
               &amp;                        velocityDispersionApproximate             =self%velocityDispersionApproximate             , &amp;
               &amp;                        toleranceRelativeVelocityDispersion       =self%toleranceRelativeVelocityDispersion       , &amp;
               &amp;                        toleranceRelativeVelocityDispersionMaximum=self%toleranceRelativeVelocityDispersionMaximum  &amp;
	       &amp;                       )
            </constructor>
          </referenceConstruct>
          !!]
       end select
       call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
       !![
       <objectDestructor name="kinematicsDistribution_"/>
       !!]
    else
       ! Build a soliton-NFW Heated mass distribution.
       allocate(massDistributionSolitonNFWHeated       :: massDistribution_      )
       allocate(kinematicsDistributionSolitonNFWHeated :: kinematicsDistribution_)
       select type(massDistribution_)
       type is (massDistributionSolitonNFWHeated)
          !![
          <referenceConstruct object="massDistribution_">
            <constructor>
              massDistributionSolitonNFWHeated(                                                      &amp;
               &amp;                           radiusCore             =     radiusCore             , &amp;
               &amp;                           radiusSoliton          =     radiusSoliton          , &amp;
               &amp;                           densitySolitonCentral  =     densityCore            , &amp;
               &amp;                           massDistributionHeated_=self%massDistributionHeated_, &amp;
               &amp;                           componentType          =     componentTypeDarkHalo  , &amp;
               &amp;                           massType               =     massTypeDark             &amp;
               &amp;                          )
            </constructor>
          </referenceConstruct>
          !!]
       end select
       select type (kinematicsDistribution_)
       type is (kinematicsDistributionSolitonNFWHeated)
          !![
          <referenceConstruct object="kinematicsDistribution_">
            <constructor>
              kinematicsDistributionSolitonNFWHeated(                                                                                            &amp;
              &amp;                                  toleranceRelativeVelocityDispersion       =self%toleranceRelativeVelocityDispersion       , &amp;
              &amp;                                  toleranceRelativeVelocityDispersionMaximum=self%toleranceRelativeVelocityDispersionMaximum  &amp;
              &amp;                                 )
            </constructor>
          </referenceConstruct>
          !!]
       end select
       call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
       !![
       <objectDestructor name="kinematicsDistribution_"/>
       !!]
    end if
    return
  end function solitonNFWHeatedGet

  subroutine solitonNFWHeatedComputeProperties(self,node,radiusVirial,radiusScale,radiusCore,radiusSoliton,densityCore,densityScale,massCore,weightBy,weightIndex)
    use, intrinsic :: ISO_C_Binding                       , only : c_int64_t
    use            :: Numerical_Random_Numbers            , only : randomNumberGeneratorClass     , randomNumberGeneratorPhilox
    use            :: Galacticus_Nodes                    , only : treeNode                       , nodeComponentBasic          , nodeComponentDarkMatterProfile
    use            :: Galactic_Structure_Options          , only : componentTypeDarkHalo          , massTypeDark                , weightByMass
    use            :: Mass_Distribution_Soliton_Schive2014, only : coefficientMassCore            , massTotalPerMassCore
    use            :: Numerical_Constants_Math            , only : Pi
    use            :: Root_Finder                         , only : rootFinder                     , rangeExpandMultiplicative   , rangeExpandSignExpectPositive , rangeExpandSignExpectNegative
    use            :: Mass_Distributions                  , only : massDistributionSphericalHeated, kinematicsDistributionHeated, massDistributionSpherical     , massDistributionHeatingClass
    implicit none
    class           (darkMatterProfileDMOSolitonNFWHeated), intent(inout), target   :: self
    type            (treeNode                            ), intent(inout)           :: node
    type            (enumerationWeightByType             ), intent(in   ), optional :: weightBy
    integer                                               , intent(in   ), optional :: weightIndex
    type            (enumerationWeightByType             )                          :: weightBy_
    double precision                                      , intent(  out)           :: radiusVirial                     , radiusScale               , &
         &                                                                             radiusCore                       , radiusSoliton             , &
         &                                                                             densityCore                      , densityScale              , &
         &                                                                             massCore
    class           (nodeComponentBasic                  ), pointer                 :: basic
    class           (nodeComponentDarkMatterProfile      ), pointer                 :: darkMatterProfile
    class           (massDistributionClass               ), pointer                 :: massDistributionDecorated
    class           (massDistributionHeatingClass        ), pointer                 :: massDistributionHeating_
    type            (rootFinder                          ), save                    :: finder
    logical                                               , save                    :: finderInitialized        =.false.
    !$omp threadprivate(finder, finderInitialized)
    double precision                                      , parameter               :: toleranceAbsolute        =0.0d0  , toleranceRelative = 1.0d-3
    double precision                                                                :: massHalo                         , expansionFactor           , &
         &                                                                             concentration                    , randomOffset              , &
         &                                                                             massCoreNormal                   , zeta_0                    , &
         &                                                                             zeta_z
    integer                                                                         :: sampleCountMaximum       =50
    integer                                                                         :: status                           , sampleCount
    ! Give each tree node a reproducible core-scatter candidate stream.
    type            (randomNumberGeneratorPhilox         )               , target   :: coreScatterGenerator
    class           (randomNumberGeneratorClass          ), pointer                 :: coreScatterRandom_

    !![
    <optionalArgument name="weightBy" defaultsTo="weightByMass" />
    !!]

    ! Get required components.
    basic             => node%basic            ()
    darkMatterProfile => node%darkMatterProfile()
    call darkMatterProfile%floatRank0MetaPropertySet(self%radiusSolitonID,-1.0d0)
    call darkMatterProfile%floatRank0MetaPropertySet(self%massCoreID     ,-1.0d0)
    ! The state of the halo is recorded below, once it is known: as soliton+NFW if a solution for the soliton transition radius
    ! is found, and as NFW-only otherwise. The NFW-only state is permanent: a halo which has once failed to admit a soliton is
    ! never reconsidered. This is deliberate. Allowing the state to be re-determined lets a halo move back and forth between the
    ! soliton+NFW and NFW-only descriptions as its properties evolve, which is unphysical, and the resulting discontinuous
    ! changes in its density profile cause numerical difficulties for the ODE solver.
    ! Extract basic properties of the node.
    ! Use the expansion factor at the time when the halo was last isolated, so that the soliton core structure does not
    ! evolve solely because cosmic time advances after infall.
    expansionFactor=+self %cosmologyFunctions_   %expansionFactor     (basic%timeLastIsolated()                )
    massHalo       =+basic                       %mass                (                                        )
    zeta_0         =+self %virialDensityContrast_%densityContrast     (massHalo,expansionFactor=1.0d0          )
    zeta_z         =+self %virialDensityContrast_%densityContrast     (massHalo,expansionFactor=expansionFactor)
    radiusScale    =+self                        %scaleRadiusValidated(node                                    )
    radiusVirial   =+self %darkMatterHaloScale_  %radiusVirial        (node                                    )
    concentration  =+radiusVirial &
         &          /radiusScale
    densityScale   =+1.0d0                                    &
         &          /4.0d0                                    &
         &          /Pi                                       &
         &          *massHalo                                 &
         &          /radiusScale**3                           &
         &          /(                                        &
         &            +              log(1.0d0+concentration) &
         &            -concentration/   (1.0d0+concentration) &
         &          )
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Create the mass distribution. Any previously-built distribution is destroyed first to avoid leaking it: this profile
    ! object is reused across nodes (and across calculation resets), and `computeProperties` is re-entered each time the
    ! memoized properties are invalidated, so without this the prior `massDistributionHeated_` (and the NFW and heating
    ! distributions it owns) would be orphaned with a non-zero reference count.
    !![
    <objectDestructor name="self%massDistributionHeated_"/>
    !!]
    allocate(self%massDistributionHeated_)
    massDistributionDecorated => self%darkMatterProfileDMO_    %get(node,weightBy,weightIndex)
    massDistributionHeating_  => self%darkMatterProfileHeating_%get(node                     )
    select type (massDistributionDecorated)
    class is (massDistributionSpherical)
       !![
       <referenceConstruct isResult="yes" owner="self" object="massDistributionHeated_">
	 <constructor>
           massDistributionSphericalHeated(                                                                                    &amp;
            &amp;                          nonAnalyticSolver                     =self%nonAnalyticSolver                     , &amp;
	    &amp;                          tolerateVelocityMaximumFailure        =self%tolerateVelocityMaximumFailure        , &amp;
	    &amp;                          tolerateEnclosedMassIntegrationFailure=self%tolerateEnclosedMassIntegrationFailure, &amp;
	    &amp;                          toleratePotentialIntegrationFailure   =self%toleratePotentialIntegrationFailure   , &amp;
	    &amp;                          fractionRadiusFinalSmall              =self%fractionRadiusFinalSmall              , &amp;
	    &amp;                          toleranceRelativePotential            =self%toleranceRelativePotential            , &amp;
            &amp;                          massDistribution_                     =     massDistributionDecorated             , &amp;
            &amp;                          massDistributionHeating_              =     massDistributionHeating_                &amp;
            &amp;                         )
	 </constructor>
       </referenceConstruct>
       <objectDestructor name="massDistributionDecorated"/>
       <objectDestructor name="massDistributionHeating_" />
       !!]
    class default
       call Error_Report('expected a spherical mass distribution'//{introspection:location})
    end select
    ! Compute the core mass.
    massCoreNormal=+darkMatterProfile%floatRank0MetaPropertyGet(self%massCoreNormalID)
    ! Solve for the soliton radius.
    self_ => self
    if (.not.finderInitialized) then
       finder=rootFinder(                                        &
            &            rootFunction     =radiusTransitionRoot, &
            &            toleranceAbsolute=toleranceAbsolute   , &
            &            toleranceRelative=toleranceRelative     &
            &           )
       finderInitialized=.true.
    end if
    ! Restart the node-specific candidate stream using the tree seed without advancing its RNG.
    ! Repeated evaluations reuse the candidates; an existing offset is tried first.
    ! Counter label 17 separates core scatter from granule seed and mode streams.
    coreScatterGenerator=randomNumberGeneratorPhilox(node%hostTree%randomNumberGenerator_%seed())
    call coreScatterGenerator%counterSet([                                           &
         &                                int(node%hostTree%index  ,kind=c_int64_t), &
         &                                int(node         %index(),kind=c_int64_t), &
         &                                17_c_int64_t                               &
         &                               ])
    coreScatterRandom_ => coreScatterGenerator

    do sampleCount=1,sampleCountMaximum
       ! Find the random offset in the core mass.
       if (sampleCount == 1) then
          randomOffset       =darkMatterProfile%floatRank0MetaPropertyGet(self%randomOffsetID)
          if (randomOffset == 0.0d0) &
               & randomOffset=self%massCoreScatter%sample(randomNumberGenerator_=coreScatterRandom_)
       else
          randomOffset       =self%massCoreScatter%sample(randomNumberGenerator_=coreScatterRandom_)
          ! The stored offset has already failed under the current conditions.
          if (randomOffset == darkMatterProfile%floatRank0MetaPropertyGet(self%randomOffsetID)) cycle
       end if
       ! Find the core mass, including the random offset.
       massCore           =+massCoreNormal       &
            &              *10.0d0**randomOffset
       ! Reject core masses exceeding the halo mass budget.
       if (massTotalPerMassCore*massCore > massHalo) cycle
       ! Compute the physical core radius. Chan et al. (2022), equation (14), follows the comoving convention of Schive et al.
       ! (2014; PRL; 113; 261302; https://arxiv.org/abs/1407.7762), stated explicitly after equation (3).
       ! Converting r_physical=a*r_comoving cancels the factor 1/a in the mass-radius relation.
       radiusCore         =+5.5d6                           & ! Equation (14) of Chan et al. (2022; MNRAS; 511; 943; https://ui.adsabs.harvard.edu/abs/2022MNRAS.511..943C).
            &              /(self%massParticle/1.0d-23)**2  &
            &              /massCore
       ! Compute the core density normalization such that the mass enclosed within the core radius equals the core mass, for the
       ! soliton density profile of Schive et al. (2014; PRL; 113; 261302; equation 3;
       ! https://ui.adsabs.harvard.edu/abs/2014PhRvL.113z1302S).
       densityCore       =+massCore                         &
            &             /coefficientMassCore              &
            &             /radiusCore                  **3  &
            &             /Pi
       radiusCore_        =radiusCore
       densityCore_       =densityCore
       call finder%rangeExpand(                                                             &
            &                  rangeExpandUpward            =2.0d0                        , &
            &                  rangeExpandDownward          =0.5d0                        , &
            &                  rangeDownwardLimit           =1.0d0*radiusCore             , &
            &                  rangeUpwardLimit             =1.0d1*radiusCore             , &
            &                  rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive, &
            &                  rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative, &
            &                  rangeExpandType              =rangeExpandMultiplicative      &
            &                 )
       radiusSoliton=finder%find(rootGuess=3.0d0*radiusCore,status=status)
       if (status == errorStatusSuccess) then
           call darkMatterProfile%floatRank0MetaPropertySet  (self%randomOffsetID ,randomOffset              )
           call darkMatterProfile%integerRank0MetaPropertySet(self%solitonStatusID,solitonStatusSolitonNFW%ID)
           call darkMatterProfile%floatRank0MetaPropertySet  (self%radiusSolitonID,radiusSoliton             )
           call darkMatterProfile%floatRank0MetaPropertySet  (self%massCoreID     ,massCore                  )
           call darkMatterProfile%floatRank0MetaPropertySet  (self%densityCoreID  ,densityCore               )
           call darkMatterProfile%floatRank0MetaPropertySet  (self%radiusCoreID   ,radiusCore                )
           exit
       end if
    end do
    call darkMatterProfile%floatRank0MetaPropertySet(self%zetaID,zeta_z/zeta_0)
    ! If no valid solitonic solution was found, treat the halo as an NFW halo.
    if (sampleCount > sampleCountMaximum) then
       radiusCore   =-1.0d0
       radiusSoliton=-1.0d0
       densityCore  =-1.0d0
       massCore     =-1.0d0
       call darkMatterProfile%integerRank0MetaPropertySet(self%solitonStatusID,solitonStatusNfwOnly%ID)
    end if
    return
  end subroutine solitonNFWHeatedComputeProperties

  subroutine solitonComputeProperties(self,node,radiusCore,densityCore)
    !!{RST
    Compute the properties of a halo which has been stripped down to its solitonic core, for which only the core radius and
    central density are required. This is the counterpart of ``computeProperties`` for the soliton-only state: no NFW envelope
    remains, so no transition radius is sought, and the core properties follow directly from the core mass.
    !!}
    use :: Galacticus_Nodes                    , only : treeNode           , nodeComponentDarkMatterProfile
    use :: Mass_Distribution_Soliton_Schive2014, only : coefficientMassCore
    use :: Numerical_Constants_Math            , only : Pi
    implicit none
    class           (darkMatterProfileDMOSolitonNFWHeated), intent(inout), target   :: self
    type            (treeNode                            ), intent(inout)           :: node
    double precision                                      , intent(  out)           :: radiusCore       , densityCore
    class           (nodeComponentDarkMatterProfile      ), pointer                 :: darkMatterProfile
    double precision                                                                :: massCoreNormal   , massCore   , &
            &                                                                          randomOffset

    ! Get required components.
    darkMatterProfile => node%darkMatterProfile()
    massCoreNormal    =+ darkMatterProfile%floatRank0MetaPropertyGet(self%massCoreNormalID)
    randomOffset      =+ darkMatterProfile%floatRank0MetaPropertyGet(self%randomOffsetID  )
    massCore          =+massCoreNormal       &
            &          *10.0d0**randomOffset
    ! Compute the physical core radius. Chan et al. (2022), equation (14), follows the comoving convention of Schive et al.
    ! (2014; PRL; 113; 261302; https://arxiv.org/abs/1407.7762), stated explicitly after equation (3).
    ! Converting r_physical=a*r_comoving cancels the factor 1/a in the mass-radius relation.
    radiusCore        =+5.5d6                           & ! Equation (14) of Chan et al. (2022; MNRAS; 511; 943; https://ui.adsabs.harvard.edu/abs/2022MNRAS.511..943C).
            &          /(self%massParticle/1.0d-23)**2  &
            &          /massCore
    ! Compute the core density normalization such that the mass enclosed within the core radius equals the core mass, for the
    ! soliton density profile of Schive et al. (2014; PRL; 113; 261302; equation 3;
    ! https://ui.adsabs.harvard.edu/abs/2014PhRvL.113z1302S).
    densityCore       =+massCore                         &
            &          /coefficientMassCore              &
            &          /radiusCore                  **3  &
            &          /Pi
    call darkMatterProfile%floatRank0MetaPropertySet(self%densityCoreID  ,densityCore)
    call darkMatterProfile%floatRank0MetaPropertySet(self%radiusCoreID   ,radiusCore )
    call darkMatterProfile%floatRank0MetaPropertySet(self%massCoreID     ,massCore   )
    call darkMatterProfile%floatRank0MetaPropertySet(self%radiusSolitonID,-1.0d0     )
    return
  end subroutine solitonComputeProperties

  double precision function radiusTransitionRoot(radius) result(f)
    !!{RST
    Root function used in seeking the transition radius in fuzzy dark matter profiles.
    !!}
    use :: Coordinates, only : coordinateCartesian, assignment(=)
    implicit none
    double precision                     , intent(in) :: radius
    type            (coordinateCartesian)             :: coordinates

    coordinates=[radius,0.0d0,0.0d0]
    f          =+                densityCore_                       &
         &      /(1.0d0+0.091d0*(radius/radiusCore_ )**2)**8        &
         &      -self_%massDistributionHeated_%density(coordinates)
    return
  end function radiusTransitionRoot
