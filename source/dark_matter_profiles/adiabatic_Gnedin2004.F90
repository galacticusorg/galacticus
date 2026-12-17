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
  An implementation of :cite:t:`gnedin_response_2004` non-dark-matter-only dark matter halo profiles.
  !!}

  use :: Cosmology_Parameters    , only : cosmologyParameters              , cosmologyParametersClass
  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScale              , darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMO             , darkMatterProfileDMOClass
  use :: Mass_Distributions      , only : enumerationNonAnalyticSolversType

  !![
  <darkMatterProfile name="darkMatterProfileAdiabaticGnedin2004" docformat="rst">
   <description>
   A non-dark-matter-only dark matter profile class which applies adiabatic contraction to dark matter profiles using the model of :cite:t:`gnedin_response_2004`, building :galacticus-class:`massDistributionSphericalAdiabaticGnedin2004` objects. The shape of the contraction is governed by parameters ``[A]``, ``[omega]``, and the pivot radius ``[radiusFractionalPivot]``, with numerical accuracy controlled by ``[toleranceRelative]``.
   </description>
  </darkMatterProfile>
  !!]
  type, extends(darkMatterProfileClass) :: darkMatterProfileAdiabaticGnedin2004
     !!{RST
     A dark matter halo profile class implementing adiabaticGnedin2004 dark matter halos.
     !!}
     private
     class           (cosmologyParametersClass         ), pointer  :: cosmologyParameters_                      => null()
     class           (darkMatterProfileDMOClass        ), pointer  :: darkMatterProfileDMO_                     => null()
     class           (darkMatterHaloScaleClass         ), pointer  :: darkMatterHaloScale_                      => null()
     type            (enumerationNonAnalyticSolversType)           :: nonAnalyticSolver
     double precision                                              :: A                                                  , omega            , &
          &                                                           radiusFractionalPivot                              , toleranceRelative, &
          &                                                           darkMatterFraction
     logical                                                       :: chandrasekharIntegralSuppressExtendedMass =  .true.
   contains
     final     ::        adiabaticGnedin2004Destructor
     procedure :: get => adiabaticGnedin2004Get
  end type darkMatterProfileAdiabaticGnedin2004

  interface darkMatterProfileAdiabaticGnedin2004
     !!{RST
     Constructors for the :galacticus-class:`darkMatterProfileAdiabaticGnedin2004` dark matter halo profile class.
     !!}
     module procedure adiabaticGnedin2004ConstructorParameters
     module procedure adiabaticGnedin2004ConstructorInternal
  end interface darkMatterProfileAdiabaticGnedin2004

contains

  function adiabaticGnedin2004ConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``adiabaticGnedin2004`` dark matter halo profile class.
    !!}
    use :: Mass_Distributions, only : enumerationNonAnalyticSolversEncode
    use :: Input_Parameters  , only : inputParameters
    implicit none
    type            (darkMatterProfileAdiabaticGnedin2004)                :: self
    type            (inputParameters                     ), intent(inout) :: parameters
    class           (cosmologyParametersClass            ), pointer       :: cosmologyParameters_
    class           (darkMatterHaloScaleClass            ), pointer       :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass           ), pointer       :: darkMatterProfileDMO_
    type            (varying_string                      )                :: nonAnalyticSolver
    double precision                                                      :: A                                        , omega            , &
          &                                                                  radiusFractionalPivot                    , toleranceRelative
    logical                                                               :: chandrasekharIntegralSuppressExtendedMass

    !![
    <inputParameter docformat="rst">
      <name>A</name>
      <defaultSource>
      (:cite:author:`gustafsson_baryonic_2006` :cite:year:`gustafsson_baryonic_2006`; from their Fig. 9, strong feedback case)
      </defaultSource>
      <defaultValue>0.80d0</defaultValue>
      <description>
      The parameter :math:`A` appearing in the :cite:t:`gnedin_response_2004` adiabatic contraction algorithm.
      </description>
      <source>parameters</source>
      <minimum inclusive="false">0.0</minimum>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>omega</name>
      <defaultSource>
      (:cite:author:`gustafsson_baryonic_2006` :cite:year:`gustafsson_baryonic_2006`; from their Fig. 9, strong feedback case)
      </defaultSource>
      <defaultValue>0.77d0</defaultValue>
      <description>
      The parameter :math:`\omega` appearing in the :cite:t:`gnedin_response_2004` adiabatic contraction algorithm.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>radiusFractionalPivot</name>
      <defaultSource>
      :cite:p:`gnedin_response_2004`
      </defaultSource>
      <defaultValue>1.0d0</defaultValue>
      <description>
      The pivot radius (in units of the virial radius), :math:`r_0`, appearing in equation (:eq:`eq-adiabaticContractionGnedinPowerLaw`).
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toleranceRelative</name>
      <defaultValue>1.0d-2</defaultValue>
      <source>parameters</source>
      <description>
      The relative tolerance to use in solving for the initial radius in the adiabatically-contracted dark matter profile.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>nonAnalyticSolver</name>
      <defaultValue>var_str('fallThrough')</defaultValue>
      <source>parameters</source>
      <description>
      Selects how solutions are computed when no analytic solution is available. If set to "``fallThrough``" then the solution
      ignoring adiabatic contraction by baryons (i.e. that of the dark matter-only profile scaled by the dark matter fraction,
      :math:`1-\Omega_\mathrm{b}/\Omega_\mathrm{M}`) is used, while if set to "``numerical``" then numerical solvers are used to
      find solutions.
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>chandrasekharIntegralSuppressExtendedMass</name>
      <defaultValue>.true.</defaultValue>
      <source>parameters</source>
      <description>
      If true, the Chandrasekhar integral (used to compute dynamical friction) is suppressed by a factor
      :math:`\min(1,M_\mathrm{sat}(&lt;r)/M_\mathrm{sat})`, where :math:`M_\mathrm{sat}(&lt;r)` is the mass of the perturbing
      subhalo within a distance :math:`r` (its distance from the center of the host) of its own center, to account for the finite
      extent of the subhalo. If false, no such suppression is applied (restoring the behavior prior to the introduction of this
      factor).
      </description>
    </inputParameter>
    <objectBuilder class="cosmologyParameters"  name="cosmologyParameters_"  source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=darkMatterProfileAdiabaticGnedin2004(A,omega,radiusFractionalPivot,toleranceRelative,enumerationNonAnalyticSolversEncode(char(nonAnalyticSolver),includesPrefix=.false.),cosmologyParameters_,darkMatterHaloScale_,darkMatterProfileDMO_,chandrasekharIntegralSuppressExtendedMass)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_" />
    <objectDestructor name="darkMatterHaloScale_" />
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function adiabaticGnedin2004ConstructorParameters

  function adiabaticGnedin2004ConstructorInternal(A,omega,radiusFractionalPivot,toleranceRelative,nonAnalyticSolver,cosmologyParameters_,darkMatterHaloScale_,darkMatterProfileDMO_,chandrasekharIntegralSuppressExtendedMass) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`darkMatterProfileAdiabaticGnedin2004` non-dark-matter-only dark matter halo profile class.
    !!}
    use :: Mass_Distributions, only : enumerationNonAnalyticSolversIsValid
    use :: Error             , only : Error_Report
    implicit none
    type            (darkMatterProfileAdiabaticGnedin2004)                          :: self
    double precision                                      , intent(in   )           :: A                                        , omega            , &
         &                                                                             radiusFractionalPivot                    , toleranceRelative
    class           (cosmologyParametersClass            ), intent(in   ), target   :: cosmologyParameters_
    class           (darkMatterProfileDMOClass           ), intent(in   ), target   :: darkMatterProfileDMO_
    class           (darkMatterHaloScaleClass            ), intent(in   ), target   :: darkMatterHaloScale_
    type            (enumerationNonAnalyticSolversType   ), intent(in   )           :: nonAnalyticSolver
    logical                                               , intent(in   ), optional :: chandrasekharIntegralSuppressExtendedMass
    !![
    <constructorAssign variables="A, omega, radiusFractionalPivot, toleranceRelative, nonAnalyticSolver, chandrasekharIntegralSuppressExtendedMass, *cosmologyParameters_, *darkMatterHaloScale_, *darkMatterProfileDMO_"/>
    !!]
    
    ! Validate.
    if (.not.enumerationNonAnalyticSolversIsValid(nonAnalyticSolver)) call Error_Report('invalid non-analytic solver type'//{introspection:location})
    ! Evaluate the dark matter fraction.
    self%darkMatterFraction=+1.0d0                                   &
         &                  -self%cosmologyParameters_%OmegaBaryon() &
         &                  /self%cosmologyParameters_%OmegaMatter()
    return
  end function adiabaticGnedin2004ConstructorInternal

  subroutine adiabaticGnedin2004Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`darkMatterProfileAdiabaticGnedin2004` non-dark-matter-only dark matter halo profile class.
    !!}
    implicit none
    type(darkMatterProfileAdiabaticGnedin2004), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_" />
    <objectDestructor name="self%darkMatterHaloScale_" />
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine adiabaticGnedin2004Destructor

  function adiabaticGnedin2004Get(self,node,weightBy,weightIndex) result(massDistribution_)
    !!{RST
    Return the dark matter mass distribution for the given ``node``.
    !!}
    use :: Galactic_Structure_Options, only : componentTypeDarkHalo                       , massTypeDark                       , massTypeBaryonic             , weightByMass
    use :: Mass_Distributions        , only : massDistributionSphericalAdiabaticGnedin2004, kinematicsDistributionCollisionless, massDistributionSpherical    , kinematicsDistributionClass          , &
         &                                    sphericalAdiabaticGnedin2004Initializor     , kinematicsDistributionUndecorator  , nonAnalyticSolversFallThrough, kinematicsDistributionSphericalScaler
    implicit none
    class           (massDistributionClass                  ), pointer                 :: massDistribution_
    class           (kinematicsDistributionClass            ), pointer                 :: kinematicsDistribution_          , kinematicsDistribution__ , &
         &                                                                                kinematicsDistributionDarkMatter_
    class           (darkMatterProfileAdiabaticGnedin2004   ), intent(inout), target   :: self
    type            (treeNode                               ), intent(inout), target   :: node
    type            (enumerationWeightByType                ), intent(in   ), optional :: weightBy
    integer                                                  , intent(in   ), optional :: weightIndex
    class           (massDistributionClass                  ), pointer                 :: massDistributionDecorated        , massDistributionBaryonic
    double precision                                                                   :: massBaryonicSelfTotal            , massBaryonicTotal        , &
         &                                                                                darkMatterDistributedFraction    , initialMassFraction
    procedure       (sphericalAdiabaticGnedin2004Initializor), pointer                 :: initializationFunction
    class           (*                                      ), pointer                 :: initializationSelf               , initializationArgument
    !![
    <optionalArgument name="weightBy" defaultsTo="weightByMass" />
    !!]
    ! Assume a null distribution by default.
    massDistribution_ => null()
    ! If weighting is not by mass, return a null profile.
    if (weightBy_ /= weightByMass) return
    ! Set the baryonic component to zero - we will compute this later during initialization.
    massDistributionBaryonic      => null()
    massBaryonicTotal             =  0.0d0
    massBaryonicSelfTotal         =  0.0d0
    darkMatterDistributedFraction =  0.0d0
    initialMassFraction           =  0.0d0
    ! Create the mass distribution.
    allocate(massDistributionSphericalAdiabaticGnedin2004 :: massDistribution_)
    select type(massDistribution_)
    type is (massDistributionSphericalAdiabaticGnedin2004)
       massDistributionDecorated => self%darkMatterProfileDMO_%get(node,weightBy,weightIndex)
       select type (massDistributionDecorated)
       class is (massDistributionSpherical)
          initializationFunction => adiabaticGnedin2004Initialize
          initializationSelf     => self
          initializationArgument => node
          !![
	  <referenceConstruct object="massDistribution_">
	    <constructor>
              massDistributionSphericalAdiabaticGnedin2004(                                                                                                                     &amp;
	      &amp;                                        A                                        =self                     %A                                              , &amp;
	      &amp;                                        omega                                    =self                     %omega                                          , &amp;
	      &amp;                                        radiusVirial                             =self%darkMatterHaloScale_%radiusVirial                             (node), &amp;
	      &amp;                                        radiusFractionalPivot                    =self                     %radiusFractionalPivot                          , &amp;
	      &amp;                                        darkMatterFraction                       =self                     %darkMatterFraction                             , &amp;
	      &amp;                                        darkMatterDistributedFraction            =                          darkMatterDistributedFraction                  , &amp;
	      &amp;                                        massFractionInitial                      =                          initialMassFraction                            , &amp;
	      &amp;                                        nonAnalyticSolver                        =self                     %nonAnalyticSolver                              , &amp;
	      &amp;                                        toleranceRelative                        =self                     %toleranceRelative                              , &amp;
	      &amp;                                        massDistribution_                        =                          massDistributionDecorated                      , &amp;
	      &amp;                                        massDistributionBaryonic                 =                          massDistributionBaryonic                       , &amp;
	      &amp;                                        initializationFunction                   =                          initializationFunction                         , &amp;
	      &amp;                                        initializationSelf                       =                          initializationSelf                             , &amp;
	      &amp;                                        initializationArgument                   =                          initializationArgument                         , &amp;
              &amp;                                        componentType                            =                          componentTypeDarkHalo                          , &amp;
              &amp;                                        massType                                 =                          massTypeDark                                   , &amp;
              &amp;                                        chandrasekharIntegralSuppressExtendedMass=self                     %chandrasekharIntegralSuppressExtendedMass        &amp;
              &amp;                                       )
	    </constructor>
          </referenceConstruct>
          !!]
          kinematicsDistribution__ => massDistributionDecorated%kinematicsDistribution()
          if (self%nonAnalyticSolver == nonAnalyticSolversFallThrough) then
             ! The undecorated solution is that of the initial, uncontracted dark matter profile - the dark matter-only profile
             ! scaled by the dark matter fraction - so scale the kinematics distribution to match.
             allocate(kinematicsDistributionSphericalScaler :: kinematicsDistributionDarkMatter_)
             select type (kinematicsDistributionDarkMatter_)
             type is (kinematicsDistributionSphericalScaler)
                !![
		<referenceConstruct object="kinematicsDistributionDarkMatter_">
		  <constructor>
		    kinematicsDistributionSphericalScaler(                                                      &amp;
		     &amp;                               factorScalingLength    =     1.0d0                   , &amp;
		     &amp;                               factorScalingMass      =self%darkMatterFraction      , &amp;
		     &amp;                               kinematicsDistribution_=     kinematicsDistribution__  &amp;
		     &amp;                              )
		  </constructor>
		</referenceConstruct>
                !!]
             end select
             allocate(kinematicsDistributionUndecorator :: kinematicsDistribution_)
             select type (kinematicsDistribution_)
             type is (kinematicsDistributionUndecorator  )
                !![
		<referenceConstruct object="kinematicsDistribution_">
		  <constructor>
		    kinematicsDistributionUndecorator(kinematicsDistributionDarkMatter_)
		  </constructor>
		</referenceConstruct>
             !!]
             end select
             !![
	     <objectDestructor name="kinematicsDistributionDarkMatter_"/>
             !!]
          else
             allocate(kinematicsDistributionCollisionless :: kinematicsDistribution_)
             select type (kinematicsDistribution_)
             type is (kinematicsDistributionCollisionless)
                !![
		<referenceConstruct object="kinematicsDistribution_">
		  <constructor>
		    kinematicsDistributionCollisionless(kinematicsDistribution__)
		  </constructor>
		</referenceConstruct>
                !!]
             end select
          end if
          call massDistribution_%setKinematicsDistribution(kinematicsDistribution_)
          !![
	  <objectDestructor name="kinematicsDistribution_"  />
	  <objectDestructor name="kinematicsDistribution__" />
          <objectDestructor name="massDistributionDecorated"/>
          !!]
       class default
          call Error_Report('expected a spherical mass distribution'//{introspection:location})
       end select
    end select
    return
  end function adiabaticGnedin2004Get

  subroutine adiabaticGnedin2004Initialize(self,node,massDistributionBaryonic,darkMatterDistributedFraction,massFractionInitial)
    !!{RST
    Initialize the dark matter mass distribution for the given ``node``.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentBasic
    use :: Galactic_Structure_Options      , only : massTypeBaryonic
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Mass_Distributions              , only : massDistributionSphericalAdiabaticGnedin2004
    use :: Error                           , only : Error_Report
    implicit none
    class           (*                    ), intent(inout), target  :: self                         , node
    class           (massDistributionClass), intent(  out), pointer :: massDistributionBaryonic
    double precision                       , intent(  out)          :: darkMatterDistributedFraction, massFractionInitial
    type            (treeNode             )               , pointer :: nodeCurrent
    class           (nodeComponentBasic   )               , pointer :: basic
    double precision                                                :: massBaryonicSelf             , massBaryonicSubhalos, &
         &                                                             radiusVirial
    
    select type (self)
    type is (darkMatterProfileAdiabaticGnedin2004)
       select type (node)
       type is (treeNode)
          ! Compute the initial baryonic contribution from this halo, and any satellites. The baryonic mass of this halo is taken to
          ! be the effective mass, V²ᵦ(rᵥ) rᵥ / G, implied by the baryonic rotation curve at the virial radius (rather than, for
          ! example, the total baryonic mass of the node). This is precisely the baryonic term that enters the solution for the
          ! initial radius at the matching radius (at which the orbit-averaged radius equals the virial radius), and so ensures that
          ! the adiabatic solution joins continuously onto the unperturbed profile there. For spherical components this effective
          ! mass equals the mass enclosed within the virial radius - for non-spherical components (e.g. disks) it differs. Notably,
          ! it excludes any baryons that are not part of the mass distribution (e.g. gas ejected from the halo into an outflowed
          ! reservoir).
          massDistributionBaryonic => node%massDistribution(massType=massTypeBaryonic)
          radiusVirial             =  self%darkMatterHaloScale_%radiusVirial (node        )
          massBaryonicSelf         =  +massDistributionBaryonic%rotationCurve(radiusVirial)**2 &
               &                      *                                       radiusVirial     &
               &                      /gravitationalConstant_internal
          ! Compute baryonic mass in subhalos.
          massBaryonicSubhalos     =  0.0d0
          nodeCurrent              => node
          do while (associated(nodeCurrent%firstSatellite))
             nodeCurrent => nodeCurrent%firstSatellite
          end do
          if (associated(nodeCurrent,node)) nodeCurrent => null()
          do while (associated(nodeCurrent))
             ! Limit the baryonic mass of each subhalo to physical values before summing.
             massBaryonicSubhalos=+                massBaryonicSubhalos          &
                  &               +max(nodeCurrent%massBaryonic        (),0.0d0)
             if (associated(nodeCurrent%sibling)) then
                nodeCurrent => nodeCurrent%sibling
                do while (associated(nodeCurrent%firstSatellite))
                   nodeCurrent => nodeCurrent%firstSatellite
                end do
             else
                nodeCurrent => nodeCurrent%parent
                if (associated(nodeCurrent,node)) nodeCurrent => null()
             end if
          end do
          ! Limit baryonic masses such that the initial mass fraction does not exceed unity. The solution reaches the matching radius
          ! continuously only if (fᵢ-fₓ) M = Mᵦ (the effective baryonic mass of this halo) - see the description of the
          ! massDistributionSphericalAdiabaticGnedin2004 class. The fractions are therefore not limited individually. Instead, the
          ! effective baryonic mass of this halo is limited to the baryonic fraction of its mass, and the baryonic mass in subhalos to
          ! whatever remains of that, so that the identity holds whenever the effective baryonic mass of this halo does not exceed the
          ! baryonic fraction of its mass. (Where it does - e.g. in a halo that has gained baryons in excess of the universal fraction -
          ! the identity can not hold with fᵢ ≤ 1, and the initial radius is limited to the matching radius over a range of final radii,
          ! in which the enclosed mass is constant.)
          basic                => node%basic()
          massBaryonicSelf     =  min(                                                                           &
               &                      max(                                              massBaryonicSelf,0.0d0), &
               &                           (1.0d0-self%darkMatterFraction)*basic%mass()                          &
               &                     )
          massBaryonicSubhalos =  min(                                                                           &
               &                      massBaryonicSubhalos                                                     , &
               &                      max(                                                                       &
               &                          +(1.0d0-self%darkMatterFraction)*basic%mass()-massBaryonicSelf       , &
               &                          +0.0d0                                                                 &
               &                         )                                                                       &
               &                     )
          ! Compute the fraction of matter assumed to be distributed like the dark matter.
          darkMatterDistributedFraction=+self%darkMatterFraction           &
               &                        +massBaryonicSubhalos/basic%mass()
          ! Compute the initial mass fraction.
          massFractionInitial          =+darkMatterDistributedFraction     &
               &                        +massBaryonicSelf    /basic%mass()
        class default
          call Error_Report('unexpected class'//{introspection:location})
       end select
    class default
       call Error_Report('unexpected class'//{introspection:location})
    end select
    return
  end subroutine adiabaticGnedin2004Initialize
