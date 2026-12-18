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
  Implementation of the :cite:t:`krumholz_star_2009` star formation rate surface density law for galactic disks.
  !!}

  use :: Abundances_Structure, only : abundances
  use :: Kind_Numbers        , only : kind_int8
  use :: Math_Exponentiation , only : fastExponentiator
  use :: Tables              , only : table1DLinearLinear
  use :: Root_Finder         , only : rootFinder

  !![
  <starFormationRateSurfaceDensityDisks name="starFormationRateSurfaceDensityDisksKrumholz2009" docformat="rst">
   <description>
   A star formation rate surface density class implementing the model of :cite:p:`krumholz_star_2009`:

   .. math::

      \dot{\Sigma}_\star(R) = \nu_\mathrm{SF} f_\mathrm{H_2}(R)\Sigma_\mathrm{gas, disk}(R) \left\{ \begin{array}{ll}
      (\Sigma_\mathrm{gas}/\Sigma_0)^{-0.33}, &amp; \hbox{ if } \Sigma_\mathrm{gas}/\Sigma_0 \le 1 \\
      (\Sigma_\mathrm{gas}/\Sigma_0)^{0.33}, &amp; \hbox{ if } \Sigma_\mathrm{gas}/\Sigma_0 &gt; 1 \end{array} \right. ,

   where :math:`\nu_\mathrm{SF}=`\ ``[frequencyStarFormation]`` is a frequency and :math:`\Sigma_0=85 \mathrm{M}_\odot \hbox{pc}^{-2}`. The molecular fraction is given by

   .. math::

      f_\mathrm{H_2} = 1 - \left( 1 + \left[ { 3 s \over 4 (1+\delta)} \right]^{-5} \right)^{-1/5},

   where

   .. math::

      \delta = 0.0712 \left[ 0.1 s^{-1} + 0.675 \right]^{-2.8},

   and

   .. math::

      s = {\ln(1+0.6\chi) \over 0.04 \Sigma_\mathrm{comp,0} Z^\prime},

   with

   .. math::

      \chi = 0.77 \left[ 1 + 3.1 Z^{\prime 0.365} \right],

   and :math:`\Sigma_\mathrm{comp,0}=c \Sigma_\mathrm{gas}/\mathrm{M}_\odot \hbox{pc}^{-2}` where :math:`c=`\ ``[clumpingFactorMolecularComplex]`` is a density enhancement factor relating the surface density of molecular complexes to the gas density on larger scales. Following :cite:t:`krumholz_star_2009`, :math:`\Sigma_\mathrm{gas}` is here the *total* gas surface density, including the contribution of helium. Alternatively, if ``[molecularFractionFast]`` is set to true, the molecular fraction will be computed using the faster (but less accurate at low molecular fraction) formula

   .. math::

      f_\mathrm{H_2} = 1 - { 3s/4 \over (1 + s/4)}

   of :cite:t:`mckee_atomic--molecular_2010`, with :math:`f_\mathrm{H_2}=0` for :math:`s \ge 2`. In that case :math:`s` is
   computed as in their section on molecular mass fractions in atomic-molecular complexes, where this formula was derived:

   .. math::

      s = {\ln(1+0.6\chi+0.01\chi^2) \over 0.6 \tau_\mathrm{c}},

   with :math:`\tau_\mathrm{c} = 0.066 \Sigma_\mathrm{comp,0} Z^\prime` and :math:`\chi = 3.1 \left[ 1 + 3.1 Z^{\prime 0.365}
   \right]/4.1`. These differ from the :cite:t:`krumholz_star_2009` definitions above by less than 5% in :math:`s` for
   :math:`0.01 \le Z^\prime \le 3`.
   </description>
   <stateStorable>
    <!-- Not stored: abundancesFuelPrevious - part of a memoization key: left at its constructed value it never matches, so the
         memoized values are recomputed after a restore. -->
    <exclude variables="abundancesFuelPrevious"/>
   </stateStorable>
  </starFormationRateSurfaceDensityDisks>
  !!]
  type, extends(starFormationRateSurfaceDensityDisksClass) :: starFormationRateSurfaceDensityDisksKrumholz2009
     !!{RST
     Implementation of the :cite:t:`krumholz_star_2009` star formation rate surface density law for galactic disks.
     !!}
     private
     integer         (kind_int8          )                  :: lastUniqueID
     logical                                                :: factorsComputed
     double precision                                       :: massGasPrevious                   , radiusPrevious                , &
          &                                                    radiusCriticalPrevious            , radiusMaximumPrevious
     type            (abundances         )                  :: abundancesFuelPrevious
     double precision                                       :: chi                               , radiusDisk                    , &
          &                                                    massGas                           , metallicityRelativeToSolar    , &
          &                                                    sNormalization                    ,                                 &
          &                                                    sigmaMolecularComplexNormalization, clumpingFactorMolecularComplex, &
          &                                                    frequencyStarFormation            , sTruncation                   , &
          &                                                    surfaceDensityGasTruncation
     logical                                                :: molecularFractionFast
     type            (rootFinder         )                  :: finderCritical                    , finderMolecules
     type            (fastExponentiator  )                  :: surfaceDensityExponentiator
     type            (table1DLinearLinear)                  :: molecularFractionTable
     procedure       (double precision   ), nopass, pointer :: molecularFractionFunction
   contains
     !![
     <methods docformat="rst">
       <method description="Reset memoized calculations."              method="calculationReset"      />
       <method description="Compute constant factors required."        method="computeFactors"        />
       <method description="Compute surface density factors required." method="surfaceDensityFactors" />
       <method description="Compute the molecular fraction."           method="molecularFraction"     />
     </methods>
     !!]
     final     ::                          krumholz2009Destructor
     procedure :: autoHook              => krumholz2009AutoHook
     procedure :: computeFactors        => krumholz2009ComputeFactors
     procedure :: surfaceDensityFactors => krumholz2009SurfaceDensityFactors
     procedure :: calculationReset      => krumholz2009CalculationReset
     procedure :: rate                  => krumholz2009Rate
     procedure :: unchanged             => krumholz2009Unchanged
     procedure :: intervals             => krumholz2009Intervals
     procedure :: molecularFraction     => krumholz2009MolecularFraction 
  end type starFormationRateSurfaceDensityDisksKrumholz2009

  interface starFormationRateSurfaceDensityDisksKrumholz2009
     !!{RST
     Constructors for the :galacticus-class:`starFormationRateSurfaceDensityDisksKrumholz2009` star formation surface density rate in disks class.
     !!}
     module procedure krumholz2009ConstructorParameters
     module procedure krumholz2009ConstructorInternal
  end interface starFormationRateSurfaceDensityDisksKrumholz2009

  ! Module-scope pointer to the active node.
  class           (starFormationRateSurfaceDensityDisksKrumholz2009), pointer   :: self_
  type            (treeNode                                        ), pointer   :: node_
  !$omp threadprivate(self_,node_)

  ! Module-scope pointer to the molecular fraction fitting function in use - needed when solving for the value of s at which the
  ! molecular fraction becomes negligible.
  procedure       (double precision                                ), pointer   :: molecularFractionFunction_
  !$omp threadprivate(molecularFractionFunction_)

  ! Range of s-parameter to tabulate.
  double precision                                                  , parameter :: sMinimum                  =0.0d+00, sMaximum=10.0d0

  ! Molecular fraction below which the star formation rate is treated as zero. The molecular fraction is a rapidly-decreasing
  ! function of s (∝s⁻⁵ for the "slow" fitting function), and the star formation rate surface density is directly proportional to
  ! it, so truncating the disk at the radius where the molecular fraction falls to this value introduces a fractional error in the
  ! integrated star formation rate far below the tolerance to which that integral is evaluated.
  double precision                                                  , parameter :: molecularFractionTiny     =1.0d-10

contains

  function krumholz2009ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKrumholz2009` star formation surface density rate in disks class which takes a parameter set as input.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (starFormationRateSurfaceDensityDisksKrumholz2009)                :: self
    type            (inputParameters                                 ), intent(inout) :: parameters
    double precision                                                                  :: frequencyStarFormation, clumpingFactorMolecularComplex
    logical                                                                           :: molecularFractionFast

    !![
    <inputParameter docformat="rst">
      <name>frequencyStarFormation</name>
      <defaultSource>
      :cite:p:`krumholz_star_2009`
      </defaultSource>
      <defaultValue>0.385d0</defaultValue>
      <description>
      The star formation frequency (in units of Gyr\ :math:`^{-1}`) in the "Krumholz-McKee-Tumlinson" star formation timescale calculation.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>clumpingFactorMolecularComplex</name>
      <defaultValue>5.0d0</defaultValue>
      <description>
      The density enhancement (relative to mean disk density) for molecular complexes in the "Krumholz-McKee-Tumlinson" star formation timescale calculation.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>molecularFractionFast</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Selects whether the fast (but less accurate) fitting formula for molecular hydrogen should be used in the "Krumholz-McKee-Tumlinson" star formation timescale calculation.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=starFormationRateSurfaceDensityDisksKrumholz2009(frequencyStarFormation,clumpingFactorMolecularComplex,molecularFractionFast)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function krumholz2009ConstructorParameters

  function krumholz2009ConstructorInternal(frequencyStarFormation,clumpingFactorMolecularComplex,molecularFractionFast) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKrumholz2009` star formation surface density rate in disks class.
    !!}
    use :: Abundances_Structure                      , only : unitAbundances
    use :: Numerical_Constants_Prefixes              , only : mega
    use :: Table_Labels                              , only : extrapolationTypeFix
    use :: Root_Finder                               , only : rangeExpandMultiplicative        , rangeExpandSignExpectNegative, rangeExpandSignExpectPositive
    use :: Star_Formation_Rate_Krumholz2009_Utilities, only : krumholz2009MolecularFractionSlow
    implicit none
    type            (starFormationRateSurfaceDensityDisksKrumholz2009)                :: self
    double precision                                                  , intent(in   ) :: frequencyStarFormation      , clumpingFactorMolecularComplex
    logical                                                           , intent(in   ) :: molecularFractionFast
    integer                                                           , parameter     :: sCount                =1000
    double precision                                                  , parameter     :: sTruncationMinimum    =1.0d-3, sTruncationMaximum=1.0d+6
    type            (rootFinder                                      )                :: finderTruncation
    integer                                                                           :: i
    !![
    <constructorAssign variables="frequencyStarFormation, clumpingFactorMolecularComplex, molecularFractionFast"/>
    !!]

    ! The normalization of the molecular complex surface density depends only on the clumping factor, so set it here. (It must be
    ! defined before any node is evaluated: the guards in the rate and intervals functions read it even for zero-metallicity
    ! nodes, for which the factors depending on metallicity are not computed.)
    self%sigmaMolecularComplexNormalization=self%clumpingFactorMolecularComplex/mega**2
    self%lastUniqueID                      =-1_kind_int8
    self%massGasPrevious                   =-1.0d0
    self%radiusPrevious                    =-1.0d0
    self%radiusCriticalPrevious            =-1.0d0
    self%radiusMaximumPrevious             =-1.0d0
    self%abundancesFuelPrevious            =-unitAbundances
    self%surfaceDensityGasTruncation       =-1.0d0
    self%factorsComputed                   =.false.
    ! Set a pointer to the molecular hydrogen fraction fitting function to be used.
    select case (molecularFractionFast)
    case (.true.)
       self%molecularFractionFunction => krumholz2009MolecularFractionFast
    case(.false.)
       self%molecularFractionFunction => krumholz2009MolecularFractionSlow
    end select
    ! Build a table of molecular fraction for fast look-up.
    call self%molecularFractionTable%create(sMinimum,sMaximum,sCount,extrapolationType=[extrapolationTypeFix,extrapolationTypeFix])
    do i=1,sCount
       call self%molecularFractionTable%populate(self%molecularFractionFunction(self%molecularFractionTable%x(i)),i)
    end do
    ! Solve for the value of s at which the molecular fraction falls to a negligible value. Since the molecular fraction is a
    ! monotonically-decreasing function of s alone this need be done just once, here - the corresponding truncation radius in any
    ! given disk then follows from the surface density profile alone (see `krumholz2009ComputeFactors`).
    molecularFractionFunction_ => self%molecularFractionFunction
    finderTruncation           =  rootFinder(                                               &
         &                                   rootFunction     =krumholz2009STruncationRoot, &
         &                                   toleranceAbsolute=0.0d+0                     , &
         &                                   toleranceRelative=1.0d-6                       &
         &                                  )
    self%sTruncation           =  finderTruncation%find(rootRange=[sTruncationMinimum,sTruncationMaximum])
    ! Initialize exponentiator.
    self%surfaceDensityExponentiator=fastExponentiator(1.0d0,1000.0d0,0.33d0,100.0d0,.false.)
    ! Build root finders.
    self%finderCritical =rootFinder(                                                                 &
         &                          rootFunction                 =krumholz2009CriticalDensityRoot  , &
         &                          toleranceAbsolute            =0.0d+0                           , &
         &                          toleranceRelative            =1.0d-4                           , &
         &                          rangeExpandUpward            =2.0d0                            , &
         &                          rangeExpandDownward          =0.5d0                            , &
         &                          rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative    , &
         &                          rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive    , &
         &                          rangeExpandType              =rangeExpandMultiplicative          &
         &                         )
    self%finderMolecules=rootFinder(                                                                 &
         &                          rootFunction                 =krumholz2009MolecularFractionRoot, &
         &                          toleranceAbsolute            =0.0d+0                           , &
         &                          toleranceRelative            =1.0d-4                           , &
         &                          rangeExpandUpward            =2.0d0                            , &
         &                          rangeExpandDownward          =0.5d0                            , &
         &                          rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative    , &
         &                          rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive    , &
         &                          rangeExpandType              =rangeExpandMultiplicative          &
         &                         )
    return
  end function krumholz2009ConstructorInternal

  subroutine krumholz2009AutoHook(self)
    !!{RST
    Attach to the calculation reset event.
    !!}
    use :: Events_Hooks, only : calculationResetEvent, openMPThreadBindingAllLevels
    implicit none
    class(starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self

    call calculationResetEvent%attach(self,krumholz2009CalculationReset,openMPThreadBindingAllLevels,label='starFormationRateSurfaceDensityDisksKrumholz2009')
    return
  end subroutine krumholz2009AutoHook

  subroutine krumholz2009Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKrumholz2009` star formation surface density rate in disks class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self

    if (calculationResetEvent%isAttached(self,krumholz2009CalculationReset))                            &
         & call calculationResetEvent%detach                        (self,krumholz2009CalculationReset)
    call        self                 %molecularFractionTable%destroy(                                 )
    return
  end subroutine krumholz2009Destructor

  subroutine krumholz2009CalculationReset(self,node,uniqueID)
    !!{RST
    Reset the :cite:t:`krumholz_star_2009` star formation rate surface density calculation.
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class  (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    type   (treeNode                                        ), intent(inout) :: node
    integer(kind_int8                                       ), intent(in   ) :: uniqueID
    !$GLC attributes unused :: node

    self%factorsComputed       =.false.
    self%radiusCriticalPrevious=-1.0d0
    self%radiusMaximumPrevious =-1.0d0
    self%lastUniqueID          =uniqueID
    return
  end subroutine krumholz2009CalculationReset

  subroutine krumholz2009ComputeFactors(self,node)
    !!{RST
    Compute constant factors needed in the :cite:t:`krumholz_star_2009` star formation rule.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMassSolar
    use :: Galacticus_Nodes    , only : nodeComponentDisk               , treeNode
    implicit none
    class(starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    type (treeNode                                        ), intent(inout) :: node
    class(nodeComponentDisk                               ), pointer       :: disk
    type (abundances                                      ), save          :: abundancesFuel
    !$omp threadprivate(abundancesFuel)

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if factors have been precomputed.
    if (.not.self%factorsComputed) then
       ! Get the disk properties.
       disk            => node%disk   ()
       self%massGas    =  disk%massGas()
       self%radiusDisk =  disk%radius ()
       ! Convert the abundances of the fuel supply to mass fractions.
       abundancesFuel=disk%abundancesGas()
       call abundancesFuel%massToMassFraction(self%massGas)
       ! Get the metallicity in Solar units, and related quantities.
       self%metallicityRelativeToSolar=abundancesFuel%metallicity(metallicityTypeLinearByMassSolar)
       if (self%metallicityRelativeToSolar > 0.0d0) then
          ! Each fitting function for the molecular fraction is paired with the definition of s used in deriving it.
          if (self%molecularFractionFast) then
             ! McKee & Krumholz (2010), section on molecular mass fractions in atomic-molecular complexes.
             self%chi           =+3.1d0                                                  &
                  &              *(1.0d0+3.1d0*self%metallicityRelativeToSolar**0.365d0) &
                  &              /4.1d0
             self%sNormalization=+log(1.0d0+0.6d0*self%chi+0.01d0*self%chi**2)           &
                  &              /(0.6d0*0.066d0*self%metallicityRelativeToSolar)
          else
             ! Krumholz, McKee & Tumlinson (2009; eqn. 2).
             self%chi           =+0.77d0                                                 &
                  &              *(1.0d0+3.1d0*self%metallicityRelativeToSolar**0.365d0)
             self%sNormalization=+log(1.0d0+0.6d0*self%chi                 )             &
                  &              /(0.04d0       *self%metallicityRelativeToSolar)
          end if
          ! Find the gas surface density below which the molecular fraction is negligible. Since s ∝ 1/Σ_gas, the molecular
          ! fraction falls below `molecularFractionTiny` wherever the gas surface density falls below this value.
          if (self%sigmaMolecularComplexNormalization > 0.0d0) then
             self%surfaceDensityGasTruncation=+self%sNormalization                     &
                  &                           /self%sigmaMolecularComplexNormalization &
                  &                           /self%sTruncation
          else
             self%surfaceDensityGasTruncation=+huge(0.0d0)
          end if
       end if
       ! Record that factors have now been computed.
       self%factorsComputed=.true.
    end if
    return
  end subroutine krumholz2009ComputeFactors

  double precision function krumholz2009Rate(self,node,radius)
    !!{RST
    Returns the star formation rate surface density (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}` Mpc\ :math:`^{-2}`) for star formation in the galactic disk of ``node``. The disk is assumed to obey the :cite:t:`krumholz_star_2009` star formation rule.
    !!}
    implicit none
    class           (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    type            (treeNode                                        ), intent(inout) :: node
    double precision                                                  , intent(in   ) :: radius
    double precision                                                  , parameter     :: surfaceDensityGasTiny=1.0d-100
    double precision                                                                  :: surfaceDensityFactor          , molecularFraction             , &
         &                                                                               s                             , sigmaMolecularComplex         , &
         &                                                                               surfaceDensityGas             , surfaceDensityGasDimensionless
    
    ! Compute factors.
    call self%computeFactors(node)
    ! Check if the disk is physical.
    if     (                                                  &
         &   self%massGas                            <= 0.0d0 &
         &  .or.                                              &
         &   self%radiusDisk                         <= 0.0d0 &
         &  .or.                                              &
         &   self%metallicityRelativeToSolar         <= 0.0d0 &
         &  .or.                                              &
         &   self%sigmaMolecularComplexNormalization <= 0.0d0 &
         & ) then
       ! It is not, so return zero rate.
       krumholz2009Rate=0.0d0
    else
       ! Get surface density and related quantities.
       call self%surfaceDensityFactors(node,radius,surfaceDensityGas,surfaceDensityGasDimensionless)
       ! Check for non-positive gas mass.
       if (surfaceDensityGas <= surfaceDensityGasTiny) then
          krumholz2009Rate=0.0d0
       else
          ! Compute the molecular fraction.
          sigmaMolecularComplex=self%sigmaMolecularComplexNormalization*surfaceDensityGas
          s                    =self%sNormalization/sigmaMolecularComplex
          molecularFraction    =self%molecularFraction(s)
          ! Compute the cloud density factor.
          if      (surfaceDensityGasDimensionless <= 0.0d0) then
             surfaceDensityFactor=0.0d0
          else if (surfaceDensityGasDimensionless <  1.0d0) then
             surfaceDensityFactor=self%surfaceDensityExponentiator%exponentiate(1.0d0/surfaceDensityGasDimensionless)
          else
             surfaceDensityFactor=self%surfaceDensityExponentiator%exponentiate(      surfaceDensityGasDimensionless)
          end if
          ! Compute the star formation rate surface density.
          krumholz2009Rate=+self%frequencyStarFormation &
               &           *surfaceDensityGas           &
               &           *surfaceDensityFactor        &
               &           *molecularFraction
       end if
    end if
    return
  end function krumholz2009Rate

  double precision function krumholz2009MolecularFraction(self,s)
    !!{RST
    Compute the molecular fraction as a function of the :math:`s` parameter.
    !!}
    implicit none
    class           (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    double precision                                                  , intent(in   ) :: s
    
    if (s > sMaximum) then
       krumholz2009MolecularFraction=self%molecularFractionFunction            (s)
    else
       krumholz2009MolecularFraction=self%molecularFractionTable   %interpolate(s)
    end if
    return
  end function krumholz2009MolecularFraction
  
  subroutine krumholz2009SurfaceDensityFactors(self,node,radius,surfaceDensityGas,surfaceDensityGasDimensionless)
    !!{RST
    Compute surface density and related quantities needed for the :cite:t:`krumholz_star_2009` star formation rate model.
    !!}
    use :: Coordinates               , only : coordinateCylindrical, assignment(=)
    use :: Galactic_Structure_Options, only : componentTypeDisk    , massTypeGaseous
    use :: Mass_Distributions        , only : massDistributionClass
    implicit none
    class           (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    type            (treeNode                                        ), intent(inout) :: node
    double precision                                                  , intent(in   ) :: radius
    double precision                                                  , intent(  out) :: surfaceDensityGas               , surfaceDensityGasDimensionless
    class           (massDistributionClass                           ), pointer       :: massDistribution_
    double precision                                                  , parameter     :: surfaceDensityTransition=85.0d12                                 !   M☉/Mpc²
    type            (coordinateCylindrical                           )                :: coordinates

    ! Get gas surface density.
    coordinates       =  [radius,0.0d0,0.0d0]
    massDistribution_ => node             %massDistribution(componentType=componentTypeDisk,massType=massTypeGaseous)
    surfaceDensityGas =  massDistribution_%surfaceDensity  (              coordinates                               )
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    ! Compute the cloud density factor.
    surfaceDensityGasDimensionless=+     surfaceDensityGas        &
         &                         /     surfaceDensityTransition
    return
  end subroutine krumholz2009SurfaceDensityFactors

  double precision function krumholz2009MolecularFractionFast(s)
    !!{RST
    Fast (but less accurate at low molecular fraction) fitting function from :cite:t:`mckee_atomic--molecular_2010` for the molecular hydrogen fraction.
    !!}
    implicit none
    double precision, intent(in   ) :: s

    ! Check that s is below 2 - if it is, compute the molecular fraction, otherwise truncate to zero.
    if (s < 2.0d0) then
       krumholz2009MolecularFractionFast=1.0d0-0.75d0*s/(1.0d0+0.25d0*s)
    else
       krumholz2009MolecularFractionFast=0.0d0
    end if
    return
  end function krumholz2009MolecularFractionFast

  function krumholz2009Intervals(self,node,radiusInner,radiusOuter)
    !!{RST
    Returns intervals to use for integrating the :cite:t:`krumholz_star_2009` star formation rate over a galactic disk.
    !!}
    use :: Galactic_Structure_Options, only : componentTypeDisk    , massTypeGaseous
    use :: Mass_Distributions        , only : massDistributionClass
    implicit none
    class           (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout), target                      :: self
    double precision                                                                 , allocatable, dimension(:,:) :: krumholz2009Intervals
    type            (treeNode                                        ), intent(inout), target                      :: node
    double precision                                                  , intent(in   )                              :: radiusInner                        , radiusOuter
    class           (massDistributionClass                           ), pointer                                    :: massDistributionGaseous
    double precision                                                                                               :: surfaceDensityGas                  , surfaceDensityGasDimensionless, &
         &                                                                                                            radiusCritical                     , radiusMaximum                 , &
         &                                                                                                            surfaceDensityGasDimensionlessInner
    logical                                                                                                        :: assumeMonotonicSurfaceDensity

    ! Check if we can assume a monotonic surface density. Only the gaseous mass distribution is relevant here - the star formation
    ! rate surface density in this model depends on the gas surface density alone.
    massDistributionGaseous       => node                   %massDistribution                       (componentType=componentTypeDisk,massType=massTypeGaseous)
    assumeMonotonicSurfaceDensity =  massDistributionGaseous%assumeMonotonicDecreasingSurfaceDensity(                                                        )
    !![
    <objectDestructor name="massDistributionGaseous"/>
    !!]
    if (assumeMonotonicSurfaceDensity) then
       ! Ensure required factors are computed.
       call self%computeFactors(node)
       ! Check if the disk is physical - if it is not the star formation rate is zero everywhere, so set zero intervals.
       if     (                                                  &
            &   self%massGas                            <= 0.0d0 &
            &  .or.                                              &
            &   self%radiusDisk                         <= 0.0d0 &
            &  .or.                                              &
            &   self%metallicityRelativeToSolar         <= 0.0d0 &
            &  .or.                                              &
            &   self%sigmaMolecularComplexNormalization <= 0.0d0 &
            & ) then
          allocate(krumholz2009Intervals(2,0))
          return
       end if
       ! The molecular fraction is a monotonically-decreasing function of s ∝ 1/Σ_gas, so it becomes negligible wherever the gas
       ! surface density falls below Σ_gas,truncation. Look for that radius, and use it to truncate the outer limit of the
       ! integration - beyond it the star formation rate is negligible, and including it merely makes the integral slower to
       ! converge.
       call self%surfaceDensityFactors(node,radiusInner,surfaceDensityGas,surfaceDensityGasDimensionlessInner)
       if (surfaceDensityGas <= self%surfaceDensityGasTruncation) then
          ! The molecular fraction is negligible throughout the disk, so the star formation rate is zero everywhere. Set zero
          ! intervals.
          allocate(krumholz2009Intervals(2,0))
          return
       end if
       call self%surfaceDensityFactors(node,radiusOuter,surfaceDensityGas,surfaceDensityGasDimensionless)
       if (surfaceDensityGas <= self%surfaceDensityGasTruncation) then
          ! The outer regions of the disk have a negligible molecular fraction. Find the radius at which the molecular fraction
          ! becomes negligible and set that as the maximum radius.
          self_ => self
          node_ => node
          if (self%radiusMaximumPrevious > 0.0d0) then
             radiusMaximum          =self%finderMolecules%find(rootGuess=self%radiusMaximumPrevious)
          else
             radiusMaximum          =self%finderMolecules%find(rootRange=[radiusInner,radiusOuter])
          end if
          self%radiusMaximumPrevious=radiusMaximum
          call self%surfaceDensityFactors(node,radiusMaximum,surfaceDensityGas,surfaceDensityGasDimensionless)
       else
          radiusMaximum             =radiusOuter
       end if
       ! Test if the inner radius is below the surface density threshold.
       if (surfaceDensityGasDimensionlessInner <= 1.0d0) then
          ! The entire disk is below the critical surface density so use a single interval.
          allocate(krumholz2009Intervals(2,1))
          krumholz2009Intervals=reshape([radiusInner,radiusMaximum],[2,1])
       else
          ! Test the surface density at the maximum radius.
          if (surfaceDensityGasDimensionless >= 1.0d0) then
             ! Entire disk is above the critical surface density threshold so use a single interval.
             allocate(krumholz2009Intervals(2,1))
             krumholz2009Intervals=reshape([radiusInner,radiusMaximum],[2,1])
          else
             ! The disk transitions the critical surface density - attempt to locate the radius at which this happens and use two
             ! intervals split at this point.
             self_ => self
             node_ => node
             if (self%radiusCriticalPrevious > 0.0d0) then
                radiusCritical=self%finderCritical%find(rootGuess=self%radiusCriticalPrevious)
             else
                radiusCritical=self%finderCritical%find(rootRange=[radiusInner,radiusMaximum])
             end if
             self%radiusCriticalPrevious=radiusCritical
             allocate(krumholz2009Intervals(2,2))
             krumholz2009Intervals=reshape([radiusInner,radiusCritical,radiusCritical,radiusMaximum],[2,2])
          end if
       end if
    else
       ! Disk surface density can not be assumed to be monotonic - use a single interval.
       allocate(krumholz2009Intervals(2,1))
       krumholz2009Intervals=reshape([radiusInner,radiusOuter],[2,1])
    end if
    return
  end function krumholz2009Intervals
    
  double precision function krumholz2009STruncationRoot(s)
    !!{RST
    Root function used in finding the value of the :math:`s` parameter at which the molecular fraction drops below a tiny threshold.
    !!}
    implicit none
    double precision, intent(in   ) :: s

    krumholz2009STruncationRoot=+molecularFractionFunction_(s) &
         &                      -molecularFractionTiny
    return
  end function krumholz2009STruncationRoot

  double precision function krumholz2009MolecularFractionRoot(radius)
    !!{RST
    Root function used in finding the radius in a disk at which the molecular fraction drops below a tiny threshold. Since :math:`s
    \propto 1/\Sigma_\mathrm{gas}` and the molecular fraction is a monotonically-decreasing function of :math:`s`, this is simply
    the radius at which the gas surface density falls to :math:`\Sigma_\mathrm{gas,truncation}`.
    !!}
    implicit none
    double precision, intent(in   ) :: radius
    double precision                :: surfaceDensityGas, surfaceDensityGasDimensionless

    call self_%surfaceDensityFactors(node_,radius,surfaceDensityGas,surfaceDensityGasDimensionless)
    krumholz2009MolecularFractionRoot=+      surfaceDensityGas           &
         &                            -self_%surfaceDensityGasTruncation
    return
  end function krumholz2009MolecularFractionRoot

  double precision function krumholz2009CriticalDensityRoot(radius)
    !!{RST
    Root function used in finding the radius in a disk where the surface density equals the critical surface density in the :cite:t:`krumholz_star_2009` star formation rate model.
    !!}
    implicit none
    double precision, intent(in   ) :: radius
    double precision                :: surfaceDensityGas, surfaceDensityGasDimensionless

    call self_%surfaceDensityFactors(node_,radius,surfaceDensityGas,surfaceDensityGasDimensionless)
    krumholz2009CriticalDensityRoot=surfaceDensityGasDimensionless-1.0d0
    return
  end function krumholz2009CriticalDensityRoot

  logical function krumholz2009Unchanged(self,node)
    !!{RST
    Determine if the surface rate density of star formation is unchanged.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMassSolar
    use :: Galacticus_Nodes    , only : nodeComponentDisk               , treeNode
    implicit none
    class           (starFormationRateSurfaceDensityDisksKrumholz2009), intent(inout) :: self
    type            (treeNode                                        ), intent(inout) :: node
    class           (nodeComponentDisk                               ), pointer       :: disk
    double precision                                                                  :: massGas       , radius
    type            (abundances                                      )                :: abundancesFuel

    disk    => node%disk   ()
    massGas =  disk%massGas()
    if (massGas > 0.0d0) then
       radius        =disk%radius       ()
       abundancesFuel=disk%abundancesGas()
       call abundancesFuel%massToMassFraction(massGas)
       if     (                                                                                                                                                             &
            &   massGas        == self%massGasPrevious                                                                                                                      &
            &  .and.                                                                                                                                                        &
            &   radius         == self%radiusPrevious                                                                                                                       &
            &  .and.                                                                                                                                                        &
            &   abundancesFuel%metallicity         (metallicityTypeLinearByMassSolar) == self%abundancesFuelPrevious%metallicity         (metallicityTypeLinearByMassSolar) &
            &  .and.                                                                                                                                                        &
            &   abundancesFuel%hydrogenMassFraction(                                ) == self%abundancesFuelPrevious%hydrogenMassFraction(                                ) &
            & ) then
          krumholz2009Unchanged      =.true.
       else
          krumholz2009Unchanged      =.false.
          self%massGasPrevious       =massGas
          self%radiusPrevious        =radius
          self%abundancesFuelPrevious=abundancesFuel
       end if
    else
       if (self%massGasPrevious == 0.0d0) then
          krumholz2009Unchanged=.true.
       else
          krumholz2009Unchanged=.false.
          self%massGasPrevious =0.0d0
       end if
    end if
    return
  end function krumholz2009Unchanged
