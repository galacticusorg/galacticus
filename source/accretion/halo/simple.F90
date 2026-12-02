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
  An implementation of accretion from the :term:`IGM` onto halos using simple truncation to mimic the effects of reionization.
  !!}

  use :: Accretion_Halo_Totals     , only : accretionHaloTotal                     , accretionHaloTotalClass
  use :: Chemical_States           , only : chemicalState                          , chemicalStateClass
  use :: Cosmology_Functions       , only : cosmologyFunctions                     , cosmologyFunctionsClass
  use :: Cosmology_Parameters      , only : cosmologyParameters                    , cosmologyParametersClass
  use :: Dark_Matter_Halo_Scales   , only : darkMatterHaloScale                    , darkMatterHaloScaleClass
  use :: Intergalactic_Medium_State, only : intergalacticMediumState               , intergalacticMediumStateClass
  use :: Radiation_Fields          , only : radiationFieldCosmicMicrowaveBackground

  !![
  <accretionHalo name="accretionHaloSimple" docformat="rst">
   <description>
   Accretion onto halos using simple truncation to mimic the effects of reionization. The accretion rate of baryons into a halo is given by:

   .. math::
      :label: eq-accretionHalo-truncation

       \dot{M}_\mathrm{accretion} = \left\{ \begin{array}{ll} (\Omega_\mathrm{b}/\Omega_\mathrm{M}) \dot{M}_\mathrm{halo} &amp;
       \hbox{ if } V_\mathrm{virial} &gt; V_\mathrm{reionization} \hbox{ or } z &gt; z_\mathrm{reionization} \\ 0 &amp; \hbox{
       otherwise,}\end{array} \right.

   where :math:`z_\mathrm{reionization}=`\ ``[redshiftReionization]`` is the redshift at which the Universe is reionized (alternatively, the optical depth to reionization can be specified via ``[opticalDepthReionization]`` and the corresponding redshift will be computed) and :math:`V_\mathrm{reionization}=`\ ``[velocitySuppressionReionization]`` is the virial velocity below which accretion is suppressed after reionization. Setting :math:`V_\mathrm{reionization}` to zero will effectively switch off the effects of reionization on the accretion of baryons. This algorithm attempts to offer a simple prescription for the effects of reionization and has been explored by multiple authors (e.g. :cite:author:`benson_effects_2002` :cite:year:`benson_effects_2002`). In particular, :cite:t:`font_modelingmilky_2010` show that it produces results in good agreement with more elaborate treatments of reionization. For halos below the accretion threshold, any accretion rate that would have otherwise occurred is instead placed into the "failed" accretion rate. For halos which can accrete, and which have some mass in their "failed" reservoir, that mass will be added to the regular accretion rate at a rate equal to the mass of the "failed" reservoir times the specific growth rate of the halo. Gas freshly accreted from the :term:`IGM` (and gas which fails to accrete) carries the :term:`IGM` metallicity given by the :galacticus-class:`intergalacticMediumState` class, with any tracked elements in solar proportions; gas reaccreted from the "failed" reservoir carries the abundances of that reservoir. Chemical abundances are computed from the chemical state functions (see :galacticus-class:`chemicalState`).

   Note that, if :math:`\dot{M}_\mathrm{halo} &lt; 0` then negative accretion rates of gas into the node can result. This can be
   prevented by setting ``[accretionNegativeAllowed]``\ :math:`=`\ ``false``. A shrinking halo loses baryons at a total rate
   :math:`(\Omega_\mathrm{b}/\Omega_\mathrm{M}) \dot{M}_\mathrm{halo}`. Each reservoir of :term:`CGM` gas into which the halo
   accretes loses gas at the fractional rate at which the halo loses mass, :math:`\dot{M}_\mathrm{CGM} = M_\mathrm{CGM}
   \dot{M}_\mathrm{halo}/M_\mathrm{halo}` (so an empty reservoir loses nothing), carrying its own composition, and the remainder
   of the loss is drawn from the "failed" reservoir. (The loss from the :term:`CGM` is limited to the total loss, so the "failed"
   reservoir never gains gas from a shrinking halo.) No gas is reaccreted from the "failed" reservoir while the halo is
   shrinking. The "failed" reservoir may therefore become negative, recording a deficit of baryons. While it is negative, a
   growing halo accretes nothing into the :term:`CGM`: all baryons which would be accreted (carrying the :term:`IGM` metallicity)
   instead repay the deficit, until the reservoir is no longer negative. (Without this, repeated loss and regrowth of mass would
   steadily move baryons into the :term:`CGM`.)

   By default, gas is accreted whenever the halo is growing in total mass. However, setting ``[accretionNewGrowthOnly]``\ :math:`=`\ ``true`` causes accretion to occur only if the node mass is growing and exceeds the previous maximum node mass achieved along this branch of the merger tree. This requires use of a basic component which tracks the maximum mass along the branch (i.e. the ``massMaximum`` property).
   </description>
   <deepCopy>
    <functionClass variables="radiation"/>
   </deepCopy>
   <stateStorable>
    <functionClass variables="radiation"/>
   </stateStorable>
  </accretionHalo>
  !!]
  type, extends(accretionHaloClass) :: accretionHaloSimple
     !!{RST
     A halo accretion class using simple truncation to mimic the effects of reionization.
     !!}
     private
     class           (cosmologyParametersClass               ), pointer :: cosmologyParameters_      => null()
     class           (accretionHaloTotalClass                ), pointer :: accretionHaloTotal_       => null()
     class           (cosmologyFunctionsClass                ), pointer :: cosmologyFunctions_       => null()
     class           (darkMatterHaloScaleClass               ), pointer :: darkMatterHaloScale_      => null()
     class           (intergalacticMediumStateClass          ), pointer :: intergalacticMediumState_ => null()
     class           (chemicalStateClass                     ), pointer :: chemicalState_            => null()
     double precision                                                   :: timeReionization                   , velocitySuppressionReionization, &
          &                                                                opticalDepthReionization           , redshiftReionization
     logical                                                            :: accretionNegativeAllowed           , accretionNewGrowthOnly
     type            (radiationFieldCosmicMicrowaveBackground), pointer :: radiation                 => null()
     integer                                                            :: countChemicals                     , massProgenitorMaximumID        , &
          &                                                                abundancePatternSolar
   contains
     !![
     <methods docformat="rst">
       <method description="Returns the fraction of potential accretion onto a halo from the :term:`IGM` which fails."                                                                         method="failedFraction"           />
       <method description="Returns the velocity scale to use for ``node``."                                                                                                                   method="velocityScale"            />
       <method description="Compute masses of chemical species given a total mass."                                                                                                            method="chemicalMasses"           />
       <method description="Returns the fractional rate (in Gyr\ :math:`^{-1}`) at which gas in the unaccreted reservoir is reaccreted onto the halo."                                         method="rateReaccretionFractional"/>
       <method description="Returns the mass fraction of metals in the unaccreted reservoir."                                                                                                  method="fractionMetalsUnaccreted" />
       <method description="Returns the mass fraction of metals in the :term:`CGM` gas from which gas lost from the halo is drawn."                                                            method="fractionMetalsHalo"       />
       <method description="Returns the fractional rate (in Gyr\ :math:`^{-1}`, negative) at which a shrinking halo loses mass, or zero if the halo is not losing gas."                        method="rateLossFractional"       />
       <method description="Returns the rate (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`, negative) at which a shrinking halo loses gas from the :term:`CGM` of the given accretion mode." method="rateMassLossCGM"          />
       <method description="Returns true if a growing halo is repaying a deficit (negative mass) in its unaccreted reservoir, so that no gas is accreted into the :term:`CGM`."                method="deficitRepaying"          />
     </methods>
     !!]
     final     ::                              simpleDestructor
     procedure :: branchHasBaryons          => simpleBranchHasBaryons
     procedure :: accretionRate             => simpleAccretionRate
     procedure :: accretedMass              => simpleAccretedMass
     procedure :: failedAccretionRate       => simpleFailedAccretionRate
     procedure :: failedAccretedMass        => simpleFailedAccretedMass
     procedure :: accretionRateMetals       => simpleAccretionRateMetals
     procedure :: accretedMassMetals        => simpleAccretedMassMetals
     procedure :: failedAccretionRateMetals => simpleFailedAccretionRateMetals
     procedure :: failedAccretedMassMetals  => simpleFailedAccretedMassMetals
     procedure :: accretionRateChemicals    => simpleAccretionRateChemicals
     procedure :: accretedMassChemicals     => simpleAccretedMassChemicals
     procedure :: velocityScale             => simpleVelocityScale
     procedure :: failedFraction            => simpleFailedFraction
     procedure :: chemicalMasses            => simpleChemicalMasses
     procedure :: rateReaccretionFractional => simpleRateReaccretionFractional
     procedure :: fractionMetalsUnaccreted  => simpleFractionMetalsUnaccreted
     procedure :: fractionMetalsHalo        => simpleFractionMetalsHalo
     procedure :: rateLossFractional        => simpleRateLossFractional
     procedure :: rateMassLossCGM           => simpleRateMassLossCGM
     procedure :: deficitRepaying           => simpleDeficitRepaying
  end type accretionHaloSimple

  interface accretionHaloSimple
     !!{RST
     Constructors for the :galacticus-class:`accretionHaloSimple` halo accretion class.
     !!}
     module procedure simpleConstructorParameters
     module procedure simpleConstructorInternal
  end interface accretionHaloSimple

contains

  function simpleConstructorParameters(parameters) result(self)
    !!{RST
    Default constructor for the ``simple`` halo accretion class.
    !!}
    use :: Error           , only : Error_Report
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (accretionHaloSimple          )                :: self
    type            (inputParameters              ), intent(inout) :: parameters
    class           (cosmologyParametersClass     ), pointer       :: cosmologyParameters_
    class           (accretionHaloTotalClass      ), pointer       :: accretionHaloTotal_
    class           (cosmologyFunctionsClass      ), pointer       :: cosmologyFunctions_
    class           (darkMatterHaloScaleClass     ), pointer       :: darkMatterHaloScale_
    class           (intergalacticMediumStateClass), pointer       :: intergalacticMediumState_
    class           (chemicalStateClass           ), pointer       :: chemicalState_
    double precision                                               :: timeReionization         , velocitySuppressionReionization, &
         &                                                            opticalDepthReionization , redshiftReionization            
    logical                                                        :: accretionNegativeAllowed , accretionNewGrowthOnly

    !![
    <objectBuilder class="cosmologyFunctions"       name="cosmologyFunctions_"       source="parameters"/>
    <objectBuilder class="intergalacticMediumState" name="intergalacticMediumState_" source="parameters"/>
    <objectBuilder class="cosmologyParameters"      name="cosmologyParameters_"      source="parameters"/>
    <objectBuilder class="accretionHaloTotal"       name="accretionHaloTotal_"       source="parameters"/>
    <objectBuilder class="darkMatterHaloScale"      name="darkMatterHaloScale_"      source="parameters"/>
    <objectBuilder class="chemicalState"            name="chemicalState_"            source="parameters"/>
    !!]
    if (parameters%isPresent("redshiftReionization").or..not.parameters%isPresent("opticalDepthReionization")) then
       if (parameters%isPresent("opticalDepthReionization")) call Error_Report("only one of [opticalDepthReionization] and [redshiftReionization] should be specified"//{introspection:location})
       !![
       <inputParameter docformat="rst">
         <name>redshiftReionization</name>
         <defaultSource>
         (:cite:author:`hinshaw_nine-year_2012` :cite:year:`hinshaw_nine-year_2012`; CMB\ :math:`+H_0+`\ BAO)
         </defaultSource>
         <defaultValue>9.97d0</defaultValue>
         <description>
         The redshift of reionization below which baryonic accretion onto halos is suppressed due to the ionizing background heating the intergalactic medium and preventing gas from accreting onto low-mass halos.
         </description>
         <source>parameters</source>
       </inputParameter>
       !!]
       timeReionization=cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshiftReionization))
    else
       !![
       <inputParameter docformat="rst">
         <name>opticalDepthReionization</name>
         <description>
         The optical depth to electron scattering below which baryonic accretion is suppressed.
         </description>
         <source>parameters</source>
       </inputParameter>
       !!]
       timeReionization=intergalacticMediumState_%electronScatteringTime(opticalDepthReionization,assumeFullyIonized=.true.)
    end if
    !![
    <inputParameter docformat="rst">
      <name>velocitySuppressionReionization</name>
      <defaultValue>35.0d0</defaultValue>
      <description>
      The velocity scale below which baryonic accretion is suppressed.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>accretionNegativeAllowed</name>
      <defaultValue>.true.</defaultValue>
      <description>
      Specifies whether negative accretion (mass loss) is allowed in the simple halo accretion model.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>accretionNewGrowthOnly</name>
      <defaultValue>.false.</defaultValue>
      <description>
      Specifies whether accretion from the :term:`IGM` is allowed only when a halo is growing past its previous greatest mass.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=accretionHaloSimple(timeReionization,velocitySuppressionReionization,accretionNegativeAllowed,accretionNewGrowthOnly,cosmologyParameters_,cosmologyFunctions_,darkMatterHaloScale_,accretionHaloTotal_,chemicalState_,intergalacticMediumState_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyFunctions_"      />
    <objectDestructor name="intergalacticMediumState_"/>
    <objectDestructor name="cosmologyParameters_"     />
    <objectDestructor name="accretionHaloTotal_"      />
    <objectDestructor name="darkMatterHaloScale_"     />
    <objectDestructor name="chemicalState_"           />
    !!]
    return
  end function simpleConstructorParameters

  function simpleConstructorInternal(timeReionization,velocitySuppressionReionization,accretionNegativeAllowed,accretionNewGrowthOnly,cosmologyParameters_,cosmologyFunctions_,darkMatterHaloScale_,accretionHaloTotal_,chemicalState_,intergalacticMediumState_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`accretionHaloSimple` halo accretion class.
    !!}
    use :: Atomic_Data                  , only : Abundance_Pattern_Lookup
    use :: Chemical_Abundances_Structure, only : Chemicals_Property_Count
    implicit none
    type            (accretionHaloSimple          ), target                :: self
    double precision                               , intent(in   )         :: timeReionization        , velocitySuppressionReionization
    logical                                        , intent(in   )         :: accretionNegativeAllowed, accretionNewGrowthOnly
    class           (cosmologyParametersClass     ), intent(in   ), target :: cosmologyParameters_
    class           (cosmologyFunctionsClass      ), intent(in   ), target :: cosmologyFunctions_
    class           (accretionHaloTotalClass      ), intent(in   ), target :: accretionHaloTotal_
    class           (darkMatterHaloScaleClass     ), intent(in   ), target :: darkMatterHaloScale_
    class           (chemicalStateClass           ), intent(in   ), target :: chemicalState_
    class           (intergalacticMediumStateClass), intent(in   ), target :: intergalacticMediumState_
    !![
    <constructorAssign variables="timeReionization, velocitySuppressionReionization, accretionNegativeAllowed, accretionNewGrowthOnly, *cosmologyParameters_, *cosmologyFunctions_, *darkMatterHaloScale_, *accretionHaloTotal_, *chemicalState_, *intergalacticMediumState_"/>
    !!]

    allocate(self%radiation)
    !![
    <referenceConstruct isResult="yes" owner="self" object="radiation" constructor="radiationFieldCosmicMicrowaveBackground(cosmologyFunctions_)"/>
    !!]
    if (accretionNewGrowthOnly) then
       !![
       <addMetaProperty component="basic" name="massProgenitorMaximum" id="self%massProgenitorMaximumID" isEvolvable="no"/>
       !!]
    end if
    self%abundancePatternSolar   =Abundance_Pattern_Lookup(abundanceName='solar')
    self%countChemicals          =Chemicals_Property_Count()
    self%redshiftReionization    =self%cosmologyFunctions_%redshiftFromExpansionFactor(self%cosmologyFunctions_%expansionFactor(timeReionization))
    self%opticalDepthReionization=-huge(0.0d0)
    return
  end function simpleConstructorInternal

  subroutine simpleDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`accretionHaloSimple` halo accretion class.
    !!}
    implicit none
    type(accretionHaloSimple), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyFunctions_"      />
    <objectDestructor name="self%cosmologyParameters_"     />
    <objectDestructor name="self%darkMatterHaloScale_"     />
    <objectDestructor name="self%accretionHaloTotal_"      />
    <objectDestructor name="self%chemicalState_"           />
    <objectDestructor name="self%intergalacticMediumState_"/>
    <objectDestructor name="self%radiation"                />
    !!]
    return
  end subroutine simpleDestructor

  logical function simpleBranchHasBaryons(self,node)
    !!{RST
    Returns true if this branch can accrete any baryons.
    !!}
    use :: Merger_Tree_Walkers, only : mergerTreeWalkerIsolatedNodesBranch
    implicit none
    class(accretionHaloSimple                ), intent(inout)          :: self
    type (treeNode                           ), intent(inout), target  :: node
    type (treeNode                           )               , pointer :: branchNode
    type (mergerTreeWalkerIsolatedNodesBranch)                         :: treeWalker

    simpleBranchHasBaryons=.false.
    treeWalker             =mergerTreeWalkerIsolatedNodesBranch(node)
    do while (treeWalker%next(branchNode))
       if (self%failedFraction(branchNode) < 1.0d0) then
          simpleBranchHasBaryons=.true.
          exit
       end if
    end do
    return
  end function simpleBranchHasBaryons

  double precision function simpleAccretionRate(self,node,accretionMode)
    !!{RST
    Computes the baryonic accretion rate onto ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, nodeComponentHotHalo, treeNode
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: growthRate    , unaccretedMass, &
         &                                                           failedFraction

    simpleAccretionRate=0.0d0
    if (accretionMode      == accretionModeCold) return
    if (node%isSatellite()                     ) return
    ! Get the failed accretion fraction.
    failedFraction=self%failedFraction(node)
    ! Get the default cosmology.
    basic                => node%basic         ()
    hotHalo              => node%hotHalo       ()
    simpleAccretionRate=(self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretionRate(node)*(1.0d0-failedFraction)
    ! Test for negative accretion.
    if (.not.self%accretionNegativeAllowed.and.self%accretionHaloTotal_%accretionRate(node) < 0.0d0) then
       ! Accretion rate is negative, and not allowed. Return zero accretion rate.
       simpleAccretionRate=0.0d0
    else if (self%rateLossFractional(node) < 0.0d0) then
       ! The halo is shrinking. Gas is lost from the CGM in proportion to its content.
       simpleAccretionRate=self%rateMassLossCGM(node,accretionMode)
    else if (self%deficitRepaying   (node)        ) then
       ! The halo is growing, but repaying a deficit in its unaccreted reservoir. Nothing is accreted into the CGM.
       simpleAccretionRate=0.0d0
    else
       ! Return the standard accretion rate.
       unaccretedMass=hotHalo%unaccretedMass()
       growthRate=self%accretionHaloTotal_%accretionRate(node)/self%accretionHaloTotal_%accretedMass(node)
       simpleAccretionRate=simpleAccretionRate+unaccretedMass*growthRate*(1.0d0-failedFraction)
    end if
    ! If accretion is allowed only on new growth, check for new growth and shut off accretion if growth is not new.
    if (self%accretionNewGrowthOnly) then
       if (self%accretionHaloTotal_%accretedMass(node) < basic%floatRank0MetaPropertyGet(self%massProgenitorMaximumID)) simpleAccretionRate=0.0d0
    end if
    return
  end function simpleAccretionRate

  double precision function simpleAccretedMass(self,node,accretionMode)
    !!{RST
    Computes the mass of baryons accreted into ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    double precision                                              :: failedFraction

    simpleAccretedMass=0.0d0
    if (accretionMode      == accretionModeCold) return
    if (node%isSatellite()                     ) return
    ! Get the failed accretion fraction.
    failedFraction     =  self%failedFraction(node)
    basic              => node%basic         (    )
    simpleAccretedMass =  (self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretedMass(node)*(1.0d0-failedFraction)
    return
  end function simpleAccretedMass

  double precision function simpleFailedAccretionRate(self,node,accretionMode)
    !!{RST
    Computes the baryonic accretion rate onto ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, nodeComponentHotHalo, treeNode
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: growthRate    , unaccretedMass, &
         &                                                           failedFraction

    simpleFailedAccretionRate=0.0d0
    if (accretionMode               == accretionModeCold) return
    if (node         %isSatellite()                     ) return
    ! Get the failed fraction.
    failedFraction=self%failedFraction(node)
    ! Test for negative accretion.
    if (.not.self%accretionNegativeAllowed.and.self%accretionHaloTotal_%accretionRate(node) < 0.0d0) then
       simpleFailedAccretionRate=(self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretionRate(node)
    else if (self%rateLossFractional(node) < 0.0d0) then
       ! The halo is shrinking. Any loss of baryons not drawn from the CGM is drawn from the unaccreted reservoir.
       simpleFailedAccretionRate=+self%cosmologyParameters_%OmegaBaryon    (                       ) &
            &                    /self%cosmologyParameters_%OmegaMatter    (                       ) &
            &                    *self%accretionHaloTotal_ %accretionRate  (node                   ) &
            &                    -self                     %rateMassLossCGM(node,accretionModeTotal)
    else if (self%deficitRepaying(node)) then
       ! The halo is growing, but repaying a deficit in its unaccreted reservoir. All baryons go to that reservoir.
       simpleFailedAccretionRate=+self%cosmologyParameters_%OmegaBaryon    (                       ) &
            &                    /self%cosmologyParameters_%OmegaMatter    (                       ) &
            &                    *self%accretionHaloTotal_ %accretionRate  (node                   )
    else
       hotHalo => node%hotHalo()
       simpleFailedAccretionRate=(self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretionRate(node)*failedFraction
       unaccretedMass=hotHalo%unaccretedMass()
       growthRate=self%accretionHaloTotal_%accretionRate(node)/self%accretionHaloTotal_%accretedMass(node)
       simpleFailedAccretionRate=simpleFailedAccretionRate-unaccretedMass*growthRate*(1.0d0-failedFraction)
    end if
    ! If accretion is allowed only on new growth, check for new growth and shut off accretion if growth is not new.
    if (self%accretionNewGrowthOnly) then
       basic => node%basic()
       if (self%accretionHaloTotal_%accretedMass(node) < basic%floatRank0MetaPropertyGet(self%massProgenitorMaximumID)) simpleFailedAccretionRate=0.0d0
    end if
    return
  end function simpleFailedAccretionRate

  double precision function simpleFailedAccretedMass(self,node,accretionMode)
    !!{RST
    Computes the mass of baryons accreted into ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    double precision                                              :: failedFraction

    simpleFailedAccretedMass=0.0d0
    if (accretionMode      == accretionModeCold) return
    if (node%isSatellite()                     ) return
    ! Get the failed fraction.
    failedFraction=self%failedFraction(node)
    basic => node%basic()
    simpleFailedAccretedMass=(self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretedMass(node)*failedFraction
    return
  end function simpleFailedAccretedMass

  double precision function simpleRateReaccretionFractional(self,node,accretionMode)
    !!{RST
    Returns the fractional rate (in Gyr\ :math:`^{-1}`) at which gas in the unaccreted reservoir of ``node`` is reaccreted onto the
    halo. Multiplied by the mass of the reservoir, this is the reservoir term included in ``accretionRate()`` and
    subtracted in ``failedAccretionRate()``, and the conditions under which it is non-zero must match those functions.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    class(accretionHaloSimple         ), intent(inout) :: self
    type (treeNode                    ), intent(inout) :: node
    type (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class(nodeComponentBasic          ), pointer       :: basic

    simpleRateReaccretionFractional=0.0d0
    if (accretionMode == accretionModeCold) return
    if (node%isSatellite()                ) return
    ! No reaccretion occurs if the halo is losing mass (whether or not negative accretion is allowed), or if there is a deficit (a
    ! negative mass) in the unaccreted reservoir, which is instead repaid.
    if (self%accretionHaloTotal_%accretionRate(node) < 0.0d0) return
    if (self%deficitRepaying(node)                          ) return
    ! If accretion is allowed only on new growth, no reaccretion occurs if growth is not new.
    if (self%accretionNewGrowthOnly) then
       basic => node%basic()
       if (self%accretionHaloTotal_%accretedMass(node) < basic%floatRank0MetaPropertyGet(self%massProgenitorMaximumID)) return
    end if
    simpleRateReaccretionFractional=+       self%accretionHaloTotal_%accretionRate (node)  &
         &                          /       self%accretionHaloTotal_%accretedMass  (node)  &
         &                          *(1.0d0-self                    %failedFraction(node))
    return
  end function simpleRateReaccretionFractional

  double precision function simpleRateLossFractional(self,node) result(rateLossFractional)
    !!{RST
    Returns the fractional rate (in Gyr\ :math:`^{-1}`) at which ``node`` loses mass, :math:`\dot{M}_\mathrm{halo}/M_\mathrm{halo}`, if
    it is shrinking and negative accretion is allowed. Otherwise (including for satellites, which do not accrete, and if accretion is
    suppressed because ``[accretionNewGrowthOnly]`` is set and the halo is below its previous maximum mass) zero is returned.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic
    implicit none
    class(accretionHaloSimple), intent(inout) :: self
    type (treeNode           ), intent(inout) :: node
    class(nodeComponentBasic ), pointer       :: basic

    rateLossFractional=0.0d0
    if (.not.self%accretionNegativeAllowed                        ) return
    if (     node%isSatellite                      (    )         ) return
    if (     self%accretionHaloTotal_%accretionRate(node) >= 0.0d0) return
    if (     self%accretionHaloTotal_%accretedMass (node) <= 0.0d0) return
    if (     self%accretionNewGrowthOnly                          ) then
       basic => node%basic()
       if (self%accretionHaloTotal_%accretedMass(node) < basic%floatRank0MetaPropertyGet(self%massProgenitorMaximumID)) return
    end if
    rateLossFractional=+self%accretionHaloTotal_%accretionRate(node) &
         &             /self%accretionHaloTotal_%accretedMass (node)
    return
  end function simpleRateLossFractional

  double precision function simpleRateMassLossCGM(self,node,accretionMode) result(rateMassLoss)
    !!{RST
    Returns the rate (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`, negative) at which a shrinking ``node`` loses gas from the
    :term:`CGM` of the given ``accretionMode``. This class accretes only into the hot mode, so only hot-mode gas is lost: it is lost
    at the fractional rate at which the halo loses mass, so that an empty reservoir loses nothing. The loss is limited to the total
    rate of loss of baryons, :math:`(\Omega_\mathrm{b}/\Omega_\mathrm{M}) \dot{M}_\mathrm{halo}`, the remainder of which is drawn from
    the unaccreted reservoir (see ``failedAccretionRate()``).
    !!}
    use :: Galacticus_Nodes, only : nodeComponentHotHalo
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: rateLossFractional

    rateMassLoss      =0.0d0
    rateLossFractional=self%rateLossFractional(node)
    if (rateLossFractional >= 0.0d0 .or. accretionMode == accretionModeCold) return
    hotHalo      => node%hotHalo()
    rateMassLoss =  max(                                                &
         &              +max(0.0d0,hotHalo%mass())                      &
         &              *rateLossFractional                           , &
         &              +self%cosmologyParameters_%OmegaBaryon  (    )  &
         &              /self%cosmologyParameters_%OmegaMatter  (    )  &
         &              *self%accretionHaloTotal_ %accretionRate(node)  &
         &             )
    return
  end function simpleRateMassLossCGM

  logical function simpleDeficitRepaying(self,node) result(deficitRepaying)
    !!{RST
    Returns true if ``node`` is growing and its unaccreted reservoir holds a deficit (a negative mass), as can result from loss of
    mass by a shrinking halo. In that case all baryons which would be accreted instead repay the deficit, so that repeated loss and
    regrowth of mass by a halo does not move baryons into the :term:`CGM`.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentHotHalo
    implicit none
    class(accretionHaloSimple ), intent(inout) :: self
    type (treeNode            ), intent(inout) :: node
    class(nodeComponentHotHalo), pointer       :: hotHalo

    deficitRepaying=.false.
    if (node%isSatellite()                                   ) return
    if (self%accretionHaloTotal_%accretionRate(node) <= 0.0d0) return
    hotHalo         => node   %hotHalo       ()
    deficitRepaying =  hotHalo%unaccretedMass() <  0.0d0
    return
  end function simpleDeficitRepaying

  function simpleFractionMetalsUnaccreted(self,node) result(fractionMetals)
    !!{RST
    Returns the mass fraction of metals in the unaccreted reservoir of ``node``. If the hot halo component does not track the
    abundances of that reservoir, or the reservoir mass is non-positive, the metallicity of the :term:`IGM` is assumed. Otherwise
    the metal fraction is as given by ``simpleFractionMetalsLimited()``: it is limited to unity, so that a numerically negligible
    reservoir mass can not drive arbitrarily large metal rates.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset
    use :: Galacticus_Nodes    , only : nodeComponentBasic         , nodeComponentHotHalo
    implicit none
    type (abundances          )                :: fractionMetals
    class(accretionHaloSimple ), intent(inout) :: self
    type (treeNode            ), intent(inout) :: node
    class(nodeComponentBasic  ), pointer       :: basic
    class(nodeComponentHotHalo), pointer       :: hotHalo

    hotHalo => node%hotHalo()
    if (hotHalo%unaccretedAbundancesIsGettable() .and. hotHalo%unaccretedMass() > 0.0d0) then
       fractionMetals=simpleFractionMetalsLimited(hotHalo%unaccretedAbundances(),hotHalo%unaccretedMass())
    else
       basic => node%basic()
       call fractionMetals%metallicitySet(self%intergalacticMediumState_%metallicity(basic%time()),metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
    end if
    return
  end function simpleFractionMetalsUnaccreted

  function simpleFractionMetalsHalo(self,node,accretionMode) result(fractionMetals)
    !!{RST
    Returns the mass fraction of metals in the :term:`CGM` gas of ``node`` from which gas lost from the halo in the given
    ``accretionMode`` is drawn: the hot-mode gas for ``accretionModeHot``, the cold-mode gas for ``accretionModeCold``, and both for
    ``accretionModeTotal``. If the hot halo component does not track the abundances of that gas, the metallicity of the :term:`IGM`
    is assumed. Otherwise the metal fraction is as given by ``simpleFractionMetalsLimited()``: it is limited to unity, so that a
    numerically negligible gas mass can not drive arbitrarily large metal rates.

    Gas of non-positive mass is treated differently for the two modes. A negative hot-mode mass is reset to zero after each ODE
    step (by the hot halo component), so gas notionally removed from an empty hot-mode CGM is not in fact removed, and carries no
    metals. A negative cold-mode mass persists, so gas removed from it is assumed to carry the metallicity of the :term:`IGM` (see
    ``simpleFractionMetalsLimited()``).
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset, zeroAbundances
    use :: Galacticus_Nodes    , only : nodeComponentBasic         , nodeComponentHotHalo
    implicit none
    type            (abundances                  )                :: fractionMetals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    type            (abundances                  ), save          :: massMetals
    !$omp threadprivate(massMetals)
    double precision                                              :: mass
    logical                                                       :: isTracked, useMetallicityIGM

    hotHalo           => node%hotHalo()
    mass              =  0.0d0
    massMetals        =  zeroAbundances
    isTracked         =  .false.
    useMetallicityIGM =  .false.
    if (accretionMode /= accretionModeCold .and. hotHalo%abundancesIsGettable()                                        ) then
       isTracked=.true.
       if (hotHalo%mass    () > 0.0d0) then
          mass      =+mass      +hotHalo%mass          ()
          massMetals=+massMetals+hotHalo%abundances    ()
       end if
    end if
    if (accretionMode /= accretionModeHot  .and. hotHalo%massColdIsGettable() .and. hotHalo%abundancesColdIsGettable()) then
       isTracked=.true.
       if (hotHalo%massCold() > 0.0d0) then
          mass      =+mass      +hotHalo%massCold      ()
          massMetals=+massMetals+hotHalo%abundancesCold()
       else
          useMetallicityIGM=.true.
       end if
    end if
    if (isTracked .and. mass > 0.0d0) then
       fractionMetals=simpleFractionMetalsLimited(massMetals,mass)
    else if (isTracked .and. .not.useMetallicityIGM) then
       fractionMetals=zeroAbundances
    else
       basic => node%basic()
       call fractionMetals%metallicitySet(self%intergalacticMediumState_%metallicity(basic%time()),metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
    end if
    return
  end function simpleFractionMetalsHalo

  function simpleFractionMetalsLimited(massMetals,mass) result(fractionMetals)
    !!{RST
    Returns the mass fraction of metals in gas of the given (positive) ``mass`` containing the given ``massMetals``. The fraction of
    each tracked quantity (the total metal mass, and the mass of each tracked element) is zero if its mass is non-positive, and is
    otherwise its mass divided by the largest of the gas mass, the total metal mass, and its own mass. So:

    * where element and total metal masses are consistent (each element non-negative and no larger than the total metal mass) every
      fraction has the same denominator, and gas removed from a component carries metals in exactly the proportions in which they
      are present in it, even if the metal mass exceeds the gas mass (as can happen transiently in a nearly empty reservoir);
    * no fraction exceeds unity, and gas removed from a component never carries a negative element mass;
    * an element whose mass has become inconsistent with the total metal mass (e.g. through accumulated truncation error), such
      that the total metal mass is non-positive or less than the element's mass, is still removed along with the gas, rather than
      being left behind to grow without bound.

    Gas of non-positive mass (possible if negative :term:`CGM` masses are allowed) has no meaningful metallicity, and callers
    decide what to assume for it. Where a negative mass persists (the cold-mode :term:`CGM` and the unaccreted reservoir) they
    assume the metallicity of the :term:`IGM`: gas removed from such a component then carries metals at the same metallicity as
    the gas that drove it negative (in a model with a fixed :term:`IGM` metallicity and no metal production this keeps every
    component at exactly the :term:`IGM` metallicity), and the error is otherwise bounded by the range of the :term:`IGM`
    metallicity.
    !!}
    use :: Abundances_Structure, only : Abundances_Property_Count
    implicit none
    type            (abundances)                                           :: fractionMetals
    type            (abundances)                           , intent(in   ) :: massMetals
    double precision                                       , intent(in   ) :: mass
    double precision            , allocatable, dimension(:), save          :: massesMetals
    !$omp threadprivate(massesMetals)
    integer                                                                :: i
    double precision                                                       :: massMetalsTotal

    if (.not.allocated(massesMetals)) allocate(massesMetals(Abundances_Property_Count()))
    call massMetals%serialize(massesMetals)
    ! The first element of the serialized abundances is the total metal mass.
    massMetalsTotal=massesMetals(1)
    do i=1,size(massesMetals)
       if (massesMetals(i) <= 0.0d0) then
          massesMetals(i)=0.0d0
       else
          massesMetals(i)=+                         massesMetals(i)  &
               &          /max(mass,massMetalsTotal,massesMetals(i))
       end if
    end do
    call fractionMetals%deserialize(massesMetals)
    return
  end function simpleFractionMetalsLimited

  function simpleAccretionRateMetals(self,node,accretionMode)
    !!{RST
    Computes the rate of mass of abundance accretion (in :math:`\mathrm{M}_\odot/`\ Gyr) onto ``node`` from the intergalactic medium.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset
    use :: Galacticus_Nodes    , only : nodeComponentBasic         , nodeComponentHotHalo
    implicit none
    type            (abundances                  )                :: simpleAccretionRateMetals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: metallicityIGM           , rateReaccretionFractional, &
         &                                                           rateMassReaccreted       , rateMassFresh

    ! For the total accretion rate, sum over modes, so that gas lost from the CGM in each mode carries the metallicity of that mode's
    ! CGM.
    if (accretionMode == accretionModeTotal) then
       simpleAccretionRateMetals=+self%accretionRateMetals(node,accretionModeHot ) &
            &                    +self%accretionRateMetals(node,accretionModeCold)
       return
    end if
    basic                     => node%basic                    (                  )
    hotHalo                   => node%hotHalo                  (                  )
    ! Split the mass accretion rate into gas reaccreted from the unaccreted reservoir, and gas freshly accreted from the IGM.
    rateReaccretionFractional =  self%rateReaccretionFractional(node,accretionMode)
    rateMassReaccreted        = +hotHalo%unaccretedMass        (                  ) &
         &                      *rateReaccretionFractional
    rateMassFresh             = +self   %accretionRate         (node,accretionMode) &
         &                      -rateMassReaccreted
    ! Gas freshly accreted from the IGM carries the IGM metallicity. If the halo is losing mass (possible if negative accretion is
    ! allowed) this gas is instead lost from the CGM (in proportion to its content - see rateMassLossCGM()), and carries the CGM
    ! metallicity.
    if (rateMassFresh >= 0.0d0) then
       metallicityIGM=self%intergalacticMediumState_%metallicity(basic%time())
       call simpleAccretionRateMetals%metallicitySet(metallicityIGM,metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
       simpleAccretionRateMetals=+simpleAccretionRateMetals                   &
            &                    *rateMassFresh
    else
       simpleAccretionRateMetals=+self%fractionMetalsHalo(node,accretionMode) &
            &                    *rateMassFresh
    end if
    ! Gas reaccreted from the unaccreted reservoir carries the metallicity of that reservoir. (No gas is reaccreted while the halo
    ! is losing mass, so this flow is never negative.)
    if (hotHalo%unaccretedAbundancesIsGettable()) then
       simpleAccretionRateMetals=+simpleAccretionRateMetals              &
            &                    +hotHalo%unaccretedAbundances    (    ) &
            &                    *rateReaccretionFractional
    else
       simpleAccretionRateMetals=+simpleAccretionRateMetals              &
            &                    +self   %fractionMetalsUnaccreted(node) &
            &                    *rateMassReaccreted
    end if
    return
  end function simpleAccretionRateMetals

  function simpleAccretedMassMetals(self,node,accretionMode)
    !!{RST
    Computes the mass of abundances accreted (in :math:`\mathrm{M}_\odot`) onto ``node`` from the intergalactic medium.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    implicit none
    type            (abundances                  )                :: simpleAccretedMassMetals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    double precision                                              :: metallicityIGM
    !$GLC attributes unused :: accretionMode

    basic          => node%basic                                (            )
    metallicityIGM =  self%intergalacticMediumState_%metallicity(basic%time())
    call simpleAccretedMassMetals%metallicitySet(metallicityIGM,metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
    simpleAccretedMassMetals=+     simpleAccretedMassMetals                     &
         &                   *self%accretedMass            (node,accretionMode)
    return
  end function simpleAccretedMassMetals

  function simpleFailedAccretionRateMetals(self,node,accretionMode)
    !!{RST
    Computes the rate of failed mass of abundance accretion (in :math:`\mathrm{M}_\odot/`\ Gyr) onto ``node`` from the intergalactic medium.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset
    use :: Galacticus_Nodes    , only : nodeComponentBasic         , nodeComponentHotHalo
    implicit none
    type            (abundances                  )                :: simpleFailedAccretionRateMetals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: metallicityIGM    , rateReaccretionFractional, &
         &                                                           rateMassReaccreted, rateMassFresh

    basic                     => node%basic                    (                  )
    hotHalo                   => node%hotHalo                  (                  )
    ! Split the failed mass accretion rate into gas reaccreted from the unaccreted reservoir (which is subtracted), and gas freshly
    ! failing to accrete from the IGM.
    rateReaccretionFractional =  self%rateReaccretionFractional(node,accretionMode)
    rateMassReaccreted        = +hotHalo%unaccretedMass        (                  ) &
         &                      *rateReaccretionFractional
    rateMassFresh             = +self   %failedAccretionRate   (node,accretionMode) &
         &                      +rateMassReaccreted
    ! Gas freshly failing to accrete from the IGM carries the IGM metallicity. If the halo is losing mass (whether or not negative
    ! accretion is allowed) this gas is instead lost from the unaccreted reservoir, and carries the metallicity of that reservoir.
    if (rateMassFresh >= 0.0d0) then
       metallicityIGM=self%intergalacticMediumState_%metallicity(basic%time())
       call simpleFailedAccretionRateMetals%metallicitySet(metallicityIGM,metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
       simpleFailedAccretionRateMetals=+simpleFailedAccretionRateMetals     &
            &                          *rateMassFresh
    else
       simpleFailedAccretionRateMetals=+self%fractionMetalsUnaccreted(node) &
            &                          *rateMassFresh
    end if
    ! Gas reaccreted from the unaccreted reservoir carries the metallicity of that reservoir. (No gas is reaccreted while the halo
    ! is losing mass, so this flow is never negative.)
    if (hotHalo%unaccretedAbundancesIsGettable()) then
       simpleFailedAccretionRateMetals=+simpleFailedAccretionRateMetals          &
            &                          -hotHalo%unaccretedAbundances      (    ) &
            &                          *rateReaccretionFractional
    else
       simpleFailedAccretionRateMetals=+simpleFailedAccretionRateMetals          &
            &                          -self   %fractionMetalsUnaccreted  (node) &
            &                          *rateMassReaccreted
    end if
    return
  end function simpleFailedAccretionRateMetals

  function simpleFailedAccretedMassMetals(self,node,accretionMode)
    !!{RST
    Computes the mass of abundances that failed to accrete (in :math:`\mathrm{M}_\odot`) onto ``node`` from the intergalactic medium.
    !!}
    use :: Abundances_Structure, only : metallicityTypeLinearByMass, adjustElementsReset
    use :: Galacticus_Nodes    , only : nodeComponentBasic
    implicit none
    type            (abundances                  )                :: simpleFailedAccretedMassMetals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    double precision                                              :: metallicityIGM
    !$GLC attributes unused :: accretionMode

    basic          => node%basic                                (            )
    metallicityIGM =  self%intergalacticMediumState_%metallicity(basic%time())
    call simpleFailedAccretedMassMetals%metallicitySet(metallicityIGM,metallicityTypeLinearByMass,adjustElementsReset,self%abundancePatternSolar)
    simpleFailedAccretedMassMetals=+     simpleFailedAccretedMassMetals                     &
         &                         *self%failedAccretedMass            (node,accretionMode)
    return
  end function simpleFailedAccretedMassMetals
  
  function simpleAccretionRateChemicals(self,node,accretionMode)
    !!{RST
    Computes the rate of mass of chemicals accretion (in :math:`\mathrm{M}_\odot/`\ Gyr) onto ``node`` from the intergalactic medium. Assumes a primordial mixture of hydrogen and helium and that accreted material is in collisional ionization equilibrium at the virial temperature.
    !!}
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    use :: Galacticus_Nodes             , only : nodeComponentHotHalo
    implicit none
    type            (chemicalAbundances          )                :: simpleAccretionRateChemicals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentHotHalo        ), pointer       :: hotHalo
    double precision                                              :: massAccretionRate

    ! Ensure that chemicals are reset to zero.
    call simpleAccretionRateChemicals%reset()
    ! Return immediately if no chemicals are being tracked.
    if (self%countChemicals == 0) return
    ! If the halo is shrinking, gas is lost from the hot-mode CGM in proportion to its content, and carries the chemical composition
    ! of that gas.
    if (self%rateLossFractional(node) < 0.0d0) then
       hotHalo => node%hotHalo()
       if (accretionMode /= accretionModeCold .and. hotHalo%mass() > 0.0d0)                &
            & simpleAccretionRateChemicals=+hotHalo%chemicals      (                     ) &
            &                              *self   %rateMassLossCGM(node,accretionModeHot) &
            &                              /hotHalo%mass           (                     )
       return
    end if
    ! Get the total mass accretion rate onto the halo.
    massAccretionRate=self%accretionRate(node,accretionMode)
    ! Get the mass accretion rates.
    simpleAccretionRateChemicals=self%chemicalMasses(node,massAccretionRate,accretionMode)
    return
  end function simpleAccretionRateChemicals

  function simpleAccretedMassChemicals(self,node,accretionMode)
    !!{RST
    Computes the mass of chemicals accreted (in :math:`\mathrm{M}_\odot`) onto ``node`` from the intergalactic medium.
    !!}
    use :: Chemical_Abundances_Structure, only : chemicalAbundances
    implicit none
    type            (chemicalAbundances          )                :: simpleAccretedMassChemicals
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (treeNode                    ), intent(inout) :: node
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    double precision                                              :: massAccreted

    ! Ensure that chemicals are reset to zero.
    call simpleAccretedMassChemicals%reset()
    ! Return if no chemicals are being tracked.
    if (self%countChemicals == 0) return
    ! Total mass of material accreted.
    massAccreted=self%accretedMass(node,accretionMode)
    ! Get the masses of chemicals accreted.
    simpleAccretedMassChemicals=self%chemicalMasses(node,massAccreted,accretionMode)
    return
  end function simpleAccretedMassChemicals

  function simpleChemicalMasses(self,node,massAccreted,accretionMode)
    !!{RST
    Compute the masses of chemicals accreted (in :math:`\mathrm{M}_\odot`) onto ``node`` from the intergalactic medium.
    !!}
    use :: Abundances_Structure             , only : zeroAbundances
    use :: Chemical_Abundances_Structure    , only : chemicalAbundances
    use :: Chemical_Reaction_Rates_Utilities, only : Chemicals_Mass_To_Density_Conversion
    use :: Galacticus_Nodes                 , only : nodeComponentBasic, treeNode
    use :: Numerical_Constants_Astronomical , only : hydrogenByMassPrimordial
    use :: Numerical_Constants_Atomic       , only : atomicMassHydrogen
    implicit none
    class           (accretionHaloSimple         ), intent(inout) :: self
    type            (chemicalAbundances          )                :: simpleChemicalMasses
    type            (treeNode                    ), intent(inout) :: node
    double precision                              , intent(in   ) :: massAccreted
    type            (enumerationAccretionModeType), intent(in   ) :: accretionMode
    class           (nodeComponentBasic          ), pointer       :: basic
    type            (chemicalAbundances          ), save          :: chemicalDensities
    !$omp threadprivate(chemicalDensities)
    double precision                                              :: massToDensityConversion, numberDensityHydrogen, &
         &                                                           temperature

    ! Compute coefficient in conversion of mass to density for this node.
    massToDensityConversion=Chemicals_Mass_To_Density_Conversion(self%darkMatterHaloScale_%radiusVirial(node))/3.0d0
    ! Compute the temperature and density of accreting material, assuming
    ! accreted has is at the virial temperature and that the
    ! overdensity is one third of the mean overdensity of the halo.
    temperature          = self%darkMatterHaloScale_%temperatureVirial(node)
    numberDensityHydrogen= hydrogenByMassPrimordial*(self%cosmologyParameters_%OmegaBaryon()/self%cosmologyParameters_%OmegaMatter())*self%accretionHaloTotal_%accretedMass(node)*massToDensityConversion/atomicMassHydrogen
    ! Set the radiation field.
    basic => node%basic()
    call self%radiation%timeSet(basic%time())
    ! Get the chemical densities.
    call self%chemicalState_%chemicalDensities(chemicalDensities,numberDensityHydrogen,temperature,zeroAbundances,self%radiation)
    ! Convert from densities to masses.
    call chemicalDensities   %numberToMass(simpleChemicalMasses                                                          )
    call simpleChemicalMasses%scale       (massAccreted*hydrogenByMassPrimordial/numberDensityHydrogen/atomicMassHydrogen)
    return
  end function simpleChemicalMasses

  double precision function simpleVelocityScale(self,node)
    !!{RST
    Returns the velocity scale to use for ``node``. Use the virial velocity.
    !!}
    implicit none
    class(accretionHaloSimple), intent(inout) :: self
    type (treeNode           ), intent(inout) :: node

    simpleVelocityScale=self%darkMatterHaloScale_%velocityVirial(node)
    return
  end function simpleVelocityScale

  double precision function simpleFailedFraction(self,node)
    !!{RST
    Returns the fraction of potential accretion onto a halo from the :term:`IGM` which fails.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, treeNode
    implicit none
    class(accretionHaloSimple), intent(inout) :: self
    type (treeNode           ), intent(inout) :: node
    class(nodeComponentBasic ), pointer       :: basic

    basic => node%basic()
    if     (                                                                 &
         &  basic%time         (    ) > self%timeReionization                &
         &   .and.                                                           &
         &  self %velocityScale(node) < self%velocitySuppressionReionization &
         & ) then
       simpleFailedFraction=1.0d0
    else
       simpleFailedFraction=0.0d0
    end if
    return
  end function simpleFailedFraction
