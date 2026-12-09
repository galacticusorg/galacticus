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
Contains a module which implements the standard disk node component.
!!}

module Node_Component_Disk_Standard
  !!{RST
  Implements the standard disk node component.
  !!}
  use :: Dark_Matter_Halo_Scales         , only : darkMatterHaloScaleClass
  use :: Satellite_Merging_Mass_Movements, only : mergerMassMovementsClass
  use :: Star_Formation_Histories        , only : starFormationHistory                    , starFormationHistoryClass
  use :: Stellar_Population_Properties   , only : stellarPopulationPropertiesClass
  use :: Node_Components_Galactic_Shared , only : Node_Component_Disk_Standard_Post_Evolve, Node_Component_Disk_Gas_Arrive
  implicit none
  private
  public :: Node_Component_Disk_Standard_Scale_Set                 , Node_Component_Disk_Standard_Pre_Evolve         , &
       &    Node_Component_Disk_Standard_Radius_Solver_Plausibility, Node_Component_Disk_Standard_Radius_Solver      , &
       &    Node_Component_Disk_Standard_Post_Step                 , Node_Component_Disk_Standard_Thread_Uninitialize, &
       &    Node_Component_Disk_Standard_Initialize                , Node_Component_Disk_Standard_Thread_Initialize  , &
       &    Node_Component_Disk_Standard_State_Store               , Node_Component_Disk_Standard_State_Retrieve     , &
       &    Node_Component_Disk_Standard_Inactive

  !![
  <component docformat="rst">
   <class>disk</class>
   <name>standard</name>
   <description>
   A galactic disk with cylindrical symmetry and a flattened profile in which stars trace gas. In addition to gas and stellar
   masses and abundances it tracks angular momentum, a radial scale length and circular velocity, stellar luminosities, the total
   mass of stars ever formed, and a star formation history. ``fractionMassRetained`` records the fraction of mass retained in the
   disk under transfer to the spheroid by bar instabilities, and is used when solving for stellar luminosities as inactive
   properties. The density profile is supplied by a dimensionless :galacticus-class:`massDistributionClass` object, which must be
   cylindrically symmetric. If a :galacticus-class:`galacticComponentTruncationClass` which truncates mass distributions is
   selected the stars of the disk are truncated to retain a fraction :math:`\exp(-x)` of their untruncated mass, where
   :math:`x` is the ``tidalTruncation`` meta-property of the disk (see :galacticus-class:`nodeOperatorTidalMassLossDisks`), and
   its gas to retain a fraction :math:`\exp(-x_\mathrm{gas})`, where :math:`x_\mathrm{gas}` is its ``truncationGas``
   meta-property (which is increased equally by tidal stripping, and also by ram pressure stripping, see
   :galacticus-class:`nodeOperatorRamPressureMassLossDisks`). Gas arriving in the disk (by cooling, inflow, or in a merger) is
   assumed to have the untruncated mass distribution, and so reduces :math:`x_\mathrm{gas}`: the untruncated mass of the gas,
   :math:`M_\mathrm{gas}/f_\mathrm{gas}`, grows by the mass of the arriving gas, such that :math:`\dot{x}_\mathrm{gas} =
   -(\dot{M}_\mathrm{in}/M_\mathrm{gas})(1-f_\mathrm{gas})`. (Gas which arrives in a disk with negligible gas mass, below the
   larger of ``[toleranceAbsoluteMass]`` and :math:`10^{-6}` of the baryonic mass of the disk and spheroid, is treated as
   arriving in a disk of that mass, such that the rate remains finite.) Since this is
   applied to the net rate of change of the gas mass reported by each process, gas returned by stars is treated as arriving gas
   only when it exceeds the gas consumed by star formation (i.e. when the net rate reported by star formation is positive). And if a
   :galacticus-class:`galacticDiskHeatingClass` which heats disks is selected the disks of satellites are heated (see
   :galacticus-class:`massDistributionExponentialDiskTidal`). Both require that the disk mass distribution is an exponential disk.

   A truncated disk has a smaller mean radius, :math:`\langle R \rangle_f`, than an untruncated disk of the same scale length,
   :math:`\langle R \rangle_1` (where :math:`\langle R \rangle = I_2/I_1` and :math:`I_n=\int_0^\infty \Sigma(R) R^n
   \mathrm{d}R`), so has a larger scale length at fixed mean specific angular momentum. To account for this, the radius at which
   the structure solver matches the specific angular momentum of the disk to that of a circular orbit is multiplied by
   :math:`\langle R \rangle_f/\langle R \rangle_1` (the mass-weighted mean of this ratio for the stars and gas, if they are
   truncated differently), such that it tracks the material of the truncated disk. (Simply increasing the specific angular
   momentum by the inverse of this ratio, while retaining the solver radius, evaluates the rotation curve far beyond the material
   of a strongly truncated disk, where it is Keplerian, and leads to runaway growth of the scale length.) The circular velocity
   (``velocity``) of the disk is then that at this radius, which characterizes the material remaining in the disk, while its
   ``radius`` remains the scale length of the untruncated disk. Classes which use these (e.g. in feedback rates, or dynamical
   times, :math:`R_\mathrm{d}/V_\mathrm{d}`) see this pair. Heating of the disk conserves its mean radius, so has no effect on
   this ratio. Since material stripped from a truncated disk carries the specific angular momentum implied by the change in its
   truncated mass distribution (see :galacticus-class:`nodeOperatorTidalMassLossDisks`), the mean specific angular momentum of a
   disk changed only by tidal stripping is proportional to :math:`\langle R \rangle_f`. Its scale length is then unchanged by
   stripping (aside from changes in its rotation curve), such that the remaining disk is the inner part of the original disk.
   </description>
   <isDefault>true</isDefault>
   <properties>
    <property>
      <name>isInitialized</name>
      <type>logical</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="false" />
    </property>
    <property>
      <name>massStellar</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of stars in the standard disk."/>
    </property>
    <property>
      <name>massStellarFormed</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
    <property>
      <name>fractionMassRetained</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
    <property>
      <name>abundancesStellar</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of metals in the stellar phase of the standard disk."/>
    </property>
    <property>
      <name>massGas</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isDeferred="rate" createIfNeeded="true" isNonNegative="true" />
      <output unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of gas in the standard disk."/>
    </property>
    <property>
      <name>abundancesGas</name>
      <type>abundances</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output unitsInSI="massSolar" unitsDescription="Solar masses" unitsQuantity="solMass" comment="Mass of metals in the gas phase of the standard disk."/>
    </property>
    <property>
      <name>angularMomentum</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" createIfNeeded="true" isNonNegative="true" />
      <output unitsInSI="massSolar*megaParsec*kilo" unitsDescription="Msun Mpc km/s" unitsQuantity="solMass Mpc km/s" comment="Angular momentum of the standard disk."/>
    </property>
    <property>
      <name>radius</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="false" />
      <output unitsInSI="megaparsec" unitsDescription="Mpc" unitsQuantity="Mpc" comment="Radial scale length in the standard disk."/>
    </property>
    <property>
      <name>halfMassRadius</name>
      <attributes isSettable="false" isGettable="true" isEvolvable="false" isVirtual="true" />
      <type>double</type>
      <rank>0</rank>
      <getFunction>Node_Component_Disk_Standard_Half_Mass_Radius</getFunction>
    </property>
    <property>
      <name>velocity</name>
      <type>double</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="false" />
      <output unitsInSI="kilo" unitsDescription="km/s" unitsQuantity="km/s" comment="Circular velocity of the standard disk at scale length."/>
    </property>
    <property>
      <name>luminositiesStellar</name>
      <type>stellarLuminosities</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
      <output unitsInSI="luminosityZeroPointAB" unitsDescription="AB-magnitude zero point" unitsQuantity="4.465920e17 W/Hz" comment="Luminosity of disk stars."/>
    </property>
    <property>
      <name>stellarPropertiesHistory</name>
      <type>history</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" />
    </property>
    <property>
      <name>starFormationHistory</name>
      <type>history</type>
      <rank>0</rank>
      <attributes isSettable="true" isGettable="true" isEvolvable="true" isNonNegative="true" />
    </property>
   </properties>
   <bindings>
    <binding method="massDistribution" function="Node_Component_Disk_Standard_Mass_Distribution"/>
    <binding method="massBaryonic"     function="Node_Component_Disk_Standard_Mass_Baryonic"    />
   </bindings>
   <functions>objects/nodes/components/disk/standard/bound_functions.inc</functions>
  </component>
  !!]

  ! Objects used by this component.
  class(darkMatterHaloScaleClass        ), pointer :: darkMatterHaloScale_
  class(stellarPopulationPropertiesClass), pointer :: stellarPopulationProperties_
  class(starFormationHistoryClass       ), pointer :: starFormationHistory_
  class(mergerMassMovementsClass        ), pointer :: mergerMassMovements_
  !$omp threadprivate(darkMatterHaloScale_,stellarPopulationProperties_,starFormationHistory_,mergerMassMovements_)

  ! Internal count of abundances.
  integer                                     :: abundancesCount

  ! Parameters controlling the physical implementation.
  double precision                            :: toleranceAbsoluteMass                    , radiusStructureSolver               , &
       &                                         toleranceRelativeMetallicity             , fractionMassImplausibleNegligible
  logical                                     :: diskNegativeAngularMomentumAllowed       , structureSolverUseCole2000Method    , &
       &                                         inactiveLuminositiesStellar              , postStepZeroNegativeMasses

  ! History of trial radii used to check for oscillations in the solution when solving for the structure of the disk.
  integer                                     :: radiusSolverIteration
  double precision, dimension(2)              :: radiusHistory
  !$omp threadprivate(radiusHistory,radiusSolverIteration)

  ! The largest and smallest angular momentum, in units of that of a circular orbit at the virial radius, considered to be
  ! physically plausible for a disk.
  double precision, parameter                 :: angularMomentumMaximum            =1.0d+1
  double precision, parameter                 :: angularMomentumMinimum            =1.0d-6

  ! Disk structural parameters.
  double precision                            :: ratioAngularMomentumSolverRadius         , diskRadiusSolverFlatVsSphericalFactor
  !$omp threadprivate(ratioAngularMomentumSolverRadius,diskRadiusSolverFlatVsSphericalFactor)

  ! A threadprivate object used to track to which thread events are attached.
  integer :: thread
  !$omp threadprivate(thread)

contains

  !![
  <nodeComponentInitializationTask function="Node_Component_Disk_Standard_Initialize"/>
  !!]
  subroutine Node_Component_Disk_Standard_Initialize(parameters)
    !!{RST
    Initializes the tree node standard disk methods module.
    !!}
    use :: Abundances_Structure             , only : Abundances_Property_Count
    use :: Error                            , only : Error_Report
    use :: Galactic_Component_Truncations   , only : galacticComponentTruncationClass
    use :: Galacticus_Nodes                 , only : defaultDiskComponent            , nodeComponentDiskStandard
    use :: Input_Parameters                 , only : inputParameter                  , inputParameters
    use :: Node_Component_Disk_Standard_Data, only : tidalTruncationID               , truncationGasID
    implicit none
    type (inputParameters                 ), intent(inout) :: parameters
    type (nodeComponentDiskStandard       )                :: diskStandardComponent
    type (inputParameters                 )                :: subParameters
    class(galacticComponentTruncationClass), pointer       :: galacticComponentTruncation__

    if (defaultDiskComponent%standardIsActive()) then
       ! Get number of abundance properties.
       abundancesCount=Abundances_Property_Count()
       ! Bind deferred functions.
       call diskStandardComponent%massGasRateFunction(Node_Component_Disk_Standard_Mass_Gas_Rate)
       ! Find our parameters.
       subParameters=parameters%subParameters('componentDisk')
       ! Find the meta-properties giving the degree of tidal truncation of the disk, and the degree of truncation of its gas, which
       ! exist only if some class (e.g. a tidal or ram pressure mass loss node operator) creates them. These are needed only if
       ! the disk is truncated. They are not registered otherwise since every registered evolvable meta-property adds a variable
       ! to the ODE system of every node, whether or not it is created.
       !![
       <objectBuilder class="galacticComponentTruncation" name="galacticComponentTruncation__" source="subParameters"/>
       <modelConsistent name="disk:galacticComponentTruncation" object="galacticComponentTruncation__" description="the `galacticComponentTruncation` of the standard disk component"/>
       !!]
       if (galacticComponentTruncation__%isActive()) then
          !![
          <addMetaProperty component="disk" name="tidalTruncation" id="tidalTruncationID" isEvolvable="yes"/>
          <addMetaProperty component="disk" name="truncationGas"   id="truncationGasID"   isEvolvable="yes"/>
          !!]
       else
          tidalTruncationID=-1
          truncationGasID  =-1
       end if
       !![
       <objectDestructor name="galacticComponentTruncation__"/>
       !!]
       ! Read parameters controlling the physical implementation.
       !![
       <inputParameter docformat="rst">
         <name>toleranceAbsoluteMass</name>
         <defaultValue>1.0d-6</defaultValue>
         <description>
         The mass tolerance used to judge whether the disk is physically plausible.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>fractionMassImplausibleNegligible</name>
         <defaultValue>1.0d-3</defaultValue>
         <description>
         The fraction of the galaxy mass below which a disk with physically implausible angular momentum is considered negligible.
         Such a disk is excluded from radius solving, but does not prevent the radii of other components from being solved for. A
         disk with implausible angular momentum and a larger mass prevents the radii of all components from being solved for.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>toleranceRelativeMetallicity</name>
         <defaultValue>1.0d-4</defaultValue>
         <description>
         The metallicity tolerance for ODE solution.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>radiusStructureSolver</name>
         <defaultValue>1.0d0</defaultValue>
         <description>
         The radius (in units of the standard scale length) to use in solving for the size of the disk.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>structureSolverUseCole2000Method</name>
         <defaultValue>.false.</defaultValue>
         <description>
         If true, use the method described in :cite:t:`cole_hierarchical_2000` to correct for difference between thin disk and spherical mass distributions when solving for disk radii.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>diskNegativeAngularMomentumAllowed</name>
         <defaultValue>.true.</defaultValue>
         <description>
         Specifies whether or not negative angular momentum is allowed for the disk.
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>inactiveLuminositiesStellar</name>
         <defaultValue>.false.</defaultValue>
         <description>
         Specifies whether or not disk stellar luminosities are inactive properties (i.e. do not appear in any ODE being solved).
         </description>
         <source>subParameters</source>
       </inputParameter>
       <inputParameter docformat="rst">
         <name>postStepZeroNegativeMasses</name>
         <defaultValue>.true.</defaultValue>
         <description>
         If true, negative masses will be zeroed after each ODE step. Note that this can lead to non-conservation of mass.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]
    end if
    return
  end subroutine Node_Component_Disk_Standard_Initialize

  !![
  <nodeComponentThreadInitializationTask function="Node_Component_Disk_Standard_Thread_Initialize"/>
  !!]
  subroutine Node_Component_Disk_Standard_Thread_Initialize(parameters)
    !!{RST
    Initializes the standard disk component module for each thread.
    !!}
    use :: Events_Hooks                     , only : dependencyDirectionAfter    , dependencyRegEx                  , openMPThreadBindingAtLevel     , postEvolveEvent          , &
          &                                          satelliteMergerEvent        , mergerTreeOutputStateAdvanceEvent, diskGasArriveEvent
    use :: Error                            , only : Error_Report
    use :: Galacticus_Nodes                 , only : defaultDiskComponent
    use :: Input_Parameters                 , only : inputParameter              , inputParameters
    use :: Node_Component_Disk_Standard_Data, only : massDistributionStellar_    , massDistributionGas_             , kinematicDistribution_         , kinematicDistributionGas_, &
         &                                           galacticComponentTruncation_, galacticDiskHeating_
    use :: Mass_Distributions               , only : massDistributionCylindrical , kinematicsDistributionLocal      , massDistributionExponentialDisk
    use :: Galactic_Structure_Options       , only : componentTypeDisk           , massTypeStellar                  , massTypeGaseous
    use :: ISO_Varying_String               , only : operator(//)
    implicit none
    type            (inputParameters), intent(inout) :: parameters
    type            (dependencyRegEx), dimension(2)  :: dependencies
    double precision                                 :: massDistributionDiskDensityMoment1     , massDistributionDiskDensityMoment2, &
         &                                              ratioAngularMomentumSolverRadiusDefault
    logical                                          :: surfaceDensityMoment1IsInfinite        , surfaceDensityMoment2IsInfinite
    type            (inputParameters)                :: subParameters

    ! Check if this implementation is selected. If so, initialize the mass distribution.
    if (defaultDiskComponent%standardIsActive()) then
       dependencies(1)=dependencyRegEx(dependencyDirectionAfter,'^remnantStructure:')
       dependencies(2)=dependencyRegEx(dependencyDirectionAfter,'^preAnalysis:'     )
       call satelliteMergerEvent             %attach(thread,satelliteMerger                         ,openMPThreadBindingAtLevel,label='nodeComponentDiskStandard',dependencies=dependencies)
       call postEvolveEvent                  %attach(thread,Node_Component_Disk_Standard_Post_Evolve,openMPThreadBindingAtLevel,label='nodeComponentDiskStandard'                          )
       call mergerTreeOutputStateAdvanceEvent%attach(thread,mergerTreeOutputStateAdvance            ,openMPThreadBindingAtLevel,label='nodeComponentDiskStandard'                          )
       call diskGasArriveEvent               %attach(thread,diskGasArrive                           ,openMPThreadBindingAtLevel,label='nodeComponentDiskStandard'                          )
       ! Find our parameters.
       subParameters=parameters%subParameters('componentDisk')
       !![
       <objectBuilder class="darkMatterHaloScale"                                              name="darkMatterHaloScale_"         source="subParameters"                    />
       <objectBuilder class="stellarPopulationProperties"                                      name="stellarPopulationProperties_" source="subParameters"                    />
       <objectBuilder class="starFormationHistory"                                             name="starFormationHistory_"        source="subParameters"                    />
       <objectBuilder class="mergerMassMovements"                                              name="mergerMassMovements_"         source="subParameters"                    />
       <objectBuilder class="galacticComponentTruncation"                                      name="galacticComponentTruncation_" source="subParameters" threadPrivate="yes"/>
       <objectBuilder class="galacticDiskHeating"                                              name="galacticDiskHeating_"         source="subParameters" threadPrivate="yes"/>
       <objectBuilder class="massDistribution"            parameterName="massDistributionDisk" name="massDistributionStellar_"     source="subParameters" threadPrivate="yes" >
        <default>
         <massDistributionDisk value="exponentialDisk">
          <dimensionless value="true"/>
         </massDistributionDisk>
        </default>
       </objectBuilder>
       !!]
       ! Validate the disk mass distribution.
       select type (massDistributionStellar_)
       class is (massDistributionCylindrical)
          ! The disk mass distribution must have cylindrical symmetry. So, this is acceptable.        
       class default
          call Error_Report('only cylindrically symmetric mass distributions are allowed'//{introspection:location})
       end select
       if (.not.massDistributionStellar_%isDimensionless()) call Error_Report('disk mass distribution must be dimensionless'//{introspection:location})
       ! Truncation and heating of the disk require an exponential disk mass distribution, and heating requires the tidal heating
       ! of satellites.
       if (galacticComponentTruncation_%isActive() .or. galacticDiskHeating_%isActive()) then
          select type (massDistributionStellar_)
          class is (massDistributionExponentialDisk)
             ! An exponential disk can be truncated and heated.
          class default
             call Error_Report('truncation and heating of disks require an exponential disk mass distribution'//{introspection:location})
          end select
       end if
       if (galacticDiskHeating_%isActive()) then
          !![
          <componentPropertyAssert class="satellite" properties="tidalHeatingNormalized" require="gettable"/>
          !!]
       end if
       ! Duplicate the dimensionless mass distribution to use for the gas component, and set component and mass types in both.
       !$omp critical(diskStandardDeepCopy)
       allocate(massDistributionGas_,mold=massDistributionStellar_)
       !![
       <deepCopyReset variables="massDistributionStellar_"/>
       <deepCopy source="massDistributionStellar_" destination="massDistributionGas_"/>
       <deepCopyFinalize variables="massDistributionGas_"/>  
       !!]
       !$omp end critical(diskStandardDeepCopy)
       call massDistributionStellar_%setTypes(componentTypeDisk,massTypeStellar)
       call massDistributionGas_    %setTypes(componentTypeDisk,massTypeGaseous)
       ! Construct the kinematic distribution.
       allocate(kinematicDistribution_)
       !![
       <referenceConstruct object="kinematicDistribution_" constructor="kinematicsDistributionLocal(alpha=1.0d0/sqrt(2.0d0))"/>
       <objectBuilder class="kinematicsDistribution" parameterName="kinematicsDistributionInterstellarMedium" name="kinematicDistributionGas_" source="parameters" threadPrivate="yes">
        <default>
         <kinematicsDistributionInterstellarMedium value="effectiveSoundSpeed"/>
        </default>
       </objectBuilder>
       !!]
       ! Compute the specific angular momentum of the disk at this structure solver radius in units of the mean specific angular
       ! momentum of the disk assuming a flat rotation curve.
       !! Determine the specific angular momentum at the size solver radius in units of the mean specific angular
       !! momentum of the disk. This is equal to the ratio of the 1st to 2nd radial moments of the surface density
       !! distribution (assuming a flat rotation curve).
       massDistributionDiskDensityMoment1=massDistributionStellar_%surfaceDensityRadialMoment(1.0d0,isInfinite=surfaceDensityMoment1IsInfinite)
       massDistributionDiskDensityMoment2=massDistributionStellar_%surfaceDensityRadialMoment(2.0d0,isInfinite=surfaceDensityMoment2IsInfinite)
       if (surfaceDensityMoment1IsInfinite.or.surfaceDensityMoment2IsInfinite) then
          ! One or both of the moments are infinite. Simply assume a value of 0.5 as a default.
          ratioAngularMomentumSolverRadiusDefault=+0.5d0
       else
          ratioAngularMomentumSolverRadiusDefault=+radiusStructureSolver                &
               &                                  /(                                    &
               &                                    +massDistributionDiskDensityMoment2 &
               &                                    /massDistributionDiskDensityMoment1 &
               &                                   )
       end if
       !$omp critical (diskStandardInitializeAngularMomentum)
       !![
       <inputParameter docformat="rst">
         <name>ratioAngularMomentumSolverRadius</name>
         <defaultSource>
         (Assuming a flat rotation curve this ratio is :math:`I_1/I_2` where :math:`I_n=\int_0^\infty \Sigma(R) R^n \mathrm{d}R`, where :math:`\Sigma(R)` is the disk surface density profile, unless either :math:`I_1` or :math:`I_2` is infinite, in which case a default of :math:`1/2` is used instead. For a fully self-gravitating, razor-thin exponential disk a ratio of :math:`0.6679` would be found instead.)
         </defaultSource>
         <defaultValue>ratioAngularMomentumSolverRadiusDefault</defaultValue>
         <description>
         The assumed ratio of the specific angular momentum at the structure solver radius to the mean specific angular momentum of the standard disk component.
         </description>
         <source>subParameters</source>
       </inputParameter>
       !!]
       !$omp end critical (diskStandardInitializeAngularMomentum)
       ! If necessary, compute the specific angular momentum correction factor to account for the difference between rotation
       ! curves for thin disk and a spherical mass distribution.
       if (structureSolverUseCole2000Method) then
          diskRadiusSolverFlatVsSphericalFactor=                                          &
               & +massDistributionStellar_%rotationCurve       (radiusStructureSolver)**2 &
               & *                                              radiusStructureSolver     &
               & -massDistributionStellar_%massEnclosedBySphere(radiusStructureSolver)
       end if
    end if
    return
  end subroutine Node_Component_Disk_Standard_Thread_Initialize

  !![
  <nodeComponentThreadUninitializationTask function="Node_Component_Disk_Standard_Thread_Uninitialize"/>
  !!]
  subroutine Node_Component_Disk_Standard_Thread_Uninitialize()
    !!{RST
    Uninitializes the standard disk component module for each thread.
    !!}
    use :: Events_Hooks                     , only : postEvolveEvent         , satelliteMergerEvent        , mergerTreeOutputStateAdvanceEvent, diskGasArriveEvent
    use :: Galacticus_Nodes                 , only : defaultDiskComponent
    use :: Node_Component_Disk_Standard_Data, only : massDistributionStellar_, massDistributionGas_        , kinematicDistribution_           , scalerStellarPool   , &
         &                                           scalerGasPool           , kinematicDistributionGas_   , galacticComponentTruncation_     , galacticDiskHeating_
    implicit none

    if (defaultDiskComponent%standardIsActive()) then
       if (satelliteMergerEvent             %isAttached(thread,satelliteMerger                         )) call satelliteMergerEvent             %detach(thread,satelliteMerger                         )
       if (postEvolveEvent                  %isAttached(thread,Node_Component_Disk_Standard_Post_Evolve)) call postEvolveEvent                  %detach(thread,Node_Component_Disk_Standard_Post_Evolve)
       if (mergerTreeOutputStateAdvanceEvent%isAttached(thread,mergerTreeOutputStateAdvance            )) call mergerTreeOutputStateAdvanceEvent%detach(thread,mergerTreeOutputStateAdvance            )
       if (diskGasArriveEvent               %isAttached(thread,diskGasArrive                           )) call diskGasArriveEvent               %detach(thread,diskGasArrive                           )
       ! Release the pooled scaler mass distributions before the dimensionless distributions they wrap.
       call scalerStellarPool%destroy()
       call scalerGasPool    %destroy()
       !![
       <objectDestructor name="darkMatterHaloScale_"        />
       <objectDestructor name="stellarPopulationProperties_"/>
       <objectDestructor name="starFormationHistory_"       />
       <objectDestructor name="mergerMassMovements_"        />
       <objectDestructor name="galacticComponentTruncation_"/>
       <objectDestructor name="galacticDiskHeating_"        />
       <objectDestructor name="massDistributionStellar_"    />
       <objectDestructor name="massDistributionGas_"        />
       <objectDestructor name="kinematicDistribution_"      />
       <objectDestructor name="kinematicDistributionGas_"   />
       !!]
    end if
    return
  end subroutine Node_Component_Disk_Standard_Thread_Uninitialize

  !![
  <preEvolveTask function="Node_Component_Disk_Standard_Pre_Evolve"/>
  !!]
  subroutine Node_Component_Disk_Standard_Pre_Evolve(node)
    !!{RST
    Ensure the disk has been initialized.
    !!}
    use :: Galacticus_Nodes, only : defaultDiskComponent, nodeComponentDisk, nodeComponentDiskStandard, treeNode
    implicit none
    type (treeNode         ), intent(inout), pointer :: node
    class(nodeComponentDisk)               , pointer :: disk

    ! Check if we are the default method.
    if (.not.defaultDiskComponent%standardIsActive()) return
    ! Get the disk component.
    disk => node%disk()
    ! Check if an standard disk component exists.
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! Initialize the disk
       call Node_Component_Disk_Standard_Create(node)
    end select
    return
  end subroutine Node_Component_Disk_Standard_Pre_Evolve

  !![
  <postStepTask function="Node_Component_Disk_Standard_Post_Step"/>
  !!]
  subroutine Node_Component_Disk_Standard_Post_Step(node,status)
    !!{RST
    Trim histories attached to the disk.
    !!}
    use :: Abundances_Structure          , only : abs                 , zeroAbundances
    use :: Display                       , only : displayMessage      , verbosityLevelWarn
    use :: Error                         , only : Error_Report
    use :: Galacticus_Nodes              , only : defaultDiskComponent, nodeComponentDisk  , nodeComponentDiskStandard, nodeComponentSpin, &
          &                                       treeNode            , nodeComponentBasic
    use :: Histories                     , only : history
    use :: Interface_GSL                 , only : GSL_Success         , GSL_Continue
    use :: ISO_Varying_String            , only : assignment(=)       , operator(//)       , varying_string
    use :: Stellar_Luminosities_Structure, only : abs                 , stellarLuminosities
    use :: String_Handling               , only : operator(//)
    implicit none
    type            (treeNode           ), intent(inout), pointer :: node
    integer                              , intent(inout)          :: status
    class           (nodeComponentDisk  )               , pointer :: disk
    class           (nodeComponentBasic )               , pointer :: basic
    class           (nodeComponentSpin  )               , pointer :: spin
    double precision                     , parameter              :: angularMomentumTolerance=1.0d-2
    double precision                     , save                   :: fractionalErrorMaximum  =0.0d+0
    double precision                                              :: massDisk                       , fractionalError, &
         &                                                           specificAngularMomentum
    character       (len=20             )                         :: valueString
    type            (varying_string     ), save                   :: message
    !$omp threadprivate(message)
    type            (stellarLuminosities), save                   :: luminositiesStellar
    !$omp threadprivate(luminositiesStellar)
    type            (history            ), save                   :: historyStellar
    !$omp threadprivate(historyStellar)
    
    ! Return immediately if this class is not in use or if masses are not to be zeroed.
    if (.not.defaultDiskComponent%standardIsActive().or..not.postStepZeroNegativeMasses) return
    ! Get the disk component.
    disk => node%disk()
    ! Check if an standard disk component exists.
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! Note that "status" is not set to failure as these changes in state of the disk should not change any calculation of
       ! differential evolution rates as a negative gas/stellar mass was unphysical anyway.
       !
       ! Trap negative gas masses.
       if (disk%massGas() < 0.0d0) then
          ! Check if this exceeds the maximum previously recorded error.
          fractionalError=   abs(disk%massGas    ()) &
               &          /(                         &
               &             abs(disk%massGas    ()) &
               &            +abs(disk%massStellar()) &
               &           )
          !$omp critical (Standard_Disk_Post_Evolve_Check)
          if (fractionalError > fractionalErrorMaximum) then
             ! Report a warning.
             message='Warning: disk has negative gas mass (fractional error exceeds any previously reported):'//char(10)
             message=message//'  Node index        = '//node%index() //char(10)
             write (valueString,'(e12.6)') disk%massGas    ()
             message=message//'  Disk gas mass     = '//trim(valueString)//char(10)
             write (valueString,'(e12.6)') disk%massStellar()
             message=message//'  Disk stellar mass = '//trim(valueString)//char(10)
             write (valueString,'(e12.6)') fractionalError
             message=message//'  Error measure     = '//trim(valueString)//char(10)
             if (fractionalErrorMaximum == 0.0d0) then
                ! This is the first time this warning has been issued, so give some extra information.
                message=message//'  Gas mass will be reset to zero (in future cases also).'//char(10)
                message=message//'  Future cases will be reported only when they exceed the previous maximum error measure.'//char(10)
                message=message//'  Negative masses are due to numerically inaccuracy in the ODE solutions.'//char(10)
                message=message//'  If significant, consider using a higher tolerance in the ODE solver.'
             end if
             call displayMessage(message,verbosityLevelWarn)
             ! Store the new maximum fractional error.
             fractionalErrorMaximum=fractionalError
          end if
          !$omp end critical (Standard_Disk_Post_Evolve_Check)
          ! Get the specific angular momentum of the disk material
          massDisk= disk%massGas    () &
               &   +disk%massStellar()
          if (massDisk == 0.0d0) then
             specificAngularMomentum=0.0d0
             call disk%        massStellarSet(                  0.0d0)
             call disk%  abundancesStellarSet(         zeroAbundances)
             historyStellar=disk%starFormationHistory    ()
             call historyStellar%reset()
             call disk         %starFormationHistorySet     (historyStellar)
             historyStellar=disk%stellarPropertiesHistory()
             call historyStellar%reset()
             call disk          %stellarPropertiesHistorySet(historyStellar)
             ! We need to reset the stellar luminosities to zero. We can't simply use the "zeroStellarLuminosities" instance since
             ! our luminosities may have been truncated. If we were to use "zeroStellarLuminosities" then the number of stellar
             ! luminosities associated with the disk would change - but we are in the middle of differential evolution here and we
             ! cannot change the number of evolvable properties as doing so will lead to invalid memory accesses during
             ! deserialization of properties from the ODE solver.
             call luminositiesStellar%destroy()
             luminositiesStellar=disk%luminositiesStellar()
             call luminositiesStellar%reset()
             call disk%luminositiesStellarSet(luminositiesStellar)
          else
             specificAngularMomentum=disk%angularMomentum()/massDisk
             if (specificAngularMomentum < 0.0d0) specificAngularMomentum=disk%radius()*disk%velocity()
          end if
          ! Reset the gas, abundances and angular momentum of the disk.
          call disk%        massGasSet(                                     0.0d0)
          call disk%  abundancesGasSet(                            zeroAbundances)
          call disk%angularMomentumSet(specificAngularMomentum*disk%massStellar())
          ! Indicate that ODE evolution should continue after this state change.
          if (status == GSL_Success) status=GSL_Continue
       end if
       ! Trap negative stellar masses.
       if (disk%massStellar() < 0.0d0) then
          ! Check if this exceeds the maximum previously recorded error.
          fractionalError=   abs(disk%massStellar()) &
               &          /(                         &
               &             abs(disk%massGas    ()) &
               &            +abs(disk%massStellar()) &
               &           )
          !$omp critical (Standard_Disk_Post_Evolve_Check)
          if (fractionalError > fractionalErrorMaximum) then
             ! Report a warning.
             message='Warning: disk has negative stellar mass (fractional error exceeds any previously reported):'//char(10)
             message=message//'  Node index        = '//node%index() //char(10)
             write (valueString,'(e12.6)') disk%massGas    ()
             message=message//'  Disk gas mass     = '//trim(valueString)//char(10)
             write (valueString,'(e12.6)') disk%massStellar()
             message=message//'  Disk stellar mass = '//trim(valueString)//char(10)
             write (valueString,'(e12.6)') fractionalError
             message=message//'  Error measure     = '//trim(valueString)//char(10)
             if (fractionalErrorMaximum == 0.0d0) then
                ! This is the first time this warning has been issued, so give some extra information.
                message=message//'  Stellar mass will be reset to zero (in future cases also).'//char(10)
                message=message//'  Future cases will be reported only when they exceed the previous maximum error measure.'//char(10)
                message=message//'  Negative masses are due to numerically inaccuracy in the ODE solutions.'//char(10)
                message=message//'  If significant, consider using a higher tolerance in the ODE solver.'
             end if
             call displayMessage(message,verbosityLevelWarn)
             ! Store the new maximum fractional error.
             fractionalErrorMaximum=fractionalError
          end if
          !$omp end critical (Standard_Disk_Post_Evolve_Check)
          ! Get the specific angular momentum of the disk material
          massDisk= disk%massGas    () &
               &   +disk%massStellar()
          if (massDisk == 0.0d0) then
             specificAngularMomentum=0.0d0
             call disk%      massGasSet(         0.0d0)
             call disk%abundancesGasSet(zeroAbundances)
          else
             specificAngularMomentum=disk%angularMomentum()/massDisk
             if (specificAngularMomentum < 0.0d0) specificAngularMomentum=disk%radius()*disk%velocity()
          end if
          ! Reset the stellar mass, abundances and angular momentum of the disk.
          call disk%      massStellarSet(                                 0.0d0)
          call disk%abundancesStellarSet(                        zeroAbundances)
          call disk%  angularMomentumSet(specificAngularMomentum*disk%massGas())
          historyStellar=disk%starFormationHistory    ()
          call historyStellar%reset()
          call disk         %starFormationHistorySet     (historyStellar)
          historyStellar=disk%stellarPropertiesHistory()
          call historyStellar%reset()
          call disk          %stellarPropertiesHistorySet(historyStellar)
          ! Indicate that ODE evolution should continue after this state change.
          if (status == GSL_Success) status=GSL_Continue
       end if
       ! Trap negative angular momentum.
       if (disk%angularMomentum() < 0.0d0) then
          spin  => node%spin ()
          basic => node%basic()
          if      (                           &
               &     disk  %massStellar    () &
               &    +disk  %massGas        () &
               &   <=                         &
               &     0.0d0                    &
               &  ) then
             call disk%angularMomentumSet(0.0d0)
          else if (.not.diskNegativeAngularMomentumAllowed) then
             if  (                                &
                  &    abs(disk%angularMomentum())&
                  &   /(                          &
                  &        disk%massStellar    () &
                  &     +  disk%massGas        () &
                  &    )                          &
                  &  <                            &
                  &    angularMomentumTolerance   &
                  &   *spin    %angularMomentum() &
                  &   /basic   %mass           () &
                  & ) then
                call disk%angularMomentumSet(0.0d0)
             else
                message='negative angular momentum in disk with positive mass'
                write (valueString,'(e12.6)') disk  %angularMomentum()
                message=message//char(10)//' -> angular momentum       = '//trim(valueString)
                write (valueString,'(e12.6)') disk  %massStellar    ()
                message=message//char(10)//' -> stellar mass           = '//trim(valueString)
                write (valueString,'(e12.6)') disk  %massGas        ()
                message=message//char(10)//' -> gas mass               = '//trim(valueString)
                write (valueString,'(e12.6)') +spin %angularMomentum() &
                     &                        /basic%mass           ()
                message=message//char(10)//' -> angular momentum scale = '//trim(valueString)
                call Error_Report(message//{introspection:location})
             end if
          end if
          ! Indicate that ODE evolution should continue after this state change.
          if (status == GSL_Success) status=GSL_Continue
       end if
    end select
    return
  end subroutine Node_Component_Disk_Standard_Post_Step

  subroutine Node_Component_Disk_Standard_Create(node)
    !!{RST
    Create properties in an standard disk component.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentBasic, nodeComponentDisk, nodeComponentSpheroid, treeNode
    use :: Histories       , only : history
    implicit none
    type   (treeNode             ), intent(inout), target  :: node
    class  (nodeComponentDisk    )               , pointer :: disk
    class  (nodeComponentSpheroid)               , pointer :: spheroid
    class  (nodeComponentBasic   )               , pointer :: basic
    type   (history              )                         :: historyStarFormation        , stellarPropertiesHistory      , &
         &                                                    spheroidStarFormationHistory
    logical                                                :: createStarFormationHistory  , createStellarPropertiesHistory
    double precision                                       :: timeBegin

    ! Get the disk component.
    disk => node%disk()
    ! Exit if already initialized.
    if (disk%isInitialized()) return
    ! Determine which histories must be created.
    historyStarFormation          =disk%starFormationHistory            ()
    createStarFormationHistory    =.not.             historyStarFormation    %exists ()
    call                                             historyStarFormation    %destroy()
    stellarPropertiesHistory      =disk%stellarPropertiesHistory        ()
    createStellarPropertiesHistory=.not.             stellarPropertiesHistory%exists ()
    call                                             stellarPropertiesHistory%destroy()
    ! Set the fraction of mass retained.
    call disk%fractionMassRetainedSet(1.0d0)
    ! Create the stellar properties history.
    if (createStellarPropertiesHistory) then
       ! Create the stellar properties history.
       call stellarPopulationProperties_%historyCreate(node,stellarPropertiesHistory)
       call disk%stellarPropertiesHistorySet(stellarPropertiesHistory)
    end if
    ! Create the star formation history.
    if (createStarFormationHistory    ) then
       spheroid => node%spheroid()
       spheroidStarFormationHistory=spheroid%starFormationHistory()
       if (spheroidStarFormationHistory%exists()) then
          timeBegin=  spheroidStarFormationHistory%time(1)
       else
          basic    => node %basic()
          timeBegin=  basic%time ()
       end if
       call starFormationHistory_%create                 (node,historyStarFormation,timeBegin)
       call disk                 %starFormationHistorySet(     historyStarFormation          )
    end if
    ! Record that the disk has been initialized.
    call disk%isInitializedSet(.true.)
    return
  end subroutine Node_Component_Disk_Standard_Create

  !![
  <scaleSetTask function="Node_Component_Disk_Standard_Scale_Set"/>
  !!]
  subroutine Node_Component_Disk_Standard_Scale_Set(node)
    !!{RST
    Set scales for properties of ``node``.
    !!}
    use :: Abundances_Structure          , only : abs                 , abundances       , max                      , operator(*)            , &
          &                                       unitAbundances
    use :: Galacticus_Nodes              , only : defaultDiskComponent, nodeComponentDisk, nodeComponentDiskStandard, nodeComponentSpheroid  , &
          &                                       treeNode
    use :: Histories                     , only : history
    use :: Stellar_Luminosities_Structure, only : abs                 , max              , stellarLuminosities      , unitStellarLuminosities
    implicit none
    type            (treeNode                        ), intent(inout), pointer :: node
    class           (nodeComponentDisk               )               , pointer :: disk
    class           (nodeComponentSpheroid           )               , pointer :: spheroid
    double precision                                  , parameter              :: massMinimum                   =1.0d+0
    double precision                                  , parameter              :: angularMomentumMinimum        =1.0d-1
    double precision                                  , parameter              :: fractionTolerance             =1.0d-4
    double precision                                  , parameter              :: luminosityMinimum             =1.0d+0
    double precision                                                           :: angularMomentum                      , mass
    type            (history                         )                         :: stellarPopulationHistoryScales
    type            (stellarLuminosities             )                         :: stellarLuminositiesScale
    type            (abundances                      )                         :: abundancesScale

    ! Check if we are the default method.
    if (.not.defaultDiskComponent%standardIsActive()) return
    ! Get the disk component.
    disk => node%disk()
    ! Check if an standard disk component exists.
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! Get spheroid component.
       spheroid => node%spheroid()
       ! Set scale for angular momentum.
       angularMomentum=+abs(disk    %angularMomentum()) &
            &          +abs(spheroid%angularMomentum())
       call disk%angularMomentumScale(max(angularMomentum,angularMomentumMinimum))
       ! Set scale for masses.
       !! The scale here (and for other quantities below) combines the mass of disk and spheroid. This avoids attempts to solve
       !! tiny disks to high precision in massive spheroidal galaxies.
       mass           =max(                                                      &
            &              +abs(disk%massGas    ())+abs(spheroid%massGas    ())  &
            &              +abs(disk%massStellar())+abs(spheroid%massStellar()), &
            &              +massMinimum                                          &
            &             )
       call disk%massGasScale          (mass)
       call disk%massStellarScale      (mass)
       call disk%massStellarFormedScale(mass)
       ! Set the scale for the retained stellar mass fraction.
       call disk%fractionMassRetainedScale(fractionTolerance*disk%fractionMassRetained())
       ! Set scales for abundances if necessary.
       if (abundancesCount > 0) then
          ! Set scale for abundances.
          abundancesScale=+max(                                     &
               &               +abs(+disk    %abundancesGas    ())  &
               &               +abs(+disk    %abundancesStellar())  &
               &               +abs(+spheroid%abundancesGas    ())  &
               &               +abs(+spheroid%abundancesStellar()), &
               &               +max(                                &
               &                    +mass                           &
               &                    *toleranceRelativeMetallicity , &
               &                    +massMinimum                    &
               &                   )                                &
               &                    *unitAbundances                 &
               &              )
          ! Set scale for gas abundances.
          call disk%abundancesGasScale    (abundancesScale)
          ! Set scale for stellar abundances.
          call disk%abundancesStellarScale(abundancesScale)
       end if
       ! Set scale for stellar luminosities.
       stellarLuminositiesScale=max(                                      &
            &                       +abs(disk    %luminositiesStellar())  &
            &                       +abs(spheroid%luminositiesStellar()), &
            &                           +unitStellarLuminosities          &
            &                           *luminosityMinimum                &
            &                      )
       call stellarLuminositiesScale%truncate                (disk                    %luminositiesStellar())
       call disk                    %luminositiesStellarScale(stellarLuminositiesScale                      )
       ! Set scales for stellar population properties and star formation histories.
       stellarPopulationHistoryScales=disk%stellarPropertiesHistory()
       call stellarPopulationProperties_%scales (disk%massStellar(),disk%abundancesStellar(),stellarPopulationHistoryScales)
       call disk%stellarPropertiesHistoryScale  (                                            stellarPopulationHistoryScales)
       call stellarPopulationHistoryScales%destroy()
       stellarPopulationHistoryScales=disk%starFormationHistory()
       call starFormationHistory_%scales        (stellarPopulationHistoryScales,node,disk%massStellar(),disk%massGas(),disk%abundancesStellar())
       call disk%starFormationHistoryScale      (stellarPopulationHistoryScales                                                 )
       call stellarPopulationHistoryScales%destroy()
    end select
    return
  end subroutine Node_Component_Disk_Standard_Scale_Set

  !![
  <inactiveSetTask function="Node_Component_Disk_Standard_Inactive"/>
  !!]
  subroutine Node_Component_Disk_Standard_Inactive(node)
    !!{RST
    Set Jacobian zero status for properties of ``node``.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, nodeComponentDiskStandard, treeNode
    implicit none
    type (treeNode         ), intent(inout), pointer :: node
    class(nodeComponentDisk)               , pointer :: disk

    ! Get the disk component.
    disk => node%disk()
    ! Check if an standard disk component exists.
    select type (disk)
    class is (nodeComponentDiskStandard)
       if (inactiveLuminositiesStellar) call disk%luminositiesStellarInactive()
    end select
    return
  end subroutine Node_Component_Disk_Standard_Inactive

  subroutine satelliteMerger(self,node)
    !!{RST
    Transfer any standard disk associated with ``node`` to its host halo.
    !!}
    use :: Abundances_Structure            , only : zeroAbundances
    use :: Error                           , only : Error_Report
    use :: Galacticus_Nodes                , only : nodeComponentDisk      , nodeComponentDiskStandard, nodeComponentSpheroid           , treeNode
    use :: Histories                       , only : history
    use :: Display                         , only : displayGreen           , displayReset
    use :: ISO_Varying_String              , only : operator(//)
    use :: Satellite_Merging_Mass_Movements, only : destinationMergerDisk  , destinationMergerSpheroid, enumerationDestinationMergerType, enumerationDestinationMergerDecode
    use :: Stellar_Luminosities_Structure  , only : zeroStellarLuminosities
    use :: Kind_NUmbers                    , only : kind_int8
    implicit none
    class           (*                               ), intent(inout) :: self
    type            (treeNode                        ), intent(inout) :: node
    class           (nodeComponentDisk               ), pointer       :: diskHost               , disk
    class           (nodeComponentSpheroid           ), pointer       :: spheroidHost           , spheroid
    type            (treeNode                        ), pointer       :: nodeHost
    type            (history                         )                :: historyHost            , historyNode
    double precision                                                  :: specificAngularMomentum
    type            (enumerationDestinationMergerType)                :: destinationGasSatellite, destinationGasHost       , &
         &                                                               destinationStarsHost   , destinationStarsSatellite
    logical                                                           :: mergerIsMajor
    !$GLC attributes unused :: self

    ! Check that the disk is of the standard class.
    disk => node%disk()
    select type (disk)
    class is (nodeComponentDiskStandard)
       spheroid => node    %spheroid  (                 )
       ! Find the node to merge with.
       nodeHost => node    %mergesWith(                 )
       diskHost => nodeHost%disk      (autoCreate=.true.)
       ! Get specific angular momentum of the disk material.
       if (                                               disk%massGas()+disk%massStellar() > 0.0d0) then
          specificAngularMomentum=disk%angularMomentum()/(disk%massGas()+disk%massStellar())
       else
          specificAngularMomentum=0.0d0
       end if
       ! Get mass movement descriptors.
       call mergerMassMovements_%get(node,destinationGasSatellite,destinationStarsSatellite,destinationGasHost,destinationStarsHost,mergerIsMajor)
       ! Get the host spheroid component if needed (creating it if needed).
       if     (                                                              &
            &   destinationGasSatellite  %ID == destinationMergerSpheroid%ID &
            &  .or.                                                          &
            &   destinationStarsSatellite%ID == destinationMergerSpheroid%ID &
            & ) spheroidHost => nodeHost%spheroid(autoCreate=.true.)
       ! Move the gas component of the standard disk to the host.
       select case (destinationGasSatellite%ID)
       case (destinationMergerDisk%ID)
          ! If the gas of the host disk is truncated, the arriving gas (assumed to have the untruncated distribution) reduces its
          ! truncation, such that its untruncated mass, M/f, grows by the mass of the arriving gas.
          call Node_Component_Disk_Gas_Arrive(diskHost,disk%massGas())
          call diskHost    %massGasSet            (                                                                     &
               &                                             diskHost    %massGas            ()                         &
               &                                            +disk        %massGas            ()                         &
               &                                           )
          call diskHost    %abundancesGasSet      (                                                                     &
               &                                             diskHost    %abundancesGas      ()                         &
               &                                            +disk        %abundancesGas      ()                         &
               &                                           )
          call diskHost    %angularMomentumSet    (                                                                     &
               &                                             diskHost    %angularMomentum    ()                         &
               &                                            +disk        %massGas            ()*specificAngularMomentum &
               &                                           )
       case (destinationMergerSpheroid%ID)
          call spheroidHost%massGasSet            (                                                                     &
               &                                             spheroidHost%massGas            ()                         &
               &                                            +disk        %massGas            ()                         &
               &                                           )
          call spheroidHost%abundancesGasSet      (                                                                     &
               &                                             spheroidHost%abundancesGas      ()                         &
               &                                            +disk        %abundancesGas      ()                         &
               &                                           )
       case default
          call Error_Report(                                                                                                                                           &
               &            'the `'//enumerationDestinationMergerDecode(destinationGasSatellite,includePrefix=.false.)//'` destination of [destinationGasSatellite]'// &
               &            ' is not supported by the `standard` disk component'                                                                          //char(10)// &
               &            displayGreen()//'   HELP:'//displayReset()//' check the destinations set by the [mergerMassMovements] class'                            // &
               &            {introspection:location}                                                                                                                   &
               &           )
       end select
       call disk%      massGasSet(         0.0d0)
       call disk%abundancesGasSet(zeroAbundances)
       ! Move the stellar component of the standard disk to the host.
       select case (destinationStarsSatellite%ID)
       case (destinationMergerDisk%ID)
          call diskHost    %massStellarSet        (                                                                     &
               &                                             diskHost    %massStellar        ()                         &
               &                                            +disk        %massStellar        ()                         &
               &                                           )
          call diskHost    %abundancesStellarSet  (                                                                     &
               &                                             diskHost    %abundancesStellar  ()                         &
               &                                            +disk        %abundancesStellar  ()                         &
               &                                           )
          call diskHost    %luminositiesStellarSet(                                                                     &
               &                                             diskHost    %luminositiesStellar()                         &
               &                                            +disk        %luminositiesStellar()                         &
               &                                           )
          call diskHost    %angularMomentumSet    (                                                                     &
               &                                             diskHost    %angularMomentum    ()                         &
               &                                            +disk        %massStellar        ()*specificAngularMomentum &
               &                                           )
          ! Also add stellar properties histories.
          historyNode=disk    %stellarPropertiesHistory()
          historyHost=diskHost%stellarPropertiesHistory()
          call historyHost%interpolatedIncrement      (historyNode)
          call historyNode%reset                      (           )
          call diskHost   %stellarPropertiesHistorySet(historyHost)
          call disk       %stellarPropertiesHistorySet(historyNode)
          ! Also add star formation histories.
          historyNode=disk    %starFormationHistory    ()
          historyHost=diskHost%starFormationHistory    ()
          call starFormationHistory_%move                   (nodeHost,node,historyHost,historyNode)
          call diskHost             %starFormationHistorySet(              historyHost            )
          call disk                 %starFormationHistorySet(                          historyNode)
          call historyNode          %destroy                (                                     )
          call historyHost          %destroy                (                                     )
       case (destinationMergerSpheroid%ID)
          call spheroidHost%massStellarSet        (                                                                     &
               &                                             spheroidHost%massStellar        ()                         &
               &                                            +disk        %massStellar        ()                         &
               &                                           )
          call spheroidHost%abundancesStellarSet  (                                                                     &
               &                                             spheroidHost%abundancesStellar  ()                         &
               &                                            +disk        %abundancesStellar  ()                         &
               &                                            )
          call spheroidHost%luminositiesStellarSet(                                                                     &
               &                                             spheroidHost%luminositiesStellar()                         &
               &                                            +disk        %luminositiesStellar()                         &
               &                                           )
          ! Also add stellar properties histories.
          historyNode=disk        %stellarPropertiesHistory()
          historyHost=spheroidHost%stellarPropertiesHistory()
          call historyHost %interpolatedIncrement      (historyNode)
          call historyNode %reset                      (           )
          call spheroidHost%stellarPropertiesHistorySet(historyHost)
          call disk        %stellarPropertiesHistorySet(historyNode)
          ! Also add star formation histories.
          historyNode=disk        %starFormationHistory    ()
          historyHost=spheroidHost%starFormationHistory    ()
          call starFormationHistory_%move                   (nodeHost,node,historyHost,historyNode)
          call spheroidHost         %starFormationHistorySet(              historyHost            )
          call disk                 %starFormationHistorySet(                          historyNode)
          call historyNode          %destroy                (                                     )
          call historyHost          %destroy                (                                     )
       case default
          call Error_Report(                                                                                                                                               &
               &            'the `'//enumerationDestinationMergerDecode(destinationStarsSatellite,includePrefix=.false.)//'` destination of [destinationStarsSatellite]'// &
               &            ' is not supported by the `standard` disk component'                                                                              //char(10)// &
               &            displayGreen()//'   HELP:'//displayReset()//' check the destinations set by the [mergerMassMovements] class'                                // &
               &            {introspection:location}                                                                                                                       &
               &           )
       end select
       call disk%        massStellarSet(                  0.0d0)
       call disk%  abundancesStellarSet(         zeroAbundances)
       call disk%luminositiesStellarSet(zeroStellarLuminosities)
       call disk%    angularMomentumSet(                  0.0d0)
    end select
    return
  end subroutine satelliteMerger

  !![
  <radiusSolverPlausibility function="Node_Component_Disk_Standard_Radius_Solver_Plausibility" after="Node_Component_Basic_Standard_Plausibility"/>
  !!]
  subroutine Node_Component_Disk_Standard_Radius_Solver_Plausibility(node)
    !!{RST
    Determines whether the disk is physically plausible for radius solving tasks. Require that it have non-zero mass and angular
    momentum. A disk with implausible angular momentum, but with a mass that is a negligible fraction of the galaxy mass, does not
    render the node implausible - instead it is excluded from radius solving.
    !!}
    use :: Galacticus_Nodes               , only : defaultDiskComponent                                      , treeNode
    use :: Node_Components_Galactic_Shared, only : Node_Component_Disk_Standard_Plausibility_Angular_Momentum, plausibilityAngularMomentumImplausible
    implicit none
    type(treeNode), intent(inout) :: node

    ! Return immediately if our method is not selected.
    if     (                                                &
         &  .not.                                           &
         &   (                                              &
         &     defaultDiskComponent%standardIsActive     () &
         &    .and.                                         &
         &     node                %isPhysicallyPlausible   &
         &    .and.                                         &
         &     node                %isSolvable              &
         &   )                                              &
         & ) return

    ! Determine the plausibility of the current disk. Ignore disks with angular momenta greatly exceeding that which would be
    ! expected if they had a radius comparable to the virial radius of their halo (or greatly less than this), unless their mass is
    ! negligible.
    if     (                                                                                                                                                                       &
         &   Node_Component_Disk_Standard_Plausibility_Angular_Momentum(node,darkMatterHaloScale_,angularMomentumMinimum,angularMomentumMaximum,fractionMassImplausibleNegligible) &
         &  ==                                                                                                                                                                     &
         &   plausibilityAngularMomentumImplausible                                                                                                                                &
         & ) node%isPhysicallyPlausible=.false.

    ! Reset the record of trial radii - negative values indicate that the entries have not yet been set to physically meaningful
    ! values.
    radiusHistory        =-1.0d0
    radiusSolverIteration= 0
    return
  end subroutine Node_Component_Disk_Standard_Radius_Solver_Plausibility

  double precision function Node_Component_Disk_Standard_Radius_Solve(node)
    !!{RST
    Return the radius of the standard disk used in structure solvers.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, treeNode
    implicit none
    type (treeNode         ), intent(inout) :: node
    class(nodeComponentDisk), pointer       :: disk

    disk => node%disk()
    Node_Component_Disk_Standard_Radius_Solve=+disk%radius                                   (    ) &
         &                                    *radiusStructureSolver                                &
         &                                    *Node_Component_Disk_Standard_Truncation_Factor(disk)
    return
  end function Node_Component_Disk_Standard_Radius_Solve

  subroutine Node_Component_Disk_Standard_Radius_Solve_Set(node,radius)
    !!{RST
    Set the radius of the standard disk used in structure solvers.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, treeNode
    implicit none
    type            (treeNode         ), intent(inout) :: node
    double precision                   , intent(in   ) :: radius
    class           (nodeComponentDisk), pointer       :: disk

    disk => node%disk()
    call disk%radiusSet(max(radius,0.0d0)/radiusStructureSolver/Node_Component_Disk_Standard_Truncation_Factor(disk))
    return
  end subroutine Node_Component_Disk_Standard_Radius_Solve_Set

  double precision function Node_Component_Disk_Standard_Velocity(node)
    !!{RST
    Return the circular velocity of the standard disk.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, treeNode
    implicit none
    type (treeNode         ), intent(inout) :: node
    class(nodeComponentDisk), pointer       :: disk

    disk => node%disk()
    Node_Component_Disk_Standard_Velocity=disk%velocity()
    return
  end function Node_Component_Disk_Standard_Velocity

  subroutine Node_Component_Disk_Standard_Velocity_Set(node,velocity)
    !!{RST
    Set the circular velocity of the standard disk.
    !!}
    use :: Galacticus_Nodes, only : nodeComponentDisk, treeNode
    implicit none
    type            (treeNode         ), intent(inout) :: node
    double precision                   , intent(in   ) :: velocity
    class           (nodeComponentDisk), pointer       :: disk

    disk => node%disk()
    call disk%velocitySet(velocity)
    return
  end subroutine Node_Component_Disk_Standard_Velocity_Set

  !![
  <radiusSolverTask function="Node_Component_Disk_Standard_Radius_Solver"/>
  !!]
  subroutine Node_Component_Disk_Standard_Radius_Solver(node,componentActive,component,specificAngularMomentumRequired,specificAngularMomentum,Radius_Get,Radius_Set,Velocity_Get&
       &,Velocity_Set)
    !!{RST
    Interface for the size solver algorithm.
    !!}
    use :: Galacticus_Nodes                , only : nodeComponentDisk                                         , nodeComponentDiskStandard                       , treeNode
    use :: Galactic_Structure_Options      , only : enumerationComponentTypeType                              , componentTypeDisk
    use :: Node_Components_Galactic_Shared , only : Node_Component_Disk_Standard_Plausibility_Angular_Momentum, plausibilityAngularMomentumImplausibleNegligible
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    type            (treeNode                                     ), intent(inout)          :: node
    logical                                                        , intent(  out)          :: componentActive
    type            (enumerationComponentTypeType                 ), intent(  out)          :: component
    logical                                                        , intent(in   )          :: specificAngularMomentumRequired
    double precision                                               , intent(  out)          :: specificAngularMomentum
    procedure       (Node_Component_Disk_Standard_Radius_Solve    ), intent(  out), pointer :: Radius_Get                     , Velocity_Get
    procedure       (Node_Component_Disk_Standard_Radius_Solve_Set), intent(  out), pointer :: Radius_Set                     , Velocity_Set
    class           (nodeComponentDisk                            )               , pointer :: disk
    double precision                                                                        :: angularMomentum                , massDisk    , &
         &                                                                                     specificAngularMomentumMean    , velocity    , &
         &                                                                                     angularMomentumCorrection

    ! Determine if node has an active disk component supported by this module.
    componentActive         =  .false.
    component               =  componentTypeDisk
    specificAngularMomentum =  0.0d0
    disk                    => node%disk()
    select type (disk)
    class is (nodeComponentDiskStandard)
       ! A disk with implausible angular momentum, but negligible mass, is excluded from radius solving.
       componentActive=   Node_Component_Disk_Standard_Plausibility_Angular_Momentum(node,darkMatterHaloScale_,angularMomentumMinimum,angularMomentumMaximum,fractionMassImplausibleNegligible) &
            &          /=                                                                                                                                                                       &
            &             plausibilityAngularMomentumImplausibleNegligible
       if (.not.componentActive) return
       ! Get the angular momentum.
       if (specificAngularMomentumRequired) then
          angularMomentum=disk%angularMomentum()
          if (angularMomentum >= 0.0d0) then
             ! Compute the specific angular momentum at the scale radius, assuming a flat rotation curve.
             massDisk= disk%massGas    () &
                  &   +disk%massStellar()
             if (massDisk > 0.0d0) then
                specificAngularMomentumMean=angularMomentum/massDisk
             else
                specificAngularMomentumMean=0.0d0
             end if
             specificAngularMomentum=specificAngularMomentumMean*ratioAngularMomentumSolverRadius
             ! If using the Cole et al. (2000) method for disk radii, adjust the specific angular momentum to account for the
             ! difference between rotation curves for thin disk and a spherical mass distribution. The equilibrium radius, R, then
             ! satisfies j² = R² V² + k G M R, where V is the rotation curve computed assuming a spherical mass distribution, and k
             ! is the correction factor. The solver finds R V = j_eff, so we require j_eff² = j² - k G M R. Evaluating the
             ! correction at the radius corresponding to j_eff, R = j_eff/V, using the current estimate of V, gives
             ! j_eff² + (k G M/V) j_eff - j² = 0, whose positive root is used (written in the form free of cancellation for
             ! each sign of k). At the equilibrium this is identical to evaluating the correction at the current radius, but,
             ! unlike that approach, never results in zero specific angular momentum (which would happen whenever the current
             ! radius exceeds j²/(k G M), freezing the radius at that value). If no velocity is yet set (in which case nor is
             ! the radius), no correction is made, as the correction vanishes at zero radius.
             if (structureSolverUseCole2000Method .and. specificAngularMomentum > 0.0d0) then
                velocity=disk%velocity()
                if (velocity > 0.0d0) then
                   angularMomentumCorrection=+diskRadiusSolverFlatVsSphericalFactor &
                        &                    *gravitationalConstant_internal        &
                        &                    *massDisk                              &
                        &                    /velocity
                   if (angularMomentumCorrection >= 0.0d0) then
                      specificAngularMomentum=+2.0d0                                                                 &
                           &                  *specificAngularMomentum**2                                            &
                           &                  /(                                                                     &
                           &                    +angularMomentumCorrection                                           &
                           &                    +sqrt(angularMomentumCorrection**2+4.0d0*specificAngularMomentum**2) &
                           &                   )
                   else
                      specificAngularMomentum=+0.5d0                                                                 &
                           &                  *(                                                                     &
                           &                    -angularMomentumCorrection                                           &
                           &                    +sqrt(angularMomentumCorrection**2+4.0d0*specificAngularMomentum**2) &
                           &                   )
                   end if
                end if
             end if
          end if
       end if
       ! Associate the pointers with the appropriate property routines.
       Radius_Get   => Node_Component_Disk_Standard_Radius_Solve
       Radius_Set   => Node_Component_Disk_Standard_Radius_Solve_Set
       Velocity_Get => Node_Component_Disk_Standard_Velocity
       Velocity_Set => Node_Component_Disk_Standard_Velocity_Set
    end select
    return
  end subroutine Node_Component_Disk_Standard_Radius_Solver

  double precision function Node_Component_Disk_Standard_Truncation_Factor(disk) result(factor)
    !!{RST
    Return the ratio of the mean radius, :math:`\langle R \rangle = I_2/I_1`, of the disk after any truncation to that of the
    untruncated disk. Since the stars and gas may be truncated differently, this is the mass-weighted mean of the ratios for the
    stars and gas (such that, assuming a flat rotation curve, it is the ratio of the mean specific angular momenta).
    !!}
    use :: Galacticus_Nodes                 , only : nodeComponentDisk
    use :: Node_Component_Disk_Standard_Data, only : galacticComponentTruncation_, tidalTruncationID, truncationGasID
    implicit none
    class           (nodeComponentDisk), intent(inout) :: disk
    double precision                                   :: fractionMassRetainedStellar, fractionMassRetainedGas, &
         &                                                massStellar                , massGas

    factor=1.0d0
    if (.not.galacticComponentTruncation_%isActive()) return
    fractionMassRetainedStellar=1.0d0
    fractionMassRetainedGas    =1.0d0
    if (disk%floatRank0MetaPropertyIsCreated(tidalTruncationID)) fractionMassRetainedStellar=exp(-          disk%floatRank0MetaPropertyGet(tidalTruncationID) )
    if (disk%floatRank0MetaPropertyIsCreated(truncationGasID  )) fractionMassRetainedGas    =exp(-max(0.0d0,disk%floatRank0MetaPropertyGet(truncationGasID  )))
    if (fractionMassRetainedStellar >= 1.0d0 .and. fractionMassRetainedGas >= 1.0d0) return
    massStellar=max(0.0d0,disk%massStellar())
    massGas    =max(0.0d0,disk%massGas    ())
    if (massStellar+massGas > 0.0d0) then
       factor=+(                                                                                                  &
            &   +massStellar*galacticComponentTruncation_%ratioRadiusMeanCylindrical(fractionMassRetainedStellar) &
            &   +massGas    *galacticComponentTruncation_%ratioRadiusMeanCylindrical(fractionMassRetainedGas    ) &
            &  )                                                                                                  &
            & /(                                                                                                  &
            &   +massStellar                                                                                      &
            &   +massGas                                                                                          &
            &  )
    else
       factor=+galacticComponentTruncation_%ratioRadiusMeanCylindrical(fractionMassRetainedStellar)
    end if
    return
  end function Node_Component_Disk_Standard_Truncation_Factor

  subroutine Node_Component_Disk_Standard_Mass_Gas_Rate(self,rate,interrupt,interruptProcedure)
    !!{RST
    Accumulate to the rate of change of the gas mass of the standard disk. Gas arriving in the disk (i.e. a positive rate) is
    assumed to have the untruncated mass distribution, and so reduces the degree of truncation of the gas, :math:`x_\mathrm{gas}`
    (if the gas is truncated). The untruncated mass of the gas, :math:`M/f`, where :math:`f=\exp(-x_\mathrm{gas})`, then grows at
    the rate :math:`\dot{M}`, such that

    .. math::

       \dot{x}_\mathrm{gas} = -\frac{\dot{M}}{M} (1-f).

    Removal of gas (a negative rate) is assumed to leave the shape of the mass distribution unchanged, unless it is accounted for
    explicitly (e.g. by stripping). Since the ODE solver may overshoot :math:`x_\mathrm{gas}=0` (at which this rate vanishes),
    negative values of :math:`x_\mathrm{gas}` are treated as zero wherever it is used.

    The gas mass, :math:`M`, in the denominator is limited from below to the larger of ``[toleranceAbsoluteMass]`` and a fraction
    :math:`10^{-6}` of the baryonic mass of the disk and spheroid (the mass scale used for the gas mass in the ODE solver), such
    that gas arriving in a disk with no gas restores the untruncated distribution rapidly, but at a finite rate. The ODE solver
    can take the gas mass to zero or below in trial steps; with a floor of only ``[toleranceAbsoluteMass]`` the rate of
    :math:`x_\mathrm{gas}` could then reach :math:`\sim 10^{15}\,\mathrm{Gyr}^{-1}`, and the solver's trial states could carry
    :math:`x_\mathrm{gas}` to values at which :math:`f` underflows to zero.
    !!}
    use :: Galacticus_Nodes                 , only : interruptTask               , nodeComponentDisk, nodeComponentDiskStandard, &
         &                                           nodeComponentSpheroid
    use :: Node_Component_Disk_Standard_Data, only : galacticComponentTruncation_, truncationGasID
    implicit none
    class           (nodeComponentDisk    ), intent(inout)                    :: self
    double precision                       , intent(in   )                    :: rate
    logical                                , intent(inout), optional          :: interrupt
    procedure       (interruptTask        ), intent(inout), optional, pointer :: interruptProcedure
    class           (nodeComponentSpheroid)                         , pointer :: spheroid
    double precision                       , parameter                        :: fractionMassScale   =1.0d-6
    double precision                                                          :: fractionMassRetained       , massGasMinimum
    !$GLC attributes unused :: interrupt, interruptProcedure

    select type (self)
    class is (nodeComponentDiskStandard)
       call self%massGasRateIntrinsic(rate)
       if (rate > 0.0d0 .and. galacticComponentTruncation_%isActive()) then
          if (self%floatRank0MetaPropertyIsCreated(truncationGasID)) then
             fractionMassRetained=exp(-max(0.0d0,self%floatRank0MetaPropertyGet(truncationGasID)))
             if (fractionMassRetained < 1.0d0) then
                ! Limit the gas mass from below, such that gas arriving in a disk with no gas restores the untruncated
                ! distribution rapidly, but at a finite rate.
                spheroid       =>  self%hostNode%spheroid()
                massGasMinimum =  max(                                                     &
                     &                +toleranceAbsoluteMass                             , &
                     &                +fractionMassScale                                   &
                     &                *(                                                   &
                     &                  +abs(self    %massGas    ())+abs(spheroid%massGas    ()) &
                     &                  +abs(self    %massStellar())+abs(spheroid%massStellar()) &
                     &                 )                                                   &
                     &               )
                call self%floatRank0MetaPropertyRate(                                                                     &
                     &                               truncationGasID                                                    , &
                     &                               -rate*(1.0d0-fractionMassRetained)/max(self%massGas(),massGasMinimum)  &
                     &                              )
             end if
          end if
       end if
    end select
    return
  end subroutine Node_Component_Disk_Standard_Mass_Gas_Rate

  subroutine diskGasArrive(self,disk,massGasArriving)
    !!{RST
    Respond to the arrival (e.g. in a merger) of a mass ``massGasArriving`` of gas (assumed to have the untruncated distribution)
    in a disk, ``disk``, which is about to be added to its gas. If the gas of the disk is truncated, its untruncated mass,
    :math:`M_\mathrm{gas}/f_\mathrm{gas}`, grows by the mass of the arriving gas, reducing its truncation.
    !!}
    use :: Galacticus_Nodes                 , only : nodeComponentDisk                           , nodeComponentDiskStandard
    use :: Node_Component_Disk_Standard_Data, only : Node_Component_Disk_Standard_Truncation_Gas_Arrive, truncationGasID
    implicit none
    class           (*                ), intent(inout) :: self
    class           (nodeComponentDisk), intent(inout) :: disk
    double precision                   , intent(in   ) :: massGasArriving
    !$GLC attributes unused :: self

    if (truncationGasID == -1) return
    select type (disk)
    class is (nodeComponentDiskStandard)
       if (.not.disk%floatRank0MetaPropertyIsCreated(truncationGasID)) return
       call disk%floatRank0MetaPropertySet(                                                                                                    &
            &                              truncationGasID                                                                                   , &
            &                              Node_Component_Disk_Standard_Truncation_Gas_Arrive(                                                 &
            &                                                                                 disk%floatRank0MetaPropertyGet(truncationGasID), &
            &                                                                                 disk%massGas                  (               ), &
            &                                                                                 massGasArriving                                  &
            &                                                                                )                                                 &
            &                             )
    end select
    return
  end subroutine diskGasArrive

  subroutine mergerTreeOutputStateAdvance(self,node,iOutput)
    !!{RST
    Update the star formation history after an output time is reached.
    !!}
    use            :: Galacticus_Nodes          , only : defaultDiskComponent, nodeComponentDisk, nodeComponentDiskStandard, treeNode
    use            :: Galactic_Structure_Options, only : componentTypeDisk
    use            :: Histories                 , only : history
    use, intrinsic :: ISO_C_Binding             , only : c_size_t
    implicit none
    class  (*                ), intent(inout)          :: self
    type   (treeNode         ), intent(inout)          :: node
    integer(c_size_t         ), intent(in   )          :: iOutput
    class  (nodeComponentDisk)               , pointer :: disk
    type   (history          )                         :: historyStarFormation
    !$GLC attributes unused :: self
    
    ! Check if we are the default method.
    if (.not.defaultDiskComponent%standardIsActive()) return
    ! Output the star formation history if a disk exists for this component.
    disk                 => node%disk                ()
    historyStarFormation =  disk%starFormationHistory()
    call starFormationHistory_%update(node,iOutput,historyStarFormation)
    ! Update the star formation history only if a disk exists.
    select type (disk)
    class is (nodeComponentDiskStandard)
       call disk%starFormationHistorySet(historyStarFormation)
    end select
    return
  end subroutine mergerTreeOutputStateAdvance

  !![
  <stateStoreTask function="Node_Component_Disk_Standard_State_Store"/>
  !!]
  subroutine Node_Component_Disk_Standard_State_Store(stateFile,gslStateFile,stateOperationID)
    !!{RST
    Write the tabulation state to file.
    !!}
    use            :: Display                          , only : displayMessage          , verbosityLevelInfo
    use, intrinsic :: ISO_C_Binding                    , only : c_ptr                   , c_size_t
    use            :: Node_Component_Disk_Standard_Data, only : massDistributionStellar_, massDistributionGas_, kinematicDistribution_, kinematicDistributionGas_
    implicit none
    integer          , intent(in   ) :: stateFile
    integer(c_size_t), intent(in   ) :: stateOperationID
    type   (c_ptr   ), intent(in   ) :: gslStateFile

    call displayMessage('Storing state for: componentDisk -> standard',verbosity=verbosityLevelInfo)
    !![
    <stateStore variables="massDistributionStellar_ massDistributionGas_ kinematicDistribution_ kinematicDistributionGas_ darkMatterHaloScale_ stellarPopulationProperties_ starFormationHistory_ mergerMassMovements_"/>
    !!]
    write (stateFile) ratioAngularMomentumSolverRadius,diskRadiusSolverFlatVsSphericalFactor
    return
  end subroutine Node_Component_Disk_Standard_State_Store

  !![
  <stateRetrieveTask function="Node_Component_Disk_Standard_State_Retrieve"/>
  !!]
  subroutine Node_Component_Disk_Standard_State_Retrieve(stateFile,gslStateFile,stateOperationID)
    !!{RST
    Retrieve the tabulation state from the file.
    !!}
    use            :: Display                          , only : displayMessage          , verbosityLevelInfo
    use, intrinsic :: ISO_C_Binding                    , only : c_ptr                   , c_size_t
    use            :: Node_Component_Disk_Standard_Data, only : massDistributionStellar_, massDistributionGas_, kinematicDistribution_, kinematicDistributionGas_
    implicit none
    integer          , intent(in   ) :: stateFile
    integer(c_size_t), intent(in   ) :: stateOperationID
    type   (c_ptr   ), intent(in   ) :: gslStateFile

    call displayMessage('Retrieving state for: componentDisk -> standard',verbosity=verbosityLevelInfo)
    !![
    <stateRestore variables="massDistributionStellar_ massDistributionGas_ kinematicDistribution_ kinematicDistributionGas_ darkMatterHaloScale_ stellarPopulationProperties_ starFormationHistory_ mergerMassMovements_"/>
    !!]
    read (stateFile) ratioAngularMomentumSolverRadius,diskRadiusSolverFlatVsSphericalFactor
    return
  end subroutine Node_Component_Disk_Standard_State_Retrieve
  
end module Node_Component_Disk_Standard
