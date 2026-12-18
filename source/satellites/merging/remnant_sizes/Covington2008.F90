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
  Implements a merger remnant size class which uses the :cite:t:`covington_predicting_2008` algorithm.
  !!}

  use :: Dark_Matter_Halo_Scales                , only : darkMatterHaloScaleClass
  use :: Satellite_Merging_Mass_Movements       , only : mergerMassMovementsClass
  use :: Satellite_Merging_Progenitor_Properties, only : mergerProgenitorPropertiesClass

  !![
  <mergerRemnantSize name="mergerRemnantSizeCovington2008" docformat="rst">
   <description>
   A merger remnant size class which uses the algorithm of :cite:t:`covington_predicting_2008` to compute merger remnant spheroid sizes. Specifically

   .. math::
      :label: eq-Covington2008Radius

      \frac{(M_1+M_2)^2}{ r_\mathrm{new}} =
      \left[ \frac{M_1^2}{r_1} + \frac{M_2^2}{r_2} + \frac{ f_\mathrm{orbit}}{c}
      \frac{M_1 M_2}{r_1+r_2}\right] \left( 1 + f_\mathrm{gas} C_\mathrm{rad} \right),

   where :math:`M_1` and :math:`M_2` are the baryonic masses of the merging galaxies and :math:`r_1` and :math:`r_2` are their
   half mass radii, :math:`r_\mathrm{new}` is the half mass radius of the spheroidal :term:`component` of the remnant galaxy and
   :math:`c` is a constant which depends on the distribution of the mass. For a Hernquist spheroid :math:`c=0.40` can be found by
   numerical integration while for a exponential disk :math:`c=0.49`. For simplicity a value of :math:`c=0.5` is adopted for all
   components. The parameter :math:`f_\mathrm{orbit}=`\ ``[energyOrbital]`` depends on the orbital parameters of the galaxy
   pair. For example, a value of :math:`f_\mathrm{orbit} = 1` corresponds to point mass galaxies in circular orbits about their
   center of mass. By default :math:`f_\mathrm{orbit}=0`, neglecting the orbital energy, since :cite:t:`covington_effects_2011`
   neglected it when calibrating the default value of :math:`C_\mathrm{rad}`. The final term on the right hand side of
   eqn. (:eq:`eq-Covington2008Radius`) gives a correction to the final energy of the remnant due to dissipational losses based on
   the results of :cite:t:`covington_effects_2011`, with

   .. math::

      f_\mathrm{gas} = {M_\mathrm{1,gas}+M_\mathrm{2,gas} \over M_1+M_2}

   being the gas fraction of the progenitor galaxies. By default, :math:`C_\mathrm{rad}=2.75`
   :cite:p:`covington_effects_2011`. This dissipative correction was calibrated by :cite:t:`covington_effects_2011` for major
   mergers only, and, applied to a minor merger, it would shrink the remnant by the factor :math:`1/(1+f_\mathrm{gas}
   C_\mathrm{rad})` even as the satellite mass tends to zero (whereas :cite:t:`covington_predicting_2008` find that radiative
   losses become insignificant in minor mergers). It is therefore applied only in major mergers (as determined by the
   :galacticus-class:`mergerMassMovementsClass` class), and is omitted (:math:`C_\mathrm{rad}=0`) in minor mergers. The angular
   momentum of the remnant accounts for non-spheroid matter in the same way as the :cite:t:`cole_hierarchical_2000` algorithm (see
   :galacticus-class:`mergerRemnantSizeCole2000`). Unlike that algorithm, no dark matter mass is included in the energy equation,
   following :cite:t:`covington_predicting_2008`.
   </description>
  </mergerRemnantSize>
  !!]
  type, extends(mergerRemnantSizeMemoized) :: mergerRemnantSizeCovington2008
     !!{RST
     A merger remnant size class which uses the :cite:t:`covington_predicting_2008` algorithm.
     !!}
     private
     class           (darkMatterHaloScaleClass       ), pointer :: darkMatterHaloScale_        => null()
     class           (mergerProgenitorPropertiesClass), pointer :: mergerProgenitorProperties_ => null()
     class           (mergerMassMovementsClass       ), pointer :: mergerMassMovements_        => null()
     double precision                                           :: energyOrbital                        , efficiencyRadiative
     logical                                                    :: warningIssued
   contains
     final     ::              covington2008Destructor
     procedure :: calculate => covington2008Calculate
  end type mergerRemnantSizeCovington2008

  interface mergerRemnantSizeCovington2008
     !!{RST
     Constructors for the :galacticus-class:`mergerRemnantSizeCovington2008` merger remnant size class.
     !!}
     module procedure covington2008ConstructorParameters
     module procedure covington2008ConstructorInternal
  end interface mergerRemnantSizeCovington2008

contains

  function covington2008ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`mergerRemnantSizeCovington2008` merger remnant size class which takes a parameter list as input.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (mergerRemnantSizeCovington2008 )                :: self
    type            (inputParameters                ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass       ), pointer       :: darkMatterHaloScale_
    class           (mergerProgenitorPropertiesClass), pointer       :: mergerProgenitorProperties_
    class           (mergerMassMovementsClass       ), pointer       :: mergerMassMovements_
    double precision                                                 :: energyOrbital              , efficiencyRadiative

    !![
    <inputParameter docformat="rst">
      <name>energyOrbital</name>
      <defaultSource>
      :cite:p:`covington_effects_2011`
      </defaultSource>
      <defaultValue>0.0d0</defaultValue>
      <description>
      The orbital energy, :math:`f_\mathrm{orbit}`, in units of the characteristic orbital energy. The default of zero neglects
      the orbital energy, as :cite:t:`covington_effects_2011` did when calibrating the default value of :math:`C_\mathrm{rad}`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>efficiencyRadiative</name>
      <defaultSource>
      :cite:p:`covington_effects_2011`
      </defaultSource>
      <defaultValue>2.75d0</defaultValue>
      <description>
      The coefficient, :math:`C_\mathrm{rad}`, of the radiated energy used in the :cite:t:`covington_predicting_2008` merger remnant
      size algorithm, in the form given by :cite:t:`covington_effects_2011`. It is applied only in major mergers.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"        name="darkMatterHaloScale_"        source="parameters"/>
    <objectBuilder class="mergerProgenitorProperties" name="mergerProgenitorProperties_" source="parameters"/>
    <objectBuilder class="mergerMassMovements"        name="mergerMassMovements_"        source="parameters"/>
    !!]
    self=mergerRemnantSizeCovington2008(energyOrbital, efficiencyRadiative,darkMatterHaloScale_,mergerProgenitorProperties_,mergerMassMovements_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"       />
    <objectDestructor name="mergerProgenitorProperties_"/>
    <objectDestructor name="mergerMassMovements_"       />
    !!]
    return
  end function covington2008ConstructorParameters

  function covington2008ConstructorInternal(energyOrbital, efficiencyRadiative,darkMatterHaloScale_,mergerProgenitorProperties_,mergerMassMovements_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`mergerRemnantSizeCovington2008` merger remnant size class.
    !!}
    implicit none
    type            (mergerRemnantSizeCovington2008 )                        :: self
    double precision                                 , intent(in   )         :: energyOrbital              , efficiencyRadiative
    class           (darkMatterHaloScaleClass       ), intent(in   ), target :: darkMatterHaloScale_
    class           (mergerProgenitorPropertiesClass), intent(in   ), target :: mergerProgenitorProperties_
    class           (mergerMassMovementsClass       ), intent(in   ), target :: mergerMassMovements_
    !![
    <constructorAssign variables="energyOrbital, efficiencyRadiative, *darkMatterHaloScale_, *mergerProgenitorProperties_, *mergerMassMovements_"/>
    !!]

    self%warningIssued=.false.
    return
  end function covington2008ConstructorInternal

  subroutine covington2008Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`mergerRemnantSizeCovington2008` merger remnant size class.
    !!}
    implicit none
    type(mergerRemnantSizeCovington2008), intent(inout) :: self
    
    !![
    <objectDestructor name="self%darkMatterHaloScale_"       />
    <objectDestructor name="self%mergerProgenitorProperties_"/>
    <objectDestructor name="self%mergerMassMovements_"       />
    !!]
    call self%detachHooks()
    return
  end subroutine covington2008Destructor

  
  subroutine covington2008Calculate(self,node,radius,velocityCircular,angularMomentumSpecific)
    !!{RST
    Compute the size of the merger remnant for ``node`` using the :cite:t:`covington_predicting_2008` algorithm.
    !!}
    use :: Display                         , only : displayMagenta                , displayMessage, displayReset, displayVerbosity, &
          &                                         verbosityLevelWarn
    use :: Error                           , only : Error_Report                  , Warn
    use :: Numerical_Comparison            , only : Values_Agree
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Satellite_Merging_Mass_Movements, only : enumerationDestinationMergerType
    use :: String_Handling                 , only : operator(//)
    implicit none
    class           (mergerRemnantSizeCovington2008), intent(inout) :: self
    type            (treeNode                      ), intent(inout) :: node
    double precision                                , intent(  out) :: radius                                      , velocityCircular         , &
         &                                                             angularMomentumSpecific
    type            (treeNode                      ), pointer       :: nodeHost
    double precision                                , parameter     :: formFactorEnergyBinding             =0.5d+00
    double precision                                , parameter     :: toleranceMassAbsolute               =1.0d-06
    double precision                                , parameter     :: toleranceMassRelative               =1.0d-09
    double precision                                , parameter     :: fractionAngularMomentumSpecificSmall=1.0d-12
    double precision                                                :: factorAngularMomentum                       , energyFinal              , &
         &                                                             fractionGasInitial                          , massHost                 , &
         &                                                             radiusHost                                  , massSpheroidHost         , &
         &                                                             massSpheroidHostPreMerger                   , energyProgenitors        , &
         &                                                             energyRadiated                              , radiusVirial             , &
         &                                                             massGasSpheroidRemnant                      , massSpheroidRemnant      , &
         &                                                             massSatellite                               , radiusSatellite          , &
         &                                                             massSpheroidSatellite                       , velocityVirial
    type            (enumerationDestinationMergerType)              :: destinationGasSatellite                     , destinationStarsSatellite, &
         &                                                             destinationGasHost                          , destinationStarsHost
    logical                                                         :: mergerIsMajor
    character       (len= 5                        )                :: joinString
    character       (len=70                        )                :: dataString
    type            (varying_string                )                :: message
    logical                                                         :: errorCondition

    nodeHost => node%mergesWith()
    call self%mergerProgenitorProperties_%get(                           &
         &                                    node                     , &
         &                                    nodeHost                 , &
         &                                    massSatellite            , &
         &                                    massHost                 , &
         &                                    massSpheroidSatellite    , &
         &                                    massSpheroidHost         , &
         &                                    massSpheroidHostPreMerger, &
         &                                    radiusSatellite          , &
         &                                    radiusHost               , &
         &                                    factorAngularMomentum    , &
         &                                    massSpheroidRemnant      , &
         &                                    massGasSpheroidRemnant     &
         &                                   )
    ! No mass is added to the spheroid and the host spheroid is unchanged (e.g. a merger in which the satellite goes to the host
    ! disk), so the remnant is unchanged. This must be tested before the dissipative correction, which would otherwise be applied
    ! to the host spheroid alone in a major merger.
    if (massSpheroidSatellite <= 0.0d0 .and. Values_Agree(massSpheroidHost,massSpheroidHostPreMerger,relTol=toleranceMassRelative)) then
       radius                 =remnantNoChange
       velocityCircular       =remnantNoChange
       angularMomentumSpecific=remnantNoChange
    else
       ! Check that the properties of the galaxies are physically reasonable.
       errorCondition=.false.
       if     (                                                  &
            &   (                                                &
            &     radiusSatellite       <= +0.0d0                &
            &    .and.                                           &
            &     massSpheroidSatellite >  +0.0d0                &
            &   )                                                &
            &  .or.                                              &
            &     massSatellite         < -toleranceMassAbsolute &
            &  .or.                                              &
            &     massSpheroidSatellite < -toleranceMassAbsolute &
            & ) then
          write (dataString,'(3(e12.6,":",e12.6,":",e12.6))') radiusSatellite,massSatellite,massSpheroidSatellite
          message=var_str('Satellite galaxy [')//node%index()//'] has '
          joinString=""
          if (radiusSatellite       <= +0.0d0        ) then
             message=message//trim(joinString)//'non-positive radius'
             joinString=", "
          end if
          if (massSatellite         <  -toleranceMassAbsolute) then
             message=message//trim(joinString)//'negative mass'
             joinString=", "
          end if
          if (massSpheroidSatellite <  -toleranceMassAbsolute) then
             message=message//trim(joinString)//'negative spheroid mass'
             joinString=", "
          end if
          message=message//' (radius:mass:massSpheroid='//trim(dataString)//')'
          call displayMessage(message)
          errorCondition=.true.
       end if
       if     (                                             &
            &   (                                           &
            &     radiusHost       <= +0.0d0                &
            &    .and.                                      &
            &     massSpheroidHost >  +0.0d0                &
            &   )                                           &
            &  .or.                                         &
            &     massHost         < -toleranceMassAbsolute &
            &  .or.                                         &
            &     massSpheroidHost < -toleranceMassAbsolute &
            & ) then
          write (dataString,'(3(e12.6,":",e12.6,":",e12.6))') radiusHost,massHost,massSpheroidHost
          message=var_str('Host galaxy [')//nodeHost%index()//'] has '
          joinString=""
          if (radiusHost       <= +0.0d0        ) then
             message=message//trim(joinString)//'non-positive radius'
             joinString=", "
          end if
          if (massHost         <  -toleranceMassAbsolute) then
             message=message//trim(joinString)//'negative mass'
             joinString=", "
          end if
          if (massSpheroidHost <  -toleranceMassAbsolute) then
             message=message//trim(joinString)//'negative spheroid mass'
             joinString=", "
          end if
          message=message//' (radius:mass:massSpheroid='//trim(dataString)//')'
          call displayMessage(message)
          errorCondition=.true.
       end if
       if (errorCondition) then
          call node    %serializeASCII()
          call nodeHost%serializeASCII()
          call Error_Report('error condition detected'//{introspection:location})
       end if
       ! Apply the Covington et al. (2008) algorithm to compute the size of the new remnant.
       ! Check that remnant has finite mass.
       if (massSpheroidSatellite+massSpheroidHost > 0.0d0) then
          ! First calculate the energy of the progenitors.
          energyProgenitors=0.0d0
          if (+radiusHost                 > 0.0d0)                                                                           &
               & energyProgenitors=energyProgenitors+                      massSpheroidHost**2/                  radiusHost
          if (            radiusSatellite > 0.0d0)                                                                           &
               & energyProgenitors=energyProgenitors+massSpheroidSatellite                 **2/  radiusSatellite
          if (+radiusHost+radiusSatellite > 0.0d0)                                                                           &
               & energyProgenitors=energyProgenitors+massSpheroidSatellite*massSpheroidHost   /(+radiusSatellite+radiusHost) &
               &                                    *self%energyOrbital/formFactorEnergyBinding
          ! Compute the energy lost through radiation. The Covington et al. (2011) form used here was calibrated for major mergers
          ! only, so is applied only to those.
          call self%mergerMassMovements_%get(node,destinationGasSatellite,destinationStarsSatellite,destinationGasHost,destinationStarsHost,mergerIsMajor)
          if (mergerIsMajor) then
             ! Compute the gas fraction in the remnant.
             fractionGasInitial=massGasSpheroidRemnant/massSpheroidRemnant
             energyRadiated    =self%efficiencyRadiative*fractionGasInitial*energyProgenitors
          else
             energyRadiated    =0.0d0
          end if
          ! Compute the final energy.
          energyFinal=energyProgenitors+energyRadiated
          if (energyFinal <= 0.0d0) then
             write (dataString,'(e12.6,":",e12.6)') energyProgenitors,energyRadiated
             message='remnant becomes unbound (energyProgenitors:energyRadiated='//trim(dataString)//')'
             call Error_Report(message//{introspection:location})
          end if
          ! Compute the remnant radius.
          radius=(massSpheroidSatellite+massSpheroidHost)**2/(energyProgenitors+energyRadiated)
          ! Also compute the specific angular momentum at the half-mass radius.
          velocityCircular       =sqrt(gravitationalConstant_internal*(massSpheroidSatellite+massSpheroidHost)/radius)
          angularMomentumSpecific=radius*velocityCircular*factorAngularMomentum
          ! Check that the specific angular momentum is reasonable.
          if (.not.self%warningIssued.and.displayVerbosity() >= verbosityLevelWarn) then
             radiusVirial  =self%darkMatterHaloScale_%radiusVirial  (nodeHost)
             velocityVirial=self%darkMatterHaloScale_%velocityVirial(nodeHost)
             if (angularMomentumSpecific < fractionAngularMomentumSpecificSmall*radiusVirial*velocityVirial) then
                message=displayMagenta()//'WARNING:'//displayReset()//' the specific angular momentum for node '
                message=message//nodeHost%index()//' has become very small'//char(10)
                message=message//' --> this will likely lead to a crash soon'
                message=message//'NOTE: this can happen with the covington2008 implementation of the mergerRemnantSize class'//char(10)
                message=message//' --> an alternative choice (e.g. the cole2000 implementation) may avoid this problem'//{introspection:location}
                call Warn(message)
                self%warningIssued=.true.
             end if
          end if
       else
          ! Remnant has zero mass - don't do anything.
          radius                 =remnantNoChange
          velocityCircular       =remnantNoChange
          angularMomentumSpecific=remnantNoChange
       end if
    end if
    return
  end subroutine covington2008Calculate
