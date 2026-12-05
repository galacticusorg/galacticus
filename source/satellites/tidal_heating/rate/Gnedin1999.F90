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

!+    Contributions to this file made by:  Anthony Pullen, Andrew Benson, Claude.

  !!{RST
  Contains a class which implements the tidal heating rate model of :cite:t:`gnedin_tidal_1999`.
  !!}

  use :: Cosmology_Parameters   , only : cosmologyParametersClass
  use :: Dark_Matter_Halo_Scales, only : darkMatterHaloScaleClass
  use :: Satellites_Tidal_Fields, only : satelliteTidalFieldClass

  !![
  <satelliteTidalHeatingRate name="satelliteTidalHeatingRateGnedin1999" docformat="rst">
   <description>
   A satellite tidal heating rate class which uses the formalism of :cite:t:`gnedin_tidal_1999` to compute the heating rate:

   .. math::

      \dot{Q}_\mathrm{tidal}=\frac{1}{3}\epsilon\left[1+\left(\omega T_\mathrm{shock}\right)^2\right]^{-\gamma}
      g_{ij} G^{ij}

   where :math:`T_\mathrm{shock}=r/|\mathbf{v}|` is the duration of the shock, taken to be the radial crossing time of the satellite's orbit, :math:`\omega=V_\mathrm{c}(r_{1/2})/r_{1/2}` is the orbital frequency (not period) at the satellite's half-mass radius, :math:`r_{1/2}`, with :math:`r_{1/2}` that of the satellite's dark matter and :math:`V_\mathrm{c}` the circular velocity of its total mass distribution, :math:`\epsilon=`\ ``[epsilon]`` and :math:`\gamma=`\ ``[gamma]`` are model parameters, :math:`g_{ij}` is the tidal tensor, and :math:`G_{ij}` is the integral with respect to time of :math:`g_{ij}` along the orbit of the satellite.  Upon tidal heating, a mass element initially at radius :math:`r_\mathrm{i}` moves outward to radius
   :math:`r_\mathrm{f}`, found by equating the specific energy it gains to the change in its binding energy:

   .. math::

      \Delta \epsilon(r_\mathrm{i}) + \frac{\mathrm{G}M_\mathrm{sat}(&lt;r_\mathrm{i})}{2} \left( \frac{1}{r_\mathrm{f}} - \frac{1}{r_\mathrm{i}} \right) = 0,

   or, for the first-order energy perturbation :math:`\Delta \epsilon = Q_\mathrm{tidal} r_\mathrm{i}^2` alone,

   .. math::

      \frac{1}{r_\mathrm{f}}=\frac{1}{r_\mathrm{i}}-\frac{2r_\mathrm{i}^2Q_\mathrm{tidal}}{\mathrm{G}M_\mathrm{sat}(&lt;r_\mathrm{i})}.

   Three points of detail, since neither the mapping nor the energy is applied by this class. The heating rate computed
   here accumulates into :math:`Q_\mathrm{tidal}`, which :galacticus-class:`massDistributionHeatingTidal` turns into a
   specific energy---one which also carries a second-order term, not shown above, so the second form holds only when that
   term is switched off. The mapping itself is solved by :galacticus-class:`massDistributionSphericalHeated`, and it is
   solved for :math:`r_\mathrm{i}` at a *given* :math:`r_\mathrm{f}`, which is the direction every consumer needs: the
   heated profile is asked for its density or enclosed mass at a radius, and must find the shell which started there.
   Assuming no shell crossing, that shell carries its enclosed mass with it, :math:`M_\mathrm{heated}(&lt;r_\mathrm{f}) =
   M_\mathrm{sat}(&lt;r_\mathrm{i})`.
   </description>
  </satelliteTidalHeatingRate>
  !!]
  type, extends(satelliteTidalHeatingRateClass) :: satelliteTidalHeatingRateGnedin1999
     !!{RST
     A satellite tidal heating rate class which implements the tidal heating rate model of :cite:t:`gnedin_tidal_1999`.
     !!}
     private
     class           (cosmologyParametersClass), pointer :: cosmologyParameters_ => null()
     class           (darkMatterHaloScaleClass), pointer :: darkMatterHaloScale_ => null()
     class           (satelliteTidalFieldClass), pointer :: satelliteTidalField_       => null()
     double precision                                    :: epsilon                       , gamma
   contains
     final     ::                gnedin1999Destructor
     procedure :: heatingRate => gnedin1999HeatingRate
  end type satelliteTidalHeatingRateGnedin1999

  interface satelliteTidalHeatingRateGnedin1999
     !!{RST
     Constructors for the gnedin1999 satellite tidal heating rate class.
     !!}
     module procedure gnedin1999ConstructorParameters
     module procedure gnedin1999ConstructorInternal
  end interface satelliteTidalHeatingRateGnedin1999

contains

  function gnedin1999ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`satelliteTidalHeatingRateGnedin1999` satellite tidal heating rate class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (satelliteTidalHeatingRateGnedin1999)                :: self
    type            (inputParameters                    ), intent(inout) :: parameters
    class           (cosmologyParametersClass           ), pointer       :: cosmologyParameters_
    class           (darkMatterHaloScaleClass           ), pointer       :: darkMatterHaloScale_
    class           (satelliteTidalFieldClass           ), pointer       :: satelliteTidalField_
    double precision                                                     :: epsilon             , gamma

    !![
    <inputParameter docformat="rst">
      <name>epsilon</name>
      <defaultValue>3.0d0</defaultValue>
      <description>
      Parameter, :math:`\epsilon`, controlling the tidal heating rate of satellites in the ``Gnedin1999`` method.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>gamma</name>
      <defaultValue>2.5d0</defaultValue>
      <description>
      Parameter, :math:`\gamma`, controlling the tidal heating rate of satellites in the ``Gnedin1999`` method.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="cosmologyParameters" name="cosmologyParameters_" source="parameters"/>
    <objectBuilder class="darkMatterHaloScale" name="darkMatterHaloScale_" source="parameters"/>
    <objectBuilder class="satelliteTidalField" name="satelliteTidalField_" source="parameters"/>
    !!]
    self=satelliteTidalHeatingRateGnedin1999(epsilon,gamma,cosmologyParameters_,darkMatterHaloScale_,satelliteTidalField_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="cosmologyParameters_"/>
    <objectDestructor name="darkMatterHaloScale_"/>
    <objectDestructor name="satelliteTidalField_"/>
    !!]
    return
  end function gnedin1999ConstructorParameters

  function gnedin1999ConstructorInternal(epsilon,gamma,cosmologyParameters_,darkMatterHaloScale_,satelliteTidalField_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`satelliteTidalHeatingRateGnedin1999` satellite tidal heating rate class.
    !!}
    implicit none
    type            (satelliteTidalHeatingRateGnedin1999)                        :: self
    class           (cosmologyParametersClass           ), intent(in   ), target :: cosmologyParameters_
    class           (darkMatterHaloScaleClass           ), intent(in   ), target :: darkMatterHaloScale_
    class           (satelliteTidalFieldClass           ), intent(in   ), target :: satelliteTidalField_
    double precision                                     , intent(in)            :: epsilon             , gamma
    !![
    <constructorAssign variables="epsilon, gamma, *cosmologyParameters_, *darkMatterHaloScale_, *satelliteTidalField_"/>
    !!]

    ! Ensure that required methods are supported.
    !![
    <componentPropertyAssert class="satellite" properties="position velocity" require="gettable"/>
    !!]
    return
  end function gnedin1999ConstructorInternal

  subroutine gnedin1999Destructor(self)
    !!{RST
    Default constructor for the ``gnedin1999`` satellite tidal heating rate class.
    !!}
    implicit none
    type(satelliteTidalHeatingRateGnedin1999), intent(inout) :: self

    !![
    <objectDestructor name="self%cosmologyParameters_"/>
    <objectDestructor name="self%darkMatterHaloScale_"/>
    <objectDestructor name="self%satelliteTidalField_"/>
    !!]
    return
  end subroutine gnedin1999Destructor

  double precision function gnedin1999HeatingRate(self,node)
    !!{RST
    Return the tidal heating rate for satellite halos assuming the model of :cite:t:`gnedin_tidal_1999`.
    !!}
    use :: Galactic_Structure_Options      , only : componentTypeAll     , coordinateSystemCartesian, massTypeDark
    use :: Galacticus_Nodes                , only : nodeComponentBasic   , nodeComponentSatellite   , treeNode
    use :: Numerical_Constants_Astronomical, only : gigaYear             , megaParsec
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Prefixes    , only : kilo
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Tensors                         , only : assignment(=)        , max                      , operator(*) , tensorRank2Dimension3Symmetric
    use :: Vectors                         , only : Vector_Magnitude
    implicit none
    class           (satelliteTidalHeatingRateGnedin1999), intent(inout) :: self
    type            (treeNode                           ), intent(inout) :: node
    class           (nodeComponentSatellite             ), pointer       :: satellite
    type            (treeNode                           ), pointer       :: nodeHost
    class           (nodeComponentBasic                 ), pointer       :: basic                              , basicHost
    class           (massDistributionClass              ), pointer       :: massDistribution_                  , massDistributionTotal_
    double precision                                     , dimension(3)  :: position                           , velocity
    double precision                                     , parameter     :: radiusHalfMassSatelliteTiny=1.0d-30, fractionMassTiny         =1.0d-6
    double precision                                                     :: massSatellite                      , velocityCircularSatellite       , &
         &                                                                  radius                             , speed                           , &
         &                                                                  timescaleShock                     , heatingRateNormalized           , &
         &                                                                  orbitalFrequencySatellite          , radiusHalfMassSatellite         , &
         &                                                                  massHalfSatellite                  , fractionDarkMatter
    logical                                                              :: useFrequencyOrbital
    type            (tensorRank2Dimension3Symmetric     )                :: tidalTensor                        , tidalTensorPathIntegrated
    
    ! Find the host node. This must be the same host as is used by the satelliteTidalHeating node operator in integrating the
    ! tidal tensor along the orbit.
    if (node%isSatellite()) then
       ! For satellites, use the node with which they will merge.
       nodeHost => node%mergesWith()
    else
       ! For nodes that are not yet satellites (i.e. pre-infall heating) walk up the branch to find the node with which this node
       ! will merge, then follow that node back through its progenitors until we find the node at the corresponding time. (The
       ! mergesWith() function would return the parent of this node, which, for a primary progenitor, is its own descendant.)
       if (node%isPrimaryProgenitor()) then
          nodeHost => node%parent
          do while (nodeHost%isPrimaryProgenitor())
             nodeHost => nodeHost%parent
          end do
          nodeHost => nodeHost%parent%firstChild
       else
          nodeHost => node    %parent%firstChild
       end if
       basic     => node    %basic()
       basicHost => nodeHost%basic()
       do while (basicHost%time() > basic%time())
          if (.not.associated(nodeHost%firstChild)) exit
          nodeHost  => nodeHost%firstChild
          basicHost => nodeHost%basic     ()
       end do
    end if
    ! Construct required properties of satellite and host.
    satellite                 => node     %satellite                (        )
    massSatellite             =  satellite%boundMass                (        )
    position                  =  satellite%position                 (        )
    velocity                  =  satellite%velocity                 (        )
    tidalTensorPathIntegrated =  satellite%tidalTensorPathIntegrated(        )
    radius                    =  Vector_Magnitude                   (position)
    speed                     =  Vector_Magnitude                   (velocity)
    ! Find the universal dark matter fraction.
    fractionDarkMatter        =  +(                                         &
         &                         +self%cosmologyParameters_%OmegaMatter() &
         &                         -self%cosmologyParameters_%OmegaBaryon() &
         &                        )                                         &
         &                       /  self%cosmologyParameters_%OmegaMatter()
    ! Find the gravitational tidal tensor.
    tidalTensor              =  self%satelliteTidalField_%tidalTensor(node,nodeHost=nodeHost,includeCentrifugalAcceleration=.false.)
    ! Find the orbital frequency at the half mass radius of the satellite. The half mass radius is that of the dark matter
    ! distribution, but the circular velocity there is that of the *total* mass distribution, so that any baryonic component of
    ! the satellite contributes to the orbital frequency. For a dark matter only satellite the two distributions coincide.
    massDistribution_        => node%massDistribution(componentTypeAll,massTypeDark)
    massDistributionTotal_   => node%massDistribution(                             )
    basic                    => node%basic()
    massHalfSatellite        =  +0.50d0                                                                                                       &
         &                      *min(                                                                                                         &
         &                           +                  fractionDarkMatter                                                                    &
         &                           *                  massSatellite                                                                       , &
         &                           +massDistribution_%massEnclosedBySphere(radius=self%darkMatterHaloScale_%radiusVirial           (node))  &
         &                      )
    useFrequencyOrbital      = massHalfSatellite > fractionMassTiny*basic%mass()
    if (useFrequencyOrbital) then
       radiusHalfMassSatellite  =     massDistribution_%radiusEnclosingMass (mass  =                                massHalfSatellite      )
       velocityCircularSatellite=massDistributionTotal_%rotationCurve       (radius=                          radiusHalfMassSatellite      )
       ! Compute the orbital frequency.
       orbitalFrequencySatellite =  +velocityCircularSatellite &
            &                       /radiusHalfMassSatellite   &
            &                       *gigaYear                  &
            &                       *kilo                      &
            &                       /megaParsec
    else
       ! No well-defined half mass radius exists in the satellite. Use the virial orbital frequency instead.
       orbitalFrequencySatellite =  +self%darkMatterHaloScale_%velocityVirial(node) &
            &                       /self%darkMatterHaloScale_%radiusVirial  (node) &
            &                       *gigaYear                                       &
            &                       *kilo                                           &
            &                       /megaParsec
    end if
    !![
    <objectDestructor name="massDistribution_"     />
    <objectDestructor name="massDistributionTotal_"/>
    !!]
    ! Catch non-positive speeds.
    if (speed > 0.0d0) then
       ! Find the shock timescale (i.e. crossing time in the radial direction).
       timescaleShock=+megaParsec &
            &         /kilo       &
            &         /gigaYear   &
            &         *radius     &
            &         /speed
       ! Compute the heating rate.
       heatingRateNormalized=+self%epsilon                                          &
            &                /(                                                     &
            &                  +1.0d0                                               &
            &                  +(                                                   &
            &                    +timescaleShock                                    &
            &                    *orbitalFrequencySatellite                         &
            &                   )**2                                                &
            &                 )**self%gamma                                         &
            &                /3.0d0                                                 &
            &                *tidalTensor%doubleContract(tidalTensorPathIntegrated) &
            &                *(kilo*gigaYear/megaParsec)**2
       ! Limit the heating rate to be non-negative.
       gnedin1999HeatingRate=max(heatingRateNormalized,0.0d0)
    else
       ! Speed is non-positive - assume zero heating rate.
       gnedin1999HeatingRate=0.0d0
    end if
    return
  end function gnedin1999HeatingRate


