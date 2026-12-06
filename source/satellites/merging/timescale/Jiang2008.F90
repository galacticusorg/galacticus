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
  Implements calculations of satellite merging times using the :cite:t:`jiang_fitting_2008` method.
  !!}

  use :: Dark_Matter_Halo_Scales , only : darkMatterHaloScaleClass
  use :: Dark_Matter_Profiles_DMO, only : darkMatterProfileDMOClass

  !![
  <satelliteMergingTimescales name="satelliteMergingTimescalesJiang2008" docformat="rst">
   <description>
   A satellite merging timescales class which computes merging timescales using the dynamical friction calibration of
   :cite:t:`jiang_fitting_2008`, in the form of their equation 8 which includes the dependence on the radius,
   :math:`r_\mathrm{c}`, of the circular orbit with the same energy as the satellite's orbit:

   .. math::

      T_\mathrm{merge} = \frac{0.90\epsilon^{0.47}+0.60}{2C} \frac{M_\mathrm{host}/M_\mathrm{sat}}{\ln(1+M_\mathrm{host}/M_\mathrm{sat})} \frac{\sqrt{r_\mathrm{vir} r_\mathrm{c}}}{V_\mathrm{vir}},

   where :math:`\epsilon` is the orbital circularity, and :math:`C=0.43`. :cite:t:`jiang_fitting_2008` find that their fitting
   formula does not perfectly capture the results of N-body simulations, instead showing a scatter in the ratio
   :math:`T_\mathrm{fit}/T_\mathrm{sim}` where :math:`T_\mathrm{fit}` is the merging time from their fitting formula and
   :math:`T_\mathrm{sim}` is that measured from their N-body simulation. Furthermore, they show that the distribution of
   :math:`T_\mathrm{fit}/T_\mathrm{sim}` is well described by a log-normal with dispersion (in
   :math:`\log[T_\mathrm{fit}/T_\mathrm{sim}]`) of :math:`\sigma=0.4`. Random perturbations can be applied to the merger times
   returned by this implementation by setting :math:`\sigma=`\ ``[scatter]``\ :math:`&gt;0` which will cause the merger time to be
   drawn from a log-normal distribution of width :math:`\sigma` with median equal to :math:`T_\mathrm{fit}`.
   </description>
  </satelliteMergingTimescales>
  !!]
  type, extends(satelliteMergingTimescalesClass) :: satelliteMergingTimescalesJiang2008
     !!{RST
     A class implementing the :cite:t:`jiang_fitting_2008` method for satellite merging timescales.
     !!}
     private
     class          (darkMatterHaloScaleClass ), pointer :: darkMatterHaloScale_  => null()
     class          (darkMatterProfileDMOClass), pointer :: darkMatterProfileDMO_ => null()
     double precision                                    :: timescaleMultiplier
     ! Scatter (in log(T_merge)) to add to the merger times.
     double precision                                    :: scatter
   contains
     final     ::                     jiang2008Destructor
     procedure :: timeUntilMerging => jiang2008TimeUntilMerging
  end type satelliteMergingTimescalesJiang2008

  interface satelliteMergingTimescalesJiang2008
     !!{RST
     Constructors for the :cite:t:`jiang_fitting_2008` merging timescale class.
     !!}
     module procedure jiang2008ConstructorParameters
     module procedure jiang2008ConstructorInternal
  end interface satelliteMergingTimescalesJiang2008

contains

  function jiang2008ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :cite:t:`jiang_fitting_2008` merging timescale class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (satelliteMergingTimescalesJiang2008)                :: self
    type            (inputParameters                    ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass           ), pointer       :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass          ), pointer       :: darkMatterProfileDMO_
    double precision                                                     :: scatter              , timescaleMultiplier

    !![
    <componentPropertyAssert class="basic" properties="mass" require="gettable"/>
    <inputParameter docformat="rst">
      <name>timescaleMultiplier</name>
      <defaultValue>0.75d0</defaultValue>
      <description>
      A multiplier for the merging timescale in dynamical friction timescale calculations. The default, 0.75, is a calibration of the Galacticus galaxy formation model, so by default the timescale is 0.75 times that given by the published formula; set this parameter to 1 to recover the published formula.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>scatter</name>
      <defaultValue>0.0d0</defaultValue>
      <description>
      Specifies whether or not to add random scatter to the dynamical friction timescales in the ``Jiang2008`` satellite merging time implementation.
      </description>
      <source>parameters</source>
      <minimum>0.0</minimum>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"  name="darkMatterHaloScale_"  source="parameters"/>
    <objectBuilder class="darkMatterProfileDMO" name="darkMatterProfileDMO_" source="parameters"/>
    !!]
    self=satelliteMergingTimescalesJiang2008(timescaleMultiplier,scatter,darkMatterHaloScale_,darkMatterProfileDMO_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_" />
    <objectDestructor name="darkMatterProfileDMO_"/>
    !!]
    return
  end function jiang2008ConstructorParameters

  function jiang2008ConstructorInternal(timescaleMultiplier,scatter,darkMatterHaloScale_,darkMatterProfileDMO_) result(self)
    !!{RST
    Constructor for the :cite:t:`jiang_fitting_2008` merging timescale class.
    !!}
    implicit none
    type            (satelliteMergingTimescalesJiang2008)                        :: self
    double precision                                     , intent(in   )         :: timescaleMultiplier  , scatter
    class           (darkMatterHaloScaleClass           ), intent(in   ), target :: darkMatterHaloScale_
    class           (darkMatterProfileDMOClass          ), intent(in   ), target :: darkMatterProfileDMO_
    !![
    <constructorAssign variables="timescaleMultiplier, scatter, *darkMatterHaloScale_, *darkMatterProfileDMO_"/>
    !!]

    return
  end function jiang2008ConstructorInternal

  subroutine jiang2008Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`satelliteMergingTimescalesJiang2008` satellite merging timescale class.
    !!}
    implicit none
    type(satelliteMergingTimescalesJiang2008), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_" />
    <objectDestructor name="self%darkMatterProfileDMO_"/>
    !!]
    return
  end subroutine jiang2008Destructor

  double precision function jiang2008TimeUntilMerging(self,node,orbit)
    !!{RST
    Return the timescale for merging satellites using the :cite:t:`jiang_fitting_2008` method.
    !!}
    use :: Error             , only : Error_Report
    use :: Galacticus_Nodes  , only : nodeComponentBasic                              , treeNode
    use :: Mass_Distributions, only : massDistributionClass
    use :: Satellite_Orbits  , only : Satellite_Orbit_Equivalent_Circular_Orbit_Radius, errorCodeNoEquivalentOrbit, errorCodeOrbitUnbound, errorCodeSuccess
    implicit none
    class           (satelliteMergingTimescalesJiang2008), intent(inout) :: self
    type            (treeNode                           ), intent(inout) :: node
    type            (keplerOrbit                        ), intent(inout) :: orbit
    type            (treeNode                           ), pointer       :: nodeHost
    class           (nodeComponentBasic                 ), pointer       :: basicHost                            , basic
    class           (massDistributionClass              ), pointer       :: massDistribution_
    logical                                              , parameter     :: acceptUnboundOrbits          =.false.

    ! Fitting parameters from equation 8 of Jiang et al. (2008), the form of their fitting formula which includes the dependence
    ! on the radius of the equivalent circular orbit. (Their equation 5 omits that dependence, and has a=0.94, b=0.60.)
    double precision                                     , parameter     :: C                            =0.43d0 , a            =0.90d0, &
         &                                                                  b                            =0.47d0 , d            =0.60d0
    integer                                                              :: errorCode
    double precision                                                     :: equivalentCircularOrbitRadius        , massRatio           , &
         &                                                                  orbitalCircularity                   , radialScale         , &
         &                                                                  velocityScale

    ! Find the host node.
    if (node%isSatellite()) then
       nodeHost => node%parent
    else
       nodeHost => node%parent%firstChild
    end if
    ! Get the equivalent circular orbit.
    equivalentCircularOrbitRadius=Satellite_Orbit_Equivalent_Circular_Orbit_Radius(nodeHost,orbit,self%darkMatterHaloScale_,self%darkMatterProfileDMO_,errorCode)
    ! Check error codes.
    select case (errorCode)
    case (errorCodeOrbitUnbound     )
       jiang2008TimeUntilMerging=satelliteMergeTimeInfinite
       return
    case (errorCodeNoEquivalentOrbit)
       ! Circularity is not defined. Assume instantaneous merging.
       jiang2008TimeUntilMerging=0.0d0
       return
    case (errorCodeSuccess          )
    case default
       call Error_Report('unrecognized error code'//{introspection:location})
    end select
    ! Get velocity scale.
    velocityScale=self%darkMatterHaloScale_%velocityVirial(nodeHost)
    radialScale  =self%darkMatterHaloScale_%radiusVirial  (nodeHost)
    ! Compute orbital circularity.
    massDistribution_  =>  self             %darkMatterProfileDMO_%get            (nodeHost                     )
    orbitalCircularity =  +orbit                                  %angularMomentum(                             ) &
         &                /massDistribution_                      %rotationCurve  (equivalentCircularOrbitRadius) &
         &                /equivalentCircularOrbitRadius
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    ! Compute mass ratio (mass in host [not including satellite if the node is already a satellite] divided by mass in satellite).
    basic     =>  node     %basic()
    basicHost =>  nodeHost %basic()
    if (node%isSatellite()) then
       massRatio=+basicHost%mass () &
            &    /basic    %mass () &
            &    -1.0d0
    else
       massRatio=+basicHost%mass () &
            &    /basic    %mass ()
    end if
    ! Check for a non-zero mass ratio.
    if (massRatio <= 0.0d0) then
       ! Assume zero merging time as the satellite is as massive as the host.
       jiang2008TimeUntilMerging=0.0d0
    else
       ! Compute dynamical friction timescale, using equation 8 of Jiang et al. (2008). (The dynamical timescale is r_vir/V_vir,
       ! so that the factor √(r_c/r_vir) gives their √(r_vir r_c)/V_c.)
       jiang2008TimeUntilMerging=+self%timescaleMultiplier                               &
            &                    *self%darkMatterHaloScale_%timescaleDynamical(nodeHost) &
            &                    *sqrt(equivalentCircularOrbitRadius/radialScale)        &
            &                    *((a*(orbitalCircularity**b)+d)/2.0d0/C)                &
            &                    *          massRatio                                    &
            &                    /log(1.0d0+massRatio)
       ! Add scatter if necessary.
       if (self%scatter > 0.0d0)                                                                          &
            & jiang2008TimeUntilMerging=+jiang2008TimeUntilMerging                                        &
            &                           *exp(                                                             &
            &                                +self%scatter                                                &
            &                                *node%hostTree%randomNumberGenerator_%standardNormalSample() &
            &                               )
    end if
    return
  end function jiang2008TimeUntilMerging
