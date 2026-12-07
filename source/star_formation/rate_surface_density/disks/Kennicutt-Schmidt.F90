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
  Implementation of a the Kennicutt-Schmidt star formation rate surface density for galactic disks.
  !!}

  use :: Kind_Numbers, only : kind_int8

  !![
  <starFormationRateSurfaceDensityDisks name="starFormationRateSurfaceDensityDisksKennicuttSchmidt" docformat="rst">
   <description>
   A star formation rate surface density class which assumes that the Kennicutt-Schmidt law holds :cite:p:`schmidt_rate_1959,kennicutt_global_1998`:

   .. math::

      \dot{\Sigma}_\star = A \left({\Sigma_\mathrm{H} \over \mathrm{M}_\odot \hbox{pc}^{-2}} \right)^N,

   where :math:`A=`\ ``[normalization]`` and :math:`N=`\ ``[exponent]`` are parameters. Optionally, if the ``[truncate]`` parameter is set to true, then the star formation rate is truncated below a critical surface density such that

   .. math::

      \dot{\Sigma}_\star = \left\{ \begin{array}{ll} A \left({\Sigma_\mathrm{H} \over \mathrm{M}_\odot \hbox{pc}^{-2}} \right)^N &amp;
      \hbox{ if } \Sigma_\mathrm{gas,disk} &gt; \Sigma_\mathrm{crit} \\ A \left({\Sigma_\mathrm{H} \over \mathrm{M}_\odot \hbox{pc}^{-2}}
      \right)^N \left(\Sigma_\mathrm{gas,disk}/\Sigma_\mathrm{crit}\right)^\alpha &amp; \hbox{ otherwise.} \end{array} \right.

   Here, :math:`\alpha=`\ ``[exponentTruncated]`` and :math:`\Sigma_\mathrm{crit}` is a critical surface density for star formation which we specify as

   .. math::

      \Sigma_\mathrm{crit} = {q_\mathrm{crit} \kappa \sigma_\mathrm{gas} \over \pi \G},

   where :math:`\kappa` is the epicyclic frequency in the disk, :math:`\sigma_\mathrm{gas}` is the velocity dispersion of gas in the disk and :math:`q_\mathrm{crit}=`\ ``[toomreParameterCritical]`` is a dimensionless constant of order unity which controls where the critical density occurs. We assume that :math:`\sigma_\mathrm{gas}` is a constant equal to ``[velocityDispersionDiskGas]`` and that the disk has a flat rotation curve such that :math:`\kappa = \sqrt{2} V/R`.
   </description>
  </starFormationRateSurfaceDensityDisks>
  !!]
  type, extends(starFormationRateSurfaceDensityDisksClass) :: starFormationRateSurfaceDensityDisksKennicuttSchmidt
     !!{RST
     Implementation of a Kennicutt-Schmidt star formation rate surface density for galactic disks.
     !!}
     private
     double precision            :: normalization               , exponent                 , &
          &                         exponentTruncated           , velocityDispersionDiskGas, &
          &                         toomreParameterCritical
     logical                     :: truncate
     integer         (kind_int8) :: lastUniqueID
     logical                     :: factorsComputed
     double precision            :: surfaceDensityCriticalFactor, hydrogenMassFraction
   contains
     !![
     <methods docformat="rst">
       <method description="Reset memoized calculations." method="calculationReset" />
     </methods>
     !!]
     final     ::                     kennicuttSchmidtDestructor
     procedure :: autoHook         => kennicuttSchmidtAutoHook
     procedure :: calculationReset => kennicuttSchmidtCalculationReset
     procedure :: rate             => kennicuttSchmidtRate
  end type starFormationRateSurfaceDensityDisksKennicuttSchmidt

  interface starFormationRateSurfaceDensityDisksKennicuttSchmidt
     !!{RST
     Constructors for the :galacticus-class:`starFormationRateSurfaceDensityDisksKennicuttSchmidt` star formation surface density rate in disks class.
     !!}
     module procedure kennicuttSchmidtConstructorParameters
     module procedure kennicuttSchmidtConstructorInternal
  end interface starFormationRateSurfaceDensityDisksKennicuttSchmidt

contains

  function kennicuttSchmidtConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKennicuttSchmidt` star formation surface density rate in disks class which takes a parameter set as input.
    !!}
    use :: Error, only : Error_Report
    implicit none
    type            (starFormationRateSurfaceDensityDisksKennicuttSchmidt)                :: self
    type            (inputParameters                                     ), intent(inout) :: parameters
    double precision                                                                      :: normalization          , exponent                 , &
         &                                                                                   exponentTruncated      , velocityDispersionDiskGas, &
         &                                                                                   toomreParameterCritical
    logical                                                                               :: truncate

    !![
    <inputParameter docformat="rst">
      <name>normalization</name>
      <defaultSource>
      :cite:p:`kennicutt_global_1998`
      </defaultSource>
      <defaultValue>0.147d0</defaultValue>
      <description>
      The normalization of the Kennicutt-Schmidt star formation law [:math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}`\ pc\ :math:`^{-2}`]. The default value is that of :cite:t:`kennicutt_global_1998` (his eqn. 4; :math:`2.5\times 10^{-4}\,\mathrm{M}_\odot\,\hbox{yr}^{-1}\,\hbox{kpc}^{-2}`, equivalent to :math:`0.25\,\mathrm{M}_\odot\,\hbox{Gyr}^{-1}\,\hbox{pc}^{-2}`), divided by a factor of :math:`1.7` to convert from the Salpeter :term:`IMF` assumed by :cite:author:`kennicutt_global_1998` to a Chabrier :term:`IMF`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponent</name>
      <defaultSource>
      :cite:p:`kennicutt_global_1998`
      </defaultSource>
      <defaultValue>1.400d0</defaultValue>
      <description>
      The power-law exponent :math:`N` in the Kennicutt-Schmidt star formation law :math:`\dot{\Sigma}_\star \propto \Sigma_\mathrm{H}^N`, with a default value of 1.4 from :cite:t:`kennicutt_global_1998`.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>truncate</name>
      <defaultValue>.true.</defaultValue>
      <description>
      Specifies whether or not to truncate star formation below a critical surface density in disks.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>exponentTruncated</name>
      <defaultValue>6.0d0</defaultValue>
      <description>
      The exponent of the :math:`\Sigma_\mathrm{gas}/\Sigma_\mathrm{crit}` term used in truncating the Kennicutt-Schmidt star formation law.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>velocityDispersionDiskGas</name>
      <defaultSource>
      :cite:p:`kennicutt_star_1989`
      </defaultSource>
      <defaultValue>6.0d0</defaultValue>
      <description>
      The velocity dispersion of gas in galactic disks (in km/s), used to compute the critical gas surface density :math:`\Sigma_\mathrm{crit}` for Toomre stability and truncation of the Kennicutt-Schmidt star formation law at low surface densities. The default is the value adopted by :cite:t:`kennicutt_star_1989` in determining the critical surface density, and so should be changed together with ``[toomreParameterCritical]``.
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>toomreParameterCritical</name>
      <defaultSource>
      :cite:p:`kennicutt_star_1989`
      </defaultSource>
      <defaultValue>0.6264485350908219d0</defaultValue>
      <description>
      The dimensionless critical Toomre stability parameter :math:`q_\mathrm{crit}` that sets the threshold gas surface density :math:`\Sigma_\mathrm{crit} = q_\mathrm{crit}\kappa\sigma_\mathrm{gas}/(\pi G)` below which star formation is suppressed in disks. :cite:t:`kennicutt_star_1989` find :math:`\Sigma_\mathrm{crit} = \alpha \kappa \sigma_\mathrm{gas}/(3.36 G)` with :math:`\alpha=0.67` for :math:`\sigma_\mathrm{gas}=6` km/s, comparing it with the total gas surface density (hydrogen plus other elements), as is done here; the default is the equivalent value, :math:`q_\mathrm{crit} = 0.67 \pi/3.36`. Only the product :math:`q_\mathrm{crit} \sigma_\mathrm{gas}` affects the critical surface density, so this should be changed together with ``[velocityDispersionDiskGas]``.
      </description>
      <source>parameters</source>
    </inputParameter>
    !!]
    self=starFormationRateSurfaceDensityDisksKennicuttSchmidt(normalization,exponent,truncate,exponentTruncated,velocityDispersionDiskGas,toomreParameterCritical)
    !![
    <inputParametersValidate source="parameters"/>
    !!]
    return
  end function kennicuttSchmidtConstructorParameters

  function kennicuttSchmidtConstructorInternal(normalization,exponent,truncate,exponentTruncated,velocityDispersionDiskGas,toomreParameterCritical) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKennicuttSchmidt` star formation surface density rate in disks class.
    !!}
    use :: Numerical_Constants_Prefixes, only : mega
    implicit none
    type            (starFormationRateSurfaceDensityDisksKennicuttSchmidt)                :: self
    double precision                                                      , intent(in   ) :: normalization          , exponent                 , &
         &                                                                                   exponentTruncated      , velocityDispersionDiskGas, &
         &                                                                                   toomreParameterCritical
    logical                                                               , intent(in   ) :: truncate
    !![
    <constructorAssign variables="normalization, exponent, truncate, exponentTruncated, velocityDispersionDiskGas, toomreParameterCritical"/>
    !!]

    self%lastUniqueID   =-1_kind_int8
    self%factorsComputed=.false.
    ! Renormalize the Kennicutt-Schmidt relation to our internal units.
    self%normalization=+self%normalization                &
         &             *mega**(2.0d0-2.0d0*self%exponent)
    return
  end function kennicuttSchmidtConstructorInternal

  subroutine kennicuttSchmidtAutoHook(self)
    !!{RST
    Attach to the calculation reset event.
    !!}
    use :: Events_Hooks, only : calculationResetEvent, openMPThreadBindingAllLevels
    implicit none
    class(starFormationRateSurfaceDensityDisksKennicuttSchmidt), intent(inout) :: self

    call calculationResetEvent%attach(self,kennicuttSchmidtCalculationReset,openMPThreadBindingAllLevels,label='starFormationRateSurfaceDensityDisksKennicuttSchmidt')
    return
  end subroutine kennicuttSchmidtAutoHook

  subroutine kennicuttSchmidtDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`starFormationRateSurfaceDensityDisksKennicuttSchmidt` star formation rate surface density in disks class.
    !!}
    use :: Events_Hooks, only : calculationResetEvent
    implicit none
    type(starFormationRateSurfaceDensityDisksKennicuttSchmidt), intent(inout) :: self

    if (calculationResetEvent%isAttached(self,kennicuttSchmidtCalculationReset)) call calculationResetEvent%detach(self,kennicuttSchmidtCalculationReset)
    return
  end subroutine kennicuttSchmidtDestructor

  subroutine kennicuttSchmidtCalculationReset(self,node,uniqueID)
    !!{RST
    Reset the Kennicutt-Schmidt relation calculation.
    !!}
    use :: Kind_Numbers, only : kind_int8
    implicit none
    class  (starFormationRateSurfaceDensityDisksKennicuttSchmidt), intent(inout) :: self
    type   (treeNode                                            ), intent(inout) :: node
    integer(kind_int8                                           ), intent(in   ) :: uniqueID
    !$GLC attributes unused :: node

    self%factorsComputed=.false.
    self%lastUniqueID   =uniqueID
    return
  end subroutine kennicuttSchmidtCalculationReset

  double precision function kennicuttSchmidtRate(self,node,radius)
    !!{RST
    Returns the star formation rate surface density  (in :math:`\mathrm{M}_\odot` Gyr\ :math:`^{-1}` Mpc\ :math:`^{-2}`) for star formation in the galactic disk of ``node``. The disk is assumed to obey the Kennicutt-Schmidt law:

    .. math::

       \Sigma_\star = A \left(x_\mathrm{H} {\Sigma_\mathrm{gas}\over \mathrm{M}_\odot \hbox{pc}^{-2}}\right)^N,

    where :math:`A=`\ ``[normalization]`` and :math:`N=`\ ``[exponent]``. Optionally, star formation is truncated for gas surface densities below a critical density of:

    .. math::

       \Sigma_\mathrm{crit} = {q_\mathrm{crit} \kappa \sigma_\mathrm{gas} \over \pi \G},

    where :math:`\kappa` is the epicyclic frequency in the disk, :math:`\sigma_\mathrm{gas}` is the velocity dispersion of gas in the disk and :math:`q_\mathrm{crit}=`\ ``[toomreParameterCritical]`` is a dimensionless constant of order unity which controls where the critical density occurs. :math:`\sigma_\mathrm{gas}` is assumed to be a constant equal to ``[velocityDispersionDiskGas]`` and the disk is assumed to have a flat rotation curve such that :math:`\kappa = \sqrt{2} V/R`.
    !!}
    use :: Abundances_Structure            , only : abundances
    use :: Coordinates                     , only : coordinateCylindrical         , assignment(=)
    use :: Galactic_Structure_Options      , only : componentTypeDisk             , massTypeGaseous
    use :: Galacticus_Nodes                , only : nodeComponentDisk
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Numerical_Constants_Math        , only : Pi
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    implicit none
    class           (starFormationRateSurfaceDensityDisksKennicuttSchmidt), intent(inout) :: self
    type            (treeNode                                            ), intent(inout) :: node
    double precision                                                      , intent(in   ) :: radius
    class           (nodeComponentDisk                                   ), pointer       :: disk
    class           (massDistributionClass                               ), pointer       :: massDistribution_
    type            (abundances                                          ), save          :: abundancesFuel
    !$omp threadprivate(abundancesFuel)
    double precision                                                                      :: surfaceDensityCritical, massGas, &
         &                                                                                   surfaceDensityGas
    type            (coordinateCylindrical                               )                :: coordinates

    ! Check if node differs from previous one for which we performed calculations.
    if (node%uniqueID() /= self%lastUniqueID) call self%calculationReset(node,node%uniqueID())
    ! Check if factors have been precomputed.
    if (.not.self%factorsComputed) then
       ! Get the disk properties.
       disk   => node%disk   ()
       massGas = disk%massGas()
       ! Find the hydrogen fraction in the disk gas of the fuel supply.
       abundancesFuel=disk%abundancesGas()
       call abundancesFuel%massToMassFraction(massGas)
       self%hydrogenMassFraction=abundancesFuel%hydrogenMassFraction()
       ! Compute the constant factor appearing in the critical density.
       self%surfaceDensityCriticalFactor=+self%toomreParameterCritical     &
            &                            *sqrt(2.0d0)                      &
            &                            *self%velocityDispersionDiskGas   &
            &                            *disk%velocity                 () &
            &                            /Pi                               &
            &                            /gravitationalConstant_internal
       ! Record that factors have now been computed.
       self%factorsComputed=.true.
    end if
    ! Get gas surface density.
    coordinates       =  [radius,0.0d0,0.0d0]
    massDistribution_ => node             %massDistribution(componentType=componentTypeDisk,massType=massTypeGaseous)
    surfaceDensityGas =  massDistribution_%surfaceDensity  (              coordinates                               )
    !![
    <objectDestructor name="massDistribution_"/>
    !!]
    ! Compute the star formation rate surface density.
    kennicuttSchmidtRate=+self%normalization          &
         &               *(                           &
         &                 +self%hydrogenMassFraction &
         &                 *surfaceDensityGas         &
         &                )**self%exponent
    ! Check if we are applying a truncation radius.
    if (self%truncate) then
       ! Always return zero star formation rate at zero radius, as critical density will be infinite.
       if (radius <= 0.0d0) then
          kennicuttSchmidtRate=0.0d0
          return
       end if
       ! Compute the critical density for star formation.
       surfaceDensityCritical=+self%surfaceDensityCriticalFactor &
            &                 /radius
       ! Check if gas is above the critical density. Truncate it if not.
       if (surfaceDensityGas < surfaceDensityCritical)        &
            & kennicuttSchmidtRate=+kennicuttSchmidtRate      &
            &                      *(                         &
            &                        +surfaceDensityGas       &
            &                        /surfaceDensityCritical  &
            &                       )**self%exponentTruncated
    end if
    return
  end function kennicuttSchmidtRate
