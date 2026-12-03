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

  !!{RST
  Implements a class for ram pressure stripping of hot halos based on the methods of :cite:t:`font_colours_2008`.
  !!}

  use :: Dark_Matter_Halo_Scales                  , only : darkMatterHaloScaleClass
  use :: Circumgalactic_Medium_Ram_Pressure_Forces, only : circumgalacticMediumRamPressureForce , circumgalacticMediumRamPressureForceClass
  use :: Kind_Numbers                             , only : kind_int8
  use :: Root_Finder                              , only : rootFinder
  use :: Mass_Distributions                       , only : massDistributionClass

  !![
  <circumgalacticMediumRamPressureStripping name="circumgalacticMediumRamPressureStrippingFont2008" docformat="rst">
   <description>
   A hot halo ram pressure stripping class based on the methods of :cite:t:`font_colours_2008`. Specifically, the radius, :math:`r_\mathrm{rp}`, is computed as the solution of

   .. math::

      \alpha_\mathrm{rp} {\mathrm{G} M_\mathrm{satellite}(r_\mathrm{rp}) \rho_\mathrm{hot, satellite}(r_\mathrm{rp}) \over
      r_\mathrm{rp} } = \mathcal{F}_\mathrm{ram, hot, host},

   where :math:`M_\mathrm{satellite}(r)` is the total mass of the satellite within radius :math:`r`,
   :math:`\mathcal{F}_\mathrm{ram, hot, host}` is the ram pressure force due to the hot halo (computed using the selected hot halo
   ram pressure force method; see :galacticus-class:`circumgalacticMediumRamPressureForce`). The parameter
   :math:`\alpha_\mathrm{rp}=`\ ``[formFactor]`` is a geometric factor of order unity.
   </description>
  </circumgalacticMediumRamPressureStripping>
  !!]
  type, extends(circumgalacticMediumRamPressureStrippingClass) :: circumgalacticMediumRamPressureStrippingFont2008
     !!{RST
     Implementation of a hot halo ram pressure stripping class based on the methods of :cite:t:`font_colours_2008`.
     !!}
     private
     class           (darkMatterHaloScaleClass                 ), pointer :: darkMatterHaloScale_                  => null()
     class           (circumgalacticMediumRamPressureForceClass), pointer :: circumgalacticMediumRamPressureForce_ => null()
     double precision                                                     :: formFactor
     logical                                                              :: solverFailureIsFatal
     integer         (kind_int8                   )                       :: uniqueIDLast                          =  -1
     double precision                                                     :: radiusLast                            =  -1.0d0
     type            (rootFinder                  )                       :: finder
   contains
     final     ::                   font2008Destructor
     procedure :: radiusStripped => font2008RadiusStripped
  end type circumgalacticMediumRamPressureStrippingFont2008

  interface circumgalacticMediumRamPressureStrippingFont2008
     !!{RST
     Constructors for the :galacticus-class:`circumgalacticMediumRamPressureStrippingFont2008` hot halo ram pressure stripping class.
     !!}
     module procedure font2008ConstructorParameters
     module procedure font2008ConstructorInternal
  end interface circumgalacticMediumRamPressureStrippingFont2008

  ! Global variables used in root finding.
  class           (circumgalacticMediumRamPressureStrippingFont2008), pointer :: self_
  type            (treeNode                                        ), pointer :: node_
  class           (massDistributionClass                           ), pointer :: massDistribution__, massDistributionGas__
  double precision                                                            :: forceRamPressure
  !$omp threadprivate(self_,node_,forceRamPressure,massDistribution__, massDistributionGas__)

contains

  function font2008ConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingFont2008` hot halo ram pressure stripping class which builds the object from a parameter set.
    !!}
    use :: Input_Parameters, only : inputParameter, inputParameters
    implicit none
    type            (circumgalacticMediumRamPressureStrippingFont2008)                :: self
    type            (inputParameters                                 ), intent(inout) :: parameters
    class           (darkMatterHaloScaleClass                        ), pointer       :: darkMatterHaloScale_
    class           (circumgalacticMediumRamPressureForceClass       ), pointer       :: circumgalacticMediumRamPressureForce_
    double precision                                                                  :: formFactor
    logical                                                                           :: solverFailureIsFatal
    
    !![
    <inputParameter docformat="rst">
      <name>formFactor</name>
      <defaultValue>2.0d0</defaultValue>
      <description>
      The form factor appearing in the gravitational binding force (per unit area) in the ram pressure stripping model of :cite:author:`font_colours_2008` (:cite:year:`font_colours_2008`; their eqn. 4).
      </description>
      <source>parameters</source>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>solverFailureIsFatal</name>
      <defaultValue>.true.</defaultValue>
      <description>
      If true, failure to bracket the ram pressure radius is fatal.
      </description>
      <source>parameters</source>
    </inputParameter>
    <objectBuilder class="darkMatterHaloScale"                  name="darkMatterHaloScale_"                  source="parameters"/>
    <objectBuilder class="circumgalacticMediumRamPressureForce" name="circumgalacticMediumRamPressureForce_" source="parameters"/>
    !!]
    self=circumgalacticMediumRamPressureStrippingFont2008(formFactor,solverFailureIsFatal,darkMatterHaloScale_,circumgalacticMediumRamPressureForce_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="darkMatterHaloScale_"                 />
    <objectDestructor name="circumgalacticMediumRamPressureForce_"/>
    !!]
    return
  end function font2008ConstructorParameters

  function font2008ConstructorInternal(formFactor,solverFailureIsFatal,darkMatterHaloScale_,circumgalacticMediumRamPressureForce_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingFont2008` hot halo ram pressure stripping class.
    !!}
    implicit none
    type            (circumgalacticMediumRamPressureStrippingFont2008)                        :: self
    class           (darkMatterHaloScaleClass                        ), intent(in   ), target :: darkMatterHaloScale_
    class           (circumgalacticMediumRamPressureForceClass       ), intent(in   ), target :: circumgalacticMediumRamPressureForce_
    double precision                                                  , intent(in   )         :: formFactor
    logical                                                           , intent(in   )         :: solverFailureIsFatal
    double precision                                                  , parameter             :: toleranceAbsolute                    =0.0d+0, toleranceRelative=1.0d-3
    !![
    <constructorAssign variables="formFactor, solverFailureIsFatal, *darkMatterHaloScale_, *circumgalacticMediumRamPressureForce_"/>
    !!]

    ! Solver for the ram pressure stripping radius.
    self%finder=rootFinder(                                        &
         &                 rootFunction     =font2008RadiusSolver, &
         &                 toleranceAbsolute=toleranceAbsolute   , &
         &                 toleranceRelative=toleranceRelative     &
         &                )
    return
  end function font2008ConstructorInternal

  subroutine font2008Destructor(self)
    !!{RST
    Destructor for the :galacticus-class:`circumgalacticMediumRamPressureStrippingFont2008` hot halo ram pressure stripping class.
    !!}
    implicit none
    type(circumgalacticMediumRamPressureStrippingFont2008), intent(inout) :: self

    !![
    <objectDestructor name="self%darkMatterHaloScale_"                 />
    <objectDestructor name="self%circumgalacticMediumRamPressureForce_"/>
    !!]
    return
  end subroutine font2008Destructor

  double precision function font2008RadiusStripped(self,node)
    !!{RST
    Return the ram pressure stripping radius due to the hot halo using the model of :cite:t:`font_colours_2008`.
    !!}
    use :: Display                   , only : displayMessage           , verbosityLevelSilent
    use :: Error                     , only : Error_Report             , errorStatusSuccess           , GSL_Error_Details
    use :: Root_Finder               , only : rangeExpandMultiplicative, rangeExpandSignExpectNegative, rangeExpandSignExpectPositive
    use :: String_Handling           , only : operator(//)
    use :: Functions_Global          , only : State_Retrieve_          , State_Store_                 , mergerTreeStateStore_        , State_Set_
    use :: Galactic_Structure_Options, only : componentTypeAll         , massTypeAll                  , componentTypeCGM             , massTypeGaseous

    implicit none
    class           (circumgalacticMediumRamPressureStrippingFont2008), intent(inout), target :: self
    type            (treeNode                                        ), intent(inout), target :: node
    double precision                                                  , parameter             :: radiusSmallestOverRadiusVirial=1.0d-6
    double precision                                                  , parameter             :: radiusTolerance               =1.0d-1
    double precision                                                                          :: radiusVirial                         , radiusVirialRoot, &
         &                                                                                       radiusSmallRoot
    integer                                                                      ::              status                               , line
    type            (varying_string                     ), save                  ::              message                              , reason          , &
         &                                                                                       file
    !$omp threadprivate(message,reason,file)
    integer                                                                      :: attempt
    character       (len=16                             )                        :: label

    ! Get the virial radius of the satellite.
    radiusVirial=self%darkMatterHaloScale_%radiusVirial(node)
    ! Test whether node is a satellite.
    if (node%isSatellite().and.node%isPhysicallyPlausible) then
       ! Set a pointer to the satellite node.
       self_                 => self
       node_                 => node
       ! Make two attempts to find a solution. Very occasionally, something can change during our root seeking (e.g. a
       ! retabulation may occur), leading to a failure to bracket the root. If this happens, make a second attempt (at which point
       ! any tabulations should be fully updated). If that also fails, we either give up an accept the best solution we have, or
       ! report an error.
       !
       ! Pinning tabulation ranges to an absolute lattice is what would make this retry unnecessary, since a retabulation would
       ! then leave previously computed values untouched and so could not invalidate a bracket. That is not yet sufficient here:
       ! the root function below evaluates the *composite* mass distribution, and several of its components still choose their
       ! range from the first request and rebuild wholesale - `mass_distributions/spherical/Sersic.F90`,
       ! `mass_distributions/cylindrical/exponential_disk.F90`, `mass_distributions/spherical/heated/monotonic.F90`, the
       ! accretion flow profiles, and, by way of the gas density, `circumgalactic_medium/mass_distribution/cored/core_radius/growing.F90`.
       ! Retire this retry once those are pinned, and not before.
       do attempt=1,2
          ! Get the hot halo mass distributions.
          massDistribution__    => node%massDistribution(componentTypeAll,massTypeAll    )
          massDistributionGas__ => node%massDistribution(componentTypeCGM,massTypeGaseous)
          ! Get the ram pressure force due to the hot halo.
          forceRamPressure      =  self%circumgalacticMediumRamPressureForce_%force(node)
          ! Find the radial range within which the ram pressure radius must lie.
          radiusVirialRoot=font2008RadiusSolver(radiusVirial)
          if      (radiusVirialRoot >= 0.0d0) then
             ! The ram pressure force is not sufficiently strong to strip even at the satellite virial radius - simply return the
             ! virial radius as the stripping radius in this case.
             font2008RadiusStripped=radiusVirial
             status                =errorStatusSuccess
          else
             radiusSmallRoot=font2008RadiusSolver(radiusSmallestOverRadiusVirial*radiusVirial)
             if (radiusSmallRoot <= 0.0d0) then
                ! The ram pressure force can strip to (essentially) arbitrarily small radii.
                font2008RadiusStripped=0.0d0
                status                =errorStatusSuccess
             else
                ! If we have a previously found radius, and if the node is the same as the previous node for which this function was
                ! called, then use that previous radius as a guess for the new solution. Note that we do not reset the previous
                ! radius between ODE steps (i.e. we do not make use of "calculationReset" events to reset the radius) as we
                ! specifically want to retain knowledge from the previous step.
                if (self%radiusLast > 0.0d0 .and. node%uniqueID() == self%uniqueIDLast) then
                   call self%finder%rangeExpand(                                                                                                   &
                        &                       rangeExpandDownward          =0.9d0                                                              , &
                        &                       rangeExpandUpward            =1.1d0                                                              , &
                        &                       rangeExpandType              =rangeExpandMultiplicative                                          , &
                        &                       rangeDownwardLimit           =radiusSmallestOverRadiusVirial*radiusVirial/(1.0d0+radiusTolerance), &
                        &                       rangeUpwardLimit             =                               radiusVirial*(1.0d0+radiusTolerance), &
                        &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive                                      , &
                        &                       rangeExpandUpwardSignExpect  =rangeExpandSignExpectNegative                                        &
                        &                      )
                else
                   call self%finder%rangeExpand(                                                                                                   &
                        &                       rangeExpandDownward          =0.5d0                                                              , &
                        &                       rangeExpandType              =rangeExpandMultiplicative                                          , &
                        &                       rangeDownwardLimit           =radiusSmallestOverRadiusVirial*radiusVirial/(1.0d0+radiusTolerance), &
                        &                       rangeExpandDownwardSignExpect=rangeExpandSignExpectPositive                                        &
                        &                      )
                   self%radiusLast  =radiusVirial
                   self%uniqueIDLast=node%uniqueID()
                end if
                font2008RadiusStripped=min(self%finder%find(rootGuess=min(self%radiusLast,radiusVirial),status=status),radiusVirial)
                if (status /= errorStatusSuccess .and. attempt == 2) then
                   message='virial radius / root function at virial radius = '
                   write (label,'(e12.6)') radiusVirial
                   message=message//trim(adjustl(label))
                   write (label,'(e12.6)') radiusVirialRoot
                   message=message//" / "//trim(adjustl(label))
                   write (label,'(e12.6)') font2008RadiusSolver(radiusVirial*(1.0d0+radiusTolerance))
                   message=message//" : "//trim(adjustl(label))
                   call displayMessage(message,verbosityLevelSilent)
                   message='small radius / root function at small radius = '
                   write (label,'(e12.6)') radiusSmallestOverRadiusVirial*radiusVirial
                   message=message//trim(adjustl(label))
                   write (label,'(e12.6)') radiusSmallRoot
                   message=message//" / "//trim(adjustl(label))
                   write (label,'(e12.6)') font2008RadiusSolver(radiusSmallestOverRadiusVirial*radiusVirial/(1.0d0+radiusTolerance))
                   message=message//" : "//trim(adjustl(label))
                   call displayMessage(message,verbosityLevelSilent)
                   select case (status)
                   case (errorStatusOutOfRange)
                      call displayMessage('could not bracket the root',verbosityLevelSilent)
                      call node_%serializeASCII()
                      if (.not.self%solverFailureIsFatal) then
                         call displayMessage('root finding failed'//{introspection:location})
                         ! Take the limit closest to the root.
                         if     (                                                                        &
                              &   abs(font2008RadiusSolver(radiusSmallestOverRadiusVirial*radiusVirial)) &
                              &  <                                                                       &
                              &   abs(font2008RadiusSolver(                               radiusVirial)) &
                              & ) then
                            font2008RadiusStripped=radiusSmallestOverRadiusVirial*radiusVirial
                         else
                            font2008RadiusStripped=                               radiusVirial
                         end if
                      end if
                   case default
                      call GSL_Error_Details(reason,file,line,status)
                      call displayMessage(var_str('GSL error ')//status//': "'//reason//'" at line '//line//' of file "'//file//'"',verbosityLevelSilent)
                   end select
                   if     (                                 &
                        &   self%solverFailureIsFatal       &
                        &  .or.                             &
                        &   status /= errorStatusOutOfRange &
                        & ) then                   
                      message="save state due to failure of circumgalacticMediumRamPressureStrippingFont2008 radius solver"
                      call State_Set_           (var_str('debugState'))
                      call State_Store_         (message)
                      call mergerTreeStateStore_(node_%hostTree,'storedTree.dat')
                      call Error_Report         ('root finding failed'//{introspection:location})
                   end if
                end if
                if (status == errorStatusSuccess .or. attempt == 2) self%radiusLast=font2008RadiusStripped
             end if
          end if
          !![
	  <objectDestructor name="massDistribution__"   />
	  <objectDestructor name="massDistributionGas__"/>
          !!]
          if (status == errorStatusSuccess) exit
       end do
    else
       ! If node is not a satellite, or is not physically plausible, return a ram pressure stripping radius equal to the virial radius.
       font2008RadiusStripped=radiusVirial
    end if
    return
  end function font2008RadiusStripped

  double precision function font2008RadiusSolver(radius)
    !!{RST
    Root function used in finding the ram pressure stripping radius.
    !!}
    use :: Numerical_Constants_Astronomical, only : gravitationalConstant_internal
    use :: Mass_Distributions              , only : massDistributionClass
    use :: Coordinates                     , only : coordinateSpherical           , assignment(=)
    implicit none
    double precision                     , intent(in   ) :: radius
    type            (coordinateSpherical)                :: coordinates
    double precision                                     :: massEnclosed  , forceBindingGravitational, &
         &                                                  densityHotHalo

    ! Get the hot halo mass distribution.
    coordinates              =  [radius,0.0d0,0.0d0]
    densityHotHalo           =  massDistributionGas__%density(coordinates)
    if (densityHotHalo > 0.0d0) then
       massEnclosed             =+massDistribution__%massEnclosedBySphere(radius)
       forceBindingGravitational=+self_%formFactor               &
            &                    *gravitationalConstant_internal &
            &                    *massEnclosed                   &
            &                    *densityHotHalo                 &
            &                    /radius
    else
       forceBindingGravitational=0.0d0
    end if
    if (forceBindingGravitational >= 0.0d0) then
       font2008RadiusSolver=forceBindingGravitational-forceRamPressure
    else
       font2008RadiusSolver=                         -forceRamPressure
    end if
    return
  end function font2008RadiusSolver
