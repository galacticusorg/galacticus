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

program Tests_Comoving_Distance
  !!{RST
  Tests comoving distance calculations for various universes. Distances calculated using Python `implementation
  <http://www.astro.ucla.edu/~wright/CC.python>`_ of Ned Wright's cosmology calculator, except those for the closed universe and
  the transverse comoving distances (and the angular diameter distances between two redshifts), which were computed by direct
  numerical integration of :math:`\chi = D_\mathrm{H} \int_0^z \mathrm{d}z^\prime/E(z^\prime)` followed by the transformations to
  transverse comoving distance and to angular diameter distance given by :cite:`hogg_distance_1999` (equations 16 and 19).
  !!}
  use :: Cosmology_Functions             , only : cosmologyFunctions       , cosmologyFunctionsClass, cosmologyFunctionsMatterLambda, cosmologyFunctionsStaticUniverse
  use :: Cosmology_Functions_Options     , only : distanceTypeComoving
  use :: Cosmology_Parameters            , only : cosmologyParametersSimple, hubbleUnitsTime
  use :: Display                         , only : displayVerbositySet      , verbosityLevelStandard
  use :: Unit_Tests                      , only : Assert                   , Unit_Tests_Begin_Group , Unit_Tests_End_Group          , Unit_Tests_Finish
  use :: Numerical_Constants_Physical    , only : speedLight
  use :: Numerical_Constants_Astronomical, only : megaParsec               , gigaYear
  implicit none
  double precision                                  , dimension(8), parameter :: redshift                               =[0.1000000d0, 1.0000000d0, 3.0000000d0, 9.0000000d0,30.0000000d0,100.0000000d0,300.0000000d0,1000.0000000d0]
  double precision                                  , dimension(8), target    :: distanceEdS                            =[2.7903130d0,17.5614328d0,29.9792345d0,40.9979133d0,49.1894753d0, 53.9916697d0, 56.4991337d0,  58.0449076d0]
  double precision                                  , dimension(8), target    :: distanceOpen                           =[2.8365460d0,19.5660920d0,36.2487160d0,53.3136690d0,67.2862090d0, 75.8567320d0, 80.4014770d0,  83.2171590d0]
  double precision                                  , dimension(8), target    :: distanceCosmologicalConstant           =[2.9291813d0,23.1267935d0,44.4897529d0,64.4722404d0,79.4221370d0, 88.1893579d0, 92.7669523d0,  95.5884181d0]
  double precision                                  , dimension(8), target    :: distanceClosed                         =[2.9434271d0,23.8625591d0,46.2769158d0,66.8190427d0,81.9280594d0, 90.7259588d0, 95.3136650d0,  98.1643351d0]
  ! Transverse comoving distances. In the flat universes these are equal to the comoving distances above.
  double precision                                  , dimension(8), target    :: distanceTransverseOpen                 =[2.8395094d0,20.5530305d0,42.7556862d0,75.2801986d0,114.4181658d0,146.6628277d0,167.0671404d0,181.1640282d0]
  double precision                                  , dimension(8), target    :: distanceTransverseClosed               =[2.9429542d0,23.6113806d0,44.4608779d0,61.4225143d0,72.1043867d0, 77.4979797d0, 80.0486366d0,  81.5394928d0]
  ! Angular diameter distances from z=1 to z=3 (Hogg 1999, equation 19).
  double precision                                                , parameter :: distanceAngularRelativeEdS             =3.1044526d0, distanceAngularRelativeOpen=4.3229730d0, distanceAngularRelativeCosmologicalConstant=5.3407491d0
  double precision                                  , dimension(:), pointer   :: distance_                                                                                                                                           , distanceTransverse_
  class           (cosmologyFunctionsClass         )              , pointer   :: cosmologyFunctions_
  type            (cosmologyParametersSimple       )                          :: cosmologyParametersCosmologicalConstant                                                                                                             , cosmologyParametersOpen  , &
       &                                                                         cosmologyParametersEdS                                                                                                                              , cosmologyParametersClosed
  type            (cosmologyFunctionsMatterLambda  )              , target    :: cosmologyFunctionsCosmologicalConstant                                                                                                              , cosmologyFunctionsOpen   , &
       &                                                                         cosmologyFunctionsEdS                                                                                                                               , cosmologyFunctionsClosed
  type            (cosmologyFunctionsStaticUniverse)              , target    :: cosmologyFunctionsStatic
  character       (len=1024                        )                          :: message
  integer                                                                     :: i                                                                                                                                                   , iExpansion
  double precision                                                            :: distance                                                                                                                                            , distanceModulus          , &
       &                                                                         time                                                                                                                                                , timeLookup               , &
       &                                                                         distanceAngularRelative                                                                                                                             , timeOrigin               , &
       &                                                                         expansionFactor

  ! Set verbosity level.
  call displayVerbositySet(verbosityLevelStandard)
  ! Begin unit tests.
  call Unit_Tests_Begin_Group("Comoving distance")
  ! Cosmology functions for an Einstein-de Sitter Universe.
  !![
  <referenceConstruct object="cosmologyParametersEdS"                 >
   <constructor>
    cosmologyParametersSimple     (                                                              &amp;
     &amp;                         OmegaMatter         =1.00d0                                 , &amp;
     &amp;                         OmegaBaryon         =0.00d0                                 , &amp;
     &amp;                         OmegaDarkEnergy     =0.00d0                                 , &amp;
     &amp;                         temperatureCMB      =2.78d0                                 , &amp;
     &amp;                         HubbleConstant      =1.00d4                                   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctionsEdS"                  >
   <constructor>
    cosmologyFunctionsMatterLambda(                                                              &amp;
     &amp;                         cosmologyParameters_=cosmologyParametersEdS                   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! Cosmology functions for an open Universe.
  !![
  <referenceConstruct object="cosmologyParametersOpen"                >
   <constructor>
    cosmologyParametersSimple     (                                                              &amp;
     &amp;                         OmegaMatter         =0.30d0                                 , &amp;
     &amp;                         OmegaBaryon         =0.00d0                                 , &amp;
     &amp;                         OmegaDarkEnergy     =0.00d0                                 , &amp;
     &amp;                         temperatureCMB      =2.78d0                                 , &amp;
     &amp;                         HubbleConstant      =1.00d4                                   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctionsOpen"                 >
   <constructor>
    cosmologyFunctionsMatterLambda(                                                              &amp;
     &amp;                         cosmologyParameters_=cosmologyParametersOpen                  &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! Cosmology functions for a cosmological constant Universe.
  !![
  <referenceConstruct object="cosmologyParametersCosmologicalConstant">
   <constructor>
    cosmologyParametersSimple     (                                                              &amp;
     &amp;                         OmegaMatter         =0.30d0                                 , &amp;
     &amp;                         OmegaBaryon         =0.00d0                                 , &amp;
     &amp;                         OmegaDarkEnergy     =0.70d0                                 , &amp;
     &amp;                         temperatureCMB      =2.78d0                                 , &amp;
     &amp;                         HubbleConstant      =1.00d4                                   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctionsCosmologicalConstant" >
   <constructor>
    cosmologyFunctionsMatterLambda(                                                              &amp;
     &amp;                         cosmologyParameters_=cosmologyParametersCosmologicalConstant  &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! Cosmology functions for a closed Universe.
  !![
  <referenceConstruct object="cosmologyParametersClosed"              >
   <constructor>
    cosmologyParametersSimple     (                                                              &amp;
     &amp;                         OmegaMatter         =0.30d0                                 , &amp;
     &amp;                         OmegaBaryon         =0.00d0                                 , &amp;
     &amp;                         OmegaDarkEnergy     =0.80d0                                 , &amp;
     &amp;                         temperatureCMB      =2.78d0                                 , &amp;
     &amp;                         HubbleConstant      =1.00d4                                   &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  <referenceConstruct object="cosmologyFunctionsClosed"               >
   <constructor>
    cosmologyFunctionsMatterLambda(                                                              &amp;
     &amp;                         cosmologyParameters_=cosmologyParametersClosed                &amp;
     &amp;                        )
   </constructor>
  </referenceConstruct>
  !!]
  ! Iterate over cosmologies.
  do i=1,4
     select case (i)
     case (1)
        call Unit_Tests_Begin_Group("Einstein-de Sitter"   )
        cosmologyFunctions_     => cosmologyFunctionsEdS
        distance_               => distanceEdS
        distanceTransverse_     => distanceEdS
        distanceAngularRelative =  distanceAngularRelativeEdS
        ! For Einstein-de Sitter test the calculation of the comoving distance to the particle horizon. This is
        ! ∫_0^t c dt' / a(t') = 2c/H(t)
        call Assert(                                                                                                       &
             &             "Comoving distance to particle horizon"                                                       , &
             &             cosmologyFunctions_    %distanceParticleHorizonComoving(cosmologyFunctions_%cosmicTime(1.0d0)), &
             &             +2.0d0                                                                                          &
             &             *speedLight                                                                                     &
             &             *gigaYear                                                                                       &
             &             /megaParsec                                                                                     &
             &             /cosmologyParametersEdS%HubbleConstant                 (hubbleUnitsTime                      ), &
             &      relTol=+1.0d-5                                                                                         &
             &     )
     case (2)
        call Unit_Tests_Begin_Group("Open universe"        )
        cosmologyFunctions_     => cosmologyFunctionsOpen
        distance_               => distanceOpen
        distanceTransverse_     => distanceTransverseOpen
        distanceAngularRelative =  distanceAngularRelativeOpen
     case (3)
        call Unit_Tests_Begin_Group("Cosmological constant")
        cosmologyFunctions_     => cosmologyFunctionsCosmologicalConstant
        distance_               => distanceCosmologicalConstant
        distanceTransverse_     => distanceCosmologicalConstant
        distanceAngularRelative =  distanceAngularRelativeCosmologicalConstant
     case (4)
        call Unit_Tests_Begin_Group("Closed universe"      )
        cosmologyFunctions_     => cosmologyFunctionsClosed
        distance_               => distanceClosed
        distanceTransverse_     => distanceTransverseClosed
        ! The angular diameter distance between two redshifts is not implemented for closed universes.
        distanceAngularRelative =  -1.0d0
     end select
     do iExpansion=1,size(redshift)
        time=cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(redshift(iExpansion)))
        distance=cosmologyFunctions_%distanceComoving(time)
        write (message,'(a,f6.1,a)') "comoving distance [        z=",redshift(iExpansion),"    ]"
        call Assert(trim(message),distance,distance_(iExpansion),relTol=1.0d-3)
        timeLookup=cosmologyFunctions_%timeAtDistanceComoving(distance)
        write (message,'(a,f6.1,a)') "cosmic time       [distance =",distance            ," Mpc]"
        call Assert(trim(message),timeLookup,time,relTol=1.0d-3)
        distance=cosmologyFunctions_%distanceComovingConvert(distanceTypeComoving,redshift=redshift(iExpansion))
        write (message,'(a,f6.1,a)') "comoving distance [direct; z=",redshift(iExpansion),"    ]"
        call Assert(trim(message),distance,distance_(iExpansion),relTol=1.0d-3)
        distance=cosmologyFunctions_%distanceComovingTransverse(time)
        write (message,'(a,f6.1,a)') "transverse comoving distance [z=",redshift(iExpansion),"]"
        call Assert(trim(message),distance,distanceTransverse_(iExpansion),relTol=1.0d-3)
        distance=cosmologyFunctions_%distanceLuminosity(time)
        write (message,'(a,f6.1,a)') "luminosity distance          [z=",redshift(iExpansion),"]"
        call Assert(trim(message),distance,distanceTransverse_(iExpansion)*(1.0d0+redshift(iExpansion)),relTol=1.0d-3)
        distance=cosmologyFunctions_%distanceAngular(time)
        write (message,'(a,f6.1,a)') "angular diameter distance    [z=",redshift(iExpansion),"]"
        call Assert(trim(message),distance,distanceTransverse_(iExpansion)/(1.0d0+redshift(iExpansion)),relTol=1.0d-3)
        ! Find the comoving distance from the distance modulus corresponding to the luminosity distance. The luminosity distance
        ! computed here (and tested above) is used, so that this tests that the conversion inverts it.
        distanceModulus=25.0d0+5.0d0*log10(cosmologyFunctions_%distanceLuminosity(time))
        distance=cosmologyFunctions_%distanceComovingConvert(distanceTypeComoving,distanceModulus=distanceModulus)
        write (message,'(a,f6.1,a)') "comoving distance [        D=",distanceModulus     ,"    ]"
        call Assert(trim(message),distance,distance_(iExpansion),relTol=1.0d-3)
     end do
     ! Test the angular diameter distance between two redshifts.
     if (distanceAngularRelative > 0.0d0) then
        time      =cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(3.0d0))
        timeOrigin=cosmologyFunctions_%cosmicTime(cosmologyFunctions_%expansionFactorFromRedshift(1.0d0))
        call Assert("angular diameter distance    [z=1 → 3]",cosmologyFunctions_%distanceAngular(time,timeOrigin),distanceAngularRelative,relTol=1.0d-3)
     end if
     call Unit_Tests_End_Group()
  end do
  ! In a static universe the comoving, luminosity, and (modulus-derived) distances are all identical. Test that each measure can
  ! be converted to a comoving distance - in particular that a luminosity distance alone is sufficient.
  call Unit_Tests_Begin_Group("Static universe")
  !![
  <referenceConstruct object="cosmologyFunctionsStatic">
   <constructor>
    cosmologyFunctionsStaticUniverse(                                            &amp;
     &amp;                           cosmologyParameters_=cosmologyParametersEdS &amp;
     &amp;                          )
   </constructor>
  </referenceConstruct>
  !!]
  do iExpansion=1,size(distanceEdS)
     distance       =cosmologyFunctionsStatic%distanceComovingConvert(distanceTypeComoving,distanceLuminosity=distanceEdS    (iExpansion))
     write (message,'(a,f6.1,a)') "comoving distance [       Dl=",distanceEdS(iExpansion)," Mpc]"
     call Assert(trim(message),distance,distanceEdS(iExpansion),relTol=1.0d-6)
     distanceModulus=25.0d0+5.0d0*log10(distanceEdS(iExpansion))
     distance       =cosmologyFunctionsStatic%distanceComovingConvert(distanceTypeComoving,distanceModulus   =distanceModulus            )
     write (message,'(a,f6.1,a)') "comoving distance [        D=",distanceModulus        ,"    ]"
     call Assert(trim(message),distance,distanceEdS(iExpansion),relTol=1.0d-6)
  end do
  ! The expansion factor is fixed at unity, so an epoch specified by an expansion factor of unity is valid, as is one specified by
  ! time (which maps to unit expansion factor).
  call cosmologyFunctionsStatic%epochValidate(expansionFactorIn=1.0d0,expansionFactorOut=expansionFactor             )
  call Assert("epoch validation {a=1}"   ,expansionFactor,1.0d0)
  call cosmologyFunctionsStatic%epochValidate(timeIn           =5.0d0,expansionFactorOut=expansionFactor,timeOut=time)
  call Assert("epoch validation {t=5 Gyr}",[expansionFactor,time],[1.0d0,5.0d0])
  call Unit_Tests_End_Group()
  ! End unit tests.
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Tests_Comoving_Distance
