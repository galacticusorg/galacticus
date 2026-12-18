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
Contains a program which tests the solution for the concentration in the :cite:t:`diemer_accurate_2019` model when the minimum of
the function :math:`G(x)` lies above :math:`x=1`.
!!}

!+    Contributions to this file made by: Andrew Benson, Claude.

program Test_Concentration_Diemer_Joyce_2019_Branch
  !!{RST
  Tests the solution of equation (30) of :cite:t:`diemer_accurate_2019`, :math:`G(x)=\tilde{G}`, where
  :math:`G(x)=x/\mu(x)^{(5+n)/6}` and :math:`\tilde{G}=A(n)/\nu` (with the upturn term excluded), by the
  :galacticus-class:`darkMatterProfileConcentrationDiemerJoyce2019` class, for an effective power spectrum slope :math:`n=0.5`. For
  :math:`n \gtrsim -0.36` the minimum of :math:`G(x)` lies at :math:`x_\mathrm{min}>1` (at :math:`x_\mathrm{min}=1.697` for
  :math:`n=0.5`), so that for :math:`G(x_\mathrm{min}) < \tilde{G} < G(1)` there are two solutions with :math:`x>1`. The solution
  is that on the branch above the minimum, on which :math:`G(x)` increases (as in the COLOSSUS implementation of the model). For
  :math:`\tilde{G} \le G(x_\mathrm{min})` there is no solution, and, with truncation enabled, the solution is truncated to
  :math:`x_\mathrm{min}`.

  The power spectrum is a pure power law with index :math:`n=0.5`, :math:`c_\alpha=0` (so that the concentration equals
  :math:`x`), and halos are chosen to have peak heights of :math:`\nu=3.0`, :math:`4.1` and :math:`4.5`:

  * :math:`\nu=3.0`: :math:`\tilde{G} > G(1)` and there is a single solution, at :math:`x \approx 7.3`;
  * :math:`\nu=4.1`: :math:`G(x_\mathrm{min}) < \tilde{G} < G(1)`, and the solution on the upper branch is at :math:`x \approx 2.5`
    (the other is at :math:`x \approx 1.2`);
  * :math:`\nu=4.5`: :math:`\tilde{G} < G(x_\mathrm{min})`, and there is no solution.

  For the first two the test checks that :math:`G(x)=\tilde{G}` and that :math:`\mathrm{d}G/\mathrm{d}x > 0`. For the third it checks
  that :math:`x=x_\mathrm{min}`, i.e. that :math:`\mathrm{d}\log G/\mathrm{d}\log x=0`, and that :math:`G(x) > \tilde{G}`.
  :math:`\tilde{G}` is evaluated from the peak height and effective slope of each halo, computed from the
  :galacticus-class:`criticalOverdensityClass` and :galacticus-class:`cosmologicalMassVarianceClass` objects.
  !!}
  use :: Cosmological_Density_Field, only : cosmologicalMassVariance            , cosmologicalMassVarianceClass    , criticalOverdensity                , criticalOverdensityClass
  use :: Cosmology_Functions       , only : cosmologyFunctions                  , cosmologyFunctionsClass
  use :: Dark_Matter_Profiles_Concentration, only : darkMatterProfileConcentration, darkMatterProfileConcentrationClass
  use :: Display                   , only : displayVerbositySet                 , verbosityLevelStandard
  use :: Events_Hooks              , only : eventsHooksInitialize
  use :: Galacticus_Nodes          , only : nodeClassHierarchyInitialize        , nodeComponentBasic               , treeNode
  use :: ISO_Varying_String        , only : assignment(=)                       , varying_string
  use :: Input_Parameters          , only : inputParameters
  use :: Node_Components           , only : Node_Components_Initialize          , Node_Components_Thread_Initialize, Node_Components_Thread_Uninitialize, Node_Components_Uninitialize
  use :: Unit_Tests                , only : Assert                              , Unit_Tests_Begin_Group           , Unit_Tests_End_Group               , Unit_Tests_Finish
  implicit none
  class           (cosmologyFunctionsClass            ), pointer               :: cosmologyFunctions_
  class           (cosmologicalMassVarianceClass      ), pointer               :: cosmologicalMassVariance_
  class           (criticalOverdensityClass           ), pointer               :: criticalOverdensity_
  class           (darkMatterProfileConcentrationClass), pointer               :: darkMatterProfileConcentration_
  type            (treeNode                           ), pointer               :: node
  class           (nodeComponentBasic                 ), pointer               :: basic
  type            (varying_string                     )                        :: parameterFile
  type            (inputParameters                    )                        :: parameters
  ! Parameters of the Diemer & Joyce (2019) model (default values).
  double precision                                     , parameter             :: kappa           =0.41d0             , a0          =2.45d0, &
       &                                                                          a1              =1.82d0
  ! Reference mass used to find the masses corresponding to the target peak heights.
  double precision                                     , parameter             :: massReference   =1.0d12
  ! Target peak heights.
  integer                                              , parameter             :: countCases      =3
  double precision                                     , dimension(countCases) :: peakHeightTarget=[3.0d0,4.1d0,4.5d0]
  double precision                                     , dimension(countCases) :: concentration                       , GTilde             , &
       &                                                                          peakHeight                          , slope              , &
       &                                                                          G1                                  , ratio
  double precision                                                             :: time                                , mass               , &
       &                                                                          powerSpectrumSlope                  , sigmaReference     , &
       &                                                                          exponentMass
  integer                                                                      :: i

  call displayVerbositySet(verbosityLevelStandard)
  call Unit_Tests_Begin_Group("Diemer & Joyce (2019) concentration: solution branch")
  parameterFile='testSuite/parameters/concentrationDiemerJoyce2019Branch.xml'
  parameters   =inputParameters(parameterFile)
  call eventsHooksInitialize()
  !![
  <functionsGlobal type="establish" modules="State, Power_Spectrum_Normalizer_Utilities"/>
  !!]
  call nodeClassHierarchyInitialize     (parameters)
  call Node_Components_Initialize       (parameters)
  call Node_Components_Thread_Initialize(parameters)
  !![
  <objectBuilder class="cosmologyFunctions"             name="cosmologyFunctions_"             source="parameters"/>
  <objectBuilder class="cosmologicalMassVariance"       name="cosmologicalMassVariance_"       source="parameters"/>
  <objectBuilder class="criticalOverdensity"            name="criticalOverdensity_"            source="parameters"/>
  <objectBuilder class="darkMatterProfileConcentration" name="darkMatterProfileConcentration_" source="parameters"/>
  !!]
  time=cosmologyFunctions_%cosmicTime(1.0d0)
  do i=1,countCases
     node  => treeNode      (                 )
     basic => node    %basic(autoCreate=.true.)
     call basic%timeSet            (time         )
     call basic%timeLastIsolatedSet(time         )
     call basic%massSet            (massReference)
     ! Find the mass with the target peak height. For a power-law power spectrum σ(M) ∝ M^{-(n+3)/6}.
     sigmaReference=+cosmologicalMassVariance_%rootVariance(time=time,mass=massReference)
     exponentMass  =-1.0d0/cosmologicalMassVariance_%rootVarianceLogarithmicGradient(time=time,mass=massReference)
     mass          =+massReference                                                        &
          &         *(                                                                    &
          &           +peakHeightTarget(i)                                                &
          &           *sigmaReference                                                     &
          &           /criticalOverdensity_%value(time=time,mass=massReference,node=node) &
          &          )**exponentMass
     call basic%massSet(mass)
     ! Evaluate the peak height, effective slope, and right-hand side of equation (30).
     peakHeight        (i)=+criticalOverdensity_     %value       (time=time,mass=mass,node=node) &
          &                /cosmologicalMassVariance_%rootVariance(time=time,mass=mass          )
     powerSpectrumSlope   =-6.0d0                                                                                   &
          &                *cosmologicalMassVariance_%rootVarianceLogarithmicGradient(time=time,mass=kappa**3*mass) &
          &                -3.0d0
     GTilde            (i)=+a0                                   &
          &                *(1.0d0+a1*(powerSpectrumSlope+3.0d0)) &
          &                /peakHeight(i)
     ! Find the concentration, and evaluate G(x) and its logarithmic slope.
     concentration     (i)=darkMatterProfileConcentration_%concentrationMean(node)
     slope             (i)=GSlope(concentration(i),powerSpectrumSlope)
     G1                (i)=G     (1.0d0           ,powerSpectrumSlope)
     ratio             (i)=GTilde(i)/G(concentration(i),powerSpectrumSlope)
     call node%destroy()
     deallocate(node)
  end do
  ! Check that the cases are in the intended regimes (G̃ > G(1) for ν=3.0, and G̃ < G(1) for ν=4.1 and 4.5).
  call Assert("ν=3.0: G̃ > G(1)"                          ,GTilde(1) > G1(1)  ,.true.              )
  call Assert("ν=4.1: G̃ < G(1)"                          ,GTilde(2) < G1(2)  ,.true.              )
  call Assert("ν=4.5: G̃ < G(1)"                          ,GTilde(3) < G1(3)  ,.true.              )
  ! Check the solutions.
  call Assert("ν=3.0: G(x) = G̃"                          ,ratio (1)          ,1.0d0 ,relTol=3.0d-3)
  call Assert("ν=3.0: solution on rising branch"         ,slope (1) > 0.0d0  ,.true.              )
  call Assert("ν=4.1: G(x) = G̃"                          ,ratio (2)          ,1.0d0 ,relTol=3.0d-3)
  call Assert("ν=4.1: solution on rising branch"         ,slope (2) > 0.0d0  ,.true.              )
  call Assert("ν=4.5: truncated to minimum of G(x)"      ,slope (3)          ,0.0d0 ,absTol=1.0d-4)
  call Assert("ν=4.5: no solution exists (G̃ < G(x_min))" ,ratio (3) < 1.0d0  ,.true.              )
  call Unit_Tests_End_Group               ()
  call Unit_Tests_Finish                  ()
  call Node_Components_Thread_Uninitialize()
  call Node_Components_Uninitialize       ()
  !![
  <objectDestructor name="cosmologyFunctions_"            />
  <objectDestructor name="cosmologicalMassVariance_"      />
  <objectDestructor name="criticalOverdensity_"           />
  <objectDestructor name="darkMatterProfileConcentration_"/>
  !!]

contains

  double precision function G(x,n)
    !!{RST
    The function :math:`G(x)=x/\mu(x)^{(5+n)/6}`.
    !!}
    implicit none
    double precision, intent(in   ) :: x, n

    G=x/(log(1.0d0+x)-x/(1.0d0+x))**((5.0d0+n)/6.0d0)
    return
  end function G

  double precision function GSlope(x,n)
    !!{RST
    The logarithmic slope, :math:`\mathrm{d}\log G/\mathrm{d}\log x`, of the function :math:`G(x)=x/\mu(x)^{(5+n)/6}`, evaluated
    by finite differences.
    !!}
    implicit none
    double precision, intent(in   ) :: x          , n
    double precision, parameter     :: step=1.0d-5

    GSlope=+(log(G(x*(1.0d0+step),n))-log(G(x*(1.0d0-step),n))) &
         & /(log(     1.0d0+step    )-log(     1.0d0-step   ))
    return
  end function GSlope

end program Test_Concentration_Diemer_Joyce_2019_Branch
