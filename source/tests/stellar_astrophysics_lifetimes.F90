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
Contains a program to test stellar lifetimes and their inverse, the initial mass of a star of given lifetime (the main sequence
turn-off mass).
!!}

program Test_Stellar_Astrophysics_Lifetimes
  !!{RST
  Tests of stellar lifetimes and turn-off masses from the standard compilation of stellar properties. The turn-off mass must
  decrease monotonically with increasing age, and must invert the stellar lifetime. A bivariate interpolation of initial mass in
  the plane of lifetime and metallicity, used previously, failed both: its turn-off masses rose and fell by factors of up to three
  with increasing age, which made the rate of Type Ia supernovae in the :galacticus-class:`supernovaeTypeIaNagashima2005` model
  arrive in bursts separated by long gaps.
  !!}
  use :: Display             , only : displayVerbositySet    , verbosityLevelStandard
  use :: Error               , only : Error_Handler_Register
  use :: Input_Paths         , only : inputPath              , pathTypeDataStatic
  use :: ISO_Varying_String  , only : char                   , operator(//)
  use :: Stellar_Astrophysics, only : stellarAstrophysicsFile
  use :: Unit_Tests          , only : Assert                 , Unit_Tests_Begin_Group, Unit_Tests_End_Group, Unit_Tests_Finish
  implicit none
  type            (stellarAstrophysicsFile)                       :: stellarAstrophysics_
  ! Metallicities to test: three at which lifetimes are tabulated in the standard compilation, and two between them.
  double precision                         , dimension(5        ) :: metallicities       =[0.0d0,1.0d-4,4.0d-3,1.21d-2,2.0d-2]
  integer                                  , parameter            :: countAges           =200
  double precision                         , parameter            :: ageMinimum          =1.0d-2, ageMaximum   =2.0d1
  double precision                         , dimension(countAges) :: ages                       , massesInitial
  double precision                                                :: lifetimeRecovered          , errorInverseMaximum
  logical                                                         :: isMonotonic
  integer                                                         :: i                          , j
  character       (len=64                 )                       :: label

  call Error_Handler_Register(                      )
  call displayVerbositySet   (verbosityLevelStandard)
  stellarAstrophysics_=stellarAstrophysicsFile(char(inputPath(pathTypeDataStatic)//'stellarAstrophysics/stellarPropertiesCompilationStandard.xml'),8.0d0)
  do i=1,countAges
     ages(i)=exp(log(ageMinimum)+log(ageMaximum/ageMinimum)*dble(i-1)/dble(countAges-1))
  end do
  call Unit_Tests_Begin_Group("Stellar turn-off masses")
  do j=1,size(metallicities)
     write (label,'(a,es9.2)') 'Z = ',metallicities(j)
     call Unit_Tests_Begin_Group(trim(label))
     ! Turn-off masses, and the largest fractional error in the lifetime recovered from them.
     errorInverseMaximum=0.0d0
     do i=1,countAges
        massesInitial      (i)=stellarAstrophysics_%massInitial(ages         (i),metallicities(j))
        lifetimeRecovered     =stellarAstrophysics_%lifetime   (massesInitial(i),metallicities(j))
        errorInverseMaximum   =max(errorInverseMaximum,abs(lifetimeRecovered/ages(i)-1.0d0))
     end do
     isMonotonic=all(massesInitial(2:countAges) <= massesInitial(1:countAges-1))
     call Assert('turn-off mass decreases monotonically with age',isMonotonic              ,.true.       )
     call Assert('lifetime of the turn-off star equals the age'  ,errorInverseMaximum,0.0d0,absTol=1.0d-4)
     call Unit_Tests_End_Group()
  end do
  ! At a tabulated metallicity, and the tabulated lifetime of a tabulated star, the turn-off mass must recover that star's mass
  ! (Portinari, Chiosi & Bressan 1998: 2 M☉ at Z=0.02 has a lifetime of 1.21 Gyr; 5 M☉ at Z=0.0004 has a lifetime of 0.101 Gyr).
  call Unit_Tests_Begin_Group("Tabulated stars")
  call Assert('2 M☉, Z=0.02'              ,stellarAstrophysics_%massInitial(stellarAstrophysics_%lifetime(2.0d0,2.0d-2),2.0d-2),2.00d0,relTol=1.0d-4)
  call Assert('5 M☉, Z=0.0004'            ,stellarAstrophysics_%massInitial(stellarAstrophysics_%lifetime(5.0d0,4.0d-4),4.0d-4),5.00d0,relTol=1.0d-4)
  call Assert('lifetime of 2 M☉ at Z=0.02',                                 stellarAstrophysics_%lifetime(2.0d0,2.0d-2)        ,1.21d0,relTol=1.0d-2)
  call Unit_Tests_End_Group()
  call Unit_Tests_End_Group()
  call Unit_Tests_Finish   ()
end program Test_Stellar_Astrophysics_Lifetimes
