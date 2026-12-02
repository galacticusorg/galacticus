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
Contains a module which provides data for the standard hot halo node component.
!!}

module Node_Component_Hot_Halo_Standard_Data
  !!{RST
  Provides data for the standard hot halo node component.
  !!}
  public

  ! Return rate for outflows.
  logical                     :: outflowReturnOnFormation
  ! Controls on accretion.
  logical                     :: fractionBaryonLimitInNodeMerger          , angularMomentumAlwaysGrows
  ! Control for starvation of satellites.
  logical                     :: starveSatellites
  logical                     :: starveSatellitesOutflowed
  ! Minimum outer radius (in units of the virial radius). A default value is given here so that this is defined even if the standard
  ! hot halo component is not in use.
  double precision            :: outerRadiusOverVirialRadiusMinimum=1.0d-1

end module Node_Component_Hot_Halo_Standard_Data
