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

!+ Contributions to this file made by: Andrew Benson, Claude.

!!{RST
Contains a module which provides a satellite tidal field with a fixed radial component, for use in bar instability unit tests.
!!}

module Test_Bar_Instability_Tidal_Field
  !!{RST
  Provides a satellite tidal field class with a fixed radial component of the tidal tensor, independent of the node, for use
  in testing the :galacticus-class:`galacticDynamicsBarInstabilityEfstathiou1982Tidal` bar instability class.
  !!}
  use :: Satellites_Tidal_Fields, only : satelliteTidalFieldClass
  implicit none
  private
  public :: satelliteTidalFieldFixedRadial

  type, extends(satelliteTidalFieldClass) :: satelliteTidalFieldFixedRadial
     !!{RST
     A satellite tidal field with a fixed radial component of the tidal tensor.
     !!}
     double precision :: tidalTensorRadialFixed=0.0d0
   contains
     procedure :: tidalTensorRadial => fixedRadialTidalTensorRadial
  end type satelliteTidalFieldFixedRadial

contains

  double precision function fixedRadialTidalTensorRadial(self,node,nodeHost,atPericenter,includeCentrifugalAcceleration) result(tidalTensorRadial)
    !!{RST
    Return the fixed radial component of the tidal tensor.
    !!}
    use :: Galacticus_Nodes, only : treeNode
    implicit none
    class  (satelliteTidalFieldFixedRadial), intent(inout)                   :: self
    type   (treeNode                      ), intent(inout)                   :: node
    type   (treeNode                      ), intent(inout), optional, target :: nodeHost
    logical                                , intent(in   ), optional         :: atPericenter, includeCentrifugalAcceleration
    !$GLC attributes unused :: node, nodeHost, atPericenter, includeCentrifugalAcceleration

    tidalTensorRadial=self%tidalTensorRadialFixed
    return
  end function fixedRadialTidalTensorRadial

end module Test_Bar_Instability_Tidal_Field
