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
  Implementation of a merger tree masses class which reads masses from a file.
  !!}

  !![
  <mergerTreeBuildMasses name="mergerTreeBuildMassesRead" abstract="yes" docformat="rst">
   <description>
   A merger tree masses class which samples masses from a distribution.
   </description>
   <runTimeFileDependencies paths="fileName"/>
  </mergerTreeBuildMasses>
  !!]
  type, abstract, extends(mergerTreeBuildMassesClass) :: mergerTreeBuildMassesRead
     !!{RST
     Implementation of a merger tree masses class which reads masses from a file.
     !!}
     private
     type            (varying_string) :: fileName
     double precision                 :: massIntervalFractional
   contains
     !![
     <methods docformat="rst">
       <method description="Read the halo masses, and, optionally, weights, from file." method="read"/>
     </methods>
     !!]
     procedure                             :: construct => readConstruct
     procedure(readReadTemplate), deferred :: read
  end type mergerTreeBuildMassesRead

  abstract interface
     subroutine readReadTemplate(self,mass,weight)
       import mergerTreeBuildMassesRead
       class           (mergerTreeBuildMassesRead), intent(inout)                            :: self
       double precision                           , intent(  out), allocatable, dimension(:) :: mass, weight
     end subroutine readReadTemplate
  end interface

contains

  subroutine readConstruct(self,time,mass,massMinimum,massMaximum,weight)
    !!{RST
    Construct a set of merger tree masses by reading from a file.
    !!}
    use :: Error  , only : Error_Report
    use :: Sorting, only : sort
    implicit none
    class           (mergerTreeBuildMassesRead), intent(inout)                            :: self
    double precision                           , intent(in   )                            :: time
    double precision                           , intent(  out), allocatable, dimension(:) :: mass          , weight      , &
         &                                                                                   massMinimum   , massMaximum
    double precision                                                                      :: massPrevious
    integer                                                                               :: iStart        , iEnd        , &
         &                                                                                   iStartPrevious, iEndPrevious, &
         &                                                                                   i
    logical                                                                               :: isBlockEnd
    !$GLC attributes unused :: time

    call self%read(mass,weight)
    if (any(mass <= 0.0d0)) call Error_Report('tree masses must be positive'//{introspection:location})
    if (allocated(weight)) then
       call sort(mass,weight)
    else
       call sort(mass       )
       allocate(massMinimum,mold=mass)
       allocate(massMaximum,mold=mass)
       massPrevious  =-huge(0.0d0)
       iStart        =-huge(0    )
       iEnd          =-huge(0    )
       iStartPrevious=-huge(0    )
       iEndPrevious  =-huge(0    )
       i             =+     0
       do while (i <= size(mass))
          i=i+1
          ! Determine if this is the end of a block of trees of the same mass. (Fortran does not short-circuit logical operators,
          ! so `mass(i)` must not appear in a test that is evaluated when `i` is beyond the end of the array.)
          if (i > size(mass)) then
             isBlockEnd=.true.
          else
             isBlockEnd=mass(i) /= massPrevious
          end if
          if (isBlockEnd) then
             ! Process a block of trees of the same mass. (The test on the previous mass skips the first pass, on which no block
             ! has yet been found.)
             if (massPrevious > 0.0d0) then
                massMinimum(iStart:iEnd)=+mass(iStart)/sqrt(1.0d0+self%massIntervalFractional)
                massMaximum(iStart:iEnd)=+mass(iStart)*sqrt(1.0d0+self%massIntervalFractional)
                ! If this block's interval overlaps that of the previous block, split the difference. (The tests are nested
                ! as there is no previous block, and so `iStartPrevious` is not a valid index, for the first block.)
                if (iStart > 1) then
                   if (massMinimum(iStart) < massMaximum(iStartPrevious)) then
                      massMinimum(iStart        :iEnd        )=+sqrt(                             &
                           &                                         +mass       (iStartPrevious) &
                           &                                         *mass       (iStart        ) &
                           &                                        )
                      massMaximum(iStartPrevious:iEndPrevious)=+      massMinimum(iStart        )
                   end if
                end if
             end if
             ! Update to the start of the next block.
             iStartPrevious=     iStart
             iEndPrevious  =     iEnd
             iStart        =     i
             if (i <= size(mass)) massPrevious=mass(i)
          end if
          iEnd=i
       end do
    end if
    return
  end subroutine readConstruct
