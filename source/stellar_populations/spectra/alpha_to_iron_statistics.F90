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
Contains a module which accumulates and reports statistics on the :math:`[\alpha/\mathrm{Fe}]` values at which stellar
population luminosities are evaluated.
!!}

module Stellar_Population_Alpha_To_Iron_Statistics
  !!{RST
  Accumulates and reports statistics on the :math:`[\alpha/\mathrm{Fe}]` values at which stellar population luminosities are
  evaluated, for stellar population spectra with an :math:`[\alpha/\mathrm{Fe}]` axis.

  Values of :math:`[\alpha/\mathrm{Fe}]` beyond the tabulated range are clamped to that range, so a population with a
  more extreme composition is given the spectrum of the nearest tabulated :math:`[\alpha/\mathrm{Fe}]`. The number of
  evaluations, and the numbers below and above the tabulated range, are counted here and reported at the end of the
  run. They are also written as attributes of the ``metaData`` group of the output file:

  ``alphaToIronEvaluationCount``
    the number of evaluations;
  ``alphaToIronBelowRangeCount``, ``alphaToIronAboveRangeCount``
    the numbers of evaluations below and above the tabulated range;
  ``alphaToIronLowest``, ``alphaToIronHighest``
    the lowest value below, and the highest value above, the tabulated range (in dex), written only if there was such an
    evaluation;
  ``alphaToIronMassEvaluated``, ``alphaToIronMassBelowRange``, ``alphaToIronMassAboveRange``
    for evaluations made for a known mass of stars (those made from star formation histories, for which each bin of the
    history is one evaluation), the total mass of stars, and the masses below and above the tabulated range (in
    :math:`\mathrm{M}_\odot`), written only if there was such an evaluation.

  Evaluations are counted where the clamping happens: in a lookup of broadband luminosities, and in an evaluation of a
  spectrum for which :math:`[\alpha/\mathrm{Fe}]` is found from the stellar abundances. An evaluation of a spectrum at an
  explicitly given :math:`[\alpha/\mathrm{Fe}]` is not counted, as such evaluations are used to tabulate broadband
  luminosities at the tabulated values. Each evaluation counts once, so that a population whose spectrum is evaluated at
  many wavelengths counts many times. The counts are therefore not a count of stellar populations, but their fractions
  show how often the tabulated range was exceeded. Where the mass of stars is known, the masses show what fraction of the
  stars (and so, roughly, of their light) was affected. Masses are summed over every evaluation, so a population evaluated
  at several outputs is counted at each.

  The counts are totals over the whole run, and are never reset. They are not reduced across MPI processes: each process
  reports its own. They live in this module, rather than in the stellar population spectra class, because they must
  accumulate across all (per-thread) copies of objects, and because the report is made via the static ``outputFileClose``
  hook, which requires a plain module.
  !!}
  use :: Kind_Numbers, only : kind_int8
  implicit none
  private
  public :: alphaToIronStatisticsRecord, alphaToIronStatisticsCounts, alphaToIronMassesDivide

  ! Counts of evaluations, and of those below and above the tabulated range. Deliberately not threadprivate: they accumulate
  ! across all threads, and are updated atomically.
  integer         (kind_int8) :: countEvaluation   =0_kind_int8, countBelowRange   =0_kind_int8, &
       &                         countAboveRange   =0_kind_int8
  ! The most extreme values seen beyond the tabulated range.
  double precision            :: alphaToIronLowest =+huge(0.0d0), alphaToIronHighest=-huge(0.0d0)
  ! Masses of stars evaluated, and of those below and above the tabulated range.
  double precision            :: massEvaluated     =0.0d0       , massBelowRange    =0.0d0       , &
       &                         massAboveRange    =0.0d0

contains

  subroutine alphaToIronStatisticsRecord(alphaToIron,alphaToIronMinimum,alphaToIronMaximum,mass)
    !!{RST
    Record an evaluation at :math:`[\alpha/\mathrm{Fe}]=` ``alphaToIron``, for a tabulation spanning ``alphaToIronMinimum`` to
    ``alphaToIronMaximum``, optionally for a population of stars of the given ``mass``.
    !!}
    implicit none
    double precision, intent(in   )           :: alphaToIron, alphaToIronMinimum, alphaToIronMaximum
    double precision, intent(in   ), optional :: mass

    !$omp atomic
    countEvaluation=countEvaluation+1_kind_int8
    if (present(mass)) then
       !$omp atomic
       massEvaluated=massEvaluated+mass
    end if
    if      (alphaToIron < alphaToIronMinimum) then
       !$omp atomic
       countBelowRange=countBelowRange+1_kind_int8
       if (present(mass)) then
          !$omp atomic
          massBelowRange=massBelowRange+mass
       end if
       !$omp critical (alphaToIronStatisticsExtremes)
       alphaToIronLowest =min(alphaToIronLowest ,alphaToIron)
       !$omp end critical (alphaToIronStatisticsExtremes)
    else if (alphaToIron > alphaToIronMaximum) then
       !$omp atomic
       countAboveRange=countAboveRange+1_kind_int8
       if (present(mass)) then
          !$omp atomic
          massAboveRange=massAboveRange+mass
       end if
       !$omp critical (alphaToIronStatisticsExtremes)
       alphaToIronHighest=max(alphaToIronHighest,alphaToIron)
       !$omp end critical (alphaToIronStatisticsExtremes)
    end if
    return
  end subroutine alphaToIronStatisticsRecord

  subroutine alphaToIronStatisticsCounts(countEvaluation_,countBelowRange_,countAboveRange_)
    !!{RST
    Return the numbers of evaluations so far, and of those below and above the tabulated range.
    !!}
    implicit none
    integer(kind_int8), intent(  out) :: countEvaluation_, countBelowRange_, countAboveRange_

    !$omp critical (alphaToIronStatisticsExtremes)
    countEvaluation_=countEvaluation
    countBelowRange_=countBelowRange
    countAboveRange_=countAboveRange
    !$omp end critical (alphaToIronStatisticsExtremes)
    return
  end subroutine alphaToIronStatisticsCounts

  function alphaToIronMassesDivide(massesTotal,massesAlphaToIron,alphaToIron) result(masses)
    !!{RST
    Given the masses, ``massesTotal``, of stars formed in each bin of a star formation history, and the sums of mass times
    :math:`[\alpha/\mathrm{Fe}]`, ``massesAlphaToIron``, for the same bins, divide each mass between the values of a tabulation
    in :math:`[\alpha/\mathrm{Fe}]`, ``alphaToIron``, such that summing quantities tabulated at those values, weighted by the
    divided masses, interpolates them linearly to the mean :math:`[\alpha/\mathrm{Fe}]` of each bin (clamped to the tabulated
    range). Each bin with positive mass is recorded as an evaluation of known mass. A bin with no mass contributes nothing, but
    any (numerically non-positive) mass that it has is assigned to :math:`[\alpha/\mathrm{Fe}]=0`.
    !!}
    implicit none
    double precision, dimension(:,:,:), allocatable :: masses
    double precision, dimension(:,:  ), intent(in ) :: massesTotal , massesAlphaToIron
    double precision, dimension(:    ), intent(in ) :: alphaToIron
    integer                                         :: i           , j                , &
         &                                             k           , countAlphaToIron
    double precision                                :: alphaToIron_, weight

    countAlphaToIron=size(alphaToIron)
    allocate(masses(size(massesTotal,dim=1),size(massesTotal,dim=2),countAlphaToIron))
    if (countAlphaToIron == 1) then
       masses(:,:,1)=massesTotal
       return
    end if
    masses=0.0d0
    do j=1,size(massesTotal,dim=2)
       do i=1,size(massesTotal,dim=1)
          if (massesTotal(i,j) > 0.0d0) then
             alphaToIron_=massesAlphaToIron(i,j)/massesTotal(i,j)
             call alphaToIronStatisticsRecord(alphaToIron_,alphaToIron(1),alphaToIron(countAlphaToIron),mass=massesTotal(i,j))
          else
             alphaToIron_=0.0d0
          end if
          ! Find the interval of the tabulation containing this [α/Fe], clamping to the tabulated range, and the interpolating
          ! weight.
          k     =max(1,min(countAlphaToIron-1,count(alphaToIron <= alphaToIron_)))
          weight=max(0.0d0,min(1.0d0,(alphaToIron_-alphaToIron(k))/(alphaToIron(k+1)-alphaToIron(k))))
          masses(i,j,k  )=massesTotal(i,j)*(1.0d0-weight)
          masses(i,j,k+1)=massesTotal(i,j)*       weight
       end do
    end do
    return
  end function alphaToIronMassesDivide

  !![
  <outputFileClose function="alphaToIronStatisticsReport"/>
  !!]
  subroutine alphaToIronStatisticsReport()
    !!{RST
    Report the numbers of :math:`[\alpha/\mathrm{Fe}]` evaluations below and above the tabulated range, and store them in the
    output file.
    !!}
    use :: Display           , only : displayMessage, displayMagenta, displayReset, verbosityLevelStandard
    use :: HDF5_Access       , only : hdf5Access
    use :: IO_HDF5           , only : hdf5Group
    use :: ISO_Varying_String, only : varying_string, assignment(=) , operator(//)
    use :: Output_HDF5       , only : outputFile
    use :: String_Handling   , only : operator(//)
    implicit none
    type     (varying_string) :: message
    type     (hdf5Group     ) :: metaDataGroup
    character(len=8         ) :: label

    ! No spectra with an [α/Fe] axis were evaluated - nothing to report.
    if (countEvaluation <= 0_kind_int8) return
    ! Store the counts in the output file.
    !$ call hdf5Access%set  ()
    metaDataGroup=outputFile%openGroup('metaData','Galacticus meta data.')
                                       call metaDataGroup%writeAttribute(countEvaluation   ,'alphaToIronEvaluationCount')
                                       call metaDataGroup%writeAttribute(countBelowRange   ,'alphaToIronBelowRangeCount')
                                       call metaDataGroup%writeAttribute(countAboveRange   ,'alphaToIronAboveRangeCount')
    if (countBelowRange > 0_kind_int8) call metaDataGroup%writeAttribute(alphaToIronLowest ,'alphaToIronLowest'         )
    if (countAboveRange > 0_kind_int8) call metaDataGroup%writeAttribute(alphaToIronHighest,'alphaToIronHighest'        )
    if (massEvaluated   > 0.0d0      ) then
       call metaDataGroup%writeAttribute(massEvaluated ,'alphaToIronMassEvaluated' )
       call metaDataGroup%writeAttribute(massBelowRange,'alphaToIronMassBelowRange')
       call metaDataGroup%writeAttribute(massAboveRange,'alphaToIronMassAboveRange')
    end if
    !$ call hdf5Access%unset()
    ! Report.
    if (countBelowRange+countAboveRange > 0_kind_int8) then
       message=displayMagenta()//'WARNING: '//displayReset()//'[α/Fe] was beyond the tabulated range of the stellar population spectra, and so was clamped to that range, for '
       message=message//(countBelowRange+countAboveRange)//' of '//countEvaluation//' evaluations ('
       message=message//countBelowRange//' below'
       if (countBelowRange > 0_kind_int8) then
          write (label,'(f8.3)') alphaToIronLowest
          message=message//', reaching '//trim(adjustl(label))
       end if
       message=message//'; '//countAboveRange//' above'
       if (countAboveRange > 0_kind_int8) then
          write (label,'(f8.3)') alphaToIronHighest
          message=message//', reaching '//trim(adjustl(label))
       end if
       message=message//').'
       if (massEvaluated > 0.0d0) then
          write (label,'(f8.3)') 100.0d0*(massBelowRange+massAboveRange)/massEvaluated
          message=message//' By mass of stars (where known), '//trim(adjustl(label))//'% was beyond the range.'
       end if
    else
       message='[α/Fe] was within the tabulated range of the stellar population spectra for all '
       message=message//countEvaluation//' evaluations.'
    end if
    call displayMessage(message,verbosityLevelStandard)
    return
  end subroutine alphaToIronStatisticsReport

end module Stellar_Population_Alpha_To_Iron_Statistics
