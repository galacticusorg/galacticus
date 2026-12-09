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
Contains a module which computes the weights used to average tabulations of HII region emission over the population of HII
regions.
!!}

module HII_Region_Tabulation_Weights
  !!{RST
  Computes the weights used to average tabulations of HII region emission (as made by
  ``scripts/ssps/createEmissionLinesTable.py``) over the population of HII regions.

  Such tabulations give the emission of an HII region as a function of the age, :math:`t`, and metallicity of its stellar
  population, its stellar mass, :math:`M_\star` (or hydrogen ionizing luminosity, :math:`Q_\mathrm{H}`), and its hydrogen
  density, :math:`n_\mathrm{H}`. Both :math:`M_\star` (or :math:`Q_\mathrm{H}`) and :math:`n_\mathrm{H}` are tabulated on
  logarithmically-spaced grids, and each tabulated value is taken to represent the interval extending half of a grid
  spacing (in the logarithm) either side of it. The mean emission of the population of HII regions is

  .. math::

     \langle L \rangle(t) = \frac{1-f_\mathrm{esc}(t)}{F_n} \sum_{i,k} F_{M,i} F_{n,k} L_{ik}(t),

  where :math:`F_{M,i}` is the fraction of HII regions in the interval of mass (or ionizing luminosity) :math:`i`,
  :math:`F_{n,k}` is the fraction in the interval of density :math:`k`, :math:`F_n` is the fraction in the full range of
  density spanned by the table, and :math:`f_\mathrm{esc}(t)` is the fraction of ionizing photons which escape the HII
  region. Dividing this by the mean mass (or ionizing luminosity) of HII regions within the range of the table,
  :math:`\bar{M}_\star` (or :math:`\bar{Q}_\mathrm{H}`), gives the mean emission per unit mass (or ionizing luminosity) of
  HII regions within the range of the table. HII regions outside of the range of the table are assumed to have this same
  mean emission per unit mass (or ionizing luminosity).
  !!}
  private
  public :: hiiRegionTabulationWeights

contains

  subroutine hiiRegionTabulationWeights(tabulatedByMass,normalizations,densitiesHydrogen,ages,hiiRegionLuminosityFunction_,hiiRegionMassFunction_,hiiRegionDensityDistribution_,hiiRegionEscapeFraction_,fractionNormalization,fractionDensity,fractionRetained,fractionDensityTotal,normalizationMean)
    !!{RST
    Compute the weights used to average a tabulation of HII region emission over the population of HII regions (see the
    description of this module). ``normalizations`` are the tabulated stellar masses (if ``tabulatedByMass`` is true) or
    hydrogen ionizing luminosities (otherwise) of HII regions, ``densitiesHydrogen`` the tabulated hydrogen densities, and
    ``ages`` the tabulated ages of the stellar populations. On return ``fractionNormalization``, ``fractionDensity``, and
    ``fractionRetained`` give :math:`F_{M,i}`, :math:`F_{n,k}`, and :math:`1-f_\mathrm{esc}(t)` respectively,
    ``fractionDensityTotal`` gives :math:`F_n`, and ``normalizationMean`` gives :math:`\bar{M}_\star` (or
    :math:`\bar{Q}_\mathrm{H}`).
    !!}
    use :: HII_Region_Density_Distributions, only : hiiRegionDensityDistributionClass
    use :: HII_Region_Escape_Fraction      , only : hiiRegionEscapeFractionClass
    use :: HII_Region_Luminosity_Functions , only : hiiRegionLuminosityFunctionClass
    use :: HII_Region_Mass_Functions       , only : hiiRegionMassFunctionClass
    implicit none
    logical                                                          , intent(in   )              :: tabulatedByMass
    double precision                                   , dimension(:), intent(in   )              :: normalizations               , densitiesHydrogen     , &
         &                                                                                           ages
    class           (hiiRegionLuminosityFunctionClass )              , intent(inout)              :: hiiRegionLuminosityFunction_
    class           (hiiRegionMassFunctionClass       )              , intent(inout)              :: hiiRegionMassFunction_
    class           (hiiRegionDensityDistributionClass)              , intent(inout)              :: hiiRegionDensityDistribution_
    class           (hiiRegionEscapeFractionClass     )              , intent(inout)              :: hiiRegionEscapeFraction_
    double precision                                   , dimension(:), intent(  out), allocatable :: fractionNormalization        , fractionDensity       , &
         &                                                                                           fractionRetained
    double precision                                                 , intent(  out)              :: fractionDensityTotal         , normalizationMean
    double precision                                                                              :: deltaNormalization           , deltaDensityHydrogen  , &
         &                                                                                           normalizationMinimum         , normalizationMaximum  , &
         &                                                                                           densityHydrogenMinimum       , densityHydrogenMaximum
    integer                                                                                       :: i

    ! Find the widths of the mass (or ionizing luminosity) and density bins.
    deltaNormalization  =+normalizations   (2)/normalizations   (1)
    deltaDensityHydrogen=+densitiesHydrogen(2)/densitiesHydrogen(1)
    ! Find the fractions of HII regions in each interval of mass (or ionizing luminosity).
    allocate(fractionNormalization(size(normalizations   )))
    do i=1,size(normalizations)
       normalizationMinimum=normalizations(i)/sqrt(deltaNormalization)
       normalizationMaximum=normalizations(i)*sqrt(deltaNormalization)
       if (tabulatedByMass) then
          fractionNormalization(i)=hiiRegionMassFunction_      %cumulativeDistributionFunction(normalizationMinimum,normalizationMaximum)
       else
          fractionNormalization(i)=hiiRegionLuminosityFunction_%cumulativeDistributionFunction(normalizationMinimum,normalizationMaximum)
       end if
    end do
    ! Find the fractions of HII regions in each interval of density.
    allocate(fractionDensity      (size(densitiesHydrogen)))
    do i=1,size(densitiesHydrogen)
       densityHydrogenMinimum=densitiesHydrogen(i)/sqrt(deltaDensityHydrogen)
       densityHydrogenMaximum=densitiesHydrogen(i)*sqrt(deltaDensityHydrogen)
       fractionDensity(i)=hiiRegionDensityDistribution_%cumulativeDensityDistribution(densityHydrogenMinimum,densityHydrogenMaximum)
    end do
    ! Find the fractions of ionizing photons retained by HII regions at each age.
    allocate(fractionRetained     (size(ages             )))
    do i=1,size(ages)
       fractionRetained(i)=+1.0d0-hiiRegionEscapeFraction_%escapeFraction(ages(i))
    end do
    ! Find the fraction of HII regions in the full range of density spanned by the table, and the mean mass (or ionizing
    ! luminosity) of HII regions in the full range of mass (or ionizing luminosity) spanned by the table.
    normalizationMinimum  =normalizations   (                     1 )/sqrt(deltaNormalization  )
    normalizationMaximum  =normalizations   (size(normalizations   ))*sqrt(deltaNormalization  )
    densityHydrogenMinimum=densitiesHydrogen(                     1 )/sqrt(deltaDensityHydrogen)
    densityHydrogenMaximum=densitiesHydrogen(size(densitiesHydrogen))*sqrt(deltaDensityHydrogen)
    fractionDensityTotal  =hiiRegionDensityDistribution_%cumulativeDensityDistribution(densityHydrogenMinimum,densityHydrogenMaximum)
    if (tabulatedByMass) then
       normalizationMean=hiiRegionMassFunction_      %cumulativeMass      (normalizationMinimum,normalizationMaximum)
    else
       normalizationMean=hiiRegionLuminosityFunction_%cumulativeLuminosity(normalizationMinimum,normalizationMaximum)
    end if
    return
  end subroutine hiiRegionTabulationWeights

end module HII_Region_Tabulation_Weights
