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
  A primordial power spectrum class which truncates a primordial power spectrum into a cosmological simulation cube.
  !!}

  !![
  <powerSpectrumPrimordial name="powerSpectrumPrimordialCosmologicalCube" docformat="rst">
   <description>
   A primordial power spectrum class which truncates a primordial power spectrum into a cosmological simulation cube. Specifically, it assumes that wave-vectors with all components (:math:`k_x,k_y,k_z`) smaller than :math:`\Delta k = 2 \pi f / L`, where :math:`L=`\ ``[lengthCube]`` is the simulation cube length, and :math:`f=`\ ``wavenumberMinimumFactor`` specifies the minimum wavenumber (in units of :math:`2 \pi / L`) to which the power spectrum is integrated, are missing from the power spectrum. For wavenumbers of magnitude :math:`k` the fraction of wave-vectors that lie outside this cube of missing wave-vectors (i.e. the fraction of the sphere of radius :math:`k` which lies outside the cube) is computed. The total power at that wavenumber is then multiplied by that fraction.

   The fraction of power retained, :math:`f(x)`, as a function of :math:`x=k/\Delta k` is given by:

   .. math::

      f(x) = \left\{ \begin{array}{ll} 0 &amp; \hbox{ for } x \le 1, \\ 3(1-x^{-1}) &amp; \hbox{ for } 1 &lt; x \le \sqrt{2}, \\ 3 x^{-1} [ 1 + 2 \pi^{-1} x \sin^{-1}(\{x^2-1\}^{-1}) - 4 \pi^{-1} \sin^{-1}(\{x^2-1\}^{-1/2}) ] &amp; \hbox{ for } \sqrt{2} &lt; x \le \sqrt{3}, \\ 1 &amp; \hbox{ for } \sqrt{3} &lt; x. \end{array} \right.

   For the :math:`1 &lt; x \le \sqrt{2}` the solution is found by considering the 6 spherical caps of the sphere which protrude from the faces of the cube. The solution for :math:`\sqrt{2} &lt; x \le \sqrt{3}` is more complicated and follows the solution given by :cite:t:`achille2013`.
   </description>
  </powerSpectrumPrimordial>
  !!]
  type, extends(powerSpectrumPrimordialClass) :: powerSpectrumPrimordialCosmologicalCube
     !!{RST
     A primordial power spectrum class which truncates a primordial power spectrum into a cosmological simulation cube.
     !!}
     private
     class           (powerSpectrumPrimordialClass), pointer :: powerSpectrumPrimordial_ => null()
     double precision                                        :: lengthCube                        , wavenumberMinimum, &
          &                                                     wavenumberMinimumFactor
   contains
     final :: cosmologicalCubeDestructor
     procedure :: power                 => cosmologicalCubePower
     procedure :: logarithmicDerivative => cosmologicalCubeLogarithmicDerivative
  end type powerSpectrumPrimordialCosmologicalCube

  interface powerSpectrumPrimordialCosmologicalCube
     !!{RST
     Constructors for the :galacticus-class:`powerSpectrumPrimordialCosmologicalCube` primordial power spectrum class.
     !!}
     module procedure cosmologicalCubeConstructorParameters
     module procedure cosmologicalCubeConstructorInternal
  end interface powerSpectrumPrimordialCosmologicalCube

contains

  function cosmologicalCubeConstructorParameters(parameters) result(self)
    !!{RST
    Constructor for the :galacticus-class:`powerSpectrumPrimordialCosmologicalCube` primordial power spectrum class which takes a parameter set as input.
    !!}
    implicit none
    type            (powerSpectrumPrimordialCosmologicalCube)                :: self
    type            (inputParameters                        ), intent(inout) :: parameters
    class           (powerSpectrumPrimordialClass           ), pointer       :: powerSpectrumPrimordial_
    double precision                                                         :: lengthCube              , wavenumberMinimumFactor
    
    !![
    <inputParameter docformat="rst">
      <name>lengthCube</name>
      <source>parameters</source>
      <description>
      The length of the cosmological cube (in comoving Mpc).
      </description>
    </inputParameter>
    <inputParameter docformat="rst">
      <name>wavenumberMinimumFactor</name>      
      <source>parameters</source>
      <defaultValue>0.5d0</defaultValue>
      <defaultSource>
      The default value of :math:`1/2` assumes that the power spectrum is integrated over cubic regions :math:`\pm \pi/L` centered on each grid point in the Fourier transform of the density field.
      </defaultSource>
      <description>
      The minimum wavenumber (in units of :math:`2 \pi / L`) to which the power spectrum is integrated.
      </description>
    </inputParameter>
    <objectBuilder class="powerSpectrumPrimordial" name="powerSpectrumPrimordial_" source="parameters"/>
    !!]
    self=powerSpectrumPrimordialCosmologicalCube(lengthCube,wavenumberMinimumFactor,powerSpectrumPrimordial_)
    !![
    <inputParametersValidate source="parameters"/>
    <objectDestructor name="powerSpectrumPrimordial_"/>
    !!]
    return
  end function cosmologicalCubeConstructorParameters

  function cosmologicalCubeConstructorInternal(lengthCube,wavenumberMinimumFactor,powerSpectrumPrimordial_) result(self)
    !!{RST
    Internal constructor for the :galacticus-class:`powerSpectrumPrimordialCosmologicalCube` primordial power spectrum class.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    type            (powerSpectrumPrimordialCosmologicalCube)                        :: self
    double precision                                         , intent(in   )         :: lengthCube              , wavenumberMinimumFactor
    class           (powerSpectrumPrimordialClass           ), intent(in   ), target :: powerSpectrumPrimordial_
    !![
    <constructorAssign variables="lengthCube, wavenumberMinimumFactor, *powerSpectrumPrimordial_"/>
    !!]
    
    self%wavenumberMinimum=+2.0d0                        &
         &                 *Pi                           &
         &                 *self%wavenumberMinimumFactor &
         &                 /self%lengthCube
    return
  end function cosmologicalCubeConstructorInternal

  subroutine cosmologicalCubeDestructor(self)
    !!{RST
    Destructor for the :galacticus-class:`powerSpectrumPrimordialCosmologicalCube` primordial power spectrum class.
    !!}
    implicit none
    type(powerSpectrumPrimordialCosmologicalCube), intent(inout) :: self

    !![
    <objectDestructor name="self%powerSpectrumPrimordial_"/>
    !!]
    return
  end subroutine cosmologicalCubeDestructor

  double precision function cosmologicalCubePower(self,wavenumber)
    !!{RST
    Return the primordial power spectrum at the given ``wavenumber``.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (powerSpectrumPrimordialCosmologicalCube), intent(inout) :: self
    double precision                                         , intent(in   ) :: wavenumber
    double precision                                                         :: wavenumberFractional

    wavenumberFractional =+     wavenumber        &
         &                /self%wavenumberMinimum
    if (wavenumberFractional < 1.0d0) then
       ! All modes are within the cubic exclusion region, so power is fully suppressed.
       cosmologicalCubePower=+0.0d0
    else
       cosmologicalCubePower=+self%powerSpectrumPrimordial_%power(wavenumber)
       if      (wavenumberFractional < sqrt(2.0d0)) then
          cosmologicalCubePower=+cosmologicalCubePower  &
               &                *3.0d0                  &
               &                *(                      &
               &                  +1.0d0                &
               &                  -1.0d0                &
               &                  /wavenumberFractional &
               &                 )
       else if (wavenumberFractional < sqrt(3.0d0)) then
          cosmologicalCubePower=+cosmologicalCubePower                                                           &
               &                *3.0d0                                                                           &
               &                /wavenumberFractional                                                            &
               &                *(                                                                               &
               &                  +1.0d0                                                                         &
               &                  +2.0d0*wavenumberFractional/Pi*asin(1.0d0/    (wavenumberFractional**2-1.0d0)) &
               &                  -4.0d0                     /Pi*asin(1.0d0/sqrt(wavenumberFractional**2-1.0d0)) &
               &                 )
       end if
    end if
    return
  end function cosmologicalCubePower

  double precision function cosmologicalCubeLogarithmicDerivative(self,wavenumber)
    !!{RST
    Return the logarithmic derivative of the primordial power spectrum at the given ``wavenumber``.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    class           (powerSpectrumPrimordialCosmologicalCube), intent(inout) :: self
    double precision                                         , intent(in   ) :: wavenumber
    double precision                                                         :: wavenumberFractional

    wavenumberFractional =+     wavenumber        &
         &                /self%wavenumberMinimum
    if (wavenumberFractional < 1.0d0) then
       ! All modes are within the cubic exclusion region, so power is fully suppressed.
       cosmologicalCubeLogarithmicDerivative=+0.0d0
    else
       cosmologicalCubeLogarithmicDerivative=+self%powerSpectrumPrimordial_%logarithmicDerivative(wavenumber)
       if      (wavenumberFractional < sqrt(2.0d0)) then
          cosmologicalCubeLogarithmicDerivative=+cosmologicalCubeLogarithmicDerivative &
               &                                +1.0d0                                 &
               &                                /(                                     &
               &                                 +wavenumberFractional                 &
               &                                 -1.0d0                                &
               &                                 )
       else if (wavenumberFractional < sqrt(3.0d0)) then
          cosmologicalCubeLogarithmicDerivative=+cosmologicalCubeLogarithmicDerivative                                        &
               &                                -  1.0d0                                                                      &
               &                                +  2.0d0*wavenumberFractional*asin(1.0d0/    (wavenumberFractional**2-1.0d0)) &
               &                                /(                                                                            &
               &                                  +Pi                                                                         &
               &                                  +2.0d0*wavenumberFractional*asin(1.0d0/    (wavenumberFractional**2-1.0d0)) &
               &                                  -4.0d0                     *asin(1.0d0/sqrt(wavenumberFractional**2-1.0d0)) &
               &                                 )
       end if
    end if
    return
  end function cosmologicalCubeLogarithmicDerivative
