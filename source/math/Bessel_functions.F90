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
Contains a module which implements calculations of Bessel functions.
!!}

! Add dependency on GSL library.
!; gsl

module Bessel_Functions
  !!{RST
  Implements calculations of Bessel functions.
  !!}
  use, intrinsic :: ISO_C_Binding, only : c_double, c_int
  implicit none
  private
  public :: Bessel_Function_J0, Bessel_Function_J1     , Bessel_Function_K0     , Bessel_Function_K1     , &
       &    Bessel_Function_I0, Bessel_Function_I1     , Bessel_Function_J0_Zero, Bessel_Function_J1_Zero, &
       &    Bessel_Function_Jn, Bessel_Function_Jn_Zero, Bessel_Function_In     , Bessel_Function_Spherical_j_Array, &
       &    Bessel_Function_Spherical_j_Integral_Array

  interface
     function gsl_sf_bessel_J0(x) bind(c,name='gsl_sf_bessel_J0')
       !!{RST
       Template for the GSL :math:`J_0` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_J0
       real(c_double), value :: x
     end function gsl_sf_bessel_J0

     function gsl_sf_bessel_J1(x) bind(c,name='gsl_sf_bessel_J1')
       !!{RST
       Template for the GSL :math:`J_1` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_J1
       real(c_double), value :: x
     end function gsl_sf_bessel_J1
     
     function gsl_sf_bessel_Jn(n,x) bind(c,name='gsl_sf_bessel_Jn')
       !!{RST
       Template for the GSL :math:`J_\mathrm{n}` Bessel function.
       !!}
       import
       real   (c_double)        :: gsl_sf_bessel_Jn
       integer(c_int   ), value :: n
       real   (c_double), value :: x
     end function gsl_sf_bessel_Jn
     
     function gsl_sf_bessel_zero_J0(s) bind(c,name='gsl_sf_bessel_zero_J0')
       !!{RST
       Template for the GSL zeros-of-the-:math:`J_0` Bessel function.
       !!}
       import
       real   (c_double)        :: gsl_sf_bessel_zero_J0
       integer(c_int   ), value :: s
     end function gsl_sf_bessel_zero_J0

     function gsl_sf_bessel_zero_J1(s) bind(c,name='gsl_sf_bessel_zero_J1')
       !!{RST
       Template for the GSL zeros-of-the-:math:`J_1` Bessel function.
       !!}
       import
       real   (c_double)        :: gsl_sf_bessel_zero_J1
       integer(c_int   ), value :: s
     end function gsl_sf_bessel_zero_J1

     function gsl_sf_bessel_zero_Jnu(nu,s) bind(c,name='gsl_sf_bessel_zero_Jnu')
       !!{RST
       Template for the GSL zeros-of-the-:math:`J_\mathrm{n}` Bessel function.
       !!}
       import
       real   (c_double)        :: gsl_sf_bessel_zero_Jnu
       real   (c_double), value :: nu
       integer(c_int   ), value :: s
     end function gsl_sf_bessel_zero_Jnu

     function gsl_sf_bessel_I0(x) bind(c,name='gsl_sf_bessel_I0')
       !!{RST
       Template for the GSL :math:`I_0` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_I0
       real(c_double), value :: x
     end function gsl_sf_bessel_I0

     function gsl_sf_bessel_I1(x) bind(c,name='gsl_sf_bessel_I1')
       !!{RST
       Template for the GSL :math:`I_1` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_I1
       real(c_double), value :: x
     end function gsl_sf_bessel_I1

     function gsl_sf_bessel_In(n,x) bind(c,name='gsl_sf_bessel_In')
       !!{RST
       Template for the GSL :math:`I_\mathrm{n}` Bessel function.
       !!}
       import
       real   (c_double)        :: gsl_sf_bessel_In
       integer(c_int   ), value :: n
       real   (c_double), value :: x
     end function gsl_sf_bessel_In

     function gsl_sf_bessel_Inu(nu,x) bind(c,name='gsl_sf_bessel_Inu')
       !!{RST
       Template for the GSL :math:`I_\nu` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_Inu
       real(c_double), value :: nu              , x
     end function gsl_sf_bessel_Inu

     function gsl_sf_bessel_K0(x) bind(c,name='gsl_sf_bessel_K0')
       !!{RST
       Template for the GSL :math:`K_0` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_K0
       real(c_double), value :: x
     end function gsl_sf_bessel_K0

     function gsl_sf_bessel_K1(x) bind(c,name='gsl_sf_bessel_K1')
       !!{RST
       Template for the GSL :math:`K_1` Bessel function.
       !!}
       import
       real(c_double)        :: gsl_sf_bessel_K1
       real(c_double), value :: x
     end function gsl_sf_bessel_K1
  end interface

  ! Generic interfaces.
  interface Bessel_Function_In
     module procedure Bessel_Function_In_Integer_Order
     module procedure Bessel_Function_In_Fractional_Order
  end interface Bessel_Function_In
     
contains

  double precision function Bessel_Function_J0(argument)
    !!{RST
    Computes the :math:`J_0` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_J0=GSL_SF_Bessel_J0(argument)
    return
  end function Bessel_Function_J0

  double precision function Bessel_Function_J1(argument)
    !!{RST
    Computes the :math:`J_1` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_J1=GSL_SF_Bessel_J1(argument)
    return
  end function Bessel_Function_J1

  double precision function Bessel_Function_Jn(n,argument)
    !!{RST
    Computes the :math:`J_n` Bessel function.
    !!}
    implicit none
    integer         , intent(in   ) :: n
    double precision, intent(in   ) :: argument

    Bessel_Function_Jn=GSL_SF_Bessel_Jn(n,argument)
    return
  end function Bessel_Function_Jn

  double precision function Bessel_Function_J0_Zero(s)
    !!{RST
    Computes the :math:`s^\mathrm{th}` zero of the :math:`J_0` Bessel function.
    !!}
    implicit none
    integer, intent(in   ) :: s

    Bessel_Function_J0_Zero=GSL_SF_Bessel_Zero_J0(s)
    return
  end function Bessel_Function_J0_Zero

  double precision function Bessel_Function_J1_Zero(s)
    !!{RST
    Computes the :math:`s^\mathrm{th}` zero of the :math:`J_1` Bessel function.
    !!}
    implicit none
    integer, intent(in   ) :: s

    Bessel_Function_J1_Zero=GSL_SF_Bessel_Zero_J1(s)
    return
  end function Bessel_Function_J1_Zero

  double precision function Bessel_Function_Jn_Zero(n,s)
    !!{RST
    Computes the :math:`s^\mathrm{th}` zero of the :math:`J_1` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: n
    integer         , intent(in   ) :: s

    Bessel_Function_Jn_Zero=GSL_SF_Bessel_Zero_Jnu(n,s)
    return
  end function Bessel_Function_Jn_Zero

  double precision function Bessel_Function_K0(argument)
    !!{RST
    Computes the :math:`K_0` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_K0=GSL_SF_Bessel_K0(argument)
    return
  end function Bessel_Function_K0

  double precision function Bessel_Function_K1(argument)
    !!{RST
    Computes the :math:`K_1` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_K1=GSL_SF_Bessel_K1(argument)
    return
  end function Bessel_Function_K1

  double precision function Bessel_Function_I0(argument)
    !!{RST
    Computes the :math:`I_0` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_I0=GSL_SF_Bessel_I0(argument)
    return
  end function Bessel_Function_I0

  double precision function Bessel_Function_I1(argument)
    !!{RST
    Computes the :math:`I_1` Bessel function.
    !!}
    implicit none
    double precision, intent(in   ) :: argument

    Bessel_Function_I1=GSL_SF_Bessel_I1(argument)
    return
  end function Bessel_Function_I1

  double precision function Bessel_Function_In_Integer_Order(n,argument) result(In)
    !!{RST
    Computes the :math:`I_n` Bessel function for integer order.
    !!}
    implicit none
    integer         , intent(in   ) :: n
    double precision, intent(in   ) :: argument

    In=GSL_SF_Bessel_In(n,argument)
    return
  end function Bessel_Function_In_Integer_Order

  double precision function Bessel_Function_In_Fractional_Order(n,argument) result(In)
    !!{RST
    Computes the :math:`I_n` Bessel function for fractional order.
    !!}
    implicit none
    double precision, intent(in   ) :: n, argument

    In=GSL_SF_Bessel_Inu(n,argument)
    return
  end function Bessel_Function_In_Fractional_Order

  subroutine Bessel_Function_Spherical_j_Array(degreeMaximum,argument,values)
    !!{RST
    Computes the spherical Bessel functions :math:`j_l(x)` for all degrees :math:`l=0,\ldots,l_\mathrm{max}`, using Miller's
    algorithm: the recurrence :math:`j_{l-1}(x) = (2l+1) j_l(x)/x - j_{l+1}(x)`, which is stable in the downward direction, is
    started from arbitrary values at a degree far above both :math:`l_\mathrm{max}` and :math:`x` (where :math:`j_l(x)` is
    negligible), rescaled as needed to avoid overflow, and the result normalized to whichever of :math:`j_0(x)=\sin(x)/x` and
    :math:`j_1(x)=\sin(x)/x^2-\cos(x)/x` is larger in magnitude. For :math:`x<10^{-4}` the series :math:`j_l(x) =
    x^l/(2l+1)!! [1-x^2/2/(2l+3)]` is used instead. (The GSL function ``gsl_sf_bessel_jl_steed_array()`` is not
    used as it overflows for some arguments, for example :math:`l_\mathrm{max}=770`, :math:`x=115`.)
    !!}
    implicit none
    integer         , intent(in   )                              :: degreeMaximum
    double precision, intent(in   )                              :: argument
    double precision, intent(  out), dimension(0:degreeMaximum) :: values
    ! Number of degrees by which the recurrence is started above the larger of the maximum degree and the end of the transition
    ! region around l=x, and the width of that region in units of x^{1/3}.
    integer         , parameter                                  :: degreeBuffer   =50
    double precision, parameter                                  :: widthTransition=10.0d0
    ! Threshold above which the recurrence is rescaled to avoid overflow, and the argument below which the series expansion is used.
    double precision, parameter                                  :: valueLarge     =1.0d250, argumentSmall=1.0d-4
    double precision, allocatable  , dimension(:               ) :: valuesAll
    integer                                                      :: degreeStart             , l
    double precision                                             :: j0                      , j1, &
         &                                                          term

    if (argument <= 0.0d0) then
       values   =0.0d0
       values(0)=1.0d0
       return
    else if (argument < argumentSmall) then
       ! For small arguments use the series j_l(x) = x^l/(2l+1)!! [1-x²/2/(2l+3)+O(x⁴)], avoiding overflow in the recurrence.
       term=1.0d0
       do l=0,degreeMaximum
          if (l > 0) term=term*argument/dble(2*l+1)
          values(l)=term*(1.0d0-argument**2/2.0d0/dble(2*l+3))
       end do
       return
    end if
    degreeStart=max(degreeMaximum,ceiling(argument+widthTransition*argument**(1.0d0/3.0d0)))+degreeBuffer
    allocate(valuesAll(0:degreeStart+1))
    valuesAll(degreeStart+1)=0.0d0
    valuesAll(degreeStart  )=1.0d0/valueLarge
    do l=degreeStart,1,-1
       valuesAll(l-1)=+dble(2*l+1)              &
            &         *valuesAll(l  )           &
            &         /argument                 &
            &         -valuesAll(l+1)
       if (abs(valuesAll(l-1)) > valueLarge) valuesAll(l-1:degreeStart)=valuesAll(l-1:degreeStart)/valueLarge
    end do
    j0=sin(argument)/argument
    j1=sin(argument)/argument**2-cos(argument)/argument
    if (abs(j0) > abs(j1)) then
       values=valuesAll(0:degreeMaximum)*(j0/valuesAll(0))
    else
       values=valuesAll(0:degreeMaximum)*(j1/valuesAll(1))
    end if
    return
  end subroutine Bessel_Function_Spherical_j_Array

  subroutine Bessel_Function_Spherical_j_Integral_Array(degreeMaximum,argument,integrals)
    !!{RST
    Computes the integrals

    .. math::

       I_l(x) = \int_0^x t^2 j_l(t) \mathrm{d}t,

    of the spherical Bessel functions :math:`j_l(t)` for all degrees :math:`l=0,\ldots,l_\mathrm{max}`. Combining the
    recurrence relations :math:`(2l+1) j_l(t)/t = j_{l-1}(t)+j_{l+1}(t)` and :math:`(2l+1) j_l^\prime(t) = l j_{l-1}(t) - (l+1)
    j_{l+1}(t)` gives

    .. math::

       I_{l-1}(x) = \frac{(l-1) I_{l+1}(x) + (2l+1) x^2 j_l(x)}{l+2},

    which is stable in the downward direction for all :math:`l` and :math:`x`: an error in :math:`I_{l+1}` is multiplied by
    :math:`(l-1)/(l+2)<1` at each step. The recurrence is started from :math:`I_l(x)=0` at a degree far enough above both
    :math:`l_\mathrm{max}` and :math:`x` that :math:`I_l(x)` is negligible there. Beyond the transition region around
    :math:`l=x`, whose width grows as :math:`x^{1/3}`, :math:`I_l(x)` falls super-exponentially with :math:`l` (for :math:`l \gg
    x`, :math:`I_l(x) \approx x^{l+3}/[(l+3)(2l+1)!!]`), so the recurrence is started at :math:`l=\max(l_\mathrm{max},x+10
    x^{1/3})+50`.
    !!}
    implicit none
    integer         , intent(in   )                              :: degreeMaximum
    double precision, intent(in   )                              :: argument
    double precision, intent(  out), dimension(0:degreeMaximum) :: integrals
    ! Number of degrees by which the recurrence is started above the larger of the maximum degree and the end of the transition
    ! region, and the width of that region in units of x^{1/3}.
    integer         , parameter                                  :: degreeBuffer =50
    double precision, parameter                                  :: widthTransition=10.0d0
    double precision, allocatable  , dimension(:               ) :: besselJ          , integralsAll
    integer                                                      :: degreeStart      , l

    if (argument <= 0.0d0) then
       integrals=0.0d0
       return
    end if
    degreeStart=max(degreeMaximum,ceiling(argument+widthTransition*argument**(1.0d0/3.0d0)))+degreeBuffer
    allocate(besselJ     (0:degreeStart  ))
    allocate(integralsAll(0:degreeStart+1))
    call Bessel_Function_Spherical_j_Array(degreeStart,argument,besselJ)
    integralsAll(degreeStart:degreeStart+1)=0.0d0
    do l=degreeStart,1,-1
       integralsAll(l-1)=+(                                    &
            &              +dble(  l-1)*             integralsAll(l+1) &
            &              +dble(2*l+1)*argument**2*besselJ     (l  ) &
            &             )                                    &
            &            /  dble(  l+2)
    end do
    integrals=integralsAll(0:degreeMaximum)
    return
  end subroutine Bessel_Function_Spherical_j_Integral_Array

end module Bessel_Functions
