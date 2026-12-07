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
Contains a module which estimates the mean of a normally-distributed sample which includes upper and lower limits.
!!}

module Statistics_Censored_Normal
  !!{RST
  Estimates the mean of a normally-distributed sample which includes upper and lower limits (i.e. censored data).
  !!}
  implicit none
  private
  public :: Censored_Normal_Mean

contains

  subroutine Censored_Normal_Mean(values,limitsUpper,limitsLower,mean,varianceMean)
    !!{RST
    Estimate the mean, :math:`\mu`, of a sample drawn from a normal distribution, and the variance of that estimate, given measured
    ``values``, :math:`y_i`, and upper and lower limits, :math:`U_k` and :math:`L_k` (``limitsUpper`` and ``limitsLower``), on the
    values of further members of the sample.

    The mean and the dispersion, :math:`s`, of the distribution are found by maximizing the likelihood of the "Tobit" model of
    :cite:t:`tobin_estimation_1958`,

    .. math::

       \mathcal{L} = \prod_i \frac{1}{s} \phi\left(\frac{y_i-\mu}{s}\right) \prod_k \Phi\left(\frac{U_k-\mu}{s}\right) \prod_k \left[ 1 - \Phi\left(\frac{L_k-\mu}{s}\right) \right],

    where :math:`\phi` and :math:`\Phi` are the probability density and cumulative distribution functions of the standard normal
    distribution. That is, each limit is treated as a censoring point: the value is known only to lie below (above) the upper (lower)
    limit. The maximization uses Newton-Raphson iteration in the parameters :math:`\gamma=\mu/s` and :math:`\theta=1/s`, in which the
    log-likelihood is concave :cite:p:`olsen_note_1978`. The variance of the mean is found from the inverse of the Hessian of the
    log-likelihood (the observed information), multiplied by :math:`N/(N-1)`, where :math:`N` is the total number of values and
    limits, to correct for the bias of the maximum likelihood estimate of the dispersion.

    In the absence of limits this reduces to the sample mean, :math:`\bar{y}`, with variance :math:`\sum_i (y_i-\bar{y})^2/[N(N-1)]`,
    which is computed directly. With a single value, and no limits, that variance is undefined, and is returned as zero. Limits are
    ignored if there are fewer than two values, as the dispersion can then not be constrained.
    !!}
    use :: Error, only : Error_Report
    implicit none
    double precision, intent(in   ), dimension(:  ) :: values                        , limitsUpper                , &
         &                                             limitsLower
    double precision, intent(  out)                 :: mean                          , varianceMean
    integer         , parameter                     :: countIterationsMaximum=100
    double precision, parameter                     :: toleranceRelative     =1.0d-12, stepFractionMinimum=1.0d-12
    double precision               , dimension(2  ) :: gradient                      , step                       , &
         &                                             parameters                    , parametersTrial            , &
         &                                             jacobian
    double precision               , dimension(2,2) :: hessian                       , covariance
    double precision                                :: logLikelihood                 , logLikelihoodTrial         , &
         &                                             dispersion                    , stepFraction               , &
         &                                             determinant
    integer                                         :: countValues                   , countLimits                , &
         &                                             countTotal                    , iteration
    logical                                         :: converged

    countValues=size(values     )
    countLimits=size(limitsUpper)+size(limitsLower)
    countTotal =countValues+countLimits
    if (countValues == 0) call Error_Report('at least one value is required'//{introspection:location})
    mean=sum(values)/dble(countValues)
    if (countValues == 1) then
       varianceMean=0.0d0
       return
    end if
    dispersion  =sqrt(sum((values-mean)**2)/dble(countValues-1))
    varianceMean=dispersion**2/dble(countValues)
    if (countLimits == 0) return
    if (dispersion <= 0.0d0) call Error_Report('values are identical - the dispersion can not be estimated'//{introspection:location})
    ! Maximize the likelihood, starting from the mean and dispersion of the values alone. The parameters are γ=μ/s and θ=1/s.
    parameters=[mean/dispersion,1.0d0/dispersion]
    call evaluate(parameters,logLikelihood,gradient,hessian)
    converged=.false.
    do iteration=1,countIterationsMaximum
       ! Find the Newton-Raphson step, Δ=-H⁻¹g, solving the 2x2 system directly.
       determinant=+hessian(1,1)*hessian(2,2) &
            &      -hessian(1,2)*hessian(2,1)
       step       =-[                                                    &
            &        +hessian(2,2)*gradient(1)-hessian(1,2)*gradient(2), &
            &        -hessian(2,1)*gradient(1)+hessian(1,1)*gradient(2)  &
            &       ]                                                    &
            &      /determinant
       ! Take the step, halving it as needed to keep θ positive and to increase the likelihood.
       stepFraction=1.0d0
       do while (stepFraction > stepFractionMinimum)
          parametersTrial=parameters+stepFraction*step
          if (parametersTrial(2) > 0.0d0) then
             call evaluate(parametersTrial,logLikelihoodTrial)
             if (logLikelihoodTrial >= logLikelihood) exit
          end if
          stepFraction=0.5d0*stepFraction
       end do
       if (stepFraction <= stepFractionMinimum) then
          ! No step increases the likelihood: the maximum has been reached to within round-off.
          converged=.true.
          exit
       end if
       parameters=parametersTrial
       call evaluate(parameters,logLikelihood,gradient,hessian)
       if     (                                                                              &
            &   abs(stepFraction*step(1)) <= toleranceRelative*max(abs(parameters(1)),1.0d0) &
            &  .and.                                                                         &
            &   abs(stepFraction*step(2)) <= toleranceRelative*        parameters(2)         &
            & ) then
          converged=.true.
          exit
       end if
    end do
    if (.not.converged) call Error_Report('maximization of the likelihood failed to converge'//{introspection:location})
    ! Find the mean, and its variance from the covariance of the parameters (the inverse of the negative Hessian), using
    ! ∂μ/∂γ=1/θ and ∂μ/∂θ=-γ/θ².
    mean       =+parameters(1)/parameters(2)
    determinant=+hessian(1,1)*hessian(2,2) &
         &      -hessian(1,2)*hessian(2,1)
    covariance =-reshape([hessian(2,2),-hessian(2,1),-hessian(1,2),hessian(1,1)],[2,2])/determinant
    jacobian   =[+1.0d0/parameters(2),-parameters(1)/parameters(2)**2]
    varianceMean=+dot_product(jacobian,matmul(covariance,jacobian)) &
         &       *dble(countTotal  )                                &
         &       /dble(countTotal-1)
    return

  contains

    subroutine evaluate(parameters,logLikelihood,gradient,hessian)
      !!{RST
      Evaluate the log-likelihood (up to a constant), and optionally its gradient and Hessian, with respect to the parameters
      :math:`(\gamma,\theta)`.
      !!}
      implicit none
      double precision, intent(in   ), dimension(2  )           :: parameters
      double precision, intent(  out)                           :: logLikelihood
      double precision, intent(  out), dimension(2  ), optional :: gradient
      double precision, intent(  out), dimension(2,2), optional :: hessian
      double precision                                          :: gamma        , theta    , &
           &                                                       residual     , argument , &
           &                                                       ratioMills   , curvature
      integer                                                   :: i

      gamma        =parameters(1)
      theta        =parameters(2)
      logLikelihood=0.0d0
      if (present(gradient)) gradient=0.0d0
      if (present(hessian )) hessian =0.0d0
      ! Measured values: log[θ φ(θy-γ)], up to a constant.
      do i=1,size(values)
         residual     =theta*values(i)-gamma
         logLikelihood=logLikelihood+log(theta)-0.5d0*residual**2
         if (present(gradient)) gradient=gradient+[residual,1.0d0/theta-residual*values(i)]
         if (present(hessian )) hessian =hessian +reshape([-1.0d0,values(i),values(i),-1.0d0/theta**2-values(i)**2],[2,2])
      end do
      ! Upper limits: log Φ(w), with w=θU-γ, so (∂w/∂γ,∂w/∂θ)=(-1,U). Lower limits: log Φ(w), with w=γ-θL, so (∂w/∂γ,∂w/∂θ)=(1,-L).
      ! The first and second derivatives of log Φ(w) with respect to w are λ and -λ(w+λ), where λ=φ(w)/Φ(w) is the inverse Mills ratio.
      do i=1,size(limitsUpper)
         argument     =theta*limitsUpper(i)-gamma
         ratioMills   =inverseMillsRatio(argument)
         curvature    =-ratioMills*(argument+ratioMills)
         logLikelihood=logLikelihood+logNormalCDF(argument)
         if (present(gradient)) gradient=gradient+ratioMills*[-1.0d0,limitsUpper(i)]
         if (present(hessian )) hessian =hessian +curvature *reshape([1.0d0,-limitsUpper(i),-limitsUpper(i),limitsUpper(i)**2],[2,2])
      end do
      do i=1,size(limitsLower)
         argument     =gamma-theta*limitsLower(i)
         ratioMills   =inverseMillsRatio(argument)
         curvature    =-ratioMills*(argument+ratioMills)
         logLikelihood=logLikelihood+logNormalCDF(argument)
         if (present(gradient)) gradient=gradient+ratioMills*[+1.0d0,-limitsLower(i)]
         if (present(hessian )) hessian =hessian +curvature *reshape([1.0d0,-limitsLower(i),-limitsLower(i),limitsLower(i)**2],[2,2])
      end do
      return
    end subroutine evaluate

  end subroutine Censored_Normal_Mean

  double precision function logNormalCDF(x)
    !!{RST
    Return :math:`\log \Phi(x)`, the logarithm of the cumulative distribution function of the standard normal distribution, computed
    without underflow for large negative :math:`x`.
    !!}
    implicit none
    double precision, intent(in   ) :: x

    if (x < 0.0d0) then
       logNormalCDF=log(     +0.5d0*erfc_scaled(-x/sqrt(2.0d0)))-0.5d0*x**2
    else
       logNormalCDF=log(1.0d0-0.5d0*erfc       (+x/sqrt(2.0d0)))
    end if
    return
  end function logNormalCDF

  double precision function inverseMillsRatio(x)
    !!{RST
    Return the inverse Mills ratio, :math:`\lambda(x)=\phi(x)/\Phi(x)`, computed without underflow for large negative :math:`x`.
    !!}
    use :: Numerical_Constants_Math, only : Pi
    implicit none
    double precision, intent(in   ) :: x

    if (x < 0.0d0) then
       inverseMillsRatio=                 sqrt(2.0d0/Pi)/             erfc_scaled(-x/sqrt(2.0d0))
    else
       inverseMillsRatio=exp(-0.5d0*x**2)/sqrt(2.0d0*Pi)/(1.0d0-0.5d0*erfc       (+x/sqrt(2.0d0)))
    end if
    return
  end function inverseMillsRatio

end module Statistics_Censored_Normal
