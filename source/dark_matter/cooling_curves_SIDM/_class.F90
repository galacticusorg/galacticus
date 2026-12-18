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
Contains a module that implements cooling curves for weakly dissipative self-interacting dark matter.
!!}

module Cooling_Curves_SIDM
  !!{RST
  Implements cooling curves for weakly dissipative self-interacting dark matter.
  !!}
  private

  !![
  <functionClass docformat="rst">
   <name>coolingCurveSIDM</name>
   <descriptiveName>Dissipative Self-interacting Dark Matter Cooling Curves</descriptiveName>
   <description>
   Class providing the cooling curve, :math:`\Lambda(v)`, of weakly dissipative self-interacting dark matter: the thermally
   averaged dissipation rate of two-body dissipative collisions between dark matter particles with one-dimensional velocity
   dispersion :math:`v`, normalized such that the rate of energy loss per unit mass in dark matter of density :math:`\rho` is
   :math:`\Lambda \rho`. Following eqn. (13) of :cite:t:`roy_cooling_2026` the cooling curve is written as

   .. math::

      \Lambda(v) = \frac{4}{\sqrt{\pi}} \, \sigma_{m,\mathrm{diss}} \, v^3 \, g\!\left(\frac{v}{v_\mathrm{loss}}\right),

   where :math:`\sigma_{m,\mathrm{diss}}` is an effective dissipative cross section per unit mass that sets the
   normalization, :math:`v_\mathrm{loss}` is a cutoff velocity below which dissipation is exponentially suppressed, and
   :math:`g(x)` is a dimensionless function that sets the shape of the cooling curve. Implementations provide these three
   quantities. They are used to compute the acceleration of gravothermal core collapse caused by dissipation (see
   :galacticus-class:`nodeOperatorSIDMParametric`).
   </description>
   <default>null</default>
   <method name="crossSectionDissipative" >
    <description>
    Return the effective dissipative cross section per unit mass, :math:`\sigma_{m,\mathrm{diss}}`, in units of
    cm\ :math:`^2` g\ :math:`^{-1}`.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
   <method name="velocityLoss" >
    <description>
    Return the cutoff velocity, :math:`v_\mathrm{loss}`, below which dissipation is exponentially suppressed, in units of
    km s\ :math:`^{-1}`.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
   </method>
   <method name="functionShape" >
    <description>
    Return the dimensionless shape function, :math:`g(x)`, of the cooling curve, where :math:`x=v/v_\mathrm{loss}`.
    </description>
    <type>double precision</type>
    <pass>yes</pass>
    <argument>double precision, intent(in   ) :: x</argument>
   </method>
  </functionClass>
  !!]

end module Cooling_Curves_SIDM
