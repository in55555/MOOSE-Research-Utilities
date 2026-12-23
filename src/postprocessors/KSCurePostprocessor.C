//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "KSCurePostprocessor.h"

#include <cmath>
#include <algorithm>

registerMooseObject("RVEApp", KSCurePostprocessor);

InputParameters
KSCurePostprocessor::validParams()
{
  InputParameters params = GeneralPostprocessor::validParams();

  params.addRequiredParam<FunctionName>("temperature_function",
                                        "Prescribed temperature change function");

  params.addRequiredParam<Real>("initial_temperature", "Initial temperature in Celsius");

  params.addRequiredParam<Real>("initial_cure", "Initial degree of cure");

  params.addParam<Real>("max_substep", 1.0, "Maximum internal RK4 integration step");

  return params;
}

KSCurePostprocessor::KSCurePostprocessor(const InputParameters &parameters)

    : GeneralPostprocessor(parameters),

      _temperature_function(getFunction("temperature_function")),

      _T0(getParam<Real>("initial_temperature")),

      _phi0(getParam<Real>("initial_cure")),

      _max_substep(getParam<Real>("max_substep")),

      _value(0.0),

      _value_old(getPostprocessorValueOldByName(name()))

{
  if (_phi0 < 0.0 || _phi0 > 1.0)
    mooseError("Invalid initial degree of cure.");

  if (_T0 <= -273.15)
    mooseError("Invalid initial temperature.");

  if (_max_substep <= 0.0)
    mooseError("max_substep must be positive.");
}

Real KSCurePostprocessor::computeCureRate(Real phi, Real time) const
{
  const Real A1 = ...;
  const Real A2 = ...;

  const Real E1 = ...;
  const Real E2 = ...;

  const Real m = ...;
  const Real n = ...;

  // Absolute temperature in Kelvin
  const Real T_K = _T0 + _temperature_function.value(time, Point()) + 273.15;

  if (T_K <= 0.0)
    mooseError("Invalid absolute temperature.");

  if (phi < 0.0 || phi > 1.0)
    mooseError("Cure outside [0,1]. Reduce max_substep.");

  const Real K1 = A1 * std::exp(-E1 / T_K);

  const Real K2 = A2 * std::exp(-E2 / T_K);

  return (K1 + K2 * std::pow(phi, m)) * std::pow(1.0 - phi, n);
}

Real KSCurePostprocessor::integrateRK4(Real phi, Real time, Real dt) const
{
  const Real k1 = computeCureRate(phi, time);

  const Real k2 = computeCureRate(phi + 0.5 * dt * k1, time + 0.5 * dt);

  const Real k3 = computeCureRate(phi + 0.5 * dt * k2, time + 0.5 * dt);

  const Real k4 = computeCureRate(phi + dt * k3, time + dt);

  const Real phi_new = phi + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);

  if (!std::isfinite(phi_new) || phi_new < phi || phi_new > 1.0)
    mooseError("Invalid RK4 cure update. Reduce max_substep.");

  return phi_new;
}

void KSCurePostprocessor::initialize()
{
}

void KSCurePostprocessor::execute()
{
  // Initial state
  if (_t_step == 0)
  {
    _value = 0.0;
    return;
  }

  // Recover the previous converged cure
  Real phi = _phi0 + _value_old;

  if (_dt <= 0.0)
  {
    _value = _value_old;
    return;
  }

  // Divide the current FE timestep
  // into smaller RK4 substeps
  const unsigned int n_substeps =
      std::max(1u, static_cast<unsigned int>(std::ceil(_dt / _max_substep)));

  const Real h = _dt / n_substeps;

  const Real time_begin = _t - _dt;

  for (unsigned int i = 0; i < n_substeps; ++i)
  {
    const Real time = time_begin + i * h;

    phi = integrateRK4(phi, time, h);
  }

  // Return the cumulative cure change
  _value = phi - _phi0;
}

Real KSCurePostprocessor::getValue() const
{
  return _value;
}
