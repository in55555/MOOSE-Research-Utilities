//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "GeneralPostprocessor.h"
#include "Function.h"

class KSCurePostprocessor : public GeneralPostprocessor
{
public:
  static InputParameters validParams();

  KSCurePostprocessor(const InputParameters & parameters);

  void initialize() override;

  void execute() override;

  Real getValue() const override;

protected:
  // KS cure kinetics
  Real computeCureRate(Real phi, Real time) const;

  // Fourth-order Runge-Kutta integration
  Real integrateRK4(Real phi, Real time, Real dt) const;

  // Prescribed temperature function
  const Function & _temperature_function;

  // Initial temperature and cure
  const Real _T0;
  const Real _phi0;

  // Maximum internal integration step
  const Real _max_substep;

  // Current cure change
  Real _value;

  // Cure change at previous converged timestep
  const PostprocessorValue & _value_old;
};
