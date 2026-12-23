//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "RVEMaxwellOneBranch.h"

#include <cmath>

registerMooseObject("RVEApp", RVEMaxwellOneBranch);

InputParameters
RVEMaxwellOneBranch::validParams()
{
  InputParameters params = Material::validParams();

  params.addRequiredParam<Real>("E_inf", "Equilibrium Young's modulus");

  params.addRequiredParam<Real>("E_1", "Maxwell branch Young's modulus");

  params.addRequiredParam<Real>("tau_1", "Maxwell relaxation time");

  params.addRequiredParam<Real>("poisson_ratio", "Poisson ratio");

  return params;
}

RVEMaxwellOneBranch::RVEMaxwellOneBranch(const InputParameters & parameters)

  : Material(parameters),

    _E_inf(getParam<Real>("E_inf")),

    _E_1(getParam<Real>("E_1")),

    _tau_1(getParam<Real>("tau_1")),

    _nu(getParam<Real>("poisson_ratio")),

    _e(getMaterialProperty<RankTwoTensor>("mechanical_strain")),

    _e_old(getMaterialPropertyOld<RankTwoTensor>("mechanical_strain")),

    _q(declareProperty<RankTwoTensor>("maxwell_branch_stress_1")),

    _q_old(getMaterialPropertyOld<RankTwoTensor>("maxwell_branch_stress_1")),

    _stress(declareProperty<RankTwoTensor>("rve_maxwell_stress")),

    _jacobian(declareProperty<RankFourTensor>("rve_maxwell_jacobian"))
{
  if (_E_inf <= 0.0 || _E_1 < 0.0 || _tau_1 <= 0.0 || _nu <= -1.0 || _nu >= 0.5)
    mooseError("Invalid Maxwell parameters.");

  const Real lambda_unit = _nu / ((1.0 + _nu) * (1.0 - 2.0 * _nu));

  const Real G_unit = 1.0 / (2.0 * (1.0 + _nu));

  for (unsigned int i = 0; i < 3; ++i)
    for (unsigned int j = 0; j < 3; ++j)
      for (unsigned int k = 0; k < 3; ++k)
        for (unsigned int l = 0; l < 3; ++l)
        {
          _A(i, j, k, l) = lambda_unit * (i == j) * (k == l)

                           + G_unit * ((i == k) * (j == l) + (i == l) * (j == k));
        }
}

void
RVEMaxwellOneBranch::initQpStatefulProperties()
{
  _q[_qp].zero();

  _stress[_qp].zero();
}

void
RVEMaxwellOneBranch::computeQpProperties()
{
  const RankFourTensor C_inf = _A * _E_inf;

  const RankFourTensor C_1 = _A * _E_1;

  const RankTwoTensor de = _e[_qp] - _e_old[_qp];

  const Real x = _dt / _tau_1;

  const Real a = std::exp(-x);

  const Real b = (x == 0.0) ? 1.0 : -std::expm1(-x) / x;

  _q[_qp] = _q_old[_qp] * a + (C_1 * de) * b;

  _stress[_qp] = C_inf * _e[_qp] + _q[_qp];

  _jacobian[_qp] = C_inf + C_1 * b;
}
