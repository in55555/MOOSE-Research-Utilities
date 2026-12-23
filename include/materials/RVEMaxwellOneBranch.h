//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "Material.h"
#include "RankTwoTensor.h"
#include "RankFourTensor.h"

/**
 * ComputeElasticityTensor defines an elasticity tensor material object with a given base name.
 */
class RVEMaxwellOneBranch : public Material
{
public:
  static InputParameters validParams();

  RVEMaxwellOneBranch(const InputParameters & parameters);

protected:
  const Real _E_inf;
  const Real _E_1;
  const Real _tau_1;
  const Real _nu;

  RankFourTensor _A;

  const MaterialProperty<RankTwoTensor> & _e;

  const MaterialProperty<RankTwoTensor> & _e_old;

  MaterialProperty<RankTwoTensor> & _q;

  const MaterialProperty<RankTwoTensor> & _q_old;

  MaterialProperty<RankTwoTensor> & _stress;

  MaterialProperty<RankFourTensor> & _jacobian;

  void initQpStatefulProperties() override;

  void computeQpProperties() override;
};
