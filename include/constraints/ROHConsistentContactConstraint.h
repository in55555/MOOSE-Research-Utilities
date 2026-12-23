// ROH application extension. The original MOOSE and ROH source files are not modified.
#pragma once

#include "ROHMechanicalContactConstraint.h"

class ROHConsistentContactConstraint : public ROHMechanicalContactConstraint
{
public:
  static InputParameters validParams();
  explicit ROHConsistentContactConstraint(const InputParameters & parameters);

protected:
  Real computeQpJacobian(Moose::ConstraintJacobianType type) override;
  Real computeQpOffDiagJacobian(Moose::ConstraintJacobianType type,
                              unsigned int jvar) override;

private:
  Real slidingCorrection(unsigned int column) const;
  Real correctionShape(Moose::ConstraintJacobianType type) const;

  const Real _consistent_start;
  const Real _jacobian_floor_fraction;
  const Real _fixed_penalty;
  const Real _mu;
};
