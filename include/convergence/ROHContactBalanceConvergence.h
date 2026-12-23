// Additional convergence criterion for the steel mold unloading case.
#pragma once
#include "DefaultNonlinearConvergence.h"

class ROHContactBalanceConvergence : public DefaultNonlinearConvergence
{
public:
  static InputParameters validParams();
  explicit ROHContactBalanceConvergence(const InputParameters & parameters);
  MooseConvergenceStatus checkConvergence(unsigned int n_iter) override;

private:
  const BoundaryName _primary;
  const BoundaryName _secondary;
  const Real _area;
  const Real _pressure_start;
  const Real _pressure_end;
  const Real _start;
  const Real _end;
  const Real _force_rtol;
  const unsigned int _iteration_limit;
};
