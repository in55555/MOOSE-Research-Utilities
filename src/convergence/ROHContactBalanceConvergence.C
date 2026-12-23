// Check the actual unscaled assembled contact forces, not a penetration estimate.
// Model-specific assumptions: flat horizontal steel mold, vertical (y) loading,
// no other vertical external forces after support release, pressure on reference area.
#include "ROHContactBalanceConvergence.h"
#include "FEProblemBase.h"
#include "DisplacedProblem.h"
#include "GeometricSearchData.h"
#include "PenetrationLocator.h"
#include "PenetrationInfo.h"
#include "MooseMesh.h"
#include "libmesh/node.h"
#include "libmesh/enum_order.h"
#include <algorithm>
#include <cmath>

registerMooseObject("rohApp", ROHContactBalanceConvergence);

InputParameters
ROHContactBalanceConvergence::validParams()
{
  InputParameters params = DefaultNonlinearConvergence::validParams();
  params.addRequiredParam<BoundaryName>("primary", "Primary mold boundary.");
  params.addRequiredParam<BoundaryName>("secondary", "Secondary laminate boundary.");
  params.addRequiredParam<Real>("loaded_area", "Reference loaded area (mm^2).");
  params.addRequiredParam<Real>("pressure_start", "Applied pressure at start of unloading.");
  params.addRequiredParam<Real>("pressure_end", "Applied pressure at end of unloading.");
  params.addRequiredParam<Real>("unload_start", "Start time of linear pressure ramp.");
  params.addRequiredParam<Real>("unload_end", "End time of linear pressure ramp.");
  params.addRangeCheckedParam<Real>("force_relative_tolerance", 0.02,
    "force_relative_tolerance > 0 & force_relative_tolerance < 1",
    "Maximum relative error of the vertical force balance.");
  params.addParam<unsigned int>("force_max_iterations", 100,
                                "Iteration limit when the force condition is not met.");
  return params;
}

ROHContactBalanceConvergence::ROHContactBalanceConvergence(const InputParameters & parameters)
  : DefaultNonlinearConvergence(parameters),
    _primary(getParam<BoundaryName>("primary")),
    _secondary(getParam<BoundaryName>("secondary")),
    _area(getParam<Real>("loaded_area")),
    _pressure_start(getParam<Real>("pressure_start")),
    _pressure_end(getParam<Real>("pressure_end")),
    _start(getParam<Real>("unload_start")),
    _end(getParam<Real>("unload_end")),
    _force_rtol(getParam<Real>("force_relative_tolerance")),
    _iteration_limit(getParam<unsigned int>("force_max_iterations"))
{
  if (_area <= 0.0 || _pressure_end <= 0.0 || _pressure_start <= 0.0 || _end <= _start)
    mooseError("Invalid parameters for ROHContactBalanceConvergence.");
}

Convergence::MooseConvergenceStatus
ROHContactBalanceConvergence::checkConvergence(unsigned int n_iter)
{
  const auto base = DefaultNonlinearConvergence::checkConvergence(n_iter);
  const Real t = _fe_problem.time();
  if (t < _start || t > _end || base == MooseConvergenceStatus::DIVERGED)
    return base;

  // Only inspect the current nonlinear force state when the usual residual
  // criterion would otherwise accept this step.
  if (base != MooseConvergenceStatus::CONVERGED)
    return base;

  auto displaced = _fe_problem.getDisplacedProblem();
  if (!displaced)
    mooseError("ROHContactBalanceConvergence requires a displaced problem.");

  auto & locator = displaced->geomSearchData().getPenetrationLocator(
      _primary, _secondary, libMesh::SECOND);

  Real force_y = 0.0;
  unsigned int captured = 0;
  for (const auto & entry : locator._penetration_info)
  {
    const auto * p = entry.second;
    if (!p || !p->isCaptured())
      continue;
    const auto * node = _fe_problem.mesh().nodePtr(entry.first);
    if (!node || node->processor_id() != _fe_problem.processor_id())
      continue;  // Count each secondary node exactly once across all MPI ranks.
    // Stored contact force is the residual contribution on the secondary node,
    // hence the minus sign for the actual upward force on the laminate.
    force_y -= p->_contact_force(1);
    ++captured;
  }
  _fe_problem.comm().sum(force_y);
  _fe_problem.comm().sum(captured);

  const Real q = std::max(Real(0.0), std::min(Real(1.0), (t - _start) / (_end - _start)));
  const Real applied = _area * (_pressure_start + (_pressure_end - _pressure_start) * q);
  const Real error = std::abs(force_y - applied) / applied;
  _console << "[ROH force balance] t=" << t << " it=" << n_iter
           << " contact_y=" << force_y << " applied=" << applied
           << " relative_error=" << error << " captured=" << captured << std::endl;

  if (std::isfinite(error) && captured > 0 && error <= _force_rtol)
    return base;

  // Crucially, continue Newton on this SAME time step if residual convergence
  // alone is insufficient. Do not accept a force-unbalanced solution.
  return n_iter >= _iteration_limit ? MooseConvergenceStatus::DIVERGED
                                    : MooseConvergenceStatus::ITERATING;
}
