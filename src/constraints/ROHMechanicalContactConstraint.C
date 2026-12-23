// ROH application extension for MOOSE commit badbd0ed45 (2025-03-26).
// Contact-state logic adapted from MOOSE MechanicalContactConstraint (LGPL-2.1).
// https://github.com/idaholab/moose/blob/badbd0ed45/COPYRIGHT
// https://www.gnu.org/licenses/lgpl-2.1.html
// Modified: use the magnitude of nodal area in the tension-release check.
// All force evaluation, residuals, Jacobians, history and MPI infrastructure
// remain in the original MOOSE MechanicalContactConstraint implementation.

#include "ROHMechanicalContactConstraint.h"
#include "ContactAction.h"
#include "FEProblem.h"
#include "MooseUtils.h"
#include "PenetrationLocator.h"
#include "PenetrationInfo.h"
#include "libmesh/node.h"
#include <cmath>

registerMooseObject("rohApp", ROHMechanicalContactConstraint);

InputParameters
ROHMechanicalContactConstraint::validParams()
{
  return MechanicalContactConstraint::validParams();
}

ROHMechanicalContactConstraint::ROHMechanicalContactConstraint(const InputParameters & parameters)
  : MechanicalContactConstraint(parameters)
{
}

bool
ROHMechanicalContactConstraint::shouldApply()
{
  // This virtual entry point replaces the base-class entry point; merely
  // hiding the non-virtual computeContactForce() would not be sufficient.
  const auto it = _penetration_locator._penetration_info.find(_current_node->id());
  if (it == _penetration_locator._penetration_info.end() || !it->second)
    return false;

  auto * info = it->second;
  const bool update_contact_set = _subproblem.computingNonlinearResid();
  if (_component == 0)
    computeContactForceWithPositiveReleaseArea(*_current_node, info, update_contact_set);

  if (!info->isCaptured())
    return false;

  // Keep the original contact-state bookkeeping and shared mutex.
  if (update_contact_set)
  {
    Threads::spin_mutex::scoped_lock guard(_contact_set_mutex);
    _current_contact_state.insert(_current_node->id());
  }
  return true;
}

void
ROHMechanicalContactConstraint::computeContactForceWithPositiveReleaseArea(
    const Node & node, PenetrationInfo * info, bool update_contact_set)
{
  // When no active-set update is requested, the original method already
  // bypasses both capture and release and needs no correction.
  if (!update_contact_set)
  {
    MechanicalContactConstraint::computeContactForce(node, info, false);
    return;
  }

  // Capture: preserve the geometry, tolerance and lock-count rules from
  // the pinned MOOSE version. A newly captured node is not released again
  // within the same call.
  bool captured_now = false;
  if (!info->isCaptured())
  {
    RealVectorValue offset(node - info->_closest_point);
    if (offset.norm() != 0)
      offset += gapOffset(node) * info->_normal * offset.unit() * offset.unit();
    const Real penetration = -1.0 * info->_normal * offset;
    if (MooseUtils::absoluteFuzzyGreaterEqual(penetration, 0.0, _capture_tolerance))
    {
      info->capture();
      captured_now = true;
      if (_formulation == ContactFormulation::KINEMATIC ||
          _formulation == ContactFormulation::TANGENTIAL_PENALTY)
        ++info->_locked_this_step;
    }
  }

  // Use MOOSE's unmodified contact-force algorithm. Passing false disables
  // ONLY the built-in capture/release checks in commit badbd0ed45; the force
  // calculation and friction state update still run exactly as in MOOSE.
  MechanicalContactConstraint::computeContactForce(node, info, false);

  // Release: same eligibility conditions as the original implementation.
  // The only intended physical/numerical change is abs(nodalArea(node)).
  if (_model == ContactModel::GLUED || !info->isCaptured() || captured_now ||
      _tension_release < 0.0 || (!_contact_linesearch && info->_locked_this_step >= 2))
    return;

  const Real contact_pressure =
      -(info->_normal * info->_contact_force) / std::abs(nodalArea(node));
  if (-contact_pressure >= _tension_release)
  {
    info->release();
    info->_contact_force.zero();
  }
}
