// ROH application extension for the unnormalized node-to-face Coulomb penalty model.
// Uses the existing ROHMechanicalContactConstraint (including its positive release area).
// Formula: derivative of the radial projection of a trial tangential force onto the
// Coulomb disk, at fixed contact geometry. No forces, history variables or DOFs are added.
#include "ROHConsistentContactConstraint.h"
#include "ContactAction.h"
#include "PenetrationInfo.h"
#include "PenetrationLocator.h"
#include "libmesh/node.h"
#include <algorithm>
#include <cmath>
#include <iterator>

registerMooseObject("rohApp", ROHConsistentContactConstraint);

InputParameters
ROHConsistentContactConstraint::validParams()
{
  InputParameters params = ROHMechanicalContactConstraint::validParams();
  params.addParam<Real>("consistent_start_time", 0.0,
                        "Start time for the sliding Jacobian correction.");
  params.addRangeCheckedParam<Real>("jacobian_floor_fraction", 1e-6,
    "jacobian_floor_fraction >= 0 & jacobian_floor_fraction <= 0.001",
    "Small positive tangential Jacobian-only regularization, relative to penalty.");
  return params;
}

ROHConsistentContactConstraint::ROHConsistentContactConstraint(const InputParameters & parameters)
  : ROHMechanicalContactConstraint(parameters),
    _consistent_start(getParam<Real>("consistent_start_time")),
    _jacobian_floor_fraction(getParam<Real>("jacobian_floor_fraction")),
    _fixed_penalty(getParam<Real>("penalty")),
    _mu(getParam<Real>("friction_coefficient"))
{
  if (_model != ContactModel::COULOMB || _formulation != ContactFormulation::PENALTY ||
      getParam<bool>("normalize_penalty"))
    mooseError("ROHConsistentContactConstraint requires unnormalized Coulomb penalty contact.");
}

Real
ROHConsistentContactConstraint::slidingCorrection(unsigned int column) const
{
  if (_t < _consistent_start)
    return 0.0;

  const auto it = _penetration_locator._penetration_info.find(_current_node->id());
  if (it == _penetration_locator._penetration_info.end() || !it->second)
    return 0.0;
  const auto & p = *it->second;
  if (!p.isCaptured() ||
      (p._mech_status != PenetrationInfo::MS_SLIPPING &&
       p._mech_status != PenetrationInfo::MS_SLIPPING_FRICTION))
    return 0.0;

  const auto & n = p._normal;
  const auto row = _component;
  const Real P = (row == column ? 1.0 : 0.0) - n(row) * n(column);
  const Real k = _fixed_penalty;

  // Jacobian-only floor: maintains a small search stiffness in the tangent plane.
  // This does NOT add an elastic spring or modify the contact residual.
  Real correction = k * _jacobian_floor_fraction * P;

  // This is the same trial tangential vector used by the Coulomb penalty return map,
  // projected onto the current tangent plane.
  const RealVectorValue trial_all = k * p._incremental_slip + p._contact_force_old;
  const RealVectorValue trial = trial_all - (trial_all * n) * n;
  const Real q = trial.norm();
  const Real normal_compression = std::max(Real(0.0), -(p._contact_force * n));
  const Real capacity = _mu * normal_compression;

  if (p._mech_status == PenetrationInfo::MS_SLIPPING_FRICTION &&
      q > 0.0 && capacity > 0.0)
  {
    const RealVectorValue d = trial / q;
    // Capacity changes with normal gap; the slip direction changes with
    // the tangential displacement. The normal-normal derivative is already
    // assembled by the inherited MechanicalContactConstraint.
    correction += k * (capacity / q * (P - d(row) * d(column))
                     - _mu * d(row) * n(column));
  }
  return correction;
}

Real
ROHConsistentContactConstraint::correctionShape(Moose::ConstraintJacobianType type) const
{
  // Equal and opposite transfer between the secondary node and primary face.
  switch (type)
  {
    case Moose::SecondarySecondary:
      return _test_secondary[_i][_qp] * _phi_secondary[_j][_qp];
    case Moose::SecondaryPrimary:
      return -_test_secondary[_i][_qp] * _phi_primary[_j][_qp];
    case Moose::PrimarySecondary:
      return -_test_primary[_i][_qp] * _phi_secondary[_j][_qp];
    case Moose::PrimaryPrimary:
      return _test_primary[_i][_qp] * _phi_primary[_j][_qp];
    default:
      return 0.0;
  }
}

Real
ROHConsistentContactConstraint::computeQpJacobian(Moose::ConstraintJacobianType type)
{
  const Real base = ROHMechanicalContactConstraint::computeQpJacobian(type);
  const Real extra = slidingCorrection(_component);
  return extra == 0.0 ? base : base + correctionShape(type) * extra;
}

Real
ROHConsistentContactConstraint::computeQpOffDiagJacobian(Moose::ConstraintJacobianType type,
                                                       unsigned int jvar)
{
  const Real base = ROHMechanicalContactConstraint::computeQpOffDiagJacobian(type, jvar);
  const auto it = std::find(_vars.begin(), _vars.end(), jvar);
  if (it == _vars.end())
    return base;
  const auto column = static_cast<unsigned int>(std::distance(_vars.begin(), it));
  const Real extra = slidingCorrection(column);
  return extra == 0.0 ? base : base + correctionShape(type) * extra;
}
