// ROH application extension for MOOSE commit badbd0ed45 (2025-03-26).
// Contact-state logic adapted from MOOSE MechanicalContactConstraint (LGPL-2.1).
// https://github.com/idaholab/moose/blob/badbd0ed45/COPYRIGHT
// https://www.gnu.org/licenses/lgpl-2.1.html
#pragma once

#include "MechanicalContactConstraint.h"

class ROHMechanicalContactConstraint : public MechanicalContactConstraint
{
public:
  static InputParameters validParams();
  explicit ROHMechanicalContactConstraint(const InputParameters & parameters);

  bool shouldApply() override;

private:
  void computeContactForceWithPositiveReleaseArea(const Node & node,
                                                  PenetrationInfo * info,
                                                  bool update_contact_set);
};
