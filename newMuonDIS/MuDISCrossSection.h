// SPDX-License-Identifier: LGPL-3.0-or-later
// SPDX-FileCopyrightText: Copyright CERN for the benefit of the SHiP Collaboration

#ifndef NEWMUONDIS_MUDISCROSSSECTION_H_
#define NEWMUONDIS_MUDISCROSSSECTION_H_

#include <cmath>
#include <stdexcept>

namespace ShipMuDIS {
// Cross section in mb, evaluated at the Pythia beam momentum in GeV/c.
// Keep consistent with analytical_cross_section in analyseEvents.py.
inline double AnalyticalCrossSection(double momentum) {
  if (!std::isfinite(momentum) || momentum <= 0.)
    throw std::invalid_argument(
        "DIS cross section requires finite positive Pythia momentum");
  const double logarithm = std::log(momentum / 2.);
  return 0.0000599 + 0.0002839 * logarithm * logarithm;
}
}  // namespace ShipMuDIS

#endif  // NEWMUONDIS_MUDISCROSSSECTION_H_
