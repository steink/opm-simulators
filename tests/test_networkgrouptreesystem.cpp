/*
  Copyright 2026 SINTEF Digital

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

#include <config.h>

#define BOOST_TEST_MODULE NetworkGroupTreeSystemTests

#include <opm/simulators/wells/NetworkGroupTreeSystem.hpp>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/input/eclipse/Schedule/Well/WVFPDP.hpp>
#include <opm/input/eclipse/Units/UnitSystem.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace Opm;
using namespace Opm::NetworkSolve;

namespace {

// The same small, hand-checkable VFPPROD table used in test_networksolve.cpp
// (originally from test_networkpressure.cpp): table 3, LIQ/WCT/GOR/THP/GRAT,
// METRIC. FLO axis 20/100/1000/2000, THP axis 10/30 bar, WFR axis 0/0.5/1,
// GFR axis 100 (one point), ALQ axis 0 (one point).
const std::string kVfpProd = R"(
VFPPROD
     3     250.00      LIQ        WCT         GOR         THP        GRAT      METRIC   BHP      /
       20.0       100.0    1000.0     2000.0 /
      10.00      30.00 /
      0.000      0.5      1.0 /
       100.0 /
        0.0 /
  1  1  1  1    12.0   15.0   20.0   30.0 /
  1  2  1  1    13.0   16.0   21.0   31.0 /
  1  3  1  1    14.0   17.0   22.0   32.0 /
  2  1  1  1    32.0   35.0   40.0   50.0 /
  2  2  1  1    33.0   36.0   41.0   51.0 /
  2  3  1  1    34.0   37.0   42.0   52.0 /
)";

// Table 3 with twice its THP dependence (d(bhp)/d(thp) 2, not 1), as table 4:
// for the WVFPDP tests, since WVFPDP's own d/dthp, fp * dT/dthp + 1 - fp, is
// 1 whatever fp is where dT/dthp is 1.
const std::string kVfpProdSteepThp = R"(
VFPPROD
     4     250.00      LIQ        WCT         GOR         THP        GRAT      METRIC   BHP      /
       20.0       100.0    1000.0     2000.0 /
      10.00      30.00 /
      0.000      0.5      1.0 /
       100.0 /
        0.0 /
  1  1  1  1    12.0   15.0   20.0   30.0 /
  1  2  1  1    13.0   16.0   21.0   31.0 /
  1  3  1  1    14.0   17.0   22.0   32.0 /
  2  1  1  1    52.0   55.0   60.0   70.0 /
  2  2  1  1    53.0   56.0   61.0   71.0 /
  2  3  1  1    54.0   57.0   62.0   72.0 /
)";

const NetworkSolve::Parameters<double> kParams{1e-7, 50};

// The analytic Jacobian of residual() at x, against a forward difference.
// The tables are piecewise linear, so a small step inside an interval
// differences exactly; the tolerance covers round-off and the rare step that
// crosses a knot.
void checkJacobianAt(GroupTreeSystem<double>& sys, const std::vector<double>& x)
{
    sys.updateControls(x);
    const auto J = sys.jacobian(x);
    const auto r = sys.residual(x);
    const int n = sys.size();
    for (int j = 0; j < n; ++j) {
        const double h = 1e-6 * sys.columnScale(j);
        auto xh = x;
        xh[j] -= h;   // downwards: a Thp bhp may sit at its shut-in cap
        const auto rh = sys.residual(xh);
        for (int i = 0; i < n; ++i) {
            const double fd = (r[i] - rh[i]) / h;
            BOOST_TEST_INFO("J(" << i << "," << j << ")");
            BOOST_CHECK_SMALL(J(i, j) - fd, 1e-6 + 1e-4 * std::abs(fd));
        }
    }
}

// Every test system, once more with the analytic Jacobian: the Jacobian
// itself at the starting point and at a point moved off it, and the full
// solve, which must reach the same node pressures in no more iterations.
void checkAnalyticJacobian(const GroupTreeSystem<double>& sys,
                           const std::vector<double>& guess,
                           const Result<double>& fd_result)
{
    auto copy = sys;
    copy.setAnalyticJacobian(true);
    BOOST_CHECK(copy.usesAnalyticJacobian());

    auto x = copy.start(guess);
    checkJacobianAt(copy, x);
    for (auto& xj : x) {
        xj *= 0.987;   // relative, so a lambda or rate never changes sign
    }
    checkJacobianAt(copy, x);

    const auto result = NetworkSolve::solve(copy, guess, kParams, FullStep{});
    BOOST_CHECK_EQUAL(result.converged, fd_result.converged);
    BOOST_CHECK_LE(result.iterations, fd_result.iterations);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), fd_result.node_pressure.size());
    for (std::size_t i = 0; i < result.node_pressure.size(); ++i) {
        BOOST_CHECK_CLOSE(result.node_pressure[i], fd_result.node_pressure[i], 1e-6);
    }
}

struct Fixture
{
    Fixture()
        : deck(Opm::Parser{}.parseString(kVfpProd))
        , table(deck["VFPPROD"].front(), /*gaslift_opt_active=*/false, UnitSystem{})
    {
        props.addTable(table);
    }
    const Opm::Deck deck;
    const VFPProdTable table;
    VFPProdProperties<double> props;
};

// Fixture's table 3, and table 4 (kVfpProdSteepThp) for the wells.
struct SteepThpFixture
{
    SteepThpFixture()
        : deck(Opm::Parser{}.parseString(kVfpProd + kVfpProdSteepThp))
        , table(deck["VFPPROD"][0], /*gaslift_opt_active=*/false, UnitSystem{})
        , steep(deck["VFPPROD"][1], /*gaslift_opt_active=*/false, UnitSystem{})
    {
        props.addTable(table);
        props.addTable(steep);
    }
    const Opm::Deck deck;
    const VFPProdTable table;
    const VFPProdTable steep;
    VFPProdProperties<double> props;
};

} // namespace

// The simplest possible case: one node, one Pinned well (a fixed, already-
// known rate -- no group, no THP). Validates the node-pressure row and the
// VFP table wiring (tableBhp's water/oil/gas reordering in particular)
// against a direct call to the same table, with nothing else in the system
// to get in the way.
BOOST_FIXTURE_TEST_CASE(single_pinned_well, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double oil_rate = 500.0 * unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Pinned;
    w.fixed_q = {oil_rate, 0.0, 0.0};   // oil, water, gas
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    // A direct call to the same table, at the same rate and terminal
    // pressure, must give exactly the node pressure the system converged to.
    const double expected = props.bhp(3, /*aqua=*/0.0, /*liquid=*/-oil_rate, /*vapour=*/0.0,
                                      terminal, /*alq=*/0.0, 0.0, 0.0, false);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), 2U);   // terminal + N1
    BOOST_CHECK_CLOSE(result.node_pressure[0], terminal, 1e-9);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected, 1e-6);
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 1U);
    BOOST_CHECK_CLOSE(result.well_rate[0], oil_rate, 1e-9);
}

// Same shape as single_pinned_well, but the node's own branch carries a
// nonzero ALQ (BRANPROP/GRUPNET) -- addNode()'s second argument, stored in
// node_alq_ and threaded into the node row's own tableBhp() call instead of
// a hardcoded zero. The shared Fixture's table has only one ALQ axis point
// (a query at any alq would silently ignore it and this test would pass by
// accident), so this one builds its own two-point-ALQ table specifically to
// tell "alq threaded through" apart from "alq silently dropped".
BOOST_AUTO_TEST_CASE(single_pinned_well_with_node_alq)
{
    const std::string vfp_two_alq_points = R"(
VFPPROD
     7     250.00      LIQ        WCT         GOR         THP        GRAT      METRIC   BHP      /
       500.0 /
       10.00 /
        0.000 /
       100.0 /
        0.0       10.0 /
  1  1  1  1    20.0 /
  1  1  1  2    30.0 /
)";
    const auto deck = Opm::Parser{}.parseString(vfp_two_alq_points);
    const VFPProdTable table(deck["VFPPROD"].front(), /*gaslift_opt_active=*/false, UnitSystem{});
    VFPProdProperties<double> local_props;
    local_props.addTable(table);

    GroupTreeSystem<double> sys(local_props);
    const double alq = 7.5;
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/7, /*efficiency=*/1.0}, alq);
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double oil_rate = 500.0 * unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Pinned;
    w.fixed_q = {oil_rate, 0.0, 0.0};
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    const double expected_with_alq = local_props.bhp(7, 0.0, -oil_rate, 0.0, terminal, alq, 0.0, 0.0, false);
    const double expected_without_alq = local_props.bhp(7, 0.0, -oil_rate, 0.0, terminal, 0.0, 0.0, 0.0, false);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), 2U);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_with_alq, 1e-6);
    BOOST_CHECK(std::abs(result.node_pressure[1] - expected_without_alq) > 1e-3 * unit::barsa);
}

// One well, Group-controlled, tied to one Active node's own lambda -- the
// single-well case makes lambda closed-form (no THP member under this node to
// couple it to pressure) regardless of the well's own guide rate: whatever it
// is, a lone well gets the whole target. Exercises the ownWells guideRate/
// efficiency split (Part 1's fix) and the affine-IPR-inversion (bhpFromTarget)
// for the first time, not just the pass-through node row Test 1 covered.
BOOST_FIXTURE_TEST_CASE(single_group_controlled_well, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double target = 300.0 * unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::ActiveNode a;
    a.mode = Opm::Well::ProducerCMode::ORAT;
    a.target = target;
    const int active_idx = sys.addActiveNode(a);

    // ipr_a/ipr_b picked so the well can deliver the target at all (the
    // pivot point doesn't need to be anywhere in particular -- the test
    // checks internal consistency against a direct table call, not a
    // hand-computed bhp).
    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Group;
    w.active_node = active_idx;
    w.guide_rate = 150.0 * unit::cubic(unit::meter) / unit::day;   // different from target: lambda != 1
    w.ipr_b[0] = -target / (50.0 * unit::barsa);
    w.ipr_a[0] = target - w.ipr_b[0] * (20.0 * unit::barsa);       // q(oil) = target at bhp = 20 bar
    const int well_idx = sys.addWell(w);
    sys.activeNode(active_idx).own_wells.push_back(well_idx);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    // The lone well under this Active node gets the whole target, whatever
    // its own guide rate is.
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 1U);
    BOOST_CHECK_CLOSE(result.well_rate[0], target, 1e-6);

    // Internal consistency: the converged node pressure must be exactly what
    // the same table gives directly for the rates the system converged to.
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 1U);
    const auto& q = result.well_phase_rates[0];
    const double expected = props.bhp(3, /*aqua=*/-q[1], /*liquid=*/-q[0], /*vapour=*/-q[2],
                                      terminal, /*alq=*/0.0, 0.0, 0.0, false);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), 2U);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected, 1e-6);
}

// Group control and the network count a well with different efficiencies
// when WEFAC/GEFAC say NO for the network (e.g. GEFAC 0.93 NO on a group
// between the well and its active group): the target row must use group
// control's (target_efficiency), the node flow the network's (efficiency).
BOOST_FIXTURE_TEST_CASE(target_row_uses_the_group_control_efficiency, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double target = 300.0 * unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::ActiveNode a;
    a.mode = Opm::Well::ProducerCMode::ORAT;
    a.target = target;
    const int active_idx = sys.addActiveNode(a);

    const double group_efficiency = 0.93;
    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Group;
    w.active_node = active_idx;
    w.efficiency = 1.0;
    w.target_efficiency = group_efficiency;
    w.guide_rate = 150.0 * unit::cubic(unit::meter) / unit::day;
    w.ipr_b[0] = -target / (50.0 * unit::barsa);
    w.ipr_a[0] = target - w.ipr_b[0] * (20.0 * unit::barsa);
    const int well_idx = sys.addWell(w);
    sys.activeNode(active_idx).own_wells.push_back(well_idx);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    // Group control: 0.93 * q = target.
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 1U);
    BOOST_CHECK_CLOSE(result.well_rate[0], target / group_efficiency, 1e-6);

    // Network: the branch carries the well's rate at efficiency 1.
    const auto& q = result.well_phase_rates[0];
    const double expected = props.bhp(3, -q[1], -q[0], -q[2], terminal, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected, 1e-6);
}

// The tubing table's datum is not the well's reference depth: the Thp row
// must give bhp = table(thp, q) - vfp_dp, the correction the well's own solve
// applies, or the network and the well disagree about whether it can lift.
BOOST_FIXTURE_TEST_CASE(thp_well_applies_the_datum_depth_correction, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Thp;
    w.vfp_table = 3;
    w.vfp_dp = 2.0 * unit::barsa;
    const double q_pivot = 500.0 * unit::cubic(unit::meter) / unit::day;
    w.ipr_b[0] = -q_pivot / (50.0 * unit::barsa);
    w.ipr_a[0] = q_pivot - w.ipr_b[0] * (15.0 * unit::barsa);
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    const auto& q = result.well_phase_rates[0];
    const double table = props.bhp(3, -q[1], -q[0], -q[2], result.node_pressure[1], 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.well_bhp[0], table - w.vfp_dp, 1e-6);
}

// WVFPDP: the well's bhp at a THP is the table's T plus its adjustment and
// (fp - 1) * (T - thp), less vfp_dp, as in the well's own solve
// (WellBhpThpCalculator::calculateBhpFromThp(), WVFPDP::getPressureLoss()).
// The Thp row and its analytic Jacobian use it, and so does the operating
// point at a node pressure; the slope limit, on the table's curve, is divided
// by fp.
BOOST_FIXTURE_TEST_CASE(thp_well_applies_wvfpdp, SteepThpFixture)
{
    const auto wvfpdp_deck = Opm::Parser{}.parseString("WVFPDP\n 'W1' 3.0 1.3 /\n/\n");
    WVFPDP wvfpdp;
    wvfpdp.update(wvfpdp_deck["WVFPDP"].back().getRecord(0));

    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    sys.setTerminalPressure(10.0 * unit::barsa);

    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Thp;
    w.vfp_table = 4;
    w.vfp_dp = 2.0 * unit::barsa;
    w.wvfpdp_dp = wvfpdp.getPressureAdjustment();
    w.wvfpdp_fp = wvfpdp.getPLossScalingFactor();
    BOOST_CHECK_CLOSE(w.wvfpdp_dp, 3.0 * unit::barsa, 1e-12);
    BOOST_CHECK_CLOSE(w.wvfpdp_fp, 1.3, 1e-12);
    const double q_pivot = 500.0 * unit::cubic(unit::meter) / unit::day;
    w.ipr_b[0] = -q_pivot / (50.0 * unit::barsa);
    w.ipr_a[0] = q_pivot - w.ipr_b[0] * (15.0 * unit::barsa);

    auto plain = w;
    plain.wvfpdp_dp = 0.0;
    plain.wvfpdp_fp = 1.0;
    const auto limit = sys.iprSlopeLimit(w);
    const auto plain_limit = sys.iprSlopeLimit(plain);
    BOOST_REQUIRE(limit.has_value() && plain_limit.has_value());
    BOOST_CHECK_CLOSE(*limit, *plain_limit / 1.3, 1e-10);
    w.ipr_slope_limit = limit;
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    const double thp = result.node_pressure[1];
    const auto& q = result.well_phase_rates[0];
    const double table = props.bhp(4, -q[1], -q[0], -q[2], thp, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.well_bhp[0],
                      table - w.vfp_dp + wvfpdp.getPressureLoss(table, thp), 1e-6);

    const auto cap = sys.capacityAtNodePressure(0, thp);
    BOOST_REQUIRE(cap.has_value());
    BOOST_CHECK(cap->on_real_curve);
    BOOST_CHECK_CLOSE(cap->bhp, result.well_bhp[0], 1e-6);
}

// A fixed-pressure node below the root (another root of the network that also
// feeds a node further up, as in NETWORK-01-MULTIROOT): N2 is pinned at its own
// pressure and its Thp well is solved against it, while its flow still counts
// in N1's, whose pressure follows from the terminal as usual.
BOOST_FIXTURE_TEST_CASE(fixed_pressure_node_below_the_root, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const int n2 = sys.addNode(Node{"N2", /*parent=*/1, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    const double fixed = 22.0 * unit::barsa;
    sys.setTerminalPressure(terminal);
    sys.setFixedPressure(n2, fixed);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::Well w1;
    w1.name = "W1";
    w1.node = 1;
    w1.kind = GroupTreeSystem<double>::WellKind::Pinned;
    w1.fixed_q = {500.0 * m3d, 0.0, 0.0};
    sys.addWell(w1);

    GroupTreeSystem<double>::Well w2;
    w2.name = "W2";
    w2.node = n2;
    w2.kind = GroupTreeSystem<double>::WellKind::Thp;
    w2.vfp_table = 3;
    const double q_pivot = 500.0 * m3d;
    w2.ipr_b[0] = -q_pivot / (50.0 * unit::barsa);
    w2.ipr_a[0] = q_pivot - w2.ipr_b[0] * (15.0 * unit::barsa);
    sys.addWell(w2);

    const std::vector<double> guess{15.0 * unit::barsa, 15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), 3U);   // terminal, N1, N2

    // N2 sits at its fixed pressure, whatever the branch above would say.
    BOOST_CHECK_CLOSE(result.node_pressure[2], fixed, 1e-9);

    // W2 is solved against N2's fixed pressure as its thp.
    const double bhp = result.well_bhp[1];
    const auto& q2 = result.well_phase_rates[1];
    BOOST_CHECK_CLOSE(bhp, props.bhp(3, -q2[1], -q2[0], -q2[2], fixed, 0.0, 0.0, 0.0, false), 1e-6);

    // N1 carries both wells' flow, and follows from the terminal.
    const double q_total = w1.fixed_q[0] + q2[0];
    BOOST_CHECK_CLOSE(result.node_pressure[1],
                      props.bhp(3, 0.0, -q_total, 0.0, terminal, 0.0, 0.0, 0.0, false), 1e-6);
}

// One well, on the network's THP control -- the one kind not covered above,
// and the only one with a genuine unknown of its own (bhp) and real two-way
// pressure coupling: the well's own row needs its node's pressure (its thp)
// to get its bhp, and the node's own row needs the well's rate (from that
// same bhp) to get its pressure. Reusing the same VFP table for both the
// well's tubing curve and the node's branch curve is physically odd but
// numerically exactly what is needed to exercise that coupling -- nothing
// about the class cares what a table number "means".
BOOST_FIXTURE_TEST_CASE(single_thp_controlled_well, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Thp;
    w.vfp_table = 3;
    const double q_pivot = 500.0 * unit::cubic(unit::meter) / unit::day;
    w.ipr_b[0] = -q_pivot / (50.0 * unit::barsa);
    w.ipr_a[0] = q_pivot - w.ipr_b[0] * (15.0 * unit::barsa);   // q(oil) = q_pivot at bhp = 15 bar
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_TEST_MESSAGE(fmt::format("converged in {} iterations, node_pressure={:.4f} bar, well_bhp={:.4f} bar",
                                    result.iterations, result.node_pressure[1] / unit::barsa,
                                    result.well_bhp[0] / unit::barsa));
    // The starting guess (15 bar for both node pressure and bhp) is not
    // already a solution -- at that guess the well's own row alone wants
    // bhp = tableBhp(3, thp=15bar, q(bhp=15bar)) != 15 bar, so a real Newton
    // step was needed, not just a lucky initial guess.
    BOOST_CHECK(std::abs(result.iterations) >= 1);
    BOOST_CHECK(std::abs(result.node_pressure[1] - guess[0]) > 1e-3 * unit::barsa
                || std::abs(result.well_bhp[0] - guess[0]) > 1e-3 * unit::barsa);

    // Both of the coupled equations must hold at the converged state: the
    // well's own bhp against the table at its node's (converged) pressure,
    // and that node's pressure against the table at the terminal, for the
    // rate the converged bhp implies.
    BOOST_REQUIRE_EQUAL(result.well_bhp.size(), 1U);
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 1U);
    BOOST_REQUIRE_EQUAL(result.node_pressure.size(), 2U);
    const double bhp = result.well_bhp[0];
    const auto& q = result.well_phase_rates[0];
    BOOST_CHECK_CLOSE(q[0], w.ipr_a[0] + w.ipr_b[0] * bhp, 1e-9);   // ipr itself, sanity check

    const double expected_bhp = props.bhp(3, /*aqua=*/-q[1], /*liquid=*/-q[0], /*vapour=*/-q[2],
                                          result.node_pressure[1], /*alq=*/0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(bhp, expected_bhp, 1e-6);

    const double expected_node_pressure = props.bhp(3, /*aqua=*/-q[1], /*liquid=*/-q[0], /*vapour=*/-q[2],
                                                    terminal, /*alq=*/0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_node_pressure, 1e-6);
}

// The safety net a Thp well needs before ~Lambda even exists: this well's ipr
// is so depleted (bhp_shutin = 5 bar) that no bhp in the table's own range
// (its lowest corner, thp=10/flo=20, is already 12 bar) can ever match the
// tubing curve -- there is no valid, positive-flow operating point at all.
// Left unguarded, Newton would chase a crossing that does not exist and push
// bhp past bhp_shutin (negative phase rates, meaningless for production).
// updateControls()/limitStep() must instead settle it exactly at bhp_shutin,
// zero rate, decoupled from thp -- the node has no table of its own here
// specifically so its row cannot mask the well's row settling correctly.
BOOST_FIXTURE_TEST_CASE(thp_well_capped_at_its_own_shut_in_bhp, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/NoTable, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Thp;
    w.vfp_table = 3;
    const double bhp_shutin = 5.0 * unit::barsa;
    const double q_pivot = 500.0 * unit::cubic(unit::meter) / unit::day;
    w.ipr_b[0] = -q_pivot / (50.0 * unit::barsa);
    w.ipr_a[0] = -w.ipr_b[0] * bhp_shutin;   // q(bhp_shutin) = 0 exactly
    sys.addWell(w);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_TEST_MESSAGE(fmt::format("converged in {} iterations: bhp={:.4f} bar, rate={:.4f} m3/d",
                                    result.iterations, result.well_bhp[0] / unit::barsa,
                                    result.well_rate[0] / (unit::cubic(unit::meter) / unit::day)));

    BOOST_REQUIRE_EQUAL(result.well_bhp.size(), 1U);
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 1U);
    BOOST_CHECK_CLOSE(result.well_bhp[0], bhp_shutin, 1e-6);
    BOOST_CHECK_SMALL(result.well_rate[0], 1e-6 * q_pivot);
}

// The case the whole "keep lambda explicit" design point is about: one
// Active node with both a group-controlled well (tied to its lambda) and a
// THP-controlled well (a genuine unknown, pressure-dependent) under it. Their
// rates are coupled *through* that shared lambda -- checked directly via the
// node's own target equation, sum(both wells' oil) == target, which only
// holds if lambda genuinely adjusted for whatever the THP well's converged
// rate turned out to be.
BOOST_FIXTURE_TEST_CASE(mixed_group_and_thp_wells_share_one_lambda, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double target = 800.0 * unit::cubic(unit::meter) / unit::day;
    GroupTreeSystem<double>::ActiveNode a;
    a.mode = Opm::Well::ProducerCMode::ORAT;
    a.target = target;
    const int active_idx = sys.addActiveNode(a);

    GroupTreeSystem<double>::Well g;
    g.name = "G1";
    g.node = 1;
    g.kind = GroupTreeSystem<double>::WellKind::Group;
    g.active_node = active_idx;
    g.guide_rate = 300.0 * unit::cubic(unit::meter) / unit::day;
    const double g_pivot = 400.0 * unit::cubic(unit::meter) / unit::day;
    g.ipr_b[0] = -g_pivot / (50.0 * unit::barsa);
    g.ipr_a[0] = g_pivot - g.ipr_b[0] * (20.0 * unit::barsa);
    const int g_idx = sys.addWell(g);

    GroupTreeSystem<double>::Well t;
    t.name = "T1";
    t.node = 1;
    t.kind = GroupTreeSystem<double>::WellKind::Thp;
    t.vfp_table = 3;
    t.efficiency = 0.9;   // exercised here too: efficiency scales this well's
                          // contribution to both the node and the active-node sum
    const double t_pivot = 300.0 * unit::cubic(unit::meter) / unit::day;
    t.ipr_b[0] = -t_pivot / (50.0 * unit::barsa);
    t.ipr_a[0] = t_pivot - t.ipr_b[0] * (18.0 * unit::barsa);
    const int t_idx = sys.addWell(t);

    sys.activeNode(active_idx).own_wells.push_back(g_idx);
    sys.activeNode(active_idx).member_wells.emplace_back(t_idx, t.efficiency);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_TEST_MESSAGE(fmt::format("converged in {} iterations: G1={:.2f} T1={:.2f} m3/d, node_pressure={:.4f} bar",
                                    result.iterations, result.well_rate[0] / (unit::cubic(unit::meter) / unit::day),
                                    result.well_rate[1] / (unit::cubic(unit::meter) / unit::day),
                                    result.node_pressure[1] / unit::barsa));

    // The active node's own target equation: this only holds if lambda
    // genuinely responded to the THP well's (pressure-dependent) rate.
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 2U);
    const double g1_oil = result.well_rate[0];
    const double t1_oil = result.well_rate[1];
    BOOST_CHECK_CLOSE(g1_oil + t.efficiency * t1_oil, target, 1e-6);

    // Node-pressure self-consistency, both wells' full phase triples,
    // efficiency-scaled (G1's efficiency is the default 1.0).
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 2U);
    std::array<double, 3> q_node{};
    for (int p = 0; p < 3; ++p) {
        q_node[p] = result.well_phase_rates[0][p] + t.efficiency * result.well_phase_rates[1][p];
    }
    const double expected_node_pressure = props.bhp(3, -q_node[1], -q_node[0], -q_node[2],
                                                    terminal, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_node_pressure, 1e-6);

    // T1's own row, same self-consistency check as the single-THP-well test.
    const double expected_t1_bhp = props.bhp(3, -result.well_phase_rates[1][1], -result.well_phase_rates[1][0],
                                             -result.well_phase_rates[1][2], result.node_pressure[1],
                                             0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.well_bhp[1], expected_t1_bhp, 1e-6);
}

// A nested Active node: PLAT (parent, target Tp) has its own well *and* a
// nested child GP1 (its own target Tc) beneath it. PLAT's row must pick up
// GP1's *target* -- a constant, efficiency-scaled -- not any of GP1's own
// wells or lambda: lambda_PLAT = (Tp - eff*Tc) / (PLAT's own guide rates)
// should hold exactly regardless of anything happening inside GP1, which is
// the whole point of activeChildren referencing by name/target rather than
// flattening a second binding constraint away.
BOOST_FIXTURE_TEST_CASE(nested_active_node_uses_the_childs_target_not_its_wells, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double Tc = 300.0 * unit::cubic(unit::meter) / unit::day;
    const double Tp = 1000.0 * unit::cubic(unit::meter) / unit::day;
    const double eff_child = 0.9;

    GroupTreeSystem<double>::ActiveNode child;
    child.mode = Opm::Well::ProducerCMode::ORAT;
    child.target = Tc;
    const int child_idx = sys.addActiveNode(child);

    GroupTreeSystem<double>::ActiveNode parent;
    parent.mode = Opm::Well::ProducerCMode::ORAT;
    parent.target = Tp;
    const int parent_idx = sys.addActiveNode(parent);

    GroupTreeSystem<double>::Well wc;
    wc.name = "WC";
    wc.node = 1;
    wc.kind = GroupTreeSystem<double>::WellKind::Group;
    wc.active_node = child_idx;
    wc.guide_rate = 150.0 * unit::cubic(unit::meter) / unit::day;   // irrelevant: lone well gets the whole target
    const double wc_pivot = 400.0 * unit::cubic(unit::meter) / unit::day;
    wc.ipr_b[0] = -wc_pivot / (50.0 * unit::barsa);
    wc.ipr_a[0] = wc_pivot - wc.ipr_b[0] * (20.0 * unit::barsa);
    const int wc_idx = sys.addWell(wc);

    GroupTreeSystem<double>::Well wp;
    wp.name = "WP";
    wp.node = 1;
    wp.kind = GroupTreeSystem<double>::WellKind::Group;
    wp.active_node = parent_idx;
    wp.guide_rate = 400.0 * unit::cubic(unit::meter) / unit::day;
    const double wp_pivot = 900.0 * unit::cubic(unit::meter) / unit::day;
    wp.ipr_b[0] = -wp_pivot / (50.0 * unit::barsa);
    wp.ipr_a[0] = wp_pivot - wp.ipr_b[0] * (20.0 * unit::barsa);
    const int wp_idx = sys.addWell(wp);

    sys.activeNode(child_idx).own_wells.push_back(wc_idx);
    sys.activeNode(parent_idx).own_wells.push_back(wp_idx);
    sys.activeNode(parent_idx).active_children.emplace_back(child_idx, eff_child);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    // GP1 (child) is a lone well: it gets its whole target, exactly, no
    // matter what PLAT (parent) is doing.
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 2U);
    const double wc_oil = result.well_rate[0];
    const double wp_oil = result.well_rate[1];
    BOOST_CHECK_CLOSE(wc_oil, Tc, 1e-6);

    // PLAT's own target equation: its own well plus eff_child * GP1's actual
    // oil total. Both modes are ORAT here, so that total is numerically the
    // same as GP1's target Tc -- this test alone cannot tell "uses GP1's
    // target" and "uses GP1's actual oil total" apart; see
    // nested_active_node_with_different_modes_must_project_not_copy_target
    // for the case where the two genuinely differ.
    BOOST_CHECK_CLOSE(wp_oil + eff_child * Tc, Tp, 1e-6);

    // Node-pressure self-consistency: both wells feed the same physical node,
    // each at its own (default 1.0) network efficiency -- eff_child never
    // enters the physical flow balance, only PLAT's own target bookkeeping.
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 2U);
    std::array<double, 3> q_node{};
    for (int p = 0; p < 3; ++p) {
        q_node[p] = result.well_phase_rates[0][p] + result.well_phase_rates[1][p];
    }
    const double expected_node_pressure = props.bhp(3, -q_node[1], -q_node[0], -q_node[2],
                                                    terminal, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_node_pressure, 1e-6);
}

// The bug the previous test could not have caught: PLAT is ORAT, GP1 (nested
// beneath it) is WRAT. GP1's own row only pins its *water* total to its
// target -- it says nothing about GP1's oil total, which is a different
// number entirely (GP1's well has separate oil and water IPR coefficients,
// both evaluated at the one bhp GP1's water equation settles on). PLAT's own
// row must sum that actual oil total, not GP1's (water-valued) target --
// using the target directly would silently add a water-rate number into an
// oil-rate sum.
BOOST_FIXTURE_TEST_CASE(nested_active_node_with_different_modes_must_project_not_copy_target, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    const double Tc_water = 200.0 * m3d;    // GP1's own target: WATER
    const double Tp_oil = 1000.0 * m3d;     // PLAT's own target: OIL
    const double eff_child = 0.8;

    GroupTreeSystem<double>::ActiveNode child;
    child.mode = Opm::Well::ProducerCMode::WRAT;
    child.target = Tc_water;
    const int child_idx = sys.addActiveNode(child);

    GroupTreeSystem<double>::ActiveNode parent;
    parent.mode = Opm::Well::ProducerCMode::ORAT;
    parent.target = Tp_oil;
    const int parent_idx = sys.addActiveNode(parent);

    // GP1's one well: its own row ties WATER to lambda_child (bhp comes out
    // at 20 bar, the pivot, since a lone well gets the whole target exactly);
    // its OIL rate at that same bhp is a completely separate number, fixed by
    // separate ipr_a/ipr_b[oil] coefficients unrelated to the water ones.
    GroupTreeSystem<double>::Well wc;
    wc.name = "GP1_WELL";
    wc.node = 1;
    wc.kind = GroupTreeSystem<double>::WellKind::Group;
    wc.active_node = child_idx;
    wc.guide_rate = 150.0 * m3d;   // irrelevant, lone well under GP1
    wc.ipr_b[GroupTreeSystem<double>::kWater] = -Tc_water / (50.0 * unit::barsa);
    wc.ipr_a[GroupTreeSystem<double>::kWater] =
        Tc_water - wc.ipr_b[GroupTreeSystem<double>::kWater] * (20.0 * unit::barsa);
    const double wc_oil_at_pivot = 150.0 * m3d;   // deliberately unrelated to Tc_water
    wc.ipr_b[GroupTreeSystem<double>::kOil] = -wc_oil_at_pivot / (80.0 * unit::barsa);
    wc.ipr_a[GroupTreeSystem<double>::kOil] =
        wc_oil_at_pivot - wc.ipr_b[GroupTreeSystem<double>::kOil] * (20.0 * unit::barsa);
    const int wc_idx = sys.addWell(wc);

    // PLAT's own well: whatever is left of Tp_oil after GP1's (efficiency-
    // scaled) oil contribution.
    GroupTreeSystem<double>::Well wp;
    wp.name = "PLAT_WELL";
    wp.node = 1;
    wp.kind = GroupTreeSystem<double>::WellKind::Group;
    wp.active_node = parent_idx;
    wp.guide_rate = 400.0 * m3d;   // irrelevant, lone well under PLAT
    const double expected_wp_oil = Tp_oil - eff_child * wc_oil_at_pivot;   // 1000 - 0.8*150 = 880
    wp.ipr_b[GroupTreeSystem<double>::kOil] = -expected_wp_oil / (50.0 * unit::barsa);
    wp.ipr_a[GroupTreeSystem<double>::kOil] =
        expected_wp_oil - wp.ipr_b[GroupTreeSystem<double>::kOil] * (20.0 * unit::barsa);
    const int wp_idx = sys.addWell(wp);

    sys.activeNode(child_idx).own_wells.push_back(wc_idx);
    sys.activeNode(parent_idx).own_wells.push_back(wp_idx);
    sys.activeNode(parent_idx).active_children.emplace_back(child_idx, eff_child);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 2U);
    const auto& q_wc = result.well_phase_rates[0];
    const auto& q_wp = result.well_phase_rates[1];
    BOOST_TEST_MESSAGE(fmt::format("GP1: water={:.2f} oil={:.2f}  PLAT: oil={:.2f} m3/d",
                                    q_wc[GroupTreeSystem<double>::kWater] / m3d,
                                    q_wc[GroupTreeSystem<double>::kOil] / m3d,
                                    q_wp[GroupTreeSystem<double>::kOil] / m3d));

    // GP1's own row: water, exactly its target (unaffected by the bug either way).
    BOOST_CHECK_CLOSE(q_wc[GroupTreeSystem<double>::kWater], Tc_water, 1e-6);
    // GP1's oil is a different number entirely -- the bug would never check
    // this value at all, but it is what PLAT's row needs.
    BOOST_CHECK_CLOSE(q_wc[GroupTreeSystem<double>::kOil], wc_oil_at_pivot, 1e-6);
    // The assertion the bug fails: with the old code, PLAT's row would have
    // solved wp_oil = Tp_oil - eff_child * Tc_water = 1000 - 0.8*200 = 840,
    // not the correct 1000 - 0.8*150 = 880.
    BOOST_CHECK_CLOSE(q_wp[GroupTreeSystem<double>::kOil], expected_wp_oil, 1e-6);
    BOOST_CHECK_CLOSE(q_wp[GroupTreeSystem<double>::kOil] + eff_child * q_wc[GroupTreeSystem<double>::kOil],
                      Tp_oil, 1e-6);
}

// Coverage for the case discussed after the fix above: PLAT (parent) and GP1
// (child) are on the *same* mode (both ORAT), but GP1's only member is a THP
// well, not a group-controlled one. A THP well's rate has a genuine nonzero
// pressure derivative; PLAT's row needs to see that derivative through GP1
// (activeNodeTotal recurses into member_wells exactly the same as own_wells, so
// it does, uniformly, regardless of mode -- this is what makes the fix from
// the previous test also correct here, not just for the cross-mode case).
// Unlike that test, a "read GP1's target directly" version would reach the
// *same* converged numbers here (GP1's own row still forces its actual oil
// total to its target either way), so this cannot demonstrate the old
// formulation was wrong by checking a value -- what it could have been wrong
// about is the quality of the local linearization Newton uses to get there,
// which is not something a converged-value assertion observes. This test is
// coverage for the configuration (it does converge, to the physically
// expected numbers), not a regression test for this specific point.
BOOST_FIXTURE_TEST_CASE(nested_active_node_with_a_thp_well_under_the_child, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    const double Tc = 300.0 * m3d;    // GP1's own target, ORAT -- same mode as PLAT
    const double Tp = 1000.0 * m3d;   // PLAT's own target, ORAT
    const double eff_child = 0.85;

    GroupTreeSystem<double>::ActiveNode child;
    child.mode = Opm::Well::ProducerCMode::ORAT;
    child.target = Tc;
    const int child_idx = sys.addActiveNode(child);

    GroupTreeSystem<double>::ActiveNode parent;
    parent.mode = Opm::Well::ProducerCMode::ORAT;
    parent.target = Tp;
    const int parent_idx = sys.addActiveNode(parent);

    // GP1 needs a group-controlled member too, not just the THP well: with
    // nothing tied to lambda_child, GP1's own row would have zero Jacobian
    // column for lambda_child (a real edge case this test tripped over, see
    // the discussion) -- a singular system, not something this test is about.
    GroupTreeSystem<double>::Well wt;
    wt.name = "GP1_THP_WELL";
    wt.node = 1;
    wt.kind = GroupTreeSystem<double>::WellKind::Thp;
    wt.vfp_table = 3;
    const double t_pivot = 120.0 * m3d;
    wt.ipr_b[GroupTreeSystem<double>::kOil] = -t_pivot / (50.0 * unit::barsa);
    wt.ipr_a[GroupTreeSystem<double>::kOil] =
        t_pivot - wt.ipr_b[GroupTreeSystem<double>::kOil] * (18.0 * unit::barsa);
    const int wt_idx = sys.addWell(wt);

    GroupTreeSystem<double>::Well wg;
    wg.name = "GP1_GROUP_WELL";
    wg.node = 1;
    wg.kind = GroupTreeSystem<double>::WellKind::Group;
    wg.active_node = child_idx;
    wg.guide_rate = 200.0 * m3d;
    const double wg_pivot = 250.0 * m3d;   // plenty of headroom over Tc - t_pivot
    wg.ipr_b[GroupTreeSystem<double>::kOil] = -wg_pivot / (50.0 * unit::barsa);
    wg.ipr_a[GroupTreeSystem<double>::kOil] =
        wg_pivot - wg.ipr_b[GroupTreeSystem<double>::kOil] * (20.0 * unit::barsa);
    const int wg_idx = sys.addWell(wg);

    GroupTreeSystem<double>::Well wp;
    wp.name = "PLAT_WELL";
    wp.node = 1;
    wp.kind = GroupTreeSystem<double>::WellKind::Group;
    wp.active_node = parent_idx;
    wp.guide_rate = 400.0 * m3d;   // irrelevant, lone well under PLAT
    const double expected_wp_oil = Tp - eff_child * Tc;   // 1000 - 0.85*300 = 745
    wp.ipr_b[GroupTreeSystem<double>::kOil] = -expected_wp_oil / (50.0 * unit::barsa);
    wp.ipr_a[GroupTreeSystem<double>::kOil] =
        expected_wp_oil - wp.ipr_b[GroupTreeSystem<double>::kOil] * (20.0 * unit::barsa);
    const int wp_idx = sys.addWell(wp);

    sys.activeNode(child_idx).member_wells.emplace_back(wt_idx, wt.efficiency);
    sys.activeNode(child_idx).own_wells.push_back(wg_idx);
    sys.activeNode(parent_idx).own_wells.push_back(wp_idx);
    sys.activeNode(parent_idx).active_children.emplace_back(child_idx, eff_child);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 3U);
    const double wt_oil = result.well_rate[0];
    const double wg_oil = result.well_rate[1];
    const double wp_oil = result.well_rate[2];
    BOOST_TEST_MESSAGE(fmt::format("GP1: thp={:.2f} group={:.2f}  PLAT={:.2f} m3/d",
                                    wt_oil / m3d, wg_oil / m3d, wp_oil / m3d));

    // GP1's own row: its group well fills in whatever the THP well doesn't
    // deliver, so the two together hit GP1's target exactly -- lambda_child
    // genuinely responds to the THP well's (pressure-dependent) rate here.
    BOOST_CHECK_CLOSE(wt_oil + wg_oil, Tc, 1e-6);
    // PLAT's row: its own well plus eff_child * GP1's actual total (== Tc).
    BOOST_CHECK_CLOSE(wp_oil, expected_wp_oil, 1e-6);
    BOOST_CHECK_CLOSE(wp_oil + eff_child * (wt_oil + wg_oil), Tp, 1e-6);
}

// Case B from the design discussion: GP1's *only* member is a THP well --
// own_wells is empty, so finalize() must drop GP1's row/lambda entirely (a
// naive implementation gives lambda_GP1 a zero Jacobian column: singular,
// result.converged == false). GP1's target is then unenforceable -- nothing
// left, network-side, can move its total toward it -- so unlike every other
// test here, GP1's THP well is *not* expected to land anywhere near Tc; it
// settles wherever its own pressure-coupled physics puts it. PLAT still
// needs GP1's actual (whatever that turns out to be) oil total, via
// activeNodeTotal(), which works the same whether or not GP1 has a row of
// its own.
BOOST_FIXTURE_TEST_CASE(active_node_with_empty_own_wells_has_its_row_dropped, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    const double Tc = 300.0 * m3d;    // GP1's target: unenforceable, kept only to show it is ignored
    const double Tp = 1000.0 * m3d;
    const double eff_child = 0.8;

    GroupTreeSystem<double>::ActiveNode child;
    child.mode = Opm::Well::ProducerCMode::ORAT;
    child.target = Tc;
    const int child_idx = sys.addActiveNode(child);

    GroupTreeSystem<double>::ActiveNode parent;
    parent.mode = Opm::Well::ProducerCMode::ORAT;
    parent.target = Tp;
    const int parent_idx = sys.addActiveNode(parent);

    GroupTreeSystem<double>::Well wt;
    wt.name = "GP1_ONLY_WELL";
    wt.node = 1;
    wt.kind = GroupTreeSystem<double>::WellKind::Thp;
    wt.vfp_table = 3;
    const double t_pivot = 150.0 * m3d;   // deliberately far from Tc=300
    wt.ipr_b[GroupTreeSystem<double>::kOil] = -t_pivot / (50.0 * unit::barsa);
    wt.ipr_a[GroupTreeSystem<double>::kOil] =
        t_pivot - wt.ipr_b[GroupTreeSystem<double>::kOil] * (18.0 * unit::barsa);
    const int wt_idx = sys.addWell(wt);

    GroupTreeSystem<double>::Well wp;
    wp.name = "PLAT_WELL";
    wp.node = 1;
    wp.kind = GroupTreeSystem<double>::WellKind::Group;
    wp.active_node = parent_idx;
    wp.guide_rate = 400.0 * m3d;
    // PLAT's own well doesn't know what GP1 will actually deliver either --
    // give it enough headroom to cover whatever's left of Tp.
    const double wp_pivot = 900.0 * m3d;
    wp.ipr_b[GroupTreeSystem<double>::kOil] = -wp_pivot / (50.0 * unit::barsa);
    wp.ipr_a[GroupTreeSystem<double>::kOil] =
        wp_pivot - wp.ipr_b[GroupTreeSystem<double>::kOil] * (20.0 * unit::barsa);
    const int wp_idx = sys.addWell(wp);

    sys.activeNode(child_idx).member_wells.emplace_back(wt_idx, wt.efficiency);
    sys.activeNode(parent_idx).own_wells.push_back(wp_idx);
    sys.activeNode(parent_idx).active_children.emplace_back(child_idx, eff_child);

    sys.finalize();
    // The point of finalize(): GP1 (empty own_wells) gets no lambda; only
    // PLAT does. One fewer unknown than a naive "one lambda per active node"
    // count would give.
    BOOST_CHECK_EQUAL(sys.numActiveNodes(), 2);
    BOOST_CHECK_EQUAL(sys.numActiveLambdas(), 1);
    BOOST_CHECK_EQUAL(sys.size(), sys.numNodes() + sys.numActiveLambdas() + 2 /*the bhps of one thp and one group well*/);

    const std::vector<double> guess{15.0 * unit::barsa};
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);
    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 2U);
    const double gp1_oil = result.well_rate[0];
    const double plat_oil = result.well_rate[1];
    BOOST_TEST_MESSAGE(fmt::format("GP1(thp, unenforced target {:.0f})={:.2f}  PLAT={:.2f} m3/d",
                                    Tc / m3d, gp1_oil / m3d, plat_oil / m3d));

    // GP1's target is not met -- nothing here enforces it any more.
    BOOST_CHECK(std::abs(gp1_oil - Tc) > 1.0 * m3d);
    // PLAT's row still holds, using GP1's actual (unenforced) total.
    BOOST_CHECK_CLOSE(plat_oil + eff_child * gp1_oil, Tp, 1e-6);
    // PLAT_WELL's bhp is an unknown of its own, on its IPR at its rate.
    BOOST_REQUIRE_EQUAL(result.well_bhp.size(), 2U);
    BOOST_CHECK_CLOSE(result.well_bhp[1],
                      (plat_oil - wp.ipr_a[GroupTreeSystem<double>::kOil]) / wp.ipr_b[GroupTreeSystem<double>::kOil],
                      1e-8);

    // Node-pressure self-consistency, as in every other test.
    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 2U);
    std::array<double, 3> q_node{};
    for (int p = 0; p < 3; ++p) {
        q_node[p] = result.well_phase_rates[0][p] + result.well_phase_rates[1][p];
    }
    const double expected_node_pressure = props.bhp(3, -q_node[1], -q_node[0], -q_node[2],
                                                    terminal, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_node_pressure, 1e-6);
}

// setSwitchingData(): a Group well follows its own Active node with its own
// guide rate; a member follows the Active node it is a member of where the
// guide-rate lookup gives it one there; own limits by name.
BOOST_FIXTURE_TEST_CASE(switching_data_is_set_per_well, Fixture)
{
    using Sys = GroupTreeSystem<double>;
    Sys sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    sys.setTerminalPressure(10.0 * unit::barsa);
    const double m3d = unit::cubic(unit::meter) / unit::day;

    Sys::ActiveNode plat;
    plat.name = "PLAT";
    plat.mode = Opm::Well::ProducerCMode::ORAT;
    plat.target = 1000.0 * m3d;
    const int plat_idx = sys.addActiveNode(plat);

    const auto well = [&](const std::string& name, const Sys::WellKind kind) {
        Sys::Well w;
        w.name = name;
        w.node = 1;
        w.kind = kind;
        w.vfp_table = 3;
        w.ipr_b[Sys::kOil] = -500.0 * m3d / (50.0 * unit::barsa);
        w.ipr_a[Sys::kOil] = 500.0 * m3d - w.ipr_b[Sys::kOil] * (20.0 * unit::barsa);
        return w;
    };
    auto g = well("G1", Sys::WellKind::Group);
    g.active_node = plat_idx;
    g.guide_rate = 400.0 * m3d;
    const int g_idx = sys.addWell(g);
    const int t1_idx = sys.addWell(well("T1", Sys::WellKind::Thp));
    const int t2_idx = sys.addWell(well("T2", Sys::WellKind::Thp));
    sys.activeNode(plat_idx).own_wells.push_back(g_idx);
    sys.activeNode(plat_idx).member_wells.emplace_back(t1_idx, 1.0);
    sys.activeNode(plat_idx).member_wells.emplace_back(t2_idx, 1.0);

    std::unordered_map<std::string, Sys::IndividualLimits> limits;
    limits["T1"].rates.emplace_back(Opm::Well::ProducerCMode::ORAT, 500.0 * m3d);
    limits["T1"].bhp = 50.0 * unit::barsa;
    const auto guideRate = [m3d](const std::string& name, const Opm::Well::ProducerCMode mode) {
        return (name == "T1" && mode == Opm::Well::ProducerCMode::ORAT) ? std::optional<double>(300.0 * m3d)
                                                                         : std::nullopt;
    };
    sys.setSwitchingData(limits, guideRate);
    sys.finalize();

    const auto& w = sys.wells();
    BOOST_CHECK_EQUAL(w[g_idx].group_node, plat_idx);
    BOOST_CHECK_CLOSE(w[g_idx].group_guide_rate, 400.0 * m3d, 1e-12);
    BOOST_CHECK(!w[g_idx].own_limits.has_value());
    BOOST_CHECK_EQUAL(w[t1_idx].group_node, plat_idx);
    BOOST_CHECK_CLOSE(w[t1_idx].group_guide_rate, 300.0 * m3d, 1e-12);
    BOOST_REQUIRE(w[t1_idx].own_limits.has_value());
    BOOST_REQUIRE_EQUAL(w[t1_idx].own_limits->rates.size(), 1U);
    BOOST_CHECK_CLOSE(w[t1_idx].own_limits->rates[0].second, 500.0 * m3d, 1e-12);
    BOOST_CHECK_CLOSE(*w[t1_idx].own_limits->bhp, 50.0 * unit::barsa, 1e-12);
    BOOST_CHECK_EQUAL(w[t2_idx].group_node, -1);
    BOOST_CHECK(!w[t2_idx].own_limits.has_value());
}

namespace {

// One network node (table 3) to a 10 bar terminal, one ORAT-controlled Active
// node over it, and oil-only wells with an IPR q = pi * (p_shutin - bhp).
struct SwitchingCase
{
    using Sys = GroupTreeSystem<double>;
    static constexpr double m3d = 1.0 / 86400.0;

    explicit SwitchingCase(const VFPProdProperties<double>& props, const double target_m3d)
        : sys(props)
    {
        sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
        sys.setTerminalPressure(10.0 * unit::barsa);
        Sys::ActiveNode plat;
        plat.name = "PLAT";
        plat.mode = Opm::Well::ProducerCMode::ORAT;
        plat.target = target_m3d * m3d;
        node = sys.addActiveNode(plat);
    }

    Sys::Well well(const std::string& name, const Sys::WellKind kind, const double pi_m3d_per_bar,
                   const double shutin_bar) const
    {
        Sys::Well w;
        w.name = name;
        w.node = 1;
        w.kind = kind;
        w.vfp_table = 3;
        w.network_thp = true;
        w.ipr_b[Sys::kOil] = -pi_m3d_per_bar * m3d / unit::barsa;
        w.ipr_a[Sys::kOil] = pi_m3d_per_bar * m3d * shutin_bar;
        return w;
    }
    // An own ORAT limit (m3/d), and the BHP limit every producer has (1 bar).
    static Sys::IndividualLimits oratLimit(const double orat_m3d)
    {
        Sys::IndividualLimits lim;
        lim.rates.emplace_back(Opm::Well::ProducerCMode::ORAT, orat_m3d * m3d);
        lim.bhp = 1.0 * unit::barsa;
        return lim;
    }
    int groupWell(const std::string& name, const double guide_m3d, const double pi,
                  const double shutin, const std::optional<double> orat_limit_m3d = std::nullopt)
    {
        auto w = well(name, Sys::WellKind::Group, pi, shutin);
        w.active_node = node;
        w.guide_rate = guide_m3d * m3d;
        if (orat_limit_m3d.has_value()) {
            w.own_limits = oratLimit(*orat_limit_m3d);
        }
        const int idx = sys.addWell(w);
        sys.activeNode(node).own_wells.push_back(idx);
        return idx;
    }
    int thpMember(const std::string& name, const double guide_m3d, const double pi,
                  const double shutin, const std::optional<double> orat_limit_m3d = std::nullopt)
    {
        auto w = well(name, Sys::WellKind::Thp, pi, shutin);
        w.group_node = node;
        w.group_guide_rate = guide_m3d * m3d;
        if (orat_limit_m3d.has_value()) {
            w.own_limits = oratLimit(*orat_limit_m3d);
        }
        const int idx = sys.addWell(w);
        sys.activeNode(node).member_wells.emplace_back(idx, 1.0);
        return idx;
    }
    // An Individual well at its own ORAT limit (the balancer's rate), with a
    // network THP; available for group control with guide rate guide_m3d,
    // unless that is 0.
    int pinnedMember(const std::string& name, const double guide_m3d, const double pi,
                     const double shutin, const double orat_limit_m3d)
    {
        auto w = well(name, Sys::WellKind::Pinned, pi, shutin);
        w.fixed_q[Sys::kOil] = orat_limit_m3d * m3d;
        w.own_limits = oratLimit(orat_limit_m3d);
        if (guide_m3d > 0.0) {
            w.group_node = node;
            w.group_guide_rate = guide_m3d * m3d;
        }
        const int idx = sys.addWell(w);
        sys.activeNode(node).member_wells.emplace_back(idx, 1.0);
        return idx;
    }
    std::unordered_map<std::string, Sys::IndividualLimits> limits() const
    {
        std::unordered_map<std::string, Sys::IndividualLimits> out;
        for (const auto& w : sys.wells()) {
            if (w.own_limits.has_value()) {
                out.emplace(w.name, *w.own_limits);
            }
        }
        return out;
    }

    Sys sys;
    int node = -1;
};

} // namespace

// A group-controlled well whose share is more than its tubing lifts at the
// node pressure moves to its THP row; the other takes up the rest of the
// target. Without switching it stays on its share, over its capacity. (The
// target is off the table's FLO knots, so that the Jacobian check does not
// difference across one.)
BOOST_FIXTURE_TEST_CASE(group_well_over_its_thp_capacity_switches_to_its_thp_row, Fixture)
{
    for (const bool switching : {false, true}) {
        SwitchingCase c(props, 900.0);
        const int a = c.groupWell("A", 500.0, 100.0, 100.0);   // lifts thousands of m3/d
        const int b = c.groupWell("B", 500.0, 20.0, 40.0);     // lifts about 280 m3/d
        c.sys.setWellSwitching(switching);
        c.sys.finalize();
        const std::vector<double> guess{20.0 * unit::barsa};
        auto sys = c.sys;
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        BOOST_REQUIRE(result.converged);
        const double qa = result.well_phase_rates[a][SwitchingCase::Sys::kOil];
        const double qb = result.well_phase_rates[b][SwitchingCase::Sys::kOil];
        BOOST_CHECK_CLOSE(qa + qb, 900.0 * SwitchingCase::m3d, 1e-6);
        const auto cap = sys.capacityAtNodePressure(b, result.node_pressure[1]);
        BOOST_REQUIRE(cap.has_value());
        const auto issues = sys.checkCategorization(result, {}, [](const std::string&, Opm::Well::ProducerCMode) {
            return std::optional<double>{};
        });
        if (switching) {
            BOOST_CHECK_EQUAL(sys.controlLetter(b), 'T');
            BOOST_CHECK_EQUAL(sys.controlLetter(a), 'G');
            BOOST_CHECK_CLOSE(qb, cap->q[SwitchingCase::Sys::kOil], 1e-4);
            BOOST_CHECK_LT(qb, qa);
            BOOST_CHECK(issues.empty());
            checkAnalyticJacobian(sys, guess, result);
        } else {
            BOOST_CHECK_CLOSE(qa, qb, 1e-6);
            BOOST_CHECK_GT(qb, cap->q[SwitchingCase::Sys::kOil]);
            BOOST_CHECK(!issues.empty());
        }
    }
}

// A THP well available for group control that would lift more than its
// share moves onto its group share; the node gets a lambda for it, and the
// allocation hands the well its share as a group target.
BOOST_FIXTURE_TEST_CASE(thp_member_above_its_share_switches_to_its_group_share, Fixture)
{
    SwitchingCase c(props, 600.0);
    const int a = c.groupWell("A", 300.0, 100.0, 100.0);
    const int m = c.thpMember("M", 300.0, 100.0, 100.0);
    c.sys.setWellSwitching(true);
    c.sys.finalize();
    const std::vector<double> guess{20.0 * unit::barsa};
    auto sys = c.sys;
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK_EQUAL(sys.controlLetter(m), 'G');
    BOOST_CHECK_CLOSE(result.well_phase_rates[a][SwitchingCase::Sys::kOil], 300.0 * SwitchingCase::m3d, 1e-6);
    BOOST_CHECK_CLOSE(result.well_phase_rates[m][SwitchingCase::Sys::kOil], 300.0 * SwitchingCase::m3d, 1e-6);
    checkAnalyticJacobian(sys, guess, result);

    const auto allocations = sys.groupAllocations(result);
    BOOST_REQUIRE_EQUAL(allocations.size(), 1u);
    const auto& alloc = allocations.front();
    BOOST_CHECK_EQUAL(alloc.name, "PLAT");
    BOOST_REQUIRE(alloc.lambda.has_value());
    BOOST_REQUIRE_EQUAL(alloc.wells.size(), 1u);
    BOOST_CHECK_EQUAL(alloc.wells[0].first, "A");
    BOOST_REQUIRE_EQUAL(alloc.individual_wells_on_share.size(), 1u);
    BOOST_CHECK_EQUAL(alloc.individual_wells_on_share[0].first, "M");
    BOOST_CHECK_CLOSE(alloc.individual_wells_on_share[0].second,
                      300.0 * SwitchingCase::m3d * *alloc.lambda, 1e-6);
    BOOST_CHECK_CLOSE(alloc.individual_wells_on_share[0].second, 300.0 * SwitchingCase::m3d, 1e-6);

    // Without switching the THP well stays on its THP row: nothing on the share.
    SwitchingCase off(props, 600.0);
    off.groupWell("A", 300.0, 100.0, 100.0);
    off.thpMember("M", 300.0, 100.0, 100.0);
    off.sys.finalize();
    auto sys_off = off.sys;
    const auto result_off = NetworkSolve::solve(sys_off, guess, kParams, FullStep{});
    BOOST_REQUIRE(result_off.converged);
    const auto allocations_off = sys_off.groupAllocations(result_off);
    BOOST_REQUIRE_EQUAL(allocations_off.size(), 1u);
    BOOST_CHECK(allocations_off.front().individual_wells_on_share.empty());
}

namespace {

std::optional<double> noGuideRate(const std::string&, Opm::Well::ProducerCMode)
{
    return std::nullopt;
}

// The control switchedControls() gives well \p name, if it switches.
std::optional<Opm::Well::ProducerCMode> switchedControl(const GroupTreeSystem<double>& sys,
                                                        const std::string& name)
{
    for (const auto& [n, mode] : sys.switchedControls()) {
        if (n == name) {
            return mode;
        }
    }
    return std::nullopt;
}

bool hasIssueOf(const std::vector<GroupTreeSystem<double>::CategorizationIssue>& issues,
                const GroupTreeSystem<double>::CategorizationIssue::Kind kind,
                const std::string& name)
{
    return std::any_of(issues.begin(), issues.end(),
                       [&](const auto& i) { return i.kind == kind && i.name == name; });
}

} // namespace

// A THP well (not available for group control) whose THP rate is above its
// own rate limit moves onto its own limits, at the limit; the
// group-controlled well takes up the rest of the target. Without switching
// it stays on its THP row, over its limit.
BOOST_FIXTURE_TEST_CASE(thp_well_over_its_own_limit_switches_to_its_own_limits, Fixture)
{
    using Issue = GroupTreeSystem<double>::CategorizationIssue;
    for (const bool switching : {false, true}) {
        SwitchingCase c(props, 610.0);
        const int a = c.groupWell("A", 300.0, 100.0, 100.0);
        const int m = c.thpMember("M", 0.0, 20.0, 40.0, 173.0);   // lifts about 280 m3/d
        c.sys.setWellSwitching(switching);
        c.sys.finalize();
        const std::vector<double> guess{20.0 * unit::barsa};
        auto sys = c.sys;
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        BOOST_REQUIRE(result.converged);
        const double qa = result.well_phase_rates[a][SwitchingCase::Sys::kOil];
        const double qm = result.well_phase_rates[m][SwitchingCase::Sys::kOil];
        BOOST_CHECK_CLOSE(qa + qm, 610.0 * SwitchingCase::m3d, 1e-6);
        const auto issues = sys.checkCategorization(result, c.limits(), noGuideRate);
        if (switching) {
            BOOST_CHECK_EQUAL(sys.controlLetter(m), 'O');
            BOOST_CHECK(switchedControl(sys, "M") == Opm::Well::ProducerCMode::ORAT);
            BOOST_CHECK_CLOSE(qm, 173.0 * SwitchingCase::m3d, 1e-6);
            BOOST_CHECK(issues.empty());
            checkAnalyticJacobian(sys, guess, result);
        } else {
            BOOST_CHECK_EQUAL(sys.controlLetter(m), 'T');
            BOOST_CHECK_GT(qm, 173.0 * SwitchingCase::m3d);
            BOOST_CHECK(hasIssueOf(issues, Issue::Kind::OverLimit, "M"));
        }
    }
}

// A group-controlled well whose share is above its own rate limit moves
// onto its own limits; the other takes up the rest of the target.
BOOST_FIXTURE_TEST_CASE(group_well_over_its_own_limit_switches_to_its_own_limits, Fixture)
{
    using Issue = GroupTreeSystem<double>::CategorizationIssue;
    for (const bool switching : {false, true}) {
        SwitchingCase c(props, 900.0);
        const int a = c.groupWell("A", 500.0, 100.0, 100.0);
        const int b = c.groupWell("B", 500.0, 100.0, 100.0, 311.0);
        c.sys.setWellSwitching(switching);
        c.sys.finalize();
        const std::vector<double> guess{20.0 * unit::barsa};
        auto sys = c.sys;
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        BOOST_REQUIRE(result.converged);
        const double qa = result.well_phase_rates[a][SwitchingCase::Sys::kOil];
        const double qb = result.well_phase_rates[b][SwitchingCase::Sys::kOil];
        BOOST_CHECK_CLOSE(qa + qb, 900.0 * SwitchingCase::m3d, 1e-6);
        const auto issues = sys.checkCategorization(result, c.limits(), noGuideRate);
        if (switching) {
            BOOST_CHECK_EQUAL(sys.controlLetter(b), 'O');
            BOOST_CHECK_EQUAL(sys.controlLetter(a), 'G');
            BOOST_CHECK(switchedControl(sys, "B") == Opm::Well::ProducerCMode::ORAT);
            BOOST_CHECK(switchedControl(sys, "A") == Opm::Well::ProducerCMode::GRUP);
            BOOST_CHECK_CLOSE(qb, 311.0 * SwitchingCase::m3d, 1e-6);
            BOOST_CHECK(issues.empty());
            checkAnalyticJacobian(sys, guess, result);
        } else {
            BOOST_CHECK_CLOSE(qa, qb, 1e-6);
            BOOST_CHECK(hasIssueOf(issues, Issue::Kind::OverLimit, "B"));
        }
    }
}

// An Individual well at its own limit (Pinned, the balancer's rate) above
// what its tubing lifts at the node pressure moves to its THP row, at its
// THP capacity. Without switching it stays at the limit, over its capacity.
BOOST_FIXTURE_TEST_CASE(pinned_well_over_its_thp_capacity_switches_to_its_thp_row, Fixture)
{
    using Issue = GroupTreeSystem<double>::CategorizationIssue;
    for (const bool switching : {false, true}) {
        SwitchingCase c(props, 900.0);
        const int a = c.groupWell("A", 500.0, 100.0, 100.0);
        const int pw = c.pinnedMember("P", 0.0, 20.0, 40.0, 500.0);   // lifts about 280 m3/d
        c.sys.setWellSwitching(switching);
        c.sys.finalize();
        const std::vector<double> guess{20.0 * unit::barsa};
        auto sys = c.sys;
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        BOOST_REQUIRE(result.converged);
        const double qa = result.well_phase_rates[a][SwitchingCase::Sys::kOil];
        const double qp = result.well_phase_rates[pw][SwitchingCase::Sys::kOil];
        BOOST_CHECK_CLOSE(qa + qp, 900.0 * SwitchingCase::m3d, 1e-6);
        const auto issues = sys.checkCategorization(result, c.limits(), noGuideRate);
        if (switching) {
            BOOST_CHECK_EQUAL(sys.controlLetter(pw), 'T');
            BOOST_CHECK(switchedControl(sys, "P") == Opm::Well::ProducerCMode::THP);
            const auto cap = sys.capacityAtNodePressure(pw, result.node_pressure[1]);
            BOOST_REQUIRE(cap.has_value());
            BOOST_CHECK_CLOSE(qp, cap->q[SwitchingCase::Sys::kOil], 1e-4);
            BOOST_CHECK_LT(qp, 500.0 * SwitchingCase::m3d);
            BOOST_CHECK(issues.empty());
            checkAnalyticJacobian(sys, guess, result);
        } else {
            BOOST_CHECK_EQUAL(sys.controlLetter(pw), 'P');
            BOOST_CHECK(!switchedControl(sys, "P").has_value());
            BOOST_CHECK_CLOSE(qp, 500.0 * SwitchingCase::m3d, 1e-8);
            BOOST_CHECK(hasIssueOf(issues, Issue::Kind::PinnedOverCapacity, "P"));
        }
    }
}

// An Individual well at its own limit that is available for group control,
// with a share below that limit, moves onto its group share; the allocation
// lists it.
BOOST_FIXTURE_TEST_CASE(pinned_well_below_its_limit_switches_to_its_group_share, Fixture)
{
    SwitchingCase c(props, 600.0);
    const int a = c.groupWell("A", 300.0, 100.0, 100.0);
    const int pw = c.pinnedMember("P", 300.0, 100.0, 100.0, 500.0);
    c.sys.setWellSwitching(true);
    c.sys.finalize();
    const std::vector<double> guess{20.0 * unit::barsa};
    auto sys = c.sys;
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK_EQUAL(sys.controlLetter(pw), 'G');
    const double share = 300.0 * SwitchingCase::m3d;
    BOOST_CHECK_CLOSE(result.well_phase_rates[a][SwitchingCase::Sys::kOil], share, 1e-6);
    BOOST_CHECK_CLOSE(result.well_phase_rates[pw][SwitchingCase::Sys::kOil], share, 1e-6);
    checkAnalyticJacobian(sys, guess, result);
    const auto allocations = sys.groupAllocations(result);
    BOOST_REQUIRE_EQUAL(allocations.size(), 1u);
    BOOST_REQUIRE_EQUAL(allocations.front().individual_wells_on_share.size(), 1u);
    BOOST_CHECK_EQUAL(allocations.front().individual_wells_on_share[0].first, "P");
}

// A target the wells cannot meet: every one at its THP bound, lambda clamped
// at lambda_sat -- a solution, not a singular Jacobian. lambda_sat is where
// the well with the largest bound per guide rate (A) reaches it: A sits at a
// tie of its two bounds, on either branch, B on its THP row.
BOOST_FIXTURE_TEST_CASE(group_that_cannot_meet_its_target_is_clamped_at_saturation, Fixture)
{
    SwitchingCase c(props, 2000.0);
    const int a = c.groupWell("A", 500.0, 20.0, 40.0);
    const int b = c.groupWell("B", 500.0, 15.0, 38.0);
    c.sys.setWellSwitching(true);
    c.sys.finalize();
    const std::vector<double> guess{20.0 * unit::barsa};
    auto sys = c.sys;
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK(sys.groupPiece(c.node) == SwitchingCase::Sys::GroupPiece::Saturated);
    BOOST_CHECK_EQUAL(sys.controlLetter(b), 'T');
    const double total = result.well_phase_rates[a][SwitchingCase::Sys::kOil]
        + result.well_phase_rates[b][SwitchingCase::Sys::kOil];
    BOOST_CHECK_LT(total, 2000.0 * SwitchingCase::m3d);
    for (const int w : {a, b}) {
        const auto cap = sys.capacityAtNodePressure(w, result.node_pressure[1]);
        BOOST_REQUIRE(cap.has_value());
        BOOST_CHECK_CLOSE(result.well_phase_rates[w][SwitchingCase::Sys::kOil], cap->q[SwitchingCase::Sys::kOil], 1e-4);
    }
    checkAnalyticJacobian(sys, guess, result);
}

// With continuous rows a well's row is bhp - max(b_G, b_T, b_O) at the
// iterate, whatever branch updateControls() picked there; without them, the
// row of the branch it picked. B's share at the start is more than it lifts,
// so updateControls() moves it off its group share.
BOOST_FIXTURE_TEST_CASE(continuous_rows_do_not_depend_on_the_branch, Fixture)
{
    for (const bool continuous : {false, true}) {
        SwitchingCase c(props, 900.0);
        c.groupWell("A", 500.0, 100.0, 100.0);
        const int b = c.groupWell("B", 500.0, 20.0, 40.0);
        c.sys.setWellSwitching(true);
        c.sys.setContinuousRows(continuous);
        c.sys.finalize();
        BOOST_CHECK_EQUAL(c.sys.continuousResidual(), continuous);
        const auto x = c.sys.start({20.0 * unit::barsa});
        const auto before = c.sys.residual(x);
        BOOST_CHECK(c.sys.updateControls(x));
        BOOST_CHECK_NE(c.sys.controlLetter(b), 'G');
        const auto after = c.sys.residual(x);
        double change = 0.0;
        for (std::size_t i = 0; i < after.size(); ++i) {
            change = std::max(change, std::abs(after[i] - before[i]));
        }
        if (continuous) {
            BOOST_CHECK_SMALL(change, 1e-12);
        } else {
            BOOST_CHECK_GT(change, 1e-3);
        }
    }
}

// The switching cases above (THP capacity, own limit, saturation) solve to
// the same rates with continuous rows, and their analytic Jacobian (the THP
// bound's derivative in the node pressure) matches the differenced one.
BOOST_FIXTURE_TEST_CASE(continuous_rows_solve_the_switching_cases_alike, Fixture)
{
    using Sys = SwitchingCase::Sys;
    const std::vector<std::pair<double, std::function<void(SwitchingCase&)>>> cases{
        {900.0, [](SwitchingCase& c) {
             c.groupWell("A", 500.0, 100.0, 100.0);
             c.groupWell("B", 500.0, 20.0, 40.0);
         }},
        {610.0, [](SwitchingCase& c) {
             c.groupWell("A", 300.0, 100.0, 100.0);
             c.thpMember("M", 0.0, 20.0, 40.0, 173.0);
         }},
        {2000.0, [](SwitchingCase& c) {
             c.groupWell("A", 500.0, 20.0, 40.0);
             c.groupWell("B", 500.0, 15.0, 38.0);
         }},
    };
    for (const auto& [target, add_wells] : cases) {
        std::array<std::vector<std::array<double, 3>>, 2> rates;
        std::array<std::string, 2> letters;
        for (const bool continuous : {false, true}) {
            SwitchingCase c(props, target);
            add_wells(c);
            c.sys.setWellSwitching(true);
            c.sys.setContinuousRows(continuous);
            c.sys.finalize();
            const std::vector<double> guess{20.0 * unit::barsa};
            auto sys = c.sys;
            const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
            BOOST_REQUIRE(result.converged);
            rates[continuous] = result.well_phase_rates;
            for (int w = 0; w < sys.numWells(); ++w) {
                letters[continuous] += sys.controlLetter(w);
            }
            if (continuous && target < 1000.0) {
                checkAnalyticJacobian(sys, guess, result);
            } else if (continuous) {
                // At saturation A converges onto a tie of its bounds, where
                // differencing the max picks either piece: the iteration
                // counts need not agree, the Jacobian and solution do.
                auto copy = sys;
                copy.setAnalyticJacobian(true);
                checkJacobianAt(copy, copy.start(guess));
                const auto analytic = NetworkSolve::solve(copy, guess, kParams, FullStep{});
                BOOST_CHECK(analytic.converged);
                for (std::size_t i = 0; i < result.node_pressure.size(); ++i) {
                    BOOST_CHECK_CLOSE(analytic.node_pressure[i], result.node_pressure[i], 1e-6);
                }
            }
        }
        BOOST_TEST_CONTEXT("target " << target)
        {
            // At saturation A sits at a tie of its bounds, on either branch.
            if (target < 1000.0) {
                BOOST_CHECK_EQUAL(letters[0], letters[1]);
            }
            for (std::size_t w = 0; w < rates[0].size(); ++w) {
                BOOST_CHECK_CLOSE(rates[0][w][Sys::kOil], rates[1][w][Sys::kOil], 1e-4);
            }
        }
    }
}

// With continuous rows, a WVFPDP well's THP bound b_T(p) and its derivative
// in the node pressure (GroupTreeWellCurves::thpBound()) include its
// adjustment: B, over its THP capacity at its group share, sits on that bound,
// and the analytic Jacobian matches the differenced one.
BOOST_FIXTURE_TEST_CASE(continuous_rows_with_wvfpdp, SteepThpFixture)
{
    using Sys = SwitchingCase::Sys;
    SwitchingCase c(props, 900.0);
    c.groupWell("A", 500.0, 100.0, 100.0);
    auto b = c.well("B", Sys::WellKind::Group, 20.0, 40.0);
    b.vfp_table = 4;
    b.active_node = c.node;
    b.guide_rate = 500.0 * SwitchingCase::m3d;
    b.vfp_dp = 2.0 * unit::barsa;
    b.wvfpdp_dp = 3.0 * unit::barsa;
    b.wvfpdp_fp = 1.3;
    const int ib = c.sys.addWell(b);
    c.sys.activeNode(c.node).own_wells.push_back(ib);
    c.sys.setWellSwitching(true);
    c.sys.setContinuousRows(true);
    c.sys.finalize();

    const std::vector<double> guess{20.0 * unit::barsa};
    auto sys = c.sys;
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK_EQUAL(sys.controlLetter(ib), 'T');
    checkAnalyticJacobian(sys, guess, result);

    const double thp = result.node_pressure[1];
    const auto& q = result.well_phase_rates[ib];
    const double table = props.bhp(4, -q[1], -q[0], -q[2], thp, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.well_bhp[ib],
                      table + 3.0 * unit::barsa + 0.3 * (table - thp) - 2.0 * unit::barsa, 1e-6);
}

// Coverage for member_wells holding a Pinned well, not just a Thp one -- every
// other test above only ever exercised this list with WellKind::Thp. A Pinned
// well is an ordinary Individual well referenced by its parent (Part 1's
// activeChildren, for a type == Well entry with no networkThp flag): its
// contribution to the parent's sum is its fixed rate, efficiency-scaled, with
// no bhp unknown and no row of its own -- wellPhaseRatesOwn() already returns
// fixed_q directly for WellKind::Pinned, so activeNodeTotal()'s member_wells
// loop needs no kind-specific handling to get this right.
BOOST_FIXTURE_TEST_CASE(pinned_well_counts_toward_its_parents_sum_via_member_wells, Fixture)
{
    GroupTreeSystem<double> sys(props);
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    const double terminal = 10.0 * unit::barsa;
    sys.setTerminalPressure(terminal);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    const double Tp = 1000.0 * m3d;
    const double fixed_oil = 200.0 * m3d;
    const double eff_pinned = 0.75;

    GroupTreeSystem<double>::ActiveNode plat;
    plat.mode = Opm::Well::ProducerCMode::ORAT;
    plat.target = Tp;
    const int plat_idx = sys.addActiveNode(plat);

    GroupTreeSystem<double>::Well w_fixed;
    w_fixed.name = "W_FIXED";
    w_fixed.node = 1;
    w_fixed.kind = GroupTreeSystem<double>::WellKind::Pinned;
    w_fixed.fixed_q = {fixed_oil, 0.0, 0.0};
    const int w_fixed_idx = sys.addWell(w_fixed);

    GroupTreeSystem<double>::Well wp;
    wp.name = "PLAT_WELL";
    wp.node = 1;
    wp.kind = GroupTreeSystem<double>::WellKind::Group;
    wp.active_node = plat_idx;
    wp.guide_rate = 400.0 * m3d;
    const double expected_wp_oil = Tp - eff_pinned * fixed_oil;   // 1000 - 0.75*200 = 850
    wp.ipr_b[0] = -expected_wp_oil / (50.0 * unit::barsa);
    wp.ipr_a[0] = expected_wp_oil - wp.ipr_b[0] * (20.0 * unit::barsa);
    const int wp_idx = sys.addWell(wp);

    sys.activeNode(plat_idx).own_wells.push_back(wp_idx);
    sys.activeNode(plat_idx).member_wells.emplace_back(w_fixed_idx, eff_pinned);

    const std::vector<double> guess{15.0 * unit::barsa};
    sys.finalize();
    const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
    checkAnalyticJacobian(sys, guess, result);
    BOOST_REQUIRE(result.converged);

    BOOST_REQUIRE_EQUAL(result.well_rate.size(), 2U);
    const double w_fixed_oil = result.well_rate[0];
    const double wp_oil = result.well_rate[1];
    BOOST_CHECK_CLOSE(w_fixed_oil, fixed_oil, 1e-9);   // pinned: never moves
    BOOST_CHECK_CLOSE(wp_oil, expected_wp_oil, 1e-6);
    BOOST_CHECK_CLOSE(wp_oil + eff_pinned * w_fixed_oil, Tp, 1e-6);

    BOOST_REQUIRE_EQUAL(result.well_phase_rates.size(), 2U);
    std::array<double, 3> q_node{};
    for (int p = 0; p < 3; ++p) {
        q_node[p] = result.well_phase_rates[0][p] + result.well_phase_rates[1][p];
    }
    const double expected_node_pressure = props.bhp(3, -q_node[1], -q_node[0], -q_node[2],
                                                    terminal, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], expected_node_pressure, 1e-6);
}

namespace {

// A single-thp-row table with a hand-designed low-flow "liquid loading" hump
// (the same one test_flattenedtubingcurve.cpp derives its own expectations
// against): bhp drops from 30 to 20 to 15 bar as flo rises 10->20->30 m3/d,
// then climbs normally to 25 and 40 bar at 40/50 m3/d.
const std::string kHumpedVfpProd = R"(
VFPPROD
     7     250.00      OIL        WCT         GOR         THP        GRAT      METRIC   BHP      /
       10.0  20.0  30.0  40.0  50.0 /
      20.00 /
      0.000 /
       100.0 /
        0.0 /
  1  1  1  1    30.0   20.0   15.0   25.0   40.0 /
)";

} // namespace

// Proof that Well::ipr_slope_limit actually changes what Newton converges to,
// not just that it compiles: the node has no table of its own and the
// terminal pressure sits exactly at the humped table's one thp row (20 bar),
// so the well's own bhp equation is solved against, respectively, the raw
// table and its slope-limited form, with nothing else in the system to blur
// the comparison.
//
// The table's one thp row, in bar against flo in m3/d, is
//   (10,30) (20,20) (30,15) (40,25) (50,40)
// so its segment slopes are -1, -0.5, +1, +1.5 bar/(m3/d): a liquid-loading
// branch falling steeply out of flo=10, a minimum near flo=30, then the
// friction-dominated rise.
//
// PI = 0.96 (m3/d)/bar puts the IPR's own slope at -1/0.96 = -1.0417
// bar/(m3/d), so the slope limit is 0.95 * that = -0.9896: the [10,20]
// segment (-1) is steeper than that and gets flattened, [20,30] (-0.5) and
// everything above it does not. A query on [10,20] therefore extrapolates
// [20,30] backwards, which is the line bhp = 30 - 0.5*flo -- and that line
// *continues* [20,30] itself, so the slope-limited curve is one straight
// segment over the whole of [10,30].
//
// bhp_shutin = 40.6 bar is then picked so that each curve has exactly *one*
// crossing with IPR(flo) = 40.6 - flo/0.96, which keeps the comparison from
// depending on which root Newton happens to fall into:
//   - against the raw table, only the falling [10,20] branch is crossed, at
//     (flo=14.4, bhp=25.6) -- an unstable operating point, the very thing the
//     slope limit exists to keep a solve away from;
//   - against the slope-limited curve, only bhp = 30 - 0.5*flo is crossed, at
//     flo = 254.4/13, bhp = 262.8/13.
// Both roots sit inside [10,20], i.e. inside the flattened stretch, so the
// limit is genuinely in play at the solution and not merely on the way there.
BOOST_AUTO_TEST_CASE(slope_limit_moves_the_thp_wells_converged_point_off_the_cliff)
{
    const auto deck = Opm::Parser{}.parseString(kHumpedVfpProd);
    const VFPProdTable table(deck["VFPPROD"].front(), /*gaslift_opt_active=*/false, UnitSystem{});
    VFPProdProperties<double> humped_props;
    humped_props.addTable(table);

    const double m3d = unit::cubic(unit::meter) / unit::day;
    const double PI = 0.96 * m3d / unit::barsa;
    const double bhp_shutin = 40.6 * unit::barsa;

    GroupTreeSystem<double>::Well w;
    w.name = "W1";
    w.node = 1;
    w.kind = GroupTreeSystem<double>::WellKind::Thp;
    w.vfp_table = table.getTableNum();
    w.ipr_b[GroupTreeSystem<double>::kOil] = -PI;
    w.ipr_a[GroupTreeSystem<double>::kOil] = PI * bhp_shutin;

    auto buildAndSolve = [&](const bool use_slope_limit) {
        GroupTreeSystem<double> sys(humped_props);
        sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/NoTable, /*efficiency=*/1.0});
        sys.setTerminalPressure(20.0 * unit::barsa);   // exactly the table's one thp row

        auto well = w;
        if (use_slope_limit) {
            // The same limit populateFromFlatNetwork() would have given it.
            well.ipr_slope_limit = sys.iprSlopeLimit(well);
            BOOST_REQUIRE(well.ipr_slope_limit.has_value());
            BOOST_CHECK_CLOSE(*well.ipr_slope_limit, (-0.95 / 0.96) * unit::barsa / m3d, 1e-8);
        }
        sys.addWell(well);

        const std::vector<double> guess{20.0 * unit::barsa};
        sys.finalize();
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        checkAnalyticJacobian(sys, guess, result);
        if (use_slope_limit) {
        }
        return result;
    };

    const auto real = buildAndSolve(false);
    const auto flat = buildAndSolve(true);
    BOOST_REQUIRE(real.converged);
    BOOST_REQUIRE(flat.converged);

    BOOST_REQUIRE_EQUAL(real.well_bhp.size(), 1U);
    BOOST_REQUIRE_EQUAL(flat.well_bhp.size(), 1U);
    BOOST_TEST_MESSAGE(fmt::format("real: bhp={:.4f} bar oil={:.4f} m3/d   limited: bhp={:.4f} bar oil={:.4f} m3/d",
                                    real.well_bhp[0] / unit::barsa, real.well_rate[0] / m3d,
                                    flat.well_bhp[0] / unit::barsa, flat.well_rate[0] / m3d));

    // Against the raw table: the unstable crossing on the falling branch.
    BOOST_CHECK_CLOSE(real.well_bhp[0], 25.6 * unit::barsa, 1e-4);
    BOOST_CHECK_CLOSE(real.well_rate[0], 14.4 * m3d, 1e-4);

    // Against the slope-limited curve: a genuinely different point, off that
    // branch -- proof the limit is what actually got solved against, not the
    // raw table silently reused.
    BOOST_CHECK_CLOSE(flat.well_bhp[0], (262.8 / 13.0) * unit::barsa, 1e-4);
    BOOST_CHECK_CLOSE(flat.well_rate[0], (254.4 / 13.0) * m3d, 1e-4);
}

namespace {

using Issue = GroupTreeSystem<double>::CategorizationIssue;

constexpr double kM3d = unit::cubic(unit::meter) / unit::day;

bool hasIssue(const std::vector<Issue>& issues, const Issue::Kind kind, const std::string& name)
{
    return std::any_of(issues.begin(), issues.end(),
                       [&](const Issue& i) { return i.kind == kind && i.name == name; });
}

// An oil-only well with a linear IPR: q = pi * (shutin - bhp).
GroupTreeSystem<double>::Well oilWell(const std::string& name,
                                      const GroupTreeSystem<double>::WellKind kind,
                                      const double pi_m3d_per_bar,
                                      const double shutin_bar)
{
    GroupTreeSystem<double>::Well w;
    w.name = name;
    w.node = 1;
    w.kind = kind;
    w.vfp_table = 3;
    w.ipr_b[0] = -pi_m3d_per_bar * kM3d / unit::barsa;
    w.ipr_a[0] = pi_m3d_per_bar * kM3d / unit::barsa * shutin_bar * unit::barsa;
    return w;
}

// One node (table 3, terminal 10 bar) and one Active ORAT node "A" with a
// group-controlled well G1 and a THP well T1, solved.
struct GroupAndThp
{
    GroupTreeSystem<double> sys;
    Result<double> result;
};

GroupAndThp solveGroupAndThp(const VFPProdProperties<double>& props,
                             const double target_m3d,
                             const double g_pi,
                             const double g_shutin,
                             const std::optional<double> pinned_m3d = std::nullopt)
{
    GroupAndThp out{GroupTreeSystem<double>(props), {}};
    auto& sys = out.sys;
    sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
    sys.setTerminalPressure(10.0 * unit::barsa);

    GroupTreeSystem<double>::ActiveNode a;
    a.name = "A";
    a.mode = Opm::Well::ProducerCMode::ORAT;
    a.target = target_m3d * kM3d;
    const int active_idx = sys.addActiveNode(a);

    auto g = oilWell("G1", GroupTreeSystem<double>::WellKind::Group, g_pi, g_shutin);
    g.active_node = active_idx;
    g.guide_rate = 300.0;
    const int g_idx = sys.addWell(g);
    // T1: 300 m3/d at 18 bar, 6 m3/d/bar.
    const int t_idx = sys.addWell(oilWell("T1", GroupTreeSystem<double>::WellKind::Thp, 6.0, 68.0));
    sys.activeNode(active_idx).own_wells.push_back(g_idx);
    sys.activeNode(active_idx).member_wells.emplace_back(t_idx, 1.0);
    if (pinned_m3d.has_value()) {
        // Outside the Active node: only the node's flow sees it.
        auto p = oilWell("P1", GroupTreeSystem<double>::WellKind::Pinned, 10.0, 30.0);
        p.fixed_q = {*pinned_m3d * kM3d, 0.0, 0.0};
        sys.addWell(p);
    }
    sys.finalize();
    out.result = NetworkSolve::solve(sys, std::vector<double>{15.0 * unit::barsa}, kParams, FullStep{});
    return out;
}

const auto kNoGuideRate = [](const std::string&, Opm::Well::ProducerCMode) -> std::optional<double> {
    return std::nullopt;
};

} // namespace

// A well's capacity at its node pressure: for a THP well its own solution;
// for a group-controlled well the crossing of its IPR with its tubing curve
// at that pressure.
BOOST_FIXTURE_TEST_CASE(capacity_at_node_pressure, Fixture)
{
    const auto solved = solveGroupAndThp(props, 800.0, 40.0, 70.0);
    BOOST_REQUIRE(solved.result.converged);
    const auto& sys = solved.sys;
    const double p = solved.result.node_pressure[1];

    const auto t = sys.capacityAtNodePressure(1, p);
    BOOST_REQUIRE(t.has_value());
    BOOST_CHECK(t->on_real_curve);
    BOOST_CHECK_CLOSE(t->bhp, solved.result.well_bhp[1], 1e-4);
    BOOST_CHECK_CLOSE(t->q[0], solved.result.well_phase_rates[1][0], 1e-4);

    const auto g = sys.capacityAtNodePressure(0, p);
    BOOST_REQUIRE(g.has_value());
    BOOST_CHECK(g->on_real_curve);
    const auto& w = sys.wells()[0];
    BOOST_CHECK_CLOSE(g->q[0], w.ipr_a[0] + w.ipr_b[0] * g->bhp, 1e-9);
    BOOST_CHECK_CLOSE(g->bhp, props.bhp(3, 0.0, -g->q[0], 0.0, p, 0.0, 0.0, 0.0, false), 1e-6);
    // It can lift more than it is allocated here.
    BOOST_CHECK_GT(g->q[0], solved.result.well_phase_rates[0][0]);
}

// A strong group-controlled well, no limits: nothing to flag.
BOOST_FIXTURE_TEST_CASE(categorization_check_consistent_solution, Fixture)
{
    const auto solved = solveGroupAndThp(props, 800.0, 40.0, 70.0);
    BOOST_REQUIRE(solved.result.converged);
    const auto issues = solved.sys.checkCategorization(solved.result, {}, kNoGuideRate);
    BOOST_CHECK(issues.empty());
}

// A target below what the THP well alone produces: the group-controlled well
// is made to inject (lambda < 0), and the THP well is above its share.
BOOST_FIXTURE_TEST_CASE(categorization_check_negative_lambda, Fixture)
{
    const auto solved = solveGroupAndThp(props, 100.0, 40.0, 70.0);
    BOOST_REQUIRE(solved.result.converged);
    BOOST_REQUIRE_LT(solved.result.well_phase_rates[0][0], 0.0);

    const auto issues = solved.sys.checkCategorization(solved.result, {}, kNoGuideRate);
    BOOST_CHECK(hasIssue(issues, Issue::Kind::NegativeLambda, "A"));
    BOOST_CHECK(!hasIssue(issues, Issue::Kind::ThpOverShare, "T1"));

    const auto guide = [](const std::string& name, Opm::Well::ProducerCMode) -> std::optional<double> {
        return name == "T1" ? std::optional<double>(200.0) : std::nullopt;
    };
    const auto with_share = solved.sys.checkCategorization(solved.result, {}, guide);
    BOOST_CHECK(hasIssue(with_share, Issue::Kind::ThpOverShare, "T1"));
}

// A weak group-controlled well allocated more than its tubing lifts, a target
// its members cannot reach, a THP well above its own rate limit, and a
// fixed-rate well above what its tubing lifts.
BOOST_FIXTURE_TEST_CASE(categorization_check_capacity_and_limits, Fixture)
{
    const auto solved = solveGroupAndThp(props, 800.0, 30.0, 30.0, /*pinned_m3d=*/600.0);
    BOOST_REQUIRE(solved.result.converged);

    std::unordered_map<std::string, GroupTreeSystem<double>::IndividualLimits> limits;
    limits["T1"].rates.emplace_back(Opm::Well::ProducerCMode::ORAT, 100.0 * kM3d);
    limits["G1"].bhp = 1.0 * unit::barsa;
    const auto issues = solved.sys.checkCategorization(solved.result, limits, kNoGuideRate);
    for (const auto& i : issues) {
        BOOST_TEST_MESSAGE(fmt::format("issue {} {}: {:.4g} vs {:.4g}", static_cast<int>(i.kind), i.name,
                                        i.value, i.bound));
    }
    BOOST_CHECK(hasIssue(issues, Issue::Kind::GroupOverCapacity, "G1"));
    BOOST_CHECK(hasIssue(issues, Issue::Kind::ActiveCannotMeet, "A"));
    BOOST_CHECK(hasIssue(issues, Issue::Kind::OverLimit, "T1"));
    BOOST_CHECK(!hasIssue(issues, Issue::Kind::OverLimit, "G1"));
    BOOST_CHECK(hasIssue(issues, Issue::Kind::PinnedOverCapacity, "P1"));
    BOOST_CHECK(!hasIssue(issues, Issue::Kind::NegativeLambda, "A"));
}

// The network's allocation to the group-controlled wells: guide rate x lambda
// in the Active node's mode, what the THP well leaves of the target; with a
// target below the THP well's rate, a negative lambda.
BOOST_FIXTURE_TEST_CASE(group_allocations, Fixture)
{
    const auto solved = solveGroupAndThp(props, 800.0, 40.0, 70.0);
    BOOST_REQUIRE(solved.result.converged);
    const auto allocations = solved.sys.groupAllocations(solved.result);
    BOOST_REQUIRE_EQUAL(allocations.size(), 1u);
    const auto& a = allocations.front();
    BOOST_CHECK_EQUAL(a.name, "A");
    BOOST_CHECK(a.mode == Opm::Well::ProducerCMode::ORAT);
    BOOST_REQUIRE(a.lambda.has_value());
    BOOST_CHECK_GT(*a.lambda, 0.0);
    BOOST_REQUIRE_EQUAL(a.wells.size(), 1u);
    BOOST_CHECK_EQUAL(a.wells[0].first, "G1");
    BOOST_CHECK_CLOSE(a.wells[0].second, 300.0 * *a.lambda, 1e-8);
    BOOST_CHECK_CLOSE(a.wells[0].second, solved.result.well_phase_rates[0][0], 1e-8);
    BOOST_CHECK_CLOSE(a.wells[0].second + solved.result.well_phase_rates[1][0], 800.0 * kM3d, 1e-6);

    const auto negative = solveGroupAndThp(props, 100.0, 40.0, 70.0);
    BOOST_REQUIRE(negative.result.converged);
    const auto negative_allocations = negative.sys.groupAllocations(negative.result);
    BOOST_REQUIRE_EQUAL(negative_allocations.size(), 1u);
    BOOST_REQUIRE(negative_allocations.front().lambda.has_value());
    BOOST_CHECK_LT(*negative_allocations.front().lambda, 0.0);
}

namespace {

// A subsea manifold (GroupTreeSystem::Manifold) at node B1, its branch to
// the terminal (10 bar) on table 3 or none (9999), with oil-only Thp wells
// on table 3 at it. A FLD manifold shares the ORAT target of an Active node
// PLAT, with or without a group-controlled well A at a node N1 of its own.
struct ManifoldCase
{
    using Sys = GroupTreeSystem<double>;
    static constexpr double m3d = 1.0 / 86400.0;

    ManifoldCase(const VFPProdProperties<double>& props, const int branch_table)
        : sys(props)
    {
        node = sys.addNode(Node{"B1", /*parent=*/0, branch_table, /*efficiency=*/1.0});
        sys.setTerminalPressure(10.0 * unit::barsa);
    }
    Sys::Well well(const std::string& name, const int at, const Sys::WellKind kind,
                   const double pi_m3d_per_bar, const double shutin_bar) const
    {
        Sys::Well w;
        w.name = name;
        w.node = at;
        w.kind = kind;
        w.vfp_table = 3;
        w.network_thp = true;
        w.ipr_b[Sys::kOil] = -pi_m3d_per_bar * m3d / unit::barsa;
        w.ipr_a[Sys::kOil] = pi_m3d_per_bar * m3d * shutin_bar;
        return w;
    }
    int thpWell(const std::string& name, const double pi, const double shutin,
                const std::optional<double> orat_limit_m3d = std::nullopt)
    {
        auto w = well(name, node, Sys::WellKind::Thp, pi, shutin);
        if (orat_limit_m3d.has_value()) {
            w.own_limits = SwitchingCase::oratLimit(*orat_limit_m3d);
        }
        return sys.addWell(w);
    }
    int ownTarget(const double orat_m3d)
    {
        Sys::Manifold m;
        m.name = "B1";
        m.node = node;
        m.mode = Opm::Well::ProducerCMode::ORAT;
        m.target = orat_m3d * m3d;
        return sys.addManifold(m);
    }
    void fldUnder(const double target_m3d, const double guide_m3d,
                  const std::optional<double> group_well_guide_m3d)
    {
        Sys::ActiveNode plat;
        plat.name = "PLAT";
        plat.mode = Opm::Well::ProducerCMode::ORAT;
        plat.target = target_m3d * m3d;
        active = sys.addActiveNode(plat);
        if (group_well_guide_m3d.has_value()) {
            const int n1
                = sys.addNode(Node{"N1", /*parent=*/0, /*vfp_table=*/3, /*efficiency=*/1.0});
            auto a = well("A", n1, Sys::WellKind::Group, 20.0, 120.0);
            a.active_node = active;
            a.guide_rate = *group_well_guide_m3d * m3d;
            group_well = sys.addWell(a);
            sys.activeNode(active).own_wells.push_back(group_well);
        }
        Sys::Manifold m;
        m.name = "B1";
        m.node = node;
        m.active_node = active;
        m.guide_rate = guide_m3d * m3d;
        const int idx = sys.addManifold(m);
        sys.activeNode(active).manifolds.emplace_back(idx, 1.0);
    }
    std::unordered_map<std::string, Sys::IndividualLimits> limits() const
    {
        std::unordered_map<std::string, Sys::IndividualLimits> out;
        for (const auto& w : sys.wells()) {
            if (w.own_limits.has_value()) {
                out.emplace(w.name, *w.own_limits);
            }
        }
        return out;
    }

    Sys sys;
    int node = -1;
    int active = -1;
    int group_well = -1;
};

double oilRate(const Result<double>& result, const int w)
{
    return result.well_phase_rates[w][GroupTreeSystem<double>::kOil];
}

// Each well at the manifold on its THP row (\p on_thp) on its tubing curve
// at the manifold's THP, and the node on its branch at the total of all of
// them (\p wells).
void checkManifoldCurves(const VFPProdProperties<double>& props, const Result<double>& result,
                         const int branch_table, const std::vector<int>& wells,
                         const std::vector<int>& on_thp)
{
    const double theta = result.wellhead_pressure[1];
    double total = 0.0;
    for (const int w : wells) {
        total += result.well_phase_rates[w][0];
    }
    for (const int w : on_thp) {
        const auto& q = result.well_phase_rates[w];
        BOOST_CHECK_CLOSE(result.well_bhp[w],
                          props.bhp(3, -q[1], -q[0], -q[2], theta, 0.0, 0.0, 0.0, false), 1e-6);
    }
    const double p = branch_table == NoTable
        ? 10.0 * unit::barsa
        : props.bhp(3, 0.0, -total, 0.0, 10.0 * unit::barsa, 0.0, 0.0, 0.0, false);
    BOOST_CHECK_CLOSE(result.node_pressure[1], p, 1e-6);
}

} // namespace

// A subsea manifold with its own target: met with the choke active (its THP
// above its node's pressure); a target above what its wells produce with the
// choke open leaves it open (its THP at its node's pressure), the same as
// without the manifold. Its branch with a table and without (9999).
BOOST_FIXTURE_TEST_CASE(manifold_with_own_target, Fixture)
{
    for (const int branch : {3, NoTable}) {
        for (const double target : {900.0, 2000.0}) {
            BOOST_TEST_INFO("branch " << branch << ", target " << target);
            ManifoldCase c(props, branch);
            const int w1 = c.thpWell("W1", 10.0, 100.0);
            const int w2 = c.thpWell("W2", 5.0, 80.0);
            auto open = c.sys;   // no manifold
            c.ownTarget(target);
            c.sys.finalize();
            const std::vector<double> guess{20.0 * unit::barsa};
            auto sys = c.sys;
            const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
            BOOST_REQUIRE(result.converged);
            checkManifoldCurves(props, result, branch, {w1, w2}, {w1, w2});
            const double p = result.node_pressure[1];
            const double theta = result.wellhead_pressure[1];
            const double total = oilRate(result, w1) + oilRate(result, w2);
            if (target < 1000.0) {
                BOOST_CHECK_GT(theta, p + 1.0 * unit::barsa);
                BOOST_CHECK_CLOSE(total, target * ManifoldCase::m3d, 1e-6);
            } else {
                BOOST_CHECK_CLOSE(theta, p, 1e-6);
                BOOST_CHECK_LT(total, target * ManifoldCase::m3d);
                open.finalize();
                const auto plain = NetworkSolve::solve(open, guess, kParams, FullStep{});
                BOOST_REQUIRE(plain.converged);
                BOOST_CHECK_CLOSE(p, plain.node_pressure[1], 1e-6);
                BOOST_CHECK_CLOSE(oilRate(result, w1), oilRate(plain, w1), 1e-6);
                BOOST_CHECK_CLOSE(oilRate(result, w2), oilRate(plain, w2), 1e-6);
            }
            BOOST_CHECK(sys.checkCategorization(result, {}, noGuideRate).empty());
            checkAnalyticJacobian(c.sys, guess, result);
        }
    }
}

// A well at the manifold that would produce above its own limit at the
// manifold's THP is held at the limit (branch O); the others meet the rest
// of the target on their THP rows, the choke active.
BOOST_FIXTURE_TEST_CASE(manifold_well_on_own_limit, Fixture)
{
    for (const int branch : {3, NoTable}) {
        BOOST_TEST_INFO("branch " << branch);
        ManifoldCase c(props, branch);
        const int w1 = c.thpWell("W1", 10.0, 100.0, 500.0);
        const int w2 = c.thpWell("W2", 5.0, 80.0);
        c.ownTarget(750.0);
        c.sys.setWellSwitching(true);
        c.sys.setContinuousRows(true);
        c.sys.finalize();
        const std::vector<double> guess{20.0 * unit::barsa};
        auto sys = c.sys;
        const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
        BOOST_REQUIRE(result.converged);
        BOOST_CHECK_EQUAL(sys.controlLetter(w1), 'O');
        BOOST_CHECK_EQUAL(sys.controlLetter(w2), 'T');
        BOOST_CHECK_CLOSE(oilRate(result, w1), 500.0 * ManifoldCase::m3d, 1e-6);
        BOOST_CHECK_CLOSE(oilRate(result, w2), 250.0 * ManifoldCase::m3d, 1e-6);
        BOOST_CHECK_GT(result.wellhead_pressure[1], result.node_pressure[1] + 1.0 * unit::barsa);
        checkManifoldCurves(props, result, branch, {w1, w2}, {w2});
        BOOST_CHECK(sys.checkCategorization(result, c.limits(), noGuideRate).empty());
        checkAnalyticJacobian(c.sys, guess, result);
    }
}

// A FLD manifold shares its Active node's target with a group-controlled
// well: at its share guide rate * lambda with its choke active; with a
// share above what it produces with the choke open, the choke open and the
// group well taking up the rest. With and without switching.
BOOST_FIXTURE_TEST_CASE(fld_manifold_with_group_well, Fixture)
{
    struct Case { double target, guide_m, guide_a; bool active; };
    for (const int branch : {3, NoTable}) {
        for (const auto& k :
             {Case{1450.0, 900.0, 600.0, true}, Case{1900.0, 1400.0, 500.0, false}}) {
            for (const bool switching : {false, true}) {
                BOOST_TEST_INFO("branch " << branch << ", target " << k.target
                                          << ", switching " << switching);
                ManifoldCase c(props, branch);
                const int w1 = c.thpWell("W1", 10.0, 100.0);
                const int w2 = c.thpWell("W2", 5.0, 80.0);
                c.fldUnder(k.target, k.guide_m, k.guide_a);
                c.sys.setWellSwitching(switching);
                c.sys.setContinuousRows(switching);
                c.sys.finalize();
                const std::vector<double> guess{20.0 * unit::barsa, 20.0 * unit::barsa};
                auto sys = c.sys;
                const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
                BOOST_REQUIRE(result.converged);
                checkManifoldCurves(props, result, branch, {w1, w2}, {w1, w2});
                const double qa = oilRate(result, c.group_well);
                const double qm = oilRate(result, w1) + oilRate(result, w2);
                const double lambda = qa / (k.guide_a * ManifoldCase::m3d);
                BOOST_CHECK_CLOSE(qa + qm, k.target * ManifoldCase::m3d, 1e-6);
                const double p = result.node_pressure[1];
                const double theta = result.wellhead_pressure[1];
                if (k.active) {
                    BOOST_CHECK_GT(theta, p + 1.0 * unit::barsa);
                    BOOST_CHECK_CLOSE(qm, k.guide_m * ManifoldCase::m3d * lambda, 1e-6);
                } else {
                    BOOST_CHECK_CLOSE(theta, p, 1e-6);
                    BOOST_CHECK_LT(qm, k.guide_m * ManifoldCase::m3d * lambda);
                }
                BOOST_CHECK(sys.checkCategorization(result, {}, noGuideRate).empty());
                checkAnalyticJacobian(c.sys, guess, result);
            }
        }
    }
}

// A FLD manifold alone on its Active node's share: the choke active below
// what it produces open; above it, the choke open and lambda clamped at
// saturation, the node unable to meet its target -- which the check says.
BOOST_FIXTURE_TEST_CASE(fld_manifold_alone, Fixture)
{
    for (const int branch : {3, NoTable}) {
        for (const double target : {870.0, 2000.0}) {
            for (const bool switching : {false, true}) {
                BOOST_TEST_INFO("branch " << branch << ", target " << target
                                          << ", switching " << switching);
                ManifoldCase c(props, branch);
                const int w1 = c.thpWell("W1", 10.0, 100.0);
                const int w2 = c.thpWell("W2", 5.0, 80.0);
                c.fldUnder(target, 1000.0, std::nullopt);
                c.sys.setWellSwitching(switching);
                c.sys.setContinuousRows(switching);
                c.sys.finalize();
                const std::vector<double> guess{20.0 * unit::barsa};
                auto sys = c.sys;
                const auto result = NetworkSolve::solve(sys, guess, kParams, FullStep{});
                BOOST_REQUIRE(result.converged);
                checkManifoldCurves(props, result, branch, {w1, w2}, {w1, w2});
                const double qm = oilRate(result, w1) + oilRate(result, w2);
                const double p = result.node_pressure[1];
                const double theta = result.wellhead_pressure[1];
                const auto issues = sys.checkCategorization(result, {}, noGuideRate);
                if (target < 1000.0) {
                    BOOST_CHECK_GT(theta, p + 1.0 * unit::barsa);
                    BOOST_CHECK_CLOSE(qm, target * ManifoldCase::m3d, 1e-6);
                    BOOST_CHECK(issues.empty());
                } else {
                    BOOST_CHECK_CLOSE(theta, p, 1e-6);
                    BOOST_CHECK_LT(qm, target * ManifoldCase::m3d);
                    BOOST_REQUIRE_EQUAL(issues.size(), 1U);
                    using Kind = GroupTreeSystem<double>::CategorizationIssue::Kind;
                BOOST_CHECK(issues.front().kind == Kind::ActiveCannotMeet);
                }
                checkAnalyticJacobian(c.sys, guess, result);
            }
        }
    }
}

// The check finds a manifold's THP below its node's pressure, and its
// production off its target.
BOOST_FIXTURE_TEST_CASE(categorization_check_manifold, Fixture)
{
    using Kind = GroupTreeSystem<double>::CategorizationIssue::Kind;
    ManifoldCase c(props, 3);
    const int w1 = c.thpWell("W1", 10.0, 100.0);
    const int w2 = c.thpWell("W2", 5.0, 80.0);
    c.ownTarget(900.0);
    c.sys.finalize();
    const std::vector<double> guess{20.0 * unit::barsa};
    const auto result = NetworkSolve::solve(c.sys, guess, kParams, FullStep{});
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK(c.sys.checkCategorization(result, {}, noGuideRate).empty());

    auto below = result;
    below.wellhead_pressure[1] = below.node_pressure[1] - 1.0 * unit::barsa;
    const auto issues_below = c.sys.checkCategorization(below, {}, noGuideRate);
    BOOST_REQUIRE_EQUAL(issues_below.size(), 1U);
    BOOST_CHECK(issues_below.front().kind == Kind::ManifoldThpBelowNode);

    for (const double factor : {0.9, 1.1}) {
        auto off = result;
        for (const int w : {w1, w2}) {
            off.well_phase_rates[w][0] *= factor;
        }
        const auto issues = c.sys.checkCategorization(off, {}, noGuideRate);
        BOOST_REQUIRE_EQUAL(issues.size(), 1U);
        BOOST_CHECK(issues.front().kind == Kind::ManifoldOffTarget);
        BOOST_CHECK_CLOSE(issues.front().bound, 900.0 * ManifoldCase::m3d, 1e-9);
    }
}

// What finalize() requires of a manifold: a node of its own, a FLD
// manifold counted by its Active node, no group-controlled well at it, and
// its wells counted through it rather than as members.
BOOST_FIXTURE_TEST_CASE(manifold_input_checks, Fixture)
{
    {
        ManifoldCase c(props, 3);
        c.ownTarget(900.0);
        c.ownTarget(900.0);
        BOOST_CHECK_THROW(c.sys.finalize(), std::invalid_argument);
    }
    {
        ManifoldCase c(props, 3);
        c.fldUnder(900.0, 1000.0, std::nullopt);
        c.sys.activeNode(c.active).manifolds.clear();
        BOOST_CHECK_THROW(c.sys.finalize(), std::invalid_argument);
    }
    {
        ManifoldCase c(props, 3);
        c.fldUnder(900.0, 1000.0, std::nullopt);
        auto g = c.well("G", c.node, GroupTreeSystem<double>::WellKind::Group, 10.0, 100.0);
        g.active_node = c.active;
        g.guide_rate = 100.0 * ManifoldCase::m3d;
        c.sys.activeNode(c.active).own_wells.push_back(c.sys.addWell(g));
        BOOST_CHECK_THROW(c.sys.finalize(), std::invalid_argument);
    }
    {
        ManifoldCase c(props, 3);
        c.fldUnder(900.0, 1000.0, std::nullopt);
        const int w = c.thpWell("W1", 10.0, 100.0);
        c.sys.activeNode(c.active).member_wells.emplace_back(w, 1.0);
        BOOST_CHECK_THROW(c.sys.finalize(), std::invalid_argument);
    }
}
