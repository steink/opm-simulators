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

// Group-tree network solves that failed in simulations, rebuilt from dumps of
// the systems (grouptree_*_systems.txt) and of the parts of the tubing and
// branch tables they use (grouptree_*_tables.txt). Independent of the path a
// simulation takes, so they show whether the solver itself gets better.

#include <config.h>

#define BOOST_TEST_MODULE NetworkGroupTreeFailures

#include <opm/simulators/wells/NetworkGroupTreeSystem.hpp>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <fmt/format.h>

#include <array>
#include <cmath>
#include <deque>
#include <fstream>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Opm;
using namespace Opm::NetworkSolve;

namespace {

using Sys = GroupTreeSystem<double>;

// The production solve's settings (kGroupTreeSolveParams): full Newton steps,
// a line search from iteration 20 on.
const NetworkSolve::Parameters<double> kParams{1e-2, 50, 20};

// How the branch tables' fallback fractions (below their first FLO value) are
// found and applied, and how curves are flattened: GroupTreeSystem's own
// defaults (the stored fallback, switched to at the first FLO value; interval
// flattening), or, with all three, what the simulator does by default
// (--group-tree-node-fallback-from-wells, --group-tree-node-fraction-blend,
// --group-tree-flattening=envelope). The simulator switches wells by default
// too (--group-tree-well-switching), which only the dumps that carry the
// switching data (norne_switching) can do.
struct Options
{
    bool fallback_from_wells = false;
    bool fraction_blend = false;
    bool envelope = false;
    bool switching = false;   // --group-tree-well-switching
    bool continuous = false;   // --group-tree-continuous-rows
};

// Not solved by the present solver. Take a system out when it converges.
const std::set<std::string> kUnsolved{
    // No solution: their only sign change is a jump, of a flattened tubing curve
    // in its THP and of the branch's fallback fractions at its first FLO value.
    "msw_may20_flat_candidate", "msw_may20_flat",
    // Solved from random starts: a candidate stays without flow, or some
    // branches do (norne).
    "msw_apr20_candidate", "msw_jun20_two_candidates", "norne_jan16", "norne_jan17_candidate",
    // A flowing state within the solver's tolerance of a solution only.
    "msw_feb20_candidate",
    // Random starts only find solutions without flow in the unflattened branch.
    "msw_feb20", "msw_may20", "msw_may20_candidate",
    "stdw_jun20_two_candidates", "stdw_jun20_three_candidates",
    "stdw_jun20_c1h_candidate", "stdw_jun20_flowing_candidates",
    "novrep_jul07_candidate", "novrep_jul07", "novrep_jan07_e2h", "novrep_jan07_e1h_e2h",
    "novrep_jul07_two_candidates",
};

// Not solved with the fallback from the wells, blended: as kUnsolved, except
// msw_may20_flat_candidate, whose branch's jump at its first FLO value is gone.
const std::set<std::string> kUnsolvedFallbackBlend = [] {
    auto out = kUnsolved;
    out.erase("msw_may20_flat_candidate");
    return out;
}();

// The norne_switching systems: group-controlled wells under RES1 whose solves
// cycled between their group share and their THP row (or cap) with
// switching, the full steps jumping over the narrow window near a well's
// lift cliff; all are solved without switching.
const std::set<std::string> kNone{};

// Not solved with switching: RES1 near saturation, its wells cycling between
// group share, THP row and cap (a known issue, per_well_switching.md). Since
// an Individual well at its own limit (D-2H) can switch onto the group share
// too, it counts in RES1's clamp, which moves this system onto that cycle.
const std::set<std::string> kUnsolvedSwitching{"jul15"};

// Not solved with these and the envelope as well, whose flattened curves are
// continuous in THP.
const std::set<std::string> kUnsolvedFallbackBlendEnvelope{
    // A flowing state within the solver's tolerance of a solution only.
    "msw_feb20_candidate",
    // Many solutions, D-TPL without flow in all of them; random starts find some.
    "norne_jan16",
};

struct Record
{
    std::string name;
    std::string pass;          // flat or real (tables of the branches)
    int iterations = 0;        // of the recorded, failed solve
    double residual = 0;       // where it stopped
    double best = 0;           // of its best iterate
    std::vector<std::vector<std::string>> lines;
};

struct Family
{
    explicit Family(const std::string& name)
    {
        readTables("grouptree_" + name + "_tables.txt");
        readSystems("grouptree_" + name + "_systems.txt");
    }

    std::deque<VFPProdTable> tables;   // addresses kept by props
    VFPProdProperties<double> props;
    std::vector<Record> records;

private:
    static std::vector<std::string> split(const std::string& line)
    {
        std::istringstream is(line);
        std::vector<std::string> out;
        for (std::string t; is >> t;) { out.push_back(t); }
        return out;
    }

    void readTables(const std::string& file)
    {
        std::ifstream is(file);
        if (!is) { throw std::runtime_error("cannot open " + file); }
        std::vector<std::string> head;
        std::array<std::vector<double>, 5> axes;
        std::vector<double> data;
        for (std::string line; std::getline(is, line);) {
            const auto t = split(line);
            if (t.empty()) { continue; }
            const std::vector<std::string> names{"flo", "thp", "wfr", "gfr", "alq"};
            if (t[0] == "table") {
                head = t;
                data.clear();
            } else if (t[0] == "row") {
                for (std::size_t i = 1; i < t.size(); ++i) { data.push_back(std::stod(t[i]) * unit::barsa); }
            } else if (t[0] == "endtable") {
                tables.emplace_back(std::stoi(head[1]), std::stod(head[2]),
                                    static_cast<VFPProdTable::FLO_TYPE>(std::stoi(head[3])),
                                    static_cast<VFPProdTable::WFR_TYPE>(std::stoi(head[4])),
                                    static_cast<VFPProdTable::GFR_TYPE>(std::stoi(head[5])),
                                    static_cast<VFPProdTable::ALQ_TYPE>(std::stoi(head[6])),
                                    axes[0], axes[1], axes[2], axes[3], axes[4], data);
                props.addTable(tables.back());
            } else {
                for (std::size_t a = 0; a < names.size(); ++a) {
                    if (t[0] == names[a]) {
                        axes[a].clear();
                        for (std::size_t i = 2; i < t.size(); ++i) { axes[a].push_back(std::stod(t[i])); }
                    }
                }
            }
        }
    }

    void readSystems(const std::string& file)
    {
        std::ifstream is(file);
        if (!is) { throw std::runtime_error("cannot open " + file); }
        for (std::string line; std::getline(is, line);) {
            const auto t = split(line);
            if (t.empty() || t[0] == "#" || t[0] == "endsystem") { continue; }
            if (t[0] == "system") {
                Record r;
                r.name = t[1];
                r.pass = t[3];
                r.iterations = std::stoi(t[5]);
                r.residual = std::stod(t[7]);
                r.best = std::stod(t[9]);
                records.push_back(r);
            } else {
                records.back().lines.push_back(t);
            }
        }
    }
};

struct Built
{
    Sys system;
    std::vector<double> start;
};

Built build(const Family& family, const Record& record, const Options& options)
{
    Built b{Sys{family.props}, {}};
    std::vector<bool> flattened{false};
    bool analytic = false;
    for (const auto& t : record.lines) {
        const auto num = [&t](const int i) { return std::stod(t[i]); };
        const auto three = [&num](const int i) { return std::array<double, 3>{num(i), num(i + 1), num(i + 2)}; };
        const auto opt = [&t](const int i) {
            return t[i] == "-" ? std::optional<double>{} : std::optional<double>{std::stod(t[i])};
        };
        if (t[0] == "terminal") {
            b.system.setTerminalPressure(num(1));
            analytic = t[3] == "1";
        } else if (t[0] == "node") {
            const int n = b.system.addNode(Node{t[1], std::stoi(t[2]), std::stoi(t[3]), num(4)}, num(5));
            flattened.push_back(t[6] == "1");
            if (const auto p = opt(7)) { b.system.setFixedPressure(n, *p); }
            if (t[8] != "-") { b.system.setNodeExplicitFractions(n, num(8), num(9)); }
        } else if (t[0] == "well") {
            Sys::Well w;
            w.name = t[1];
            w.node = std::stoi(t[2]);
            w.kind = t[3] == "P" ? Sys::WellKind::Pinned : (t[3] == "G" ? Sys::WellKind::Group : Sys::WellKind::Thp);
            w.efficiency = num(4);
            w.target_efficiency = opt(5);
            w.fixed_q = three(6);
            w.active_node = std::stoi(t[9]);
            w.guide_rate = num(10);
            w.vfp_table = std::stoi(t[11]);
            w.alq = num(12);
            w.vfp_dp = num(13);
            w.ipr_a = three(14);
            w.ipr_b = three(17);
            w.ipr_slope_limit = opt(20);
            w.reopen_candidate = t[21] == "1";
            w.start_bhp = num(22);
            if (t[23] != "-") { w.fractions = std::array<double, 2>{num(23), num(24)}; }
            w.explicit_fractions = {num(25), num(26)};
            w.reference_q = three(27);
            // The switching data, in dumps that have it (Well::group_node,
            // group_guide_rate, own_limits).
            // A well's THP is its node's pressure where the dump does not say
            // (Well::network_thp): every producer in a network has it.
            w.network_thp = w.node > 0 && w.vfp_table != NoTable;
            if (t.size() > 32) {
                w.group_node = std::stoi(t[30]);
                w.group_guide_rate = num(31);
                std::size_t i = 33;
                if (const int n = std::stoi(t[32]); n >= 0) {
                    Sys::IndividualLimits lim;
                    for (int k = 0; k < n; ++k, i += 2) {
                        lim.rates.emplace_back(static_cast<::Opm::Well::ProducerCMode>(std::stoi(t[i])),
                                               num(static_cast<int>(i) + 1));
                    }
                    lim.bhp = opt(static_cast<int>(i));
                    lim.resv_coeff = three(static_cast<int>(i) + 1);
                    w.own_limits = lim;
                    i += 4;
                }
                if (i < t.size()) {
                    w.network_thp = t[i] == "1";
                }
            }
            b.system.addWell(w);
        } else if (t[0] == "active") {
            Sys::ActiveNode a;
            a.name = t[1];
            a.mode = static_cast<::Opm::Well::ProducerCMode>(std::stoi(t[2]));
            a.target = num(3);
            a.resv_coeff = three(4);
            std::size_t i = 7;
            for (int n = std::stoi(t[i++]); n > 0; --n) { a.own_wells.push_back(std::stoi(t[i++])); }
            for (int n = std::stoi(t[i++]); n > 0; --n, i += 2) { a.member_wells.emplace_back(std::stoi(t[i]), num(i + 1)); }
            for (int n = std::stoi(t[i++]); n > 0; --n, i += 2) { a.active_children.emplace_back(std::stoi(t[i]), num(i + 1)); }
            b.system.addActiveNode(a);
        } else if (t[0] == "start") {
            for (std::size_t i = 1; i < t.size(); ++i) { b.start.push_back(num(i)); }
        }
    }
    b.system.setNodeFallbackFromWells(options.fallback_from_wells);
    b.system.setNodeFractionBlend(options.fraction_blend);
    b.system.setFlattening(options.envelope ? detail::Flattening::Envelope : detail::Flattening::Interval);
    b.system.setWellSwitching(options.switching);
    b.system.setContinuousRows(options.continuous);
    b.system.finalize();
    for (std::size_t n = 1; n < flattened.size(); ++n) {
        b.system.setNodeFlattening(static_cast<int>(n), flattened[n]);
    }
    b.system.setAnalyticJacobian(analytic);
    return b;
}

void check(const std::string& name, const Options& options, const std::set<std::string>& unsolved)
{
    const Family family(name);
    BOOST_REQUIRE(!family.records.empty());
    for (const auto& record : family.records) {
        auto b = build(family, record, options);
        const auto result = NetworkSolve::solve(b.system, b.start, kParams, FullStep{});
        BOOST_TEST_MESSAGE(fmt::format("{:32s} {:4s}: {} in {:2d} iterations, residual {:.10g} (recorded {:.10g}), "
                                       "best {:.4g} (recorded {:.4g})", record.name, record.pass,
                                       result.converged ? "converged" : "failed   ", result.iterations,
                                       result.residual, record.residual, result.best_residual, record.best));
        BOOST_CHECK_MESSAGE(result.converged || unsolved.count(record.name) > 0, record.name << " no longer converges");
        BOOST_WARN_MESSAGE(!result.converged || unsolved.count(record.name) == 0,
                           record.name << " now converges: take it out of the unsolved list");
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(model5) { check("model5", Options{}, kUnsolved); }
BOOST_AUTO_TEST_CASE(norne) { check("norne", Options{}, kUnsolved); }
BOOST_AUTO_TEST_CASE(model5_fallback_blend) { check("model5", Options{true, true}, kUnsolvedFallbackBlend); }
BOOST_AUTO_TEST_CASE(norne_fallback_blend) { check("norne", Options{true, true}, kUnsolvedFallbackBlend); }
BOOST_AUTO_TEST_CASE(model5_fallback_blend_envelope)
{
    check("model5", Options{true, true, true}, kUnsolvedFallbackBlendEnvelope);
}
BOOST_AUTO_TEST_CASE(norne_fallback_blend_envelope)
{
    check("norne", Options{true, true, true}, kUnsolvedFallbackBlendEnvelope);
}
BOOST_AUTO_TEST_CASE(norne_switching) { check("norne_switching", Options{true, true, true, false}, kNone); }
BOOST_AUTO_TEST_CASE(norne_switching_on)
{
    check("norne_switching", Options{true, true, true, true}, kUnsolvedSwitching);
}
// With continuous rows jul15 is solved too.
BOOST_AUTO_TEST_CASE(norne_switching_continuous)
{
    check("norne_switching", Options{true, true, true, true, true}, kNone);
}
