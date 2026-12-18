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

#define BOOST_TEST_MODULE GroupTreeNetworkTests

#include <opm/simulators/wells/ProdGroupTreeBalancer.hpp>
#include <opm/simulators/wells/ProdGroupTreeNode.hpp>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellEnums.hpp>
#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>

#include <fmt/format.h>

#include <array>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

using namespace Opm;

namespace {

// A deck with nothing in it, just enough for GuideRate's constructor. Deck,
// EclipseState and Schedule all need to stay alive together in the caller's
// own scope -- Schedule holds references into the other two, so returning
// one of these by value from a helper leaves it holding dangling references
// the moment the helper returns.
// Same minimal-grid skeleton as tests/test_wellprodindexcalculator.cpp's
// createWell(), which is known to build a Deck/EclipseState/Schedule without
// tripping EclipseState's region-statistics setup -- a hand-rolled DX/DY/DZ
// grid with no PROPS/REGIONS section left EclipseState's destructor
// segfaulting on a half-initialized std::optional<FIPRegionStatistics>.
constexpr const char* kEmptyDeck = R"(RUNSPEC
DIMENS
  10 10 3 /
START
 8 OCT 2020 /
GRID
DXV
  10*100.0 /
DYV
  10*100.0 /
DZV
  3*10.0 /
DEPTHZ
  121*2000.0 /
PERMX
  300*100.0 /
PERMY
  300*100.0 /
PERMZ
  300*10.0 /
PORO
  300*0.3 /
SCHEDULE
TSTEP
  10
/
END
)";

// The same three-level tree used to validate the balancer against the
// equations elsewhere: FIELD -> PLAT -> {GP1 -> {W1, W2}, GP2 -> {W3}}.
// Spike for Part 1 of groups_and_network_clean.md: what does
// categorizeBalancedNode() actually leave on each node once the balancer
// has converged, so the flat-extraction pass can be written against real
// behaviour instead of a guess from reading the source.
ProdGroupTreeBalancer::Tree<double>
buildTree(double target, const std::array<double, 3>& cap, const std::array<double, 3>& guide)
{
    const std::map<std::string, std::string> parent{
        {"PLAT", "FIELD"}, {"GP1", "PLAT"}, {"GP2", "PLAT"},
        {"W1", "GP1"}, {"W2", "GP1"}, {"W3", "GP2"}};
    const std::vector<std::string> wnames{"W1", "W2", "W3"};

    ProdGroupTreeBalancer::Tree<double> tree;
    auto addGroup = [&](const std::string& name, const std::vector<std::string>& kids, const bool has_target) {
        ProdGroupTreeNode<double> n;
        n.name = name;
        n.type = ProdNodeType::Group;
        n.parent = parent.count(name) ? parent.at(name) : std::string{};
        n.children = kids;
        n.availableForGroupControl = true;
        // Left false, matching the balancer-vs-equations test this tree is
        // copied from: setting it true makes propagateGuideRatesAndMode() look
        // the group up in `guideRate` too, which then needs guide_rate.compute()
        // called for every group name as well as every well -- worth remembering
        // for Part 4's real integration, not needed for this spike's purpose.
        n.modeCategory = has_target ? ProdNodeModeCategory::Individual : ProdNodeModeCategory::Group;
        if (has_target) {
            n.mode = Well::ProducerCMode::ORAT;
            n.preferredMode = Group::ProductionCMode::ORAT;
            n.Limits[Well::ProducerCMode::ORAT] = target / 86400.0;
        }
        tree.emplace(name, std::move(n));
    };
    addGroup("FIELD", {"PLAT"}, false);
    addGroup("PLAT", {"GP1", "GP2"}, true);
    addGroup("GP1", {"W1", "W2"}, false);
    addGroup("GP2", {"W3"}, false);
    for (std::size_t i = 0; i < wnames.size(); ++i) {
        ProdGroupTreeNode<double> n;
        n.name = wnames[i];
        n.type = ProdNodeType::Well;
        n.parent = parent.at(wnames[i]);
        n.availableForGroupControl = true;
        n.mode = Well::ProducerCMode::GRUP;
        n.hasGuideRate = true;
        n.Limits[Well::ProducerCMode::ORAT] = cap[i] / 86400.0;
        n.rates = {-cap[i] / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(wnames[i], std::move(n));
    }
    (void)guide;   // guide rates are supplied to the GuideRate object, not the tree
    return tree;
}

void logNode(const ProdGroupTreeBalancer::Tree<double>& tree, const std::string& name)
{
    const auto& n = tree.at(name);
    const char* cat = [&] {
        switch (n.modeCategory) {
        case ProdNodeModeCategory::Group: return "Group";
        case ProdNodeModeCategory::Individual: return "Individual";
        case ProdNodeModeCategory::None: return "None";
        case ProdNodeModeCategory::Transparent: return "Transparent";
        }
        return "?";
    }();
    const double oil = -n.rates[0] * 86400.0;
    BOOST_TEST_MESSAGE(fmt::format("  {:6s} category={:11s} mode={:3d} oil={:.1f}",
                                    name, cat, static_cast<int>(n.mode), oil));
}

void logFlat(const ProdGroupTreeBalancer::FlatNetworkInput<double>& flat)
{
    for (const auto& n : flat) {
        std::string wells;
        for (const auto& w : n.ownWells) {
            wells += fmt::format(" {}(g={:.6g},eff={:.3f})", w.name, w.guideRate, w.efficiency);
        }
        std::string children;
        for (const auto& c : n.activeChildren) {
            children += fmt::format(" {}(eff={:.3f})", c.name, c.efficiency);
        }
        BOOST_TEST_MESSAGE(fmt::format("  {:6s} target={:.1f} networkThp={}  ownWells:{}  activeChildren:{}",
                                        n.name, n.target * 86400.0, n.networkThp,
                                        wells.empty() ? " (none)" : wells,
                                        children.empty() ? " (none)" : children));
    }
}

// A tree in the *converged* state extractFlatNetworkInput() should see once
// two limits bind at different levels: PLAT's own ORAT target (3000) and,
// nested inside it, GP1's own tighter ORAT limit (1800) -- W1/W2 split that
// 900/900, GP2/W3 (pass-through) absorbs PLAT's remaining budget (1200).
// This is the case the plan's first cut at Part 1 got wrong: PLAT's own sum
// must still see GP1's (and so W1/W2's) production even though W1/W2 answer
// to GP1's lambda, not PLAT's -- hence activeChildren rather than a
// further-flattened well list.
//
// Built directly in this final state rather than by running the balancer:
// extractFlatNetworkInput() is a pure function of whatever categorization
// and rates the tree holds, and coercing the real (sorted, guide-rate-ratio
// driven) distribution algorithm into landing on one specific hand-picked
// split is its own exercise, independent of what this is testing -- see the
// modecategory_semantics/flat_extraction_on_a_pass_through_tree tests above
// for that (they run the real balancer and check its output directly).
ProdGroupTreeBalancer::Tree<double> buildNestedActiveTree()
{
    const std::map<std::string, std::string> parent{
        {"PLAT", "FIELD"}, {"GP1", "PLAT"}, {"GP2", "PLAT"},
        {"W1", "GP1"}, {"W2", "GP1"}, {"W3", "GP2"}};

    ProdGroupTreeBalancer::Tree<double> tree;
    auto addGroup = [&](const std::string& name, const std::vector<std::string>& kids,
                        ProdNodeModeCategory category, double oil,
                        const std::optional<double>& target) {
        ProdGroupTreeNode<double> n;
        n.name = name;
        n.type = ProdNodeType::Group;
        n.parent = parent.count(name) ? parent.at(name) : std::string{};
        n.children = kids;
        n.availableForGroupControl = true;
        n.modeCategory = category;
        n.rates = {-oil / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        if (target) {
            n.mode = Well::ProducerCMode::ORAT;
            n.preferredMode = Group::ProductionCMode::ORAT;
            n.Limits[Well::ProducerCMode::ORAT] = *target / 86400.0;
        }
        tree.emplace(name, std::move(n));
    };
    addGroup("FIELD", {"PLAT"}, ProdNodeModeCategory::None, 3000.0, std::nullopt);
    addGroup("PLAT", {"GP1", "GP2"}, ProdNodeModeCategory::Individual, 3000.0, 3000.0);
    addGroup("GP1", {"W1", "W2"}, ProdNodeModeCategory::Individual, 1800.0, 1800.0);
    addGroup("GP2", {"W3"}, ProdNodeModeCategory::Transparent, 1200.0, std::nullopt);

    auto addWell = [&](const std::string& name, double oil, double guide) {
        ProdGroupTreeNode<double> n;
        n.name = name;
        n.type = ProdNodeType::Well;
        n.parent = parent.at(name);
        n.availableForGroupControl = true;
        n.mode = Well::ProducerCMode::GRUP;
        n.modeCategory = ProdNodeModeCategory::Group;
        n.hasGuideRate = true;
        n.rates = {-oil / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        n.groupTarget.guideRate = guide / 86400.0;   // unused by extraction; belt and suspenders
        tree.emplace(name, std::move(n));
    };
    addWell("W1", 900.0, 1.0);
    addWell("W2", 900.0, 1.0);
    addWell("W3", 1200.0, 1.0);
    return tree;
}

} // namespace

BOOST_AUTO_TEST_CASE(modecategory_semantics_on_a_three_level_tree)
{
    // "target binds, one well capped": PLAT's own ORAT target (3000) is what
    // actually binds; W3 is capped below its share (400 < 1000), so GP1
    // (W1+W2) carries the remaining 2600, split evenly (1300/1300).
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    DeferredLogger logger;
    const std::vector<std::string> wnames{"W1", "W2", "W3"};
    const std::array<double, 3> guide{1.0, 1.0, 1.0};
    for (std::size_t i = 0; i < wnames.size(); ++i) {
        guide_rate.compute(wnames[i], /*report_step=*/0, /*sim_time=*/0.0, guide[i] / 86400.0, 0.0, 0.0);
    }

    auto tree = buildTree(/*target=*/3000.0, /*cap=*/{2000.0, 2000.0, 400.0}, guide);
    const bool ok = ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger);
    BOOST_REQUIRE(ok);

    BOOST_TEST_MESSAGE("Tree after balancing (target 3000, caps 2000/2000/400):");
    for (const auto& name : {std::string("FIELD"), std::string("PLAT"), std::string("GP1"),
                             std::string("GP2"), std::string("W1"), std::string("W2"), std::string("W3")}) {
        logNode(tree, name);
    }

    // What Part 1 of groups_and_network_clean.md needs to know: PLAT's own
    // limit is what's actually binding, so PLAT must be the node the flat
    // extraction treats as "Active" (its own target T, a new lambda).
    BOOST_CHECK(tree.at("PLAT").modeCategory == ProdNodeModeCategory::Individual);
    BOOST_CHECK_CLOSE(-tree.at("PLAT").rates[0] * 86400.0, 3000.0, 1e-6);

    // W3 is capped by its own limit -- pinned, excluded from any group sum.
    BOOST_CHECK(tree.at("W3").modeCategory == ProdNodeModeCategory::Individual);
    BOOST_CHECK_CLOSE(-tree.at("W3").rates[0] * 86400.0, 400.0, 1e-6);

    // W1, W2 are fully under PLAT's (flattened, through GP1) control.
    BOOST_CHECK(tree.at("W1").modeCategory == ProdNodeModeCategory::Group);
    BOOST_CHECK(tree.at("W2").modeCategory == ProdNodeModeCategory::Group);
    BOOST_CHECK_CLOSE(-tree.at("W1").rates[0] * 86400.0, 1300.0, 1e-6);
    BOOST_CHECK_CLOSE(-tree.at("W2").rates[0] * 86400.0, 1300.0, 1e-6);
}

// Part 1 proper: the same tree flattened. PLAT is the top-level Active node
// (GP1/GP2 are pure pass-through); it owns W1 and W2 directly, and references
// W3 -- individually limited, its own separate entry -- as an active child,
// since W3's production still counts toward PLAT's own 3000 target even
// though W3's own row is what actually determines its rate.
BOOST_AUTO_TEST_CASE(flat_extraction_on_a_pass_through_tree)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    DeferredLogger logger;
    const std::vector<std::string> wnames{"W1", "W2", "W3"};
    const std::array<double, 3> guide{3.0, 2.0, 1.0};   // unequal, so a mismatched weight would show up
    for (std::size_t i = 0; i < wnames.size(); ++i) {
        guide_rate.compute(wnames[i], 0, 0.0, guide[i] / 86400.0, 0.0, 0.0);
    }

    auto tree = buildTree(/*target=*/3000.0, /*cap=*/{2000.0, 2000.0, 400.0}, guide);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));

    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);
    BOOST_TEST_MESSAGE("Flattened (pass-through) tree:");
    logFlat(flat);

    // Exactly two Active nodes: PLAT (a top-level root) and W3 (referenced
    // from PLAT's activeChildren, not itself a root). FIELD/GP1/GP2 never
    // appear at all.
    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    const auto& plat = (flat[0].name == "PLAT") ? flat[0] : flat[1];
    const auto& w3 = (flat[0].name == "W3") ? flat[0] : flat[1];

    BOOST_CHECK_EQUAL(plat.name, "PLAT");
    BOOST_CHECK(plat.type == ProdNodeType::Group);
    BOOST_CHECK_CLOSE(plat.target * 86400.0, 3000.0, 1e-6);
    BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 2U);
    // Both W1 and W2 sit directly under GP1, one flattened hop from PLAT, so
    // efficiency is 1 throughout and guideRate is exactly their own guide rate.
    for (const auto& w : plat.ownWells) {
        const double expected_guide = (w.name == "W1") ? guide[0] : (w.name == "W2") ? guide[1] : -1.0;
        BOOST_CHECK(expected_guide > 0.0);
        BOOST_CHECK_CLOSE(w.guideRate, expected_guide / 86400.0, 1e-6);
        BOOST_CHECK_CLOSE(w.efficiency, 1.0, 1e-6);
    }
    BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
    BOOST_CHECK_EQUAL(plat.activeChildren.front().name, "W3");
    BOOST_CHECK_CLOSE(plat.activeChildren.front().efficiency, 1.0, 1e-6);

    BOOST_CHECK_EQUAL(w3.name, "W3");
    BOOST_CHECK(w3.type == ProdNodeType::Well);
    BOOST_CHECK_CLOSE(w3.target * 86400.0, 400.0, 1e-6);
    BOOST_CHECK(w3.ownWells.empty());
    BOOST_CHECK(w3.activeChildren.empty());
}

// Flattening from below the controlling group -- a network root (here GP1)
// under the Active PLAT: W1 and W2 are group-controlled from PLAT, outside
// the flattened tree, but they still flow into it, so each enters pinned at
// the rate the balancer gave it (a target on its largest phase) instead of
// being dropped.
BOOST_AUTO_TEST_CASE(flat_extraction_below_the_controlling_group_pins_its_wells)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    DeferredLogger logger;
    const std::vector<std::string> wnames{"W1", "W2", "W3"};
    const std::array<double, 3> guide{3.0, 2.0, 1.0};
    for (std::size_t i = 0; i < wnames.size(); ++i) {
        guide_rate.compute(wnames[i], 0, 0.0, guide[i] / 86400.0, 0.0, 0.0);
    }

    auto tree = buildTree(/*target=*/3000.0, /*cap=*/{2000.0, 2000.0, 400.0}, guide);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    BOOST_REQUIRE(tree.at("W1").modeCategory == ProdNodeModeCategory::Group);
    BOOST_REQUIRE(tree.at("W2").modeCategory == ProdNodeModeCategory::Group);

    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("GP1"), guide_rate);
    logFlat(flat);
    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    for (const auto& e : flat) {
        BOOST_CHECK(e.type == ProdNodeType::Well);
        BOOST_CHECK(e.mode == Well::ProducerCMode::ORAT);
        BOOST_CHECK(e.ownWells.empty());
        BOOST_CHECK(e.activeChildren.empty());
        BOOST_CHECK_CLOSE(e.target, -tree.at(e.name).rates[0], 1e-9);
        BOOST_CHECK(e.target > 0.0);
    }
    BOOST_CHECK(flat[0].name != flat[1].name);
}

// Restricting the flattened tree to one network's wells. A network covering
// all of PLAT's wells keeps PLAT's equations as they are; one covering only
// GP1 (W1, W2) cannot meet PLAT's target on its own -- W3 is outside -- so W1
// and W2 are pinned at their balanced rates and W3 is dropped.
BOOST_AUTO_TEST_CASE(flat_input_restricted_to_one_networks_wells)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    DeferredLogger logger;
    const std::vector<std::string> wnames{"W1", "W2", "W3"};
    const std::array<double, 3> guide{3.0, 2.0, 1.0};
    for (std::size_t i = 0; i < wnames.size(); ++i) {
        guide_rate.compute(wnames[i], 0, 0.0, guide[i] / 86400.0, 0.0, 0.0);
    }
    auto tree = buildTree(/*target=*/3000.0, /*cap=*/{2000.0, 2000.0, 400.0}, guide);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);

    // All wells inside: unchanged.
    const auto all = ProdGroupTreeBalancer::restrictFlatNetworkInput(flat, tree, {"W1", "W2", "W3"});
    BOOST_REQUIRE_EQUAL(all.size(), flat.size());
    bool has_plat = false;
    for (const auto& e : all) {
        if (e.name == "PLAT") {
            has_plat = true;
            BOOST_CHECK_EQUAL(e.ownWells.size(), 2U);
            BOOST_CHECK_EQUAL(e.activeChildren.size(), 1U);
        }
    }
    BOOST_CHECK(has_plat);

    // Only GP1's wells inside: PLAT's target cannot be met here.
    const auto part = ProdGroupTreeBalancer::restrictFlatNetworkInput(flat, tree, {"W1", "W2"});
    logFlat(part);
    BOOST_REQUIRE_EQUAL(part.size(), 2U);
    for (const auto& e : part) {
        BOOST_CHECK(e.name == "W1" || e.name == "W2");
        BOOST_CHECK(e.type == ProdNodeType::Well);
        BOOST_CHECK(e.mode == Well::ProducerCMode::ORAT);
        BOOST_CHECK_CLOSE(e.target, -tree.at(e.name).rates[0], 1e-9);
    }

    // Only W3 inside: it is on its own limit, kept as it is.
    const auto w3 = ProdGroupTreeBalancer::restrictFlatNetworkInput(flat, tree, {"W3"});
    BOOST_REQUIRE_EQUAL(w3.size(), 1U);
    BOOST_CHECK_EQUAL(w3.front().name, "W3");
    BOOST_CHECK_CLOSE(w3.front().target * 86400.0, 400.0, 1e-6);
}

// The case Part 1's first draft got wrong: GP1 has its own tighter limit, so
// it is Individual too, nested inside PLAT's. PLAT's own sum must still
// account for GP1's production even though W1/W2 now answer to GP1's lambda,
// not PLAT's -- so PLAT should list GP1 as an active child, NOT list W1/W2 in
// its own wells, and GP1 should appear as its own separate entry owning them.
BOOST_AUTO_TEST_CASE(flat_extraction_with_a_nested_active_group)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    for (const auto& name : {std::string("W1"), std::string("W2"), std::string("W3")}) {
        guide_rate.compute(name, 0, 0.0, 1.0 / 86400.0, 0.0, 0.0);
    }

    auto tree = buildNestedActiveTree();
    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);
    BOOST_TEST_MESSAGE("Flattened (nested-active) tree:");
    logFlat(flat);

    // Two Active nodes: PLAT and GP1 (W3 is Group-category, tied to PLAT
    // through the pass-through GP2, same as W1/W2 were in the first case).
    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    const auto& plat = (flat[0].name == "PLAT") ? flat[0] : flat[1];
    const auto& gp1 = (flat[0].name == "GP1") ? flat[0] : flat[1];
    BOOST_CHECK_EQUAL(plat.name, "PLAT");
    BOOST_CHECK_EQUAL(gp1.name, "GP1");

    // PLAT: GP1 is an active child, not folded into ownWells; W3 (through
    // GP2) is PLAT's only direct well.
    BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
    BOOST_CHECK_EQUAL(plat.activeChildren.front().name, "GP1");
    BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 1U);
    BOOST_CHECK_EQUAL(plat.ownWells.front().name, "W3");

    // GP1: owns W1 and W2 directly, no active children of its own.
    BOOST_CHECK(gp1.activeChildren.empty());
    BOOST_REQUIRE_EQUAL(gp1.ownWells.size(), 2U);
    for (const auto& w : gp1.ownWells) {
        BOOST_CHECK(w.name == "W1" || w.name == "W2");
    }
    BOOST_CHECK_CLOSE(gp1.target * 86400.0, 1800.0, 1e-6);
}

// A hand-built tree (bypassing the balancer, same pattern as
// buildNestedActiveTree): PLAT (Individual, ORAT target) owns W1 (Group,
// guide-tied) directly and references W2 -- Individual, mode == THP -- as an
// active child, since W2's production still counts toward PLAT's own target
// even though W2's own row determines its rate. GRUP and THP are mutually
// exclusive on a well's control mode, so a THP well can only ever be reached
// through activeChildren, never ownWells -- see ProdGroupTreeBalancer.hpp's
// FlatActiveNode doc comment.
ProdGroupTreeBalancer::Tree<double> buildTreeWithThpWell()
{
    const std::map<std::string, std::string> parent{{"PLAT", "FIELD"}, {"W1", "PLAT"}, {"W2", "PLAT"}};

    ProdGroupTreeBalancer::Tree<double> tree;
    {
        ProdGroupTreeNode<double> n;
        n.name = "FIELD";
        n.type = ProdNodeType::Group;
        n.children = {"PLAT"};
        n.availableForGroupControl = true;
        n.modeCategory = ProdNodeModeCategory::None;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "PLAT";
        n.type = ProdNodeType::Group;
        n.parent = "FIELD";
        n.children = {"W1", "W2"};
        n.availableForGroupControl = true;
        n.modeCategory = ProdNodeModeCategory::Individual;
        n.mode = Well::ProducerCMode::ORAT;
        n.preferredMode = Group::ProductionCMode::ORAT;
        n.Limits[Well::ProducerCMode::ORAT] = 3000.0 / 86400.0;
        n.rates = {-3000.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "W1";
        n.type = ProdNodeType::Well;
        n.parent = "PLAT";
        n.availableForGroupControl = true;
        n.mode = Well::ProducerCMode::GRUP;
        n.modeCategory = ProdNodeModeCategory::Group;
        n.hasGuideRate = true;
        n.rates = {-2000.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "W2";
        n.type = ProdNodeType::Well;
        n.parent = "PLAT";
        n.availableForGroupControl = true;
        n.mode = Well::ProducerCMode::THP;
        n.modeCategory = ProdNodeModeCategory::Individual;
        n.Limits[Well::ProducerCMode::THP] = 200.0;   // bar, a placeholder magnitude
        n.rates = {-1000.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }
    return tree;
}

// mode == THP alone does not say whether the limit is deck- or network-
// sourced -- extractFlatNetworkInput() needs the caller's networkThpWells set
// to tell the two apart (see the doc comment on that parameter).
BOOST_AUTO_TEST_CASE(deck_thp_well_is_pinned_at_its_limit)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    guide_rate.compute("W1", 0, 0.0, 1.0 / 86400.0, 0.0, 0.0);

    auto tree = buildTreeWithThpWell();
    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);
    BOOST_TEST_MESSAGE("Flattened (W2 on deck THP):");
    logFlat(flat);

    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    const auto& plat = (flat[0].name == "PLAT") ? flat[0] : flat[1];
    const auto& w2 = (flat[0].name == "W2") ? flat[0] : flat[1];

    BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 1U);
    BOOST_CHECK_EQUAL(plat.ownWells.front().name, "W1");
    BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
    BOOST_CHECK_EQUAL(plat.activeChildren.front().name, "W2");

    BOOST_CHECK_EQUAL(w2.name, "W2");
    BOOST_CHECK(w2.type == ProdNodeType::Well);
    BOOST_CHECK(w2.mode == Well::ProducerCMode::THP);
    BOOST_CHECK(!w2.networkThp);
    BOOST_CHECK_CLOSE(w2.target, 200.0, 1e-6);
}

BOOST_AUTO_TEST_CASE(network_thp_well_is_flagged_instead_of_pinned)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    guide_rate.compute("W1", 0, 0.0, 1.0 / 86400.0, 0.0, 0.0);

    auto tree = buildTreeWithThpWell();
    const std::unordered_set<std::string> networkThp{"W2"};
    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"),
                                                                      guide_rate, networkThp);
    BOOST_TEST_MESSAGE("Flattened (W2 on network THP):");
    logFlat(flat);

    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    const auto& w2 = (flat[0].name == "W2") ? flat[0] : flat[1];
    BOOST_CHECK_EQUAL(w2.name, "W2");
    BOOST_CHECK(w2.networkThp);
}

// A GSATPROD satellite group: no wells, no network node, just a fixed rate
// standing in for wells never modelled. Hand-built directly with isSatellite
// set and all three phases nonzero (not just oil), since a satellite's whole
// point is to contribute all three regardless of whichever mode its
// referencing ancestor happens to be on -- see FlatActiveNode's own doc
// comment on why this can't be a single mode-projected scalar like an
// ordinary pinned well's target.
BOOST_AUTO_TEST_CASE(satellite_group_contributes_a_fixed_three_phase_rate)
{
    const std::map<std::string, std::string> parent{{"PLAT", "FIELD"}, {"W1", "PLAT"}, {"SAT", "PLAT"}};

    ProdGroupTreeBalancer::Tree<double> tree;
    {
        ProdGroupTreeNode<double> n;
        n.name = "FIELD";
        n.type = ProdNodeType::Group;
        n.children = {"PLAT"};
        n.availableForGroupControl = true;
        n.modeCategory = ProdNodeModeCategory::None;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "PLAT";
        n.type = ProdNodeType::Group;
        n.parent = "FIELD";
        n.children = {"W1", "SAT"};
        n.availableForGroupControl = true;
        n.modeCategory = ProdNodeModeCategory::Individual;
        n.mode = Well::ProducerCMode::ORAT;
        n.preferredMode = Group::ProductionCMode::ORAT;
        n.Limits[Well::ProducerCMode::ORAT] = 3000.0 / 86400.0;
        n.rates = {-3000.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "W1";
        n.type = ProdNodeType::Well;
        n.parent = "PLAT";
        n.availableForGroupControl = true;
        n.mode = Well::ProducerCMode::GRUP;
        n.modeCategory = ProdNodeModeCategory::Group;
        n.hasGuideRate = true;
        n.rates = {-2000.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "SAT";
        n.type = ProdNodeType::Group;
        n.parent = "PLAT";
        n.isSatellite = true;
        n.availableForGroupControl = false;
        n.modeCategory = ProdNodeModeCategory::Individual;
        n.rates = {-1000.0 / 86400.0, -50.0 / 86400.0, -200.0 / 86400.0};   // oil, water, gas
        n.initialRates = n.rates;
        tree.emplace(n.name, std::move(n));
    }

    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    guide_rate.compute("W1", 0, 0.0, 1.0 / 86400.0, 0.0, 0.0);

    const auto flat = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);
    BOOST_TEST_MESSAGE("Flattened (SAT is a satellite group):");
    logFlat(flat);

    BOOST_REQUIRE_EQUAL(flat.size(), 2U);
    const auto& plat = (flat[0].name == "PLAT") ? flat[0] : flat[1];
    const auto& sat = (flat[0].name == "SAT") ? flat[0] : flat[1];

    BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 1U);
    BOOST_CHECK_EQUAL(plat.ownWells.front().name, "W1");
    BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
    BOOST_CHECK_EQUAL(plat.activeChildren.front().name, "SAT");

    BOOST_CHECK_EQUAL(sat.name, "SAT");
    BOOST_CHECK(sat.type == ProdNodeType::Group);
    BOOST_CHECK(sat.ownWells.empty());
    BOOST_CHECK(sat.activeChildren.empty());
    BOOST_REQUIRE(sat.satelliteRates.has_value());
    BOOST_CHECK_CLOSE((*sat.satelliteRates)[0] * 86400.0, 1000.0, 1e-6);   // oil
    BOOST_CHECK_CLOSE((*sat.satelliteRates)[1] * 86400.0, 50.0, 1e-6);    // water
    BOOST_CHECK_CLOSE((*sat.satelliteRates)[2] * 86400.0, 200.0, 1e-6);   // gas
}

// A group with a guide rate but no limits of its own, short of its share
// because its well is at its own limit, leaves the rest to its siblings:
// FIELD -> PLAT (ORAT 1400) -> {G1 -> {W1 (ORAT 300)}, W3 (ORAT 2000)}, G1
// and W3 with equal guide rates. Without limits G1 used to sort last, after
// W3 had taken its half, and the re-sorts never moved it: W3 stayed at 700.
BOOST_AUTO_TEST_CASE(group_short_of_its_share_leaves_the_rest_to_its_siblings)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    GuideRate guide_rate{schedule};
    guide_rate.compute("G1", 0, 0.0, 2.0 / 86400.0, 0.0, 0.0);   // its potential
    guide_rate.compute("W1", 0, 0.0, 2.0 / 86400.0, 0.0, 0.0);
    guide_rate.compute("W3", 0, 0.0, 2.0 / 86400.0, 0.0, 0.0);
    DeferredLogger logger;

    ProdGroupTreeBalancer::Tree<double> tree;
    auto addGroup = [&](const std::string& name, const std::string& parent,
                        const std::vector<std::string>& kids) -> ProdGroupTreeNode<double>& {
        ProdGroupTreeNode<double> n;
        n.name = name;
        n.type = ProdNodeType::Group;
        n.parent = parent;
        n.children = kids;
        n.rates = {-300.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        return tree.emplace(name, std::move(n)).first->second;
    };
    addGroup("FIELD", "", {"PLAT"});
    auto& plat = addGroup("PLAT", "FIELD", {"G1", "W3"});
    plat.modeCategory = ProdNodeModeCategory::Individual;
    plat.mode = Well::ProducerCMode::ORAT;
    plat.preferredMode = Group::ProductionCMode::ORAT;
    plat.Limits[Well::ProducerCMode::ORAT] = 1400.0 / 86400.0;
    addGroup("G1", "PLAT", {"W1"}).hasGuideRate = true;
    for (const auto& [name, parent, cap] : {std::tuple{"W1", "G1", 300.0},
                                            std::tuple{"W3", "PLAT", 2000.0}}) {
        ProdGroupTreeNode<double> n;
        n.name = name;
        n.type = ProdNodeType::Well;
        n.parent = parent;
        n.mode = Well::ProducerCMode::GRUP;
        n.hasGuideRate = true;
        n.Limits[Well::ProducerCMode::ORAT] = cap / 86400.0;
        n.rates = {-300.0 / 86400.0, 0.0, 0.0};
        n.initialRates = n.rates;
        tree.emplace(name, std::move(n));
    }

    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    BOOST_CHECK(tree.at("PLAT").modeCategory == ProdNodeModeCategory::Individual);
    BOOST_CHECK_CLOSE(-tree.at("PLAT").rates[0] * 86400.0, 1400.0, 1e-6);
    BOOST_CHECK(tree.at("G1").modeCategory == ProdNodeModeCategory::None);
    BOOST_CHECK_CLOSE(-tree.at("W1").rates[0] * 86400.0, 300.0, 1e-6);
    BOOST_CHECK(tree.at("W3").modeCategory == ProdNodeModeCategory::Group);
    BOOST_CHECK_CLOSE(-tree.at("W3").rates[0] * 86400.0, 1100.0, 1e-6);
}

// ---------------------------------------------------------------------------
// Subsea manifolds (automatic choke): the group's wells take their share by
// their own rates at the choke's THP, up to their bounds with the choke open.
// ---------------------------------------------------------------------------

namespace {

constexpr double kDay = 86400.0;

// A well node, its rates at the choke's THP, its bound with the choke open as
// its one limit. Unavailable for group control, as the schedule makes the
// wells of an autochoke group.
ProdGroupTreeNode<double> manifoldTestWell(const std::string& name, const std::string& parent,
                                           const double oil, const double water,
                                           const Well::ProducerCMode mode, const double bound,
                                           const double eff = 1.0)
{
    ProdGroupTreeNode<double> n;
    n.name = name;
    n.type = ProdNodeType::Well;
    n.parent = parent;
    n.availableForGroupControl = false;
    n.hasGuideRate = true;
    n.efficiencyFactor = eff;
    n.mode = mode;
    n.modeCategory = ProdNodeModeCategory::Individual;
    n.rates = {-oil / kDay, -water / kDay, 0.0};
    n.initialRates = n.rates;
    n.Limits[mode] = bound / kDay;
    return n;
}

// FIELD -> PLAT (ORAT target) -> {B1 -> {W1, W2}, W3 (GRUP, ORAT 2000)}, B1 a
// manifold. At the choke's THP W1 makes 300 oil and 75 water, W2 100 and 100
// with efficiency 0.5: B1 makes 350 oil. With the choke open, W1 is bounded
// by its THP capacity (600 in all: 480 oil), W2 by its own ORAT limit (200):
// B1's capacity is 580 oil.
ProdGroupTreeBalancer::Tree<double>
buildManifoldTree(const double target, const bool available,
                  const std::optional<double>& ownOrat, const bool mark = true)
{
    ProdGroupTreeBalancer::Tree<double> tree;
    {
        ProdGroupTreeNode<double> n;
        n.name = "FIELD";
        n.type = ProdNodeType::Group;
        n.children = {"PLAT"};
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "PLAT";
        n.type = ProdNodeType::Group;
        n.parent = "FIELD";
        n.children = {"B1", "W3"};
        n.modeCategory = ProdNodeModeCategory::Individual;
        n.mode = Well::ProducerCMode::ORAT;
        n.preferredMode = Group::ProductionCMode::ORAT;
        n.Limits[Well::ProducerCMode::ORAT] = target / kDay;
        tree.emplace(n.name, std::move(n));
    }
    {
        ProdGroupTreeNode<double> n;
        n.name = "B1";
        n.type = ProdNodeType::Group;
        n.parent = "PLAT";
        n.children = {"W1", "W2"};
        n.availableForGroupControl = available;
        n.rates = {-350.0 / kDay, -125.0 / kDay, 0.0};
        n.initialRates = n.rates;
        n.preferredMode = Group::ProductionCMode::FLD;
        if (ownOrat) {
            n.preferredMode = Group::ProductionCMode::ORAT;
            n.mode = Well::ProducerCMode::ORAT;
            n.Limits[Well::ProducerCMode::ORAT] = *ownOrat / kDay;
        }
        tree.emplace(n.name, std::move(n));
    }
    tree.emplace("W1", manifoldTestWell("W1", "B1", 300.0, 75.0, Well::ProducerCMode::THP, 600.0));
    tree.emplace("W2", manifoldTestWell("W2", "B1", 100.0, 100.0, Well::ProducerCMode::ORAT, 200.0,
                                        0.5));
    auto w3 = manifoldTestWell("W3", "PLAT", 1000.0, 0.0, Well::ProducerCMode::ORAT, 2000.0);
    w3.availableForGroupControl = true;
    w3.mode = Well::ProducerCMode::GRUP;
    w3.modeCategory = ProdNodeModeCategory::Group;
    tree.emplace("W3", std::move(w3));
    if (mark) {
        ProdGroupTreeBalancer::markManifold(tree, std::string("B1"));
    }
    return tree;
}

double oilPerDay(const ProdGroupTreeBalancer::Tree<double>& tree, const std::string& name)
{
    return -tree.at(name).rates[0] * kDay;
}

// W1 and W2 at their rates at the choke's THP scaled by \p scale (their
// fractions kept).
void checkManifoldSplit(const ProdGroupTreeBalancer::Tree<double>& tree, const double scale)
{
    BOOST_CHECK_CLOSE(oilPerDay(tree, "W1"), 300.0 * scale, 1e-6);
    BOOST_CHECK_CLOSE(-tree.at("W1").rates[1] * kDay, 75.0 * scale, 1e-6);
    BOOST_CHECK_CLOSE(oilPerDay(tree, "W2"), 100.0 * scale, 1e-6);
    BOOST_CHECK_CLOSE(-tree.at("W2").rates[1] * kDay, 100.0 * scale, 1e-6);
}

GuideRate wellGuideRates(const Schedule& schedule, const double w3)
{
    GuideRate guide_rate{schedule};
    guide_rate.compute("W1", 0, 0.0, 1.0 / kDay, 0.0, 0.0);
    guide_rate.compute("W2", 0, 0.0, 2.0 / kDay, 0.0, 0.0);
    guide_rate.compute("W3", 0, 0.0, w3 / kDay, 0.0, 0.0);
    return guide_rate;
}

} // namespace

BOOST_AUTO_TEST_CASE(mark_manifold)
{
    auto tree = buildManifoldTree(1000.0, true, std::nullopt, /*mark=*/false);
    BOOST_CHECK(!tree.at("B1").hasGuideRate);
    ProdGroupTreeBalancer::markManifold(tree, std::string("PLAT"));   // has a child group
    ProdGroupTreeBalancer::markManifold(tree, std::string("NONE"));
    BOOST_CHECK(!tree.at("PLAT").isManifold);
    BOOST_CHECK(!tree.at("W3").guideRateFromRates);

    ProdGroupTreeBalancer::markManifold(tree, std::string("B1"));
    BOOST_CHECK(tree.at("B1").isManifold);
    BOOST_CHECK(tree.at("B1").hasGuideRate);
    for (const auto* w : {"W1", "W2"}) {
        BOOST_CHECK(tree.at(w).availableForGroupControl);
        BOOST_CHECK(tree.at(w).guideRateFromRates);
    }
    BOOST_CHECK(!tree.at("W3").guideRateFromRates);

    // Without wells in the tree a group is no manifold.
    ProdGroupTreeNode<double> b2;
    b2.name = "B2";
    b2.type = ProdNodeType::Group;
    b2.children = {"W9"};
    tree.emplace("B2", b2);
    ProdGroupTreeBalancer::markManifold(tree, std::string("B2"));
    BOOST_CHECK(!tree.at("B2").isManifold);
}

// A FLD manifold is a group-controlled member of PLAT: it takes its share by
// its wells' ordinary guide rates (W1 1 + 0.5 * W2 2 = 2, as W3's), and
// splits it by their rates at the choke's THP, up to their bounds.
BOOST_AUTO_TEST_CASE(fld_manifold_takes_its_share)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    const auto guide_rate = wellGuideRates(schedule, 2.0);
    DeferredLogger logger;

    // Share 350, B1's rate at the choke's THP: the wells at theirs.
    {
        auto tree = buildManifoldTree(700.0, true, std::nullopt);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK(tree.at("B1").modeCategory == ProdNodeModeCategory::Group);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 350.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 350.0, 1e-6);
        BOOST_CHECK(tree.at("W1").modeCategory == ProdNodeModeCategory::Group);
        BOOST_CHECK(tree.at("W2").modeCategory == ProdNodeModeCategory::Group);
        checkManifoldSplit(tree, 1.0);
    }
    // Share 500: both scaled alike.
    {
        auto tree = buildManifoldTree(1000.0, true, std::nullopt);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK(tree.at("B1").modeCategory == ProdNodeModeCategory::Group);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 500.0, 1e-6);
        checkManifoldSplit(tree, 500.0 / 350.0);
    }
    // Share 570: W1 at its THP capacity (480 oil), W2 takes the rest (180).
    {
        auto tree = buildManifoldTree(1140.0, true, std::nullopt);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK(tree.at("B1").modeCategory == ProdNodeModeCategory::Group);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 570.0, 1e-6);
        BOOST_CHECK(tree.at("W1").modeCategory == ProdNodeModeCategory::Individual);
        BOOST_CHECK(tree.at("W1").mode == Well::ProducerCMode::THP);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W1"), 480.0, 1e-6);
        BOOST_CHECK(tree.at("W2").modeCategory == ProdNodeModeCategory::Group);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W2"), 180.0, 1e-6);
    }
    // Share 700, above its capacity (580): the choke open, W3 takes the rest.
    {
        auto tree = buildManifoldTree(1400.0, true, std::nullopt);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 580.0, 1e-6);
        BOOST_CHECK(tree.at("W1").modeCategory == ProdNodeModeCategory::Individual);
        BOOST_CHECK(tree.at("W2").modeCategory == ProdNodeModeCategory::Individual);
        BOOST_CHECK(tree.at("W2").mode == Well::ProducerCMode::ORAT);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W2"), 200.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 820.0, 1e-6);
        BOOST_CHECK(tree.at("W3").modeCategory == ProdNodeModeCategory::Group);
    }
}

// A manifold on its own target (not available for group control): at it
// below its capacity, at its capacity above it; W3 takes the rest of PLAT's.
BOOST_AUTO_TEST_CASE(manifold_on_its_own_target)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    const auto guide_rate = wellGuideRates(schedule, 2.0);
    DeferredLogger logger;

    {
        auto tree = buildManifoldTree(1000.0, false, 280.0);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK(tree.at("B1").modeCategory == ProdNodeModeCategory::Individual);
        BOOST_CHECK(tree.at("B1").mode == Well::ProducerCMode::ORAT);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 280.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 720.0, 1e-6);
        checkManifoldSplit(tree, 0.8);
    }
    {
        auto tree = buildManifoldTree(1000.0, false, 700.0);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 580.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W1"), 480.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W2"), 200.0, 1e-6);
        BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 420.0, 1e-6);
    }
}

// A manifold with a guide rate of its own (GCONPROD item 9) takes its share
// by that, not by its wells': 35 against W3's 15.
BOOST_AUTO_TEST_CASE(manifold_uses_its_groups_guide_rate)
{
    std::string deckString{kEmptyDeck};
    const std::string schedule_kw{"SCHEDULE\n"};
    deckString.replace(deckString.find(schedule_kw), schedule_kw.size(),
                       "SCHEDULE\n"
                       "GRUPTREE\n 'PLAT' 'FIELD' /\n 'B1' 'PLAT' /\n/\n"
                       "GCONPROD\n 'B1' 'FLD' 5* 'YES' 35 'OIL' /\n/\n");
    Opm::Parser parser;
    const auto deck = parser.parseString(deckString);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    auto guide_rate = wellGuideRates(schedule, 15.0 * kDay);
    guide_rate.compute("B1", 0, 0.0, 350.0, 0.0, 125.0);
    BOOST_REQUIRE(guide_rate.has("B1"));
    DeferredLogger logger;

    auto tree = buildManifoldTree(500.0, true, std::nullopt);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    BOOST_CHECK(tree.at("B1").modeCategory == ProdNodeModeCategory::Group);
    BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 350.0, 1e-6);
    BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 150.0, 1e-6);
    checkManifoldSplit(tree, 1.0);
}

namespace {

std::map<std::string, ProdGroupTreeBalancer::FlatActiveNode<double>>
flatByName(const ProdGroupTreeBalancer::FlatNetworkInput<double>& flat)
{
    std::map<std::string, ProdGroupTreeBalancer::FlatActiveNode<double>> out;
    for (const auto& e : flat) {
        BOOST_CHECK(out.count(e.name) == 0);
        out.emplace(e.name, e);
    }
    return out;
}

// B1's wells in the flat input: W1 on the network's THP, W2 too or at its
// own ORAT limit (200).
void checkManifoldWells(
    const std::map<std::string, ProdGroupTreeBalancer::FlatActiveNode<double>>& flat,
    const bool w2_at_own_limit)
{
    const auto& b1 = flat.at("B1");
    BOOST_CHECK(b1.manifold);
    BOOST_REQUIRE_EQUAL(b1.activeChildren.size(), 2U);
    BOOST_CHECK_EQUAL(b1.activeChildren[0].name, "W1");
    BOOST_CHECK_CLOSE(b1.activeChildren[0].efficiency, 1.0, 1e-12);
    BOOST_CHECK_EQUAL(b1.activeChildren[1].name, "W2");
    BOOST_CHECK_CLOSE(b1.activeChildren[1].efficiency, 0.5, 1e-12);
    BOOST_CHECK(flat.at("W1").networkThp);
    BOOST_CHECK(flat.at("W1").mode == Well::ProducerCMode::THP);
    const auto& w2 = flat.at("W2");
    if (w2_at_own_limit) {
        BOOST_CHECK(!w2.networkThp);
        BOOST_CHECK(w2.mode == Well::ProducerCMode::ORAT);
        BOOST_CHECK_CLOSE(w2.target * kDay, 200.0, 1e-6);
    } else {
        BOOST_CHECK(w2.networkThp);
    }
}

} // namespace

// The flat input of a FLD manifold: an entry of its own, counted in PLAT's
// sum, with its guide rate (2 per day, as W3's) for its share of PLAT's lambda, and
// its wells as entries of their own. Above its capacity its share is the
// same: the network opens its choke.
BOOST_AUTO_TEST_CASE(flat_input_with_a_fld_manifold)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    const auto guide_rate = wellGuideRates(schedule, 2.0);
    DeferredLogger logger;

    for (const double target : {1000.0, 1400.0}) {
        auto tree = buildManifoldTree(target, true, std::nullopt);
        BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
        const auto flat = flatByName(
            ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate));
        BOOST_REQUIRE(flat.count("PLAT") && flat.count("B1") && flat.count("W1")
                      && flat.count("W2"));
        const auto& plat = flat.at("PLAT");
        BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 1U);
        BOOST_CHECK_EQUAL(plat.ownWells[0].name, "W3");
        BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
        BOOST_CHECK_EQUAL(plat.activeChildren[0].name, "B1");
        const auto& b1 = flat.at("B1");
        BOOST_REQUIRE(b1.shareGuideRate.has_value());
        BOOST_CHECK_CLOSE(*b1.shareGuideRate, 2.0 / kDay, 1e-6);
        checkManifoldWells(flat, /*w2_at_own_limit=*/target > 1200.0);
    }
}

// A manifold on its own target: its entry has that target and no share.
BOOST_AUTO_TEST_CASE(flat_input_with_a_manifold_on_its_own_target)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    const auto guide_rate = wellGuideRates(schedule, 2.0);
    DeferredLogger logger;

    auto tree = buildManifoldTree(1000.0, false, 280.0);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    const auto flat = flatByName(
        ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate));
    BOOST_REQUIRE(flat.count("PLAT") && flat.count("B1"));
    const auto& b1 = flat.at("B1");
    BOOST_CHECK(!b1.shareGuideRate.has_value());
    BOOST_CHECK(b1.mode == Well::ProducerCMode::ORAT);
    BOOST_CHECK_CLOSE(b1.target * kDay, 280.0, 1e-6);
    const auto& plat = flat.at("PLAT");
    BOOST_REQUIRE_EQUAL(plat.activeChildren.size(), 1U);
    BOOST_CHECK_EQUAL(plat.activeChildren[0].name, "B1");
    checkManifoldWells(flat, /*w2_at_own_limit=*/false);
}

// W3 below C1, which has a guide rate of its own (5) against B1's (35): the
// balancer splits PLAT's 500 as 437.5 / 62.5. W3's guide rate (15) stands for
// C1's 5 in the flattened PLAT sum, so B1's becomes 35 * 15 / 5 = 105: the
// network then splits as the balancer does.
BOOST_AUTO_TEST_CASE(flat_input_converts_a_manifolds_guide_rate)
{
    std::string deckString{kEmptyDeck};
    const std::string schedule_kw{"SCHEDULE\n"};
    deckString.replace(deckString.find(schedule_kw), schedule_kw.size(),
                       "SCHEDULE\n"
                       "GRUPTREE\n 'PLAT' 'FIELD' /\n 'B1' 'PLAT' /\n 'C1' 'PLAT' /\n/\n"
                       "GCONPROD\n 'B1' 'FLD' 5* 'YES' 35 'OIL' /\n"
                       " 'C1' 'FLD' 5* 'YES' 5 'OIL' /\n/\n");
    Opm::Parser parser;
    const auto deck = parser.parseString(deckString);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    auto guide_rate = wellGuideRates(schedule, 15.0 * kDay);
    guide_rate.compute("B1", 0, 0.0, 350.0, 0.0, 125.0);
    guide_rate.compute("C1", 0, 0.0, 1000.0, 0.0, 0.0);
    BOOST_REQUIRE(guide_rate.has("B1") && guide_rate.has("C1"));
    DeferredLogger logger;

    auto tree = buildManifoldTree(500.0, true, std::nullopt);
    {
        ProdGroupTreeNode<double> c1;
        c1.name = "C1";
        c1.type = ProdNodeType::Group;
        c1.parent = "PLAT";
        c1.children = {"W3"};
        c1.preferredMode = Group::ProductionCMode::FLD;
        c1.hasGuideRate = true;
        c1.rates = tree.at("W3").rates;
        c1.initialRates = c1.rates;
        tree.emplace("C1", std::move(c1));
        tree.at("W3").parent = "C1";
        tree.at("PLAT").children = {"B1", "C1"};
    }
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    BOOST_CHECK_CLOSE(oilPerDay(tree, "B1"), 437.5, 1e-6);
    BOOST_CHECK_CLOSE(oilPerDay(tree, "W3"), 62.5, 1e-6);

    const auto flat = flatByName(
        ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate));
    BOOST_REQUIRE(flat.count("PLAT") && flat.count("B1"));
    const auto& plat = flat.at("PLAT");
    BOOST_REQUIRE_EQUAL(plat.ownWells.size(), 1U);
    BOOST_CHECK_EQUAL(plat.ownWells[0].name, "W3");
    BOOST_CHECK_CLOSE(plat.ownWells[0].guideRate, 15.0, 1e-6);
    const auto& b1 = flat.at("B1");
    BOOST_REQUIRE(b1.shareGuideRate.has_value());
    BOOST_CHECK_CLOSE(*b1.shareGuideRate, 105.0, 1e-6);
}

// Restricted to B1's wells, PLAT's target cannot be met within the solve: B1
// gets the rate the balancer gave it (500 oil) as its own target.
BOOST_AUTO_TEST_CASE(flat_input_restricted_without_a_manifolds_active_node)
{
    Opm::Parser parser;
    const auto deck = parser.parseString(kEmptyDeck);
    const EclipseState es{deck};
    const Schedule schedule{deck, es};
    const auto guide_rate = wellGuideRates(schedule, 2.0);
    DeferredLogger logger;

    auto tree = buildManifoldTree(1000.0, true, std::nullopt);
    BOOST_REQUIRE(ProdGroupTreeBalancer::balanceTreeForTesting(tree, guide_rate, 1e-8, logger));
    const auto all
        = ProdGroupTreeBalancer::extractFlatNetworkInput(tree, std::string("FIELD"), guide_rate);
    const auto flat
        = flatByName(ProdGroupTreeBalancer::restrictFlatNetworkInput(all, tree, {"W1", "W2"}));
    BOOST_CHECK_EQUAL(flat.size(), 3U);
    BOOST_REQUIRE(flat.count("B1"));
    const auto& b1 = flat.at("B1");
    BOOST_CHECK(!b1.shareGuideRate.has_value());
    BOOST_CHECK(b1.mode == Well::ProducerCMode::ORAT);
    BOOST_CHECK_CLOSE(b1.target * kDay, 500.0, 1e-6);
    checkManifoldWells(flat, /*w2_at_own_limit=*/false);
}
