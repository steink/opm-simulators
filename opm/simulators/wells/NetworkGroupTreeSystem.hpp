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
#ifndef OPM_NETWORK_GROUP_TREE_SYSTEM_HEADER_INCLUDED
#define OPM_NETWORK_GROUP_TREE_SYSTEM_HEADER_INCLUDED

#include <opm/simulators/wells/NetworkSolve.hpp>
#include <opm/simulators/wells/ProdGroupTreeBalancer.hpp>
#include <opm/simulators/wells/VFPProdProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellEnums.hpp>
#include <opm/input/eclipse/Units/Units.hpp>
#include <opm/material/densead/Evaluation.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace Opm::NetworkSolve {

/// The compact, group-tree-driven production network system from
/// groups_and_network_clean.md (Part 2 of the implementation plan): the
/// balancer (ProdGroupTreeBalancer) decides which wells are on group control,
/// individually limited, or on THP, once per outer iterate; this system has
/// no active-set state of its own at all -- updateControls() never moves
/// anything -- it just assembles and solves the resulting smooth system for
/// node pressures, lambdas and the bhps of the THP and group-controlled wells.
///
/// First version: "unproblematic" wells only, i.e. no stopped-well trial IPR
/// (Part 1b) yet. Lift-cliff handling (Part 3) is opt-in per Thp well: one
/// with a Well::ipr_slope_limit set solves its row against the slope-limited
/// tubing curve (VFPProdProperties::bhp_with_slope_limit()) instead of the
/// real table -- see thpWellResidualRow(). No autochoke either. Every well
/// has one of three kinds:
///  - Pinned:  a fixed, already-known rate (an Individual well, its own limit
///             binds) -- no unknown of its own at all; with
///             setWellSwitching(), a flowing one that can switch gets a bhp
///             unknown and its IPR's rates instead.
///  - Group:   tied to an Active node's own lambda, q_target_mode = guideRate
///             * lambda (see ProdGroupTreeBalancer::FlatWellShare for why
///             guideRate and efficiency have to stay separate here). Its bhp
///             is an unknown, on a row linear in it and lambda
///             (groupWellResidualRow()).
///  - Thp:     its own bhp is a genuine unknown, tied to the network node's
///             pressure (its thp) via the real tubing curve.
/// One lambda unknown per Active node (see the plan's fill-in note: this is
/// deliberate, not something to eliminate -- a node with both Group and Thp
/// members needs it to stay sparse).
template<class Scalar>
class GroupTreeSystem : public SystemBase<Scalar>
{
public:
    using State = std::vector<Scalar>;
    using ScalarType = Scalar;
    static constexpr int NP = 3;                    // oil, water, gas
    static constexpr int kOil = 0, kWater = 1, kGas = 2;   // ProdGroupTreeBalancer's order

    enum class WellKind { Pinned, Group, Thp };

    /// A well's own limits (checkCategorization(), Well::own_limits), in SI
    /// units.
    struct IndividualLimits
    {
        /// Its rate limits: the mode (ORAT, WRAT, GRAT, LRAT or RESV) and
        /// the limit, production positive.
        std::vector<std::pair<::Opm::Well::ProducerCMode, Scalar>> rates;
        std::array<Scalar, NP> resv_coeff{};   // for a RESV limit
        std::optional<Scalar> bhp;             // its BHP limit
    };

    /// The bound a well's own limits put on its bhp (ownBound()), and the
    /// limit that attains it: a rate mode, or BHP.
    struct OwnBound
    {
        Scalar bhp;
        ::Opm::Well::ProducerCMode mode;
    };

    struct Well
    {
        std::string name;
        int node = 0;                     // index into nodes_: this well's own network node
        WellKind kind = WellKind::Pinned;
        Scalar efficiency = 1;            // WEFAC as it applies to the network branch
        // Group only: the efficiency its rate counts with in its active
        // node's target -- group control's WEFAC and the GEFACs of the groups
        // between (the balancer's FlatWellShare::efficiency), which differ
        // from the network's where WEFAC/GEFAC say NO for the network. Unset:
        // efficiency.
        std::optional<Scalar> target_efficiency;

        std::array<Scalar, NP> fixed_q{}; // Pinned only: the well's own (pre-efficiency) rate

        int active_node = -1;             // Group only: index into activeNodes_
        Scalar guide_rate = 0;            // Group only: q_target_mode = guide_rate * lambda

        // Group and Thp both need the tubing/IPR data to fill in bhp and the
        // other two phases; Pinned does not (its q is already fully known).
        int vfp_table = NoTable;
        Scalar alq = 0;
        // The tubing table's datum depth vs. the well's reference depth: the
        // well's bhp is the table's value minus this (as in the well's own
        // solve and NetworkProductionSystem). Thp wells only.
        Scalar vfp_dp = 0;
        std::array<Scalar, NP> ipr_a{};
        std::array<Scalar, NP> ipr_b{};   // q_p = ipr_a[p] + ipr_b[p] * bhp

        // Thp only: the bhp at which every phase's IPR rate is exactly zero
        // (the reservoir's own shut-in pressure) -- set by finalize(), not the
        // caller. A Newton step is never allowed to push this well's bhp past
        // it (limitStep()): beyond this point every phase rate is negative,
        // which is not a real operating point for a production well and is
        // not something the tubing table is meaningful for either. Once the
        // *current* iterate sits at or past it, updateControls() switches
        // this well's own row to bhp - bhp_shutin = 0 (decoupled from thp)
        // instead of the usual tubing-curve equation -- see residual().
        Scalar bhp_shutin = 0;

        // Thp only, and optional even then: Part 3's cliff protection, as the
        // steepest d(bhp)/d(FLO) this well's own tubing curve is allowed to
        // have before it is flattened -- the well's own IPR slope in that
        // same (table-oriented, positive-FLO) sense, plus a margin. Passed
        // straight to VFPProdProperties::bhp_with_slope_limit(); see
        // detail::SlopeLimit for what the flattening does and why.
        //
        // Unset means "use the real table directly, unflattened" -- the only
        // behaviour before this field existed, still exercised by every
        // earlier Thp test in test_networkgrouptreesystem.cpp, and still a
        // legitimate choice for a well known not to have a lift cliff. See
        // thpWellResidualRow().
        std::optional<Scalar> ipr_slope_limit;

        // Thp only: a stopped well offered for reopening (addReopenCandidate()).
        // Its ipr_a/b are its trial IPR; it starts at bhp_shutin (rate 0), so
        // the solve itself decides whether its node pressure lets it flow --
        // see reopenOutcomes(). Never ranked by worstCliffViolation(): a
        // candidate on the flattened curve is simply not reopened.
        bool reopen_candidate = false;
        // Thp wells: where it starts in the solve (0 if unknown) -- a flowing
        // well's current bhp, a reopen candidate's trial-IPR bhp. A candidate
        // starts there rather than at bhp_shutin: for a tubing curve with a
        // minimum, the curve at zero rate needs more than the shut-in bhp, so
        // a start at the cap would never leave it.
        Scalar start_bhp = 0;

        // Set by applyPhaseShare(): the water and gas fractions (the table's
        // WFR and GFR) of the well's fixed phase proportions, which its tubing
        // lookups use at every FLO. Unset: the fractions of the iterate's own
        // rates, and explicit_fractions below the table's first FLO value (as
        // in the well's own solve).
        std::optional<std::array<Scalar, 2>> fractions;
        std::array<Scalar, 2> explicit_fractions{};

        // Rates (positive, [oil, water, gas]) that stand for this well when a
        // node's fallback fractions are mixed from its wells -- see finalize().
        std::array<Scalar, NP> reference_q{};

        // For switching a well between group share, THP and its own limits
        // inside the solve (per_well_switching.md, setWellSwitching()), set
        // by setSwitchingData(). Its own limits
        // (unset: none known), and, for a well available for group control
        // under an Active node, that node (index into activeNodes_, -1: none)
        // and its guide rate in the node's mode. A Group well's are its
        // active_node and guide_rate.
        std::optional<IndividualLimits> own_limits;
        int group_node = -1;
        Scalar group_guide_rate = 0;
        // Its THP is its network node's pressure (WellNetworkData::network_thp):
        // with setWellSwitching(), a Group well with a tubing table can then
        // switch to its THP row.
        bool network_thp = false;
    };

    /// One Active node from ProdGroupTreeBalancer::extractFlatNetworkInput():
    /// its own lambda and target, and the (already name-to-index-resolved)
    /// members contributing to its sum.
    struct ActiveNode
    {
        std::string name;
        ::Opm::Well::ProducerCMode mode{::Opm::Well::ProducerCMode::CMODE_UNDEFINED};
        Scalar target = 0;
        std::array<Scalar, NP> resv_coeff{};             // RESV mode only
        std::vector<int> own_wells;                      // indices into wells_, WellKind::Group

        // Standalone wells (Pinned or Thp) whose own row, if they have one,
        // lives elsewhere -- keyed globally by kind in residual(), never per
        // ActiveNode -- but that still count toward this node's sum, via
        // efficiency alone rather than a guide-rate allocation of this node's
        // own lambda. A Pinned well here is an Individual well whose own
        // limit already fixes it (or a confirmed-stopped one); a Thp well is
        // on the network's live THP control. Either way activeNodeTotal()
        // treats them identically: wellPhaseRatesOwn(w, x) is already correct
        // for both kinds.
        std::vector<std::pair<int, Scalar>> member_wells;       // (index into wells_, efficiency)
        std::vector<std::pair<int, Scalar>> active_children;   // (index into activeNodes_, efficiency)
    };

    explicit GroupTreeSystem(const VFPProdProperties<Scalar>& props) : props_(&props) {}

    /// Nodes must be added parent-before-child (node 0 is the terminal,
    /// Node::parent == -1; every other node's parent must already have a
    /// smaller index) -- residual() sums flow bottom-up in one pass relying
    /// on that order, the same convention NetworkSolve::Node itself documents.
    ///
    /// Building order: addActiveNode() before the wells/nested active nodes
    /// that reference it via Well::active_node (they need its index), but its
    /// own own_wells/member_wells/active_children can only be filled in *after*
    /// those exist (they need well/active-node indices in turn) -- hence
    /// activeNode(i), a mutable accessor, rather than trying to hand the
    /// whole ActiveNode over complete in one call.
    // \p alq is quoted in the units of the branch's own table's alq type
    // (same convention as NetworkProductionSystem::addNode) -- a genuine
    // node-level unknown-free constant, since it comes straight off the
    // branch (BRANPROP/GRUPNET), not from anything this system solves for.
    int addNode(Node n, const Scalar alq = Scalar{0})
    {
        nodes_.push_back(std::move(n));
        node_alq_.push_back(alq);
        fixed_pressure_.push_back(std::nullopt);
        node_explicit_fractions_.push_back(std::nullopt);
        node_flattened_.push_back(false);
        return static_cast<int>(nodes_.size()) - 1;
    }

    /// Pin node \p node's pressure at \p pressure instead of computing it from
    /// the branch above: a fixed-pressure node below the root (another root of
    /// the network that also feeds a node further up). Its subtree is solved
    /// from that pressure, and its flow still counts in every node above it --
    /// the same treatment the fixed-point network computation gives it.
    void setFixedPressure(const int node, const Scalar pressure)
    {
        fixed_pressure_[node] = pressure;
    }

    /// The water and gas fractions (WFR, GFR) node \p node's table is looked
    /// up with when its flow is below the table's first FLO value -- e.g. the
    /// node's fractions at the previous converged solve. Above it the
    /// fractions of the node's own flow apply. A node left unset gets the
    /// fractions of its wells' reference rates (Well::reference_q) in
    /// finalize(), if they have any.
    void setNodeExplicitFractions(const int node, const Scalar wfr, const Scalar gfr)
    {
        node_explicit_fractions_[node] = std::array<Scalar, 2>{wfr, gfr};
    }

    /// Take every node's fallback fractions from its wells' reference rates
    /// (Well::reference_q, mixed as the node would carry them) where these
    /// have flow, before those set by setNodeExplicitFractions(): the
    /// composition the node's wells have now rather than the one it had at
    /// an earlier solve. Read by finalize().
    void setNodeFallbackFromWells(const bool on) { node_fallback_from_wells_ = on; }

    /// Below a node table's first FLO value, blend the node's fallback
    /// fractions into those of its own flow (the explicit ones at zero flow,
    /// its own at the first FLO value) instead of switching to them there,
    /// which puts a jump into the node's row.
    void setNodeFractionBlend(const bool on) { node_fraction_blend_ = on; }

    /// How the slope-limited lookups -- the wells' tubing curves with an IPR
    /// slope limit and the flattened branch tables -- flatten a curve steeper
    /// than their limit: per FLO interval (default) or as the continuous lower
    /// envelope (detail::Flattening).
    void setFlattening(const detail::Flattening flattening) { flattening_ = flattening; }

    /// Switch each well between its branches inside the solve
    /// (per_well_switching.md, C1/C2), whichever binds at every iterate
    /// (updateControls()) -- the one with the highest bound on its bhp, the
    /// smallest rate:
    ///  - G, its group share: a Group well, and any other well available for
    ///    group control under an Active node (Well::group_node, from
    ///    setSwitchingData());
    ///  - T, its THP row: a Thp well, and any other with a network THP
    ///    (Well::network_thp) and a tubing table;
    ///  - O, its own limits (Well::own_limits): the highest bhp at which its
    ///    IPR meets one of its rate limits, or its BHP limit (ownBound()), a
    ///    constant.
    /// A well with two or more of these switches; a flowing Pinned well
    /// (an Individual well at its own limit) then gets a bhp unknown and
    /// starts on O. Reopen candidates do not switch. Each Active node's
    /// lambda is clamped to [0, lambda_sat] (groupPiece()). Read by
    /// finalize().
    void setWellSwitching(const bool on) { well_switching_ = on; }

    /// The data per-well switching needs (Well::own_limits, group_node,
    /// group_guide_rate), after the wells and Active nodes are in place:
    /// \p limits by well name, and \p guideRate a well's guide rate in an
    /// Active node's mode, nullopt if it has none or is not available for
    /// group control. A Group well follows its own Active node; any other
    /// well with a network node follows the Active node it is a member of,
    /// if guideRate gives it a guide rate there.
    void setSwitchingData(const std::unordered_map<std::string, IndividualLimits>& limits,
                          const std::function<std::optional<Scalar>(const std::string&,
                                                                    ::Opm::Well::ProducerCMode)>& guideRate)
    {
        for (auto& well : wells_) {
            const auto it = limits.find(well.name);
            well.own_limits = (it != limits.end()) ? std::optional<IndividualLimits>(it->second) : std::nullopt;
            well.group_node = -1;
            well.group_guide_rate = Scalar{0};
            if (well.kind == WellKind::Group) {
                well.group_node = well.active_node;
                well.group_guide_rate = well.guide_rate;
            }
        }
        for (int k = 0; k < numActiveNodes(); ++k) {
            for (const auto& [w, eff] : activeNodes_[k].member_wells) {
                auto& well = wells_[w];
                if (well.node <= 0) {
                    continue;   // a satellite group, not a well
                }
                if (const auto g = guideRate(well.name, activeNodes_[k].mode)) {
                    well.group_node = k;
                    well.group_guide_rate = *g;
                }
            }
        }
    }

    /// Each node's (WFR, GFR) for the given well rates (e.g. a converged
    /// result's well_phase_rates), for nodes with a table whose flow is at
    /// least the table's first FLO value; nullopt for the others and the
    /// terminal. What setNodeExplicitFractions() takes at the next solve.
    std::vector<std::optional<std::array<Scalar, 2>>>
    nodeFractions(const std::vector<std::array<Scalar, NP>>& well_q) const
    {
        const auto flows = nodeFlowsFromWellRates(well_q);
        std::vector<std::optional<std::array<Scalar, 2>>> out(nodes_.size());
        for (int i = 1; i <= numNodes(); ++i) {
            if (!hasTable(nodes_[i])) {
                continue;
            }
            const auto& table = props_->getTable(nodes_[i].vfp_table);
            const auto& q = flows[i];
            if (detail::getFlo(table, q[kWater], q[kOil], q[kGas]) >= table.getFloAxis().front()) {
                // getWFR()/getGFR() take opm's production-negative rates.
                out[i] = std::array<Scalar, 2>{detail::getWFR(table, -q[kWater], -q[kOil], -q[kGas]),
                                               detail::getGFR(table, -q[kWater], -q[kOil], -q[kGas])};
            }
        }
        return out;
    }

    /// Every node's flow (efficiency-scaled, [oil, water, gas], index 0
    /// unused) for the given well rates, e.g. a converged result's
    /// well_phase_rates.
    std::vector<std::array<Scalar, NP>>
    nodeFlowsFromWellRates(const std::vector<std::array<Scalar, NP>>& well_q) const
    {
        std::vector<std::array<Scalar, NP>> q(nodes_.size());
        for (int i = numNodes(); i >= 1; --i) {
            std::array<Scalar, NP> qi{};
            for (const int w : wells_at_[i]) {
                for (int p = 0; p < NP; ++p) { qi[p] += wells_[w].efficiency * well_q[w][p]; }
            }
            for (const int c : children_[i]) {
                for (int p = 0; p < NP; ++p) { qi[p] += nodes_[c].efficiency * q[c][p]; }
            }
            q[i] = qi;
        }
        return q;
    }
    int addWell(Well w) { wells_.push_back(std::move(w)); return static_cast<int>(wells_.size()) - 1; }
    int addActiveNode(ActiveNode a) { activeNodes_.push_back(std::move(a)); return static_cast<int>(activeNodes_.size()) - 1; }
    void setTerminalPressure(const Scalar p) { terminal_pressure_ = p; }

    ActiveNode& activeNode(const int i) { return activeNodes_[i]; }

    /// Must be called once, after every node/well/active-node and its
    /// membership lists (own_wells/member_wells/active_children) are fully
    /// populated, before the system is used at all.
    ///
    /// Decides which active nodes actually get a lambda unknown and row: one
    /// with empty own_wells has nothing of its own to adjust -- every one of
    /// its immediate members turned out to be individually constrained
    /// itself, either by its own limit (a rare coincidence: several siblings'
    /// own limits summing exactly to the parent's) or, far more commonly, by
    /// the network's THP control (an ordinary small group whose one or two
    /// wells currently sit on THP) -- so its target is unenforceable here:
    /// there is no lever left, network-side, that could move its total
    /// toward it. Its row is dropped entirely rather than left as a phantom,
    /// unconstrained unknown (a zero Jacobian column, which is a singular
    /// system, not a harmless one). Ancestors can still read its actual
    /// subtree total via activeNodeTotal() regardless of whether it has a
    /// row of its own.
    /// The physical/network-side facts about a well that ProdGroupTreeBalancer's
    /// FlatNetworkInput has no way to know, since it only ever sees the group
    /// tree, not the network topology: which network node the well feeds into
    /// (must already be in this system via addNode()), its tubing curve, and
    /// its own network-branch efficiency (WEFAC as the *network* topology sees
    /// it -- a separate scaling from a FlatWellShare/FlatChildRef's efficiency,
    /// which is cumulative up the *group* tree; the two trees need not
    /// coincide, so in general these differ). One entry per well named
    /// anywhere in the FlatNetworkInput passed to populateFromFlatNetwork().
    struct WellNetworkData
    {
        int node = 0;
        Scalar efficiency = 1;
        int vfp_table = NoTable;
        Scalar alq = 0;
        Scalar vfp_dp = 0;   // see Well::vfp_dp
        std::array<Scalar, NP> ipr_a{};
        std::array<Scalar, NP> ipr_b{};

        // False for an open-but-not-flowing well -- most commonly one the well
        // model has temporarily stopped (Well::Status::STOP, distinct from
        // shut: still part of the system, still solved, just pinned at zero
        // rate for now) -- with no usable linearised IPR to tie a group target
        // or a THP row to. populateFromFlatNetwork() pins such a well at zero
        // instead of building a Group/Thp row it has no real data for. A
        // genuinely shut (or otherwise absent) well never reaches this struct
        // at all -- see gatherWellNetworkDataForGroupTree()'s own doc comment.
        bool has_ipr = true;

        // Not used by populateFromFlatNetwork() itself -- this rides along
        // because it comes from the same MPI-safe gather as everything else
        // above (well->getDynamicThpLimit().has_value()), for the caller's
        // own use building extractFlatNetworkInput()'s networkThpWells set
        // before this struct even comes into play.
        bool network_thp = false;

        // Stopped (persistently or dynamically), and -- when has_trial_ipr --
        // the flowing trial IPR the well model computed for it (stopped_ipr_a/b,
        // in this struct's own sign convention), for addReopenCandidate(). Not
        // used by populateFromFlatNetwork(): a stopped well is never in the
        // balanced tree.
        bool stopped = false;
        bool has_trial_ipr = false;
        std::array<Scalar, NP> trial_ipr_a{};
        std::array<Scalar, NP> trial_ipr_b{};
        Scalar trial_bhp = 0;   // the bhp the trial IPR was taken at; 0 if unknown

        // The well's phase rates per unit of the table's FLO ([oil, water,
        // gas], production positive), fixed for the solve: see
        // applyPhaseShare(). Unset: per-phase IPRs as given.
        std::optional<std::array<Scalar, NP>> phase_share;
        // See Well::explicit_fractions, Well::reference_q.
        std::array<Scalar, 2> explicit_fractions{};
        // The well's own tubing lookup uses explicit_fractions: 0 not at all
        // (the fractions of its rates), 1 below the table's first FLO value,
        // 2 at every FLO (WVFPEXP, or the well's own switch to explicit
        // lookups). Affects the lookup only, never the phase rates.
        int explicit_lookup = 0;
        std::array<Scalar, NP> reference_q{};
        // The well's current bhp, if it flows (0 otherwise): where a Thp
        // well starts (Well::start_bhp).
        Scalar bhp = 0;
    };

    /// Add a stopped well as a reopen candidate (Well::reopen_candidate): a Thp
    /// well on its trial IPR at its own network node, counted in the sum of
    /// \p active_node (with \p efficiency) when it has an Active ancestor. Call
    /// after populateFromFlatNetwork() and before finalize().
    void addReopenCandidate(const std::string& name,
                            const WellNetworkData& wd,
                            const std::optional<int> active_node,
                            const Scalar efficiency)
    {
        Well well;
        well.name = name;
        well.node = wd.node;
        well.efficiency = wd.efficiency;
        well.vfp_table = wd.vfp_table;
        well.alq = wd.alq;
        well.vfp_dp = wd.vfp_dp;
        well.ipr_a = wd.trial_ipr_a;
        well.ipr_b = wd.trial_ipr_b;
        well.explicit_fractions = wd.explicit_fractions;
        well.reference_q = wd.reference_q;
        if (wd.phase_share.has_value()) {
            applyPhaseShare(well, *wd.phase_share);
        }
        applyExplicitLookup(well, wd.explicit_lookup);
        well.kind = WellKind::Thp;
        well.ipr_slope_limit = iprSlopeLimit(well);
        well.reopen_candidate = true;
        well.start_bhp = wd.trial_bhp;
        const int idx = addWell(std::move(well));
        if (active_node.has_value()) {
            activeNodes_[*active_node].member_wells.emplace_back(idx, efficiency);
        }
    }

    /// Index of the Active node named \p name, if there is one.
    std::optional<int> activeNodeIndex(const std::string& name) const
    {
        for (std::size_t k = 0; k < activeNodes_.size(); ++k) {
            if (activeNodes_[k].name == name) {
                return static_cast<int>(k);
            }
        }
        return std::nullopt;
    }

    /// What the converged solve says about each reopen candidate: it reopens
    /// if it flows (off its shut-in cap) on the real tubing curve -- one that
    /// only crosses on the flattened curve would be stopped again straight
    /// away, so it stays stopped. \p q is its own (pre-efficiency) rate, oil /
    /// water / gas, production positive.
    struct ReopenOutcome
    {
        std::string name;
        bool reopens = false;
        bool at_shutin = false;       // settled on its cap: no flow at this node pressure
        bool on_real_curve = true;    // false: crosses only on the flattened curve
        std::array<Scalar, NP> q{};
        Scalar bhp = 0;
        Scalar thp = 0;
    };
    std::vector<ReopenOutcome> reopenOutcomes(const Result<Scalar>& result) const
    {
        std::vector<ReopenOutcome> out;
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            const auto& well = wells_[w];
            if (!well.reopen_candidate) {
                continue;
            }
            ReopenOutcome o;
            o.name = well.name;
            o.q = result.well_phase_rates[w];
            o.bhp = result.well_bhp[w];
            o.thp = result.node_pressure[well.node];
            const bool flows = std::any_of(o.q.begin(), o.q.end(),
                                           [](const Scalar r) { return r > Scalar{0}; });
            o.at_shutin = !flows || o.bhp >= well.bhp_shutin - Scalar{1.0e-3} * unit::barsa;
            o.on_real_curve = !well.ipr_slope_limit.has_value()
                || slopeLimitedBhp(well, o.thp, o.q).limit == detail::SlopeLimit::Unflattened;
            o.reopens = !o.at_shutin && o.on_real_curve;
            out.push_back(std::move(o));
        }
        return out;
    }

    /// Populate wells_/activeNodes_ from an already-balanced, already-flattened
    /// group tree (ProdGroupTreeBalancer::extractFlatNetworkInput()'s output),
    /// resolving every name into the indices this class actually needs. Must
    /// be called after the network topology (addNode()/setTerminalPressure())
    /// is already in place -- \p wellNetworkData's node indices refer to it --
    /// and before finalize().
    ///
    /// Each FlatActiveNode becomes exactly one of:
    ///  - type == Well, !networkThp: a Pinned Well, fixed_q inverted from its
    ///    own target via its own mode/resvCoeff (bhpFromTarget) -- except a
    ///    target <= 0 (stopped, or not yet meaningful before Part 1b), which
    ///    is fixed_q = 0 directly: bhpFromTarget would only zero the single
    ///    projected mode, not actually stop the well on every phase.
    ///  - type == Well, networkThp: a Thp Well -- no fixed_q, its bhp is a
    ///    genuine unknown (residual() adds its row automatically, keyed by
    ///    kind, not by anything this function does).
    ///  - type == Group: an ActiveNode, own_wells built fresh from ownWells
    ///    (these never have their own FlatActiveNode entry -- see
    ///    FlatWellShare's own doc comment) via wellNetworkData, and
    ///    active_children/member_wells resolved from activeChildren by
    ///    looking up the referenced entry's own type.
    /// Memoized by name so a FlatNetworkInput's actual ordering (children can
    /// precede or follow the parent that references them) never matters.
    void populateFromFlatNetwork(const ProdGroupTreeBalancer::FlatNetworkInput<Scalar>& flat,
                                 const std::unordered_map<std::string, WellNetworkData>& wellNetworkData)
    {
        using FlatNode = ProdGroupTreeBalancer::FlatActiveNode<Scalar>;
        std::unordered_map<std::string, const FlatNode*> byName;
        for (const auto& e : flat) {
            byName[e.name] = &e;
        }
        std::unordered_map<std::string, int> wellIdx, activeIdx;

        // The fields every well takes from wellNetworkData regardless of kind.
        auto baseWell = [&](const std::string& name) {
            const auto& wd = wellNetworkData.at(name);
            Well well;
            well.name = name;
            well.node = wd.node;
            well.efficiency = wd.efficiency;
            well.vfp_table = wd.vfp_table;
            well.alq = wd.alq;
            well.vfp_dp = wd.vfp_dp;
            well.ipr_a = wd.ipr_a;
            well.ipr_b = wd.ipr_b;
            well.explicit_fractions = wd.explicit_fractions;
            well.reference_q = wd.reference_q;
            well.start_bhp = wd.bhp;
            well.network_thp = wd.network_thp;
            if (wd.phase_share.has_value()) {
                applyPhaseShare(well, *wd.phase_share);
            }
            applyExplicitLookup(well, wd.explicit_lookup);
            return well;
        };

        // A GSATPROD satellite group (FlatActiveNode::satelliteRates set):
        // no IPR/VFP/network-node data at all -- it is not a real well, so
        // it is never in wellNetworkData -- just a fixed three-phase rate,
        // pinned exactly like an ordinary Pinned well's fixed_q, but with
        // node left at 0 (the terminal): a satellite has no network-topology
        // role, only a group-tree bookkeeping one, and node 0 is never
        // matched by residual()'s node-flow loop (i <- 1..numNodes()), so
        // this well is correctly invisible to every physical node-pressure
        // equation while still counting toward whichever ancestor's
        // activeNodeTotal() references it via member_wells.
        auto ensureSatellite = [&](const std::string& name) -> int {
            if (const auto it = wellIdx.find(name); it != wellIdx.end()) {
                return it->second;
            }
            const auto& src = *byName.at(name);
            Well well;
            well.name = name;
            well.kind = WellKind::Pinned;
            well.fixed_q = *src.satelliteRates;
            const int idx = addWell(std::move(well));
            wellIdx[name] = idx;
            return idx;
        };

        std::function<int(const std::string&)> ensureWell;
        std::function<int(const std::string&)> ensureActive;

        ensureWell = [&](const std::string& name) -> int {
            if (const auto it = wellIdx.find(name); it != wellIdx.end()) {
                return it->second;
            }
            const auto& src = *byName.at(name);
            Well well = baseWell(name);
            // A well with no usable IPR right now (WellNetworkData::has_ipr) --
            // typically stopped, not shut: still part of the system, but with
            // nothing to tie a THP row or a positive target to -- is pinned at
            // zero regardless of what the balancer's own mode/target say,
            // exactly like a genuine full stop below.
            const bool has_ipr = wellNetworkData.at(name).has_ipr;
            if (src.networkThp && has_ipr) {
                well.kind = WellKind::Thp;
                well.ipr_slope_limit = iprSlopeLimit(well);
            } else {
                well.kind = WellKind::Pinned;
                if (has_ipr && src.target > Scalar{0}) {
                    if (src.wellRates.has_value()) {
                        // The balancer's rates: the well's own, scaled to its
                        // limit. Not inverted through the IPR, whose phase
                        // split is extrapolated far from its anchor when the
                        // limit is on a minor phase (liquid of a gas well).
                        for (int p = 0; p < NP; ++p) {
                            well.fixed_q[p] = std::max((*src.wellRates)[p], Scalar{0});
                        }
                    } else {
                        const auto weights = phaseWeights(src.mode, src.resvCoeff);
                        const Scalar bhp = bhpFromTarget(well, weights, src.target);
                        for (int p = 0; p < NP; ++p) {
                            well.fixed_q[p] = well.ipr_a[p] + well.ipr_b[p] * bhp;
                        }
                    }
                }
                // !has_ipr, or target <= 0: stopped (or not yet meaningful) --
                // well.fixed_q stays value-initialized zero, a genuine full stop.
            }
            const int idx = addWell(std::move(well));
            wellIdx[name] = idx;
            return idx;
        };

        ensureActive = [&](const std::string& name) -> int {
            if (const auto it = activeIdx.find(name); it != activeIdx.end()) {
                return it->second;
            }
            const auto& src = *byName.at(name);
            ActiveNode a;
            a.name = src.name;
            a.mode = src.mode;
            a.target = src.target;
            a.resv_coeff = src.resvCoeff;
            const int idx = addActiveNode(std::move(a));
            activeIdx[name] = idx;   // register before recursing

            for (const auto& w : src.ownWells) {
                Well well = baseWell(w.name);
                well.target_efficiency = w.efficiency;
                if (wellNetworkData.at(w.name).has_ipr) {
                    well.kind = WellKind::Group;
                    well.active_node = idx;
                    well.guide_rate = w.guideRate;
                    const int wIdx = addWell(std::move(well));
                    activeNodes_[idx].own_wells.push_back(wIdx);
                } else {
                    // No usable IPR (typically stopped, not shut -- see
                    // WellNetworkData::has_ipr): nothing to tie this node's
                    // lambda to for this well, so it is pinned at zero and
                    // counted as a fixed (zero) contribution instead, the same
                    // as any other member_wells entry -- not left in own_wells,
                    // where finalize() would otherwise wrongly see a real
                    // lambda-tied well and keep a row with nothing to adjust
                    // if this turns out to be the node's only "own" well.
                    well.kind = WellKind::Pinned;
                    const Scalar efficiency = w.efficiency;
                    const int wIdx = addWell(std::move(well));
                    activeNodes_[idx].member_wells.emplace_back(wIdx, efficiency);
                }
            }
            for (const auto& child : src.activeChildren) {
                const auto& childSrc = *byName.at(child.name);
                if (childSrc.satelliteRates.has_value()) {
                    const int wIdx = ensureSatellite(child.name);
                    activeNodes_[idx].member_wells.emplace_back(wIdx, child.efficiency);
                } else if (childSrc.type == ProdNodeType::Well) {
                    const int wIdx = ensureWell(child.name);
                    activeNodes_[idx].member_wells.emplace_back(wIdx, child.efficiency);
                } else {
                    const int aIdx = ensureActive(child.name);
                    activeNodes_[idx].active_children.emplace_back(aIdx, child.efficiency);
                }
            }
            return idx;
        };

        for (const auto& e : flat) {
            if (e.satelliteRates.has_value()) {
                ensureSatellite(e.name);
            } else if (e.type == ProdNodeType::Well) {
                ensureWell(e.name);
            } else {
                ensureActive(e.name);
            }
        }
    }

    void finalize()
    {
        // Wells that switch between their branches (setWellSwitching()): a
        // switchable Group or Pinned well with a THP row needs what a Thp
        // well has for it.
        const std::size_t nw = wells_.size();
        switchable_.assign(nw, false);
        on_group_.assign(nw, false);
        on_own_.assign(nw, false);
        has_thp_branch_.assign(nw, false);
        has_group_branch_.assign(nw, false);
        own_bound_.assign(nw, std::nullopt);
        other_bound_q_.assign(nw, std::array<Scalar, NP>{});
        thp_bound_bhp_.assign(nw, Scalar{0});
        for (int w = 0; w < numWells(); ++w) {
            auto& well = wells_[w];
            on_group_[w] = well.kind == WellKind::Group;
            has_thp_branch_[w] = well.kind == WellKind::Thp;
            if (!well_switching_ || well.reopen_candidate) {
                continue;
            }
            // A Pinned well switches only while it flows and is a real well
            // (not a satellite group, node 0) with its own limits.
            const auto own = ownBound(well);
            if (well.kind == WellKind::Pinned
                && (well.node <= 0 || !flows(well.fixed_q) || !own.has_value())) {
                continue;
            }
            const bool has_thp = well.kind == WellKind::Thp
                || (well.network_thp && well.node > 0 && well.vfp_table != NoTable && falls(well));
            const bool has_group = well.kind == WellKind::Group
                || (well.group_node >= 0 && well.group_guide_rate > Scalar{0});
            const int branches = int{has_thp} + int{has_group} + int{own.has_value()};
            if (branches < 2) {
                continue;
            }
            switchable_[w] = true;
            has_thp_branch_[w] = has_thp;
            has_group_branch_[w] = has_group;
            own_bound_[w] = own;
            on_own_[w] = well.kind == WellKind::Pinned;
            if (has_thp && well.kind != WellKind::Thp) {
                well.ipr_slope_limit = iprSlopeLimit(well);
            }
        }

        lambda_slot_.assign(activeNodes_.size(), -1);
        num_lambdas_ = 0;
        for (std::size_t k = 0; k < activeNodes_.size(); ++k) {
            bool switchable_member = false;
            for (const auto& [w, eff] : activeNodes_[k].member_wells) {
                switchable_member = switchable_member
                    || (has_group_branch_[w] && wells_[w].group_node == static_cast<int>(k));
            }
            if (!activeNodes_[k].own_wells.empty() || switchable_member) {
                lambda_slot_[k] = num_lambdas_++;
            }
        }
        thp_capped_.assign(wells_.size(), false);
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].kind == WellKind::Thp || switchable_[w]) {
                wells_[w].bhp_shutin = shutInBhp(wells_[w]);
            }
        }

        // Each Active node's wells that can be on its group share, with
        // their efficiency in its sum and their guide rate, and the slope of
        // its clamped row (groupPiece()).
        group_members_.assign(activeNodes_.size(), {});
        clamp_slope_.assign(activeNodes_.size(), Scalar{0});
        lambda_sat_.assign(activeNodes_.size(), std::numeric_limits<Scalar>::max());
        group_piece_.assign(activeNodes_.size(), GroupPiece::Sum);
        for (int k = 0; k < numActiveNodes(); ++k) {
            const auto& a = activeNodes_[k];
            for (const int w : a.own_wells) {
                group_members_[k].push_back({w, targetEfficiency(w)});
            }
            for (const auto& [w, eff] : a.member_wells) {
                if (has_group_branch_[w] && wells_[w].group_node == k) {
                    group_members_[k].push_back({w, eff});
                }
            }
            Scalar sum = 0;
            for (const auto& [w, eff] : group_members_[k]) {
                sum += eff * groupGuideRate(w);
            }
            clamp_slope_[k] = sum / ((a.target > Scalar{0}) ? a.target : Scalar{1});
        }

        // Topology and column lookups, so residual() and jacobian() need not
        // search for them on every call.
        wells_at_.assign(nodes_.size(), {});
        children_.assign(nodes_.size(), {});
        // A bhp unknown per Thp well, then per Group well (its row ties it to
        // its node's lambda: groupWellResidualRow()).
        bhp_col_.assign(wells_.size(), -1);
        num_bhp_ = 0;
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].node > 0) {
                wells_at_[wells_[w].node].push_back(w);
            }
            if (wells_[w].kind == WellKind::Thp) {
                bhp_col_[w] = numNodes() + numActiveLambdas() + num_bhp_++;
            }
        }
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].kind == WellKind::Group) {
                bhp_col_[w] = numNodes() + numActiveLambdas() + num_bhp_++;
            }
        }
        // And per switchable Pinned well (setWellSwitching()).
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].kind == WellKind::Pinned && switchable_[w]) {
                bhp_col_[w] = numNodes() + numActiveLambdas() + num_bhp_++;
            }
        }
        for (std::size_t c = 1; c < nodes_.size(); ++c) {
            if (nodes_[c].parent > 0) {
                children_[nodes_[c].parent].push_back(static_cast<int>(c));
            }
        }

        // Nodes without fallback fractions (with setNodeFallbackFromWells():
        // every node): those of their wells' reference rates, mixed as the
        // node would carry them, where these have flow.
        std::vector<std::array<Scalar, NP>> reference(wells_.size());
        for (int w = 0; w < numWells(); ++w) {
            reference[w] = wells_[w].reference_q;
        }
        const auto mixed = nodeFlowsFromWellRates(reference);
        for (int i = 1; i <= numNodes(); ++i) {
            const bool stored = node_explicit_fractions_[i].has_value() && !node_fallback_from_wells_;
            if (stored || !hasTable(nodes_[i])) {
                continue;
            }
            const auto& table = props_->getTable(nodes_[i].vfp_table);
            const auto& q = mixed[i];
            if (detail::getFlo(table, q[kWater], q[kOil], q[kGas]) > Scalar{0}) {
                // getWFR()/getGFR() take opm's production-negative rates.
                node_explicit_fractions_[i] = std::array<Scalar, 2>{
                    detail::getWFR(table, -q[kWater], -q[kOil], -q[kGas]),
                    detail::getGFR(table, -q[kWater], -q[kOil], -q[kGas])};
            }
        }
        buildRateDerivatives();
    }

    /// Assemble jacobian() from the table derivatives instead of letting
    /// solve() difference residual(). See jacobian().
    void setAnalyticJacobian(const bool on) { analytic_jacobian_ = on; }

    /// Look up node \p node's branch table flattened so that its pressure
    /// never falls with flow (slope limit 0), or the table as it is.
    void setNodeFlattening(const int node, const bool on) { node_flattened_[node] = on; }

    /// setNodeFlattening() for every node with a table and no fixed pressure.
    /// A branch table on its falling low-flow branch makes the network
    /// non-monotone (more than one solution); flattened, it is not.
    void setBranchFlattening(const bool on)
    {
        for (int i = 1; i <= numNodes(); ++i) {
            node_flattened_[i] = on && hasTable(nodes_[i]) && !fixed_pressure_[i].has_value();
        }
    }

    /// The flattened nodes whose lookup at \p result's converged flows and
    /// pressures is not on the real table: there the solution is one of the
    /// flattened network, not of the real one.
    std::vector<int> flattenedNodes(const Result<Scalar>& result) const
    {
        std::vector<int> out;
        const auto flows = nodeFlowsFromWellRates(result.well_phase_rates);
        for (int i = 1; i <= numNodes(); ++i) {
            if (!node_flattened_[i]) {
                continue;
            }
            const auto& q = flows[i];
            const auto f = nodeFractions(i);
            const auto limited = props_->bhp_with_slope_limit(nodes_[i].vfp_table, -q[kWater], -q[kOil],
                                                              -q[kGas], result.node_pressure[nodes_[i].parent],
                                                              node_alq_[i], f.wfr, f.gfr, f.fixed, f.blend,
                                                              Scalar{0}, flattening_);
            if (limited.limit != detail::SlopeLimit::Unflattened) {
                out.push_back(i);
            }
        }
        return out;
    }

    /// Start every Thp well at its bhp in \p result (a converged solve of
    /// this system).
    void setStartFromResult(const Result<Scalar>& result)
    {
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            if (wells_[w].kind == WellKind::Thp) {
                wells_[w].start_bhp = result.well_bhp[w];
            }
        }
    }

    const Node& node(const int i) const { return nodes_[i]; }

    /// Thp well \p w's own state at node pressure \p p: the root of its row
    /// on the slope-limited tubing curve (unique: the row rises with bhp),
    /// or its shut-in cap, rates zero, where it cannot lift at \p p. Its
    /// bhp and its rates ([oil, water, gas], production positive).
    std::pair<Scalar, std::array<Scalar, NP>> thpWellAtNodePressure(const int w, const Scalar p) const
    {
        return operatingPointAtThp(wells_[w], p);
    }

    /// What well \p w's tubing can lift with its THP at \p p (its node's
    /// pressure): its operating point on its IPR and its tubing curve, as
    /// thpWellAtNodePressure() finds it for a Thp well, for a well of any kind
    /// (a Group or Pinned well gets the shut-in bhp and the slope limit a Thp
    /// well gets in finalize() and populateFromFlatNetwork()). A point found
    /// only on the flattened curve (on_real_curve false) is not one the well
    /// can operate at: it cannot lift at \p p. nullopt for a well without a
    /// table or without an IPR whose FLO falls with bhp.
    struct WellCapacity
    {
        Scalar bhp = 0;
        std::array<Scalar, NP> q{};   // production positive, [oil, water, gas]
        bool on_real_curve = true;
    };
    std::optional<WellCapacity> capacityAtNodePressure(const int w, const Scalar p) const
    {
        Well well = wells_[w];
        if (well.vfp_table == NoTable) {
            return std::nullopt;
        }
        const auto& table = props_->getTable(well.vfp_table);
        if (!(detail::getFlo(table, well.ipr_b[kWater], well.ipr_b[kOil], well.ipr_b[kGas]) < Scalar{0})) {
            return std::nullopt;
        }
        if (well.kind != WellKind::Thp) {
            well.bhp_shutin = shutInBhp(well);
            well.ipr_slope_limit = iprSlopeLimit(well);
        }
        WellCapacity out;
        std::tie(out.bhp, out.q) = operatingPointAtThp(well, p);
        out.on_real_curve = !well.ipr_slope_limit.has_value()
            || slopeLimitedBhp(well, p, out.q).limit == detail::SlopeLimit::Unflattened;
        return out;
    }

    /// One way a solution contradicts the categorization it was solved with
    /// (which well is on which branch of min(g*lambda, THP capacity, own
    /// limit), which group is Active). value and bound are what was compared:
    /// rates in SI, measured in mode (FLO for CMODE_UNDEFINED), or bhp for
    /// mode BHP.
    struct CategorizationIssue
    {
        enum class Kind
        {
            NegativeLambda,      // an Active group's lambda < 0; value: its own wells' total, bound 0
            GroupOverCapacity,   // a group-controlled well allocated more than its tubing lifts at its node pressure
            OverLimit,           // a well above one of its own limits (a rate, or a bhp below its BHP limit)
            ThpOverShare,        // a THP well above its guide-rate share (guide rate * lambda) of its Active group
            PinnedOverCapacity,  // a fixed-rate well above what its tubing lifts at its node pressure (in FLO)
            ActiveOverTarget,    // an Active group without a row (no lever) whose members exceed its target
            ActiveCannotMeet,    // an Active group whose members cannot reach its target at their bounds
        };
        Kind kind{Kind::NegativeLambda};
        std::string name;
        Scalar value = 0;
        Scalar bound = 0;
        ::Opm::Well::ProducerCMode mode{::Opm::Well::ProducerCMode::CMODE_UNDEFINED};
    };

    /// Tolerances of checkCategorization(): a quantity exceeds its bound if it
    /// does by more than rel * bound + abs (rates, SI) or by more than
    /// pressure (bhp).
    struct CategorizationTolerance
    {
        Scalar rel = Scalar{0.02};
        Scalar abs = Scalar{1.0e-5};               // m3/s, about 0.9 m3/day
        Scalar pressure = Scalar{0.1} * unit::barsa;
    };

    /// Check \p result (a solve of this system, converged or its best
    /// iterate) against the categorization it was solved with: the per-well
    /// structure s_w = min(g_w * lambda, c_w(p), l_w) with each well's branch
    /// fixed, and each Active group's sum equal to its target. \p limits holds
    /// the wells' own limits by name (wells without an entry are not checked
    /// against limits); \p guideRate gives a THP well's guide rate in an
    /// Active group's mode, nullopt if it has none or is not available for
    /// group control.
    std::vector<CategorizationIssue>
    checkCategorization(const Result<Scalar>& result,
                        const std::unordered_map<std::string, IndividualLimits>& limits,
                        const std::function<std::optional<Scalar>(const std::string&,
                                                                  ::Opm::Well::ProducerCMode)>& guideRate,
                        const CategorizationTolerance& tol = {}) const
    {
        std::vector<CategorizationIssue> out;
        addLimitIssues(result, limits, tol, out);
        addPinnedCapacityIssues(result, tol, out);
        for (int k = 0; k < numActiveNodes(); ++k) {
            addActiveNodeIssues(k, result, limits, guideRate, tol, out);
        }
        return out;
    }

    /// What a solution allocates to one Active node's group share: its
    /// lambda and the own (pre-efficiency) rate in the node's mode of each
    /// well on the share. That rate is the group target under which the
    /// well's own solve lands where the network put it. The node's own
    /// (group-controlled) wells are in \c wells, at guide_rate * lambda or,
    /// switched to their THP row (setWellSwitching()), at their THP rate;
    /// the Thp and Pinned wells (individually controlled) the solution
    /// switched onto the share are in \c individual_wells_on_share, at
    /// guide_rate * lambda.
    struct GroupAllocation
    {
        std::string name;   // the Active node
        ::Opm::Well::ProducerCMode mode{::Opm::Well::ProducerCMode::CMODE_UNDEFINED};
        std::optional<Scalar> lambda;   // nullopt: no well on the share with a positive guide rate
        std::vector<std::pair<std::string, Scalar>> wells;   // (name, rate in mode), SI
        std::vector<std::pair<std::string, Scalar>> individual_wells_on_share;   // as wells
    };

    /// The allocation at \p result of every Active node with wells of its
    /// own or with individually controlled wells on its share.
    std::vector<GroupAllocation> groupAllocations(const Result<Scalar>& result) const
    {
        std::vector<GroupAllocation> out;
        for (int k = 0; k < numActiveNodes(); ++k) {
            const auto& a = activeNodes_[k];
            const auto weights = phaseWeights(a.mode, a.resv_coeff);
            GroupAllocation alloc{a.name, a.mode, lambdaFromRates(k, result.well_phase_rates),
                                  {}, {}};
            for (const int w : a.own_wells) {
                alloc.wells.emplace_back(wells_[w].name, projectOnMode(result.well_phase_rates[w], weights));
            }
            for (const auto& [w, eff] : group_members_[k]) {
                if (wells_[w].kind != WellKind::Group && on_group_[w]) {
                    const Scalar rate = projectOnMode(result.well_phase_rates[w], weights);
                    alloc.individual_wells_on_share.emplace_back(wells_[w].name, rate);
                }
            }
            if (!alloc.wells.empty() || !alloc.individual_wells_on_share.empty()) {
                out.push_back(std::move(alloc));
            }
        }
        return out;
    }

    /// The production control each switchable well's branch at the end of a
    /// solve stands for (setWellSwitching()), to be committed: on its group
    /// share GRUP (its target from groupAllocations()), on its THP row THP
    /// (capped too), on its own limits the limit that attains their bound
    /// (ownBound()).
    std::vector<std::pair<std::string, ::Opm::Well::ProducerCMode>> switchedControls() const
    {
        using CMode = ::Opm::Well::ProducerCMode;
        std::vector<std::pair<std::string, CMode>> out;
        for (int w = 0; w < numWells(); ++w) {
            if (!switchable_[w]) {
                continue;
            }
            const CMode mode = on_group_[w] ? CMode::GRUP
                : (on_own_[w] ? own_bound_[w]->mode : CMode::THP);
            out.emplace_back(wells_[w].name, mode);
        }
        return out;
    }

private:
    static bool exceeds(const Scalar value, const Scalar bound, const CategorizationTolerance& tol)
    {
        return value > bound + tol.rel * std::abs(bound) + tol.abs;
    }

    static bool flows(const std::array<Scalar, NP>& q)
    {
        return std::any_of(q.begin(), q.end(), [](const Scalar v) { return v > Scalar{0}; });
    }

    /// Wells above one of their own limits (checkCategorization()).
    void addLimitIssues(const Result<Scalar>& result,
                        const std::unordered_map<std::string, IndividualLimits>& limits,
                        const CategorizationTolerance& tol,
                        std::vector<CategorizationIssue>& out) const
    {
        using Issue = CategorizationIssue;
        for (int w = 0; w < numWells(); ++w) {
            const auto it = limits.find(wells_[w].name);
            const auto& q = result.well_phase_rates[w];
            if (it == limits.end() || !flows(q)) {
                continue;
            }
            for (const auto& [mode, limit] : it->second.rates) {
                const Scalar v = projectOnMode(q, phaseWeights(mode, it->second.resv_coeff));
                if (exceeds(v, limit, tol)) {
                    out.push_back({Issue::Kind::OverLimit, wells_[w].name, v, limit, mode});
                }
            }
            // A Pinned well's bhp is not part of the solve, unless it switches.
            if (it->second.bhp.has_value() && hasBhp(w)
                && result.well_bhp[w] < *it->second.bhp - tol.pressure) {
                out.push_back({Issue::Kind::OverLimit, wells_[w].name, result.well_bhp[w], *it->second.bhp,
                               ::Opm::Well::ProducerCMode::BHP});
            }
        }
    }

    /// Fixed-rate wells above what their tubing lifts at their node's
    /// pressure, compared in the table's FLO (checkCategorization()).
    void addPinnedCapacityIssues(const Result<Scalar>& result,
                                 const CategorizationTolerance& tol,
                                 std::vector<CategorizationIssue>& out) const
    {
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            // Its rate as solved: fixed_q, or its IPR's where it switches.
            const auto& q = result.well_phase_rates[w];
            if (well.kind != WellKind::Pinned || well.node <= 0 || well.vfp_table == NoTable
                || !flows(q)) {
                continue;
            }
            const auto cap = capacityAtNodePressure(w, result.node_pressure[well.node]);
            if (!cap.has_value()) {
                continue;
            }
            const auto& table = props_->getTable(well.vfp_table);
            const auto flo = [&table](const std::array<Scalar, NP>& r) {
                return detail::getFlo(table, r[kWater], r[kOil], r[kGas]);
            };
            const Scalar bound = cap->on_real_curve ? flo(cap->q) : Scalar{0};
            if (exceeds(flo(q), bound, tol)) {
                out.push_back({CategorizationIssue::Kind::PinnedOverCapacity, well.name, flo(q),
                               bound, ::Opm::Well::ProducerCMode::CMODE_UNDEFINED});
            }
        }
    }

    /// Active node \p k: its lambda's sign, its group-controlled wells against
    /// their capacity, its THP wells against their share, and whether its
    /// members can meet its target (checkCategorization()).
    void addActiveNodeIssues(const int k,
                             const Result<Scalar>& result,
                             const std::unordered_map<std::string, IndividualLimits>& limits,
                             const std::function<std::optional<Scalar>(const std::string&,
                                                                       ::Opm::Well::ProducerCMode)>& guideRate,
                             const CategorizationTolerance& tol,
                             std::vector<CategorizationIssue>& out) const
    {
        using Issue = CategorizationIssue;
        const auto& q = result.well_phase_rates;
        const auto& a = activeNodes_[k];
        const auto weights = phaseWeights(a.mode, a.resv_coeff);
        const auto lambda = lambdaFromRates(k, q);

        if (lambda.has_value() && *lambda < Scalar{0}) {
            Scalar own = 0;
            for (const int w : a.own_wells) {
                own += targetEfficiency(w) * projectOnMode(q[w], weights);
            }
            out.push_back({Issue::Kind::NegativeLambda, a.name, own, Scalar{0}, a.mode});
        }

        // What the members can reach: own wells at the least of their
        // capacity and their own limits (measured in this group's mode along
        // their composition), the others as solved.
        Scalar attainable = 0;
        bool bounded = true;
        for (const int w : a.own_wells) {
            const Scalar v = projectOnMode(q[w], weights);
            std::optional<Scalar> bound;
            if (const auto cap = capacityAtNodePressure(w, result.node_pressure[wells_[w].node])) {
                bound = cap->on_real_curve ? std::max(projectOnMode(cap->q, weights), Scalar{0}) : Scalar{0};
                if (v > Scalar{0} && exceeds(v, *bound, tol)) {
                    out.push_back({Issue::Kind::GroupOverCapacity, wells_[w].name, v, *bound, a.mode});
                }
            }
            if (const auto it = limits.find(wells_[w].name); it != limits.end()) {
                if (const auto lim = limitInMode(wells_[w], it->second, weights, q[w])) {
                    bound = bound.has_value() ? std::min(*bound, *lim) : *lim;
                }
            }
            if (!bound.has_value()) {
                bounded = false;
                continue;
            }
            attainable += targetEfficiency(w) * std::max(*bound, Scalar{0});
        }
        for (const auto& [w, eff] : a.member_wells) {
            const Scalar v = projectOnMode(q[w], weights);
            attainable += eff * v;
            if (wells_[w].kind != WellKind::Thp || !lambda.has_value() || !(v > Scalar{0})) {
                continue;
            }
            if (const auto g = guideRate(wells_[w].name, a.mode); g.has_value() && *g > Scalar{0}) {
                const Scalar share = *g * *lambda;
                if (exceeds(v, std::max(share, Scalar{0}), tol)) {
                    out.push_back({Issue::Kind::ThpOverShare, wells_[w].name, v, share, a.mode});
                }
            }
        }
        for (const auto& [child, eff] : a.active_children) {
            attainable += eff * activeNodeTotalFromRates(child, q, weights);
        }
        if (bounded && exceeds(a.target, attainable, tol)) {
            out.push_back({Issue::Kind::ActiveCannotMeet, a.name, attainable, a.target, a.mode});
        }
        if (a.own_wells.empty()) {
            const Scalar total = activeNodeTotalFromRates(k, q, weights);
            if (exceeds(total, a.target, tol)) {
                out.push_back({Issue::Kind::ActiveOverTarget, a.name, total, a.target, a.mode});
            }
        }
    }

    /// Active node \p k's lambda at the well rates \p q, from its own wells
    /// (each is at guide_rate * lambda in the node's mode); nullopt without
    /// own wells.
    std::optional<Scalar> lambdaFromRates(const int k, const std::vector<std::array<Scalar, NP>>& q) const
    {
        const auto& a = activeNodes_[k];
        const auto weights = phaseWeights(a.mode, a.resv_coeff);
        for (const auto& [w, eff] : group_members_[k]) {
            if (on_group_[w] && groupGuideRate(w) > Scalar{0}) {
                return projectOnMode(q[w], weights) / groupGuideRate(w);
            }
        }
        return std::nullopt;
    }

    /// activeNodeTotal() at the well rates \p q instead of a state.
    Scalar activeNodeTotalFromRates(const int k,
                                    const std::vector<std::array<Scalar, NP>>& q,
                                    const std::array<Scalar, NP>& weights) const
    {
        const auto& a = activeNodes_[k];
        Scalar sum = 0;
        for (const int w : a.own_wells) {
            sum += targetEfficiency(w) * projectOnMode(q[w], weights);
        }
        for (const auto& [w, eff] : a.member_wells) {
            sum += eff * projectOnMode(q[w], weights);
        }
        for (const auto& [child, eff] : a.active_children) {
            sum += eff * activeNodeTotalFromRates(child, q, weights);
        }
        return sum;
    }

    /// The most \p well can produce within \p limits, measured with
    /// \p weights, along its composition (its IPR's, else that of \p q):
    /// each rate limit scaled to \p weights, and its IPR's rate at its BHP
    /// limit. nullopt if no limit bounds it.
    static std::optional<Scalar> limitInMode(const Well& well,
                                             const IndividualLimits& limits,
                                             const std::array<Scalar, NP>& weights,
                                             const std::array<Scalar, NP>& q)
    {
        std::array<Scalar, NP> c{};
        for (int p = 0; p < NP; ++p) {
            c[p] = -well.ipr_b[p];
        }
        if (!flows(c)) {
            c = q;
        }
        const Scalar per_unit = projectOnMode(c, weights);
        std::optional<Scalar> out;
        const auto bound = [&out](const Scalar v) { out = out.has_value() ? std::min(*out, v) : v; };
        if (per_unit > Scalar{0}) {
            for (const auto& [mode, limit] : limits.rates) {
                const Scalar measured = projectOnMode(c, phaseWeights(mode, limits.resv_coeff));
                if (measured > Scalar{0}) {
                    bound(limit * per_unit / measured);
                }
            }
        }
        if (limits.bhp.has_value() && flows(c) && well.kind != WellKind::Pinned) {
            std::array<Scalar, NP> at_limit{};
            for (int p = 0; p < NP; ++p) {
                at_limit[p] = well.ipr_a[p] + well.ipr_b[p] * *limits.bhp;
            }
            bound(std::max(projectOnMode(at_limit, weights), Scalar{0}));
        }
        return out;
    }

    /// \p well's operating point with its THP at \p p: the root of its row on
    /// the slope-limited tubing curve, or its shut-in cap, rates zero, where
    /// it cannot lift at \p p. Its bhp and its rates ([oil, water, gas],
    /// production positive). Uses well.bhp_shutin and well.ipr_slope_limit.
    std::pair<Scalar, std::array<Scalar, NP>> operatingPointAtThp(const Well& well, const Scalar p) const
    {
        const auto ratesAt = [&well](const Scalar bhp) {
            std::array<Scalar, NP> q{};
            for (int ph = 0; ph < NP; ++ph) { q[ph] = well.ipr_a[ph] + well.ipr_b[ph] * bhp; }
            return q;
        };
        const auto row = [&](const Scalar bhp) {
            return bhp - (slopeLimitedBhp(well, p, ratesAt(bhp)).evaluation.value - well.vfp_dp);
        };
        Scalar hi = well.bhp_shutin - Scalar{1e-3} * unit::barsa;
        if (row(hi) <= Scalar{0}) {
            return {well.bhp_shutin, std::array<Scalar, NP>{}};
        }
        Scalar lo = hi;
        Scalar step = unit::barsa;
        while (lo > unit::barsa && row(lo) > Scalar{0}) {
            hi = lo;
            lo = std::max(lo - step, Scalar{1} * unit::barsa);
            step *= 2;
        }
        for (int it = 0; it < 60; ++it) {
            const Scalar mid = Scalar{0.5} * (lo + hi);
            (row(mid) > Scalar{0} ? hi : lo) = mid;
        }
        const Scalar bhp = Scalar{0.5} * (lo + hi);
        auto q = ratesAt(bhp);
        for (auto& v : q) { v = std::max(v, Scalar{0}); }
        return {bhp, q};
    }

public:
    /// Whether node \p i can flow on its real branch table with the wells
    /// under it, at the upstream pressure of \p result (a converged solve).
    /// q(p): the flow the wells deliver into the node at node pressure p --
    /// every Thp well under it on its own row (thpWellAtNodePressure()), the
    /// other wells and the child nodes at their rates in \p result. g(p) =
    /// p - T(upstream, q(p)) on the node's real table. margin: the largest
    /// g over the pressures at which some Thp well under the node flows; a
    /// negative margin means no flowing state exists (a cliff at network
    /// level: the wells cannot keep the branch flowing). crossing: the
    /// lowest such p with g = 0 (the higher-flow crossing), if any.
    struct NodeMargin
    {
        bool tested = false;
        Scalar margin = 0;
        std::optional<Scalar> crossing;
        std::vector<int> thp_wells;
    };
    NodeMargin nodeMargin(const int i, const Result<Scalar>& result) const
    {
        NodeMargin out;
        if (!hasTable(nodes_[i]) || fixed_pressure_[i].has_value()) {
            return out;
        }
        const Scalar upstream = result.node_pressure[nodes_[i].parent];
        std::array<Scalar, NP> fixed{};
        for (const int w : wells_at_[i]) {
            if (wells_[w].kind == WellKind::Thp) {
                out.thp_wells.push_back(w);
                continue;
            }
            for (int ph = 0; ph < NP; ++ph) { fixed[ph] += wells_[w].efficiency * result.well_phase_rates[w][ph]; }
        }
        if (out.thp_wells.empty()) {
            return out;
        }
        const auto flows = nodeFlowsFromWellRates(result.well_phase_rates);
        for (const int c : children_[i]) {
            for (int ph = 0; ph < NP; ++ph) { fixed[ph] += nodes_[c].efficiency * flows[c][ph]; }
        }
        const auto deliver = [&](const Scalar p, bool& flowing) {
            auto q = fixed;
            flowing = false;
            for (const int w : out.thp_wells) {
                const auto qw = thpWellAtNodePressure(w, p).second;
                for (int ph = 0; ph < NP; ++ph) {
                    q[ph] += wells_[w].efficiency * qw[ph];
                    flowing = flowing || qw[ph] > Scalar{0};
                }
            }
            return q;
        };
        const auto g = [&](const Scalar p, bool& flowing) {
            const auto q = deliver(p, flowing);
            return p - tableBhp(nodes_[i].vfp_table, upstream, q, node_alq_[i], nodeFractions(i));
        };
        // The pressures at which some Thp well flows: from the upstream
        // pressure to where the last of them is capped.
        bool flowing = false;
        Scalar lo = upstream;
        Scalar hi = upstream + Scalar{10} * unit::barsa;
        g(hi, flowing);
        for (int k = 0; k < 8 && flowing; ++k) {
            hi += (hi - upstream);
            g(hi, flowing);
        }
        for (int it = 0; it < 40; ++it) {
            const Scalar mid = Scalar{0.5} * (lo + hi);
            g(mid, flowing);
            (flowing ? lo : hi) = mid;
        }
        const Scalar p_top = lo;
        g(upstream, flowing);
        if (!flowing) {
            out.tested = true;
            out.margin = -std::numeric_limits<Scalar>::max();
            return out;
        }
        constexpr int samples = 80;
        Scalar best = -std::numeric_limits<Scalar>::max();
        Scalar prev_p = upstream;
        Scalar prev_g = g(upstream, flowing);
        best = prev_g;
        for (int k = 1; k <= samples; ++k) {
            const Scalar p = upstream + (p_top - upstream) * k / samples;
            const Scalar gk = g(p, flowing);
            best = std::max(best, gk);
            if (!out.crossing.has_value() && prev_g < Scalar{0} && gk >= Scalar{0}) {
                Scalar a = prev_p;
                Scalar b = p;
                for (int it = 0; it < 50; ++it) {
                    const Scalar mid = Scalar{0.5} * (a + b);
                    (g(mid, flowing) < Scalar{0} ? a : b) = mid;
                }
                out.crossing = Scalar{0.5} * (a + b);
            } else if (!out.crossing.has_value() && k == 1 && prev_g >= Scalar{0}) {
                out.crossing = upstream;
            }
            prev_p = p;
            prev_g = gk;
        }
        out.tested = true;
        out.margin = best;
        return out;
    }

    /// Start Thp well \p w at \p bhp (see Well::start_bhp).
    void setWellStartBhp(const int w, const Scalar bhp) { wells_[w].start_bhp = bhp; }

    int numNodes() const { return static_cast<int>(nodes_.size()) - 1; }   // excludes the terminal
    int numActiveNodes() const { return static_cast<int>(activeNodes_.size()); }
    /// Active nodes that actually got a lambda unknown -- see finalize().
    int numActiveLambdas() const { return num_lambdas_; }
    int numWells() const override { return static_cast<int>(wells_.size()); }
    const std::vector<Well>& wells() const { return wells_; }
    const std::vector<ActiveNode>& activeNodes() const { return activeNodes_; }
    Scalar terminalPressure() const { return terminal_pressure_; }

    /// DEBUG: one member of an Active node's target sum, at given well rates.
    struct ActiveMemberReport
    {
        std::string name;
        // 'g' group-controlled well, 't' Thp well, 'p' pinned well, 'c' nested
        // Active node (q is then its subtree total, already efficiency-scaled).
        char kind = 'p';
        Scalar efficiency = 1;               // the member's weight in this node's sum
        Scalar guide_rate = 0;               // 'g' only
        std::array<Scalar, NP> q{};          // the well's own (pre-efficiency) rates
        Scalar mode_rate = 0;                // q projected on this node's mode
        int well = -1;                       // index into wells_ (not for 'c')
    };
    /// DEBUG: an Active node's target, its sum and its members at given well rates.
    struct ActiveNodeReport
    {
        std::string name;
        ::Opm::Well::ProducerCMode mode{::Opm::Well::ProducerCMode::CMODE_UNDEFINED};
        Scalar target = 0;
        Scalar total = 0;                    // the sum the target row compares with target
        Scalar own_total = 0;                // the part of total from own (lambda-tied) wells
        std::array<Scalar, NP> weights{};    // this node's mode, as phase weights
        bool has_row = false;                // false: dropped by finalize() (no own wells)
        std::vector<ActiveMemberReport> members;
    };

    /// DEBUG: every Active node's target against its sum at the well rates
    /// \p q (a solve result's well_phase_rates), with the members of the sum.
    std::vector<ActiveNodeReport> activeNodeReports(const std::vector<std::array<Scalar, NP>>& q) const
    {
        std::function<Scalar(int, const std::array<Scalar, NP>&)> total =
            [&](const int k, const std::array<Scalar, NP>& weights) {
                const auto& a = activeNodes_[k];
                Scalar sum = 0;
                for (const int w : a.own_wells) {
                    sum += targetEfficiency(w) * projectOnMode(q[w], weights);
                }
                for (const auto& [w, eff] : a.member_wells) {
                    sum += eff * projectOnMode(q[w], weights);
                }
                for (const auto& [child, eff] : a.active_children) {
                    sum += eff * total(child, weights);
                }
                return sum;
            };
        std::vector<ActiveNodeReport> out;
        for (int k = 0; k < numActiveNodes(); ++k) {
            const auto& a = activeNodes_[k];
            const auto weights = phaseWeights(a.mode, a.resv_coeff);
            ActiveNodeReport r;
            r.name = a.name;
            r.mode = a.mode;
            r.target = a.target;
            r.total = total(k, weights);
            r.has_row = k < static_cast<int>(lambda_slot_.size()) && lambda_slot_[k] >= 0;
            r.weights = weights;
            for (const int w : a.own_wells) {
                r.members.push_back({wells_[w].name, 'g', targetEfficiency(w), wells_[w].guide_rate, q[w],
                                     projectOnMode(q[w], weights), w});
                r.own_total += targetEfficiency(w) * projectOnMode(q[w], weights);
            }
            for (const auto& [w, eff] : a.member_wells) {
                r.members.push_back({wells_[w].name, wells_[w].kind == WellKind::Thp ? 't' : 'p', eff, Scalar{0},
                                     q[w], projectOnMode(q[w], weights), w});
            }
            for (const auto& [child, eff] : a.active_children) {
                r.members.push_back({activeNodes_[child].name, 'c', eff, Scalar{0}, {}, total(child, weights)});
            }
            out.push_back(std::move(r));
        }
        return out;
    }

    /// The steepest d(bhp)/d(FLO) \p well's tubing curve may have before
    /// bhp_with_slope_limit() flattens it -- the well's own IPR slope in that
    /// same sense, with a margin. Along the IPR, FLO = flo(ipr_a + ipr_b*bhp),
    /// and flo() is a selection/sum of the phase rates, so d(FLO)/d(bhp) is
    /// just flo(ipr_b) -- negative for a producer, hence a negative limit.
    ///
    /// The margin is relative rather than an absolute pressure-per-rate
    /// epsilon: a curve exactly parallel to the IPR admits no unique crossing
    /// either, and "within 5% of the IPR's own slope" scales with the well
    /// instead of needing to be tuned per deck -- and needs no unit
    /// conversion to get wrong. nullopt for a well whose own phase mix
    /// registers as no FLO at all on this table: nothing to limit against, so
    /// it keeps the unflattened curve.
    ///
    /// populateFromFlatNetwork() sets Well::ipr_slope_limit from this for
    /// every Thp well it builds; it is public so that a hand-built well (the
    /// tests) can be given the same limit the real path would compute.
    /// Give \p well one IPR in its table's FLO with fixed phase proportions:
    /// FLO = a_FLO + b_FLO * bhp (the per-phase coefficients combined as the
    /// table's FLO combines rates) and q_p = share[p] * FLO, with share the
    /// phase rates per unit of FLO. Its rates, its node's flow and its tubing
    /// lookups (Well::fractions) then all have one composition at every bhp,
    /// so the FLO-based slope limit keeps its row monotone, and all phases
    /// reach zero at one shut-in bhp. The price is that the composition does
    /// not change with the rate, as the well's own inflow can -- the outer
    /// rounds correct it from a new start point.
    void applyPhaseShare(Well& well, const std::array<Scalar, NP>& share) const
    {
        const auto& table = props_->getTable(well.vfp_table);
        const Scalar a_flo = detail::getFlo(table, well.ipr_a[kWater], well.ipr_a[kOil], well.ipr_a[kGas]);
        const Scalar b_flo = detail::getFlo(table, well.ipr_b[kWater], well.ipr_b[kOil], well.ipr_b[kGas]);
        for (int p = 0; p < NP; ++p) {
            well.ipr_a[p] = share[p] * a_flo;
            well.ipr_b[p] = share[p] * b_flo;
        }
        // getWFR()/getGFR() take opm's production-negative rates.
        well.fractions = std::array<Scalar, 2>{
            detail::getWFR(table, -share[kWater], -share[kOil], -share[kGas]),
            detail::getGFR(table, -share[kWater], -share[kOil], -share[kGas])};
    }

    /// The tubing lookup of a well whose own uses explicit fractions at every
    /// FLO (WellNetworkData::explicit_lookup == 2): explicit_fractions. Below
    /// the first FLO value only (== 1), the fixed fractions of its shares are
    /// kept: switching to the explicit ones at that FLO value would put a jump
    /// into the curve the network solve works on.
    static void applyExplicitLookup(Well& well, const int explicit_lookup)
    {
        if (explicit_lookup == 2) {
            well.fractions = well.explicit_fractions;
        }
    }

    /// Well \p well's IPR gives a FLO that falls with its bhp.
    bool falls(const Well& well) const
    {
        const auto& table = props_->getTable(well.vfp_table);
        return detail::getFlo(table, well.ipr_b[kWater], well.ipr_b[kOil], well.ipr_b[kGas]) < Scalar{0};
    }

    std::optional<Scalar> iprSlopeLimit(const Well& well) const
    {
        const auto& table = props_->getTable(well.vfp_table);
        const Scalar dflo_dbhp = detail::getFlo(table, well.ipr_b[kWater],
                                                well.ipr_b[kOil], well.ipr_b[kGas]);
        // Not falling with bhp: no producer IPR to limit against (an IPR
        // linearised at shut-in can have the wrong sign).
        if (!(dflo_dbhp < Scalar{0})) {
            return std::nullopt;
        }
        constexpr Scalar margin = Scalar{0.95};
        return margin / dflo_dbhp;
    }

    /// After a converged solve, the name of the Thp well whose converged
    /// operating point most needs correcting -- see Well::ipr_slope_limit for
    /// why: a well solved against the slope-limited curve converges cleanly
    /// even where its real tubing curve falls faster than its own IPR, a
    /// region it cannot actually operate in. Re-evaluating the lookup at the
    /// converged point says whether any flattening was needed there at all
    /// (detail::SlopeLimit::Unflattened means the real table was used as is,
    /// so the answer stands); anything else means this well's row needs to be
    /// pinned at zero and the whole tree rebalanced -- the caller's job, not
    /// this class's, which knows nothing of the balancer or WellState.
    ///
    /// Among the wells that did need flattening, the one whose flattened bhp
    /// departs furthest from what the real table says at the same point is
    /// returned (nullopt if there are none), matching the "stop the worst
    /// offender, one at a time" anti-oscillation choice. A Thp well with no
    /// slope limit set is never flagged -- there is nothing to diagnose
    /// against.
    std::optional<std::string> worstCliffViolation(const Result<Scalar>& result) const
    {
        std::optional<std::string> worst;
        Scalar worst_gap = Scalar{0};
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            const auto& well = wells_[w];
            if ((well.kind != WellKind::Thp && !switchable_[w]) || on_group_[w] || on_own_[w]
                || !well.ipr_slope_limit.has_value() || well.reopen_candidate) {
                continue;
            }
            const Scalar thp = result.node_pressure[well.node];
            const auto& q = result.well_phase_rates[w];
            const auto limited = slopeLimitedBhp(well, thp, q);
            if (limited.limit == detail::SlopeLimit::Unflattened) {
                continue;
            }
            const Scalar gap = std::abs(limited.evaluation.value
                                        - tableBhp(well.vfp_table, thp, q, well.alq,
                                                   wellFractions(well, q)));
            if (!worst.has_value() || gap > worst_gap) {
                worst_gap = gap;
                worst = well.name;
            }
        }
        return worst;
    }

    int size() const override { return numNodes() + numActiveLambdas() + num_bhp_; }

    Scalar columnScale(const int i) const override
    {
        // Node pressures and well bhps (everything but the middle
        // numActiveLambdas() entries) are bar-scale. A lambda is dimensionless
        // -- guideRate is rate-valued (GuideRate::get() falls back to raw
        // potentials, in the same units as a rate), so target/sum(guideRate)
        // is an O(1) ratio -- but this is the piece most likely to need
        // revisiting once this runs against a real deck's guide rates.
        const bool is_lambda = i >= numNodes() && i < numNodes() + numActiveLambdas();
        return is_lambda ? Scalar{1} : unit::barsa;
    }

    State start(const State& node_pressure_guess) const override
    {
        State x(size(), Scalar{0});
        const int n = numNodes();
        for (int i = 0; i < n; ++i) {
            x[i] = fixed_pressure_[i + 1].value_or(node_pressure_guess[i]);
        }
        for (int k = 0; k < numActiveNodes(); ++k) {
            if (lambda_slot_[k] < 0) {
                continue;   // dropped: see finalize()
            }
            const auto& a = activeNodes_[k];
            Scalar guide_sum = 0;
            for (const auto& [w, eff] : group_members_[k]) {
                guide_sum += eff * groupGuideRate(w);
            }
            x[lambdaIdx(k)] = (guide_sum > Scalar{0}) ? a.target / guide_sum : Scalar{0};
        }
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].kind == WellKind::Thp) {
                // A flowing well starts at its current bhp, a reopen candidate
                // where its trial IPR was taken (on the flowing side of a
                // tubing curve with a minimum). Without either: a candidate at
                // shut-in (rate 0); a flowing well at the node pressure guess,
                // as before (a low bhp, a high rate).
                const auto& well = wells_[w];
                x[bhpIdx(w)] = well.start_bhp > Scalar{0} ? std::min(well.start_bhp, well.bhp_shutin)
                    : (well.reopen_candidate ? well.bhp_shutin : node_pressure_guess[well.node - 1]);
            } else if (wells_[w].kind == WellKind::Group) {
                // On its own row (groupWellResidualRow()) from the start.
                x[bhpIdx(w)] = groupBhp(w, x);
            } else if (hasBhp(w)) {
                // A switchable Pinned well, on its own limits.
                x[bhpIdx(w)] = std::min(own_bound_[w]->bhp, wells_[w].bhp_shutin);
            }
        }
        return x;
    }

    /// Every phase of well w's own (pre-efficiency) rate, at state x.
    std::array<Scalar, NP> wellPhaseRatesOwn(const int w, const State& x) const
    {
        const auto& well = wells_[w];
        Scalar bhp{};
        switch (well.kind) {
        case WellKind::Pinned:
            if (!hasBhp(w)) {
                return well.fixed_q;
            }
            bhp = x[bhpIdx(w)];
            break;
        case WellKind::Group:
        case WellKind::Thp:
            bhp = x[bhpIdx(w)];
            break;
        }
        std::array<Scalar, NP> q{};
        for (int p = 0; p < NP; ++p) {
            q[p] = well.ipr_a[p] + well.ipr_b[p] * bhp;
        }
        return q;
    }

    /// Active node k's whole subtree (its own wells, plus every nested active
    /// child, recursively), projected onto `weights` -- which is *not*
    /// necessarily node k's own mode. It has to be given by the caller: a
    /// parent whose mode differs from a nested child's cannot use the child's
    /// target as a stand-in for "the child's contribution on the parent's
    /// mode" (a water target is not an oil rate, whatever its value), so it
    /// asks this same subtree for its own total projected onto the parent's
    /// weights instead. Only ever the same as node k's own target when the
    /// caller happens to ask with node k's own weights (i.e. this is node k's
    /// own row calling with its own mode).
    Scalar activeNodeTotal(const int k, const State& x, const std::array<Scalar, NP>& weights) const
    {
        const auto& a = activeNodes_[k];
        Scalar sum = 0;
        for (const int w : a.own_wells) {
            sum += targetEfficiency(w) * projectOnMode(wellPhaseRatesOwn(w, x), weights);
        }
        for (const auto& [w, eff] : a.member_wells) {
            sum += eff * projectOnMode(wellPhaseRatesOwn(w, x), weights);
        }
        for (const auto& [child, eff] : a.active_children) {
            sum += eff * activeNodeTotal(child, x, weights);   // same weights all the way down
        }
        return sum;
    }

    State residual(const State& x) const override
    {
        State r(size(), Scalar{0});
        const int n = numNodes();

        // Node rows, bottom-up: q at node i is its own wells' (efficiency-
        // scaled) rates plus its children's (efficiency-scaled) q, and the
        // node's pressure is what the tubing table says that q needs at the
        // upstream pressure -- or just the upstream pressure, node-to-node,
        // where there is no table.
        const auto q = nodeFlows(x);
        for (int i = 1; i <= n; ++i) {
            if (fixed_pressure_[i].has_value()) {
                r[pIdx(i)] = (x[pIdx(i)] - *fixed_pressure_[i]) / unit::barsa;
                continue;
            }
            const Scalar upstream = (nodes_[i].parent == 0) ? terminal_pressure_ : x[pIdx(nodes_[i].parent)];
            const Scalar computed = hasTable(nodes_[i]) ? nodeTableBhp(i, upstream, q[i]) : upstream;
            r[pIdx(i)] = (x[pIdx(i)] - computed) / unit::barsa;
        }

        // Active-node rows: own_wells (tied to this node's own lambda) +
        // member_wells + activeChildren's subtrees, all projected onto this
        // node's own mode -- see activeNodeTotal() for why a nested child's
        // contribution has to be computed that way rather than read off its
        // own target when the two modes differ.
        for (int k = 0; k < numActiveNodes(); ++k) {
            if (lambda_slot_[k] < 0) {
                continue;   // dropped: empty own_wells, nothing to adjust -- see finalize()
            }
            const auto& a = activeNodes_[k];
            switch (group_piece_[k]) {
            case GroupPiece::Saturated:
                r[lambdaIdx(k)] = clamp_slope_[k] * (x[lambdaIdx(k)] - lambda_sat_[k]);
                continue;
            case GroupPiece::Zero:
                r[lambdaIdx(k)] = clamp_slope_[k] * x[lambdaIdx(k)];
                continue;
            case GroupPiece::Sum:
                break;
            }
            const auto weights = phaseWeights(a.mode, a.resv_coeff);
            const Scalar sum = activeNodeTotal(k, x, weights);
            const Scalar scale = (a.target > Scalar{0}) ? a.target : Scalar{1};
            r[lambdaIdx(k)] = (sum - a.target) / scale;
        }

        // Well rows, by branch: group share (groupWellResidualRow()), own
        // limits (ownLimitResidualRow()), THP (thpWellResidualRow()).
        for (int w = 0; w < numWells(); ++w) {
            if (!hasBhp(w)) {
                continue;
            }
            r[bhpIdx(w)] = on_group_[w] ? groupWellResidualRow(w, x)
                : (on_own_[w] ? ownLimitResidualRow(w, x) : thpWellResidualRow(w, x));
        }
        return r;
    }

    /// A well on its own limits (setWellSwitching()): its bhp at the bound
    /// they put on it (ownBound()), a constant.
    Scalar ownLimitResidualRow(const int w, const State& x) const
    {
        return (x[bhpIdx(w)] - own_bound_[w]->bhp) / unit::barsa;
    }

    /// A Group well's bhp against the bhp at which its IPR gives its share
    /// of its Active node's target, guide_rate * lambda, measured in the
    /// node's mode (groupBhp()). Linear in the bhp and lambda: a Newton step
    /// keeps it satisfied once it is, and start() starts there, so the solve
    /// takes the steps it would take with the bhp eliminated.
    Scalar groupWellResidualRow(const int w, const State& x) const
    {
        return (x[bhpIdx(w)] - groupBhp(w, x)) / unit::barsa;
    }

    /// The bhp at which well \p w's IPR gives its share of its Active
    /// node's target, guide rate * lambda, in the node's mode
    /// (bhpFromTarget()): a Group well's own node, or the node a switchable
    /// Thp well follows on its group share.
    Scalar groupBhp(const int w, const State& x) const
    {
        const int k = groupNode(w);
        const auto& a = activeNodes_[k];
        return bhpFromTarget(wells_[w], phaseWeights(a.mode, a.resv_coeff), groupGuideRate(w) * x[lambdaIdx(k)]);
    }

    /// The Active node and the guide rate of well \p w on its group share.
    int groupNode(const int w) const
    {
        return wells_[w].kind == WellKind::Group ? wells_[w].active_node : wells_[w].group_node;
    }
    Scalar groupGuideRate(const int w) const
    {
        return wells_[w].kind == WellKind::Group ? wells_[w].guide_rate : wells_[w].group_guide_rate;
    }

    /// Which piece Active node \p k's row is on (setWellSwitching()):
    /// lambda = clamp(lambda_T, 0, lambda_sat), lambda_T meeting the target.
    ///  - Sum: (sum - target) / target, lambda meets the target;
    ///  - Saturated: s (lambda - lambda_sat): every well that can be on the
    ///    group share is at its THP bound, and the members cannot meet the
    ///    target (lambda_sat lagged, from the iterate's THP bounds);
    ///  - Zero: s lambda: the members not on the group share exceed the
    ///    target by themselves.
    /// s = sum(efficiency * guide rate) / target. Without switching: Sum.
    enum class GroupPiece { Sum, Saturated, Zero };
    GroupPiece groupPiece(const int k) const { return group_piece_[k]; }

    /// This well's own bhp against what the tubing table says it needs at
    /// its node's pressure -- its thp -- for the rate its own IPR gives it
    /// at that same bhp. The network's only role here is exactly this:
    /// supplying the thp a well's own row is solved against. Except when
    /// updateControls() found the *current* iterate's bhp at or past
    /// bhp_shutin: every phase rate would be negative past that point, not a
    /// real operating point, so the row switches to a plain pin at
    /// bhp_shutin, decoupled from thp entirely -- see WellKind::Thp members'
    /// own doc comment on bhp_shutin for why the tubing-curve equation
    /// itself, left as is, would not converge there (its own root and
    /// bhp_shutin are generally different numbers).
    Scalar thpWellResidualRow(const int w, const State& x) const
    {
        const auto& well = wells_[w];
        const Scalar bhp = x[bhpIdx(w)];
        if (thp_capped_[w]) {
            return (bhp - well.bhp_shutin) / unit::barsa;
        }
        const Scalar thp = x[pIdx(well.node)];
        const auto qw = wellPhaseRatesOwn(w, x);
        const Scalar computed = slopeLimitedBhp(well, thp, qw).evaluation.value - well.vfp_dp;
        return (bhp - computed) / unit::barsa;
    }

    /// This well's own tubing curve at (thp, q), flattened against its own
    /// IPR where Well::ipr_slope_limit says to -- see that field. Without a
    /// limit set this is exactly tableBhp(), reported as Unflattened.
    detail::SlopeLimitedEvaluation<Scalar>
    slopeLimitedBhp(const Well& well, const Scalar thp, const std::array<Scalar, NP>& q) const
    {
        // props_->bhp*() want water, oil, gas (aqua, liquid, vapour) and
        // negative-for-production; q here is oil, water, gas and positive --
        // the same two conversions tableBhp() makes, at the same one place.
        if (!well.ipr_slope_limit.has_value()) {
            detail::SlopeLimitedEvaluation<Scalar> plain;
            plain.evaluation.value = tableBhp(well.vfp_table, thp, q, well.alq, wellFractions(well, q));
            return plain;
        }
        const auto f = wellFractions(well, q);
        return props_->bhp_with_slope_limit(well.vfp_table, -q[kWater], -q[kOil], -q[kGas],
                                            thp, well.alq, f.wfr, f.gfr, f.fixed, f.blend,
                                            *well.ipr_slope_limit, flattening_);
    }

    /// The Jacobian of residual(), from the table derivatives. Every well rate
    /// is affine in the unknowns (Pinned: constant; Group: in its node's
    /// lambda; Thp: in its own bhp), so node flows and target rows have
    /// constant derivatives, precomputed by finalize(); only the tubing tables
    /// need derivatives at x (tableLookup()). Rows are scaled exactly as
    /// residual() scales them.
    DenseMatrix<Scalar> jacobian(const State& x) const override
    {
        DenseMatrix<Scalar> J(size());
        const Scalar bar = unit::barsa;
        const int n = numNodes();
        const auto q = nodeFlows(x);

        // Node rows: (p_i - table(p_parent, q_i)) / bar.
        for (int i = 1; i <= n; ++i) {
            const int row = pIdx(i);
            const int parent = nodes_[i].parent;
            J(row, row) += Scalar{1} / bar;
            if (fixed_pressure_[i].has_value()) {
                continue;
            }
            if (hasTable(nodes_[i])) {
                const Scalar upstream = (parent == 0) ? terminal_pressure_ : x[pIdx(parent)];
                const auto t = tableLookup(nodes_[i].vfp_table, upstream, q[i], node_alq_[i],
                                           nodeSlopeLimit(i), nodeFractions(i));
                if (parent != 0) {
                    J(row, pIdx(parent)) -= t.dthp / bar;
                }
                for (const auto& [col, dq] : node_flow_jac_[i]) {
                    J(row, col) -= (t.dq[kOil] * dq[kOil] + t.dq[kWater] * dq[kWater]
                                    + t.dq[kGas] * dq[kGas]) / bar;
                }
            } else if (parent != 0) {
                J(row, pIdx(parent)) -= Scalar{1} / bar;
            }
        }

        // Target rows: linear, see buildRateDerivatives(); a clamped piece
        // (groupPiece()) is linear in lambda alone.
        for (int k = 0; k < numActiveNodes(); ++k) {
            if (lambda_slot_[k] < 0) {
                continue;
            }
            if (group_piece_[k] != GroupPiece::Sum) {
                J(lambdaIdx(k), lambdaIdx(k)) += clamp_slope_[k];
                continue;
            }
            for (const auto& [col, c] : target_jac_[k]) {
                J(lambdaIdx(k), col) += c;
            }
        }

        // Rows of wells on their group share: (bhp - (g * lambda - A) / B) /
        // bar, A and B the IPR projected on the node's mode (bhpFromTarget(),
        // which gives 0 where B is 0).
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            if (!hasBhp(w) || !on_group_[w]) {
                continue;
            }
            const int row = bhpIdx(w);
            J(row, row) += Scalar{1} / bar;
            const int k = groupNode(w);
            const auto& a = activeNodes_[k];
            const Scalar B = projectOnMode(well.ipr_b, phaseWeights(a.mode, a.resv_coeff));
            if (B != Scalar{0}) {
                J(row, lambdaIdx(k)) -= groupGuideRate(w) / B / bar;
            }
        }

        // THP rows: (bhp - table~(p_node, q_w(bhp))) / bar, or the shut-in
        // pin (bhp - bhp_shutin) / bar while capped; own-limit rows
        // (bhp - b_own) / bar.
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            if (!hasBhp(w) || on_group_[w]) {
                continue;
            }
            const int row = bhpIdx(w);
            if (on_own_[w] || thp_capped_[w]) {
                J(row, row) += Scalar{1} / bar;
                continue;
            }
            const Scalar thp = x[pIdx(well.node)];
            const auto qw = wellPhaseRatesOwn(w, x);
            const auto t = tableLookup(well.vfp_table, thp, qw, well.alq, well.ipr_slope_limit,
                                       wellFractions(well, qw));
            const Scalar dtable_dbhp = t.dq[kOil] * well.ipr_b[kOil]
                + t.dq[kWater] * well.ipr_b[kWater] + t.dq[kGas] * well.ipr_b[kGas];
            J(row, row) += (Scalar{1} - dtable_dbhp) / bar;
            J(row, pIdx(well.node)) -= t.dthp / bar;
        }
        return J;
    }
    bool usesAnalyticJacobian() const override { return analytic_jacobian_; }

    /// The one piece of per-iterate state this class has: whether each Thp
    /// well's *current* bhp has reached its own bhp_shutin (see that field's
    /// doc comment). Deliberately not the kind of combinatorial, multi-well,
    /// hysteresis-carrying switching this design otherwise avoids inside
    /// Newton -- it is a single scalar bound on one well's own unknown,
    /// decided fresh from the current iterate alone every time, the same way
    /// a standard bound-constrained ("projected") Newton method treats an
    /// active box constraint.
    ///
    /// At the cap the rate is zero, and the well stays capped only while its
    /// tubing curve still needs at least bhp_shutin there; if it needs less,
    /// the free row would pull bhp below the cap -- the well can flow -- so the
    /// cap is released (the projected-Newton rule for an active bound). Without
    /// this a well that once reached its cap, or a reopen candidate starting
    /// at it, could never flow again within the solve.
    bool updateControls(const State& x) override
    {
        bool moved = false;
        for (int w = 0; w < numWells(); ++w) {
            if (!has_thp_branch_[w] && !switchable_[w]) { continue; }
            const auto& well = wells_[w];
            std::optional<std::pair<Scalar, std::array<Scalar, NP>>> at_thp;
            if (has_thp_branch_[w]) {
                // Capped when the tubing needs at least the shut-in bhp at
                // (next to) zero rate, decided at every iterate so that the
                // cap follows the node pressure: on the slope-limited curve
                // the well's row increases with bhp, so it has a root below
                // shut-in exactly when this test fails. Evaluated just off
                // the cap, so the phase fractions are the well's own rather
                // than 0/0 at exactly zero rate.
                const Scalar bhp = well.bhp_shutin - Scalar{1.0e-3} * unit::barsa;
                std::array<Scalar, NP> q{};
                for (int p = 0; p < NP; ++p) {
                    q[p] = well.ipr_a[p] + well.ipr_b[p] * bhp;
                }
                const Scalar thp = x[pIdx(well.node)];
                const bool capped = slopeLimitedBhp(well, thp, q).evaluation.value - well.vfp_dp
                    >= well.bhp_shutin;
                moved = moved || (capped != thp_capped_[w]);
                thp_capped_[w] = capped;
                if (switchable_[w]) {
                    at_thp = operatingPointAtThp(well, thp);
                    thp_bound_bhp_[w] = at_thp->first;
                }
            }
            if (!switchable_[w]) {
                continue;
            }
            // The branch with the highest bound on the bhp -- the smallest
            // rate -- binds: the group share's bhp at lambda, the THP row's
            // root at the node pressure (the shut-in bhp while capped), the
            // own limits' bound. Within a tolerance the branch is kept: at
            // saturation lambda sits where the last well's two bounds are
            // equal, and round-off would flip it back and forth. Otherwise
            // ties go to G, then T, then O.
            enum Branch { G, T, O };
            std::array<std::optional<Scalar>, 3> bound;
            if (has_group_branch_[w]) { bound[G] = groupBhp(w, x); }
            if (at_thp.has_value()) { bound[T] = at_thp->first; }
            if (own_bound_[w].has_value()) { bound[O] = own_bound_[w]->bhp; }
            const Branch current = on_group_[w] ? G : (on_own_[w] ? O : T);
            int best = -1;
            for (int b = G; b <= O; ++b) {
                if (bound[b].has_value() && (best < 0 || *bound[b] > *bound[best])) {
                    best = b;
                }
            }
            const Scalar tie = Scalar{1.0e-6} * unit::barsa;
            const bool keep = bound[current].has_value() && !(*bound[current] < *bound[best] - tie);
            const int branch = keep ? int{current} : best;
            moved = moved || (branch != current);
            on_group_[w] = branch == G;
            on_own_[w] = branch == O;
            // Its rates at the higher of its other bounds, for lambda_sat.
            const bool thp_higher = bound[T].has_value()
                && (!bound[O].has_value() || *bound[T] >= *bound[O]);
            if (thp_higher) {
                other_bound_q_[w] = at_thp->second;
            } else {
                const Scalar b_own = bound[O].value_or(Scalar{0});
                for (int p = 0; p < NP; ++p) {
                    other_bound_q_[w][p] = std::max(well.ipr_a[p] + well.ipr_b[p] * b_own,
                                                    Scalar{0});
                }
            }
        }
        if (well_switching_) {
            for (int k = 0; k < numActiveNodes(); ++k) {
                if (lambda_slot_[k] < 0) {
                    continue;
                }
                const GroupPiece piece = clampPiece(k, x);
                moved = moved || (piece != group_piece_[k]);
                group_piece_[k] = piece;
            }
        }
        return moved;
    }

    /// With setWellSwitching(): the fraction of \p dx to just past the first
    /// switch of a switchable well's branch predicted along it -- another
    /// branch's bound crossing its current one's, its THP bound reaching its
    /// shut-in bhp (capped), or a capped well's cap test turning -- each
    /// linear in the step: the group share's bound in lambda, the THP bound
    /// in the node pressure through its implicit derivative (the THP row's
    /// derivatives at the bound from updateControls()), the cap test's
    /// margin in the node pressure. Near a lift cliff a well's flow changes
    /// quickly with its THP, and a full step jumps over the narrow window
    /// in which it is on its THP row.
    Scalar stepToSwitch(const State& x, const State& dx) const override
    {
        if (!well_switching_) {
            return Scalar{1};
        }
        Scalar first = std::numeric_limits<Scalar>::max();
        // value + alpha * rate reaches zero ahead of the iterate. A switch
        // predicted within kNear of it is that of a well on its switching
        // point (at a tie of its two bounds): stopping there again and again
        // would keep the rest of the step from ever being taken.
        constexpr Scalar kNear = Scalar{0.01};
        const auto consider = [&first](const Scalar value, const Scalar rate) {
            if (rate != Scalar{0}) {
                const Scalar alpha = -value / rate;
                if (alpha > kNear) {
                    first = std::min(first, alpha);
                }
            }
        };
        const auto ratesAt = [](const Well& well, const Scalar bhp) {
            std::array<Scalar, NP> q{};
            for (int p = 0; p < NP; ++p) {
                q[p] = well.ipr_a[p] + well.ipr_b[p] * bhp;
            }
            return q;
        };
        for (int w = 0; w < numWells(); ++w) {
            if (!switchable_[w]) {
                continue;
            }
            const auto& well = wells_[w];
            // Each branch's bound and its rate of change along dx: the THP
            // bound through the node pressure, the group share's through
            // lambda, the own limits' constant.
            enum Branch { G, T, O };
            std::array<std::optional<std::pair<Scalar, Scalar>>, 3> bound;
            if (has_thp_branch_[w]) {
                const Scalar p = x[pIdx(well.node)];
                const Scalar dp = dx[pIdx(well.node)];
                const Scalar b_thp = thp_bound_bhp_[w];
                Scalar db_thp = 0;
                if (!thp_capped_[w]) {
                    // The THP row bhp - T(p, q(bhp)) + dp_vfp at its root: dbhp/dp.
                    const auto q = ratesAt(well, b_thp);
                    const auto t = tableLookup(well.vfp_table, p, q, well.alq, well.ipr_slope_limit,
                                               wellFractions(well, q));
                    const Scalar drow_dbhp = Scalar{1}
                        - (t.dq[kOil] * well.ipr_b[kOil] + t.dq[kWater] * well.ipr_b[kWater]
                           + t.dq[kGas] * well.ipr_b[kGas]);
                    if (drow_dbhp > Scalar{0}) {
                        db_thp = t.dthp / drow_dbhp * dp;
                    }
                    consider(b_thp - well.bhp_shutin, db_thp);
                } else {
                    // updateControls()'s cap test: the tubing just off the cap
                    // needs at least the shut-in bhp.
                    const auto q = ratesAt(well, well.bhp_shutin - Scalar{1.0e-3} * unit::barsa);
                    const auto t = tableLookup(well.vfp_table, p, q, well.alq, well.ipr_slope_limit,
                                               wellFractions(well, q));
                    consider(t.value - well.vfp_dp - well.bhp_shutin, t.dthp * dp);
                }
                bound[T] = std::make_pair(b_thp, db_thp);
            }
            if (has_group_branch_[w]) {
                const int k = groupNode(w);
                const auto& a = activeNodes_[k];
                const Scalar B = projectOnMode(well.ipr_b, phaseWeights(a.mode, a.resv_coeff));
                const Scalar db_group = (B != Scalar{0}) ? groupGuideRate(w) / B * dx[lambdaIdx(k)]
                                                         : Scalar{0};
                bound[G] = std::make_pair(groupBhp(w, x), db_group);
            }
            if (own_bound_[w].has_value()) {
                bound[O] = std::make_pair(own_bound_[w]->bhp, Scalar{0});
            }
            // The current branch's bound crossing another's.
            const auto& here = bound[on_group_[w] ? G : (on_own_[w] ? O : T)];
            if (!here.has_value()) {
                continue;
            }
            for (const auto& other : bound) {
                if (other.has_value() && &other != &here) {
                    consider(other->first - here->first, other->second - here->second);
                }
            }
        }
        if (!(first < Scalar{1})) {
            return Scalar{1};
        }
        // Just past the switch, and never less than kFloor of the step.
        constexpr Scalar kFloor = Scalar{0.05};
        return std::min(Scalar{1}, std::max(Scalar{1.1} * first, kFloor));
    }

    /// Active node \p k's piece at \p x (groupPiece()), and its lambda_sat
    /// from the bounds updateControls() just found: the lambda at which
    /// every well that can be on the group share reaches the higher of its
    /// THP and own bounds, none (the largest Scalar) if one of them has
    /// neither.
    GroupPiece clampPiece(const int k, const State& x)
    {
        const auto& a = activeNodes_[k];
        const Scalar s = clamp_slope_[k];
        if (!(s > Scalar{0})) {
            return GroupPiece::Sum;
        }
        const auto weights = phaseWeights(a.mode, a.resv_coeff);
        Scalar lambda_sat = 0;
        bool bounded = true;
        bool any_on_group = false;
        for (const auto& [w, eff] : group_members_[k]) {
            any_on_group = any_on_group || on_group_[w];
            const Scalar g = groupGuideRate(w);
            if (!switchable_[w] || !(g > Scalar{0})) {
                bounded = false;
                continue;
            }
            lambda_sat = std::max(lambda_sat, projectOnMode(other_bound_q_[w], weights) / g);
        }
        lambda_sat_[k] = bounded ? lambda_sat : std::numeric_limits<Scalar>::max();
        const Scalar lambda = x[lambdaIdx(k)];
        const Scalar sum = (activeNodeTotal(k, x, weights) - a.target) / ((a.target > Scalar{0}) ? a.target
                                                                                              : Scalar{1});
        if (!any_on_group) {
            // Nothing ties lambda to the sum: at lambda_sat while the
            // members cannot meet the target, at zero while they exceed it.
            return (sum < Scalar{0} && bounded) ? GroupPiece::Saturated : GroupPiece::Zero;
        }
        const Scalar saturated = bounded ? s * (lambda - lambda_sat) : std::numeric_limits<Scalar>::lowest();
        if (std::max(sum, saturated) > s * lambda) {
            return GroupPiece::Zero;
        }
        return (sum >= saturated) ? GroupPiece::Sum : GroupPiece::Saturated;
    }
    char controlLetter(const int w) const override
    {
        if (wells_[w].kind == WellKind::Pinned && !hasBhp(w)) {
            return 'P';
        }
        return on_group_[w] ? 'G' : (on_own_[w] ? 'O' : (thp_capped_[w] ? 'C' : 'T'));
    }

    /// No step limiting except the one hard physical bound: a Thp well's bhp
    /// must never be pushed past its own bhp_shutin, where every phase's IPR
    /// rate turns negative -- not a real operating point, and not one the
    /// tubing table (queried with that negative rate) has any reason to
    /// behave sensibly at either.
    State limitStep(const State& x, const State& dx) const override
    {
        State limited = dx;
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            if (well.kind != WellKind::Thp && !switchable_[w]) { continue; }
            const int idx = bhpIdx(w);
            if (x[idx] + limited[idx] > well.bhp_shutin) {
                limited[idx] = well.bhp_shutin - x[idx];
            }
        }
        return limited;
    }


    // ------------------------------------------------------------------
    // TEMPORARY diagnostics for solves that fail to converge (see
    // NetworkSolve::SystemBase::describeIteration()).
    // ------------------------------------------------------------------

    /// Everything needed to rebuild this system and its start (SI units, all
    /// digits), one record per line; after finalize(). The tables it uses are
    /// dumped separately (usedTables(), dumpTable()).
    std::vector<std::string> dumpSystem(const State& guess) const
    {
        const auto num = [](const Scalar v) { return fmt::format("{:.17g}", static_cast<double>(v)); };
        const auto opt = [&num](const std::optional<Scalar>& v) {
            return v.has_value() ? num(*v) : std::string("-");
        };
        const auto arr = [&num](const std::array<Scalar, NP>& a) {
            return fmt::format("{} {} {}", num(a[0]), num(a[1]), num(a[2]));
        };
        const auto pair = [&num](const std::optional<std::array<Scalar, 2>>& a) {
            return a.has_value() ? fmt::format("{} {}", num((*a)[0]), num((*a)[1])) : std::string("- -");
        };
        std::vector<std::string> out;
        out.push_back(fmt::format("terminal {} analytic {} blend {} envelope {} switching {}", num(terminal_pressure_),
                                  analytic_jacobian_ ? 1 : 0, node_fraction_blend_ ? 1 : 0,
                                  flattening_ == detail::Flattening::Envelope ? 1 : 0, well_switching_ ? 1 : 0));
        for (std::size_t i = 1; i < nodes_.size(); ++i) {
            const auto& n = nodes_[i];
            out.push_back(fmt::format("node {} {} {} {} {} {} {} {}", n.name, n.parent, n.vfp_table,
                                      num(static_cast<Scalar>(n.efficiency)), num(node_alq_[i]),
                                      node_flattened_[i] ? 1 : 0, opt(fixed_pressure_[i]),
                                      pair(node_explicit_fractions_[i])));
        }
        for (std::size_t w = 0; w < wells_.size(); ++w) {
            const auto& l = wells_[w];
            const char kind = l.kind == WellKind::Pinned ? 'P' : (l.kind == WellKind::Group ? 'G' : 'T');
            // Then the switching data (setSwitchingData()): group node, its
            // guide rate, and the own limits -- their count (-1: unknown),
            // (mode, limit) pairs, the BHP limit and the RESV coefficients.
            std::string limits = "-1";
            if (l.own_limits.has_value()) {
                limits = fmt::format("{}", l.own_limits->rates.size());
                for (const auto& [mode, value] : l.own_limits->rates) {
                    limits += fmt::format(" {} {}", static_cast<int>(mode), num(value));
                }
                limits += fmt::format(" {} {}", opt(l.own_limits->bhp), arr(l.own_limits->resv_coeff));
            }
            out.push_back(fmt::format("well {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}",
                                      l.name, l.node, kind, num(l.efficiency), opt(l.target_efficiency),
                                      arr(l.fixed_q), l.active_node, num(l.guide_rate), l.vfp_table, num(l.alq),
                                      num(l.vfp_dp), arr(l.ipr_a), arr(l.ipr_b), opt(l.ipr_slope_limit),
                                      l.reopen_candidate ? 1 : 0, num(l.start_bhp), pair(l.fractions),
                                      pair(std::optional<std::array<Scalar, 2>>{l.explicit_fractions}),
                                      arr(l.reference_q), l.group_node, num(l.group_guide_rate), limits)
                          + fmt::format(" {}", l.network_thp ? 1 : 0));
        }
        for (const auto& a : activeNodes_) {
            std::string members;
            members += fmt::format(" {}", a.own_wells.size());
            for (const int w : a.own_wells) { members += fmt::format(" {}", w); }
            members += fmt::format(" {}", a.member_wells.size());
            for (const auto& [w, e] : a.member_wells) { members += fmt::format(" {} {}", w, num(e)); }
            members += fmt::format(" {}", a.active_children.size());
            for (const auto& [c, e] : a.active_children) { members += fmt::format(" {} {}", c, num(e)); }
            out.push_back(fmt::format("active {} {} {} {}{}", a.name, static_cast<int>(a.mode), num(a.target),
                                      arr(a.resv_coeff), members));
        }
        std::string start = "start";
        for (const auto p : guess) { start += " " + num(p); }
        out.push_back(start);
        return out;
    }

    std::vector<int> usedTables() const
    {
        std::vector<int> out;
        const auto add = [&out](const int t) {
            if (t != NoTable && std::find(out.begin(), out.end(), t) == out.end()) { out.push_back(t); }
        };
        for (std::size_t i = 1; i < nodes_.size(); ++i) { add(nodes_[i].vfp_table); }
        // Every well's: a Pinned well can switch to its THP row in a replay
        // with switching.
        for (const auto& w : wells_) { add(w.vfp_table); }
        return out;
    }

    std::vector<std::string> dumpTable(const int id) const
    {
        const auto& t = props_->getTable(id);
        const auto axis = [](const std::string& name, const std::vector<double>& v) {
            std::string s = name + fmt::format(" {}", v.size());
            for (const double x : v) { s += fmt::format(" {:.17g}", x); }
            return s;
        };
        std::vector<std::string> out;
        out.push_back(fmt::format("table {} {:.17g} {} {} {} {}", id, t.getDatumDepth(),
                                  static_cast<int>(t.getFloType()), static_cast<int>(t.getWFRType()),
                                  static_cast<int>(t.getGFRType()), static_cast<int>(t.getALQType())));
        out.push_back(axis("flo", t.getFloAxis()));
        out.push_back(axis("thp", t.getTHPAxis()));
        out.push_back(axis("wfr", t.getWFRAxis()));
        out.push_back(axis("gfr", t.getGFRAxis()));
        out.push_back(axis("alq", t.getALQAxis()));
        for (std::size_t i = 0; i < t.getTHPAxis().size(); ++i) {
            for (std::size_t j = 0; j < t.getWFRAxis().size(); ++j) {
                for (std::size_t k = 0; k < t.getGFRAxis().size(); ++k) {
                    for (std::size_t l = 0; l < t.getALQAxis().size(); ++l) {
                        std::string s = "row";
                        for (std::size_t m = 0; m < t.getFloAxis().size(); ++m) {
                            s += fmt::format(" {:.17g}", t(i, j, k, l, m));
                        }
                        out.push_back(s);
                    }
                }
            }
        }
        out.push_back("endtable");
        return out;
    }

    /// What unknown (column) or equation (row) \p i is: the layout is node
    /// pressures, then one lambda per active node that has one, then the Thp
    /// wells' bhp.
    std::string describeIndex(const int i) const
    {
        if (i < numNodes()) {
            return fmt::format("node {}", nodes_[i + 1].name);
        }
        if (i < numNodes() + numActiveLambdas()) {
            for (int k = 0; k < numActiveNodes(); ++k) {
                if (lambda_slot_[k] >= 0 && lambdaIdx(k) == i) {
                    return fmt::format("target {} ({})", activeNodes_[k].name,
                                       ::Opm::WellProducerCMode2String(activeNodes_[k].mode));
                }
            }
            return "lambda ?";
        }
        for (int w = 0; w < numWells(); ++w) {
            if (wells_[w].kind == WellKind::Thp && bhpIdx(w) == i) {
                return fmt::format("well {}", wells_[w].name);
            }
            if (wells_[w].kind == WellKind::Group && bhpIdx(w) == i) {
                return fmt::format("well {} (group share)", wells_[w].name);
            }
        }
        return "?";
    }

    static std::string slopeLimitName(const detail::SlopeLimit limit)
    {
        switch (limit) {
        case detail::SlopeLimit::Unflattened: return "unflattened";
        case detail::SlopeLimit::Bridged: return "bridged";
        case detail::SlopeLimit::NonMonotone: return "NON-MONOTONE";
        case detail::SlopeLimit::Clamped: return "CLAMPED";
        }
        return "?";
    }

    std::string describeWell(const int w, const State& x) const
    {
        const auto& well = wells_[w];
        const auto q = wellPhaseRatesOwn(w, x);
        const auto rates = fmt::format("O/W/G {:.1f}/{:.1f}/{:.1f} m3/d", q[kOil] * unit::day,
                                       q[kWater] * unit::day, q[kGas] * unit::day);
        if (well.kind != WellKind::Thp) {
            return fmt::format("  well {} [{}]: {}", well.name, controlLetter(w), rates);
        }
        const Scalar thp = x[pIdx(well.node)];
        const Scalar bhp = x[bhpIdx(w)];
        const auto tubing = slopeLimitedBhp(well, thp, q);
        const auto f = wellFractions(well, q);
        return fmt::format("  well {} [{}{}]: thp {:.3f}, bhp {:.3f}, shut-in {:.3f}, tubing {:.3f} ({}), "
                           "row {:.3e}, {}; fractions WFR/GFR fixed {}, explicit {:.4g}/{:.4g}, used {:.4g}/{:.4g}{}",
                           well.name, controlLetter(w), well.reopen_candidate ? ", candidate" : "",
                           thp / unit::barsa, bhp / unit::barsa, well.bhp_shutin / unit::barsa,
                           (tubing.evaluation.value - well.vfp_dp) / unit::barsa,
                           slopeLimitName(tubing.limit), thpWellResidualRow(w, x), rates,
                           well.fractions.has_value()
                               ? fmt::format("{:.4g}/{:.4g}", (*well.fractions)[0], (*well.fractions)[1])
                               : std::string("none"),
                           well.explicit_fractions[0], well.explicit_fractions[1], f.wfr, f.gfr,
                           f.fixed ? "" : " (below first FLO only)")
            + tableDiagnostics(well, thp, q, f);   // DEBUG
    }

    /// DEBUG: where a well's tubing lookup sits on its table -- the table's
    /// axes, the plain (not slope-limited) value, the FLO, the slope limit and
    /// the datum correction.
    std::string tableDiagnostics(const Well& well, const Scalar thp, const std::array<Scalar, NP>& q,
                                 const auto& f) const
    {
        const auto& table = props_->getTable(well.vfp_table);
        const auto range = [](const auto& axis, const Scalar scale) {
            return axis.empty() ? std::string("-")
                                : fmt::format("{:.4g}..{:.4g} ({})", axis.front() / scale, axis.back() / scale,
                                              axis.size());
        };
        const Scalar flo = detail::getFlo(table, q[kWater], q[kOil], q[kGas]);
        const Scalar plain = tableBhp(well.vfp_table, thp, q, well.alq, f);
        return fmt::format("\n    table {}: plain {:.3f} bar, FLO {:.4g} m3/d, slope limit {}, datum "
                           "correction {:.3f} bar; axes FLO {} m3/d, THP {} bar, WFR {}, GFR {}, ALQ {}",
                           well.vfp_table, (plain - well.vfp_dp) / unit::barsa, flo * unit::day,
                           well.ipr_slope_limit.has_value()
                               ? fmt::format("{:.4g} bar/(m3/d)", *well.ipr_slope_limit / unit::barsa / unit::day)
                               : std::string("none"),
                           well.vfp_dp / unit::barsa, range(table.getFloAxis(), Scalar{1} / unit::day),
                           range(table.getTHPAxis(), unit::barsa), range(table.getWFRAxis(), Scalar{1}),
                           range(table.getGFRAxis(), Scalar{1}), range(table.getALQAxis(), Scalar{1}));
    }

    /// DEBUG: for a node looked up flattened, what the slope-limited lookup
    /// did at this flow (unflattened, bridged, non-monotone, clamped), its
    /// slope, the real table's value and slope, and the lookup's fractions.
    std::string flattenedNodeDiagnostics(const int node, const Scalar upstream,
                                         const std::array<Scalar, NP>& q) const
    {
        if (!hasTable(nodes_[node]) || !node_flattened_[node] || fixed_pressure_[node].has_value()) {
            return {};
        }
        const auto f = nodeFractions(node);
        const auto flat = props_->bhp_with_slope_limit(nodes_[node].vfp_table, -q[kWater], -q[kOil], -q[kGas],
                                                       upstream, node_alq_[node], f.wfr, f.gfr, f.fixed, f.blend,
                                                       Scalar{0}, flattening_);
        const auto real = props_->bhp_with_slope_limit(nodes_[node].vfp_table, -q[kWater], -q[kOil], -q[kGas],
                                                       upstream, node_alq_[node], f.wfr, f.gfr, f.fixed,
                                                       f.blend, std::numeric_limits<Scalar>::lowest());
        const auto& table = props_->getTable(nodes_[node].vfp_table);
        const Scalar flo = detail::getFlo(table, q[kWater], q[kOil], q[kGas]);
        return fmt::format("; flattened lookup {} (slope {:.4g} bar/(m3/d)), real {:.3f} bar (slope {:.4g}), "
                           "FLO {:.1f} m3/d, WFR/GFR {:.5g}/{:.5g}", slopeLimitName(flat.limit),
                           flat.evaluation.dflo / unit::barsa / unit::day, real.evaluation.value / unit::barsa,
                           real.evaluation.dflo / unit::barsa / unit::day, flo * unit::day,
                           detail::getWFR(table, -q[kWater], -q[kOil], -q[kGas]),
                           detail::getGFR(table, -q[kWater], -q[kOil], -q[kGas]));
    }

    std::string describeRow(const int i, const State& x, const State& r,
                            const std::vector<std::array<Scalar, NP>>& flows) const
    {
        if (i < numNodes()) {
            const int node = i + 1;
            const Scalar upstream = (nodes_[node].parent == 0) ? terminal_pressure_
                                                               : x[pIdx(nodes_[node].parent)];
            const Scalar computed = fixed_pressure_[node].has_value() ? *fixed_pressure_[node]
                : (hasTable(nodes_[node]) ? nodeTableBhp(node, upstream, flows[node]) : upstream);
            return fmt::format("  node {}: r {:.3e}, p {:.3f}, needed {:.3f} (upstream {:.3f}{}), "
                               "O/W/G {:.1f}/{:.1f}/{:.1f} m3/d",
                               nodes_[node].name, r[i], x[i] / unit::barsa, computed / unit::barsa,
                               upstream / unit::barsa,
                               fixed_pressure_[node].has_value() ? ", fixed"
                                   : (hasTable(nodes_[node]) ? "" : ", no table"),
                               flows[node][kOil] * unit::day, flows[node][kWater] * unit::day,
                               flows[node][kGas] * unit::day)
                + flattenedNodeDiagnostics(node, upstream, flows[node]);   // DEBUG
        }
        if (i < numNodes() + numActiveLambdas()) {
            for (int k = 0; k < numActiveNodes(); ++k) {
                if (lambda_slot_[k] < 0 || lambdaIdx(k) != i) {
                    continue;
                }
                const auto& a = activeNodes_[k];
                const auto weights = phaseWeights(a.mode, a.resv_coeff);
                int capped = 0;
                for (const auto& [w, eff] : a.member_wells) {
                    capped += (wells_[w].kind == WellKind::Thp && thp_capped_[w]) ? 1 : 0;
                }
                return fmt::format("  target {} ({}): r {:.3e}, lambda {:.4e}, target {:.3f}, sum {:.3f} "
                                   "(own {}, members {} of which {} capped, children {})",
                                   a.name, ::Opm::WellProducerCMode2String(a.mode), r[i], x[i],
                                   a.target * unit::day, activeNodeTotal(k, x, weights) * unit::day,
                                   a.own_wells.size(), a.member_wells.size(), capped,
                                   a.active_children.size());
            }
        }
        for (int w = 0; w < numWells(); ++w) {
            if ((wells_[w].kind == WellKind::Thp || wells_[w].kind == WellKind::Group) && bhpIdx(w) == i) {
                return describeWell(w, x);
            }
        }
        return fmt::format("  row {}: r {:.3e}", i, r[i]);
    }

    std::vector<std::string> describeIteration(const int it, const State& x, const State& r,
                                               const State& dx_raw, const State& dx_limited,
                                               const bool controls_moved) const override
    {
        std::vector<std::string> out;
        const int n = size();
        auto norm2 = [](const State& v) {
            Scalar s = 0;
            for (const auto e : v) { s += e * e; }
            return std::sqrt(s);
        };
        Scalar worst = 0;
        for (const auto e : r) { worst = std::max(worst, std::abs(e)); }

        std::string set;
        for (int w = 0; w < numWells(); ++w) { set += controlLetter(w); }

        // The step, in units of each column's scale, and what it does to the
        // residual if taken in full.
        std::string step = "no step (singular Jacobian)";
        if (static_cast<int>(dx_limited.size()) == n) {
            int i_max = 0;
            Scalar s_max = -1;
            for (int i = 0; i < n; ++i) {
                const Scalar s = std::abs(dx_raw[i]) / columnScale(i);
                if (s > s_max) { s_max = s; i_max = i; }
            }
            State next = x;
            for (int i = 0; i < n; ++i) { next[i] += dx_limited[i]; }
            const auto r_next = residual(next);
            Scalar worst_next = 0;
            for (const auto e : r_next) { worst_next = std::max(worst_next, std::abs(e)); }
            step = fmt::format("max |dx|/scale {:.3e} at {} (dx {:.4e}, limited to {:.4e}); "
                               "full step gives max|r| {:.3e}, |r|2 {:.3e}",
                               s_max, describeIndex(i_max), dx_raw[i_max], dx_limited[i_max],
                               worst_next, norm2(r_next));
        }
        out.push_back(fmt::format("Network diag it {}: max|r| {:.3e}, |r|2 {:.3e}, controls {}, set {}; {}",
                                  it, worst, norm2(r), controls_moved ? "moved" : "fixed", set, step));

        // The three worst rows.
        std::vector<int> order(n);
        for (int i = 0; i < n; ++i) { order[i] = i; }
        const int top = std::min(n, 3);
        std::partial_sort(order.begin(), order.begin() + top, order.end(),
                          [&r](const int a, const int b) { return std::abs(r[a]) > std::abs(r[b]); });
        const auto flows = nodeFlows(x);
        for (int j = 0; j < top; ++j) {
            out.push_back(describeRow(order[j], x, r, flows));
        }

        // Wells whose control letter changed since the last described iteration.
        if (diag_letters_.size() == set.size()) {
            for (int w = 0; w < numWells(); ++w) {
                if (diag_letters_[w] != set[w]) {
                    out.push_back(fmt::format("  changed {} -> {}:", diag_letters_[w], set[w])
                                  + describeWell(w, x));
                }
            }
        }
        diag_letters_ = set;

        // DEBUG: why a step cannot lower the residual. Along the Newton
        // direction, each row's change for a small step (one-sided), the
        // resulting rate of change of |r|^2, and per Thp well its FLO, the
        // nearest FLO knot and its row's derivative in bhp from either side.
        if (it >= 41 && !dx_raw.empty()) {
            const auto sq2 = [](const State& v) {
                Scalar s2 = 0;
                for (const auto e : v) { s2 += e * e; }
                return s2;
            };
            for (const Scalar eps : {Scalar{1e-2}, Scalar{1e-4}}) {
                State xe = x;
                for (int i = 0; i < n; ++i) { xe[i] += eps * dx_raw[i]; }
                const auto re = residual(xe);
                std::string rows;
                for (int i = 0; i < n; ++i) {
                    if (std::abs(r[i]) > 1e-8 || std::abs(re[i] - r[i]) > 1e-8) {
                        rows += fmt::format(" [{}] {:+.4g}->{:+.4g} (d/dl {:+.4g})", i, r[i], re[i],
                                            (re[i] - r[i]) / eps);
                    }
                }
                out.push_back(fmt::format("  STALL eps {:.0e}: d|r|^2/dl {:+.4g} (Newton model {:+.4g});{}",
                                          eps, (sq2(re) - sq2(r)) / eps, -2 * sq2(r), rows));
            }
            for (int w = 0; w < numWells(); ++w) {
                const auto& well = wells_[w];
                if (well.kind != WellKind::Thp) { continue; }
                const int k = bhpIdx(w);
                const auto qw = wellPhaseRatesOwn(w, x);
                const auto& table = props_->getTable(well.vfp_table);
                const Scalar flo = detail::getFlo(table, qw[kWater], qw[kOil], qw[kGas]) * unit::day;
                Scalar knot = 0;
                for (const auto v : table.getFloAxis()) {
                    if (std::abs(v - flo) < std::abs(knot - flo)) { knot = v; }
                }
                const Scalar h = Scalar{1e-2} * unit::barsa;
                const Scalar hs = Scalar{1e-5} * unit::barsa;
                const auto rowAt = [&](const Scalar d) { State xs = x; xs[k] += d; return residual(xs)[k]; };
                out.push_back(fmt::format("  STALL well {}: FLO {:.1f} m3/d, nearest knot {:.0f}; dRw/dbhp "
                                          "fd(+0.01 bar) {:+.4g}, one-sided +{:+.4g} / -{:+.4g}; dx {:+.4g} bar",
                                          well.name, flo, knot, (rowAt(h) - r[k]) / h * unit::barsa,
                                          (rowAt(hs) - r[k]) / hs * unit::barsa,
                                          (r[k] - rowAt(-hs)) / hs * unit::barsa, dx_raw[k] / unit::barsa));
            }
        }

        // DEBUG: the Jacobian entries of each Thp well's row and of its
        // node's row (bar per bar), and the raw step.
        if (it <= 2 || it >= 41) {
            const auto Jx = usesAnalyticJacobian() ? jacobian(x) : [&] {
                DenseMatrix<Scalar> fd(n);
                for (int j = 0; j < n; ++j) {
                    const Scalar h = Scalar{1e-2} * columnScale(j);
                    State shifted = x;
                    shifted[j] += h;
                    const auto rj = residual(shifted);
                    for (int i = 0; i < n; ++i) { fd(i, j) = (rj[i] - r[i]) / h; }
                }
                return fd;
            }();
            for (int w = 0; w < numWells(); ++w) {
                if (wells_[w].kind != WellKind::Thp) { continue; }
                const int k = bhpIdx(w);
                const int p = pIdx(wells_[w].node);
                const auto qw = wellPhaseRatesOwn(w, x);
                out.push_back(fmt::format("  J {}: dRw/dbhp {:+.4g}, dRw/dp {:+.4g}, dRn/dbhp {:+.4g}, dRn/dp {:+.4g}; "
                                          "r_w {:+.4g}, r_n {:+.4g}; raw dbhp {:+.4g}, dp {:+.4g} bar; "
                                          "q oil {:.4g} m3/d, dT/dq {}",
                                          wells_[w].name, Jx(k, k) * unit::barsa, Jx(k, p) * unit::barsa,
                                          Jx(p, k) * unit::barsa, Jx(p, p) * unit::barsa, r[k], r[p],
                                          dx_raw.empty() ? 0.0 : dx_raw[k] / unit::barsa,
                                          dx_raw.empty() ? 0.0 : dx_raw[p] / unit::barsa,
                                          qw[kOil] * unit::day,
                                          [&] {
                                              const auto t = tableLookup(wells_[w].vfp_table, x[p], qw, wells_[w].alq,
                                                                         wells_[w].ipr_slope_limit,
                                                                         wellFractions(wells_[w], qw));
                                              return fmt::format("{:.4g}/{:.4g}/{:.4g}", t.dq[kOil], t.dq[kWater], t.dq[kGas]);
                                          }()));
            }
        }

        // The analytic Jacobian against a forward difference of the residual,
        // with the same steps NetworkSolve::solve() takes when it differences.
        if (usesAnalyticJacobian()) {
            const auto J = jacobian(x);
            Scalar worst_mismatch = 0;
            int wi = 0;
            int wj = 0;
            Scalar a_val = 0;
            Scalar fd_val = 0;
            for (int j = 0; j < n; ++j) {
                const Scalar h_nominal = Scalar{1e-2} * columnScale(j);
                State unit_dx(n, Scalar{0});
                unit_dx[j] = h_nominal;
                auto limited = limitStep(x, unit_dx);
                if (std::abs(limited[j]) < Scalar{1e-6} * std::abs(h_nominal)) {
                    unit_dx[j] = -h_nominal;
                    limited = limitStep(x, unit_dx);
                }
                const Scalar h = limited[j];
                if (h == Scalar{0}) { continue; }
                State shifted = x;
                for (int k = 0; k < n; ++k) { shifted[k] += limited[k]; }
                const auto rj = residual(shifted);
                for (int i = 0; i < n; ++i) {
                    const Scalar fd = (rj[i] - r[i]) / h;
                    // Mismatch relative to the column's scale, so columns in
                    // Pa and dimensionless lambdas compare alike.
                    const Scalar mismatch = std::abs(J(i, j) - fd) * columnScale(j);
                    if (mismatch > worst_mismatch) {
                        worst_mismatch = mismatch;
                        wi = i; wj = j; a_val = J(i, j); fd_val = fd;
                    }
                }
            }
            // fd is a forward difference with a step of 1% of the column
            // scale: a relative error of about 1e-3 or less is its own
            // truncation error, a large one is a wrong (or discontinuous)
            // derivative.
            const Scalar rel = std::abs(a_val - fd_val)
                / std::max({std::abs(a_val), std::abs(fd_val), std::numeric_limits<Scalar>::min()});
            out.push_back(fmt::format("  jacobian check: worst |analytic - fd| * scale {:.3e} (relative {:.2e}) "
                                      "at row {}, column {} (analytic {:.4e}, fd {:.4e})",
                                      worst_mismatch, rel, describeIndex(wi), describeIndex(wj),
                                      a_val, fd_val));
        }
        return out;
    }

    std::vector<std::string> describeState(const State& x) const override
    {
        std::vector<std::string> out;
        out.push_back(fmt::format("Network diag final state: terminal {:.3f} bar",
                                  terminal_pressure_ / unit::barsa));
        const auto flows = nodeFlows(x);
        const auto r = residual(x);
        for (int i = 0; i < size(); ++i) {
            if (i < numNodes() + numActiveLambdas()) {
                out.push_back(describeRow(i, x, r, flows));
            }
        }
        for (int w = 0; w < numWells(); ++w) {
            out.push_back(describeWell(w, x));
        }
        // DEBUG: for a node on its real table whose row is not met, the
        // node residual g(p) = p - T(upstream, q(p)) over a range of node
        // pressures, every Thp well under it solved on its own row at p
        // (bisection on the slope-limited curve; capped where it cannot
        // lift), the rest of the state as it is. A root of g is a solution
        // of this node with its wells; none means the real table has none.
        for (int i = 1; i <= numNodes(); ++i) {
            if (!hasTable(nodes_[i]) || node_flattened_[i] || fixed_pressure_[i].has_value()
                || std::abs(r[pIdx(i)]) < Scalar{0.1}) {
                continue;
            }
            const Scalar upstream = (nodes_[i].parent == 0) ? terminal_pressure_ : x[pIdx(nodes_[i].parent)];
            const Scalar p0 = x[pIdx(i)];
            std::string line;
            for (Scalar dp = -10; dp <= 15.001; dp += 1) {
                const Scalar p = p0 + dp * unit::barsa;
                State xs = x;
                xs[pIdx(i)] = p;
                std::string wells;
                for (int w = 0; w < numWells(); ++w) {
                    const auto& well = wells_[w];
                    if (well.kind != WellKind::Thp || well.node != i) { continue; }
                    const int k = bhpIdx(w);
                    auto row = [&](const Scalar bhp) {
                        xs[k] = bhp;
                        const auto qw = wellPhaseRatesOwn(w, xs);
                        return bhp - (slopeLimitedBhp(well, p, qw).evaluation.value - well.vfp_dp);
                    };
                    Scalar hi = well.bhp_shutin - Scalar{1e-3} * unit::barsa;
                    if (row(hi) <= Scalar{0}) {
                        xs[k] = well.bhp_shutin;   // cannot lift at p: capped, no flow
                    } else {
                        Scalar lo = hi;
                        Scalar step = unit::barsa;
                        while (lo > unit::barsa && row(lo) > Scalar{0}) {
                            hi = lo;
                            lo = std::max(lo - step, Scalar{1} * unit::barsa);
                            step *= 2;
                        }
                        for (int it = 0; it < 60; ++it) {
                            const Scalar mid = Scalar{0.5} * (lo + hi);
                            (row(mid) > Scalar{0} ? hi : lo) = mid;
                        }
                        xs[k] = Scalar{0.5} * (lo + hi);
                    }
                    const auto qw = wellPhaseRatesOwn(w, xs);
                    wells += fmt::format(" {}:{:.0f}", well.name, (qw[kOil] + qw[kWater]) * unit::day);
                }
                const auto q = nodeFlows(xs)[i];
                const Scalar real = tableBhp(nodes_[i].vfp_table, upstream, q, node_alq_[i], nodeFractions(i));
                line += fmt::format("\n    p {:.2f}: L {:.0f} ({}), needed {:.2f}, g {:+.3f}",
                                    p / unit::barsa, (q[kOil] + q[kWater]) * unit::day, wells,
                                    real / unit::barsa, (p - real) / unit::barsa);
            }
            out.push_back(fmt::format("  SCAN node {} (real table, upstream {:.3f} bar):{}", nodes_[i].name,
                                      upstream / unit::barsa, line));
        }
        return out;
    }

    State pressures(const State& x) const override
    {
        State p(nodes_.size());
        p[0] = terminal_pressure_;
        for (int i = 1; i <= numNodes(); ++i) { p[i] = x[pIdx(i)]; }
        return p;
    }
    State wellRates(const State& x) const override
    {
        State q(numWells());
        for (int w = 0; w < numWells(); ++w) { q[w] = wellPhaseRatesOwn(w, x)[kOil]; }
        return q;
    }
    std::vector<std::array<Scalar, 3>> wellPhaseRates(const State& x) const override
    {
        std::vector<std::array<Scalar, 3>> q(numWells());
        for (int w = 0; w < numWells(); ++w) { q[w] = wellPhaseRatesOwn(w, x); }
        return q;
    }
    State wellBhps(const State& x) const override
    {
        State bhp(numWells(), Scalar{0});
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            if (hasBhp(w)) {
                bhp[w] = x[bhpIdx(w)];
            } else {
                // From the phase whose rate responds most to bhp (not oil
                // as such: a gas well has none).
                const auto qw = wellPhaseRatesOwn(w, x);
                int p = 0;
                for (int k = 1; k < NP; ++k) {
                    if (std::abs(well.ipr_b[k]) > std::abs(well.ipr_b[p])) { p = k; }
                }
                bhp[w] = (well.ipr_b[p] != Scalar{0}) ? (qw[p] - well.ipr_a[p]) / well.ipr_b[p] : Scalar{0};
            }
        }
        return bhp;
    }

private:
    mutable std::string diag_letters_;   // TEMPORARY: see describeIteration()

    int pIdx(const int node) const { return node - 1; }
    // Only ever called for a node with lambda_slot_[active_node] >= 0: the
    // only way to reach it is via a well in that node's own own_wells (the
    // Group case in wellPhaseRatesOwn()) or the node's own row in residual(),
    // both of which are exactly the two places that only exist because
    // own_wells is non-empty.
    int lambdaIdx(const int active_node) const { return numNodes() + lambda_slot_[active_node]; }
    int bhpIdx(const int w) const { return bhp_col_[w]; }   // see hasBhp()
    /// Well \p w has a bhp unknown: a Thp or Group well, or a switchable
    /// Pinned well (after finalize()).
    bool hasBhp(const int w) const
    {
        return static_cast<std::size_t>(w) < bhp_col_.size() && bhp_col_[w] >= 0;
    }

    /// Every node's (efficiency-scaled) inflow at x, bottom-up: its own wells'
    /// rates plus its children's flows. Index 0 (the terminal) is unused.
    std::vector<std::array<Scalar, NP>> nodeFlows(const State& x) const
    {
        std::vector<std::array<Scalar, NP>> q(nodes_.size());
        for (int i = numNodes(); i >= 1; --i) {
            std::array<Scalar, NP> qi{};
            for (const int w : wells_at_[i]) {
                const auto qw = wellPhaseRatesOwn(w, x);
                for (int p = 0; p < NP; ++p) { qi[p] += wells_[w].efficiency * qw[p]; }
            }
            for (const int c : children_[i]) {
                for (int p = 0; p < NP; ++p) { qi[p] += nodes_[c].efficiency * q[c][p]; }
            }
            q[i] = qi;
        }
        return q;
    }

    /// A tubing-table lookup with its derivatives: the value and d/dthp from
    /// bhp_with_slope_limit() (the partials of the very line the value comes
    /// from), d/dq by automatic differentiation of the same lookup in the three
    /// phase rates, which also carries how the water and gas fractions move
    /// with them. With no limit the lookup is the plain table (the limit can
    /// never trigger), but with the unclipped FLO derivative -- the templated
    /// bhp() clips it at zero, which would describe a different function than
    /// the value on a downward-sloping part of the table.
    /// Explicit WFR/GFR handed to the VFP lookup, and whether they apply
    /// everywhere (fixed) or only below the table's first FLO value -- there
    /// at once, or blended into the flow's own (detail::getLookupFractions()).
    struct LookupFractions
    {
        Scalar wfr = 0;
        Scalar gfr = 0;
        bool fixed = false;
        bool blend = false;
    };

    struct TableDerivatives
    {
        Scalar value = 0;
        Scalar dthp = 0;
        std::array<Scalar, NP> dq{};   // d/d(own positive rate), oil, water, gas
    };
    TableDerivatives tableLookup(const int table, const Scalar thp,
                                 const std::array<Scalar, NP>& q, const Scalar alq,
                                 const std::optional<Scalar> max_slope,
                                 const LookupFractions& f) const
    {
        const Scalar limit = max_slope.value_or(std::numeric_limits<Scalar>::lowest());
        // props_->bhp*() want water, oil, gas and negative-for-production.
        const auto plain = props_->bhp_with_slope_limit(table, -q[kWater], -q[kOil], -q[kGas],
                                                        thp, alq, f.wfr, f.gfr, f.fixed, f.blend,
                                                        limit, flattening_);
        using Eval = DenseAd::Evaluation<Scalar, NP>;
        const Eval aqua = Eval::createVariable(-q[kWater], kWater);
        const Eval liquid = Eval::createVariable(-q[kOil], kOil);
        const Eval vapour = Eval::createVariable(-q[kGas], kGas);
        const Eval ad = props_->bhp_with_slope_limit(table, aqua, liquid, vapour, thp, alq,
                                                     f.wfr, f.gfr, f.fixed, f.blend, limit, flattening_);
        TableDerivatives out;
        out.value = plain.evaluation.value;
        out.dthp = plain.evaluation.dthp;
        for (int p = 0; p < NP; ++p) {
            out.dq[p] = -ad.derivative(p);   // d/dq = -d/d(-q)
        }
        return out;
    }

    /// Precompute the constant derivatives jacobian() needs (called by
    /// finalize()): each well's rates with respect to the unknowns, each
    /// node's inflow from those, bottom-up with efficiencies, and each target
    /// row -- already divided by the row's scale, as residual() does.
    void buildRateDerivatives()
    {
        using Sparse = std::map<int, std::array<Scalar, NP>>;
        std::vector<Sparse> rate(wells_.size());
        for (int w = 0; w < numWells(); ++w) {
            const auto& well = wells_[w];
            // q_p = a_p + b_p * bhp, for every well with a bhp unknown (a
            // Group well's bhp is tied to its node's lambda by its own row).
            if (hasBhp(w)) {
                rate[w][bhpIdx(w)] = well.ipr_b;
            }
        }

        std::vector<Sparse> flow(nodes_.size());
        for (int i = numNodes(); i >= 1; --i) {
            for (const int w : wells_at_[i]) {
                for (const auto& [col, d] : rate[w]) {
                    auto& f = flow[i][col];
                    for (int p = 0; p < NP; ++p) { f[p] += wells_[w].efficiency * d[p]; }
                }
            }
            for (const int c : children_[i]) {
                for (const auto& [col, d] : flow[c]) {
                    auto& f = flow[i][col];
                    for (int p = 0; p < NP; ++p) { f[p] += nodes_[c].efficiency * d[p]; }
                }
            }
        }
        node_flow_jac_.assign(nodes_.size(), {});
        for (std::size_t i = 1; i < nodes_.size(); ++i) {
            node_flow_jac_[i].assign(flow[i].begin(), flow[i].end());
        }

        // Target rows: activeNodeTotal() with the node's own weights, divided
        // by the same scale residual() uses.
        target_jac_.assign(activeNodes_.size(), {});
        for (int k = 0; k < numActiveNodes(); ++k) {
            if (lambda_slot_[k] < 0) {
                continue;
            }
            const auto& a = activeNodes_[k];
            const auto weights = phaseWeights(a.mode, a.resv_coeff);
            const Scalar scale = (a.target > Scalar{0}) ? a.target : Scalar{1};
            std::map<int, Scalar> row;
            std::function<void(int, Scalar)> add = [&](const int node, const Scalar factor) {
                const auto& an = activeNodes_[node];
                auto addWell = [&](const int w, const Scalar eff) {
                    for (const auto& [col, d] : rate[w]) {
                        row[col] += factor * eff * projectOnMode(d, weights) / scale;
                    }
                };
                for (const int w : an.own_wells) { addWell(w, targetEfficiency(w)); }
                for (const auto& [w, eff] : an.member_wells) { addWell(w, eff); }
                for (const auto& [child, eff] : an.active_children) { add(child, factor * eff); }
            };
            add(k, Scalar{1});
            target_jac_[k].assign(row.begin(), row.end());
        }
    }
    bool hasTable(const Node& n) const { return n.vfp_table != NoTable; }

    /// See Well::target_efficiency.
    Scalar targetEfficiency(const int w) const
    {
        return wells_[w].target_efficiency.value_or(wells_[w].efficiency);
    }

    /// Node \p i's table at (upstream, q), flattened if setNodeFlattening().
    Scalar nodeTableBhp(const int i, const Scalar upstream, const std::array<Scalar, NP>& q) const
    {
        if (!node_flattened_[i]) {
            return tableBhp(nodes_[i].vfp_table, upstream, q, node_alq_[i], nodeFractions(i));
        }
        const auto f = nodeFractions(i);
        return props_->bhp_with_slope_limit(nodes_[i].vfp_table, -q[kWater], -q[kOil], -q[kGas],
                                            upstream, node_alq_[i], f.wfr, f.gfr, f.fixed, f.blend,
                                            Scalar{0}, flattening_)
            .evaluation.value;
    }

    std::optional<Scalar> nodeSlopeLimit(const int i) const
    {
        return node_flattened_[i] ? std::optional<Scalar>{Scalar{0}} : std::nullopt;
    }

    Scalar tableBhp(const int table, const Scalar thp, const std::array<Scalar, NP>& q, const Scalar alq,
                    const LookupFractions& f) const
    {
        // props_->bhp*() want water, oil, gas (aqua, liquid, vapour); q here is
        // oil, water, gas (ProdGroupTreeBalancer's order) -- reordered right here,
        // the one place the two conventions meet. Without a slope limit the
        // slope-limited lookup is bhp() bit for bit, and it can blend.
        return props_->bhp_with_slope_limit(table, -q[kWater], -q[kOil], -q[kGas], thp, alq, f.wfr, f.gfr,
                                            f.fixed, f.blend, std::numeric_limits<Scalar>::lowest())
            .evaluation.value;
    }

    /// What a well's tubing lookup is evaluated with: the fractions of its
    /// fixed phase proportions (Well::fractions) at every FLO -- the same as
    /// its rates' own wherever they are defined; without fixed proportions,
    /// the iterate's own, and its explicit ones below the first FLO value.
    LookupFractions wellFractions(const Well& well, const std::array<Scalar, NP>& /*q*/) const
    {
        if (!well.fractions.has_value()) {
            return {well.explicit_fractions[0], well.explicit_fractions[1], false};
        }
        return {(*well.fractions)[0], (*well.fractions)[1], true};
    }

    /// What node \p i's table is evaluated with: the fractions of its own
    /// flow, and below the table's first FLO value its fallback fractions --
    /// blended into its own with setNodeFractionBlend().
    LookupFractions nodeFractions(const int i) const
    {
        const auto& f = node_explicit_fractions_[i];
        return f.has_value() ? LookupFractions{(*f)[0], (*f)[1], false, node_fraction_blend_}
                             : LookupFractions{0, 0, false, node_fraction_blend_};
    }

    /// The phase-rate weights a given target mode measures, in this class's
    /// [oil, water, gas] order -- mirrors ProdGroupTreeBalancer.cpp's
    /// projectOnMode()/modeWeights(), duplicated rather than shared since it
    /// is a two-line function and the two files intentionally don't depend on
    /// each other beyond ProdGroupTreeBalancer's own public header.
    static std::array<Scalar, NP> phaseWeights(const ::Opm::Well::ProducerCMode mode,
                                               const std::array<Scalar, NP>& resv_coeff)
    {
        switch (mode) {
        case ::Opm::Well::ProducerCMode::ORAT: return {1, 0, 0};
        case ::Opm::Well::ProducerCMode::WRAT: return {0, 1, 0};
        case ::Opm::Well::ProducerCMode::GRAT: return {0, 0, 1};
        case ::Opm::Well::ProducerCMode::LRAT: return {1, 1, 0};
        case ::Opm::Well::ProducerCMode::RESV: return resv_coeff;
        default: return {0, 0, 0};
        }
    }
    static Scalar projectOnMode(const std::array<Scalar, NP>& q, const std::array<Scalar, NP>& weights)
    {
        return weights[kOil] * q[kOil] + weights[kWater] * q[kWater] + weights[kGas] * q[kGas];
    }

    /// Invert q_p = ipr_a[p] + ipr_b[p]*bhp, projected onto `weights`, for the
    /// bhp that gives target on that projection -- closed form since the
    /// projection of an affine function is affine. Used for every one of the
    /// five modes phaseWeights() can return, not just a single phase.
    static Scalar bhpFromTarget(const Well& well, const std::array<Scalar, NP>& weights, const Scalar target)
    {
        const Scalar a = projectOnMode(well.ipr_a, weights);
        const Scalar b = projectOnMode(well.ipr_b, weights);
        return (b != Scalar{0}) ? (target - a) / b : Scalar{0};
    }

    /// The bound of \p well's own limits on its bhp (branch O,
    /// setWellSwitching()) and the limit that attains it: the highest of the
    /// bhps at which its IPR meets a rate limit, measured in that limit's
    /// mode, and its BHP limit (mode BHP). Every mode's rate is affine in the
    /// bhp; a limit in a mode whose rate does not fall with the bhp gives no
    /// bound. nullopt: no own limits known, or none gives a bound.
    static std::optional<OwnBound> ownBound(const Well& well)
    {
        if (!well.own_limits.has_value()) {
            return std::nullopt;
        }
        const auto& limits = *well.own_limits;
        std::optional<OwnBound> out;
        const auto take = [&out](const Scalar bhp, const ::Opm::Well::ProducerCMode mode) {
            if (!out.has_value() || bhp > out->bhp) {
                out = OwnBound{bhp, mode};
            }
        };
        for (const auto& [mode, limit] : limits.rates) {
            const auto weights = phaseWeights(mode, limits.resv_coeff);
            const Scalar b = projectOnMode(well.ipr_b, weights);
            if (b < Scalar{0}) {
                take((limit - projectOnMode(well.ipr_a, weights)) / b, mode);
            }
        }
        if (limits.bhp.has_value()) {
            take(*limits.bhp, ::Opm::Well::ProducerCMode::BHP);
        }
        return out;
    }

    /// The bhp at which every phase's IPR rate is exactly zero -- see
    /// Well::bhp_shutin's own doc comment. Picks the phase with the largest
    /// |ipr_b| to invert, for robustness against a phase that happens to
    /// carry a near-zero (but not exactly zero) coefficient; the constant-
    /// fraction IPR assumption this whole design already relies on (see
    /// groups_and_network_clean.md) means every active phase agrees on this
    /// bhp anyway, so which one is used is only a numerical-conditioning
    /// choice, not a modeling one.
    static Scalar shutInBhp(const Well& well)
    {
        int best = 0;
        for (int p = 1; p < NP; ++p) {
            if (std::abs(well.ipr_b[p]) > std::abs(well.ipr_b[best])) {
                best = p;
            }
        }
        return (well.ipr_b[best] != Scalar{0}) ? -well.ipr_a[best] / well.ipr_b[best] : Scalar{0};
    }

    const VFPProdProperties<Scalar>* props_;
    std::vector<Node> nodes_{Node{}};   // index 0: the terminal (parent == -1)
    std::vector<Scalar> node_alq_{Scalar{0}};   // parallel to nodes_; see addNode()
    std::vector<bool> node_flattened_{false};   // parallel to nodes_; see setNodeFlattening()
    std::vector<std::optional<std::array<Scalar, 2>>> node_explicit_fractions_{std::nullopt};   // see setNodeExplicitFractions()
    bool node_fraction_blend_ = false;         // see setNodeFractionBlend()
    detail::Flattening flattening_ = detail::Flattening::Interval;   // see setFlattening()
    bool well_switching_ = false;                // see setWellSwitching()
    // Set by finalize(), updated by updateControls() (setWellSwitching()):
    // which wells switch, which are on their group share (G) or their own
    // limits (O; neither: T), the branches each has, its own bound,
    // each Active node's wells that can be on the share, its clamp slope,
    // its lagged lambda_sat and its piece.
    std::vector<bool> switchable_;
    std::vector<bool> on_group_;
    std::vector<bool> on_own_;
    std::vector<bool> has_thp_branch_;     // also every Thp well
    std::vector<bool> has_group_branch_;   // switchable wells only
    std::vector<std::optional<OwnBound>> own_bound_;   // see ownBound()
    struct GroupMember { int well; Scalar efficiency; };
    std::vector<std::vector<GroupMember>> group_members_;
    std::vector<Scalar> clamp_slope_;
    std::vector<Scalar> lambda_sat_;
    std::vector<GroupPiece> group_piece_;
    // A switchable well's rates at the higher of its THP and own bounds
    // (lambda_sat), and the bhp of its THP bound (updateControls()).
    std::vector<std::array<Scalar, NP>> other_bound_q_;
    std::vector<Scalar> thp_bound_bhp_;
    bool node_fallback_from_wells_ = false;    // see setNodeFallbackFromWells()
    std::vector<std::optional<Scalar>> fixed_pressure_{std::nullopt};   // parallel to nodes_; see setFixedPressure()
    std::vector<Well> wells_;
    std::vector<ActiveNode> activeNodes_;
    Scalar terminal_pressure_ = 0;

    // Set by finalize(): lambda_slot_[k] is k's position in the lambda block
    // of the state vector, or -1 if k has no lambda unknown at all (empty
    // own_wells -- see finalize()'s own comment).
    std::vector<int> lambda_slot_;
    int num_lambdas_ = 0;

    // Set by finalize() (sized, all false) and updateControls() (updated
    // every iterate): thp_capped_[w] is only meaningful for a Thp-kind well,
    // true once its current bhp has reached bhp_shutin -- see that field's
    // own doc comment and residual()'s use of it.
    std::vector<bool> thp_capped_;

    // Set by finalize(): wells feeding each node, each node's children, each
    // well's Thp column (-1 if not Thp), and the constant derivatives
    // jacobian() uses (see buildRateDerivatives()).
    std::vector<std::vector<int>> wells_at_;
    std::vector<std::vector<int>> children_;
    std::vector<int> bhp_col_;   // see bhpIdx()
    int num_bhp_ = 0;
    std::vector<std::vector<std::pair<int, std::array<Scalar, NP>>>> node_flow_jac_;
    std::vector<std::vector<std::pair<int, Scalar>>> target_jac_;
    bool analytic_jacobian_ = false;
};

} // namespace Opm::NetworkSolve

#endif // OPM_NETWORK_GROUP_TREE_SYSTEM_HEADER_INCLUDED
