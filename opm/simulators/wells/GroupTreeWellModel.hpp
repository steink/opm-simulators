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
#ifndef OPM_GROUP_TREE_WELL_MODEL_HEADER_INCLUDED
#define OPM_GROUP_TREE_WELL_MODEL_HEADER_INCLUDED

#include <opm/simulators/wells/NetworkSolve.hpp>
#include <opm/simulators/wells/VFPProdProperties.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Units/Units.hpp>
#include <opm/material/densead/Evaluation.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

namespace Opm::NetworkSolve {

/// What the well model gathers about a producer for the group-tree network
/// solve (gatherWellNetworkDataForGroupTree()): the physical/network-side
/// facts that ProdGroupTreeBalancer's FlatNetworkInput has no way to know,
/// since it only ever sees the group tree, not the network topology: which
/// network node the well feeds into (must already be in the system via
/// GroupTreeSystem::addNode()), its tubing curve, and its own network-branch
/// efficiency (WEFAC as the *network* topology sees it -- a separate scaling
/// from a FlatWellShare/FlatChildRef's efficiency, which is cumulative up the
/// *group* tree; the two trees need not coincide, so in general these differ).
/// One entry per well named anywhere in the FlatNetworkInput passed to
/// GroupTreeSystem::populateFromFlatNetwork(). GroupTreeWellCurves::model()
/// builds a well's GroupTreeWellModel from it.
template<class Scalar>
struct GroupTreeWellData
{
    static constexpr int NP = 3;   // oil, water, gas

    int node = 0;
    Scalar efficiency = 1;
    int vfp_table = NoTable;
    Scalar alq = 0;
    Scalar vfp_dp = 0;   // see GroupTreeWellModel::vfp_dp
    Scalar wvfpdp_dp = 0;   // see GroupTreeWellModel::wvfpdp_dp
    Scalar wvfpdp_fp = 1;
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
    // GroupTreeWellCurves::applyPhaseShare(). Unset: per-phase IPRs as given.
    std::optional<std::array<Scalar, NP>> phase_share;
    // See GroupTreeWellModel::explicit_fractions, GroupTreeSystem::Well::reference_q.
    std::array<Scalar, 2> explicit_fractions{};
    // The well's own tubing lookup uses explicit_fractions: 0 not at all
    // (the fractions of its rates), 1 below the table's first FLO value,
    // 2 at every FLO (WVFPEXP, or the well's own switch to explicit
    // lookups). Affects the lookup only, never the phase rates.
    int explicit_lookup = 0;
    std::array<Scalar, NP> reference_q{};
    // The well's current bhp, if it flows (0 otherwise): where a Thp
    // well starts (GroupTreeSystem::Well::start_bhp).
    Scalar bhp = 0;
};

/// The model of one producer that the group-tree network solve uses, frozen
/// for a solve: its IPR (q_p = ipr_a[p] + ipr_b[p] * bhp, production
/// positive, [oil, water, gas]), its tubing curve (table, ALQ, lookup
/// fractions, slope limit, datum correction, WVFPDP) and its own limits. What
/// needs no tables is here; the lookups, the operating point at a THP and the
/// THP bound are GroupTreeWellCurves's. GroupTreeSystem::Well adds the well's
/// role in the solve (node, kind, Active node, guide rate, ...).
template<class Scalar>
struct GroupTreeWellModel
{
    static constexpr int NP = 3;                    // oil, water, gas
    static constexpr int kOil = 0, kWater = 1, kGas = 2;   // ProdGroupTreeBalancer's order

    /// A well's own limits (GroupTreeSystem::checkCategorization(),
    /// own_limits), in SI units.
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

    // In GroupTreeSystem, Group and Thp wells need the tubing/IPR data to
    // fill in bhp and the other two phases; Pinned ones do not (their q is
    // already fully known).
    int vfp_table = NoTable;
    Scalar alq = 0;
    // The tubing table's datum depth vs. the well's reference depth: the
    // well's bhp is the table's value minus this (as in the well's own
    // solve and NetworkProductionSystem). Where the well has a THP row.
    Scalar vfp_dp = 0;
    // The well's WVFPDP (Well::getWVFPDP()), its adjustment and loss scaling
    // factor: with T the table's bhp at THP thp, the well's bhp is
    // T + wvfpdp_dp + (wvfpdp_fp - 1) * (T - thp) - vfp_dp, as in the well's
    // own solve (WellBhpThpCalculator::calculateBhpFromThp()) --
    // bhpFromTable(). Where the well has a THP row.
    Scalar wvfpdp_dp = 0;
    Scalar wvfpdp_fp = 1;
    std::array<Scalar, NP> ipr_a{};
    std::array<Scalar, NP> ipr_b{};   // q_p = ipr_a[p] + ipr_b[p] * bhp

    // The bhp at which every phase's IPR rate is exactly zero (the
    // reservoir's own shut-in pressure, shutInBhp()). In GroupTreeSystem: set
    // by finalize() for Thp and switchable wells, not by the caller. A Newton
    // step is never allowed to push the well's bhp past it (limitStep()):
    // beyond this point every phase rate is negative, which is not a real
    // operating point for a production well and is not something the tubing
    // table is meaningful for either. Once the *current* iterate sits at or
    // past it, updateControls() switches this well's own row to
    // bhp - bhp_shutin = 0 (decoupled from thp) instead of the usual
    // tubing-curve equation -- see residual().
    Scalar bhp_shutin = 0;

    // Where the well has a THP row, and optional even then: Part 3's cliff
    // protection (GroupTreeWellCurves::iprSlopeLimit()), as the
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
    // GroupTreeSystem::thpWellResidualRow().
    std::optional<Scalar> ipr_slope_limit;

    // Set by GroupTreeWellCurves::applyPhaseShare(): the water and gas
    // fractions (the table's WFR and GFR) of the well's fixed phase
    // proportions, which its tubing lookups use at every FLO. Unset: the
    // fractions of the iterate's own rates, and explicit_fractions below the
    // table's first FLO value (as in the well's own solve).
    std::optional<std::array<Scalar, 2>> fractions;
    std::array<Scalar, 2> explicit_fractions{};

    // Its own limits (unset: none known), for switching a well between group
    // share, THP and its own limits inside the solve (per_well_switching.md,
    // GroupTreeSystem::setWellSwitching()), set by setSwitchingData().
    std::optional<IndividualLimits> own_limits;

    /// The well's bhp from its table's bhp \p table at THP \p thp: the datum
    /// correction and WVFPDP (see wvfpdp_dp). Its derivatives:
    /// d/d(table) = wvfpdp_fp, d/dthp = 1 - wvfpdp_fp (bhpFromTableDthp()).
    Scalar bhpFromTable(const Scalar table, const Scalar thp) const
    {
        return table + wvfpdp_dp + (wvfpdp_fp - 1) * (table - thp) - vfp_dp;
    }

    /// d(bhpFromTable())/dthp, with the table's own d/dthp \p table_dthp.
    Scalar bhpFromTableDthp(const Scalar table_dthp) const
    {
        return wvfpdp_fp * table_dthp + (1 - wvfpdp_fp);
    }

    /// The rates on the IPR at \p bhp.
    std::array<Scalar, NP> ratesAt(const Scalar bhp) const
    {
        std::array<Scalar, NP> q{};
        for (int ph = 0; ph < NP; ++ph) { q[ph] = ipr_a[ph] + ipr_b[ph] * bhp; }
        return q;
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
    Scalar bhpFromTarget(const std::array<Scalar, NP>& weights, const Scalar target) const
    {
        const Scalar a = projectOnMode(ipr_a, weights);
        const Scalar b = projectOnMode(ipr_b, weights);
        return (b != Scalar{0}) ? (target - a) / b : Scalar{0};
    }

    /// The bound of the own limits on the bhp (branch O,
    /// GroupTreeSystem::setWellSwitching()) and the limit that attains it:
    /// the highest of the bhps at which the IPR meets a rate limit, measured
    /// in that limit's mode, and the BHP limit (mode BHP). Every mode's rate
    /// is affine in the bhp; a limit in a mode whose rate does not fall with
    /// the bhp gives no bound. nullopt: no own limits known, or none gives a
    /// bound.
    std::optional<OwnBound> ownBound() const
    {
        if (!own_limits.has_value()) {
            return std::nullopt;
        }
        const auto& limits = *own_limits;
        std::optional<OwnBound> out;
        const auto take = [&out](const Scalar bhp, const ::Opm::Well::ProducerCMode mode) {
            if (!out.has_value() || bhp > out->bhp) {
                out = OwnBound{bhp, mode};
            }
        };
        for (const auto& [mode, limit] : limits.rates) {
            const auto weights = phaseWeights(mode, limits.resv_coeff);
            const Scalar b = projectOnMode(ipr_b, weights);
            if (b < Scalar{0}) {
                take((limit - projectOnMode(ipr_a, weights)) / b, mode);
            }
        }
        if (limits.bhp.has_value()) {
            take(*limits.bhp, ::Opm::Well::ProducerCMode::BHP);
        }
        return out;
    }

    /// The bhp at which every phase's IPR rate is exactly zero -- see
    /// bhp_shutin's own doc comment. Picks the phase with the largest
    /// |ipr_b| to invert, for robustness against a phase that happens to
    /// carry a near-zero (but not exactly zero) coefficient; the constant-
    /// fraction IPR assumption this whole design already relies on (see
    /// groups_and_network_clean.md) means every active phase agrees on this
    /// bhp anyway, so which one is used is only a numerical-conditioning
    /// choice, not a modeling one.
    Scalar shutInBhp() const
    {
        int best = 0;
        for (int p = 1; p < NP; ++p) {
            if (std::abs(ipr_b[p]) > std::abs(ipr_b[best])) {
                best = p;
            }
        }
        return (ipr_b[best] != Scalar{0}) ? -ipr_a[best] / ipr_b[best] : Scalar{0};
    }
};

/// GroupTreeWellModel against the tubing tables: building a well's model from
/// its gathered data, its tubing lookups (slope-limited where the model says
/// so, flattened as \p flattening says), its operating point at a THP and its
/// THP bound. Cheap to construct (a pointer and an option); GroupTreeSystem
/// makes one whenever it needs it.
template<class Scalar>
class GroupTreeWellCurves
{
public:
    using Model = GroupTreeWellModel<Scalar>;
    static constexpr int NP = Model::NP;
    static constexpr int kOil = Model::kOil, kWater = Model::kWater, kGas = Model::kGas;

    GroupTreeWellCurves(const VFPProdProperties<Scalar>& props, const detail::Flattening flattening)
        : props_(&props)
        , flattening_(flattening)
    {}

    /// The model of a well from its gathered data \p wd: its IPR (\p trial:
    /// its trial IPR, for a reopen candidate), tubing data and explicit
    /// fractions, with its phase shares (applyPhaseShare()) and explicit
    /// lookup (applyExplicitLookup()) applied. Its shut-in bhp, slope limit
    /// and own limits are left to the caller.
    Model model(const GroupTreeWellData<Scalar>& wd, const bool trial = false) const
    {
        Model m;
        m.vfp_table = wd.vfp_table;
        m.alq = wd.alq;
        m.vfp_dp = wd.vfp_dp;
        m.wvfpdp_dp = wd.wvfpdp_dp;
        m.wvfpdp_fp = wd.wvfpdp_fp;
        m.ipr_a = trial ? wd.trial_ipr_a : wd.ipr_a;
        m.ipr_b = trial ? wd.trial_ipr_b : wd.ipr_b;
        m.explicit_fractions = wd.explicit_fractions;
        if (wd.phase_share.has_value()) {
            applyPhaseShare(m, *wd.phase_share);
        }
        applyExplicitLookup(m, wd.explicit_lookup);
        return m;
    }

    /// Give \p well one IPR in its table's FLO with fixed phase proportions:
    /// FLO = a_FLO + b_FLO * bhp (the per-phase coefficients combined as the
    /// table's FLO combines rates) and q_p = share[p] * FLO, with share the
    /// phase rates per unit of FLO. Its rates, its node's flow and its tubing
    /// lookups (Model::fractions) then all have one composition at every bhp,
    /// so the FLO-based slope limit keeps its row monotone, and all phases
    /// reach zero at one shut-in bhp. The price is that the composition does
    /// not change with the rate, as the well's own inflow can -- the outer
    /// rounds correct it from a new start point.
    void applyPhaseShare(Model& well, const std::array<Scalar, NP>& share) const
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
    /// FLO (GroupTreeWellData::explicit_lookup == 2): explicit_fractions. Below
    /// the first FLO value only (== 1), the fixed fractions of its shares are
    /// kept: switching to the explicit ones at that FLO value would put a jump
    /// into the curve the network solve works on.
    static void applyExplicitLookup(Model& well, const int explicit_lookup)
    {
        if (explicit_lookup == 2) {
            well.fractions = well.explicit_fractions;
        }
    }

    /// Well \p well's IPR gives a FLO that falls with its bhp.
    bool falls(const Model& well) const
    {
        const auto& table = props_->getTable(well.vfp_table);
        return detail::getFlo(table, well.ipr_b[kWater], well.ipr_b[kOil], well.ipr_b[kGas]) < Scalar{0};
    }

    /// The steepest d(bhp)/d(FLO) \p well's tubing curve may have before
    /// bhp_with_slope_limit() flattens it -- the well's own IPR slope in that
    /// same sense, with a margin. Along the IPR, FLO = flo(ipr_a + ipr_b*bhp),
    /// and flo() is a selection/sum of the phase rates, so d(FLO)/d(bhp) is
    /// just flo(ipr_b) -- negative for a producer, hence a negative limit.
    /// The limit is on the table's curve, which WVFPDP scales by wvfpdp_fp
    /// in the well's bhp (Model::bhpFromTable()): divided by that factor.
    ///
    /// The margin is relative rather than an absolute pressure-per-rate
    /// epsilon: a curve exactly parallel to the IPR admits no unique crossing
    /// either, and "within 5% of the IPR's own slope" scales with the well
    /// instead of needing to be tuned per deck -- and needs no unit
    /// conversion to get wrong. nullopt for a well whose own phase mix
    /// registers as no FLO at all on this table: nothing to limit against, so
    /// it keeps the unflattened curve.
    std::optional<Scalar> iprSlopeLimit(const Model& well) const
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
        const Scalar fp = (well.wvfpdp_fp > Scalar{0}) ? well.wvfpdp_fp : Scalar{1};
        return margin / (fp * dflo_dbhp);
    }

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

    /// What a well's tubing lookup is evaluated with: the fractions of its
    /// fixed phase proportions (Model::fractions) at every FLO -- the same as
    /// its rates' own wherever they are defined; without fixed proportions,
    /// the iterate's own, and its explicit ones below the first FLO value.
    static LookupFractions wellFractions(const Model& well)
    {
        if (!well.fractions.has_value()) {
            return {well.explicit_fractions[0], well.explicit_fractions[1], false};
        }
        return {(*well.fractions)[0], (*well.fractions)[1], true};
    }

    /// A tubing-table lookup with its derivatives: the value and d/dthp from
    /// bhp_with_slope_limit() (the partials of the very line the value comes
    /// from), d/dq by automatic differentiation of the same lookup in the three
    /// phase rates, which also carries how the water and gas fractions move
    /// with them. With no limit the lookup is the plain table (the limit can
    /// never trigger), but with the unclipped FLO derivative -- the templated
    /// bhp() clips it at zero, which would describe a different function than
    /// the value on a downward-sloping part of the table.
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

    /// A plain tubing-table lookup (no slope limit) at (thp, q).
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

    /// The well's own tubing curve at (thp, q), flattened against its own
    /// IPR where Model::ipr_slope_limit says to -- see that field. Without a
    /// limit set this is exactly tableBhp(), reported as Unflattened.
    detail::SlopeLimitedEvaluation<Scalar>
    slopeLimitedBhp(const Model& well, const Scalar thp, const std::array<Scalar, NP>& q) const
    {
        // props_->bhp*() want water, oil, gas (aqua, liquid, vapour) and
        // negative-for-production; q here is oil, water, gas and positive --
        // the same two conversions tableBhp() makes, at the same one place.
        if (!well.ipr_slope_limit.has_value()) {
            detail::SlopeLimitedEvaluation<Scalar> plain;
            plain.evaluation.value = tableBhp(well.vfp_table, thp, q, well.alq, wellFractions(well));
            return plain;
        }
        const auto f = wellFractions(well);
        return props_->bhp_with_slope_limit(well.vfp_table, -q[kWater], -q[kOil], -q[kGas],
                                            thp, well.alq, f.wfr, f.gfr, f.fixed, f.blend,
                                            *well.ipr_slope_limit, flattening_);
    }

    /// \p well's operating point with its THP at \p p: the root of its row on
    /// the slope-limited tubing curve, or its shut-in cap, rates zero, where
    /// it cannot lift at \p p. Its bhp and its rates ([oil, water, gas],
    /// production positive). Uses well.bhp_shutin and well.ipr_slope_limit.
    std::pair<Scalar, std::array<Scalar, NP>> operatingPointAtThp(const Model& well, const Scalar p) const
    {
        const auto row = [&](const Scalar bhp) {
            const auto t = slopeLimitedBhp(well, p, well.ratesAt(bhp));
            return bhp - well.bhpFromTable(t.evaluation.value, p);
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
        auto q = well.ratesAt(bhp);
        for (auto& v : q) { v = std::max(v, Scalar{0}); }
        return {bhp, q};
    }

    /// \p well's THP bound at node pressure \p p: the root of its row on its
    /// slope-limited tubing curve, as operatingPointAtThp() finds it, here by
    /// Newton within a bracket from \p start (a previous bound's bhp, else
    /// just below shut-in); its rates there (production positive), and the
    /// bhp's derivative in p, dthp / (1 - dT/dbhp) by the implicit function
    /// theorem on the row. Capped, where it cannot lift at p: the shut-in
    /// bhp, rates and derivative zero. Uses well.bhp_shutin and
    /// well.ipr_slope_limit.
    struct ThpBound
    {
        Scalar bhp = 0;
        std::array<Scalar, NP> q{};
        Scalar dbhp_dp = 0;
        bool capped = false;
    };
    ThpBound thpBound(const Model& well, const Scalar p, const std::optional<Scalar> start = std::nullopt) const
    {
        // The row bhp - bhpFromTable(T~(p, q(bhp)), p), which rises with bhp on
        // the slope-limited curve, its slope and its derivative in p.
        struct Point { Scalar row; Scalar slope; Scalar dp; };
        const auto at = [&](const Scalar bhp) {
            const auto q = well.ratesAt(bhp);
            const auto t = tableLookup(well.vfp_table, p, q, well.alq, well.ipr_slope_limit,
                                       wellFractions(well));
            const Scalar dtable_dbhp = t.dq[kOil] * well.ipr_b[kOil]
                + t.dq[kWater] * well.ipr_b[kWater] + t.dq[kGas] * well.ipr_b[kGas];
            return Point{bhp - well.bhpFromTable(t.value, p),
                         Scalar{1} - well.wvfpdp_fp * dtable_dbhp,
                         -well.bhpFromTableDthp(t.dthp)};
        };
        ThpBound out;
        Scalar hi = well.bhp_shutin - Scalar{1e-3} * unit::barsa;
        if (at(hi).row <= Scalar{0}) {
            out.bhp = well.bhp_shutin;
            out.capped = true;
        } else {
            // row(lo) <= 0 < row(hi) once lo is known; until then lo is the
            // floor operatingPointAtThp() searches down to.
            const Scalar floor = unit::barsa;
            const Scalar tol = Scalar{1e-9} * unit::barsa;
            Scalar lo = floor;
            bool lo_known = false;
            Scalar bhp = start.has_value() ? std::clamp(*start, floor, hi) : hi;
            Point pt = at(bhp);
            for (int it = 0; it < 100; ++it) {
                (pt.row > Scalar{0} ? hi : lo) = bhp;
                lo_known = lo_known || !(pt.row > Scalar{0});
                if (std::abs(pt.row) <= tol || (lo_known && hi - lo <= tol)
                    || (!lo_known && bhp <= floor)) {
                    // The last: the root is below the floor, which is kept,
                    // as operatingPointAtThp() keeps it.
                    break;
                }
                Scalar next = (pt.slope > Scalar{0}) ? bhp - pt.row / pt.slope : lo;
                if (!(next > lo && next < hi)) {
                    next = lo_known ? Scalar{0.5} * (lo + hi) : lo;
                }
                bhp = next;
                pt = at(bhp);
            }
            out.bhp = bhp;
            out.q = well.ratesAt(bhp);
            for (auto& v : out.q) { v = std::max(v, Scalar{0}); }
            // row(b(p), p) = 0: db/dp = -(drow/dp) / (drow/dbhp).
            out.dbhp_dp = (pt.slope > Scalar{0}) ? -pt.dp / pt.slope : Scalar{0};
        }
        return out;
    }

    /// What \p well's tubing can lift with its THP at \p p: its operating
    /// point on its IPR and its tubing curve (operatingPointAtThp(), with the
    /// model's shut-in bhp and slope limit). A point found only on the
    /// flattened curve (on_real_curve false) is not one the well can operate
    /// at: it cannot lift at \p p. nullopt for a well without a table or
    /// without an IPR whose FLO falls with bhp.
    struct WellCapacity
    {
        Scalar bhp = 0;
        std::array<Scalar, NP> q{};   // production positive, [oil, water, gas]
        bool on_real_curve = true;
    };
    std::optional<WellCapacity> capacityAtThp(const Model& well, const Scalar p) const
    {
        if (well.vfp_table == NoTable || !falls(well)) {
            return std::nullopt;
        }
        WellCapacity out;
        std::tie(out.bhp, out.q) = operatingPointAtThp(well, p);
        out.on_real_curve = !well.ipr_slope_limit.has_value()
            || slopeLimitedBhp(well, p, out.q).limit == detail::SlopeLimit::Unflattened;
        return out;
    }

    /// The bound on \p well's bhp with its THP at \p p and no group share:
    /// max(b_T(p), b_O), the higher of its THP bound (thpBound()) and the
    /// bound of its own limits (Model::ownBound()), as GroupTreeSystem's row
    /// for a well on those two branches has it (setContinuousRows()). The
    /// limit that attains it (THP, or the own bound's mode; THP on a tie),
    /// the rates there (production positive) and whether the THP bound is
    /// capped (the well cannot lift at \p p). Uses well.bhp_shutin,
    /// well.ipr_slope_limit and well.own_limits.
    struct Bound
    {
        Scalar bhp = 0;
        std::array<Scalar, NP> q{};
        ::Opm::Well::ProducerCMode mode = ::Opm::Well::ProducerCMode::THP;
        bool capped = false;
    };
    Bound bound(const Model& well, const Scalar p) const
    {
        const auto t = thpBound(well, p);
        Bound out{t.bhp, t.q, ::Opm::Well::ProducerCMode::THP, t.capped};
        if (const auto own = well.ownBound(); own.has_value() && own->bhp > t.bhp) {
            out.bhp = own->bhp;
            out.q = well.ratesAt(own->bhp);
            for (auto& v : out.q) { v = std::max(v, Scalar{0}); }
            out.mode = own->mode;
        }
        return out;
    }

private:
    const VFPProdProperties<Scalar>* props_;
    detail::Flattening flattening_;
};

} // namespace Opm::NetworkSolve

#endif // OPM_GROUP_TREE_WELL_MODEL_HEADER_INCLUDED
