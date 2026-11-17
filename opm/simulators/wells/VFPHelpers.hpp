/*
  Copyright 2015 SINTEF ICT, Applied Mathematics.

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


#ifndef OPM_AUTODIFF_VFPHELPERS_HPP_
#define OPM_AUTODIFF_VFPHELPERS_HPP_

#include <array>
#include <functional>
#include <map>
#include <vector>
#include <optional>
#include <utility>

/**
 * This file contains a set of helper functions used by VFPProd / VFPInj.
 */
namespace Opm {

class VFPInjTable;
class VFPProdTable;

namespace detail {

/**
 * An "ADB-like" structure with a single value and a set of derivatives
 */
template<class Scalar>
struct VFPEvaluation
{
    VFPEvaluation() : value(0.0), dthp(0.0), dwfr(0.0), dgfr(0.0), dalq(0.0), dflo(0.0) {};
    Scalar value;
    Scalar dthp;
    Scalar dwfr;
    Scalar dgfr;
    Scalar dalq;
    Scalar dflo;
};

template<class Scalar>
VFPEvaluation<Scalar> operator+(VFPEvaluation<Scalar> lhs, const VFPEvaluation<Scalar>& rhs);
template<class Scalar>
VFPEvaluation<Scalar> operator-(VFPEvaluation<Scalar> lhs, const VFPEvaluation<Scalar>& rhs);
template<class Scalar>
VFPEvaluation<Scalar> operator*(Scalar lhs, const VFPEvaluation<Scalar>& rhs);

/**
 * What a slope-limited lookup (VFPHelpers::interpolateWithSlopeLimit(),
 * VFPProdProperties::bhp_with_slope_limit()) had to do to keep the tubing
 * curve flatter than the well's own IPR.
 *
 * A production tubing curve is U-shaped in FLO: falling on the low-rate,
 * liquid-loading branch, then rising once friction dominates. Where it falls
 * faster than the well's own IPR, the two can cross more than once and the
 * well has no stable operating point there. A slope-limited lookup replaces
 * that stretch with the linear extrapolation of the first interval flat
 * enough to guarantee a single crossing.
 */
enum class SlopeLimit
{
    //! Left alone: this interval is already flatter than the IPR, so the
    //! result is exactly what the plain lookup would have given.
    Unflattened,
    //! Flattened, with the steep run reaching the first FLO interval -- the
    //! ordinary U-shaped case, where the construction is continuous in FLO.
    Bridged,
    //! Flattened, but the steep run starts above the first interval: some
    //! interval below this one is flat, so the curve is not U-shaped and the
    //! flattened curve has a jump somewhere below this FLO. Still returned,
    //! since the local value is as good as in the Bridged case, but the
    //! caller should not trust a solve that converged here.
    NonMonotone,
    //! No interval up to the end of the FLO axis is flat enough; the slope is
    //! pinned at the limit itself. The table and this well's IPR cannot be
    //! reconciled anywhere on the axis.
    Clamped,
};

/**
 * How a slope-limited lookup flattens a curve that falls more steeply than its
 * limit s (VFPHelpers::interpolateWithSlopeLimit()).
 */
enum class Flattening
{
    //! Per FLO interval: a run of intervals steeper than s is replaced by the
    //! backward extrapolation of the next interval that is not. Decided at the
    //! query's THP and fractions, so the curve jumps where an interval's slope
    //! crosses s as these change.
    Interval,
    //! The lower envelope E(q) = min over q' >= q of T(q') + |s| (q' - q), with
    //! q' up to the last FLO value: continuous in every argument, nowhere
    //! steeper than s, and the table itself where no point further up the
    //! axis lies below that line. Flagged Bridged wherever it lies below the
    //! table.
    Envelope,
};

/**
 * A slope-limited lookup's value and derivatives, plus what it had to do.
 */
template<class Scalar>
struct SlopeLimitedEvaluation
{
    VFPEvaluation<Scalar> evaluation{};
    SlopeLimit limit{SlopeLimit::Unflattened};
};

/**
 * Where a well stops being able to lift: see VFPHelpers::maxFlowingThp().
 */
template<class Scalar>
struct MaxFlowingThp
{
    /// The well can flow at the table's lowest THP. If not, nothing below
    /// is meaningful: the well cannot operate anywhere within the table.
    bool flows{false};
    /// The well can still flow at the table's highest THP: thp is then that
    /// value, a lower bound on the true maximum the table cannot resolve.
    bool capped{false};
    /// The highest THP at which the well can flow.
    Scalar thp{0};
    /// The operating point there: FLO along the table's own (positive) axis,
    /// and the well's bhp on its IPR. At an interior maximum this is where
    /// the IPR just touches the tubing curve; its rate is the lowest stable
    /// rate the well can have.
    Scalar flo{0};
    Scalar bhp{0};
};

/**
 * Helper struct for linear interpolation
 */
template<class Scalar>
struct InterpData
{
    InterpData() : ind_{0, 0}, inv_dist_(0.0), factor_(0.0) {}
    int ind_[2]; //[First element greater than or equal to value, Last element smaller than or equal to value]
    Scalar inv_dist_; // 1 / distance between the two end points of the segment. Used to calculate derivatives and uses 1.0 / 0.0 = 0.0 as a convention
    Scalar factor_; // Interpolation factor
};

/**
 * Computes the flo parameter according to the flo_type_
 * for production tables
 * @return Production rate of oil, gas or liquid.
 */
template <typename T>
T getFlo(const VFPProdTable& table,
         const T& aqua,
         const T& liquid,
         const T& vapour);

/**
 * Computes the flo parameter according to the flo_type_
 * for injection tables
 * @return Production rate of oil, gas or liquid.
 */
template <typename T>
T getFlo(const VFPInjTable& table,
         const T& aqua,
         const T& liquid,
         const T& vapour);

/**
 * Computes the wfr parameter according to the wfr_type_
 * @return Production rate of oil, gas or liquid.
 */
template <typename T>
T getWFR(const VFPProdTable& table,
         const T& aqua,
         const T& liquid,
         const T& vapour);

/**
 * Computes the gfr parameter according to the gfr_type_
 * @return Production rate of oil, gas or liquid.
 */
template <typename T>
T getGFR(const VFPProdTable& table,
         const T& aqua,
         const T& liquid,
         const T& vapour);

/**
 * The phase rates [water, oil, gas] (positive) of unit FLO whose WFR and GFR
 * in \p table are \p wfr and \p gfr, or nullopt if no non-negative rates have
 * them.
 */
template <typename Scalar>
std::optional<std::array<Scalar, 3>> getRatesOfFractions(const VFPProdTable& table,
                                                         const Scalar wfr,
                                                         const Scalar gfr);

/**
 * The (WFR, GFR) a production table is looked up with at the phase rates
 * \p aqua, \p liquid, \p vapour (negative for production): the rates' own,
 * and \p explicit_wfr, \p explicit_gfr with \p use_vfpexplicit or below the
 * table's first FLO value.
 *
 * With \p blend, below a positive first FLO value the fractions are those of
 * the rates' own composition mixed with the explicit fractions' one
 * (getRatesOfFractions()), the own share rising as a smoothstep in FLO from 0
 * at zero flow to 1 at the first FLO value: the fractions then go
 * continuously, with a continuous derivative that is zero at both ends, from
 * the explicit ones at zero flow to the rates' own at the first FLO value
 * instead of jumping there. With a first FLO value of zero or less the
 * explicit fractions apply at zero flow only, and where no rates have the
 * explicit fractions the switch at the first FLO value is kept.
 */
template <typename T, typename Scalar>
std::pair<T, T> getLookupFractions(const VFPProdTable& table,
                                   const T& aqua,
                                   const T& liquid,
                                   const T& vapour,
                                   const Scalar explicit_wfr,
                                   const Scalar explicit_gfr,
                                   const bool use_vfpexplicit,
                                   const bool blend);

/**
 * Returns the table from the map if found, or throws an exception
 */
template <typename T>
const T& getTable(const std::map<int, std::reference_wrapper<const T>>& tables, int table_id);

/**
 * Check whether we have a table with the table number
 */
template <typename T>
bool hasTable(const std::map<int, std::reference_wrapper<const T>>& tables, int table_id) {
    const auto entry = tables.find(table_id);
    return (entry != tables.end() );
}

/**
 * Returns the type variable for FLO/GFR/WFR for production tables
 */
template <typename TYPE, typename TABLE>
TYPE getType(const TABLE& table);

}

template<class Scalar>
class VFPHelpers {
public:
    /**
     * Helper function to find indices etc. for linear interpolation and extrapolation
     *  @param value_in Value to find in values
     *  @param values Sorted list of values to search for value in.
     *  @return Data required to find the interpolated value
     */
    static detail::InterpData<Scalar> findInterpData(const Scalar value_in,
                                                     const std::vector<double>& values);

    /**
     * Helper function which interpolates data using the indices etc. given in the inputs.
     */
    static detail::VFPEvaluation<Scalar> interpolate(const VFPProdTable& table,
                                                     const detail::InterpData<Scalar>& flo_i,
                                                     const detail::InterpData<Scalar>& thp_i,
                                                     const detail::InterpData<Scalar>& wfr_i,
                                                     const detail::InterpData<Scalar>& gfr_i,
                                                     const detail::InterpData<Scalar>& alq_i);

    /**
     * This basically models interpolate(VFPProdTable::array_type, ...)
     * which performs 5D interpolation, but here for the 2D case only
     */
    static detail::VFPEvaluation<Scalar> interpolate(const VFPInjTable& table,
                                                     const detail::InterpData<Scalar>& flo_i,
                                                     const detail::InterpData<Scalar>& thp_i);

    /**
     * interpolate() with the curve's own slope in FLO limited to \p max_slope
     * -- see detail::SlopeLimit for what that means and why.
     *
     * \p max_slope is d(bhp)/d(FLO) of the well's own IPR, oriented along the
     * table's own (positive, increasing) FLO axis and so negative for a
     * producer, with whatever safety margin the caller wants already folded
     * in: a curve exactly parallel to the IPR still admits no unique
     * crossing, so the caller should pass a slightly *less* negative value
     * than the bare IPR slope.
     *
     * Where the interval containing \p flo is already flatter than that, the
     * result is exactly interpolate()'s, flagged Unflattened. Where it is
     * not, the walk moves up the FLO axis to the first interval that is, and
     * returns that interval's linear extrapolation back to \p flo -- value
     * and all five partials from the same line, so the pair stays consistent
     * (unlike clipping the derivative alone, which leaves the linearisation
     * describing a different function than the value does).
     *
     * \p flo is the query FLO oriented along the table's own axis (positive),
     * i.e. already sign-flipped from OPM's negative-for-production rates, and
     * must be the same value \p flo_i was found for.
     *
     * The above is detail::Flattening::Interval; with
     * detail::Flattening::Envelope the result is the table's lower envelope
     * with slopes no steeper than \p max_slope instead (see there).
     */
    static detail::SlopeLimitedEvaluation<Scalar>
    interpolateWithSlopeLimit(const VFPProdTable& table,
                              const Scalar flo,
                              const detail::InterpData<Scalar>& flo_i,
                              const detail::InterpData<Scalar>& thp_i,
                              const detail::InterpData<Scalar>& wfr_i,
                              const detail::InterpData<Scalar>& gfr_i,
                              const detail::InterpData<Scalar>& alq_i,
                              const Scalar max_slope,
                              const detail::Flattening flattening = detail::Flattening::Interval);

    static detail::VFPEvaluation<Scalar> bhp(const VFPProdTable& table,
                                             const Scalar aqua,
                                             const Scalar liquid,
                                             const Scalar vapour,
                                             const Scalar thp,
                                             const Scalar alq,
                                             const Scalar explicit_wfr,
                                             const Scalar explicit_gfr,
                                             const bool   use_vfpexplicit);

    static detail::VFPEvaluation<Scalar> bhp(const VFPInjTable& table,
                                             const Scalar aqua,
                                             const Scalar liquid,
                                             const Scalar vapour,
                                             const Scalar thp);

    /**
     * This function finds the value of THP given a specific BHP.
     * Essentially:
     *   Given the function f(thp_array(x)) = bhp_array(x), which is piecewise linear,
     *   find thp so that f(thp) = bhp.
     */
    static Scalar findTHP(const std::vector<Scalar>& bhp_array,
                          const std::vector<double>& thp_array,
                          Scalar bhp,
                          const bool find_largest = true);

    /**
    * Get (flo, bhp) at minimum bhp for given thp,wfr,gfr,alq
    */
    static std::pair<Scalar, Scalar>
    getMinimumBHPCoordinate(const VFPProdTable& table,
                            const Scalar thp,
                            const Scalar wfr,
                            const Scalar gfr,
                            const Scalar alq);

    /**
    * Get (flo, bhp) at largest occuring stable vfp/ipr-intersection
    * if it exists
    */
    static std::optional<std::pair<Scalar, Scalar>>
    intersectWithIPR(const VFPProdTable& table,
                     const Scalar thp,
                     const Scalar wfr,
                     const Scalar gfr,
                     const Scalar alq,
                     const Scalar ipr_a,
                     const Scalar ipr_b,
                     const std::function<Scalar(const Scalar)>& adjust_bhp);

    /**
     * How far a well is from being able to lift at \p thp:
     *
     *   F(thp) = min over FLO of [ adjust_bhp(table bhp(thp, FLO), thp) - bhp_IPR(FLO) ]
     *
     * over the FLO the well can reach without going below \p bhp_limit, where
     * bhp_IPR is the well's IPR, in the same FLO terms intersectWithIPR() uses:
     * flo = ipr_a - ipr_b * bhp (production positive, ipr_b > 0), so
     * bhp_IPR(FLO) = (ipr_a - FLO) / ipr_b. F <= 0 means the IPR reaches the
     * tubing curve somewhere, i.e. the well can flow at this THP; the more
     * negative, the more margin.
     *
     * wfr, gfr and alq are held fixed. With them fixed the table is piecewise
     * linear in FLO and the IPR is linear, so the minimum is taken over the
     * FLO knots, FLO = 0 and the FLO at \p bhp_limit: exact, and table
     * lookups only. \p adjust_bhp maps a table bhp to an actual bhp at a given
     * THP (datum depth, WVFPDP), as in intersectWithIPR().
     *
     * \p flo_at_min, if not null, receives the FLO where the minimum is taken.
     * Returns +infinity for an IPR that cannot produce at all above \p bhp_limit.
     */
    static Scalar liftMargin(const VFPProdTable& table,
                             const Scalar thp,
                             const Scalar wfr,
                             const Scalar gfr,
                             const Scalar alq,
                             const Scalar ipr_a,
                             const Scalar ipr_b,
                             const Scalar bhp_limit,
                             const std::function<Scalar(const Scalar, const Scalar)>& adjust_bhp,
                             Scalar* flo_at_min = nullptr);

    /**
     * TEMPORARY diagnostics: the points liftMargin() takes its minimum over,
     * as {FLO, bhp the table requires (adjusted), bhp the IPR has available}.
     */
    static std::vector<std::array<Scalar, 3>>
    liftMarginRows(const VFPProdTable& table,
                   const Scalar thp,
                   const Scalar wfr,
                   const Scalar gfr,
                   const Scalar alq,
                   const Scalar ipr_a,
                   const Scalar ipr_b,
                   const Scalar bhp_limit,
                   const std::function<Scalar(const Scalar, const Scalar)>& adjust_bhp);

    /**
     * The highest THP within the table's THP range at which a well with this
     * IPR can flow: the largest thp with liftMargin(thp) <= 0. See
     * detail::MaxFlowingThp for what is returned.
     *
     * The table need not be monotone in THP, so F is evaluated at every THP
     * knot first to bracket the highest one where the well can flow, and the
     * crossing is then refined by bisection inside the interval above it.
     * Everything is table lookups; no well solve is involved.
     */
    static detail::MaxFlowingThp<Scalar>
    maxFlowingThp(const VFPProdTable& table,
                  const Scalar wfr,
                  const Scalar gfr,
                  const Scalar alq,
                  const Scalar ipr_a,
                  const Scalar ipr_b,
                  const Scalar bhp_limit,
                  const std::function<Scalar(const Scalar, const Scalar)>& adjust_bhp);
};

} // namespace

#endif /* OPM_AUTODIFF_VFPHELPERS_HPP_ */
