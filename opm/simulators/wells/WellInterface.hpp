/*
  Copyright 2017 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2017 Statoil ASA.
  Copyright 2017 IRIS
  Copyright 2019 Norce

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

#ifndef OPM_WELLINTERFACE_HEADER_INCLUDED
#define OPM_WELLINTERFACE_HEADER_INCLUDED

// NOTE: GasLiftSingleWell.hpp includes StandardWell.hpp which includes ourself
//   (WellInterface.hpp), so we need to forward declare GasLiftSingleWell
//   for it to be defined in this file. Similar for BlackoilWellModel
namespace Opm {
    template<typename TypeTag> class GasLiftSingleWell;
    template<typename TypeTag> class BlackoilWellModel;
}

#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>

#include <opm/input/eclipse/Schedule/Well/WellTestState.hpp>

#include <opm/material/fluidstates/BlackOilFluidState.hpp>

#include <opm/models/blackoil/blackoilproperties.hh>

#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/BlockVector.hpp>
#include <opm/simulators/linalg/linalgproperties.hh>

#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/GasLiftGroupInfo.hpp>
#include <opm/simulators/wells/GasLiftSingleWell.hpp>
#include <opm/simulators/wells/GasLiftSingleWellGeneric.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/WellInterfaceIndices.hpp>
#include <opm/simulators/wells/WellProdIndexCalculator.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <opm/simulators/timestepping/ConvergenceReport.hpp>

#include <opm/simulators/utils/DeferredLogger.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/istl/matrixmatrix.hh>

#include <opm/material/densead/Evaluation.hpp>

#include <limits>
#include <tuple>
#include <vector>

namespace Opm
{

class WellInjectionProperties;
class WellProductionProperties;
template<typename Scalar, typename IndexTraits> class GroupStateHelper;

template<typename TypeTag>
class WellInterface : public WellInterfaceIndices<GetPropType<TypeTag, Properties::FluidSystem>,
                                                  GetPropType<TypeTag, Properties::Indices>>
{
    using Base = WellInterfaceIndices<GetPropType<TypeTag, Properties::FluidSystem>,
                                      GetPropType<TypeTag, Properties::Indices>>;
public:
    using Grid = GetPropType<TypeTag, Properties::Grid>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using StopReason = typename WellInterfaceGeneric<Scalar, IndexTraits>::StopReason;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using MaterialLaw = GetPropType<TypeTag, Properties::MaterialLaw>;
    using SparseMatrixAdapter = GetPropType<TypeTag, Properties::SparseMatrixAdapter>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using GasLiftSingleWell = ::Opm::GasLiftSingleWell<TypeTag>;
    using GLiftEclWells = typename GasLiftGroupInfo<Scalar, IndexTraits>::GLiftEclWells;

    using VectorBlockType = Dune::FieldVector<Scalar, Indices::numEq>;
    using MatrixBlockType = Dune::FieldMatrix<Scalar, Indices::numEq, Indices::numEq>;
    using Eval = typename Base::Eval;
    using BVector = Opm::BlockVector<VectorBlockType>;
    using PressureMatrix = Opm::BCRSMatrix<Opm::MatrixBlock<Scalar, 1, 1>>;

    using WellStateType = WellState<Scalar, IndexTraits>;
    using SingleWellStateType = SingleWellState<Scalar, IndexTraits>;
    using GroupStateHelperType = GroupStateHelper<Scalar, IndexTraits>;

    //! \brief Temperature and salt concentration of the first perforated cell.
    using FSInfo = FirstPerfCellConditions<Scalar>;

    using RateConverterType =
    typename WellInterfaceFluidSystem<FluidSystem>::RateConverterType;

    using WellInterfaceFluidSystem<FluidSystem>::Gas;
    using WellInterfaceFluidSystem<FluidSystem>::Oil;
    using WellInterfaceFluidSystem<FluidSystem>::Water;

    using ModelParameters = typename Base::ModelParameters;

    static constexpr bool has_solvent = getPropValue<TypeTag, Properties::EnableSolvent>();
    static constexpr bool has_zFraction = getPropValue<TypeTag, Properties::EnableExtbo>();
    static constexpr bool has_polymer = getPropValue<TypeTag, Properties::EnablePolymer>();
    static constexpr EnergyModules energyModuleType = getPropValue<TypeTag, Properties::EnergyModuleType>();
    static constexpr bool has_energy = energyModuleType == EnergyModules::FullyImplicitThermal;

    // flag for polymer molecular weight related
    static constexpr bool has_polymermw = getPropValue<TypeTag, Properties::EnablePolymerMW>();
    static constexpr bool has_foam = getPropValue<TypeTag, Properties::EnableFoam>();
    static constexpr bool has_brine = getPropValue<TypeTag, Properties::EnableBrine>();
    static constexpr bool has_watVapor = getPropValue<TypeTag, Properties::EnableVapwat>();
    static constexpr bool has_disgas_in_water = getPropValue<TypeTag, Properties::EnableDisgasInWater>();
    static constexpr bool has_saltPrecip = getPropValue<TypeTag, Properties::EnableSaltPrecipitation>();
    static constexpr bool has_bioeffects = getPropValue<TypeTag, Properties::EnableBioeffects>();
    static constexpr bool has_micp = Indices::enableMICP;

    template<class ValueType>
    using BlackOilFluidStateType = BlackOilFluidState<ValueType,
                                                      FluidSystem,
                                                      energyModuleType != EnergyModules::NoTemperature,
                                                      energyModuleType == EnergyModules::FullyImplicitThermal,
                                                      Indices::compositionSwitchIdx != std::numeric_limits<unsigned>::max(),
                                                      has_watVapor,
                                                      has_brine,
                                                      has_saltPrecip,
                                                      has_disgas_in_water,
                                                      has_solvent,
                                                      Indices::numPhases>;

    // fluid state for the reservoir fluid
    using FluidState = BlackOilFluidStateType<Eval>;

    /// Constructor
    WellInterface(const Well& well,
                  const ParallelWellInfo<Scalar>& pw_info,
                  const int time_step,
                  const ModelParameters& param,
                  const RateConverterType& rate_converter,
                  const int pvtRegionIdx,
                  const int num_conservation_quantities,
                  const int num_phases,
                  const int index_of_well,
                  const std::vector<PerforationData<Scalar>>& perf_data);

    /// Virtual destructor
    virtual ~WellInterface() = default;

    std::optional<std::pair<Well::ProducerCMode, Scalar>>
    estimateStrictestProductionLimitForBalancer(const WellStateType& well_state,
                                                const SummaryState& summary_state,
                                                DeferredLogger& deferred_logger) const override;

    std::optional<std::pair<Well::ProducerCMode, Scalar>>
    estimateStrictestProductionLimitFromPotentials(const WellStateType& well_state,
                                                   const SummaryState& summary_state) const override;

    virtual void init(const std::vector<Scalar>& depth_arg,
                      const Scalar gravity_arg,
                      const std::vector<Scalar>& B_avg,
                      const bool changed_to_open_this_step);

    virtual ConvergenceReport getWellConvergence(const GroupStateHelperType& groupStateHelper,
                                                 const std::vector<Scalar>& B_avg,
                                                 const bool relax_tolerance) const = 0;

    virtual void solveEqAndUpdateWellState(const Simulator& simulator,
                                           const GroupStateHelperType& groupStateHelper,
                                           WellStateType& well_state) = 0;

    void assembleWellEq(const Simulator& simulator,
                        const double dt,
                        const GroupStateHelperType& groupStateHelper,
                        WellStateType& well_state);

    void assembleWellEqWithoutIteration(const Simulator& simulator,
                                        const GroupStateHelperType& groupStateHelper,
                                        const double dt,
                                        WellStateType& well_state,
                                        const bool solving_with_zero_rate);

    // Convenience overload that gets scaled fractions internally
    void updateGroupTargetFallbackFlag(WellStateType& well_state,
                                       DeferredLogger& deferred_logger) const;

    // TODO: better name or further refactoring the function to make it more clear
    void prepareWellBeforeAssembling(const Simulator& simulator,
                                     const double dt,
                                     const GroupStateHelperType& groupStateHelper,
                                     WellStateType& well_state);

    virtual void computeWellRatesWithBhp(const Simulator& ebosSimulator,
                                         const Scalar& bhp,
                                         std::vector<Scalar>& well_flux,
                                         DeferredLogger& deferred_logger) const = 0;

    virtual std::optional<Scalar>
    computeBhpAtThpLimitProdWithAlq(const Simulator& ebos_simulator,
                                    const GroupStateHelperType& groupStateHelper,
                                    const SummaryState& summary_state,
                                    const Scalar alq_value,
                                    bool iterate_if_no_solution) const = 0;

    std::optional<Scalar>
    computeBhpAtThpLimitProdWithAlqUsingIPR(const Simulator& simulator,
                                            const WellStateType& well_state,
                                            Scalar bhp,
                                            const SummaryState& summary_state,
                                            const Scalar alq_value);
    /// using the solution x to recover the solution xw for wells and applying
    /// xw to update Well State
    virtual void recoverWellSolutionAndUpdateWellState(const Simulator& simulator,
                                                       const BVector& x,
                                                       const GroupStateHelperType& groupStateHelper,
                                                       WellStateType& well_state) = 0;

    /// Ax = Ax - C D^-1 B x
    virtual void apply(const BVector& x, BVector& Ax) const = 0;

    /// r = r - C D^-1 Rw
    virtual void apply(BVector& r) const = 0;

    // TODO: before we decide to put more information under mutable, this function is not const
    virtual void computeWellPotentials(const Simulator& simulator,
                                       const WellStateType& well_state,
                                       const GroupStateHelperType& groupStateHelper,
                                       std::vector<Scalar>& well_potentials) = 0;

    /// Reference density used by the VFP/THP calculations.
    Scalar refDensity() const { return this->getRefDensity(); }

    virtual void updateWellStateWithTarget(const Simulator& simulator,
                                           const GroupStateHelperType& groupStateHelper,
                                           WellStateType& well_state) const;

    virtual void scaleSegmentRatesAndPressure(WellStateType& well_state) const;

    virtual void computeWellRatesWithBhpIterations(const Simulator& simulator,
                                                   const Scalar& bhp,
                                                   const GroupStateHelperType& groupStateHelper,
                                                   std::vector<Scalar>& well_flux) const = 0;

    bool wellUnderZeroRateTarget(const GroupStateHelperType& groupStateHelper) const;

    bool stoppedOrZeroRateTarget(const GroupStateHelperType& groupStateHelper) const;

    bool updateWellStateWithTHPTargetProd(const Simulator& simulator,
                                          WellStateType& well_state,
                                          const GroupStateHelperType& groupStateHelper) const;

    bool wellUnderZeroGroupRateTarget(const GroupStateHelperType& groupStateHelper,
                                      const std::optional<bool> group_control = std::nullopt) const;

    enum class IndividualOrGroup { Individual, Group, Both };
    bool updateWellControl(const Simulator& simulator,
                           const IndividualOrGroup iog,
                           const GroupStateHelperType& groupStateHelper,
                           WellStateType& well_state) /* const */;

    /// Convert the well's WELDRAW maximum drawdown into a maximum
    /// production rate for the target phase,
    ///    Qmax = Dmax * sum_j (Tw_j * M_j),
    /// and store it in the well state.  Should only be called during the
    /// first NUPCOL iterations of a timestep; afterwards the stored value
    /// is kept frozen (like the rate targets of wells under group control).
    void updateWeldrawMaxRate(const Simulator& simulator,
                              WellStateType& well_state,
                              DeferredLogger& deferred_logger) const;

    bool updateWellControlAndStatusLocalIteration(const Simulator& simulator,
                                                  const GroupStateHelperType& groupStateHelper,
                                                  const Well::InjectionControls& inj_controls,
                                                  const Well::ProductionControls& prod_controls,
                                                  const Scalar WQTotal,
                                                  WellStateType& well_state,
                                                  const bool fixed_control,
                                                  const bool fixed_status,
                                                  const bool solving_with_zero_rate);

    virtual void updatePrimaryVariables(const GroupStateHelperType& groupStateHelper) = 0;

    virtual void calculateExplicitQuantities(const Simulator& simulator,
                                             const GroupStateHelperType& groupStateHelper) = 0; // should be const?

    virtual void updateProductivityIndex(const Simulator& simulator,
                                         const WellProdIndexCalculator<Scalar>& wellPICalc,
                                         WellStateType& well_state,
                                         DeferredLogger& deferred_logger) const = 0;

    // Add well contributions to matrix
    virtual void addWellContributions(SparseMatrixAdapter&) const = 0;

    virtual void addWellPressureEquations(PressureMatrix& mat,
                                          const BVector& x,
                                          const int pressureVarIndex,
                                          const bool use_well_weights,
                                          const bool contract_d_diagonal,
                                          const WellStateType& well_state) const = 0;

    void addCellRates(std::map<int, RateVector>& cellRates_) const;

    //! \brief Add the connection rates of the cells accepted by cellFilter
    //! as constant sources, i.e. without derivatives.
    template <class CellFilter>
    void addConstantCellRates(std::map<int, RateVector>& cellRates,
                              const CellFilter& cellFilter) const
    {
        if (!this->operability_status_.solvable) {
            return;
        }
        for (int perfIdx = 0; perfIdx < this->number_of_local_perforations_; ++perfIdx) {
            const auto cellIdx = this->cells()[perfIdx];
            if (!cellFilter(cellIdx)) {
                continue;
            }
            auto& rates = cellRates.try_emplace(cellIdx, 0.0).first->second;
            for (auto i = 0*RateVector::dimension; i < RateVector::dimension; ++i) {
                rates[i] += getValue(connectionRates_[perfIdx][i]);
            }
        }
    }

    Scalar volumetricSurfaceRateForConnection(int cellIdx, int phaseIdx) const;

    // TODO: theoretically, it should be a const function
    // Simulator is not const is because that assembleWellEq is non-const Simulator
    void wellTesting(const Simulator& simulator,
                     const double simulation_time,
                     const GroupStateHelperType& groupStateHelper,
                     WellStateType& well_state,
                     WellTestState& welltest_state,
                     GLiftEclWells& ecl_well_map,
                     std::map<std::string, double>& open_times);

    void checkWellOperability(const Simulator& simulator,
                              const WellStateType& well_state,
                              const GroupStateHelperType& groupStateHelper);

    void gliftBeginTimeStepWellTestUpdateALQ(const Simulator& simulator,
                                             WellStateType& well_state,
                                             const GroupState<Scalar>& group_state,
                                             GLiftEclWells& ecl_well_map,
                                             DeferredLogger& deferred_logger);

    // check whether the well is operable under the current reservoir condition
    // mostly related to BHP limit and THP limit
    void updateWellOperability(const Simulator& simulator,
                               const WellStateType& well_state,
                               const GroupStateHelperType& groupStateHelper);

    bool updateWellOperabilityFromWellEq(const Simulator& simulator,
                                         const GroupStateHelperType& groupStateHelper);

    // Sets the representative dissolved/vaporised ratios of the well (Rs, Rv,
    // Rsw, Rvw in the well state) used to split the total surface rates into
    // free and dissolved/vaporised parts for output. The ratios are the
    // rate-weighted averages of the perforation ratios, i.e. what the
    // perforations actually produce. When they are not well defined (e.g.
    // crossflow) the ratios inferred from the total rates, bounded by the
    // saturated values at the well pressure, are used instead.
    //
    // Called once per timestep from BlackoilWellModel::timeStepSucceeded().
    void consolidatePhaseMixingRates(WellStateType& well_state) const;

    // update perforation water throughput based on solved water rate
    virtual void updateWaterThroughput(const double dt,
                                       WellStateType& well_state) const = 0;

    /// Compute well rates based on current reservoir conditions and well variables.
    /// Used in updateWellStateRates().
    virtual std::vector<Scalar>
    computeCurrentWellRates(const Simulator& simulator,
                            DeferredLogger& deferred_logger) const = 0;

    /// Get scaled well fractions from primary variables
    /// Implemented by derived classes that have access to primary_variables_
    virtual void getScaledWellFractions(std::vector<Scalar>& scaled_fractions,
                                        DeferredLogger& deferred_logger) const = 0;

    /// Modify the well_state's rates if there is only one nonzero rate.
    /// If so, that rate is kept as is, but the others are set proportionally
    /// to the rates at bhp limit or bhp 1 bar.
    void initializeProducerWellState(const Simulator& simulator,
                                     WellStateType& well_state,
                                     DeferredLogger& deferred_logger) const;

    //! \brief Stop the well and solve it with zero rate.
    //!
    //! Used for wells that can not be solved. Afterwards the surface and reservoir rates of the
    //! well are zero, so that the well does not contribute to the group rates. For a multisegment
    //! well the rates of the top segment are zero as well, the flow in the other segments is kept.
    //! If the solve threw, or left a state that is not finite, the state from before the solve is
    //! restored and the well is reset with resetStoppedWell(). A stopped well is still part of the
    //! reservoir equations through its connections. \p reason is recorded as the well's stop
    //! reason (see WellInterfaceGeneric::stopWell()).
    void stopWellAndSolveWithZeroRate(const Simulator& simulator,
                                      const double dt,
                                      const GroupStateHelperType& groupStateHelper,
                                      WellStateType& well_state,
                                      const StopReason reason = StopReason::Unspecified);

    //! \brief Make a stopped well consistent after the solve with zero rate failed.
    //!
    //! Sets the surface, segment and reservoir rates of the well to zero, updates the primary variables from the well
    //! state and assembles the well equations of the stopped well. The residuals,
    //! connection rates and linearization that are used in the convergence check and
    //! in the reservoir equations are then consistent with the well state.
    void resetStoppedWell(const Simulator& simulator,
                          const double dt,
                          const GroupStateHelperType& groupStateHelper,
                          WellStateType& well_state);

    void solveWellEquation(const Simulator& simulator,
                           const GroupStateHelperType& groupStateHelper,
                           WellStateType& well_state);

    const std::vector<RateVector>& connectionRates() const
    {
        return connectionRates_;
    }

    void updateConnectionDFactor(const Simulator& simulator,
                                 SingleWellStateType& ws) const;

    void updateConnectionTransmissibilityFactor(const Simulator& simulator,
                                                SingleWellStateType& ws) const;

    virtual bool iterateWellEqWithSwitching(const Simulator& simulator,
                                            const double dt,
                                            const WellInjectionControls& inj_controls,
                                            const WellProductionControls& prod_controls,
                                            const GroupStateHelperType& groupStateHelper,
                                            WellStateType& well_state,
                                            const bool fixed_control,
                                            const bool fixed_status,
                                            const bool solving_with_zero_rate) = 0;

    virtual Scalar maxPerfPress(const Simulator& simulator) const = 0;

    virtual void updateIPRImplicit(const Simulator& simulator,
                                   const GroupStateHelperType& groupStateHelper,
                                   WellStateType& well_state) = 0;

    /// The group-tree network has reopened this stopped well: a re-opening
    /// against --max-well-status-switch-for-wells, like the well model's own.
    /// If the well's next solve stops it again and the well model reopens it,
    /// that is the same re-opening and is not counted again.
    void countNetworkReopening()
    {
        ++number_of_well_reopenings_;
        reopened_by_network_ = true;
    }

    int numberOfWellReopenings() const { return number_of_well_reopenings_; }

    /// Whether the group-tree network may still reopen the well in this
    /// timestep. Reopening a stopped well counts as a re-opening, and one that
    /// reaches --max-well-status-switch-for-wells is undone by the well's next
    /// solve (prepareWellBeforeAssembling()). An open well without any rate
    /// (awaitsFlow()) is open already, so letting it flow is no new
    /// re-opening.
    bool networkMayReopen() const
    {
        const int this_reopening = this->wellIsStopped() ? 1 : 0;
        return number_of_well_reopenings_ + this_reopening < this->param_.max_well_status_switch_;
    }

    /// A flowing IPR for a stopped producer (persistently, Well::Status::STOP,
    /// or dynamically, wellIsStopped(); not shut), whose real implicit_ipr_a/b
    /// -- linearised at its zero-rate state -- is not a usable reference. With
    /// a tubing table: the IPR at the well's maximum flowing THP
    /// (computeAnchor(), started from a solve at the THP limit, i.e. the node
    /// pressure in a network). If it cannot flow at its current THP limit, a
    /// flowing point at a lower bhp, stepping down to the bhp limit
    /// (trialBhpSteps()): in a network the node pressure moves with the
    /// flows, and there is no lowest pressure a node can have to go by. No
    /// trial IPR if it cannot flow even at the bhp limit. Without one: a trial
    /// solve at the well's own limits (estimateOperableBhp()). Stored in
    /// well_state's stopped_ipr_a/b, zeroed when there is none; the well object
    /// itself is left as it was. The group-tree network solve offers a well
    /// with a trial IPR as a reopen candidate.
    void updateStoppedWellTrialIpr(const Simulator& simulator,
                                   const double dt,
                                   const GroupStateHelperType& groupStateHelper,
                                   WellStateType& well_state);

    /// The bhps below \p bhp to try for a stopped well that does not flow at
    /// \p bhp: down to \p bhp_limit in equal steps of max(1 bar,
    /// (bhp - bhp_limit) / 5), the last one the bhp limit itself. Empty if
    /// \p bhp is at the bhp limit.
    static std::vector<Scalar> trialBhpSteps(const Scalar bhp, const Scalar bhp_limit);

    /// Give a trial solve on a scratch \p well_state a producing start when
    /// the well has no rate there (a stopped well): the local solve checks
    /// the well's status before its first step, and a zero total rate stops
    /// it at once.
    void seedTrialRates(WellStateType& well_state) const;

    /// A BHP-controlled solve at \p bhp, on scratch copies: the IPR there if
    /// the well flows, nullopt otherwise.
    std::optional<std::pair<std::vector<Scalar>, std::vector<Scalar>>>
    trialSolveAtBhp(const Simulator& simulator,
                    const double dt,
                    const GroupStateHelperType& groupStateHelper,
                    const WellStateType& well_state,
                    const Scalar bhp);

    /// The well's anchor (timestep_initialization.md, section 6.2): the
    /// highest THP it can flow against, and its IPR and operating point there.
    struct Anchor
    {
        enum class Status
        {
            Flows,        ///< found; thp is the maximum flowing THP
            Capped,       ///< still flows at the table's highest THP: thp is a lower bound
            NoFlow,       ///< cannot flow anywhere in the table's THP range (physical)
            SolveFailed,  ///< a BHP-controlled solve did not converge (numerical)
        };
        enum class Start
        {
            CurrentState,     ///< from a solve at the well's own bhp
            GivenThp,         ///< from a solve at the start THP passed in
            GivenBhp,         ///< from a solve at the start bhp passed in
            TableLowestThp,   ///< from a solve at the table's lowest THP
        };
        Status status{Status::SolveFailed};
        Start start{Start::TableLowestThp};
        Scalar thp{0};               ///< maximum flowing THP from the search
        Scalar bhp{0};               ///< on the IPR, where it touches the tubing curve
        /// The FLO where it touches; zero when the maximum THP is reached at
        /// zero rate (no lift cliff: the touching point is the shut-in point).
        Scalar flo{0};
        /// The first solve, at the start bhp (for Start::GivenThp the bhp on
        /// the tubing curve at the given THP): whether the well flowed there,
        /// and then that bhp and the IPR there.
        bool start_flows{false};
        Scalar start_bhp{0};
        Scalar first_bhp{0};   ///< the bhp of the first solve, whether it flowed or not
        /// Surface rates of the first flowing solve (production negative):
        /// the composition the lift margin is evaluated with in every round.
        std::vector<Scalar> composition;
        std::vector<Scalar> start_ipr_a;
        std::vector<Scalar> start_ipr_b;
        /// A final BHP-controlled solve at bhp: whether it converged with the
        /// well flowing, and then the THP the tubing table gives for its rates
        /// and bhp. rates and ipr_a/b below are that solve's when it did, and
        /// the search's IPR evaluated at bhp otherwise.
        bool final_solved{false};
        std::string final_failure;   ///< why the final solve did not count, if it did not
        Scalar final_thp{0};
        std::vector<Scalar> rates;   ///< surface rates (active phases, production negative)
        std::vector<Scalar> ipr_a;   ///< implicit IPR (q = b*bhp - a)
        std::vector<Scalar> ipr_b;
        int rounds{0};
    };

    /// The initial solve of a producer without a valid previous solution in
    /// the group-tree workflow (timestep_initialization.md, 6.2): solve at its
    /// strictest individual limit (THP limit and group control left out),
    /// started under BHP control at its bhp limit. For a well in a network with
    /// a tubing table: when only the bhp limit binds, solve once more at the
    /// bhp where its IPR meets the tubing curve at a THP guess (the node
    /// pressure if known, else the deck THP limit, else the table's lowest THP,
    /// never above the well's maximum flowing THP); and if its node has no
    /// pressure yet, set its dynamic THP limit to the THP it now has, so the
    /// deck THP limit no longer applies and later solves start from this
    /// solution under the same constraint. \p well_state is updated. Returns
    /// whether the solve at the individual limits converged with the well
    /// flowing (Flows), converged with no flow (NoFlow: a physical result)
    /// or did not converge (NotConverged: numerical); a well that does not
    /// flow is stopped at zero rate and held stopped for the timestep. With \p group_controlled (the balancer has put the well on
    /// group control and committed its target), the first solve keeps group
    /// control and starts under it from \p well_state (set for the target by
    /// updateWellStateWithTarget()), switching to an individual limit only if
    /// the target can't be met; if that solve fails, the solve at the
    /// individual limits above is the fallback.
    enum class InitialSolveResult { Flows, NoFlow, NotConverged };
    InitialSolveResult initialSolveForGroupTree(const Simulator& simulator,
                                                const GroupStateHelperType& groupStateHelper,
                                                WellStateType& well_state,
                                                const bool network_well,
                                                const bool group_controlled);

    /// The well's maximum flowing THP, with its operating point and IPR
    /// there, refined from the best available starting point, on a scratch
    /// copy of \p well_state:
    ///  - the well's own bhp, if it is flowing in \p well_state with a usable
    ///    IPR (one solve there: the well's equations need not be assembled);
    ///  - otherwise a solve at \p start_bhp (not below the bhp limit);
    ///  - otherwise a solve on the tubing curve at \p start_thp (its lowest bhp
    ///    there, not below the bhp limit), e.g. the node pressure;
    ///  - otherwise the table's lowest THP (last resort).
    /// From there: take the IPR, find the highest THP at which it still
    /// reaches the tubing curve (WellBhpThpCalculator::maxFlowingThp()), solve
    /// at the bhp where it touches, and repeat until the touching point is
    /// where the IPR was taken. A bracket of bhps where the well was seen to
    /// flow and to stop keeps the steps safe. A final solve gives the rates,
    /// IPR and THP the well actually has there. Only BHP-controlled solves are
    /// used. The well object's status, operability flags and primary
    /// variables are restored afterwards; \p well_state is not touched.
    /// Producers in prediction mode with a tubing table only.
    Anchor computeAnchor(const Simulator& simulator,
                         const double dt,
                         const GroupStateHelperType& groupStateHelper,
                         const WellStateType& well_state,
                         const std::optional<Scalar> start_thp = std::nullopt,
                         const std::optional<Scalar> start_bhp = std::nullopt);

    static constexpr int numResDofs = Indices::numEq;
    static constexpr int numWellDofs = numResDofs + 1;  // NB will fail for for thermal for now
    using BMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numResDofs>>;
    using CMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numResDofs, numWellDofs>>;
    using DMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numWellDofs>>;
    using WVector = Dune::BlockVector<Dune::FieldVector<Scalar, numWellDofs>>;

    virtual void addBCDMatrix(std::vector<BMatrix>& b_matrices,
        std::vector<CMatrix>& c_matrices,
        std::vector<DMatrix>& d_matrices,
        Opm::SparseTable<int>& wcells) const = 0;

protected:
    // simulation parameters
    std::vector<RateVector> connectionRates_;
    std::vector<Scalar> B_avg_;
    bool changed_to_stopped_this_step_ = false;
    bool thp_update_iterations = false;
    int number_of_well_reopenings_{0};
    // Reopened by the group-tree network since the well's last solve
    // (countNetworkReopening()).
    bool reopened_by_network_ = false;

    Scalar wpolymer() const;
    Scalar wfoam() const;
    Scalar wsalt() const;
    Scalar wmicrobes() const;
    Scalar woxygen() const;
    Scalar wurea() const;

    virtual Scalar getRefDensity() const = 0;

    std::vector<Scalar>
    initialWellRateFractions(const Simulator& ebosSimulator,
                             const WellStateType& well_state) const;

    // check whether the well is operable under BHP limit with current reservoir condition
    virtual void checkOperabilityUnderBHPLimit(const WellStateType& well_state,
                                               const Simulator& simulator,
                                               DeferredLogger& deferred_logger) = 0;

    // check whether the well is operable under THP limit with current reservoir condition
    virtual void checkOperabilityUnderTHPLimit(const Simulator& simulator,
                                               const WellStateType& well_state,
                                               const GroupStateHelperType& groupStateHelper) = 0;

    virtual void updateIPR(const Simulator& simulator,
                           DeferredLogger& deferred_logger) const = 0;

    virtual void assembleWellEqWithoutIteration(const Simulator& simulator,
                                                const GroupStateHelperType& groupStateHelper,
                                                const double dt,
                                                const WellInjectionControls& inj_controls,
                                                const WellProductionControls& prod_controls,
                                                WellStateType& well_state,
                                                const bool solving_with_zero_rate) = 0;

    // iterate well equations with the specified control until converged
    virtual bool iterateWellEqWithControl(const Simulator& simulator,
                                          const double dt,
                                          const WellInjectionControls& inj_controls,
                                          const WellProductionControls& prod_controls,
                                          const GroupStateHelperType& groupStateHelper,
                                          WellStateType& well_state) = 0;

    bool iterateWellEquations(const Simulator& simulator,
                              const double dt,
                              const GroupStateHelperType& groupStateHelper,
                              WellStateType& well_state);

    bool solveWellWithOperabilityCheck(const Simulator& simulator,
                                       const double dt,
                                       const Well::InjectionControls& inj_controls,
                                       const Well::ProductionControls& prod_controls,
                                       const GroupStateHelperType& groupStateHelper,
                                       WellStateType& well_state);

    std::optional<Scalar>
    estimateOperableBhp(const Simulator& ebos_simulator,
                        const double dt,
                        const GroupStateHelperType& groupStateHelper,
                        const SummaryState& summary_state,
                        WellStateType& well_state);

    bool solveWellWithBhp(const Simulator& simulator,
                          const double dt,
                          const Scalar bhp,
                          const GroupStateHelperType& groupStateHelper,
                          WellStateType& well_state);

    bool solveWellWithZeroRate(const Simulator& simulator,
                               const double dt,
                               const GroupStateHelperType& groupStateHelper,
                               WellStateType& well_state);

    bool solveWellForTesting(const Simulator& simulator,
                             const GroupStateHelperType& groupStateHelper,
                             WellStateType& well_state);


    template<class GasLiftSingleWell>
    std::unique_ptr<GasLiftSingleWell> initializeGliftWellTest_(const Simulator& simulator,
                                                                WellStateType& well_state,
                                                                const GroupState<Scalar>& group_state,
                                                                GLiftEclWells& ecl_well_map,
                                                                DeferredLogger& deferred_logger);

    Eval getPerfCellPressure(const FluidState& fs) const;

    // get the transmissibility multiplier for specific perforation
    template<class Value, class Callback>
    void getTransMult(Value& trans_mult,
                      const Simulator& simulator,
                      const int cell_idx,
                      Callback& extendEval) const;

    // get the well transmissibility for specific perforation
    template<class Value>
    void getTw(std::vector<Value>&         wi,
               const int                   perf,
               const IntensiveQuantities&  intQuants,
               const Value&                trans_mult,
               const SingleWellStateType&  ws) const;

    // get the mobility for specific perforation
    template<class Value, class Callback>
    void getMobility(const Simulator& simulator,
                     const int local_perf_index,
                     std::vector<Value>& mob,
                     Callback& extendEval,
                     [[maybe_unused]] DeferredLogger& deferred_logger) const;

    void computeConnLevelProdInd(const FluidState& fs,
                                 const std::function<Scalar(const Scalar)>& connPICalc,
                                 const std::vector<Scalar>& mobility,
                                 Scalar* connPI) const;

    void computeConnLevelInjInd(const FluidState& fs,
                                const Phase preferred_phase,
                                const std::function<Scalar(const Scalar)>& connIICalc,
                                const std::vector<Scalar>& mobility,
                                Scalar* connII,
                                DeferredLogger& deferred_logger) const;

    Scalar computeConnectionDFactor(const int perf,
                                    const IntensiveQuantities& intQuants,
                                    const SingleWellStateType& ws) const;

    //! \brief Temperature and salt concentration of the first perforated cell,
    //! broadcast so that all processes of a distributed well get the values.
    FSInfo getFirstPerfCellConditions(const Simulator& simulator) const;
};

} // namespace Opm

#include "WellInterface_impl.hpp"

#endif // OPM_WELLINTERFACE_HEADER_INCLUDED
