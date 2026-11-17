/*
  Copyright 2016 - 2019 SINTEF Digital, Mathematics & Cybernetics.
  Copyright 2016 - 2018 Equinor ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 Norce AS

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

#ifndef OPM_BLACKOILWELLMODEL_IMPL_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_IMPL_HEADER_INCLUDED

// Improve IDE experience
#ifndef OPM_BLACKOILWELLMODEL_HEADER_INCLUDED
#include <config.h>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#endif

#include <opm/grid/utility/cartesianToCompressed.hpp>

#include <opm/input/eclipse/Schedule/Action/Actions.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/Well/PAvgDynamicSourceData.hpp>
#include <opm/input/eclipse/Schedule/Well/WellMatcher.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestConfig.hpp>
#include <opm/input/eclipse/Schedule/Well/WellEconProductionLimits.hpp>

#include <opm/input/eclipse/Units/UnitSystem.hpp>

#include <opm/simulators/wells/BlackoilWellModelConstraints.hpp>
#include <opm/simulators/wells/BlackoilWellModelNldd.hpp>
#include <opm/simulators/wells/GuideRateHandler.hpp>
#include <opm/simulators/wells/ParallelPAvgDynamicSourceData.hpp>
#include <opm/simulators/wells/ParallelWBPCalculation.hpp>
#include <opm/simulators/wells/ProdGroupTreeBalancer.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>
#include <opm/simulators/wells/WellFractureFlowSplit.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>

#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#if HAVE_MPI
#include <opm/simulators/utils/MPIPacker.hpp>
#endif

#if COMPILE_GPU_BRIDGE
#include <opm/simulators/linalg/gpubridge/WellContributions.hpp>
#endif

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <iomanip>
#include <optional>
#include <unordered_set>
#include <utility>

#include <fmt/format.h>
#include <fmt/ranges.h>

namespace Opm {
    template<typename TypeTag>
    BlackoilWellModel<TypeTag>::
    BlackoilWellModel(Simulator& simulator, const NewtonIterationContext& iter_ctx)
        : WellConnectionModule(*this, simulator.gridView().comm())
        , BlackoilWellModelGeneric<Scalar, IndexTraits>(simulator.vanguard().schedule(),
                                                        gaslift_,
                                                        network_,
                                                        simulator.vanguard().summaryState(),
                                                        simulator.vanguard().eclState(),
                                                        FluidSystem::phaseUsage(),
                                                        simulator.gridView().comm(),
                                                        iter_ctx)
        , simulator_(simulator)
        , guide_rate_handler_{
            *this,
            simulator.vanguard().schedule(),
            simulator.vanguard().summaryState(),
            simulator.vanguard().grid().comm()
        }
        , gaslift_(this->terminal_output_)
        , network_(*this)
#ifdef RESERVOIR_COUPLING_ENABLED
        , rescoupHelper_(*this)
#endif
    {
        local_num_cells_ = simulator_.gridView().size(0);

        // Number of cells the global grid view
        global_num_cells_ = simulator_.vanguard().globalNumCells();

        {
            auto& parallel_wells = simulator.vanguard().parallelWells();

            this->parallel_well_info_.reserve(parallel_wells.size());
            for( const auto& name_bool : parallel_wells) {
                this->parallel_well_info_.push_back
                    (std::make_unique<ParallelWellInfo<Scalar>>
                     (name_bool, grid().comm()));
            }
        }

        this->alternative_well_rate_init_ =
            Parameters::Get<Parameters::AlternativeWellRateInit>();

        using SourceDataSpan =
            typename PAvgDynamicSourceData<Scalar>::template SourceDataSpan<Scalar>;

        this->wbp_.initializeSources(
            [this](const std::size_t globalIndex)
            { return this->compressedIndexForInterior(globalIndex); },
            [this](const int localCell, SourceDataSpan sourceTerms)
            {
                using Item = typename SourceDataSpan::Item;

                const auto& intQuants = this->simulator_.model()
                    .intensiveQuantities(localCell, /*timeIndex = */0);
                const auto& fs = intQuants.fluidState();

                sourceTerms
                    .set(Item::PoreVol, intQuants.porosity().value() *
                         this->simulator_.model().dofTotalVolume(localCell))
                    .set(Item::Depth, this->depth_[localCell]);

                constexpr auto io = FluidSystem::oilPhaseIdx;
                constexpr auto ig = FluidSystem::gasPhaseIdx;
                constexpr auto iw = FluidSystem::waterPhaseIdx;

                // Ideally, these would be 'constexpr'.
                const auto haveOil = FluidSystem::phaseIsActive(io);
                const auto haveGas = FluidSystem::phaseIsActive(ig);
                const auto haveWat = FluidSystem::phaseIsActive(iw);

                auto weightedPhaseDensity = [&fs](const auto ip)
                {
                    return fs.saturation(ip).value() * fs.density(ip).value();
                };

                if (haveOil)      { sourceTerms.set(Item::Pressure, fs.pressure(io).value()); }
                else if (haveGas) { sourceTerms.set(Item::Pressure, fs.pressure(ig).value()); }
                else              { sourceTerms.set(Item::Pressure, fs.pressure(iw).value()); }

                // Strictly speaking, assumes SUM(s[p]) == 1.
                auto rho = 0.0;
                if (haveOil) { rho += weightedPhaseDensity(io); }
                if (haveGas) { rho += weightedPhaseDensity(ig); }
                if (haveWat) { rho += weightedPhaseDensity(iw); }

                sourceTerms.set(Item::MixtureDensity, rho);
            }
        );
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    init()
    {
        extractLegacyCellPvtRegionIndex_();
        extractLegacyDepth_();

        gravity_ = simulator_.problem().gravity()[2];

        this->initial_step_ = true;

        // add the eWoms auxiliary module for the wells to the list
        simulator_.model().addAuxiliaryModule(this);

        is_cell_perforated_.resize(local_num_cells_, false);
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    initWellContainer(const int reportStepIdx)
    {
        const uint64_t effective_events_mask = ScheduleEvents::WELL_STATUS_CHANGE
                        + ScheduleEvents::NEW_WELL;
        const auto& events = this->schedule()[reportStepIdx].wellgroup_events();
        for (auto& wellPtr : this->well_container_) {
            const bool well_opened_this_step = this->report_step_starts_ &&
                                               events.hasEvent(wellPtr->name(),
                                                               effective_events_mask);
            wellPtr->init(this->depth_, this->gravity_,
                          this->B_avg_, well_opened_this_step);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    beginReportStep(const int timeStepIdx)
    {
        this->groupStateHelper().setReportStep(timeStepIdx);
        this->report_step_starts_ = true;
        this->report_step_start_events_ = this->schedule()[timeStepIdx].wellgroup_events();

        this->rateConverter_ = std::make_unique<RateConverterType>
            (std::vector<int>(this->local_num_cells_, 0));

        {
            const bool initializeWellState = !this->deserialized_state_pending_;
            const auto enableWellPIScaling = true;
            this->initializeLocalWellStructure(timeStepIdx,
                                               enableWellPIScaling,
                                               initializeWellState);
            this->deserialized_state_pending_ = false;
        }

        this->initializeGroupStructure(timeStepIdx);

        const auto& comm = this->simulator_.vanguard().grid().comm();

        OPM_BEGIN_PARALLEL_TRY_CATCH()
        {
            // Create facility for calculating reservoir voidage volumes for
            // purpose of RESV controls.
            this->rateConverter_->template defineState<ElementContext>(this->simulator_);

            // Update VFP properties.
            {
                const auto& sched_state = this->schedule()[timeStepIdx];

                this->vfp_properties_ = std::make_unique<VFPProperties<Scalar, IndexTraits>>
                    (sched_state.vfpinj(), sched_state.vfpprod(), this->wellState());
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("beginReportStep() failed: ", comm)

        // Store the current well and group states in order to recover in
        // the case of failed iterations
        this->commitWGState();

        this->wellStructureChangedDynamically_ = false;
    }





    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    initializeLocalWellStructure(const int  reportStepIdx,
                                 const bool enableWellPIScaling,
                                 const bool initializeWellState)
    {
        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();

        const auto& comm = this->simulator_.vanguard().grid().comm();

        // Wells drilled by an action are not part of the well set the
        // parallel well bookkeeping was built from.  Register them before
        // anything looks them up.  Collective, hence outside the try/catch.
        this->registerNewParallelWells(reportStepIdx);

        // Wells_ecl_ holds this rank's wells, both open and stopped/shut.
        this->wells_ecl_ = this->getLocalWells(reportStepIdx);
        this->local_parallel_well_info_ =
            this->createLocalParallelWellInfo(this->wells_ecl_);

        // At least initializeWellState() might be throw an exception in
        // UniformTabulated2DFunction.  Playing it safe by extending the
        // scope a bit.
        OPM_BEGIN_PARALLEL_TRY_CATCH()
        {
            if (initializeWellState) {
                this->initializeWellPerfData();
                this->initializeWellState(reportStepIdx);
            }
            this->wbp_.initializeWBPCalculationService();

            if (initializeWellState && this->param_.use_multisegment_well_ && this->anyMSWellOpenLocal()) {
                this->wellState().initWellStateMSWell(this->wells_ecl_, &this->prevWellState(), has_energy_);
            }

            this->initializeWellProdIndCalculators();

            if (enableWellPIScaling && this->schedule()[reportStepIdx].events()
                .hasEvent(ScheduleEvents::Events::WELL_PRODUCTIVITY_INDEX))
            {
                this->runWellPIScaling(reportStepIdx, local_deferredLogger);
            }
        }
        OPM_END_PARALLEL_TRY_CATCH_LOG(local_deferredLogger,
                                       "Failed to initialize local well structure: ",
                                       this->terminal_output_, comm)
    }





    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    initializeGroupStructure(const int reportStepIdx)
    {
        const auto& comm = this->simulator_.vanguard().grid().comm();

        OPM_BEGIN_PARALLEL_TRY_CATCH()
        {
            const auto& fieldGroup =
                this->schedule().getGroup("FIELD", reportStepIdx);

            this->groupStateHelper().setCmodeGroup(fieldGroup);

            // Define per region average pressure calculators for use by
            // pressure maintenance groups (GPMAINT keyword).
            if (this->schedule()[reportStepIdx].has_gpmaint()) {
                this->groupStateHelper().setRegionAveragePressureCalculator(
                    fieldGroup,
                    this->eclState_.fieldProps(),
                    this->regionalAveragePressureCalculator_
                );
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("Failed to initialize group structure: ", comm)
    }





    // called at the beginning of a time step
    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    beginTimeStep()
    {
        OPM_TIMEBLOCK(beginTimeStep);

        const auto reportStep = simulator_.episodeIndex();
        if (this->schedule_.numWells(reportStep) != 0
            || !this->schedule_[reportStep].actions().empty()) {
            this->updateAverageFormationFactor();
        }

        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();

#ifdef RESERVOIR_COUPLING_ENABLED
        auto rescoup_logger_guard = this->rescoupHelper_.setupScopedLogger(local_deferredLogger);
#endif

        this->switched_prod_groups_.clear();
        this->switched_inj_groups_.clear();

        if (this->wellStructureChangedDynamically_) {
            // Something altered the well structure/topology.  Possibly
            // WELSPECS/COMPDAT and/or WELOPEN run from an ACTIONX block.
            // Reconstruct the local wells to account for the new well
            // structure.
            const auto reportStepIdx =
                this->simulator_.episodeIndex();

            // Disable WELPI scaling when well structure is updated in the
            // middle of a report step.
            const auto enableWellPIScaling = false;

            this->initializeLocalWellStructure(reportStepIdx, enableWellPIScaling, true);
            this->initializeGroupStructure(reportStepIdx);

            this->commitWGState();

            // Reset topology flag to signal that we've handled this
            // structure change.  That way we don't end up here in
            // subsequent calls to beginTimeStep() unless there's a new
            // dynamic change to the well structure during a report step.
            this->wellStructureChangedDynamically_ = false;
        }

        this->resetWGState();
#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isReservoirCouplingSlave()) {
            this->rescoupHelper_.updateSlaveGroupCmodesAfterStateReset();
        }
#endif
        const int reportStepIdx = simulator_.episodeIndex();

        this->wellState().updateWellsDefaultALQ(this->schedule(), reportStepIdx, this->summaryState());
        this->wellState().gliftTimeStepInit();

        const double simulationTime = simulator_.time();

        this->well_performance_event_tracker_.beginTimeStep(this->schedule(), reportStepIdx,
                                              this->wellStatusSnapshot());

        OPM_BEGIN_PARALLEL_TRY_CATCH();
        {
            // test wells
            wellTesting(reportStepIdx, simulationTime, local_deferredLogger);

            // Rebuilding the container discards the wells' solve statistics.
            stashWellSolveStats();

            // A WTEST reopen is the simulator's own decision, so record it
            // before the deck is applied below.
            this->well_performance_event_tracker_.accumulate(this->wellStatusSnapshot());

            // create the well container
            createWellContainer(reportStepIdx);
            // New well objects, so no well holds a rejected reopen any more.
            group_tree_reopened_in_step_.clear();

            // The deck has now been applied for this time step.  Its
            // connection changes are events; its well status changes are not.
            this->well_performance_event_tracker_.applyDeckChanges(this->wellStatusSnapshot());

#ifdef RESERVOIR_COUPLING_ENABLED
            if (this->isReservoirCouplingMaster()) {
                if (this->reservoirCouplingMaster().isFirstSubstepOfSyncTimestep()) {
                    this->rescoupHelper_.receiveSlaveGroupData();
                }
            }
#endif

            // we need to update the group data after the well is created
            // to make sure we get the correct mapping.
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ false);

            // Wells are active if they are active wells on at least one process.
            const Grid& grid = simulator_.vanguard().grid();
            this->wells_active_ = grid.comm().max(!this->well_container_.empty());

            // do the initialization for all the wells
            // TODO: to see whether we can postpone of the intialization of the well containers to
            // optimize the usage of the following several member variables
            this->initWellContainer(reportStepIdx);

            // update the updated cell flag
            std::fill(is_cell_perforated_.begin(), is_cell_perforated_.end(), false);
            for (auto& well : well_container_) {
                well->updatePerforatedCell(is_cell_perforated_);
            }

            // calculate the efficiency factors for each well
            this->calculateEfficiencyFactors(reportStepIdx);

            if constexpr (has_polymer_)
            {
                if (PolymerModule::hasPlyshlog() || getPropValue<TypeTag, Properties::EnablePolymerMW>() ) {
                    this->setRepRadiusPerfLength();
                }
            }

        }

        OPM_END_PARALLEL_TRY_CATCH_LOG(local_deferredLogger, "beginTimeStep() failed: ",
                                        this->terminal_output_, simulator_.vanguard().grid().comm());

        for (auto& well : well_container_) {
            well->setVFPProperties(this->vfp_properties_.get());
            well->setGuideRate(&this->guideRate_);
        }

        this->updateFiltrationModelsPreStep(local_deferredLogger);

        // Close completions due to economic reasons
        for (auto& well : well_container_) {
            well->closeCompletions(this->wellTestState());
        }

        // we need the inj_multiplier from the previous time step
        this->initInjMult();

        if (alternative_well_rate_init_) {
            // Update the well rates of well_state_, if only single-phase rates, to
            // have proper multi-phase rates proportional to rates at bhp zero.
            // This is done only for producers, as injectors will only have a single
            // nonzero phase anyway.
            for (const auto& well : well_container_) {
                if (well->isProducer() && !well->wellIsStopped()) {
                    well->initializeProducerWellState(simulator_, this->wellState(), local_deferredLogger);
                }
            }
        }

        for (const auto& well : well_container_) {
            if (well->isVFPActive(local_deferredLogger)){
                well->setPrevSurfaceRates(this->wellState(), this->prevWellState());
            }
        }
        try {
            this->updateWellPotentials(reportStepIdx,
                                       /*onlyAfterEvent*/true,
                                       simulator_.vanguard().summaryConfig(),
                                       local_deferredLogger);
        } catch ( std::runtime_error& e ) {
            const std::string msg = "A zero well potential is returned for output purposes. ";
            local_deferredLogger.warning("WELL_POTENTIAL_CALCULATION_FAILED", msg);
        }
        //update guide rates
        this->guide_rate_handler_.updateGuideRates(
            reportStepIdx, simulationTime, this->wellState(), this->groupState()
        );
        bool slave_needs_well_solution = false;
#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isReservoirCouplingSlave()) {
            if (this->reservoirCouplingSlave().isFirstSubstepOfSyncTimestep()) {
                // The wells have not been solved for this sync step yet, so a well that
                // opens in this report step still carries its WCONPROD target as its rate.
                // See RescoupSendSlaveGroupData::collectSlaveGroupSurfaceProductionRates_().
                this->reservoirCouplingSlave().setWellsSolvedThisSyncStep(false);
                this->rescoupHelper_.sendSlaveGroupDataToMaster();
                this->rescoupHelper_.receiveGroupConstraintsFromMaster();
                this->rescoupHelper_.receiveCoupledNetworkActiveStatus();
                this->groupStateHelper().updateSlaveGroupCmodesFromMaster();
                this->reservoirCouplingSlave().markSlaveGroupsInSchedule(
                    this->schedule_, reportStepIdx);
                this->rescoupHelper_.refreshSlaveGroupTargets();
                slave_needs_well_solution = true;
            }
        }
#endif
        std::string exc_msg;
        auto exc_type = ExceptionType::NONE;
        // update gpmaint targets
        if (this->schedule_[reportStepIdx].has_gpmaint()) {
            for (const auto& calculator : regionalAveragePressureCalculator_) {
                calculator.second->template defineState<ElementContext>(simulator_);
            }
            const double dt = simulator_.timeStepSize();
            const Group& fieldGroup = this->schedule().getGroup("FIELD", reportStepIdx);
            try {
                this->groupStateHelper().updateGpMaintTargetForGroups(fieldGroup,
                                                              regionalAveragePressureCalculator_,
                                                              dt);
            }
            OPM_PARALLEL_CATCH_CLAUSE(exc_type, exc_msg);
        }

        // The balancer only owns production control within an outer iteration
        // that decided so (see updateWellControlsAndNetworkIteration()); until
        // then this timestep starts from the standard targets.
        this->setBalancerOwnsProduction(false);
        balancer_committed_cmodes_.clear();
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        group_tree_initially_solved_.clear();
        group_tree_initial_solve_failed_.clear();
        if (param_.group_tree_initial_balance_ && this->wellsActive()
            && this->groupTreeModeActive_(reportStepIdx)) {
            this->balanceGroupTreeFromPotentials_(reportStepIdx, local_deferredLogger);
        }
        const bool group_tree_mode = param_.group_tree_initialization_
            && this->groupTreeModeActive_(reportStepIdx);
        const auto& production_network = this->schedule()[reportStepIdx].network();
        try {
            // Compute initial well solution for new wells and injectors that change injection type i.e. WAG.
            for (auto& well : well_container_) {
                const uint64_t effective_events_mask = ScheduleEvents::WELL_STATUS_CHANGE
                        + ScheduleEvents::INJECTION_TYPE_CHANGED
                        + ScheduleEvents::WELL_SWITCHED_INJECTOR_PRODUCER
                        + ScheduleEvents::NEW_WELL;

                const auto& events = this->schedule()[reportStepIdx].wellgroup_events();
                const bool event = this->report_step_starts_ && events.hasEvent(well->name(), effective_events_mask);
                const bool dyn_status_change = this->wellState().well(well->name()).status
                        != this->prevWellState().well(well->name()).status;

                if (event || dyn_status_change || slave_needs_well_solution) {
                    // Group-tree workflow: a producer without a valid previous
                    // solution gets the initial solve of
                    // timestep_initialization.md, 6.2, instead. Not a well that
                    // enters the timestep stopped (closed at the end of the
                    // previous one, which is a status change too, or by the
                    // schedule): the initial solve would open it.
                    if (group_tree_mode && well->isProducer() && well->wellEcl().predictionMode()
                        && !well->wellIsStopped()) {
                        try {
                            well->scaleSegmentRatesAndPressure(this->wellState());
                            well->calculateExplicitQuantities(simulator_, this->groupStateHelper());
                            well->updateWellStateWithTarget(simulator_, this->groupStateHelper(), this->wellState());
                            const bool network_well = production_network.active()
                                && production_network.has_node(well->wellEcl().groupName());
                            // Committed to group control by the start-of-step balance.
                            const auto& ws = this->wellState().well(well->indexOfWell());
                            const bool group_controlled = this->balancerOwnsProduction()
                                && ws.production_cmode == Well::ProducerCMode::GRUP
                                && (ws.use_group_target_fallback ? ws.group_target_fallback.has_value()
                                                                 : ws.group_target.has_value());
                            using Result = typename WellInterface<TypeTag>::InitialSolveResult;
                            const auto result = well->initialSolveForGroupTree(
                                simulator_, this->groupStateHelper(), this->wellState(),
                                network_well, group_controlled);
                            if (result == Result::Flows) {
                                group_tree_initially_solved_.insert(well->name());
                            } else if (result == Result::NotConverged) {
                                group_tree_initial_solve_failed_.insert(well->name());
                                local_deferredLogger.warning("WELL_INITIAL_SOLVE_FAILED",
                                    "Initial solve of well " + well->name() + " did not converge; "
                                    "the well is stopped for this timestep and closed at its end");
                            } else {
                                local_deferredLogger.info("Well " + well->name() + " cannot flow at "
                                    "its limits at the start of this timestep; it is stopped");
                            }
                        } catch (const std::exception& e) {
                            well->stopWell(WellInterface<TypeTag>::StopReason::Numerical);
                            well->holdStoppedForTimestep();
                            group_tree_initial_solve_failed_.insert(well->name());
                            local_deferredLogger.warning("WELL_INITIAL_SOLVE_FAILED",
                                "Initial solve of well " + well->name() + " failed: " + e.what()
                                + "; the well is stopped for this timestep and closed at its end");
                        }
                        continue;
                    }
                    try {
                        well->scaleSegmentRatesAndPressure(this->wellState());
                        well->calculateExplicitQuantities(simulator_, this->groupStateHelper());
                        well->updateWellStateWithTarget(simulator_, this->groupStateHelper(), this->wellState());
                        well->updatePrimaryVariables(this->groupStateHelper());
                        well->solveWellEquation(
                            simulator_, this->groupStateHelper(), this->wellState()
                        );
                    } catch (const std::exception& e) {
                        const std::string msg = "Compute initial well solution for new well " + well->name() + " failed. Continue with zero initial rates";
                        local_deferredLogger.warning("WELL_INITIAL_SOLVE_FAILED", msg);
                    }
                }
            }
        }
        // Catch clauses for all errors setting exc_type and exc_msg
        OPM_PARALLEL_CATCH_CLAUSE(exc_type, exc_msg);

#ifdef RESERVOIR_COUPLING_ENABLED
        if (slave_needs_well_solution) {  // isReservoirCouplingSlave()
            // The initial well solve above has run, so the well states now hold solved rates.
            this->reservoirCouplingSlave().setWellsSolvedThisSyncStep(true);
            // Need to update group data based on new well solution.
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ false);
            this->rescoupHelper_.sendSlaveGroupDataToMaster();
            // The master recomputes the constraints from the solved rates.
            this->rescoupHelper_.receiveRefreshedGroupConstraintsFromMaster();
        }
        else if (this->isReservoirCouplingMaster()) {
            if (this->reservoirCouplingMaster().isFirstSubstepOfSyncTimestep()) {
                this->rescoupHelper_.sendMasterGroupConstraintsToSlaves();
                this->rescoupHelper_.sendCoupledNetworkActiveStatus();
                this->rescoupHelper_.receiveSlaveGroupData();
                // The rates just received are solved for this sync step, the
                // ones the constraints above were computed from were not.
                this->rescoupHelper_.refreshAndSendGroupConstraints();
            }
        }
#endif

        if (exc_type != ExceptionType::NONE) {
            const std::string msg = "Compute initial well solution for new wells failed. Continue with zero initial rates";
            local_deferredLogger.warning("WELL_INITIAL_SOLVE_FAILED", msg);
        }

        if (param_.log_well_anchors_) {
            this->logWellAnchors_(reportStepIdx, local_deferredLogger);
        }

        const auto& comm = simulator_.vanguard().grid().comm();
        logAndCheckForExceptionsAndThrow(local_deferredLogger,
                                         exc_type, "beginTimeStep() failed: " + exc_msg, this->terminal_output_, comm);

    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateFailed()
    {
        this->BlackoilWellModelGeneric<Scalar, IndexTraits>::updateFailed();
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    advanceTimeLevel()
    {
        this->BlackoilWellModelGeneric<Scalar, IndexTraits>::advanceTimeLevel();
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    logWellAnchors_(const int reportStepIdx, DeferredLogger& deferred_logger)
    {
        using Status = typename WellInterface<TypeTag>::Anchor::Status;
        const auto statusName = [](const Status s) {
            switch (s) {
            case Status::Flows:       return "flows";
            case Status::Capped:      return "capped at the table's highest THP";
            case Status::NoFlow:      return "cannot flow in the table's THP range";
            case Status::SolveFailed: return "BHP-controlled solve failed";
            }
            return "?";
        };
        const auto& pu = this->phaseUsage();
        const auto phaseRate = [&pu](const std::vector<Scalar>& rates, const int canonical) {
            const int a = pu.phaseIsActive(canonical) ? pu.canonicalToActivePhaseIdx(canonical) : -1;
            return (a >= 0 && a < static_cast<int>(rates.size())) ? -rates[a] * unit::day : Scalar{0};
        };
        for (const auto& well : well_container_) {
            if (!well->isProducer() || !well->wellEcl().predictionMode()
                || well->wellEcl().productionControls(this->summaryState()).vfp_table_number <= 0) {
                continue;
            }
            // Every rank holding part of a distributed well takes part in its
            // solves; only the owner reports.
            // The THP the well currently sees (the node pressure, or its deck
            // limit) is the start for a well that is not flowing.
            std::optional<Scalar> start_thp;
            if (well->wellHasTHPConstraints(this->summaryState())) {
                start_thp = well->getTHPConstraint(this->summaryState());
            }
            const auto anchor = well->computeAnchor(simulator_, simulator_.timeStepSize(),
                                                    this->groupStateHelper(), this->wellState(),
                                                    start_thp);
            if (!well->parallelWellInfo().isOwner()) {
                continue;
            }
            const Scalar thp_limit = well->getTHPConstraint(this->summaryState());
            std::string where = anchor.final_failure.empty()
                ? std::string("no anchor") : "no anchor (" + anchor.final_failure + ")";
            if (anchor.status == Status::Flows || anchor.status == Status::Capped) {
                const std::string final_solve = anchor.final_solved
                    ? fmt::format("final solve: THP {:.3f} bar", anchor.final_thp / unit::barsa)
                    : "final solve failed (" + anchor.final_failure + "), rates from the IPR";
                where = fmt::format("max flowing THP {:.3f} bar; {}; bhp {:.3f} bar, oil {:.4g} / "
                                    "gas {:.4g} / water {:.4g} m3/day; THP limit {:.3f} bar ({}), "
                                    "margin {:.3f} bar",
                                    anchor.thp / unit::barsa, final_solve, anchor.bhp / unit::barsa,
                                    phaseRate(anchor.rates, IndexTraits::oilPhaseIdx),
                                    phaseRate(anchor.rates, IndexTraits::gasPhaseIdx),
                                    phaseRate(anchor.rates, IndexTraits::waterPhaseIdx),
                                    thp_limit / unit::barsa,
                                    well->getDynamicThpLimit().has_value() ? "network" : "deck",
                                    (anchor.thp - thp_limit) / unit::barsa);
            }
            using Start = typename WellInterface<TypeTag>::Anchor::Start;
            const char* start = anchor.start == Start::CurrentState ? "current state"
                : (anchor.start == Start::GivenThp ? "THP limit" : "table's lowest THP");
            deferred_logger.debug(fmt::format("Anchor: well {} at report step {}: {} after {} round(s) "
                                              "from the {}; {}",
                                              well->name(), reportStepIdx, statusName(anchor.status),
                                              anchor.rounds, start, where));
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::wellTesting(const int timeStepIdx,
                                            const double simulationTime,
                                            DeferredLogger& deferred_logger)
    {
        for (const std::string& well_name : this->getWellsForTesting(timeStepIdx, simulationTime)) {
            const Well& wellEcl = this->schedule().getWell(well_name, timeStepIdx);
            if (wellEcl.getStatus() == Well::Status::SHUT)
                continue;

            WellInterfacePtr well = createWellForWellTest(well_name, timeStepIdx, deferred_logger);
            // some preparation before the well can be used
            well->init(depth_, gravity_, B_avg_, true);

            Scalar well_efficiency_factor = wellEcl.getEfficiencyFactor() *
                                            this->wellState().getGlobalEfficiencyScalingFactor(well_name);
            this->groupStateHelper().accumulateGroupEfficiencyFactor(
                this->schedule().getGroup(wellEcl.groupName(), timeStepIdx),
                well_efficiency_factor
            );

            well->setWellEfficiencyFactor(well_efficiency_factor);
            well->setVFPProperties(this->vfp_properties_.get());
            well->setGuideRate(&this->guideRate_);

            // initialize rates/previous rates to prevent zero fractions in vfp-interpolation
            if (well->isProducer() && alternative_well_rate_init_) {
                well->initializeProducerWellState(simulator_, this->wellState(), deferred_logger);
            }
            if (well->isVFPActive(deferred_logger)) {
                well->setPrevSurfaceRates(this->wellState(), this->prevWellState());
            }

            this->network_.initializeWell(*well);

            try {
                using GLiftEclWells = typename GasLiftGroupInfo<Scalar, IndexTraits>::GLiftEclWells;
                GLiftEclWells ecl_well_map;
                gaslift_.initGliftEclWellMap(well_container_, ecl_well_map);
                well->wellTesting(simulator_,
                                  simulationTime,
                                  this->groupStateHelper(),
                                  this->wellState(),
                                  this->wellTestState(),
                                  ecl_well_map,
                                  this->well_open_times_);
            } catch (const std::exception& e) {
                const std::string msg =
                  fmt::format(fmt::runtime("Exception during testing of well: {}. The well will not open.\n"
                                           "Exception message: {}"), wellEcl.name(), e.what());
                deferred_logger.warning("WELL_TESTING_FAILED", msg);
            }
            // The tested well is a temporary; keep its solve statistics.
            addSolveStats(*well);
        }
    }

    // called at the end of a report step
    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    endReportStep()
    {
        // Clear the communication data structures for above values.
        for (auto&& pinfo : this->local_parallel_well_info_)
        {
            pinfo.get().clear();
        }
    }





    // called at the end of a report step
    template<typename TypeTag>
    const SimulatorReportSingle&
    BlackoilWellModel<TypeTag>::
    lastReport() const {return last_report_; }





    // called at the end of a time step
    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    timeStepSucceeded(const double simulationTime, const double dt)
    {
        this->closed_this_step_.clear();
        this->retry_shut_wells_.clear();

        // time step is finished and we are not any more at the beginning of an report step
        this->report_step_starts_ = false;
        const int reportStepIdx = simulator_.episodeIndex();

        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();
        for (const auto& well : well_container_) {
            if (getPropValue<TypeTag, Properties::EnablePolymerMW>() && well->isInjector()) {
                well->updateWaterThroughput(dt, this->wellState());
            }
        }
        // update connection transmissibility factor and d factor (if applicable) in the wellstate
        for (const auto& well : well_container_) {
            well->updateConnectionTransmissibilityFactor(simulator_, this->wellState().well(well->indexOfWell()));
            well->updateConnectionDFactor(simulator_, this->wellState().well(well->indexOfWell()));
        }

        if constexpr (getPropValue<TypeTag, Properties::EnableMech>()) {
            // Split injector connection flow between matrix and fracture
            // for wells with registered fracture contributions.
            updateWellFractureFlowSplit<FluidSystem, Scalar>(
                this->simulator_, this->well_container_,
                this->wellState(), this->nupcolWellState());
        }
        {
            // Filtration (WINJDAM/WINJFCNC) is carried by the injected phase of
            // each injector (water, gas or oil).
            const auto inv_b = [this](const int cell_index, const unsigned canonical_phase) -> Scalar
            {
                if (!FluidSystem::phaseIsActive(canonical_phase)) {
                    return Scalar{1};
                }
                const auto& intQuants = this->simulator_.model()
                    .intensiveQuantities(cell_index, /*timeIdx=*/0);
                return getValue(intQuants.fluidState().invB(canonical_phase));
            };
            this->updateFiltrationModelsPostStep(dt, inv_b, local_deferredLogger);
        }

        // WINJMULT: At the end of the time step, update the inj_multiplier saved in WellState for later use
        this->updateInjMult(local_deferredLogger);

        // report well switching
        for (const auto& well : well_container_) {
            well->reportWellSwitching(this->wellState().well(well->indexOfWell()), local_deferredLogger);
        }
        // report group switching
        if (this->terminal_output_) {
            this->reportGroupSwitching(local_deferredLogger);
        }

        // SOURCE-only models have no well rates to convert. Use the global
        // schedule count so all MPI ranks make the same collective decision,
        // including ranks without local wells and schedules with shut wells.
        // Actions may introduce the first well during this report step.
        if (this->schedule_.numWells(reportStepIdx) != 0
            || !this->schedule_[reportStepIdx].actions().empty()
            || this->isReservoirCouplingMaster()) {
            rateConverter_->template defineState<ElementContext>(simulator_);
        }

        // calculate the well potentials
        try {
            this->updateWellPotentials(reportStepIdx,
                                       /*onlyAfterEvent*/false,
                                       simulator_.vanguard().summaryConfig(),
                                       local_deferredLogger);
        } catch ( std::runtime_error& e ) {
            const std::string msg = "A zero well potential is returned for output purposes. ";
            local_deferredLogger.warning("WELL_POTENTIAL_CALCULATION_FAILED", msg);
        }

        // simulationTime is the start of the step that has just been completed,
        // but a well shut by the economic or physical limit checks below keeps
        // flowing until its end. Record that instant as the closure time, so
        // the WTEST re-test countdown starts when the well actually stops.
        const double closure_time = simulationTime + dt;

        updateWellTestState(closure_time, this->wellTestState());

        // check group sales limits at the end of the timestep
        const Group& fieldGroup = this->schedule_.getGroup("FIELD", reportStepIdx);
        this->checkGEconLimits(fieldGroup, closure_time,
                               simulator_.episodeIndex(), local_deferredLogger);
        this->checkGconsaleLimits(fieldGroup, this->wellState(),
                                  simulator_.episodeIndex(), local_deferredLogger);

        this->well_performance_event_tracker_.accumulate(this->wellStatusSnapshot());

        this->calculateProductivityIndexValues(local_deferredLogger);

        // See WellInterface::consolidatePhaseMixingRates.
        for (const auto& well : well_container_) {
            well->consolidatePhaseMixingRates(this->wellState());
        }

        this->groupStateHelper().updateNONEProductionGroups();

#ifdef RESERVOIR_COUPLING_ENABLED
        this->rescoupHelper_.rescoupSyncSummaryData();
#endif
        this->well_performance_event_tracker_.commitTimeStep(this->schedule(), reportStepIdx);
        this->commitWGState();

        //reporting output temperatures
        this->computeWellTemperature();
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    computeTotalRatesForDof(RateVector& rate,
                            unsigned elemIdx) const
    {
        rate = 0;

        if (!is_cell_perforated_[elemIdx] || cellRates_.count(elemIdx) == 0) {
            return;
        }

        rate = cellRates_.at(elemIdx);
    }


    template<typename TypeTag>
    template <class Context>
    void
    BlackoilWellModel<TypeTag>::
    computeTotalRatesForDof(RateVector& rate,
                            const Context& context,
                            unsigned spaceIdx,
                            unsigned timeIdx) const
    {
        rate = 0;
        int elemIdx = context.globalSpaceIndex(spaceIdx, timeIdx);

        if (!is_cell_perforated_[elemIdx] || cellRates_.count(elemIdx) == 0) {
            return;
        }

        rate = cellRates_.at(elemIdx);
    }



    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    initializeWellState(const int timeStepIdx)
    {
        const auto pressIx = []()
        {
            if (Indices::oilEnabled)   { return FluidSystem::oilPhaseIdx;   }
            if (Indices::waterEnabled) { return FluidSystem::waterPhaseIdx; }

            return FluidSystem::gasPhaseIdx;
        }();

        auto cellPressures = std::vector<Scalar>(this->local_num_cells_, Scalar{0});
        auto cellTemperatures = std::vector<Scalar>(this->local_num_cells_, Scalar{0});

        auto elemCtx = ElementContext { this->simulator_ };
        const auto& gridView = this->simulator_.vanguard().gridView();

        OPM_BEGIN_PARALLEL_TRY_CATCH();
        for (const auto& elem : elements(gridView, Dune::Partitions::interior)) {
            elemCtx.updatePrimaryStencil(elem);
            elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);

            const auto ix = elemCtx.globalSpaceIndex(/*spaceIdx=*/0, /*timeIdx=*/0);
            const auto& fs = elemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0).fluidState();

            cellPressures[ix] = fs.pressure(pressIx).value();
            cellTemperatures[ix] = fs.temperature(0).value();
        }
        OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel::initializeWellState() failed: ",
                                   this->simulator_.vanguard().grid().comm());

        this->wellState().init(cellPressures, cellTemperatures, this->schedule(), this->wells_ecl_,
                               this->local_parallel_well_info_, timeStepIdx,
                               &this->prevWellState(), this->well_perf_data_,
                               this->summaryState(), simulator_.vanguard().enableDistributedWells());
    }





    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    createWellContainer(const int report_step)
    {
        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();

        const int nw = this->numLocalWells();

        well_container_.clear();

        if (nw > 0) {
            well_container_.reserve(nw);

            const auto& wmatcher = this->schedule().wellMatcher(report_step);
            const auto& wcycle = this->schedule()[report_step].wcycle.get();

            // First loop and check for status changes. This is necessary
            // as wcycle needs the updated open/close times.
            std::ranges::for_each(this->wells_ecl_,
                          [this, &wg_events = this->report_step_start_events_](const auto& well_ecl)
                          {
                              if (!well_ecl.hasConnections()) {
                                  // No connections in this well.  Nothing to do.
                                  return;
                              }

                              constexpr auto events_mask = ScheduleEvents::WELL_STATUS_CHANGE |
                                                           ScheduleEvents::REQUEST_OPEN_WELL |
                                                           ScheduleEvents::REQUEST_SHUT_WELL;
                              const bool well_event =
                                  this->report_step_starts_ &&
                                  wg_events.hasEvent(well_ecl.name(), events_mask);
                              // WCYCLE is suspendended by explicit SHUT events by the user.
                              // and restarted after explicit OPEN events.
                              // Note: OPEN or SHUT event does not necessary mean the well
                              // actually opened or shut at this point as the simulator could
                              // have done this by operabilty checks and well testing. This
                              // may need further testing and imply code changes to cope with
                              // these corner cases.
                              if (well_event) {
                                  if (well_ecl.getStatus() == WellStatus::OPEN) {
                                      this->well_open_times_.insert_or_assign(well_ecl.name(),
                                                                              this->simulator_.time());
                                      this->well_close_times_.erase(well_ecl.name());
                                  } else if (well_ecl.getStatus() == WellStatus::SHUT) {
                                      this->well_close_times_.insert_or_assign(well_ecl.name(),
                                                                               this->simulator_.time());
                                      this->well_open_times_.erase(well_ecl.name());
                                  }
                              }
                          });

            // Grab wcycle states. This needs to run before the schedule gets processed
            const auto cycle_states = wcycle.wellStatus(this->simulator_.time(),
                                                         wmatcher,
                                                         this->well_open_times_,
                                                         this->well_close_times_);

            for (int w = 0; w < nw; ++w) {
                const Well& well_ecl = this->wells_ecl_[w];

                if (!well_ecl.hasConnections()) {
                    // No connections in this well.  Nothing to do.
                    continue;
                }

                const std::string& well_name = well_ecl.name();
                const auto well_status = this->schedule()
                    .getWell(well_name, report_step).getStatus();

                const bool shut_event = this->wellState().well(w).events.hasEvent(ScheduleEvents::WELL_STATUS_CHANGE)
                                    && well_status == Well::Status::SHUT;
                const bool open_event = this->wellState().well(w).events.hasEvent(ScheduleEvents::WELL_STATUS_CHANGE)
                                    && well_status == Well::Status::OPEN;
                const auto& ws = this->wellState().well(well_name);

                if (shut_event && ws.status != Well::Status::SHUT) {
                    this->closed_this_step_.insert(well_name);
                    this->wellState().shutWell(w);
                } else if (open_event && ws.status != Well::Status::OPEN) {
                    this->wellState().openWell(w);
                }

                // A new WCON keywords can re-open a well that was closed/shut due to Physical limit
                this->honorOpenRequest(well_name, this->wellState().well(w).events,
                                       this->simulator_.time());

                // WELOPEN/COMPDAT can reopen individual connections shut at run
                // time by physical/economic limits, without touching the rest
                // of the well.  Act only when the well is open (a SHUT well
                // would not flow) and the schedule changed completions this
                // step (global COMPLETION_CHANGE, set by both COMPDAT and
                // WELOPEN).
                auto& well_test_state = this->wellTestState();
                const auto& sched_state = this->schedule()[report_step];
                const bool may_reopen_completions =
                    ws.status == Well::Status::OPEN &&
                    sched_state.events().hasEvent(ScheduleEvents::COMPLETION_CHANGE) &&
                    well_test_state.num_closed_completions() > 0;

                if (may_reopen_completions) {
                    const auto& completion_events = sched_state.wellcompletion_events();
                    for (const auto& connection : well_ecl.getConnections()) {
                        const int complnum = connection.complnum();

                        // Reopen only connections currently shut at run time
                        // that are explicitly requested OPEN this step.
                        if (!well_test_state.completion_is_closed(well_name, complnum) ||
                            !completion_events.hasEvent(well_name, complnum, ScheduleEvents::REQUEST_OPEN_COMPLETION)) {
                            continue;
                        }

                        // ... but not one closed during the current timestep
                        const bool closed_this_step =
                            (well_test_state.lastCompletionCloseTime(well_name, complnum) == simulator_.time());
                        if (closed_this_step) {
                            continue;
                        }

                        well_test_state.open_completion(well_name, complnum);
                        local_deferredLogger.info(
                            fmt::format("Completion {} - block ({}, {}, {}) for well {} "
                                        "is reopened due to an explicit WELOPEN/COMPDAT "
                                        "OPEN request",
                                        complnum,
                                        connection.getI() + 1,
                                        connection.getJ() + 1,
                                        connection.getK() + 1,
                                        well_name));
                    }
                }

                // TODO: should we do this for all kinds of closing reasons?
                // something like wellTestState().hasWell(well_name)?
                if (this->wellTestState().well_is_closed(well_name))
                {
                    if (this->closedWellStatus(well_ecl) == WellStatus::SHUT)
                    {
                        this->wellState().shutWell(w);
                        this->well_close_times_.erase(well_name);
                        this->well_open_times_.erase(well_name);
                        continue;
                    }
                    // stopped wells are added to the container but marked as stopped
                    this->wellState().stopWell(w);
                }

                // shut wells with zero rante constraints and disallowing
                if (!well_ecl.getAllowCrossFlow()) {
                    const bool any_zero_rate_constraint = well_ecl.isProducer()
                        ? well_ecl.productionControls(this->summaryState_).anyZeroRateConstraint()
                        : well_ecl.injectionControls(this->summaryState_).anyZeroRateConstraint();
                    if (any_zero_rate_constraint) {
                        // Treat as shut, do not add to container.
                        local_deferredLogger.debug(fmt::format(fmt::runtime("  Well {} gets shut due to having zero rate constraint and disallowing crossflow "), well_ecl.name()));
                        this->wellState().shutWell(w);
                        this->well_close_times_.erase(well_name);
                        this->well_open_times_.erase(well_name);
                        continue;
                    }
                }

                if (!wcycle.empty()) {
                    const auto it = cycle_states.find(well_name);
                    if (it != cycle_states.end()) {
                        if (!it->second || well_status == Well::Status::SHUT) {
                            // If well is shut in schedule we keep it shut
                            if (well_status == Well::Status::SHUT) {
                                this->well_open_times_.erase(well_name);
                                this->well_close_times_.erase(well_name);
                            }
                            this->wellState().shutWell(w);
                            continue;
                        } else {
                            this->wellState().openWell(w);
                        }
                    }
                }

                // We dont add SHUT wells to the container
                if (ws.status == Well::Status::SHUT) {
                    continue;
                }

                well_container_.emplace_back(this->createWellPointer(w, report_step));

                if (ws.status == Well::Status::STOP) {
                    well_container_.back()->stopWell(WellInterface<TypeTag>::StopReason::Schedule);
                    this->well_close_times_.erase(well_name);
                    this->well_open_times_.erase(well_name);
                }
            }

            if (!wcycle.empty()) {
                const auto schedule_open =
                    [&wg_events = this->report_step_start_events_](const std::string& name)
                    {
                        return wg_events.hasEvent(name, ScheduleEvents::REQUEST_OPEN_WELL);
                    };
                for (const auto& [wname, wscale] : wcycle.efficiencyScale(this->simulator_.time(),
                                                                          this->simulator_.timeStepSize(),
                                                                          wmatcher,
                                                                          this->well_open_times_,
                                                                          schedule_open))
                {
                    this->wellState().updateEfficiencyScalingFactor(wname, wscale);
                    this->schedule_.add_event(ScheduleEvents::WELLGROUP_EFFICIENCY_UPDATE, report_step);
                }
            }
        }

        this->well_container_generic_.clear();
        for (auto& w : well_container_) {
            this->well_container_generic_.push_back(w.get());
        }

        this->network_.initialize(report_step);

        this->wbp_.registerOpenWellsForWBPCalculation();
    }





    template <typename TypeTag>
    typename BlackoilWellModel<TypeTag>::WellInterfacePtr
    BlackoilWellModel<TypeTag>::
    createWellPointer(const int wellID, const int report_step) const
    {
        const auto is_multiseg = this->wells_ecl_[wellID].isMultiSegment();

        if (! (this->param_.use_multisegment_well_ && is_multiseg)) {
            return this->template createTypedWellPointer<StandardWell<TypeTag>>(wellID, report_step);
        }
        else {
            return this->template createTypedWellPointer<MultisegmentWell<TypeTag>>(wellID, report_step);
        }
    }





    template <typename TypeTag>
    template <typename WellType>
    std::unique_ptr<WellType>
    BlackoilWellModel<TypeTag>::
    createTypedWellPointer(const int wellID, const int time_step) const
    {
        // Use the pvtRegionIdx from the top cell
        const auto& perf_data = this->well_perf_data_[wellID];

        // Cater for case where local part might have no perforations.
        const auto pvtreg = perf_data.empty()
            ? 0 : this->pvt_region_idx_[perf_data.front().cell_index];

        const auto& parallel_well_info = this->local_parallel_well_info_[wellID].get();
        const auto global_pvtreg = parallel_well_info.broadcastFirstPerforationValue(pvtreg);

        return std::make_unique<WellType>(this->wells_ecl_[wellID],
                                          parallel_well_info,
                                          time_step,
                                          this->param_,
                                          *this->rateConverter_,
                                          global_pvtreg,
                                          this->numConservationQuantities(),
                                          this->numPhases(),
                                          wellID,
                                          perf_data);
    }





    template<typename TypeTag>
    typename BlackoilWellModel<TypeTag>::WellInterfacePtr
    BlackoilWellModel<TypeTag>::
    createWellForWellTest(const std::string& well_name,
                          const int report_step,
                          DeferredLogger& deferred_logger) const
    {
        // Finding the location of the well in wells_ecl
        const auto it =
            std::ranges::find_if(this->wells_ecl_,
                                 [&well_name](const auto& w)
                                 { return well_name == w.name(); });
        // It should be able to find in wells_ecl.
        if (it == this->wells_ecl_.end()) {
            OPM_DEFLOG_THROW(std::logic_error,
                             fmt::format(fmt::runtime("Could not find well {} in wells_ecl"), well_name),
                             deferred_logger);
        }

        const int pos = static_cast<int>(std::distance(this->wells_ecl_.begin(), it));
        return this->createWellPointer(pos, report_step);
    }



    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    assemble(const double dt)
    {
        OPM_TIMEFUNCTION();
        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();

        const auto& iterCtx = simulator_.problem().iterationContext();

        if constexpr (BlackoilWellModelGasLift<TypeTag>::glift_debug) {
            if (gaslift_.terminalOutput()) {
                const std::string msg =
                    fmt::format(fmt::runtime("assemble() : iteration {}"), iterCtx.iteration());
                gaslift_.gliftDebug(msg, local_deferredLogger);
            }
        }
        last_report_ = SimulatorReportSingle();
        Dune::Timer perfTimer;
        perfTimer.start();
        this->closed_offending_wells_.clear();

        {
            if (iterCtx.needsTimestepInit()) {
                this->updateNetworkActiveState_();
            }
            const int episodeIdx = simulator_.episodeIndex();
            if (!this->wellsActive() && !details::anyNetworkActive(this->schedule(), episodeIdx)) {
                return;
            }
        }

        // Timestep initialization: should run once at the start of each timestep.
        if (iterCtx.needsTimestepInit() && this->wellsActive()) {
            OPM_TIMEBLOCK(firstIterationAssemble);
            Dune::Timer prepareTimer;
            prepareTimer.start();
            // try-catch is needed here as updateWellControls
            // contains global communication and has either to
            // be reached by all processes or all need to abort
            // before.
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            {
                calculateExplicitQuantities();
                prepareTimeStep(local_deferredLogger);
            }
            OPM_END_PARALLEL_TRY_CATCH_LOG(local_deferredLogger,
                                           "assemble() failed during well initialization: ",
                                           this->terminal_output_, grid().comm());
            last_report_.well_facility_time += prepareTimer.stop();
        }

        Dune::Timer networkTimer;
        networkTimer.start();
        // prepareTimeStep() has just solved every well at this reservoir state
        // (the first global iteration): the group-tree workflow's first round
        // need not solve them again.
        wells_solved_this_iteration_ = param_.group_tree_initialization_
            && iterCtx.needsTimestepInit() && this->wellsActive()
            && param_.solve_welleq_initially_;
        const bool well_group_control_changed = updateWellControlsAndNetwork(
                            /*mandatory_network_balance=*/false,
                            dt,
                            local_deferredLogger);
        // the control/network update is part of the facility calculations,
        // together with the time step preparation of the wells above
        const double network_time = networkTimer.stop();
        last_report_.well_control_network_time += network_time;
        last_report_.well_facility_time += network_time;
        wells_solved_this_iteration_ = false;

        // even when there is no wells active, the network nodal pressure still need to be updated through updateWellControlsAndNetwork()
        // but there is no need to assemble the well equations
        if ( ! this->wellsActive() ) {
            return;
        }

        assembleWellEqWithoutIteration(dt);
        // Pre-compute cell rates to we don't have to do this for every cell during linearization...
        updateCellRates();

        // collect the statistics for the standalone well solves done since
        // the last assembly (prepareTimeStep, well testing and well
        // potential calculations)
        collectWellSolveStats();

        // if group or well control changes we don't consider the
        // case converged
        last_report_.well_group_control_changed = well_group_control_changed;
        last_report_.assemble_time_well += perfTimer.stop();
    }




    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    collectWellSolveStats()
    {
        stashWellSolveStats();
        const auto& stats = pending_solve_stats_;
        last_report_.well_solve_time += stats.solve_time;
        last_report_.well_potential_solve_time += stats.potential_solve_time;
        last_report_.well_solve_assemble_time += stats.assemble_time;
        last_report_.well_solve_linear_solve_time += stats.linear_solve_time;
        last_report_.total_well_iterations += stats.iterations;
        last_report_.total_well_potential_iterations += stats.potential_iterations;
        pending_solve_stats_ = {};
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    stashWellSolveStats()
    {
        for (const auto& well : well_container_) {
            addSolveStats(*well);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    addSolveStats(const WellInterface<TypeTag>& well)
    {
        auto& pending = pending_solve_stats_;
        const auto& stats = well.solveStats();
        pending.solve_time += stats.solve_time;
        pending.potential_solve_time += stats.potential_solve_time;
        pending.assemble_time += stats.assemble_time;
        pending.linear_solve_time += stats.linear_solve_time;
        pending.iterations += stats.iterations;
        pending.potential_iterations += stats.potential_iterations;
        well.resetSolveStats();
    }




    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    updateWellControlsAndNetwork(const bool mandatory_network_balance,
                                 const double dt,
                                 DeferredLogger& local_deferredLogger)
    {
        OPM_TIMEFUNCTION();
        // not necessarily that we always need to update once of the network solutions
        bool do_network_update = true;
        bool well_group_control_changed = false;
        Scalar network_imbalance = 0.0;
        // after certain number of the iterations, we use relaxed tolerance for the network update
        const std::size_t iteration_to_relax = param_.network_max_strict_outer_iterations_;
        // after certain number of the iterations, we terminate
        const std::size_t max_iteration = param_.network_max_outer_iterations_;
        std::size_t network_update_iteration = 0;
        network_needs_more_balancing_force_another_newton_iteration_ = false;
        // Decided once for the whole loop: the group-tree workflow's A rounds
        // take the place of the ordinary outer iterations.
        const bool group_tree_workflow = this->useGroupTreeWorkflow_(mandatory_network_balance);
        // How long a group-tree stop is held (timestep_workflow.md, Q3). Well
        // objects are recreated every timestep, so "timestep" needs no release
        // here at all.
        {
            const auto& hold = param_.group_tree_stop_hold_;
            if (hold != "iteration" && hold != "timestep" && hold != "nupcol") {
                OPM_DEFLOG_THROW(std::runtime_error,
                                 "Invalid value '" + hold + "' for --group-tree-stop-hold; "
                                 "expected iteration, timestep or nupcol", local_deferredLogger);
            }
            const int reportStepIdx = simulator_.episodeIndex();
            const bool release = hold == "iteration"
                || (hold == "nupcol" && !simulator_.problem().iterationContext()
                        .withinNupcol(this->schedule()[reportStepIdx].nupcol()));
            if (release) {
                for (const auto& well : well_container_) {
                    well->holdStopped(false);
                }
            }
        }
        while (do_network_update) {
            if (!this->isRescoupSlaveCoupledNetworkIteration_()
                && network_update_iteration >= max_iteration ) {
                const int episodeIdx = simulator_.episodeIndex();
                const auto& balance = this->schedule()[episodeIdx].network_balance();
                // If the imbalance is already within tolerance, the network is converged; the
                // outer loop continued only due to ALQ or control changes. Don't report this
                // as an unconverged result -- just break quietly.
                if (network_imbalance <= balance.pressure_tolerance()) {
                    break;
                }
                // only output to terminal if we at the last newton iterations where we try to balance the network.
                if (this->network_.willBalanceOnNextIteration(episodeIdx)) {
                    if (this->terminal_output_) {
                        const std::string msg = fmt::format("Maximum of {:d} network iterations has been used and we stop the update, \n"
                            "and try again after the next Newton iteration (imbalance = {:.2e} bar)",
                            max_iteration, network_imbalance*1.0e-5);
                        local_deferredLogger.debug(msg);
                    }
                    // To avoid stopping the newton iterations too early, before the network is converged,
                    // we need to report it
                    network_needs_more_balancing_force_another_newton_iteration_ = true;
                } else {
                    if (this->terminal_output_) {
                        const std::string msg = fmt::format("Maximum of {:d} network iterations has been used and we stop the update. \n"
                            "The simulator will continue with unconverged network results (imbalance = {:.2e} bar)",
                            max_iteration, network_imbalance*1.0e-5);
                        local_deferredLogger.info(msg);
                    }
                }
                break;
            }
            if (this->terminal_output_ && (network_update_iteration == iteration_to_relax) ) {
                local_deferredLogger.debug("We begin using relaxed tolerance for network update now after " + std::to_string(iteration_to_relax) + " iterations ");
            }
            const bool relax_network_balance = network_update_iteration >= iteration_to_relax;
            // Never optimize gas lift in last iteration, to allow network convergence (unless max_iter < 2)
            const bool optimize_gas_lift = ( (network_update_iteration + 1) < std::max(max_iteration, static_cast<std::size_t>(2)) );
            if (group_tree_workflow) {
                // A1 on the first round, unless prepareTimeStep() has just
                // solved every well at this reservoir state.
                std::tie(well_group_control_changed, do_network_update, network_imbalance) =
                    updateGroupTreeNetworkIteration_(network_update_iteration == 0
                                                         && !wells_solved_this_iteration_,
                                                     relax_network_balance, dt, local_deferredLogger);
            } else {
                std::tie(well_group_control_changed, do_network_update, network_imbalance) =
                    updateWellControlsAndNetworkIteration(mandatory_network_balance, relax_network_balance, optimize_gas_lift, dt,local_deferredLogger);
            }
            ++network_update_iteration;
        }
        if (group_tree_workflow) {
            // The injection networks only once production has settled: with the
            // reservoir frozen, production feeds injection (VREP / REIN) one way
            // and nothing flows back (timestep_workflow.md, Q5).
            this->network_.update(mandatory_network_balance, local_deferredLogger,
                                  /*relax_network_tolerance=*/false,
                                  details::DomainScope::Injection);
        }
        if (this->isRescoupMasterCoupledNetworkIteration_()) {
            this->sendSlaveNetworkLoopTerminationSignal_();
        }
        // only count the balancing iterations when a network is active
        if (this->schedule()[simulator_.episodeIndex()].network().active()) {
            last_report_.total_network_iterations += network_update_iteration;
        }
        return well_group_control_changed;
    }




    template<typename TypeTag>
    std::tuple<bool, bool, typename BlackoilWellModel<TypeTag>::Scalar>
    BlackoilWellModel<TypeTag>::
    updateWellControlsAndNetworkIteration(const bool mandatory_network_balance,
                                          const bool relax_network_tolerance,
                                          const bool optimize_gas_lift,
                                          const double dt,
                                          DeferredLogger& local_deferredLogger)
    {
        OPM_TIMEFUNCTION();
        const int reportStepIdx = simulator_.episodeIndex();

#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isRescoupSlaveCoupledNetworkIteration_()) {
            this->rescoupHelper_.receiveMasterGroupNodePressuresFromMaster();
        }
#endif
        Dune::Timer groupTimer;
        groupTimer.start();
        const auto& iterCtx = simulator_.problem().iterationContext();
        const int nupcol = this->schedule()[reportStepIdx].nupcol();
        const auto active_networks = details::activeNetworks(this->schedule(), reportStepIdx);
        const bool has_production_network = std::any_of(
            active_networks.begin(), active_networks.end(),
            [](const auto& n) { return n.domain == details::NetworkDomain::Production; });
        const bool group_tree_network = has_production_network && this->network().usesGroupTreeSolver();

        // Within NUPCOL the group-tree balancer is the single authority for
        // production control wherever its output is actually committed to the
        // wells: with no production network, or with the group-tree network
        // solver. There, standard production switching and the standard producer
        // group-target update are bypassed (see balancerOwnsProduction()), the
        // balancer runs every outer iteration, and local well solves are left to
        // converge to whatever their constraints dictate -- a local solve ending
        // on a different control than the one committed is reported below as a
        // control change, not overridden. With fixedpoint/newton on a network the
        // balancer's tree is only cached, so standard switching stays in charge.
        // Set before the group-data update and updateWellControls() below, which
        // both consult it.
        const bool balancer_commits = param_.enable_group_tree_balancer_
            && iterCtx.withinNupcol(nupcol)
            && (!has_production_network || group_tree_network);
        this->setBalancerOwnsProduction(balancer_commits);

        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        // We need to call updateWellControls before we update the network as
        // network updates are only done on thp controlled wells.
        // Note that well controls are allowed to change during updateNetwork
        // and in prepareWellsBeforeAssembling during well solves.
        bool well_group_control_changed = updateWellControls(local_deferredLogger);
        last_report_.group_control_time += groupTimer.stop();

        Dune::Timer networkBalanceTimer;
        networkBalanceTimer.start();

        // Group-tree balancer, group-tree-solver case: settle the network-side
        // cliff-diagnosis stopping decisions (Part 3/4g) for the *current* set
        // of well IPRs before network_.update() runs below, and before well
        // equations get re-solved again next outer iteration (which would
        // refresh those IPRs out from under an in-progress settling pass).
        // Runs every outer iteration within NUPCOL: the balancer owns
        // production control there, so there is no standard switching whose
        // "changed" flag could gate it. The final, settled tree is committed to
        // the wells (control modes, targets, group control modes -- not rates,
        // which come from the network solve and the local well solves).
        bool group_tree_cliff_diagnosis_ran = false;
        bool balancer_changed = false;
        // The balance at frozen node pressures, after the well solves below.
        bool balance_at_frozen_pressures = false;
        if (balancer_commits && group_tree_network) {
            group_tree_cliff_diagnosis_ran = true;
            // The settling solves the network, which belongs only where the
            // network is balanced (NETBALAN: the first iteration, or within
            // NUPCOL). Elsewhere the node pressures stay frozen as the wells'
            // THP limits, and the tree is balanced against them once the wells
            // have been solved (below), as without a network.
            const bool network_balanced = this->network_.shouldBalance(reportStepIdx)
                || mandatory_network_balance;
            if (network_balanced) {
                const auto final_tree = settleGroupTree_(reportStepIdx,
                                                         active_networks,
                                                         /*offer_reopen_candidates=*/false,
                                                         local_deferredLogger);
                balancer_changed = commitBalancedTree_(final_tree, /*commitRates=*/false,
                                                       local_deferredLogger);
                this->updateAndCommunicateGroupData(reportStepIdx,
                                                    /*update_wellgrouptarget*/ true);
            } else {
                balance_at_frozen_pressures = true;
            }
        }

        const auto [more_inner_network_update, network_imbalance] =
                this->network_.update(mandatory_network_balance,
                                      local_deferredLogger,
                                      relax_network_tolerance);
        // only account for the time when a network is active
        if (this->schedule()[reportStepIdx].network().active()) {
            last_report_.network_balance_time += networkBalanceTimer.stop();
        }
#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isReservoirCouplingMaster()) {
            this->rescoupHelper_.maybeExchangeNetworkOuterIterationWithSlaves(more_inner_network_update);
        }
#endif

        bool alq_updated = false;
        OPM_BEGIN_PARALLEL_TRY_CATCH();
        {
            if (optimize_gas_lift) {
                // we need to update the potentials if the thp limit as been modified by
                // the network balancing
                const bool updatePotentials = (this->network_.shouldBalance(reportStepIdx) ||
                                               mandatory_network_balance);
                Dune::Timer gliftTimer;
                gliftTimer.start();
                alq_updated = gaslift_.maybeDoGasLiftOptimize(simulator_,
                                                          well_container_,
                                                          this->network_.nodePressures(),
                                                          updatePotentials,
                                                          this->wellState(),
                                                          this->groupState(),
                                                          local_deferredLogger);
                // only account for the time when gas lift optimization is in use
                if (this->schedule().glo(reportStepIdx).active()) {
                    last_report_.gaslift_time += gliftTimer.stop();
                }
            }
            // the well solves triggered by control changes are part of the
            // control/network update, keep track of the time separately
            Dune::Timer prepareWellsTimer;
            prepareWellsTimer.start();
            prepareWellsBeforeAssembling(dt);
            last_report_.control_well_solve_time += prepareWellsTimer.stop();
        }
        OPM_END_PARALLEL_TRY_CATCH_LOG(local_deferredLogger,
                                       "updateWellControlsAndNetworkIteration() failed: ",
                                       this->terminal_output_, grid().comm());


        // A local solve (network_.update()'s re-solves or
        // prepareWellsBeforeAssembling() just above) is free to end on a
        // different control than the balancer committed, or to stop/reopen the
        // well; the configuration is then not settled, so report it as a
        // change to the outer loop and the global Newton.
        // Compared against the last commit, which for the no-network case is
        // the previous outer iteration's (it happens below, after the solves).
        const bool local_solves_disagree = balancer_commits && localSolvesDisagreeWithBalancer_();

        // Group-tree solver, network not balanced in this iteration: the wells
        // have just been solved at the frozen node pressures, their THP limits.
        // With their IPRs from those solves, the tree is balanced against
        // these limits with the network solve's model of the wells
        // (consistent_well_model.md, S5a), and committed; its targets go into
        // the global update.
        if (balance_at_frozen_pressures) {
            this->network_.refreshWellNetworkData(dt, details::DomainScope::Production);
            const auto balanced = this->balanceGroupTreeAtThpLimits_(
                reportStepIdx, /*model_limits=*/true, local_deferredLogger);
            balancer_changed = commitBalancedTree_(balanced.tree, /*commitRates=*/false,
                                                   local_deferredLogger);
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        }

        // Group-tree balancer, every other combination: re-categorize
        // Individual/Group control and redistribute group targets once well
        // controls have actually moved, while still within NUPCOL. Skipped when
        // the group-tree-solver loop above already ran: it did this exact
        // balance-and-cache sequence itself.
        //  - No production network: the balancer owns production control, runs
        //    every outer iteration and commits the full tree, rates included.
        //    The wells have just been solved; with their IPRs from those
        //    solves, the tree is balanced with the group-tree solve's model of
        //    the wells at their THP limits (consistent_well_model.md, S5b).
        //  - fixedpoint/newton network: the tree is only cached; standard
        //    switching stays in charge, so it is still gated on
        //    well_group_control_changed.
        if (param_.enable_group_tree_balancer_ && !group_tree_cliff_diagnosis_ran
            && iterCtx.withinNupcol(nupcol)
            && (balancer_commits || well_group_control_changed)) {
            if (has_production_network) {
                const auto balancerLimits = prepareWellsForBalancing_(local_deferredLogger);
                this->updateAndCommunicateGroupData(reportStepIdx,
                                                    /*update_wellgrouptarget*/ false);

                auto balanced = ProdGroupTreeBalancer::balanceGroupTree(
                    *this,
                    this->summaryState(),
                    reportStepIdx,
                    param_.group_tree_balancer_tolerance_,
                    balancerLimits,
                    local_deferredLogger);
                this->network().setBalancedGroupTree(balanced.tree);
            } else {
                this->network_.refreshGroupTreeWellModels(dt, /*trial_iprs=*/false);
                const auto balanced = this->balanceGroupTreeAtThpLimits_(
                    reportStepIdx, /*model_limits=*/true, local_deferredLogger);
                balancer_changed = commitBalancedTree_(balanced.tree, /*commitRates=*/true,
                                                       local_deferredLogger);
            }

            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        }
        well_group_control_changed = well_group_control_changed || balancer_changed
            || local_solves_disagree;

        // update guide rates
        if (alq_updated || BlackoilWellModelGuideRates(*this).
                              guideRateUpdateIsNeeded(reportStepIdx)) {
            const double simulationTime = simulator_.time();
            Dune::Timer guideRateTimer;
            guideRateTimer.start();
            // NOTE: For reservoir coupling: Slave group potentials are only communicated
            //    at the start of the time step, see beginTimeStep(). Here, we assume those
            //    potentials remain unchanged during the time step when updating guide rates below.
            this->guide_rate_handler_.updateGuideRates(
                reportStepIdx, simulationTime, this->wellState(), this->groupState()
            );
            last_report_.group_control_time += guideRateTimer.stop();
        }
        // we need to re-iterate the network when the well group controls changed or gaslift/alq is changed or
        // the inner iterations are did not converge
        bool more_network_update = this->network_.shouldBalance(reportStepIdx) &&
                    (more_inner_network_update || alq_updated);

        if (this->isRescoupSlaveOnSyncStepFirstSubstep_()
            && this->isRescoupSlaveConnectedToMasterNetwork_()) {
            // Connected slave: the call ships this slave's flow to the master
            // and reports whether the cross-rescoup exchange continues.  OR
            // with the local decision so a connected slave that also has its
            // own network keeps iterating it.  A slave not connected to the
            // master network skips this branch entirely and runs purely on its
            // local more_network_update.
            const bool more_cross_rescoup_update =
                this->maybeSendSlaveGroupFlowToMaster_(reportStepIdx);
            more_network_update = more_network_update || more_cross_rescoup_update;
        }

        return {well_group_control_changed, more_network_update, network_imbalance};
    }

    template<typename TypeTag>
    std::unordered_map<std::string, std::pair<int, typename BlackoilWellModel<TypeTag>::Scalar>>
    BlackoilWellModel<TypeTag>::
    gatherWellLimits_(const std::unordered_map<std::string, std::pair<int, Scalar>>& localLimits,
                      const std::vector<std::string>& allWellNames) const
    {
        const int n_global = static_cast<int>(allWellNames.size());

        // Build name -> global-index map (same schedule order on all ranks).
        std::unordered_map<std::string, int> globalIndex;
        globalIndex.reserve(n_global);
        for (int i = 0; i < n_global; ++i) {
            globalIndex.emplace(allWellNames[i], i);
        }

        // Encode into flat buffer: [mode+1, value] per well.
        // Zero means "not set" (avoids ambiguity with CMODE_UNDEFINED which is -1).
        constexpr int stride = 2;
        std::vector<Scalar> buf(n_global * stride, Scalar(0));
        for (const auto& [name, modeVal] : localLimits) {
            if (const auto it = globalIndex.find(name); it != globalIndex.end()) {
                buf[it->second * stride + 0] = static_cast<Scalar>(modeVal.first + 1);
                buf[it->second * stride + 1] = modeVal.second;
            }
        }

        simulator_.vanguard().grid().comm().sum(buf.data(), static_cast<int>(buf.size()));

        // Decode into result map -- identical on every rank after the reduction.
        std::unordered_map<std::string, std::pair<int, Scalar>> result;
        result.reserve(n_global);
        for (int gi = 0; gi < n_global; ++gi) {
            const Scalar encodedMode = buf[gi * stride + 0];
            if (encodedMode > Scalar(0)) {
                result[allWellNames[gi]] = {
                    static_cast<int>(std::round(encodedMode)) - 1,
                    buf[gi * stride + 1]
                };
            }
        }
        return result;
    }

    template<typename TypeTag>
    ProdGroupTreeBalancer::WellRateMap<typename BlackoilWellModel<TypeTag>::Scalar>
    BlackoilWellModel<TypeTag>::
    gatherWellRates_(const ProdGroupTreeBalancer::WellRateMap<Scalar>& localRates,
                     const std::vector<std::string>& allWellNames) const
    {
        std::unordered_map<std::string, int> globalIndex;
        globalIndex.reserve(allWellNames.size());
        for (std::size_t i = 0; i < allWellNames.size(); ++i) {
            globalIndex.emplace(allWellNames[i], static_cast<int>(i));
        }
        // [set, oil, water, gas] per well.
        constexpr int stride = 4;
        std::vector<Scalar> buf(allWellNames.size() * stride, Scalar(0));
        for (const auto& [name, rates] : localRates) {
            if (const auto it = globalIndex.find(name); it != globalIndex.end()) {
                buf[it->second * stride] = Scalar(1);
                for (int c = 0; c < 3; ++c) {
                    buf[it->second * stride + 1 + c] = rates[c];
                }
            }
        }
        simulator_.vanguard().grid().comm().sum(buf.data(), static_cast<int>(buf.size()));
        ProdGroupTreeBalancer::WellRateMap<Scalar> result;
        for (std::size_t gi = 0; gi < allWellNames.size(); ++gi) {
            if (buf[gi * stride] > Scalar(0)) {
                result[allWellNames[gi]] = {buf[gi * stride + 1], buf[gi * stride + 2], buf[gi * stride + 3]};
            }
        }
        return result;
    }

    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    useGroupTreeWorkflow_(const bool mandatory_network_balance) const
    {
        const int reportStepIdx = simulator_.episodeIndex();
        if (!this->groupTreeModeActive_(reportStepIdx)) {
            return false;
        }
        const int nupcol = this->schedule()[reportStepIdx].nupcol();
        if (!simulator_.problem().iterationContext().withinNupcol(nupcol)) {
            return false;
        }
        return this->network_.shouldBalance(reportStepIdx) || mandatory_network_balance;
    }

    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    groupTreeModeActive_(const int reportStepIdx) const
    {
        if (!param_.enable_group_tree_balancer_ || param_.network_solver_ != "group-tree") {
            return false;
        }
        if (this->isReservoirCouplingMaster() || this->isReservoirCouplingSlave()
            || this->schedule().glo(reportStepIdx).active()) {
            return false;
        }
        return this->schedule()[reportStepIdx].network().active();
    }

    template<typename TypeTag>
    std::tuple<bool, bool, typename BlackoilWellModel<TypeTag>::Scalar>
    BlackoilWellModel<TypeTag>::
    updateGroupTreeNetworkIteration_(const bool first_round,
                                     const bool relax_network_tolerance,
                                     const double dt,
                                     DeferredLogger& deferred_logger)
    {
        OPM_TIMEFUNCTION();
        const int reportStepIdx = simulator_.episodeIndex();
        const auto active_networks = details::activeNetworks(this->schedule(), reportStepIdx);

        this->setBalancerOwnsProduction(true);
        this->network_.configureSolvers(deferred_logger);

        // Standard switching, which with the balancer owning production covers
        // the injectors only.
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        bool well_group_control_changed = updateWellControls(deferred_logger);

        // A1: the reservoir has moved since the wells were last solved, so
        // solve them once per global iteration before anything uses their
        // IPRs. Later rounds start from the previous round's A3 instead.
        if (first_round) {
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            prepareWellsBeforeAssembling(dt);
            OPM_END_PARALLEL_TRY_CATCH_LOG(deferred_logger,
                                           "updateGroupTreeNetworkIteration_() failed: ",
                                           this->terminal_output_, grid().comm());
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        }
        // Before the trial IPRs are refreshed: a held well gets none, so B
        // does not offer it for reopening.
        if (param_.group_tree_hold_rejected_reopens_) {
            this->holdRejectedReopens_(deferred_logger);
        }
        this->network_.refreshWellNetworkData(dt, details::DomainScope::Production);
        this->snapshotGroupTreeIprs_();

        // B: balance and settle the open set, IPRs frozen; stopped wells with
        // a trial IPR are offered for reopening. B decides the open set: every
        // producer it leaves stopped stays stopped in the local solves for the
        // rest of this global iteration (held) -- the wells' own operability
        // check does not overrule it -- and every well it reopens is checked
        // in A3 (groupTreeIprMismatch_()).
        std::unordered_set<std::string> stopped_before;
        std::unordered_set<std::string> status_stopped_before;
        for (const auto& well : well_container_) {
            if (well->wellIsStopped()) {
                status_stopped_before.insert(well->name());
            }
            if (well->wellIsStopped() || well->awaitsFlow(this->wellState().well(well->indexOfWell()))) {
                stopped_before.insert(well->name());
            }
        }
        const auto tree = this->settleGroupTree_(reportStepIdx, active_networks,
                                                 /*offer_reopen_candidates=*/true, deferred_logger);
        // A stopped well B reopened is a re-opening like the well model's own;
        // an open one without rate (awaitsFlow()) was open already.
        if (param_.group_tree_count_network_reopens_) {
            for (const auto& well : well_container_) {
                if (well->wellIsStopped() || status_stopped_before.count(well->name()) == 0) {
                    continue;
                }
                well->countNetworkReopening();
                if (well->parallelWellInfo().isOwner()) {
                    deferred_logger.debug(fmt::format("GroupTreeWorkflow: well {} reopened by the network: "
                                                      "re-opening {} in this timestep (limit {})",
                                                      well->name(), well->numberOfWellReopenings(),
                                                      param_.max_well_status_switch_));
                }
            }
        }
        group_tree_reopened_.clear();
        for (const auto& well : well_container_) {
            if (!this->balancerOwnsProductionControl_(*well)) {
                continue;
            }
            if (well->wellIsStopped()) {
                well->holdStopped(true);
            } else if (stopped_before.count(well->name()) > 0) {
                // Reopened by B: its IPR for the A3 check is the trial IPR
                // the network solve used (now in implicit_ipr_a/b).
                group_tree_reopened_.insert(well->name());
                group_tree_reopened_in_step_.insert(well->name());
                const auto& ws = this->wellState().well(well->indexOfWell());
                group_tree_ipr_snapshot_[well->name()] = {ws.implicit_ipr_a, ws.implicit_ipr_b};
            }
        }

        // B4: commit the categorization and targets, and hand the production
        // node pressures to the wells as THP limits (group-tree nodes
        // undamped; a tree the solve gave up on keeps the fixed-point update,
        // which then needs further rounds). The balancer's targets were
        // computed at the previous node pressures. Where every production
        // root was placed by a converged group-tree solve, the balancer runs
        // again at its node pressures, now the wells' THP limits, with the
        // same model of the wells and the same IPRs (consistent_well_model.md,
        // S3-S4): its targets are the solve's, exact where the solve meets
        // them only within its tolerance. If its categorization differs from
        // the one solved for in a way the solve cannot have followed, it is
        // committed and the network solved again for it, up to kMaxB4Solves
        // solves: a group's, or with the wells not switching in the solve
        // (--group-tree-well-switching=false) also a well's. A well that
        // switches in the solve is already on the control that binds there;
        // its change only says that the tree solved for was balanced at the
        // previous node pressures. The last balance is what the wells take.
        // Otherwise, or if a balance fails, they take the last solve's
        // allocations, with the THP wells it put on their group share
        // group-controlled at it: A3 then lands where the network put them.
        constexpr int kMaxB4Solves = 5;
        bool balancer_changed = commitBalancedTree_(tree, /*commitRates=*/false, deferred_logger);
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        // The tree the network is solved for.
        ProdGroupTreeBalancer::Tree<Scalar> solved_tree = tree;
        bool rebalanced_at_solution = false;
        // Summed over the solves: a bound on how far the node pressures moved
        // in this round.
        Scalar network_imbalance = 0;
        for (int solve = 1;; ++solve) {
            rebalanced_at_solution = false;
            network_imbalance += grid().comm().max(this->network_.updatePressures(
                reportStepIdx,
                param_.network_pressure_update_damping_factor_,
                param_.network_max_pressure_update_in_bars_ * unit::barsa,
                details::DomainScope::Production));
            if (!this->network_.lastGroupTreeUpdate().all_converged) {
                break;
            }
            auto rebalanced = this->balanceGroupTreeAtThpLimits_(
                reportStepIdx, /*model_limits=*/true, deferred_logger);
            // DEBUG: the balancer's split at the solved pressures against the
            // network's rates, per well in both, measured as the landing
            // mismatch is; one line per solve.
            if (this->terminal_output_) {
                constexpr Scalar kRateFloor = 1.0e-7;
                const auto& network_rates = this->network_.lastGroupTreeUpdate().well_rates;
                Scalar worst = 0;
                std::string worst_well;
                int wells = 0;
                int above = 0;
                for (const auto& [name, q] : network_rates) {
                    const auto t = rebalanced.tree.find(name);
                    if (t == rebalanced.tree.end()) {
                        continue;
                    }
                    ++wells;
                    Scalar diff = 0;
                    for (int c = 0; c < 3; ++c) {
                        const Scalar b = -t->second.rates[c];
                        const Scalar scale = std::max(std::abs(b), std::abs(q[c]));
                        if (scale > kRateFloor) {
                            diff = std::max(diff, std::abs(b - q[c]) / scale);
                        }
                    }
                    above += diff > Scalar{1.0e-3};
                    if (worst_well.empty() || diff > worst) {
                        worst = diff;
                        worst_well = name;
                    }
                }
                if (!worst_well.empty()) {
                    const auto& node = rebalanced.tree.at(worst_well);
                    const auto& q = network_rates.at(worst_well);
                    const bool undefined = node.mode == Well::ProducerCMode::CMODE_UNDEFINED;
                    const std::string mode = node.modeCategory == ProdNodeModeCategory::Group
                        ? std::string("GRUP")
                        : (undefined ? std::string("none") : WellProducerCMode2String(node.mode));
                    deferred_logger.debug(fmt::format(
                        "GroupTreeDebug rebalance at report step {}: {} wells, {} above 1e-3, "
                        "worst {} {:.3g} (balancer {} O/W/G {:.6g}/{:.6g}/{:.6g}, "
                        "network {:.6g}/{:.6g}/{:.6g} m3/d), solve {}",
                        reportStepIdx, wells, above, worst_well, worst, mode,
                        -node.rates[0] * unit::day, -node.rates[1] * unit::day,
                        -node.rates[2] * unit::day, q[0] * unit::day, q[1] * unit::day,
                        q[2] * unit::day, solve));
                }
            }
            if (!rebalanced.success || !rebalanced.valid) {
                // The network keeps the tree it was solved for.
                this->network().setBalancedGroupTree(solved_tree);
                if (this->terminal_output_) {
                    deferred_logger.debug(fmt::format(
                        "GroupTreeWorkflow: report step {}: the balance at the solved node "
                        "pressures failed; the network's allocations are committed",
                        reportStepIdx));
                }
                break;
            }
            const bool changed_at_solution
                = commitBalancedTree_(rebalanced.tree, /*commitRates=*/false, deferred_logger);
            balancer_changed = balancer_changed || changed_at_solution;
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
            rebalanced_at_solution = true;
            const auto changes = ProdGroupTreeBalancer::categorizationChanges(
                solved_tree, rebalanced.tree, /*wells=*/!param_.group_tree_well_switching_);
            if (changes.empty()) {
                if (solve > 1 && this->terminal_output_) {
                    deferred_logger.debug(
                        fmt::format("GroupTreeWorkflow: report step {}: the categorization at the "
                                    "solved node pressures holds after {} network solves",
                                    reportStepIdx, solve));
                }
                break;
            }
            if (solve == kMaxB4Solves) {
                if (this->terminal_output_) {
                    deferred_logger.debug(
                        fmt::format("GroupTreeWorkflow: report step {}: the categorization at the "
                                    "solved node pressures still changes after {} network solves "
                                    "({}); the last balance is committed",
                                    reportStepIdx, solve, fmt::join(changes, ", ")));
                }
                break;
            }
            if (this->terminal_output_) {
                deferred_logger.debug(
                    fmt::format("GroupTreeWorkflow: report step {}: the categorization at the "
                                "solved node pressures changes ({}); solving the network again",
                                reportStepIdx, fmt::join(changes, ", ")));
            }
            solved_tree = std::move(rebalanced.tree);
        }
        if (!rebalanced_at_solution) {
            this->network_.commitGroupTreeAllocations(reportStepIdx, deferred_logger);
        }
        this->recordCommittedControls_();

        // A3: solve the wells at the committed constraints.
        std::unordered_set<std::string> stopped_before_a3;
        for (const auto& well : well_container_) {
            if (this->balancerOwnsProductionControl_(*well) && well->wellIsStopped()) {
                stopped_before_a3.insert(well->name());
            }
        }
        this->prepareProducersThenInjectors_(reportStepIdx, dt, deferred_logger);

        // How far the IPRs B used are off at the operating point the wells
        // reached: above tolerance, B's answer rests on a stale linearisation
        // and another round re-balances with A3's fresh IPRs.
        const Scalar ipr_mismatch = this->groupTreeIprMismatch_(deferred_logger);
        const bool local_solves_disagree = this->localSolvesDisagreeWithBalancer_();

        // A round confirms itself when the wells' own solves reproduce the
        // network state just committed: every production root placed by a
        // converged group-tree solve whose categorization the check finds
        // consistent; the wells on the committed controls, none stopped or
        // reopened in A3; and each at the network's rates for it, within the
        // IPR tolerance. Another round would only re-solve the same network.
        bool open_set_kept = true;
        for (const auto& well : well_container_) {
            if (this->balancerOwnsProductionControl_(*well)
                && well->wellIsStopped() != (stopped_before_a3.count(well->name()) > 0)) {
                open_set_kept = false;
                break;
            }
        }
        const auto& update = this->network_.lastGroupTreeUpdate();
        const Scalar landing_mismatch = this->groupTreeLandingMismatch_(update.well_rates, deferred_logger);
        const bool confirmed = param_.group_tree_confirm_round_
            && grid().comm().min(static_cast<int>(update.all_converged && update.consistent
                                                   && open_set_kept)) > 0
            && !local_solves_disagree
            && ipr_mismatch <= param_.group_tree_ipr_tolerance_
            && landing_mismatch <= param_.group_tree_ipr_tolerance_;
        if (this->terminal_output_) {
            deferred_logger.debug(fmt::format("GroupTreeWorkflow: report step {} round done: "
                                              "node pressure change {:.3g} bar, IPR mismatch {:.3g}, "
                                              "categorization changed {}, landing mismatch {:.3g}, "
                                              "confirmed {}",
                                              reportStepIdx, network_imbalance / unit::barsa,
                                              ipr_mismatch, balancer_changed, landing_mismatch, confirmed));
        }

        well_group_control_changed = well_group_control_changed || balancer_changed
            || local_solves_disagree;

        if (BlackoilWellModelGuideRates(*this).guideRateUpdateIsNeeded(reportStepIdx)) {
            this->guide_rate_handler_.updateGuideRates(
                reportStepIdx, simulator_.time(), this->wellState(), this->groupState()
            );
        }

        const auto& balance = this->schedule()[reportStepIdx].network_balance();
        constexpr Scalar relaxation_factor = 10.0;
        const Scalar tolerance = relax_network_tolerance
            ? relaxation_factor * balance.pressure_tolerance()
            : balance.pressure_tolerance();
        // Node pressures still moving covers a tree the group-tree solve gave
        // up on (relaxed update); for a solved tree the IPR mismatch is the
        // actual convergence measure.
        const bool more_network_update = this->network_.active() && !confirmed
            && (network_imbalance > tolerance || ipr_mismatch > param_.group_tree_ipr_tolerance_);
        return {well_group_control_changed, more_network_update, network_imbalance};
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    prepareProducersThenInjectors_(const int reportStepIdx,
                                   const double dt,
                                   DeferredLogger& deferred_logger)
    {
        for (const bool injectors : {false, true}) {
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            for (auto& well : well_container_) {
                if (well->isInjector() == injectors) {
                    well->prepareWellBeforeAssembling(
                        simulator_, dt, this->groupStateHelper(), this->wellState()
                    );
                }
            }
            OPM_END_PARALLEL_TRY_CATCH_LOG(deferred_logger,
                                           "prepareProducersThenInjectors_() failed: ",
                                           this->terminal_output_, grid().comm());
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        }
    }

    template<typename TypeTag>
    typename BlackoilWellModel<TypeTag>::Scalar
    BlackoilWellModel<TypeTag>::
    groupTreeLandingMismatch_(const std::unordered_map<std::string, std::array<Scalar, 3>>& network_rates,
                              DeferredLogger& deferred_logger) const
    {
        // Rates below this (about 0.01 m3/day) carry no information.
        constexpr Scalar kRateFloor = 1.0e-7;
        constexpr Scalar kLogThreshold = 1.0e-3;
        const auto& pu = this->phaseUsage();
        const std::array<int, 3> pos{pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx),
                                     pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
                                     pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)};
        Scalar worst = 0.0;
        for (const auto& well : well_container_) {
            const auto it = network_rates.find(well->name());
            if (it == network_rates.end() || !well->parallelWellInfo().isOwner()
                || !this->balancerOwnsProductionControl_(*well) || well->wellIsStopped()) {
                continue;
            }
            const auto& ws = this->wellState().well(well->indexOfWell());
            if (ws.status != WellStatus::OPEN) {
                continue;
            }
            Scalar well_worst = 0.0;
            for (int c = 0; c < 3; ++c) {
                if (pos[c] < 0) {
                    continue;
                }
                // The network's rates are positive for production, the well state's negative.
                const Scalar network = it->second[c];
                const Scalar actual = -ws.surface_rates[pos[c]];
                const Scalar scale = std::max(std::abs(network), std::abs(actual));
                if (scale > kRateFloor) {
                    well_worst = std::max(well_worst, std::abs(actual - network) / scale);
                }
            }
            if (well_worst > kLogThreshold) {
                deferred_logger.debug(fmt::format("GroupTreeWorkflow: well {} lands {:.3g} off the network's "
                                                  "rates (cmode {})", well->name(), well_worst,
                                                  WellProducerCMode2String(ws.production_cmode)));
            }
            worst = std::max(worst, well_worst);
        }
        return grid().comm().max(worst);
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    holdRejectedReopens_(DeferredLogger& deferred_logger)
    {
        // A well stopped by the network itself (StopReason::Network) is the
        // network changing its mind, not a rejection; it stays a candidate.
        // Any other stop of a well the network reopened in this timestep --
        // its own solve finding no flow, its operability check, a failed
        // local solve, the re-open limit -- contradicts the network's reopen
        // test. Offered again, the well would be reopened and stopped every
        // round and every Newton iteration within the balancing window.
        using StopReason = typename WellInterface<TypeTag>::StopReason;
        for (const auto& well : well_container_) {
            if (!well->wellIsStopped() || well->isHeldStoppedForTimestep()
                || well->stopReason() == StopReason::Network
                || group_tree_reopened_in_step_.count(well->name()) == 0) {
                continue;
            }
            well->holdStoppedForTimestep();
            if (well->parallelWellInfo().isOwner()) {
                deferred_logger.debug(fmt::format("GroupTreeWorkflow: well {} held stopped for the "
                                                  "rest of the timestep: reopened by the network, "
                                                  "stopped again ({})", well->name(),
                                                  WellInterface<TypeTag>::stopReasonToString(
                                                      well->stopReason())));
            }
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    snapshotGroupTreeIprs_()
    {
        group_tree_ipr_snapshot_.clear();
        for (const auto& well : well_container_) {
            if (!this->balancerOwnsProductionControl_(*well)) {
                continue;
            }
            const auto& ws = this->wellState().well(well->indexOfWell());
            group_tree_ipr_snapshot_.emplace(well->name(),
                                             std::make_pair(ws.implicit_ipr_a, ws.implicit_ipr_b));
        }
    }

    template<typename TypeTag>
    typename BlackoilWellModel<TypeTag>::Scalar
    BlackoilWellModel<TypeTag>::
    groupTreeIprMismatch_(DeferredLogger& deferred_logger) const
    {
        // Rates below this (about 0.01 m3/day) carry no information.
        constexpr Scalar kRateFloor = 1.0e-7;
        constexpr Scalar kLogThreshold = 1.0e-3;
        Scalar worst = 0.0;
        for (const auto& well : well_container_) {
            const auto it = group_tree_ipr_snapshot_.find(well->name());
            if (it == group_tree_ipr_snapshot_.end() || !well->parallelWellInfo().isOwner()) {
                continue;
            }
            if (well->wellIsStopped()) {
                // A well B reopened that its own solve stops again: B's
                // decision does not hold up, which is as far off as it gets.
                if (group_tree_reopened_.count(well->name()) > 0) {
                    deferred_logger.debug(fmt::format("GroupTreeWorkflow: well {} was reopened by "
                                                      "the network but stopped in its own solve",
                                                      well->name()));
                    worst = 1.0;
                }
                continue;
            }
            const auto& ws = this->wellState().well(well->indexOfWell());
            if (ws.status != WellStatus::OPEN) {
                continue;
            }
            const auto& [ipr_a, ipr_b] = it->second;
            Scalar well_worst = 0.0;
            for (std::size_t p = 0; p < ws.surface_rates.size() && p < ipr_a.size(); ++p) {
                // q = b * bhp - a, production negative.
                const Scalar predicted = ipr_b[p] * ws.bhp - ipr_a[p];
                const Scalar actual = ws.surface_rates[p];
                const Scalar scale = std::max(std::abs(predicted), std::abs(actual));
                if (scale > kRateFloor) {
                    well_worst = std::max(well_worst, std::abs(actual - predicted) / scale);
                }
            }
            if (well_worst > kLogThreshold) {
                deferred_logger.debug(fmt::format("GroupTreeWorkflow: well {} IPR mismatch {:.3g} "
                                                  "(bhp {:.3f} bar, cmode {})",
                                                  well->name(), well_worst, ws.bhp / unit::barsa,
                                                  WellProducerCMode2String(ws.production_cmode)));
            }
            worst = std::max(worst, well_worst);
        }
        return grid().comm().max(worst);
    }

    template<typename TypeTag>
    ProdGroupTreeBalancer::Tree<typename BlackoilWellModel<TypeTag>::Scalar>
    BlackoilWellModel<TypeTag>::
    settleGroupTree_(const int reportStepIdx,
                     const std::vector<details::NetworkDescriptor>& active_networks,
                     const bool offer_reopen_candidates,
                     DeferredLogger& deferred_logger)
    {
        // Variant B-ii (see timestep_workflow.md, Q7): rebalance after every
        // change of the open set, so each stop decision is made against a
        // categorization that accounts for the wells already stopped or
        // reopened. Stopped wells are offered for reopening in the first pass
        // only, so after it the open set only shrinks and the loop ends.
        // The whole anti-oscillation net for v1 (per the implementation
        // plan): cap the number of stop-and-rebalance rounds rather than
        // building a real cycle-breaker.
        constexpr int kMaxCliffDiagnosisIters = 10;
        bool open_set_changed = false;
        int diagnosis_iters = 0;
        // With a production network to solve, the balancer sees the wells as
        // the network solve does (prepareWellsForBalancing_()'s modelRates).
        const bool model_limits = std::any_of(active_networks.begin(), active_networks.end(),
                                              [](const auto& n)
                                              { return n.domain == details::NetworkDomain::Production; });
        ProdGroupTreeBalancer::Tree<Scalar> final_tree;
        do {
            auto balanced
                = this->balanceGroupTreeAtThpLimits_(reportStepIdx, model_limits, deferred_logger);

            open_set_changed = false;
            for (const auto& network : active_networks) {
                if (network.domain != details::NetworkDomain::Production) {
                    continue;
                }
                for (const auto& tree : BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
                                            independentRoots(network.network.get())) {
                    open_set_changed |= this->network().updateGroupTreeOpenSet(
                        network.network.get(), reportStepIdx, tree.get(), balanced.tree,
                        /*offerReopenCandidates=*/diagnosis_iters == 0 && offer_reopen_candidates,
                        deferred_logger);
                }
            }
            final_tree = std::move(balanced.tree);
            ++diagnosis_iters;
        } while (open_set_changed && diagnosis_iters < kMaxCliffDiagnosisIters);
        if (open_set_changed) {
            deferred_logger.warning(
                "GroupTreeCliffDiagnosisNotStable",
                fmt::format("Network: group-tree cliff diagnosis did not stabilize "
                           "within {} rounds at report step {}; proceeding with the "
                           "current stopping configuration.",
                           kMaxCliffDiagnosisIters, reportStepIdx));
        }
        return final_tree;
    }

    template<typename TypeTag>
    ProdGroupTreeBalancer::BalancedTree<typename BlackoilWellModel<TypeTag>::Scalar>
    BlackoilWellModel<TypeTag>::
    balanceGroupTreeAtThpLimits_(const int reportStepIdx,
                                 const bool model_limits,
                                 DeferredLogger& deferred_logger)
    {
        ProdGroupTreeBalancer::WellRateMap<Scalar> model_rates;
        auto* const rates = model_limits ? &model_rates : nullptr;
        const auto choke_groups = this->network_.manifoldGroups(reportStepIdx);
        const auto limits = prepareWellsForBalancing_(deferred_logger, rates, choke_groups);
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ false);
        auto balanced = ProdGroupTreeBalancer::balanceGroupTree(
            *this,
            this->summaryState(),
            reportStepIdx,
            param_.group_tree_balancer_tolerance_,
            limits,
            deferred_logger,
            rates,
            &choke_groups);
        this->network().setBalancedGroupTree(balanced.tree);
        return balanced;
    }

    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    commitBalancedTree_(const ProdGroupTreeBalancer::Tree<Scalar>& tree,
                        const bool commitRates,
                        DeferredLogger& deferred_logger)
    {
        const bool changed = ProdGroupTreeBalancer::applyTreeToState(tree, *this, deferred_logger,
                                                                     commitRates);
        this->recordCommittedControls_();
        return grid().comm().max(static_cast<int>(changed)) > 0;
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    recordCommittedControls_()
    {
        balancer_committed_cmodes_.clear();
        for (const auto& well : well_container_) {
            if (this->balancerOwnsProductionControl_(*well)) {
                balancer_committed_cmodes_.emplace(
                    well->name(), this->wellState().well(well->indexOfWell()).production_cmode);
            }
        }
    }

    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    localSolvesDisagreeWithBalancer_() const
    {
        bool disagree = false;
        for (const auto& well : well_container_) {
            if (!this->balancerOwnsProductionControl_(*well)) {
                continue;
            }
            const auto it = balancer_committed_cmodes_.find(well->name());
            if (it == balancer_committed_cmodes_.end()) {
                continue;
            }
            if (this->wellState().well(well->indexOfWell()).production_cmode != it->second) {
                disagree = true;
                break;
            }
        }
        return grid().comm().max(static_cast<int>(disagree)) > 0;
    }

    template<typename TypeTag>
    std::unordered_map<std::string, std::pair<int, typename BlackoilWellModel<TypeTag>::Scalar>>
    BlackoilWellModel<TypeTag>::
    prepareWellsForBalancing_(DeferredLogger& deferred_logger,
                              ProdGroupTreeBalancer::WellRateMap<Scalar>* modelRates,
                              const std::unordered_set<std::string>& chokeGroups)
    {
        OPM_TIMEFUNCTION();
        const int reportStep = this->reportStepIndex();
        const auto& allWellNames = this->schedule().wellNames(reportStep);
        if (allWellNames.empty()) return {};  // globally empty -- safe collective exit

        std::unordered_map<std::string, std::pair<int, Scalar>> localLimits;
        localLimits.reserve(well_container_.size());

        // The network solve's model of every predicting producer, the same on
        // every rank (a collective).
        const auto modelData = (modelRates != nullptr)
            ? this->network_.groupTreeWellData(reportStep)
            : std::unordered_map<std::string, NetworkSolve::GroupTreeWellData<Scalar>>{};
        ProdGroupTreeBalancer::WellRateMap<Scalar> localRates;

        for (auto& well : well_container_) {
            const auto widx = well->indexOfWell();
            auto& ws = this->wellState().well(widx);
            if (!well->wellEcl().isProducer() || ws.status != WellStatus::OPEN || well->wellIsStopped())
                continue;
            // If well has zero rates, but still open, we have a problematic well. One could
            // include it using potentials as a proxy, but for now, we leave it out of the balancing.
            const auto sumRates = std::accumulate(ws.surface_rates.begin(), ws.surface_rates.end(), Scalar(0));
            if (sumRates == Scalar(0)) continue;

            // With the model: a producer takes its limit from the group-tree
            // solve's model of it, whatever its control mode, at its THP limit
            // (from the network, else the deck's), or from its own limits
            // alone without one. Where it cannot lift at a THP limit from the
            // network, its limit is zero: it stays in the tree, and the
            // network solve and its own solve settle it. Where it cannot lift
            // at the deck's THP limit, nothing but its own solve settles it:
            // it keeps the limit below, and its own solve decides whether it
            // stops. Without a model (no tubing table, no usable IPR), the
            // estimate below.
            if (modelRates != nullptr) {
                // A well of a subsea manifold: its limit with the choke open,
                // its THP at its node's pressure (once the network has one);
                // its rates at the manifold's common THP, which split the
                // manifold's rate as the network does at that THP.
                const auto& group = well->wellEcl().groupName();
                const bool at_manifold = chokeGroups.count(group) > 0;
                std::optional<Scalar> node_pressure;
                if (at_manifold) {
                    const auto& pressures = this->network_.nodePressures();
                    if (const auto it = pressures.find(group); it != pressures.end()) {
                        node_pressure = it->second;
                    }
                }
                const auto thp = node_pressure.has_value() ? node_pressure
                    : (well->wellHasTHPConstraints(this->summaryState())
                           ? std::optional<Scalar>(well->getTHPConstraint(this->summaryState()))
                           : std::nullopt);
                const auto data = modelData.find(well->name());
                if (data != modelData.end()) {
                    const auto limit = this->network_.groupTreeBalancerLimit(well->name(), data->second,
                                                                             thp, reportStep);
                    const bool capped_at_own_thp = limit.has_value() && limit->capped
                        && !well->getDynamicThpLimit().has_value() && !at_manifold;
                    if (limit.has_value() && !capped_at_own_thp) {
                        localLimits[well->name()] = {static_cast<int>(limit->mode), limit->value};
                        if (well->parallelWellInfo().isOwner() && at_manifold) {
                            const auto theta = this->network_.groupTreeManifoldThp(group);
                            auto at_theta = limit;
                            if (theta.has_value() && thp.has_value() && *theta > *thp) {
                                at_theta = this->network_.groupTreeBalancerLimit(
                                    well->name(), data->second, theta, reportStep);
                            }
                            const auto& q = at_theta.has_value() ? at_theta->bound_rates
                                                                 : limit->bound_rates;
                            const bool flows = std::any_of(
                                q.begin(), q.end(), [](const Scalar v) { return v > Scalar{0}; });
                            // Where it cannot lift there, its current rates (fractions only).
                            localRates[well->name()] = flows ? q : limit->rates;
                        } else if (well->parallelWellInfo().isOwner()) {
                            localRates[well->name()] = limit->rates;
                        }
                        // DEBUG: the model's limit where it differs from the
                        // IPR estimate the balancer had before, and every
                        // well that cannot lift in the model.
                        if (well->parallelWellInfo().isOwner()) {
                            const auto estimate = well->estimateStrictestProductionLimitForBalancer(
                                this->wellState(), this->summaryState(), deferred_logger);
                            const bool differs = !estimate.has_value() || estimate->first != limit->mode
                                || std::abs(estimate->second - limit->value)
                                    > Scalar{0.01} * std::max(estimate->second, limit->value);
                            if (limit->capped || differs) {
                                deferred_logger.debug(fmt::format(
                                    "GroupTreeDebug balancer limit {}: model {} {:.6g} m3/d{} at thp {}; "
                                    "estimate {}; cmode {}",
                                    well->name(), WellProducerCMode2String(limit->mode),
                                    limit->value * unit::day, limit->capped ? " (cannot lift)" : "",
                                    thp.has_value() ? fmt::format("{:.3f} bar", *thp / unit::barsa)
                                                    : std::string("none"),
                                    estimate.has_value()
                                        ? fmt::format("{} {:.6g} m3/d", WellProducerCMode2String(estimate->first),
                                                      estimate->second * unit::day)
                                        : std::string("none"),
                                    WellProducerCMode2String(ws.production_cmode)));
                            }
                        }
                        continue;
                    }
                    // DEBUG: an open well the model cannot describe, or cannot
                    // lift at its own THP limit.
                    if (well->parallelWellInfo().isOwner() && capped_at_own_thp) {
                        deferred_logger.debug(fmt::format(
                            "GroupTreeDebug balancer limit {}: model cannot lift at own thp {:.3f} bar; "
                            "old limit kept; cmode {}",
                            well->name(), *thp / unit::barsa,
                            WellProducerCMode2String(ws.production_cmode)));
                    } else if (well->parallelWellInfo().isOwner()) {
                        deferred_logger.debug(fmt::format(
                            "GroupTreeDebug balancer limit {}: no model (table {}, has_ipr {}, shares {}); "
                            "the IPR estimate is used",
                            well->name(), data->second.vfp_table, data->second.has_ipr,
                            data->second.phase_share.has_value()));
                    }
                }
            }

            // After a local Newton solve, production_cmode reflects the tightest
            // binding constraint the solver converged to.  For individually-controlled
            // rate/pressure modes we can skip the IPR computation:
            //   Rate modes (ORAT/WRAT/GRAT/LRAT/RESV): read target directly from controls.
            //   Pressure modes (BHP/THP): current surface_rates are the maximum feasible
            //     production at that pressure -- use their sum as the rate proxy.
            // Only GRUP-controlled wells and CMODE_UNDEFINED still require the IPR path.
            const auto cmode = ws.production_cmode;
            if (cmode != Well::ProducerCMode::GRUP &&
                cmode != Well::ProducerCMode::CMODE_UNDEFINED)
            {
                Scalar target = Scalar(-1);
                switch (cmode) {
                case Well::ProducerCMode::ORAT: {
                    const auto controls = well->wellEcl().productionControls(this->summaryState());
                    target = static_cast<Scalar>(controls.oil_rate);
                    break;
                }
                case Well::ProducerCMode::WRAT: {
                    const auto controls = well->wellEcl().productionControls(this->summaryState());
                    target = static_cast<Scalar>(controls.water_rate);
                    break;
                }
                case Well::ProducerCMode::GRAT: {
                    const auto controls = well->wellEcl().productionControls(this->summaryState());
                    target = static_cast<Scalar>(controls.gas_rate);
                    break;
                }
                case Well::ProducerCMode::LRAT: {
                    const auto controls = well->wellEcl().productionControls(this->summaryState());
                    target = static_cast<Scalar>(controls.liquid_rate);
                    break;
                }
                case Well::ProducerCMode::RESV: {
                    const auto controls = well->wellEcl().productionControls(this->summaryState());
                    target = static_cast<Scalar>(controls.resv_rate);
                    break;
                }
                case Well::ProducerCMode::BHP:
                case Well::ProducerCMode::THP:
                    // Pressure-constrained: sum all phase rates (sign: surface_rates < 0 for producers).
                    target = Scalar(0);
                    for (const Scalar r : ws.surface_rates)
                        target += -r;
                    break;
                default:
                    break;  // NONE or unknown -- fall through to IPR path
                }
                if (target >= Scalar(0)) {
                    localLimits[well->name()] = {static_cast<int>(cmode), target};
                    continue;
                }
            }

            // IPR path: refresh coefficients, then compute strictest limit.
            if (param_.use_implicit_ipr_) {
                try {
                    well->updateIPRImplicit(
                        simulator_, this->groupStateHelper(), this->wellState());
                } catch (const std::exception& e) {
                    // Catch locally so all ranks still reach the subsequent comm.sum() inside gatherWellLimits_.
                    deferred_logger.warning("IPR_UPDATE_FAILED",
                        fmt::format("updateIPRImplicit failed for well {}: {}. "
                                    "Skipping well in group-tree balancer.",
                                    well->name(), e.what()));
                    continue;
                }
            }

            const auto result =
                well->estimateStrictestProductionLimitForBalancer(
                    this->wellState(), this->summaryState(), deferred_logger);

            if (!result.has_value()) {
                continue;
            }

            localLimits[well->name()] = {static_cast<int>(result->first), result->second};
        }

        auto limits = gatherWellLimits_(localLimits, allWellNames);
        if (modelRates != nullptr) {
            *modelRates = gatherWellRates_(localRates, allWellNames);
        }
        return limits;
    }

    template<typename TypeTag>
    std::unordered_map<std::string, std::pair<int, typename BlackoilWellModel<TypeTag>::Scalar>>
    BlackoilWellModel<TypeTag>::
    prepareWellsForBalancingFromPotentials_()
    {
        OPM_TIMEFUNCTION();
        const int reportStep = this->reportStepIndex();
        const auto& allWellNames = this->schedule().wellNames(reportStep);
        if (allWellNames.empty()) return {};  // globally empty -- safe collective exit

        std::unordered_map<std::string, std::pair<int, Scalar>> localLimits;
        for (const auto& well : well_container_) {
            const auto& ws = this->wellState().well(well->indexOfWell());
            if (!well->isProducer() || !well->wellEcl().predictionMode()
                || ws.status != WellStatus::OPEN || well->wellIsStopped()) {
                continue;
            }
            const auto limit = well->estimateStrictestProductionLimitFromPotentials(
                this->wellState(), this->summaryState());
            if (!limit.has_value()) {
                continue;
            }
            localLimits[well->name()] = {static_cast<int>(limit->first), limit->second};
        }
        return gatherWellLimits_(localLimits, allWellNames);
    }

    template<typename TypeTag>
    std::unordered_set<std::string>
    BlackoilWellModel<TypeTag>::
    globalInitialSolveFailures_() const
    {
        const auto& names = this->schedule().wellNames(simulator_.episodeIndex());
        std::vector<int> failed(names.size(), 0);
        for (std::size_t i = 0; i < names.size(); ++i) {
            failed[i] = group_tree_initial_solve_failed_.count(names[i]) > 0;
        }
        if (!names.empty()) {
            grid().comm().max(failed.data(), static_cast<int>(failed.size()));
        }
        std::unordered_set<std::string> result;
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (failed[i]) {
                result.insert(names[i]);
            }
        }
        return result;
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    balanceGroupTreeFromPotentials_(const int reportStepIdx,
                                    DeferredLogger& deferred_logger)
    {
        OPM_TIMEFUNCTION();
        const auto limits = this->prepareWellsForBalancingFromPotentials_();
        // Every rank sees the same limits, so they all return here together.
        if (limits.empty()) {
            return;
        }
        // Owned from here on, so the group-data update below leaves the
        // committed targets alone.
        this->setBalancerOwnsProduction(true);
        const auto choke_groups = this->network_.manifoldGroups(reportStepIdx);
        const auto balanced = ProdGroupTreeBalancer::balanceGroupTree(
            *this, this->summaryState(), reportStepIdx,
            param_.group_tree_balancer_tolerance_, limits, deferred_logger,
            static_cast<const ProdGroupTreeBalancer::WellRateMap<Scalar>*>(nullptr), &choke_groups);
        this->commitBalancedTree_(balanced.tree, /*commitRates=*/false, deferred_logger);
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
        if (this->terminal_output_) {
            deferred_logger.debug(fmt::format("Group tree balanced on the current rates of {} wells, "
                                              "limited by their potentials, at the start of the timestep{}",
                                              limits.size(),
                                              balanced.success && balanced.valid ? "" : " (not converged/valid)"));
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    assembleWellEq(const double dt)
    {
        OPM_TIMEFUNCTION();
        for (auto& well : well_container_) {
            well->assembleWellEq(simulator_, dt, this->groupStateHelper(), this->wellState());
        }
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    prepareWellsBeforeAssembling(const double dt)
    {
        OPM_TIMEFUNCTION();
        for (auto& well : well_container_) {
            well->prepareWellBeforeAssembling(
                simulator_, dt, this->groupStateHelper(), this->wellState()
            );
        }
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    assembleWellEqWithoutIteration(const double dt)
    {
        OPM_TIMEFUNCTION();
        auto& deferred_logger = this->groupStateHelper().deferredLogger();
        // We make sure that all processes throw in case there is an exception
        // on one of them (WetGasPvt::saturationPressure might throw if not converged)
        OPM_BEGIN_PARALLEL_TRY_CATCH();

        for (auto& well: well_container_) {
            well->assembleWellEqWithoutIteration(simulator_, this->groupStateHelper(), dt, this->wellState(),
                                                 /*solving_with_zero_rate=*/false);
        }
        OPM_END_PARALLEL_TRY_CATCH_LOG(deferred_logger, "BlackoilWellModel::assembleWellEqWithoutIteration failed: ",
                                       this->terminal_output_, grid().comm());

    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateCellRates()
    {
        // Pre-compute cell rates for all wells
        cellRates_.clear();
        for (const auto& well : well_container_) {
            well->addCellRates(cellRates_);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateCellRatesForDomain(int domainIndex, const std::map<std::string, int>& well_domain_map)
    {
        // Pre-compute cell rates only for wells in the specified domain
        cellRates_.clear();
        for (const auto& well : well_container_) {
            const auto it = well_domain_map.find(well->name());
            if (it != well_domain_map.end() && it->second == domainIndex) {
                well->addCellRates(cellRates_);
            }
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    addConstantCellRatesForOverlap(int domainIndex,
                                   const std::map<std::string, int>& well_domain_map,
                                   const std::vector<int>& domain_cells,
                                   const std::vector<bool>& interior)
    {
        // A well owned by another domain keeps its current connection
        // rates while this domain is solved, like any other value outside
        // the domain's owned cells.
        const auto in_overlap = [&domain_cells, &interior](const int cell)
        {
            return !interior[cell] && std::ranges::binary_search(domain_cells, cell);
        };
        for (const auto& well : well_container_) {
            const auto it = well_domain_map.find(well->name());
            if (it != well_domain_map.end() && it->second != domainIndex) {
                well->addConstantCellRates(cellRates_, in_overlap);
            }
        }
    }

#if COMPILE_GPU_BRIDGE
    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    getWellContributions(WellContributions<Scalar>& wellContribs) const
    {
        // prepare for StandardWells
        wellContribs.setBlockSize(StandardWell<TypeTag>::Indices::numEq, StandardWell<TypeTag>::numStaticWellEq);

        for(unsigned int i = 0; i < well_container_.size(); i++){
            auto& well = well_container_[i];
            auto derived = dynamic_cast<StandardWell<TypeTag>*>(well.get());
            if (derived) {
                wellContribs.addNumBlocks(derived->linSys().getNumBlocks());
            }
        }

        // allocate memory for data from StandardWells
        wellContribs.alloc();

        for(unsigned int i = 0; i < well_container_.size(); i++){
            auto& well = well_container_[i];
            // maybe WellInterface could implement addWellContribution()
            auto derived_std = dynamic_cast<StandardWell<TypeTag>*>(well.get());
            if (derived_std) {
                derived_std->linSys().extract(derived_std->numStaticWellEq, wellContribs);
            } else {
                auto derived_ms = dynamic_cast<MultisegmentWell<TypeTag>*>(well.get());
                if (derived_ms) {
                    derived_ms->linSys().extract(wellContribs);
                } else {
                    OpmLog::warning("Warning unknown type of well");
                }
            }
        }
    }
#endif

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    addWellContributions(SparseMatrixAdapter& jacobian) const
    {
        for ( const auto& well: well_container_ ) {
            well->addWellContributions(jacobian);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::addBCDMatrix(std::vector<BMatrix>& b_matrices,
                                            std::vector<CMatrix>& c_matrices,
                                            std::vector<DMatrix>& d_matrices,
                                            Opm::SparseTable<int>& wcells) const
    {
        wcells.clear();
        for ( const auto& well: well_container_ ) {
            well->addBCDMatrix(b_matrices, c_matrices, d_matrices, wcells);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    addWellPressureEquations(PressureMatrix& jacobian,
                             const BVector& weights,
                             const bool use_well_weights,
                             const bool contract_d_diagonal) const
    {
        int nw = this->numLocalWellsEnd();
        int rdofs = local_num_cells_;
        for ( int i = 0; i < nw; i++ ) {
            int wdof = rdofs + i;
            jacobian[wdof][wdof] = 1.0;// better scaling ?
        }

        for (const auto& well : well_container_) {
            well->addWellPressureEquations(jacobian,
                                           weights,
                                           pressureVarIndex,
                                           use_well_weights,
                                           contract_d_diagonal,
                                           this->wellState());
        }
    }

    template <typename TypeTag>
    void BlackoilWellModel<TypeTag>::
    addReservoirSourceTerms(GlobalEqVector& residual,
                            const std::vector<typename SparseMatrixAdapter::MatrixBlock*>& diagMatAddress) const
    {
        // NB this loop may write multiple times to the same element
        // if a cell is perforated by more than one well, so it should
        // not be OpenMP-parallelized.
        for (const auto& well : well_container_) {
            if (!well->isOperableAndSolvable() && !well->wellIsStopped()) {
                continue;
            }
            const auto& cells = well->cells();
            const auto& rates = well->connectionRates();
            for (unsigned perfIdx = 0; perfIdx < rates.size(); ++perfIdx) {
                unsigned cellIdx = cells[perfIdx];
                auto rate = rates[perfIdx];
                rate *= -1.0;
                VectorBlockType res(0.0);
                using MatrixBlockType = typename SparseMatrixAdapter::MatrixBlock;
                MatrixBlockType bMat(0.0);
                simulator_.model().linearizer().setResAndJacobi(res, bMat, rate);
                residual[cellIdx] += res;
                *diagMatAddress[cellIdx] += bMat;
            }
        }
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    addWellPressureEquationsStruct(PressureMatrix& jacobian) const
    {
        int nw =  this->numLocalWellsEnd();
        int rdofs = local_num_cells_;
        const auto wellconnections = this->getMaxWellConnections();
        for (int i = 0; i < nw; ++i) {
            int wdof = rdofs + i;
            jacobian.entry(wdof,wdof) = 0.0;
            const auto& perfcells = wellconnections[i];
            for (int perfcell : perfcells) {
                jacobian.entry(wdof, perfcell) = 0.0;
                jacobian.entry(perfcell, wdof) = 0.0;
            }
        }
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    recoverWellSolutionAndUpdateWellState(const BVector& x)
    {
        auto loggerGuard = this->groupStateHelper().pushLogger();
        OPM_BEGIN_PARALLEL_TRY_CATCH();
        {
            for (const auto& well : well_container_) {
                const auto& cells = well->cells();
                x_local_.resize(cells.size());

                for (size_t i = 0; i < cells.size(); ++i) {
                    x_local_[i] = x[cells[i]];
                }
                well->recoverWellSolutionAndUpdateWellState(simulator_, x_local_,
                                                            this->groupStateHelper(), this->wellState());
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("recoverWellSolutionAndUpdateWellState() failed: ",
                                   simulator_.vanguard().grid().comm());
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    recoverWellSolutionAndUpdateWellStateDomain(const BVector& x, const int domainIdx)
    {
        if (!nldd_) {
            OPM_THROW(std::logic_error, "Attempt to call NLDD method without a NLDD solver");
        }

        return nldd_->recoverWellSolutionAndUpdateWellState(x, domainIdx);
    }


    template<typename TypeTag>
    ConvergenceReport
    BlackoilWellModel<TypeTag>::
    getWellConvergence(const std::vector<Scalar>& B_avg, bool checkWellGroupControlsAndNetwork) const
    {
        // Get global (from all processes) convergence report.
        ConvergenceReport local_report;
        const auto& iterCtx = simulator_.problem().iterationContext();
        const bool relaxTolerance = iterCtx.shouldRelax(param_.strict_outer_iter_wells_ + 1);
        {
            auto logger_guard = this->groupStateHelper().pushLogger();
            for (const auto& well : well_container_) {
                if (well->isOperableAndSolvable() || well->wellIsStopped()) {
                    local_report += well->getWellConvergence(
                            this->groupStateHelper(), B_avg,
                            relaxTolerance);
                } else {
                    ConvergenceReport report;
                    using CR = ConvergenceReport;
                    report.setWellFailed({CR::WellFailure::Type::Unsolvable, CR::Severity::Normal, -1, well->name()});
                    local_report += report;
                }
            }
        } // logger_guard goes out of scope here, before the OpmLog::debug() calls below

        const Opm::Parallel::Communication comm = grid().comm();
        ConvergenceReport report = gatherConvergenceReport(local_report, comm);

        if (checkWellGroupControlsAndNetwork) {
            // the well_group_control_changed info is already communicated
            report.setWellGroupTargetsViolated(this->lastReport().well_group_control_changed);
            report.setNetworkNotYetBalancedForceAnotherNewtonIteration(network_needs_more_balancing_force_another_newton_iteration_);
        }

        if (this->terminal_output_) {
            // Log debug messages for NaN or too large residuals.
            for (const auto& f : report.wellFailures()) {
                if (f.severity() == ConvergenceReport::Severity::NotANumber) {
                        OpmLog::debug("NaN residual found with phase " + std::to_string(f.phase()) + " for well " + f.wellName());
                } else if (f.severity() == ConvergenceReport::Severity::TooLarge) {
                        OpmLog::debug("Too large residual found with phase " + std::to_string(f.phase()) + " for well " + f.wellName());
                }
            }
        }
        return report;
    }





    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calculateExplicitQuantities() const
    {
        // TODO: checking isOperableAndSolvable() ?
        for (auto& well : well_container_) {
            well->calculateExplicitQuantities(simulator_, this->groupStateHelper());
        }
    }





    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    updateWellControls(DeferredLogger& deferred_logger)
    {
        OPM_TIMEFUNCTION();
        if (!this->wellsActive() && !this->isReservoirCouplingMaster()) {
            return false;
        }
        const int episodeIdx = simulator_.episodeIndex();
        const auto& comm = simulator_.vanguard().grid().comm();

        // Convert WELDRAW drawdown limits into maximum production rates.
        // Like the rate targets of wells under group control, these are
        // only updated during the first NUPCOL iterations of each timestep
        // and kept frozen for the remaining iterations.
        {
            const auto nupcol = this->schedule()[episodeIdx].nupcol();
            const auto& iter_ctx = simulator_.problem().iterationContext();
            if (iter_ctx.withinNupcol(nupcol)) {
                OPM_BEGIN_PARALLEL_TRY_CATCH()
                    for (const auto& well : well_container_) {
                        well->updateWeldrawMaxRate(simulator_, this->wellState(), deferred_logger);
                    }
                OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel: updating WELDRAW rate limits failed: ",
                                           simulator_.gridView().comm());
            }
        }

        size_t iter = 0;
        bool changed_well_group = false;
        const Group& fieldGroup = this->schedule().getGroup("FIELD", episodeIdx);
        // Check group individual constraints.
        // iterate a few times to make sure all constraints are honored
        const std::size_t max_iter = param_.well_group_constraints_max_iterations_;
        while(!changed_well_group && iter < max_iter) {
            changed_well_group = updateGroupControls(fieldGroup, deferred_logger, episodeIdx);

            // Check wells' group constraints and communicate.
            bool changed_well_to_group = false;
            {
                OPM_TIMEBLOCK(UpdateWellControls);
                // For MS Wells a linear solve is performed below and the matrix might be singular.
                // We need to communicate the exception thrown to the others and rethrow.
                OPM_BEGIN_PARALLEL_TRY_CATCH()
                    for (const auto& well : well_container_) {
                        if (this->balancerOwnsProductionControl_(*well)) {
                            continue;
                        }
                        const auto mode = WellInterface<TypeTag>::IndividualOrGroup::Group;
                        const bool changed_well = well->updateWellControl(
                            simulator_, mode, this->groupStateHelper(), this->wellState()
                        );
                        if (changed_well) {
                            changed_well_to_group = changed_well || changed_well_to_group;
                        }
                    }
                OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel: updating well controls failed: ",
                                        simulator_.gridView().comm());
            }

            changed_well_to_group = comm.sum(static_cast<int>(changed_well_to_group));
            if (changed_well_to_group) {
                updateAndCommunicate(episodeIdx);
                changed_well_group = true;
            }

            // Check individual well constraints and communicate.
            bool changed_well_individual = false;
            {
                // For MS Wells a linear solve is performed below and the matrix might be singular.
                // We need to communicate the exception thrown to the others and rethrow.
                OPM_BEGIN_PARALLEL_TRY_CATCH()
                    for (const auto& well : well_container_) {
                        if (this->balancerOwnsProductionControl_(*well)) {
                            continue;
                        }
                        const auto mode = WellInterface<TypeTag>::IndividualOrGroup::Individual;
                        const bool changed_well = well->updateWellControl(
                            simulator_, mode, this->groupStateHelper(), this->wellState()
                        );
                        if (changed_well) {
                            changed_well_individual = changed_well || changed_well_individual;
                        }
                    }
                OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel: updating well controls failed: ",
                                        simulator_.gridView().comm());
            }

            changed_well_individual = comm.sum(static_cast<int>(changed_well_individual));
            if (changed_well_individual) {
                updateAndCommunicate(episodeIdx);
                changed_well_group = true;
            }
            iter++;
        }

        // update wsolvent fraction for REIN wells
        this->updateWsolvent(fieldGroup, episodeIdx,  this->nupcolWellState());

        return changed_well_group;
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateAndCommunicate(const int reportStepIdx)
    {
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);

        // updateWellStateWithTarget might throw for multisegment wells hence we
        // have a parallel try catch here to thrown on all processes.
        OPM_BEGIN_PARALLEL_TRY_CATCH()
        // if a well or group change control it affects all wells that are under the same group
        for (const auto& well : well_container_) {
            // We only want to update wells under group-control here
            const auto& ws = this->wellState().well(well->indexOfWell());
            if (ws.production_cmode ==  Well::ProducerCMode::GRUP ||
                ws.injection_cmode == Well::InjectorCMode::GRUP)
            {
                well->updateWellStateWithTarget(
                    simulator_, this->groupStateHelper(), this->wellState()
                );
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel::updateAndCommunicate failed: ",
                                   simulator_.gridView().comm())
        this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
    }

    template<typename TypeTag>
    bool
    BlackoilWellModel<TypeTag>::
    updateGroupControls(const Group& group,
                        DeferredLogger& deferred_logger,
                        const int reportStepIdx)
    {
        OPM_TIMEFUNCTION();
        const auto& iterCtx = simulator_.problem().iterationContext();
        bool changed = false;
        // restrict the number of group switches but only after nupcol iterations.
        const int nupcol = this->schedule()[reportStepIdx].nupcol();
        const bool update_group_switching_log = !iterCtx.withinNupcol(nupcol);
        const bool changed_hc = this->checkGroupHigherConstraints(
            group, deferred_logger, reportStepIdx, update_group_switching_log);
        if (changed_hc) {
            changed = true;
            updateAndCommunicate(reportStepIdx);
        }

        bool changed_individual =
            BlackoilWellModelConstraints(*this).
                updateGroupIndividualControl(group,
                                             reportStepIdx,
                                             param_.max_number_of_group_switches_,
                                             update_group_switching_log,
                                             this->switched_inj_groups_,
                                             this->switched_prod_groups_,
                                             this->closed_offending_wells_,
                                             this->groupState(),
                                             this->wellState(),
                                             deferred_logger);

        if (changed_individual) {
            changed = true;
            updateAndCommunicate(reportStepIdx);
        }
        // call recursively down the group hierarchy
        for (const std::string& groupName : group.groups()) {
            bool changed_this = updateGroupControls(this->schedule().getGroup(groupName, reportStepIdx), deferred_logger, reportStepIdx);
            changed = changed || changed_this;
        }
        return changed;
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateWellTestState(const double simulationTime, WellTestState& wellTestState)
    {
        OPM_TIMEFUNCTION();
        auto logger_guard = this->groupStateHelper().pushLogger();
        auto& local_deferredLogger = this->groupStateHelper().deferredLogger();
        // With the group-tree workflow a well that ends the timestep stopped
        // is closed, so that none enters the next one stopped: such a well has
        // no potential and so no guide rate, and is only to be opened again by
        // a well test or a schedule event. That includes a well stopped
        // because it could not be solved.
        const bool group_tree_mode = this->groupTreeModeActive_(simulator_.episodeIndex());
        const auto failed_initial_solves = group_tree_mode
            ? this->globalInitialSolveFailures_() : std::unordered_set<std::string>{};
        using StopReason = typename WellInterface<TypeTag>::StopReason;
        for (const auto& well : well_container_) {
            const auto& wname = well->name();
            const auto wasClosed = wellTestState.well_is_closed(wname);
            const bool under_zero_target =
                well->wellUnderZeroGroupRateTarget(this->groupStateHelper());
            const bool failed_initial_solve = failed_initial_solves.count(wname) > 0;
            const bool unsolvable = failed_initial_solve
                || (group_tree_mode && well->wellIsStopped()
                    && well->stopReason() == StopReason::Numerical);
            // Accepting the timestep accepts that a well stopped cleanly
            // during it (it cannot flow at its constraints) is still stopped:
            // close it, without re-checking its operability.
            const bool close_stopped = (param_.close_stopped_wells_ || group_tree_mode)
                && well->stoppedCleanly();
            if ((close_stopped || unsolvable) && !under_zero_target
                && this->wellState().well(wname).status == WellStatus::OPEN) {
                local_deferredLogger.debug(fmt::format("Well {} is stopped at the end of the timestep "
                                                       "(reason: {}); closing it",
                                                       wname, well->stopReasonToString(well->stopReason())));
                if (unsolvable && !wasClosed && well->parallelWellInfo().isOwner()) {
                    local_deferredLogger.warning("WELL_CLOSED_UNSOLVABLE",
                        fmt::format("Well {} is closed at the end of the timestep because {} did not "
                                    "converge. This says nothing about whether it can flow, and needs "
                                    "separate debugging.", wname,
                                    failed_initial_solve ? "its initial solve at the start of the timestep"
                                                         : "its own solve"));
                }
                well->closeStoppedWellPhysically(simulationTime, wellTestState, local_deferredLogger);
            } else {
                well->checkWellOperability(simulator_,
                                           this->wellState(),
                                           this->groupStateHelper());
                well->updateWellTestState(this->wellState().well(wname),
                                          simulationTime,
                                          /*writeMessageToOPMLog=*/ true,
                                          /*during_well_test=*/ false,
                                          under_zero_target,
                                          wellTestState,
                                          this->eclipseState().getUnits(),
                                          this->schedule().getStartTime(),
                                          local_deferredLogger);
            }

            if (!wasClosed && wellTestState.well_is_closed(wname)) {
                this->closed_this_step_.insert(wname);

                // maybe open a new well
                const WellEconProductionLimits& econ_production_limits = well->wellEcl().getEconLimits();
                if (econ_production_limits.validFollowonWell()) {
                    const auto episode_idx = simulator_.episodeIndex();
                    const auto follow_on_well = econ_production_limits.followonWell();
                    if (!this->schedule().hasWell(follow_on_well, episode_idx)) {
                        const auto msg = fmt::format("Well {} was closed. But the given follow on well {} does not exist."
                                                     "The simulator continues without opening a follow on well.",
                                                     wname, follow_on_well);
                        local_deferredLogger.warning(msg);
                    }
                    auto& ws = this->wellState().well(follow_on_well);
                    const bool success = ws.updateStatus(WellStatus::OPEN);
                    if (success) {
                        const auto msg = fmt::format("Well {} was closed. The follow on well {} opens instead.", wname, follow_on_well);
                        local_deferredLogger.info(msg);
                    } else {
                        const auto msg = fmt::format("Well {} was closed. The follow on well {} is already open.", wname, follow_on_well);
                        local_deferredLogger.warning(msg);
                    }
                }

            }
        }

        for (const auto& [group_name, to] : this->closed_offending_wells_) {
            if (this->hasOpenLocalWell(to.second) &&
                !this->wasDynamicallyShutThisTimeStep(to.second))
            {
                wellTestState.close_well(to.second,
                                         WellTestConfig::Reason::GROUP,
                                         simulationTime);
                this->updateClosedWellsThisStep(to.second);
                const std::string msg =
                    fmt::format("Procedure on exceeding {} limit is WELL for group {}. "
                                "Well {} is {}.",
                                to.first,
                                group_name,
                                to.second,
                                "shut");
                local_deferredLogger.info(msg);
            }
        }
    }


    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::computePotentials(const std::size_t widx,
                                                  const WellState<Scalar, IndexTraits>& well_state_copy,
                                                  std::string& exc_msg,
                                                  ExceptionType::ExcEnum& exc_type)
    {
        OPM_TIMEFUNCTION();
        const int np = this->numPhases();
        std::vector<Scalar> potentials;
        const auto& well = well_container_[widx];
        std::string cur_exc_msg;
        auto cur_exc_type = ExceptionType::NONE;
        try {
            well->computeWellPotentials(simulator_, well_state_copy, this->groupStateHelper(), potentials);
        }
        // catch all possible exception and store type and message.
        OPM_PARALLEL_CATCH_CLAUSE(cur_exc_type, cur_exc_msg);
        if (cur_exc_type != ExceptionType::NONE) {
            exc_msg += fmt::format("\nFor well {}: {}", well->name(), cur_exc_msg);
        }
        exc_type = std::max(exc_type, cur_exc_type);
        // Store it in the well state
        // potentials is resized and set to zero in the beginning of well->ComputeWellPotentials
        // and updated only if sucessfull. i.e. the potentials are zero for exceptions
        auto& ws = this->wellState().well(well->indexOfWell());
        for (int p = 0; p < np; ++p) {
            // make sure the potentials are positive
            ws.well_potentials[p] = std::max(Scalar{0.0}, potentials[p]);
        }
    }



    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calculateProductivityIndexValues(DeferredLogger& deferred_logger)
    {
        for (const auto& wellPtr : this->well_container_) {
            this->calculateProductivityIndexValues(wellPtr.get(), deferred_logger);
        }
    }





    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calculateProductivityIndexValuesShutWells(const int reportStepIdx,
                                              DeferredLogger& deferred_logger)
    {
        // For the purpose of computing PI/II values, it is sufficient to
        // construct StandardWell instances only.  We don't need to form
        // well objects that honour the 'isMultisegment()' flag of the
        // corresponding "this->wells_ecl_[shutWell]".

        for (const auto& shutWell : this->local_shut_wells_) {
            if (!this->wells_ecl_[shutWell].hasConnections()) {
                // No connections in this well.  Nothing to do.
                continue;
            }

            auto wellPtr = this->template createTypedWellPointer
                <StandardWell<TypeTag>>(shutWell, reportStepIdx);

            wellPtr->init(this->depth_, this->gravity_, this->B_avg_, true);

            this->calculateProductivityIndexValues(wellPtr.get(), deferred_logger);
        }
    }





    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calculateProductivityIndexValues(const WellInterface<TypeTag>* wellPtr,
                                     DeferredLogger& deferred_logger)
    {
        wellPtr->updateProductivityIndex(this->simulator_,
                                         this->prod_index_calc_[wellPtr->indexOfWell()],
                                         this->wellState(),
                                         deferred_logger);
    }



    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    prepareTimeStep(DeferredLogger& deferred_logger)
    {
        const auto episodeIdx = simulator_.episodeIndex();

        // Need to check this before clearing events
        const bool do_prestep_network_rebalance = this->shouldDoPreStepNetworkRebalance_(episodeIdx);

        for (const auto& well : well_container_) {
            auto& events = this->wellState().well(well->indexOfWell()).events;
            if (events.hasEvent(WellState<Scalar, IndexTraits>::event_mask)) {
                // A well given its initial solve in beginTimeStep() keeps that
                // solution instead of being reset to its targets.
                if (group_tree_initially_solved_.count(well->name()) == 0) {
                    well->updateWellStateWithTarget(
                        simulator_, this->groupStateHelper(), this->wellState()
                    );
                }
                well->updatePrimaryVariables(this->groupStateHelper());
                // There is no new well control change input within a report step,
                // so next time step, the well does not consider to have effective events anymore.
                events.clearEvent(WellState<Scalar, IndexTraits>::event_mask);
            }
            // these events only work for the first time step within the report step
            if (events.hasEvent(ScheduleEvents::REQUEST_OPEN_WELL)) {
                events.clearEvent(ScheduleEvents::REQUEST_OPEN_WELL);
            }
            // solve the well equation initially to improve the initial solution of the well model
            // (not a well held stopped since its initial solve failed: it stays at zero rate)
            if (param_.solve_welleq_initially_ && well->isOperableAndSolvable()
                && !well->isHeldStoppedForTimestep()) {
                try {
                    well->solveWellEquation(
                        simulator_, this->groupStateHelper(), this->wellState()
                    );
                } catch (const std::exception& e) {
                    const std::string msg = "Compute initial well solution for " + well->name() + " initially failed. Continue with the previous rates";
                    deferred_logger.warning("WELL_INITIAL_SOLVE_FAILED", msg);
                }
            }
            // If we're using local well solves that include control switches, they also update
            // operability, so reset before main iterations begin
            well->resetWellOperability();
        }
        updatePrimaryVariables();

        // Actually do the pre-step network rebalance, using the updated well states and initial solutions.
        // Not with the group-tree workflow: its first round in this iteration does the same at the
        // same reservoir state (timestep_initialization.md, 6.2a).
        if (do_prestep_network_rebalance
            && !(param_.group_tree_initialization_ && this->groupTreeModeActive_(episodeIdx))) {
            network_.doPreStepRebalance(deferred_logger);
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updateAverageFormationFactor()
    {
        std::vector< Scalar > B_avg(numConservationQuantities(), Scalar() );
        const auto& grid = simulator_.vanguard().grid();
        const auto& gridView = grid.leafGridView();
        ElementContext elemCtx(simulator_);

        OPM_BEGIN_PARALLEL_TRY_CATCH();
        for (const auto& elem : elements(gridView, Dune::Partitions::interior)) {
            elemCtx.updatePrimaryStencil(elem);
            elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);

            const auto& intQuants = elemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0);
            const auto& fs = intQuants.fluidState();

            for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx)
            {
                if (!FluidSystem::phaseIsActive(phaseIdx)) {
                    continue;
                }

                const unsigned compIdx = FluidSystem::canonicalToActiveCompIdx(FluidSystem::solventComponentIndex(phaseIdx));
                auto& B  = B_avg[ compIdx ];

                B += 1 / fs.invB(phaseIdx).value();
            }
            if constexpr (has_solvent_) {
                auto& B  = B_avg[solventSaturationIdx];
                B += 1 / intQuants.solventInverseFormationVolumeFactor().value();
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModel::updateAverageFormationFactor() failed: ", grid.comm())

        // compute global average
        grid.comm().sum(B_avg.data(), B_avg.size());
        B_avg_.resize(B_avg.size());
        std::ranges::transform(B_avg, B_avg_.begin(),
                               [gcells = global_num_cells_](const auto bval)
                               { return bval / gcells; });
    }





    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    updatePrimaryVariables()
    {
        for (const auto& well : well_container_) {
            well->updatePrimaryVariables(this->groupStateHelper());
        }
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::extractLegacyCellPvtRegionIndex_()
    {
        const auto& grid = simulator_.vanguard().grid();
        const auto& eclProblem = simulator_.problem();
        const unsigned numCells = grid.size(/*codim=*/0);

        this->pvt_region_idx_.resize(numCells);
        for (unsigned cellIdx = 0; cellIdx < numCells; ++cellIdx) {
            this->pvt_region_idx_[cellIdx] =
                eclProblem.pvtRegionIndex(cellIdx);
        }
    }

    // The number of components in the model.
    template<typename TypeTag>
    int
    BlackoilWellModel<TypeTag>::numConservationQuantities() const
    {
        // TODO: energy is also a conservation equation, so numConservationQuantities()
        // may need refactoring once it is enabled outside MSW.

        // The numPhases() functions returns 1-3, depending on which
        // of the (oil, water, gas) phases are active. For each of those phases,
        // if the phase is active the corresponding component is present and
        // conserved.
        // Apart from (oil, water, gas), in the current well model only solvent
        // is explicitly modelled as a conserved quantity (polymer, energy, salt
        // etc. are not), unlike the reservoir part where all such quantities are
        // conserved. This function must therefore be updated when/if we add
        // more conserved quantities in the well model.
        return this->numPhases() + has_solvent_;
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::extractLegacyDepth_()
    {
        const auto& eclProblem = simulator_.problem();
        depth_.resize(local_num_cells_);
        for (unsigned cellIdx = 0; cellIdx < local_num_cells_; ++cellIdx) {
            depth_[cellIdx] = eclProblem.dofCenterDepth(cellIdx);
        }
    }

    template<typename TypeTag>
    const WellInterface<TypeTag>&
    BlackoilWellModel<TypeTag>::
    getWell(const std::string& well_name) const
    {
        // finding the iterator of the well in wells_ecl
        const auto well =
            std::ranges::find_if(well_container_,
                                 [&well_name](const WellInterfacePtr& elem) -> bool
                                 { return elem->name() == well_name; });

        assert(well != well_container_.end());

        return **well;
    }

    template <typename TypeTag>
    int
    BlackoilWellModel<TypeTag>::
    reportStepIndex() const
    {
        return std::max(this->simulator_.episodeIndex(), 0);
    }





    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calcResvCoeff(const int fipnum,
                  const int pvtreg,
                  const std::vector<Scalar>& production_rates,
                  std::vector<Scalar>& resv_coeff) const
    {
        rateConverter_->calcCoeff(fipnum, pvtreg, production_rates, resv_coeff);
    }

    template<typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    calcInjResvCoeff(const int fipnum,
                     const int pvtreg,
                     std::vector<Scalar>& resv_coeff) const
    {
        rateConverter_->calcInjCoeff(fipnum, pvtreg, resv_coeff);
    }


    template <typename TypeTag>
    void
    BlackoilWellModel<TypeTag>::
    computeWellTemperature()
    {
        if constexpr (energyModuleType_ == EnergyModules::FullyImplicitThermal) {
            const int np = this->numPhases();
            const int nw = this->numLocalWells();
            for (auto wellID = 0*nw; wellID < nw; ++wellID) {
                const Well& well = this->wells_ecl_[wellID];
                auto& ws = this->wellState().well(wellID);
                if (well.isInjector()) {
                    if (ws.status != WellStatus::STOP) {
                        this->wellState().well(wellID).temperature = well.inj_temperature();
                        continue;
                    }
                }
                std::array<Scalar,2> weighted{0.0,0.0};
                auto& [weighted_temperature, total_weight] = weighted;
                const auto& well_info = this->local_parallel_well_info_[wellID].get();
                using int_type = decltype(this->well_perf_data_[wellID].size());
                for (int_type perf = 0, end_perf = this->well_perf_data_[wellID].size(); perf < end_perf; ++perf) {
                    const int cell_idx = this->well_perf_data_[wellID][perf].cell_index;
                    const auto& intQuants = simulator_.model().intensiveQuantities(cell_idx, /*timeIdx=*/0);
                    const auto& fs = intQuants.fluidState();
                    Scalar weight_factor = computeTemperatureWeightFactor(perf, np, fs, ws);
                    total_weight += weight_factor;
                    weighted_temperature += weight_factor * fs.temperature(/*phaseIdx*/0).value();
                }
                well_info.communication().sum(weighted.data(), 2);
                this->wellState().well(wellID).temperature = weighted_temperature / total_weight;
            }
        }
    }


    template <typename TypeTag>
    [[nodiscard]] auto BlackoilWellModel<TypeTag>::rsConstInfo() const
        -> typename WellState<Scalar,IndexTraits>::RsConstInfo
    {
        if (! FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx) ||
            ! FluidSystem::enableConstantRs())
        {
            return {};
        }

        const auto& rsConstTables = this->eclState_
            .getTableManager().getRsconstTables();

        if (rsConstTables.empty() ||
            (rsConstTables[0].numRows() != std::size_t{1}))
        {
            return {};
        }

        const auto rsConst = rsConstTables[0].getColumn(0).front();

        return { true, static_cast<Scalar>(rsConst) };
    }

    // Private helper methods (alphabetical order)
    // --------------------------------------------

    template <typename TypeTag>
    void BlackoilWellModel<TypeTag>::
    assignWellTracerRates_(data::Wells& wsrpt) const
    {
        const auto reportStepIdx = static_cast<unsigned int>(this->reportStepIndex());
        const auto& trMod = this->simulator_.problem().tracerModel();

        BlackoilWellModelGeneric<Scalar, IndexTraits>::assignWellTracerRates(wsrpt, trMod.getWellTracerRates(), reportStepIdx);
        BlackoilWellModelGeneric<Scalar, IndexTraits>::assignWellTracerRates(wsrpt, trMod.getWellFreeTracerRates(), reportStepIdx);
        BlackoilWellModelGeneric<Scalar, IndexTraits>::assignWellTracerRates(wsrpt, trMod.getWellSolTracerRates(), reportStepIdx);

        this->assignMswTracerRates(wsrpt, trMod.getMswTracerRates(), reportStepIdx);
    }

    template <typename TypeTag>
    void BlackoilWellModel<TypeTag>::
    assignWellSpeciesRates_(data::Wells& wsrpt) const
    {
        const auto reportStepIdx = static_cast<unsigned int>(this->reportStepIndex());
        const auto& geochemMod = this->simulator_.problem().geochemistryModel();

        BlackoilWellModelGeneric<Scalar, IndexTraits>::assignWellTracerRates(wsrpt, geochemMod.getWellSpeciesRates(), reportStepIdx);

        this->assignMswTracerRates(wsrpt, geochemMod.getMswSpeciesRates(), reportStepIdx);
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::isRescoupMasterCoupledNetworkIteration_() const
    {
#ifdef RESERVOIR_COUPLING_ENABLED
        return this->rescoupHelper_.masterIsInCoupledNetworkIteration();
#else
        return false;
#endif
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::isRescoupSlaveCoupledNetworkIteration_() const
    {
        // True when the slave is on the first substep of a sync step AND the
        // master has not yet signaled termination.  Gates the per-iteration
        // master->slave node-pressure receive at the top of
        // updateWellControlsAndNetworkIteration().  The outer loop exit on
        // the slave is driven by the master's is_final flag (propagated to
        // local variable "more_network_update" at the end of updateWellControlsAndNetworkIteration(),
        // not by the slave's local network convergence.  The master's own max_iter
        // bounds the iteration count from above, so the slave skips the local max_iter check entirely
        // and lets the master signal termination.
#ifdef RESERVOIR_COUPLING_ENABLED
        return this->isRescoupSlaveOnSyncStepFirstSubstep_()
            && this->reservoirCouplingSlave().connectedToMasterCoupledNetwork()
            && !this->reservoirCouplingSlave().lastReceivedMasterGroupNodePressuresIsFinal();
#else
        return false;
#endif
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::isRescoupSlaveOnSyncStepFirstSubstep_() const
    {
        // True when the slave is on the first substep of a sync step,
        // regardless of is_final state.  Gates post-Newton handling at the
        // end of updateWellControlsAndNetworkIteration(), which must run on
        // the terminating iteration too (so the slave can set
        // more_network_update = false and exit its outer loop).
#ifdef RESERVOIR_COUPLING_ENABLED
        return this->isReservoirCouplingSlave()
            && this->reservoirCouplingSlave().isFirstSubstepOfSyncTimestep();
#else
        return false;
#endif
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::isRescoupSlaveConnectedToMasterNetwork_() const
    {
#ifdef RESERVOIR_COUPLING_ENABLED
        return this->isReservoirCouplingSlave()
            && this->reservoirCouplingSlave().connectedToMasterCoupledNetwork();
#else
        return false;
#endif
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::
    maybeSendSlaveGroupFlowToMaster_([[maybe_unused]] const int reportStepIdx)
    {
#ifdef RESERVOIR_COUPLING_ENABLED
        // For a rescoup slave: after the well-solve in
        // prepareWellsBeforeAssembling() has produced fresh rates under the
        // new THP, ship them back to the master and force one more outer
        // iteration so we re-enter updateWellControlsAndNetworkIteration() to receive the next pressures.
        // When the just-received message had is_final = true, we skip the
        // send and let the slave's outer loop exit naturally.
        assert(this->isReservoirCouplingSlave());
        const bool is_final =
            this->reservoirCouplingSlave().lastReceivedMasterGroupNodePressuresIsFinal();
        if (!is_final) {
            this->updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget=*/false);
            this->rescoupHelper_.sendSlaveGroupDataToMaster();
            // The master turns the rates just sent into fresh group constraints
            // and sends them straight back.  See
            // BlackoilWellModelRescoup::refreshAndSendGroupConstraints().
            this->rescoupHelper_.receiveRefreshedGroupConstraintsFromMaster();
            return /*more_network_update=*/true;
        }
        return /*more_network_update=*/false;
#else
        return /*more_network_update=*/false;
#endif
    }

    template <typename TypeTag>
    void BlackoilWellModel<TypeTag>::
    sendSlaveNetworkLoopTerminationSignal_()
    {
#ifdef RESERVOIR_COUPLING_ENABLED
        // When the master's outer loop exits without having sent is_final = true (e.g. max_iter
        // exceeded with the network still unconverged), the slave is stuck
        // waiting on its next receive.  Fire one final pressure send to
        // unblock it.
        assert(this->isReservoirCouplingMaster());
        this->rescoupHelper_.sendMasterGroupNodePressuresToSlaves(/*is_final=*/true);
#endif
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::
    shouldDoPreStepNetworkRebalance_(const int episodeIdx) const
    {
        // Rebalance the network initially if any wells in the network have status changes
        //
        // The rebalance is skipped only for *coupled-network participants*: its
        // inner updateWellControlsAndNetwork call would run the cross-rescoup
        // pressure/rate exchange, but needPreStepRebalance is collectivised only
        // over the local OPM communicator -- not across the rescoup boundary --
        // so a coupled master and slave may disagree on whether to enter the
        // rebalance, deadlocking the exchange.  A non-participant (a master with
        // no master-group network leaves, or a slave not connected to the master
        // network) does no cross-rescoup MPI in the network solve, so it is safe
        // to rebalance like a standalone process and we no longer skip it.
        return param_.pre_solve_network_
            && this->network_.needPreStepRebalance(episodeIdx)
            && !this->isRescoupCoupledNetworkParticipant_();
    }

    template <typename TypeTag>
    bool BlackoilWellModel<TypeTag>::isRescoupCoupledNetworkParticipant_() const
    {
#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isReservoirCouplingMaster()) {
            return this->rescoupHelper_.masterNetworkHasMasterGroupLeaves();
        }
        if (this->isReservoirCouplingSlave()) {
            return this->reservoirCouplingSlave().connectedToMasterCoupledNetwork();
        }
        return false;
#else
        return false;
#endif
    }

    template <typename TypeTag>
    void BlackoilWellModel<TypeTag>::
    updateNetworkActiveState_()
    {
        // Refresh the network's cached `active_` flag once per timestep
        // init.  updateActiveState's inputs (Schedule network, well list,
        // per-well groupName/predictionMode, and rescoup master groups)
        // are constant within a substep; ACTIONX-driven well structure
        // changes propagate via wellStructureChangedDynamically_ at the
        // top of beginTimeStep, before the first assemble() of the new
        // substep.  Doing this in assemble() rather than only in
        // prepareTimeStep() covers the case of a rescoup master with no
        // local wells, where prepareTimeStep() is skipped (gated on wellsActive()).
        const int episodeIdx = this->simulator_.episodeIndex();
        this->network_.updateActiveState(episodeIdx);
    }

} // namespace Opm

#endif // OPM_BLACKOILWELLMODEL_IMPL_HEADER_INCLUDED
