/*
 * <Simple MD Module for Curcuma. >
 * Copyright (C) 2023 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *               2024 Gerd Gehrisch
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#pragma once

#include "external_potentials.h"

#include <mutex>

#include <chrono>
#include <deque>
#include <fstream>
#include <stdexcept>
#include <ctime>
#include <fstream>
#include <functional>
#include <random>
#include <ratio>
#include <unordered_map>

#ifdef USE_Plumed
#include "plumed2/src/wrapper/Plumed.h"
#endif

#include "src/capabilities/md_diagnostics.h"

class GFNFF;   // Claude Generated (Oct 2026): hydrogen-bond log, defined in gfnff.h
#include "src/capabilities/rmsd.h"
#include "src/capabilities/rmsdtraj.h"

#include "src/core/energycalculator.h"
#include "src/core/intra_parallel_context.h"
#include "src/core/gpu_device_pool.h"
#include "src/core/molecule.h"

#include "external/CxxThreadPool/include/CxxThreadPool.hpp"

#include "curcumamethod.h"
#include "src/core/parameter_macros.h"  // Claude Generated - For PARAM macro definitions
#include "src/core/parameter_registry.h"  // Claude Generated - For ParameterRegistry in getSimpleMDJson()
#include "src/core/config_manager.h"    // Claude Generated - Modern parameter access layer

struct BiasStructure {
    Geometry geometry;
    double time = 0;
    double rmsd_reference = 0;
    double energy = 0;
    double factor = 1;
    int index = 0;
    double counter = 0; // Claude Generated (Jul 2026): soft residence-weighted height (strided scheme); was int visit count
    double temperature = 0;  // Claude Generated (Apr 2026): deposition temperature for cross-T propagation
    /* Claude Generated (Aug 2026): which MD RUN deposited this hill -- the walker index inside the
     * phase (one MD per seed, see MDThread). Together with `time` it says where a structure came
     * from, which the pool index alone does not: a search hands its structures through five stages
     * and several files, and without this the question "which trajectory found the best conformer,
     * and when" cannot be answered afterwards. -1 = unknown (restart from an older checkpoint). */
    int origin = -1;
    bool persistent = false; // Claude Generated (Jun 2026): fed-back optimised minimum; exempt from counter pruning
    /* Claude Generated (Aug 2026): this snapshot has already been handed to the optimisation.
     * The pool keeps every deposit forever (it IS the bias), so without this mark a stage
     * repetition re-exports and re-optimises everything the previous ones already processed --
     * measured: repetitions 2 and 3 of a 600 K stage produced byte-identical results, 148
     * optimisations and a 215 s deduplication each, because the newly deposited snapshots all
     * failed the topology gate and the survivors were the same old ones every time. */
    bool exported = false;
};

class SharedBiasPool;  // Claude Generated (Apr 2026): forward declaration

class BiasThread : public CxxThread {
public:
    BiasThread(const Molecule& reference, const json& rmsdconfig, bool nocolvarfile, bool nohillsfile,
               const std::string& colvar_base = "COLVAR");
    ~BiasThread();

    virtual int execute() override;
    inline void addGeometry(const Geometry& geometry, double rmsd, double time, int index)
    {
        BiasStructure str;
        str.geometry = geometry;
        str.rmsd_reference = rmsd;
        str.time = time;
        str.counter = 1;
        str.index = index;
        m_biased_structures.push_back(str);
        if (m_nocolvarfile == false) {
            std::ofstream colvarfile;
            colvarfile.open(m_colvar_base + "_" + std::to_string(index));
            colvarfile << "#m_currentStep  rmsd  bias_energy   counter  factor" << std::endl;
            colvarfile.close();
        }
    }

    inline void addGeometry(const Geometry& geometry, const json& bias)
    {
        BiasStructure str;
        str.geometry = geometry;
        str.rmsd_reference = bias["rmsd_reference"];
        str.time = bias["time"];
        str.counter = bias["counter"];
        str.index = bias["index"];
        str.factor = bias["factor"];
        str.energy = bias["energy"];

        m_biased_structures.push_back(str);
    }

    inline void setCurrentGeometry(const Geometry& geometry, double currentStep)
    {
        m_reference.setGeometry(geometry);
        m_currentStep = currentStep;
    }

    inline Geometry Gradient() const { return m_gradient; }
    inline double RMSDReference() const { return m_rmsd_reference; }
    // Exploration bias V(x) = Sum_i k*counter_i*exp(-alpha*RMSD_i^2): drives force + deposition.
    inline double BiasEnergy() const { return m_current_bias; }
    /* Claude Generated (Jul 2026): best-fit RMSD to the CLOSEST structure in this thread's bias
     * pool -- how new the walker's current position is. Free: the bias computes it anyway. */
    inline double MinRMSD() const { return m_min_rmsd; }
    // Optional well-tempered energy (opt-in, output only — never used for force/deposition).
    inline double BiasEnergyWT() const { return m_current_bias_wt; }
    inline void setk(double k) { m_k = k; }
    inline void setalpha(double alpha) { m_alpha = alpha; }
    inline void setDT(double DT) { m_DT = DT; } // well-tempered bias temperature Delta_T (K)

    inline void setEnergyConv(double rmsd_econv) { m_rmsd_econv = rmsd_econv; }
    inline void setWTMTD(bool wtmtd) { m_wtmtd = wtmtd; }
    // Claude Generated (Jul 2026): Gaussian-cutoff screen controls (see SimpleMD::m_rmsd_mtd_screen).
    inline void setScreen(bool screen) { m_screen = screen; }
    inline void setCutoffTol(double tol) { m_cutoff_tol = tol; }
    inline void setScreenMargin(double margin) { m_screen_margin = margin; }
    // Claude Generated (Jul 2026): strided scheme. soft = residence-weighted counter (delete gate);
    // grow = whether this call is a deposit-stride step (counter grows only then).
    inline void setSoftCounter(bool soft) { m_soft_counter = soft; }
    inline void setGrowCounter(bool grow) { m_grow_counter = grow; }
    inline double Counter() const { return m_counter; }
    // Claude Generated (Jul 2026): hills screened/evaluated in the last execute() call.
    inline int LastScreened() const { return m_last_screened; }
    inline int LastEvaluated() const { return m_last_evaluated; }
    std::vector<BiasStructure> getBiasStructure() const { return m_biased_structures; }
    std::vector<json> getBias() const;

private:
    std::vector<BiasStructure> m_biased_structures;
    RMSDDriver m_driver;
    json m_config, m_constrained;
    Molecule m_reference, m_target;
    Geometry m_gradient;
    double m_k, m_alpha, m_DT, m_currentStep, m_rmsd_reference, m_current_bias, m_rmsd_econv;
    double m_current_bias_wt = 0; // well-tempered bias energy (opt-in, output only)
    double m_min_rmsd = std::numeric_limits<double>::infinity(); // novelty measure, see MinRMSD()
    double m_counter = 0; // reported soft-counter sum (diagnostic only)
    int m_atoms = 0;
    // Claude Generated (Jul 2026): Gaussian-cutoff screen (see SimpleMD::m_rmsd_mtd_screen).
    bool m_screen = true;
    double m_cutoff_tol = 1.0e-8;
    double m_screen_margin = 0.0;
    std::vector<Eigen::Vector3d> m_sigma_cache;   // per-hill principal radii of gyration (sorted desc)
    std::vector<Geometry> m_centered_cache;       // per-hill geometric-centered subset coords
    std::vector<char> m_desc_ok;                  // filled flag per hill
    int m_last_screened = 0, m_last_evaluated = 0; // hills skipped/computed in the last execute()
    bool m_wtmtd = false, m_nocolvarfile = false, m_nohillsfile = false;
    bool m_soft_counter = false; // Claude Generated (Jul 2026): strided scheme -> counter += expr (gate deleted)
    bool m_grow_counter = true;  // this call is a deposit-stride step
    std::string m_colvar_base = "COLVAR";
};

// Claude Generated 2025: CurcumaMDJson removed - replaced by ParameterRegistry + ConfigManager
// Legacy 80-line static JSON object removed - all defaults now managed through Parameter Registry System

// Claude Generated 2025: Type-safe thermostat selection
enum class ThermostatType {
    Berendsen,
    Andersen,
    NoseHover,
    CSVR,
    None
};

// Claude Generated 2025: Type-safe wall geometry
enum class WallGeometry {
    None,
    Spheric,
    Rect
};

// Claude Generated 2025: Type-safe wall potential
enum class WallPotentialType {
    LogFermi,
    Harmonic,
    /// Claude Generated (Sep 2026): no potential at all — a molecule that leaves
    /// the container is translated back in on the opposite side, so the container
    /// keeps its content without doing work on it. See wrapIntoContainer().
    Periodic
};

class SimpleMD : public CurcumaMethod {
public:
    SimpleMD(const json& controller = json(), bool silent = true);  // Claude Generated 2025: Default to empty JSON, ParameterRegistry provides defaults
    ~SimpleMD();

    inline void setMolecule(const Molecule& molecule)
    {
        m_molecule = molecule;
    }
    /*
    void setBaseName(const std::string& name)
    {
        m_basename = name;
    }
    */
    bool Initialise() override;

    void start() override;

    std::vector<Molecule*> UniqueMolecules() const { return m_unique_structures; }
    const Molecule& CurrentMolecule() const { return m_molecule; }  ///< Claude Generated: access final MD geometry
    bool wasStable() const { return !m_unstable; }  ///< Claude Generated: check if MD completed without instability (NaN/Inf)
    void printHelp() const;

    /* ============================================================================
     * Stepwise MD API (Claude Generated 2026 - Qurcuma interactive simulation)
     *
     * Replaces the former callback-based integration. Callers drive the MD loop
     * themselves by invoking prepareRun() → step() repeatedly → finalizeRun().
     * Between two step() calls, applyExternalForces() can inject an additive
     * gradient contribution (e.g. from a user grabbing an atom in a GUI).
     * ============================================================================ */

    /** Setup phase before the MD loop (thermostat selection, initial energy,
     *  first trajectory frame, plumed init, console headers). Must be called
     *  after Initialise(). Safe to call from start(); automatically invoked there. */
    void prepareRun();

    /** Execute one MD step (position+velocity update, thermostat, rattle, output
     *  for the current step counter). Returns false when the simulation should
     *  terminate; stopReason() then says why. */
    bool step();

    /**
     * @brief Why step() last returned false (Claude Generated Sep 2026).
     *
     * A driver that runs the loop itself (the qurcuma GUI) cannot see curcuma's
     * console output, and every abort message is gated behind verbosity >= 1
     * while the normal end-of-time exit prints nothing at all. Without this a
     * finished run and a run that fell apart look identical to the caller.
     */
    enum class StopReason {
        Running,     ///< step() has not returned false yet
        NotPrepared, ///< prepareRun() was not called, or the run was already torn down
        MaxTime,     ///< the configured simulation time is reached — the normal end
        StopFile,    ///< a file named "stop" appeared in the working directory
        Unstable,    ///< NaN/Inf in gradient, velocities or energy
        EpotAbort,   ///< epot_abort: the mean potential energy left its window
        TempAbort,   ///< temp_abort: the mean temperature ran away from the target
        TopoCheck,   ///< topo_check: the molecule broke into more fragments than it started with
        CellLimit    ///< N2: the barostat shrank the cell below the frozen cutoff limit (restart written)
    };

    /// Why the run ended. Meaningful once step() has returned false.
    StopReason stopReason() const { return m_stop_reason; }

    /// One plain sentence for stopReason(), for a driver that reports to a user.
    std::string stopReasonText() const;

    /** Final printout, final trajectory frame, plumed/metadynamics finalize,
     *  curcuma_final.json. Automatically invoked at end of start(). */
    void finalizeRun();

    /** Add an external per-atom force contribution that will be applied in the
     *  next step() call (added to m_eigen_gradient before the integrator). The
     *  contribution is cleared after application. Matrix shape: (natoms, 3) in
     *  Hartree/Bohr (same units as m_eigen_gradient). */
    void applyExternalForces(const Geometry& forces);

    /**
     * @brief Replace the configured external potentials while the run is going.
     *
     * @p list has the shape of the `external_potentials` parameter. Applied before
     * the next step, like the thermostat setpoint and the wall parameters, so an
     * agent can adjust a pull and watch the response. Accumulated work starts over
     * with the new set: it belongs to the potential that did it.
     *
     * Returns false and fills @p error when the list does not parse; the previous
     * set then stays in force. Thread-safe. Claude Generated 2026.
     */
    bool setExternalPotentials(const json& list, std::string* error = nullptr);

    /** @brief The configured potentials, their settings and the work they did. */
    json externalPotentials() const;

    /** @brief Total work the external potentials have done, in Eh. Cheap enough to
     *  ask for every frame, unlike externalPotentials(). Claude Generated 2026. */
    double externalWork() const;

    // Getters for stepwise GUI feedback
    const Geometry& positions() const { return m_eigen_geometry; }
    const Geometry& velocities() const { return m_eigen_velocities; }
    /** Gradient as last used by the integrator. After step() it INCLUDES the external force
     *  applied in that step - use trueGradient() for dE/dR (Claude Generated 2026). */
    const Geometry& gradient() const { return m_eigen_gradient; }
    /** Pure dE/dR (potential + walls) at the current position, without external forces.
     *  Falls back to gradient() before the first step. */
    const Geometry& trueGradient() const { return m_gradient_true_valid ? m_gradient_true : m_eigen_gradient; }
    /// Claude Generated 2026 - Where the run got to. Pure; the trajectory and
    /// restart files are written by the run itself, not by asking for this.
    ///
    /// Note for whoever merges the reactff2 line: stopReason() lives there and
    /// belongs in here as "stop_reason". It is left out rather than guessed,
    /// because a run that ended badly reporting nothing is better than one
    /// reporting a reason it does not have.
    json Results() const override;

    /**
     * @brief Volume of the confinement container in Angstrom^3, 0 when there is
     * none or when curcuma sizes it at run time (all bounds still zero).
     *
     * Claude Generated 2026 - the run knows its own box; a caller that wants a
     * density should not have to reconstruct it from the controller.
     */
    double containerVolume() const;

    /**
     * @brief Density of the contents of the container in g/cm^3, 0 without a
     * sized container. In a fixed box with a fixed number of molecules this does
     * not change during the run: its use is checking a packing, not following one.
     * Claude Generated 2026.
     */
    double density() const;

    /// Claude Generated (Nov 2026, A6): wrap bookkeeping (docs/WP-PERIODIC-NONBONDED.md A6). Cell wraps count
    /// fragments moved by a lattice vector, container wraps/refusals/reflections the clearance fallback of
    /// wall_potential pbc; wallWrapByCell() is true when the container wrap is the pure cell wrap.
    long cellWrapCount() const { return m_cell_wraps; }
    /// Claude Generated (Nov 2026, N2): barostat state for tests and callers (values of the last step)
    double cellVolumeAng3() const { return m_cell_volume_ang3; }
    double pressureBar() const { return m_pressure_bar; }
    double virialTraceEh() const { return m_virial_trace_eh; }
    double densityGcm3() const { return m_density_gcm3; }
    Eigen::Matrix3d unitCell() const { return m_molecule.getUnitCell(); }
    long barostatEvents() const { return m_pcoupl_events; }
    double lastCellScale() const { return m_last_cell_scale; }
    /// The restart state (what the restart files hold under "MD"), for tests and embedding callers.
    nlohmann::json restartState() { return WriteRestartInformation(); }
    long containerWrapCount() const { return m_container_wraps; }
    long containerRefusedCount() const { return m_container_refused; }
    long containerReflectionCount() const { return m_container_reflections; }
    bool wallWrapByCell() const { return m_wall_wrap_by_cell; }
    /// A6b: cell set and periodic energy; only then does applyPeriodicBoundaryConditions() wrap.
    bool periodicEnergy() const { return m_periodic_energy; }
    /// D1/A6b: degrees of freedom used for the temperature (after RATTLE and COM/rotation removal).
    int degreesOfFreedom() const { return m_dof; }
    /// M1 (Nov 2026): RATTLE bookkeeping for tests: 1-2 and 1-3 constraints, input bonds across a cell face
    /// (bonded by minimum image only, left unconstrained, see InitConstrainedBonds()).
    int rattleBondConstraints() const { return static_cast<int>(m_bond_constrained.size()); }
    int rattleAngleConstraints() const { return static_cast<int>(m_bond_13_constrained.size()); }
    int rattleCrossingBonds() const { return m_rattle_crossing_bonds; }
    double potentialEnergy() const { return m_Epot; }
    double kineticEnergy() const { return m_Ekin; }
    double currentTemperature() const { return m_T; }
    int stepCount() const { return m_step; }
    double currentTime() const { return m_currentStep; }
    const Molecule& currentMolecule() const { return m_molecule; }

    /** Claude Generated (2026): the energy calculator driving this run, for
     *  read-only inspection between steps (e.g. reading GFN-FF's current
     *  hydrogen- and halogen-bond lists for a live interaction overlay).
     *  Null before the run is prepared; never owned by the caller. */
    EnergyCalculator* energyCalculator() const { return m_interface; }

    /** Claude Generated (2026): set the thermostat target temperature live (Kelvin).
     *  Safe to call between step() calls from the driving thread. Setting it marks the
     *  run as manually overridden, so any active temperature ramp stops touching m_T0
     *  for the rest of the run (manual control wins). */
    void setTargetTemperature(double T)
    {
        m_T0 = T;
        m_global_ramp.overridden = true;
    }
    /** Claude Generated (2026): current thermostat target temperature (Kelvin). Reflects
     *  the live setpoint, including the value driven by an active temperature ramp. */
    double targetTemperature() const { return m_T0; }

    /** Claude Generated (2026): live-set the wall potential energy/temperature scale (K).
     *  Applied before the next MD step without restarting. */
    void setWallTemp(double T) { m_wall_temp = T; }
    /** Claude Generated (2026): live-set the wall potential steepness parameter (β). */
    void setWallBeta(double beta) { m_wall_beta = beta; }

    // Claude Generated (Apr 2026): shared bias pool for parallel ConfSearch
    void setSharedBiasPool(SharedBiasPool* pool) { m_shared_pool = pool; }

    /** Claude Generated (2026): constrain the RMSD-MTD bias force to the plane perpendicular
     *  to `direction` (a unit vector, shape (natoms,3)). Used by NEB-MD so the metadynamics
     *  samples an image's transverse degrees of freedom without pushing it along the reaction
     *  path (which would destroy the string). Empty matrix = no projection (default).
     *  No effect when rmsd_mtd is off. */
    void setMTDProjection(const Geometry& direction) { m_mtd_projection = direction; }

    /** Claude Generated (2026): overwrite the current positions between two step() calls.
     *  Intended for string reparametrisation in NEB-MD, where the images are redistributed
     *  along the path. This is a DISCONTINUOUS coordinate change: the gradient no longer
     *  matches the geometry, so the caller must expect one step of transient behaviour
     *  (the next step() re-evaluates the energy at the new geometry anyway).
     *  Velocities are left untouched; use rescaleVelocities() to restore the temperature. */
    void setPositions(const Geometry& positions)
    {
        if (positions.rows() == m_natoms && positions.cols() == 3)
            m_eigen_geometry = positions;
    }

    /** Claude Generated (2026): scale all velocities by `factor` (used after a
     *  reparametrisation step to restore the target temperature). */
    void rescaleVelocities(double factor) { m_eigen_velocities *= factor; }

    /** Claude Generated (2026): overwrite the velocities. Needed to project out the
     *  component along a constraint gradient (RATTLE step for a collective variable). */
    void setVelocities(const Geometry& v) { m_eigen_velocities = v; }

    /** Claude Generated (2026): integration time step, needed to make a position
     *  correction from an external constraint consistent with the velocities
     *  (dv = dr/dt, exactly as Rattle() does for the bond constraints). */
    double timeStep() const { return m_dT; }

    /*! \brief Hold a general scalar function of the geometry by a holonomic constraint.
     *
     *  Claude Generated 2026. The callback returns sigma(R) and fills its cartesian
     *  gradient; the constraint sigma(R) = target is then enforced inside Rattle(), in the
     *  same place and with the same velocity bookkeeping as the bond constraints. That
     *  placement is what makes it work: applying the correction after step() has finished
     *  puts it behind the thermostat, so the energy it introduces is never removed again -
     *  measured, three of four windows heated steadily to 3000 K and were destroyed.
     *  Passing an empty function disables the constraint.
     *
     *  Degrees of freedom (Claude Generated 2026): one holonomic constraint removes one DOF,
     *  so m_dof is lowered by 1 while a constraint is set (and restored when it is cleared).
     *  Without this the thermostat targets Ekin for 3N instead of 3N-1 DOF and the measured
     *  T = 2 Ekin/(kB m_dof) of a constrained run sits above the setpoint. InitConstrainedBonds()
     *  applies the same correction if the constraint was set before Initialise(). */
    /*! \brief Claude Generated (Dec 2026): hold atoms in place, in addition to the hold_atoms parameter.
     *
     *  0-based indices; call before Initialise(). A held atom gets an infinite mass (inverse mass 0), so
     *  velocity Verlet and RATTLE leave its position bitwise unchanged; its velocity and gradient rows are
     *  zero for the whole run. See docs/HOLD_ATOMS_BONDS.md. */
    void setHeldAtoms(const std::vector<int>& indices) { m_held_atoms_api = indices; }
    /*! \brief Claude Generated (Dec 2026): atom pairs (0-based) whose distance RATTLE keeps at the value
     *  of the start geometry, in addition to the hold_bonds parameter; call before Initialise(). */
    void setHeldBonds(const std::vector<std::pair<int, int>>& pairs) { m_held_bonds_api = pairs; }
    /*! \brief Claude Generated (Dec 2026): replace the held atoms and held bond lengths of a RUNNING MD,
     *  between two step() calls (after prepareRun()). Both lists are complete (0-based), not increments;
     *  they replace hold_atoms/hold_bonds and the setHeld*() lists.
     *
     *  What changes, in this order:
     *   - a newly held atom gets inverse mass 0, velocity 0 and gradient row 0 (from now on bitwise in
     *     place); its kinetic energy leaves the system and is reported by lastHoldChangeEkin();
     *   - a released atom gets its inverse mass back and starts at rest (velocity 0), the thermostat
     *     heats it;
     *   - RATTLE list = the topology constraints of -rattle 1/2 (kept from Initialise(), pairs between two
     *     held atoms dropped) + the held bonds; a bond held before keeps its old target, a newly held bond is
     *     held at its CURRENT length; the relative velocity along every constraint is then removed (the
     *     RATTLE velocity stage), so the next step starts on the constraint surface;
     *   - the integrator switches between Verlet and RATTLE when held bonds appear/disappear without -rattle;
     *   - the degrees of freedom are counted again (countDegreesOfFreedom), thermal regions re-filtered;
     *     Ekin and T are recomputed with the new DOF.
     *  Not changed: the Nose-Hoover chain masses Q (set once from the start DOF).
     *  Refused (returns false, nothing changed, @p error set): an index outside the molecule, every atom
     *  held, held bonds with gfnff topology_mode=react or with compute_pressure/barostat, held atoms with a
     *  barostat. See docs/HOLD_ATOMS_BONDS.md. */
    bool changeHolds(const std::vector<int>& atoms, const std::vector<std::pair<int, int>>& bonds, std::string* error = nullptr);
    /** Claude Generated (Dec 2026): kinetic energy (Eh) removed by the last changeHolds() (zeroed velocities of
     *  newly held atoms plus the velocity components along new constraints). E_pot + E_kin drops by this. */
    double lastHoldChangeEkin() const { return m_hold_change_ekin; }
    /** Claude Generated (Dec 2026): mass of atom @p i in amu as the integrator uses it (hmass included). */
    double atomMass(int i) const { return m_eigen_masses(3 * i); }
    /** Claude Generated (Dec 2026): resolved held atoms (0-based, sorted), valid after Initialise(). */
    const std::vector<int>& heldAtoms() const { return m_held_list; }
    /** Claude Generated (Dec 2026): resolved held bonds (0-based, first > second), valid after Initialise(). */
    const std::vector<std::pair<int, int>>& heldBonds() const { return m_listed_bonds; }

    using ScalarConstraint = std::function<double(const Geometry& R, Geometry& grad)>;
    void setScalarConstraint(ScalarConstraint fn, double target, double tol = 1e-8)
    {
        const bool had = static_cast<bool>(m_scalar_constraint);
        m_scalar_constraint = std::move(fn);
        m_scalar_target = target;
        m_scalar_tol = tol;
        const bool has = static_cast<bool>(m_scalar_constraint);
        if (has && !had && m_dof > 1)
            m_dof -= 1;
        else if (!has && had && m_dof > 0)
            m_dof += 1;
    }
    /** Claude Generated 2026: optional additional potential W(R) (e.g. NEB-MD's z wall).
     *  fn(R, grad) returns W in Eh and sets grad = dW/dR in Eh/Angstrom. It is evaluated inside
     *  the integrator right after the wall potentials, at the NEW positions, so it acts on both
     *  velocity half-kicks like the potential itself (unlike applyExternalForces(), which is
     *  computed by the caller at the start of the step). Being part of the potential, its
     *  gradient IS contained in trueGradient(). Empty function = off (no extra evaluation).
     *  Set after prepareRun(): the first half-kick of the first step does not contain it. */
    using ExtraPotential = std::function<double(const Geometry& R, Geometry& grad)>;
    void setExtraPotential(ExtraPotential fn)
    {
        if (m_umbrella_q_on) // Claude Generated 2026: only one extra potential, see umbrella_q
            throw std::runtime_error("SimpleMD: umbrella_q already uses the extra potential (plain -md only)");
        if (m_umbrella_cv_on) // Claude Generated 2026: same for umbrella_cv
            throw std::runtime_error("SimpleMD: umbrella_cv already uses the extra potential (plain -md only)");
        m_extra_potential = std::move(fn);
    }
    /** Claude Generated 2026: umbrella restraint on q = d(i,j) - d(i,k), see docs/UMBRELLA_Q.md.
     *  Atoms 0-based, q0 in Angstrom, kappa in Eh/A^2. */
    struct UmbrellaQ {
        int i = -1, j = -1, k = -1;
        double q0 = 0.0, kappa = 0.0;
    };
    /** Parse "i,j,k,q0,kappa" (atoms 1-based, kappa in kcal/mol/A^2); false + error text on bad input. */
    static bool parseUmbrellaQ(const std::string& spec, int natoms, UmbrellaQ& out, std::string& error);
    /** W = kappa/2 (q - q0)^2 in Eh; grad = dW/dR in Eh/A (natoms x 3). Optional q, d_ij, d_ik in A. */
    static double umbrellaQEnergy(const UmbrellaQ& u, const Geometry& R, Geometry& grad,
        double* q = nullptr, double* dij = nullptr, double* dik = nullptr);
    /** Claude Generated 2026: general umbrella restraint (umbrella_cv), see docs/UMBRELLA_Q.md.
     *  Diff: q = d(i,j) - d(i,k) (k unused as 4th atom), Sum: q = d(i,j) + d(k,l) (q0 in A, kappa in Eh/A^2),
     *  Dihedral: signed IUPAC phi(i,j,k,l) (q0 in rad, kappa in Eh/rad^2). Atoms 0-based. */
    struct UmbrellaCV {
        enum Type { Diff, Sum, Dihedral, Com } type = Sum;
        int i = -1, j = -1, k = -1, l = -1;
        double q0 = 0.0, kappa = 0.0;
        /** Com: atoms (0-based) and weights (sum 1) of the two groups; the parser sets equal weights,
         *  Initialise() replaces them by mass weights (setUmbrellaComMasses). */
        std::vector<int> ga, gb;
        std::vector<double> wa, wb;
    };
    /** Mass weights w_a = m_a / sum(m) for both groups of a Com restraint; mass(i) is the mass of atom i (0-based). */
    static void setUmbrellaComMasses(UmbrellaCV& u, const std::function<double(int)>& mass);
    /** Parse "diff,i,j,k,q0,kappa" | "sum,i,j,k,l,q0,kappa" | "dihedral,i,j,k,l,phi0,kappa" | "com,A,B,q0,kappa"
     *  (atoms 1-based; q0 in A, phi0 in degrees; kappa in kcal/mol/A^2 or kcal/mol/rad^2). For com, A and B are
     *  disjoint atom lists joined by '+', ranges allowed, e.g. "com,1-146,147-173,8.0,2.0": q = distance of the
     *  mass-weighted centres of A and B (Angstrom). */
    static bool parseUmbrellaCV(const std::string& spec, int natoms, UmbrellaCV& out, std::string& error);
    /** W = kappa/2 (q - q0)^2 in Eh (dihedral: q - q0 wrapped to [-pi, pi]); grad = dW/dR in Eh/A.
     *  Optional outputs: cv (A or rad), a1/a2 = d_ij/d_ik (diff), d_ij/d_kl (sum), dphi in rad (a1, dihedral).
     *  Throws std::runtime_error for a dihedral with a (near) linear bond angle (|sin| < 1e-6). */
    static double umbrellaCVEnergy(const UmbrellaCV& u, const Geometry& R, Geometry& grad,
        double* cv = nullptr, double* a1 = nullptr, double* a2 = nullptr);
    /** Signed dihedral phi(i,j,k,l) in rad, IUPAC/Klyne-Prelog sign (trans 180, gauche +-60, cis 0),
     *  same convention as gfnff_geometry.h calculateDihedralAngle; optional dphi/dR rows (4 x 3, 1/A). */
    static double dihedralAngle(const Geometry& R, int i, int j, int k, int l, Eigen::Matrix<double, 4, 3>* dphi = nullptr);
    /** W at the current positions (Eh), 0 when no extra potential is set. */
    double extraPotentialEnergy() const { return m_extra_energy; }
    /** Claude Generated 2026: dW/dR (Eh/Angstrom) of the extra potential, from the same integrator
     *  step as trueGradient(), so trueGradient() - extraPotentialGradient() = d(E + walls)/dR.
     *  Empty (0 rows) when no extra potential is set or it has not been evaluated yet. */
    const Geometry& extraPotentialGradient() const { return m_extra_gradient; }

private:
    std::function<void(void)> ThermostatFunction;
    void PrintStatus() const;

    // Claude Generated 2026: Build path inside snapshots subdirectory
    std::string snapshotPath(const std::string& filename) const {
        if (m_snapshots_dir.empty())
            return outputPath(filename);
        return m_snapshots_dir + "/" + filename;
    }

    // Claude Generated 2026: Build path inside plumed-files subdirectory
    std::string plumedPath(const std::string& filename) const {
        if (m_plumed_dir.empty())
            return outputPath(filename);
        return m_plumed_dir + "/" + filename;
    }

    /* Lets have this for all modules */
    virtual nlohmann::json WriteRestartInformation() override;
    void writeMtdProvenance(); // Claude Generated (Jul 2026): mtd_hills/mtd_coverage CSV + gnuplot scripts

    /* Lets have this for all modules */
    virtual bool LoadRestartInformation() override;

    bool LoadRestartInformation(const json& state);

    virtual StringList MethodName() const override
    {
        return { "MD" };
    }

    /* Lets have all methods read the input/control file */
    virtual void ReadControlFile() override
    {
    }

    /* Read Controller has to be implemented for all */
    virtual void LoadControlJson() override;

    void InitVelocities(double scaling = 1.0);

    /* Claude Generated (Sep 2026): seeds m_rng from m_seed and the current start geometry, so a
     * repeat of the same structure with the same seed is bit-identical while different structures
     * (the walkers of a search) get different velocities on their own. Called once, after the
     * geometry is in place. */
    void seedRandomEngine();

    /* Claude Generated (Nov 2026, F-MD): true when the status line of step m_step is due. print_frequency is a
     * time in fs. Integer frequencies keep the old test int(step*dt) % freq == 0 (with dt < 1 fs two steps share
     * a truncated time and both print, left as is); fractional ones print when floor(step*dt / freq) changes;
     * a value <= 0 prints every step (before: modulus by 0, SIGFPE). */
    bool printDue() const;

    /* Claude Generated (Nov 2026, F-MD): the DOF bookkeeping of InitConstrainedBonds() (RATTLE constraints,
     * COM/rotation removal per the D1/A6b matrix), split off so that a restarted run counts with the same
     * rules as a fresh one. Starts from 3N; reads m_bond_constrained/m_bond_13_constrained as they are. */
    void countDegreesOfFreedom(int total_bonds);

    double FastEnergy();
    double CleanEnergy();

    void PrintMatrix(const double* matrix) const;

    bool WriteGeometry();
    /// Claude Generated (Oct 2025): PBC wrapping. A6b (Nov 2026): a no-op unless m_periodic_energy (cell AND a
    /// method whose energy reads the cell); a translation-invariant energy gains nothing from the wrap.
    void applyPeriodicBoundaryConditions();

    /**
     * @brief Re-enter molecules that left the wall container on the opposite side.
     *
     * Claude Generated (Sep 2026). Active only for wall_potential = pbc; a no-op
     * otherwise. Unlike the harmonic and logfermi walls this exerts NO force and
     * therefore adds no energy: a confining potential has to push a hot atom back,
     * which heats the system (and, at the harmonic default, is too soft to hold it
     * at all), whereas wrapping only relocates it.
     *
     * Whole fragments are moved by one common vector, never single atoms: tearing a
     * molecule across the boundary would stretch its bonds to container size, which
     * the force field would read as a dissociation (and the reactive topology scan
     * would then actually break the bond).
     *
     * A rectangular container wraps per axis, the way a periodic cell does. A sphere
     * cannot tile space, so a fragment leaving at r is placed at the antipodal point
     * the same distance inside the boundary; that is a container rule, not a lattice.
     *
     * Two cases (Nov 2026, WP-PERIODIC-NONBONDED A6):
     * - Box, unit cell set, and a periodic energy (EnergyCalculator::hasPeriodicEnergy(): native
     *   CPU GFN-FF with coulomb_ewald): m_wall_wrap_by_cell, this function does nothing. The wrap
     *   is the cell wrap of applyPeriodicBoundaryConditions() (fragment COM into [0,1) by a
     *   lattice vector), with no clearance test and no reflection: the destination was already
     *   a neighbour through its periodic image. The cell, not the container bounds, defines it.
     * - Every other case (no cell, a sphere, or a method whose energy ignores the cell): the
     *   energy has no minimum image, so a wrapped fragment does not continue its interactions
     *   across the boundary and its destination can be genuinely occupied (measured: a wrap to
     *   0.024 A, NaN one step later). The stopgap stays: a wrap into occupied space
     *   (kWrapClearance) is refused and the fragment reflected elastically. Contained and free of
     *   heating, but not periodic. A warning at verbosity 1 says so once per run.
     */
    void wrapIntoContainer();
    /*! \brief Claude Generated (Sep 2026): run one integration step, with optional step
     *  rejection (adaptive_step). Without it this is a plain call to Integrator(). */
    void IntegratorStep();
#ifdef USE_Plumed
    void performPlumedCalc(); ///< run PLUMED with the force sign it expects (see simplemd.cpp)
#endif
    /*! \brief Claude Generated (Sep 2026): step-rejection tolerance in Hartree, derived from
     *  adaptive_step_tol and the system's thermal energy. */
    double adaptiveStepTolerance() const;
    /*! \brief Claude Generated (Sep 2026): kinetic energy of the hottest atom divided by the
     *  per-atom mean. Dimensionless and nearly size-independent (the maximum of N samples of a
     *  chi-squared grows logarithmically in N), so one threshold covers 3 and 7320 atoms. */
    double hottestAtomRatio() const;
    void Verlet();
    void Rattle();
    void EvaluateBias(bool do_deposit); // Claude Generated (Jul 2026): bias force -> m_bias_force_target
    void ApplyHeldBias();               // apply held + smoothstep-interpolated bias force every step
    bool gapGuardTriggered();           // Milestone 2: walker moved > r_dep since the last force eval

    void Rattle_Constrain_Second(double* coord, double* grad);

    void AdjustRattleTolerance();

    void RemoveRotation();
    void RemoveRotations();

    void EKin();
    void AverageQuantities();

    void Berendson();
    void CSVR();
    void None();
    void Andersen();
    void NoseHover();

    // Claude Generated (2026): runtime temperature control / multi-stage ramp / regions.
    struct RampSegment {
        double target;                     ///< segment target temperature [K]
        enum Mode { Steps, Reach } mode;   ///< Steps: ramp over N steps; Reach: hold until <T> reached
        double value;                      ///< Steps: number of steps; Reach: tolerance [K]
    };
    /// One temperature schedule (global or per region) plus its running position.
    struct RampState {
        bool enabled = false;              ///< schedule active
        bool overridden = false;           ///< a live setTargetTemperature() cancelled it (global only)
        std::vector<RampSegment> schedule;
        int idx = 0;                       ///< active segment
        int seg_start_step = 0;            ///< m_step when the active segment began
        double seg_start_T = 298.15;       ///< setpoint at the start of the active segment
    };
    /// A subset of atoms thermostatted to their own (optionally ramped) target temperature.
    struct ThermalRegion {
        std::string atoms_spec;            ///< selection string (FragString2Indicies grammar)
        std::vector<int> atoms;            ///< resolved 0-based indices (set in prepareRun)
        double T0 = 298.15;                ///< current setpoint (driven by ramp)
        int dof = 0;                       ///< 3 * atoms.size()
        RampState ramp;
    };

    bool ParseSchedule(const std::string& spec, std::vector<RampSegment>& out, const std::string& ctx);  ///< parse 'T:mode:val;...'
    void StepRamp(RampState& rs, double& T0, double measuredT);  ///< advance one schedule by one step
    void UpdateTemperatureRamp();                                ///< drive global + region setpoints (called each step)
    void ParseThermalRegions();                                  ///< read temp_regions specs from the controller
    json BuildEnergyCalculatorConfig() const;                    ///< controller view handed to EnergyCalculator (Claude Generated, Oct 2026)
    static std::string GfnffTopologyMode(const json& ec_config); ///< topology_mode as GFNFF reads it, "constant" if unset
    double ReferenceTemperature() const;                         ///< max of T0, T_init, ramp/region targets (rev dt cap)
    void ApplyRevTimeStepCap();                                  ///< revgfnff react: temperature-dependent time-step cap
    void ParseExternalPotentials();                              ///< read external_potentials from the controller
    void ApplyExternalPotentials();                              ///< add their energy and gradient, and advance the work
    void ResolveThermalRegions();                                ///< resolve atom indices + default complement (needs molecule)
    double RegionTemperature(const std::vector<int>& atoms, int dof) const;  ///< instantaneous T of an atom subset
    void ApplyThermostat();
    /*! \brief Claude Generated (Sep 2026): the thermostat itself; ApplyThermostat() wraps it to
     *  measure the bath work for the step-rejection criterion. */
    void ApplyThermostatImpl();                                      ///< per-region dispatch (or legacy global path)
    void ApplyThermostatRegion(const std::vector<int>& atoms, double T0, int dof, ThermostatType type);

    void InitialiseWalls();

    double ApplySphericLogFermiWalls();
    double ApplyRectLogFermiWalls();

    double ApplySphericHarmonicWalls();

    /** Bias auf den Gyrationsradius; addiert dE/dr auf m_eigen_gradient und gibt E zurueck. */
    double ApplyGyrationBias();
    /** Claude Generated (Sep 2026): target-free, well-tempered 1-D metadynamics on the heavy-atom radius
     *  of gyration -- hills at the Rg values this trajectory (and, seeded by ConfSearch, the search) has
     *  visited, no target value. Adds dE/dr to m_eigen_gradient, returns E. See PARAM rg_flood. */
    double ApplyRgFlood();
    /** Claude Generated (Sep 2026): harmonic distance restraints 1/2 k (d - d0)^2 acting during the
     *  dynamics (json list `distance_restraints`, same form the optimiser reads). Adds dE/dr to
     *  m_eigen_gradient in the convention of the other added terms, returns E. Used by ConfGen's
     *  steered relaxation of a built proposal. */
    double ApplyDistanceRestraints();
    double ApplyRectHarmonicWalls();

    void InitConstrainedBonds();

    std::function<void()> Integrator;
    std::function<double()> Energy;
    std::function<double()> WallPotential;

    std::vector<std::pair<std::pair<int, int>, double>> m_bond_constrained, m_bond_13_constrained;

    // Claude Generated (Dec 2026): held atoms and held bond lengths (docs/HOLD_ATOMS_BONDS.md)
    std::string m_hold_atoms_spec, m_hold_bonds_spec;
    std::vector<int> m_held_atoms_api;                     ///< setHeldAtoms(), 0-based
    std::vector<std::pair<int, int>> m_held_bonds_api;     ///< setHeldBonds(), 0-based
    std::vector<char> m_held;                              ///< per atom, 1 = held (empty = none)
    std::vector<int> m_held_list;                          ///< held atoms, 0-based, sorted
    std::vector<std::pair<int, int>> m_listed_bonds;       ///< held bonds, 0-based, first > second
    // Claude Generated (Dec 2026): state for changeHolds() during a run
    Vector m_free_inv_masses;                              ///< inverse masses before any atom was held
    std::vector<std::pair<std::pair<int, int>, double>> m_topo_bond_12, m_topo_bond_13; ///< -rattle 1/2 list, unfiltered
    bool m_topology_react = false;                         ///< gfnff topology_mode=react (no held bonds)
    double m_hold_change_ekin = 0.0;                       ///< Ekin removed by the last changeHolds()
    /** Remove the relative velocity along every RATTLE constraint (velocity stage only); returns removed Ekin. */
    double projectConstraintVelocities();
    bool isHeld(int i) const { return !m_held.empty() && m_held[i] != 0; }
    bool constraintsActive() const { return m_rattle != 0 || !m_listed_bonds.empty(); }
    /** Resolve hold_atoms/hold_bonds + the API lists; zero the inverse masses of held atoms. False on error. */
    bool resolveHeld();
    /** Drop RATTLE pairs between two held atoms (already fixed), then add the held bonds at their current length. */
    void applyHeldToConstraints();
    /** Rotational modes about the held atom(s) that the potential conserves: 3 (one held atom, 2 if the rest is
     *  collinear with it), 1 (collinear held atoms), 0 otherwise or with a periodic energy. */
    int heldRotationModes() const;
    /** COM/rotation removal with held atoms: subtract the rigid rotation about the held point or axis. */
    void RemoveHeldRotation();
    /** The per-step / initial COM removal, dispatching on remove_com_mode and on held atoms. */
    void removeComMotion();
    /** Zero the gradient rows of held atoms (their force is not used: inverse mass 0). */
    void zeroHeldGradient();
#ifdef USE_Plumed
    plumed m_plumedmain;
    std::vector<double> m_plumed_positions;  // Positions in Bohr for PLUMED
    double m_plumed_box[9] = {};             // Box vectors in Bohr for PLUMED (3x3 row-major)
                                             // NOTE: Currently never populated — PBC/PLUMED periodic box is NOT supported.
                                             // To enable: populate from lattice vectors when PBC is active, then call
                                             // plumed_cmd("setBox", m_plumed_box) during PLUMED initialization.
#endif

    std::string m_snapshots_dir;  // Claude Generated 2026: Snapshots subdirectory inside BMT
    std::string m_plumed_dir;     // Claude Generated 2026: PLUMED output subdirectory inside BMT
    Geometry m_mtd_projection;    // Claude Generated 2026: if non-empty, RMSD-MTD bias is projected perpendicular to this unit direction

    int m_natoms = 0;
    int m_dump = 1;
    double m_T = 0, m_Epot = 0, m_aver_Epot = 0, m_Ekin = 0, m_aver_Ekin = 0, m_Etot = 0, m_aver_Etot = 0, m_aver_dipol_linear = 0;
    double m_rm_COM = 100;
    int m_rm_COM_step = -1;
    int m_hmass = 1;
    double m_single_step = 1;
    double m_dT = 0.5, m_currentStep = 0, m_maxtime = 1000;
    ScalarConstraint m_scalar_constraint;    // optional CV constraint (Claude Generated 2026)
    ExtraPotential m_extra_potential;        // optional extra potential, see setExtraPotential()
    double m_extra_energy = 0.0;             // its value at the current positions [Eh]
    Geometry m_extra_gradient;               // its gradient dW/dR at the current positions [Eh/A]
    void ApplyExtraPotential();              // adds dW/dR to m_eigen_gradient (Claude Generated 2026)
    double m_scalar_target = 0.0, m_scalar_tol = 1e-8;
    int m_scalar_iters = 0;
    int m_spin = 0, m_charge = 0;
    double m_print = 100; ///< print_frequency in fs (F-MD, Nov 2026: was an int, 0.5 became 0 and a divisor -> SIGFPE)
    double m_T0 = 298.15, m_aver_Temp = 0, m_aver_rattle_Temp = 0, m_rmsd = 1.5;
    // Claude Generated (Jun 2026): initial velocity sampling temperature. Set to
    // -1 in the constructor and resolved against m_T0 in performMolecularDynamics
    // so the thermostat target (m_T0) and the MB-sampling temperature can be
    // controlled independently. -1 means "same as target temperature".
    double m_T_init = -1.0;
    double m_x0 = 0, m_y0 = 0, m_z0 = 0;
    double m_Ekin_exchange = 0.0;

    // Claude Generated (Sep 2026): adaptive (step-rejecting) integrator.
    // m_ekin_pre_thermostat is the kinetic energy at the end of the integration step but
    // BEFORE the thermostat touched the velocities - the only kinetic energy for which
    // E_pot + E_kin is a conserved quantity across a single step, independent of the
    // thermostat. See docs/MD_LARGE_SYSTEMS.md.
    double m_ekin_pre_thermostat = 0.0;
    bool m_adaptive_step = false;
    double m_adaptive_step_tol = 1.0;   ///< ceiling, as a fraction of N_dof*kB*T/2
    double m_adaptive_step_factor = 5.0;   ///< threshold = factor * running median drift
    int m_adaptive_history = 64;
    int m_adaptive_warmup = 10;
    double m_thermostat_work = 0.0;      ///< measured bath work, only tracked when adaptive_step is on
    bool m_in_adaptive_substep = false;  ///< a rejected step is currently being redone
    std::deque<double> m_drift_history;  ///< per-step energy change of the accepted steps
    int m_adaptive_substeps = 8;
    int m_adaptive_max_retry = 2;
    int m_adaptive_rejections = 0;      ///< how often a step had to be subdivided
    int m_adaptive_failed = 0;          ///< how often subdivision did not help either
    // Claude Generated (Sep 2026): the LOCAL rejection channel. The global energy criterion
    // above loses contrast with system size, because the legitimate per-step fluctuation is a
    // sum over all modes while a violating step stays on a handful of atoms. Measured on the
    // 7320-atom polymer_2x trajectory: in the frame where the run breaks, 12 atoms hold 99 %
    // of the kinetic energy and the hottest sits at 3733x the per-atom mean, against a steady
    // 15-23x in every healthy frame before it. That ratio is what this channel watches.
    bool m_adaptive_local = true;
    double m_adaptive_hot_factor = 10.0;
    std::deque<double> m_hot_history;   ///< hottest-atom ratio of the accepted steps
    int m_adaptive_local_rejections = 0;  ///< rejections the local channel alone triggered
    std::vector<double>  m_virial, m_gradient_bias, m_scaling_vector_linear, m_scaling_vector_nonlinear, m_rt_geom_1, m_rt_geom_2, m_rt_velo;

    std::vector<Position> m_curr_dipoles;
    std::vector<int> m_atomtype;
    Molecule m_molecule, m_reference, m_target, m_rmsd_mtd_molecule;
    ConfigManager m_config;  // Claude Generated - Modern type-safe parameter access
    bool m_initialised = false, m_restart = false, m_writeUnique = true, m_opt = false, m_rescue = false, m_writeXYZ = true, m_writeinit = false, m_norestart = false;
    bool m_write_csv = true;                 // Claude Generated 2026: enable CSV status output
    std::string m_csv_delimiter = ";";       // Claude Generated 2026: CSV field delimiter
    mutable std::ofstream m_csv_file;        // Claude Generated 2026: CSV status stream (mutable: written from const PrintStatus)
    int m_rmrottrans = 0, m_rattle_maxiter = 100;
    bool m_nocenter = false;
    bool m_COM = false;
    bool m_wall_render = false;
    EnergyCalculator* m_interface = nullptr; // Claude Generated (Dec 2026): an Initialise() that returns early left it uninitialised and ~SimpleMD() deleted garbage
    RMSDTraj* m_unqiue;
    const std::vector<double> m_used_mass;
    std::vector<int> m_rmsd_indicies;
    std::vector<std::vector<int> > m_rmsd_fragments, m_start_fragments;

    Geometry m_eigen_geometry, m_eigen_geometry_old, m_eigen_gradient, m_eigen_gradient_old, m_eigen_velocities;
    Vector m_eigen_masses, m_eigen_inv_masses;

    // Stepwise-API state (Claude Generated 2026)
    Geometry m_gradient_true;            // dE/dR without external force, see trueGradient()
    bool m_gradient_true_valid = false;
    Geometry m_external_forces;          // additive per-atom force contribution, cleared after use
    bool m_external_forces_pending = false;

    // Claude Generated 2026 - Configured external potentials: unlike the injection
    // above they persist, they are described by the controller, and they carry the
    // work they have done. Guarded because a caller changes them mid-run.
    std::vector<curcuma::ExternalPotential> m_external_potentials;
    std::vector<curcuma::ExternalPotential> m_pending_external_potentials;
    bool m_pending_external_potentials_valid = false;
    mutable std::mutex m_external_potential_mutex;
    Geometry m_previous_geometry;        // for the work integral over one step
    double m_external_potential_energy = 0.0;
    bool m_run_prepared = false;         // true after prepareRun(), false after finalizeRun()
    bool m_run_aborted = false;          // mirrors former local `aborted` flag in start()
    bool m_wall_wrap = false;            ///< wall_potential=pbc: wrap instead of push (wrapIntoContainer)
    /// Claude Generated (Nov 2026, A6): wall_potential=pbc in a box with a cell and a periodic energy
    /// (EnergyCalculator::hasPeriodicEnergy()): the wrap is the cell wrap of applyPeriodicBoundaryConditions(),
    /// wrapIntoContainer() does nothing (no clearance test, no reflection).
    bool m_wall_wrap_by_cell = false;
    long m_container_wraps = 0;          ///< A6: fragments wrapped by wrapIntoContainer() (fallback path)
    long m_container_refused = 0;        ///< A6: wraps refused by the clearance test (fallback path)
    long m_container_reflections = 0;    ///< A6: refused wraps answered with an elastic reflection
    long m_cell_wraps = 0;               ///< A6: fragments moved by a lattice vector in applyPeriodicBoundaryConditions()
    /// Claude Generated (Nov 2026, A6b): unit cell set AND EnergyCalculator::hasPeriodicEnergy(), asked once
    /// after setMolecule() (GPU-to-CPU swap done). Gates the cell wrap and the D1 translation-only COM removal
    /// (-3 DOF); false with a cell and a non-periodic method: no cell wrap, vacuum removal (-6 DOF).
    bool m_periodic_energy = false;
    bool m_skewed_cell = false;  ///< Claude Generated (Dec 2026, triclinic stage 5): GFN-FF runs a skewed (non-orthorhombic) cell
    StopReason m_stop_reason = StopReason::Running;  ///< see stopReason()
    std::vector<json> m_run_states;      // rescue states carried across step() calls
    json m_last_dump_state;              // K6 (Oct 2026): state of the last WriteGeometry() dump, -rescue only

    // Claude Generated (Jun 2026): ConfSearch robustness gates (opt-in, default off)
    bool m_topo_check = false;           // abort on fragmentation; also gates bias deposition
    int m_topo_check_interval = 0;       // user value (0 -> resolved to dump in prepareRun)
    int m_topo_check_every = 0;          // resolved interval actually used in step()
    int m_start_fragment_count = 1;      // connected-component count at run start (reference)
    bool m_epot_abort = false;           // abort when running-mean potential climbs too high
    double m_epot_abort_window = 250.0;  // kJ/mol above the starting energy
    double m_epot_ref = 0.0;             // bare potential energy at run start (reference)
    /* Claude Generated (Jul 2026): novelty target. > 0 ends the run once the walker is at least
     * this far (best-fit RMSD, Angstrom) from EVERY structure in the bias pool -- "run until you
     * are somewhere new" instead of "run for N fs". m_bias_min_rmsd is the distance to the closest
     * visited structure, which the RMSD-MTD bias computes for every hill anyway. */
    double m_rmsd_mtd_target = 0.0;
    double m_bias_min_rmsd = std::numeric_limits<double>::infinity();
    bool m_novelty_reached = false;
    /* Claude Generated (Aug 2026): sanity abort on a geometry that has been torn apart. The
     * largest coordinate span of the starting structure is the yardstick; a run whose span grows
     * past factor * that is not sampling anything. Measured on a 107-atom peptide (span 16 A)
     * under an accumulated RMSD-MTD bias of 27-98 Eh: the span reached 1000-9500 A while the run
     * continued to its last step and kept depositing the debris. */
    double m_geometry_abort_factor = 10.0;
    int m_walker_id = -1;                // provenance: which MD run of the phase this is
    double m_start_extent = 0.0;
    int m_deposits_rejected = 0;         // deposits refused because the molecule had fragmented
    bool m_temp_abort = false;           // abort when running-mean temperature runs away from target
    double m_temp_abort_factor = 1.5;    // abort if <T> > factor * T0 (<= 0 disables)
    double m_temp_abort_delta = 300.0;   // abort if <T> > T0 + delta [K] (<= 0 disables)

    // Claude Generated (2026): runtime temperature control + multi-stage ramp + regions.
    // m_T0 is the global thermostat setpoint, read every step by the thermostats. The global
    // ramp (m_global_ramp) drives m_T0 across its segments; a live setTargetTemperature() sets
    // m_global_ramp.overridden, after which it leaves m_T0 alone for the rest of the run.
    // Each ThermalRegion thermostats its own atom subset to its own (optionally ramped) target;
    // atoms in no region (m_default_region_atoms) follow the global setpoint.
    bool m_temp_ramp = false;                       // global ramp enable (PARAM temp_ramp)
    RampState m_global_ramp;                         // global schedule state
    std::vector<ThermalRegion> m_thermal_regions;    // optional per-atom-subset thermostats
    std::vector<int> m_default_region_atoms;         // atoms in no region (complement; resolved in prepareRun)
    int m_default_region_dof = 0;                    // 3 * m_default_region_atoms.size()

    std::vector<Geometry> m_bias_structures;
    std::vector<BiasStructure> m_biased_structures;
    std::vector<BiasThread*> m_bias_threads;
    json m_bias_json;
    CxxThreadPool* m_bias_pool;
    SharedBiasPool* m_shared_pool = nullptr;  // Claude Generated (Apr 2026): shared bias pool for parallel ConfSearch
    RMSDDriver m_shared_pool_driver;  // Claude Generated (Apr 2026): local RMSDDriver for shared pool path
    Molecule m_shared_pool_target;  // Claude Generated (Apr 2026): target molecule for shared pool RMSD
    int m_unix_started = 0, m_prev_index = 0, m_max_rescue = 10, m_current_rescue = 0, m_currentTime = 0, m_max_top_diff = 15, m_step = 0;
    int m_writerestart = -1;
    int m_respa = 1;
    int m_rattle_dynamic_tol_iter = 100;
    double m_pos_conv = 0, m_scale_velo = 1.0, m_coupling = 10;
    // Claude Generated (Sep 2026): m_dt2 is gone. The squared step is derived locally from the
    // unit-converted one in Verlet()/Rattle(), so a stored square cannot drift out of sync with it.
    double m_impuls = 0, m_impuls_scaling = 0.75;
    double m_rattle_tol_12 = 1e-4, m_rattle_tol_13 = 1e-3;
    double m_wall_spheric_radius = 6, m_wall_temp = 298.15, m_wall_beta = 6;
    double m_wall_x_min = 0, m_wall_x_max = 0, m_wall_y_min = 0, m_wall_y_max = 0, m_wall_z_min = 0, m_wall_z_max = 0;
    double m_wall_potential = 0, m_average_wall_potential = 0;
    /// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1): instantaneous pressure from the atomic virial (compute_pressure)
    bool m_compute_pressure = false;
    double m_virial_trace_eh = 0.0;      ///< tr Xi of the last energy call (Eh)
    double m_cell_volume_ang3 = 0.0;     ///< orthorhombic cell volume (A^3), set in Initialise()
    double m_total_mass_amu = 0.0;       ///< sum of the atom masses (amu), set in Initialise()
    double m_pressure_bar = 0.0, m_aver_pressure_bar = 0.0;
    double m_density_gcm3 = 0.0;
    /// Read tr Xi from the GFN-FF instance after an energy call; throws when no virial was produced (GPU path).
    void readVirial();
    /// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N2): isotropic barostat (Berendsen / stochastic cell rescaling)
    enum class BarostatType { None, Berendsen, CRescale };
    BarostatType m_barostat_type = BarostatType::None;
    std::string m_barostat = "none";
    double m_pressure0_bar = 1.01325;    ///< target pressure (bar)
    double m_tau_p = 1000.0;             ///< coupling time (fs)
    double m_compressibility = 4.5e-5;   ///< isothermal compressibility (1/bar)
    int m_pcoupl_interval = 10;          ///< the barostat acts every N steps with the time step N dt
    long m_pcoupl_calls = 0;             ///< steps counted towards the interval (restart-persistent)
    long m_pcoupl_events = 0;            ///< cell changes applied
    double m_last_cell_scale = 1.0;      ///< mu of the last cell change
    double m_cell_edge_ang = 0.0;        ///< shortest cell edge (A), status line
    std::normal_distribution<double> m_baro_norm{ 0.0, 1.0 };  ///< crescale noise, drawn from m_rng (seeded, reproducible)
    /// One pressure-coupling step at the end of an MD step: scales cell and positions (crescale: velocities too) and
    /// updates the energy calculator; false when the cell shrank below the cutoff limit (restart written, run aborted).
    bool applyBarostat();
    /// Checks of the barostat set-up after setMolecule(); false with the error printed.
    bool setupBarostat();
    /// Comment line of a trajectory frame with the cell (`unitcell a b c 90.0 90.0 90.0`) when a barostat runs.
    std::string trajectoryComment() const;
    // Claude Generated (Sep 2026): Gyrationsradius-Bias, siehe ApplyGyrationBias()
    bool m_gyration_bias = false, m_gyration_one_sided = true, m_gyration_heavy_only = true;
    double m_gyration_target = -1.0, m_gyration_force = 0.1, m_gyration_potential = 0.0;
    std::vector<int> m_gyration_indices;
    double m_gyration_current = 0.0;
    // Claude Generated (Sep 2026): Rg flooding, see ApplyRgFlood() and PARAM rg_flood
    bool m_rg_flood = false, m_rg_flood_armed = false;
    double m_rg_flood_sigma = -1.0, m_rg_flood_sigma_eff = 0.15, m_rg_flood_w0 = -1.0, m_rg_flood_w0_eff = 0.0;
    double m_rg_flood_dt = 2000.0, m_rg_flood_wall = -1.0, m_rg_flood_wall_force = 0.05, m_rg_flood_warmup_fs = 300.0;
    double m_rg_flood_potential = 0.0, m_rg_seen_min = 1e9, m_rg_seen_max = 0.0;
    int m_rg_flood_last_deposit_step = -1, m_rg_flood_deposits = 0;
    std::vector<int> m_rg_indices;                       ///< heavy atoms the CV is computed over
    std::vector<double> m_rg_hill_pos, m_rg_hill_w;       ///< deposited hills: centre (A) and height (Eh)
    std::vector<double> m_rg_seed_hills, m_rg_warmup;    ///< hills handed in by the caller; Rg samples of the warm-up
    // Claude Generated (Sep 2026): distance restraints during MD, see ApplyDistanceRestraints()
    struct MDDistanceRestraint { int i = -1, j = -1; double target = 0.0, force = 1.0; };
    std::vector<MDDistanceRestraint> m_distance_restraints;
    double m_restraint_potential = 0.0;
    double m_virial_correction = 0, m_average_virial_correction = 0;
    double m_deltaT = 0;
    double m_k_rmsd = 0.01;
    double m_alpha_rmsd = 10;
    double m_bias_energy = 1e8;
    double m_rmsd_rmsd = 1;
    double m_rmsd_econv = 1e8;
    double m_rmsd_DT = 2000; // well-tempered bias temperature Delta_T (K), used only when wtmtd=true
    double m_rattle_max = 10;
    double m_rattle_min = 1e-4;
    int m_max_rmsd_N = -1;
    int m_rmsd_mtd_max_height = 0;       // Claude Generated (Jun 2026): cap on counter used in W_i (0 = unbounded)
    bool m_freeze_inherited = false;     // Claude Generated (Jun 2026): freeze heights of structures inherited at run start
    std::unordered_map<int, double> m_frozen_height; // index -> frozen counter for inherited bias structures
    // Claude Generated (Jul 2026): RMSD-MTD Gaussian-cutoff screen. Skip a bias hill before its
    // Kabsch/gradient when a rigorous, rotation/translation-invariant RMSD lower bound (principal
    // radii of gyration of the RMSD subset; Mirsky's inequality) proves its Gaussian is negligible.
    bool m_rmsd_mtd_screen = true;
    double m_rmsd_mtd_cutoff_tol = 1.0e-8;   // Gaussian value below which a hill is treated as zero
    double m_rmsd_mtd_screen_margin = 0.0;   // extra safety radius added to the cutoff (RMSD length units)
    // Per-walker lazy descriptor cache, keyed by BiasStructure::index (stable within one MD run:
    // deposits only append; pruning re-indexes only between runs -> invalidated at Initialise()).
    std::vector<Eigen::Vector3d> m_hill_sigma;   // principal radii of gyration (sorted desc) of the subset
    std::vector<Geometry> m_hill_centered;       // geometric-centered RMSD-subset coordinates
    std::vector<char> m_hill_desc_ok;            // filled flag per hill index
    // Claude Generated (Jul 2026): strided scheme (replaces counter/econv). docs/RMSD_MTD_TEXTBOOK.md.
    std::string m_rmsd_mtd_scheme = "strided";
    double m_r_dep = -1.0;                // hill spacing (Angstrom); <0 -> auto FWHM(alpha)
    double m_vmin = 0.0;                  // deposition floor k*exp(-alpha*r_dep^2)
    double m_transition_fraction = 1.0;   // Milestone 2 force-ramp length (fraction of stride)
    int m_deposit_stride_steps = 1;       // deposit_stride_fs / time_step, >= 1
    int m_last_deposit_eval_step = -1;    // last step the deposition/counter test ran
    bool m_gap_guard = true;              // Milestone 2 displacement trigger
    bool m_rmsd_mtd_diag = true;          // write provenance CSV + gnuplot
    // Held-force buffers: bias-force CONTRIBUTION only (natoms x 3), not serialized. M1 uses weight 1.
    Geometry m_bias_force_old, m_bias_force_target;
    double m_bias_energy_target = 0.0;    // exact V(x) at the last evaluation
    int m_bias_ramp_start_step = -1;      // step of the last F_target recompute
    Geometry m_last_eval_subset;          // RMSD-subset geometry at the last force eval (gap guard)
    RMSDDriver m_gap_driver;              // Milestone 2 gap guard: one Kabsch/step to the last-eval geom
    Molecule m_gap_ref, m_gap_tgt;
    // Claude Generated (Jul 2026): provenance log, one record per deposited hill (writeMtdProvenance).
    struct MtdDepositRecord {
        int index = 0;
        double step = 0, time_fs = 0, energy = 0, rmsd_ref = 0;
        char trigger = 'B'; // 'I' initial, 'B' bias<V_min, 'D' displacement (Milestone 2)
        int cycle = 0;
        bool persistent = false;
    };
    std::vector<MtdDepositRecord> m_mtd_deposits;
    int m_mtd_steps = 10;
    int m_rattle = 0;
    int m_colvar_incr = 0;
    int m_threads = 0;
    int m_bias_structure_count = 0;
    int m_rmsd_fragment_count = 0;
    int m_wall_type = 0;
    int m_rattle_counter = 0;
    // RATTLE diagnostics: accumulated stats per print interval
    int m_rattle_iters_step1 = 0;    // iterations used in 1st step (position constraints)
    int m_rattle_iters_step2 = 0;    // iterations used in 2nd step (velocity constraints)
    int m_rattle_max_err_count = 0;  // how many steps hit max iterations
    double m_rattle_max_err_12 = 0;  // worst 1-2 constraint error this interval
    double m_rattle_max_err_13 = 0;  // worst 1-3 constraint error this interval
    int m_rattle_constrained_atoms = 0; // atoms involved in constraints
    int m_rattle_crossing_bonds = 0; // M1: input bonds across a cell face, not constrained
    std::vector<double> m_collected_dipole;
    Matrix m_topo_initial;
    std::vector<Molecule*> m_unique_structures;
    std::string m_method = "UFF", m_initfile = "none", m_thermostat = "csvr", m_plumed, m_rmsd_ref_file, m_rmsd_atoms = "-1", m_scaling_json = "none";
    bool m_unstable = false;
    bool m_dipole = false;
    bool m_clean_energy = false;
    bool m_mtd = false;
    bool m_no_plumed_redirect = false;  // Claude Generated 2026: Disable automatic PLUMED output routing
    bool m_eval_mtd = true;
    bool m_rmsd_mtd = false;
    bool m_wtmtd = false;
    bool m_rmsd_fix_structure = false;
    bool m_rattle_dynamic_tol = false;
    bool m_nocolvarfile = false;
    bool m_nohillsfile = false;
    bool m_rattle_12 = false;
    bool m_rattle_13 = false;

    // Claude Generated 2026: umbrella restraint on a distance difference (umbrella_q)
    std::string m_umbrella_q_spec;
    UmbrellaQ m_umbrella_q;
    bool m_umbrella_q_on = false;
    int m_umbrella_q_frequency = 20;
    std::ofstream m_umbrella_q_file;
    void WriteUmbrellaQ(int step, double time_fs);
    // Claude Generated 2026: general umbrella restraint (umbrella_cv: diff | sum | dihedral)
    std::string m_umbrella_cv_spec;
    UmbrellaCV m_umbrella_cv;
    bool m_umbrella_cv_on = false;
    int m_umbrella_cv_frequency = 20;
    std::ofstream m_umbrella_cv_file;
    void WriteUmbrellaCV(int step, double time_fs);

    // WP-S2 (May 2026): per-step diagnostics JSONL dump
    bool m_md_diagnostics = false;
    std::unique_ptr<MDDiagnosticsWriter> m_diag_writer;

    // Claude Generated (Oct 2026): hydrogen-bond log (hb_log_frequency > 0 only)
    int m_hb_log_frequency = 0;
    double m_hb_log_limit_kj = 0.0;
    std::vector<int> m_hb_log_a, m_hb_log_b;
    std::ofstream m_hb_log_file;
    GFNFF* m_hb_log_gfnff = nullptr;
    bool m_hb_log_warned_empty = false;
    void SetupHydrogenBondLog();
    void LogHydrogenBonds();

    // WP-P1 (May 2026): per-phase wall-clock breakdown for diagnostics
    bool m_md_diagnostics_timing = false;
    double m_last_ff_ms = 0.0;     ///< wall-clock of last m_interface->CalculateEnergy()

    // Claude Generated (Sep 2026, rev-gfnff WP0c): react-topology events. The GFN-FF
    // instance records every bond change (formed/broken pairs + dE_jump) in its event
    // list; SimpleMD drains that list after every energy call and reports it at the
    // run's own verbosity and in Results(). The calculator's own REACT log lines are
    // muted inside an MD run (the energy calls run below the calculator's verbosity),
    // so without this hook a CLI run could not see its reaction events at all.
    void flushReactEvents();
    long m_react_formed = 0;                ///< bond formations since the run started
    long m_react_broken = 0;                ///< bond breaks (incl. exchange resolutions)
    long m_react_rebuilds = 0;              ///< topology rebuild events
    std::vector<double> m_react_dejump_kj;  ///< dE_jump of every rebuild, kJ/mol
    long m_react_dejump_unavailable = 0; ///< rebuilds whose dE_jump could not be measured (no previous-step state)
    /// Claude Generated (Dec 4, 2026): EEQSolver reject counters at prepareRun(); the MD end line prints the difference
    long long m_eeq_p2_implausible0 = 0, m_eeq_p2_ratio0 = 0;
    void reportEEQPhase2Rejections() const;
    double m_last_hbxb_ms = 0.0;   ///< placeholder; HBXB-update lives inside Calculation() and is hard to isolate
    double m_last_integrator_ms = 0.0;  ///< wall-clock of last Integrator() call in step()

    /* M1 (Nov 2026, Claude Generated): per-step phase profile of SimpleMD::step(), switched on by the
     * environment variable CURCUMA_MD_STEPPHASE=1 (read once in Initialise()); one "MDPHASE" line per step
     * on stderr, ms per item. Off: one bool test per item, no clock read. Never changes a number. */
    bool m_stepphase = false;
    struct StepPhaseTimes {
        double com = 0, kick1 = 0, geom = 0, energy = 0, grad = 0, bias = 0, kick2 = 0, thermo = 0,
               wrap = 0, frag = 0, container = 0, after = 0, total = 0;
    } m_phase;
    std::chrono::steady_clock::time_point m_phase_mark;
    /// Adds the wall time since the last mark to \p slot and sets a new mark (no-op unless m_stepphase).
    void phaseLap(double& slot)
    {
        if (!m_stepphase)
            return;
        const auto now = std::chrono::steady_clock::now();
        slot += std::chrono::duration<double, std::milli>(now - m_phase_mark).count();
        m_phase_mark = now;
    }

    int m_mtd_dT = -1;
    double m_rev_dt_requested = 0.0; ///< revgfnff: the time step the user asked for when it was capped (0 = not capped)
    double m_rev_dt_Tref = 0.0;      ///< revgfnff react: reference temperature (K) that selected the cap
    int m_seed = -1;
    /// Claude Generated (Nov 2026, F-MD): -seed was given by the caller (controller simplemd/global/flat key);
    /// then it wins over the seed stored in a restart file. Set in the constructor.
    bool m_seed_user_set = false;
    /* Claude Generated (Sep 2026): THE random source of this MD instance. Before, every
     * stochastic site held its own function-local `static` engine: InitVelocities and Andersen
     * used a default-constructed (i.e. fixed-seed) engine, CSVR a random_device-seeded one, and
     * none of them ever saw m_seed. Consequences measured: `-seed` was read, logged and ignored,
     * and two processes with identical input produced BIT-IDENTICAL trajectories (12 runs with
     * seeds 1..8 agreed to 0.00e+00 in every coordinate), so an MD could not be repeated with a
     * different realisation. Being function-local statics they were also shared across all
     * SimpleMD instances of a process, which is where the per-walker variation in ConfSearch
     * accidentally came from. Seeded in seedRandomEngine() from m_seed AND the start geometry:
     * same structure + same seed = same trajectory (reproducible), different structures =
     * different velocities without any extra bookkeeping (the search's diversity comes from the
     * structures, not from the velocity draw). */
    std::mt19937 m_rng;
    /// Claude Generated (Oct 31, 2026): CSVR distributions per instance (were function-local statics shared by
    /// all instances: normal_distribution caches its second value, so concurrent MD runs consumed a common
    /// state and same-seed runs diverged). Same member names as on feature/nebmd-path-sampling.
    std::normal_distribution<double> m_csvr_norm{ 0.0, 1.0 };
    std::chi_squared_distribution<float> m_csvr_chi{ 1.0f };
    int m_csvr_last_dof = -1;
    int m_time_step = 0;
    int m_dof = 0;
    int m_mtd_time = 0, m_loop_time = 0;
    // Claude Generated (Jul 2026): RMSD-MTD screen accounting (Kabsch fits done vs skipped over the run).
    long long m_bias_hills_evaluated = 0, m_bias_hills_screened = 0;

    std::vector<double> m_zeta; // Thermostatische Variablen
    std::vector<double> m_xi; // Zeitderivate von zeta
    std::vector<double> m_Q; // Trägheiten der Thermostatkette
    double m_eta; // Variable zur Speicherung der Thermostatenergie

    int m_chain_length = 3; // Länge der Thermostatkette

    double m_andersen = 0.01;

    std::vector<std::pair<double, double>> m_rattle_tol_temp;

    // Claude Generated: Wall configuration and statistics tracking
    bool m_wall_auto_configured = false;
    std::string m_wall_geometry = "none";
    std::string m_wall_potential_type = "harmonic";
    int m_wall_violation_count = 0;
    int m_wall_violation_last_reported = 0;
    double m_molecular_density = 0.0; // molecules/Å³

    // Claude Generated (Oct 2025): Coarse Graining system detection and optimization
    bool m_is_cg_system = false;           // True if molecule contains CG_ELEMENT (226)
    bool m_has_pbc = false;                // True if periodic boundary conditions active
    int m_cg_atom_count = 0;               // Number of CG atoms in system
    double m_cg_timestep_factor = 1.0;     // Timestep scaling for CG systems (10x for pure CG)

    // Claude Generated (Nov 2025): Orientational dynamics infrastructure (Phase 5 - prepared for Phase 6 ellipsoids)
    bool m_cg_enable_rotation = false;           // Future: enable orientational dynamics for ellipsoids
    std::vector<Eigen::Vector3d> m_cg_orientations;  // Future: orientation vectors (quaternions in Phase 6)
    std::vector<Eigen::Vector3d> m_cg_angular_velocities;  // Future: angular velocities
    bool m_cg_write_vtf = true;                   // Write VTF trajectory for CG systems

    // vvvvvvvvvvvv PARAMETER DEFINITION BLOCK vvvvvvvvvvvv
    // Claude Generated - Parameter Registry Integration (October 2025)
    BEGIN_PARAMETER_DEFINITION(simplemd)
    MODULE_INFO("Molecular dynamics: integrator, thermostat, constraints, walls and bias potentials.", "Dynamics", {"md"})

    // --- Basic Simulation Parameters ---
    // master's texts and its gfnff default, this branch's tier/unit/bound
    // annotations. The default matters: master moved every capability to gfnff.
    PARAM(method, String, "gfnff", "Energy calculation method. Default gfnff: the fast choice for MD and conformer sampling. gfn2 is the more accurate one (semi-empirical QM, ~100x slower); uff/qmdff remain available.", "Basic", {},
        "tier=primary")
    PARAM(temperature, Double, 298.15, "Target temperature in Kelvin.", "Basic", {"T"},
        "tier=primary; unit=K; min=0")
    PARAM(initial_temperature, Double, -1.0, "Initial temperature for velocity sampling (K). -1: same as 'temperature'. Use this to anneal into the target or to start cold/warm; the thermostat still drives toward 'temperature'. Ignored on restart (velocities come from the restart file).", "Basic", {"T_init", "T0", "initT"},
        "unit=K")
    PARAM(time_step, Double, 1.0, "Integration time step in femtoseconds.", "Basic", {"dt"},
        "tier=primary; unit=fs; min=0")
    PARAM(rev_dt_cap, Double, 0.125, "Largest time step (fs) for -method revgfnff with -gfnff.topology_mode react when the reference temperature (max of temperature, initial_temperature, every temp_schedule target and every temp_regions temperature/target) is at most rev_dt_cap_hot_threshold; larger requested steps are clamped with a warning. topology_mode constant (the revgfnff default) is not capped. 0 disables the cap (also the hot cap). Measured (dtcap, Oct 2026, n=3-6, <= 24 atoms): 0.125 fs holds the NVE drift criterion up to 1000 K; 0.25 fs fails in every cell with topology events. docs/REV_GFNFF_STAGE1.md", "Basic", {})
    PARAM(rev_dt_cap_hot, Double, 0.03125, "Largest time step (fs) for -method revgfnff react MD when the reference temperature exceeds rev_dt_cap_hot_threshold (measured: 0.03125 fs is the first step meeting the drift criterion for meoh2 at 2000 K NVE; events at higher temperature may need smaller steps). 0 removes the cap above the threshold only; rev_dt_cap 0 removes both.", "Basic", {})
    PARAM(rev_dt_cap_hot_threshold, Double, 1000.0, "Reference temperature (K) above which rev_dt_cap_hot replaces rev_dt_cap for -method revgfnff react MD. The reference temperature is the maximum of temperature, initial_temperature, every temp_schedule target and every temp_regions temperature/target.", "Basic", {})
    PARAM(max_time, Double, 1000.0, "Maximum simulation time in femtoseconds.", "Basic", {"MaxTime"},
        "tier=primary; unit=fs; min=0")
    PARAM(charge, Int, 0, "Total charge of the system.", "Basic", {},
        "tier=primary")
    PARAM(spin, Int, 0, "Number of unpaired electrons (multiplicity - 1): 0 closed shell, 1 doublet, 2 triplet.", "Basic", {"Spin"},
        "tier=primary")
    PARAM(seed, Int, -1, "Random seed (-1: time in seconds, 0: from atom count and T0). The generator is seeded from the seed and the start geometry. After a restart (-restart_file or curcuma_restart*.json) an explicit -seed wins over the seed stored in the file; without -seed the stored one is used (docs/WP-PERIODIC-NONBONDED.md F-MD).", "Basic", {})
    PARAM(threads, Int, 1, "Number of parallel threads.", "Basic", {},
        "min=1")

    // --- Thermostat ---
    PARAM(thermostat, String, "csvr", "Thermostat type.", "Thermostat", {},
        "tier=primary; enum=csvr|berendsen|andersen|nosehover|none")
    PARAM(coupling, Double, 10.0, "Thermostat coupling time in fs.", "Thermostat", {},
        "unit=fs; min=0")
    PARAM(andersen_probability, Double, 0.001, "Andersen thermostat collision probability.", "Thermostat", {},
        "min=0; max=1")
    PARAM(chain_length, Int, 3, "Chain length for Nose-Hoover thermostat.", "Thermostat", {"chainlength"},
        "min=1")

    // --- System Control ---
    PARAM(remove_com_motion, Double, 100.0, "Remove translation/rotation every N fs.", "System", {"rm_COM"},
        "unit=fs")
    PARAM(remove_com_mode, Int, 1, "Removal mode (0:none, 1:trans only, 2:rot only, 3:both). Rotation removal is opt-in (use 2 or 3).", "System", {"rmrottrans"})
    PARAM(no_center, Bool, false, "Disable centering of the molecule at the origin.", "System", {"nocenter"})
    PARAM(use_com, Bool, false, "Use center of mass (otherwise geometric center).", "System", {"COM"})
    PARAM(hydrogen_mass, Int, 1, "Hydrogen mass scaling factor for HMR.", "System", {"hmass"},
        "min=1")

    // --- Adaptive step (Claude Generated, Sep 2026) ---
    PARAM(adaptive_step, Bool, false, "Repeat an integration step with a subdivided time step when it violates energy conservation. Standard step rejection: neither a constraint nor a mass modification, the trajectory stays the same physics. Off by default.", "Algorithm", {})
    PARAM(adaptive_step_factor, Double, 5.0, "Reject a step whose energy change exceeds this multiple of the running median of the accepted steps. Self-calibrating: measured over 3 to 1410 atoms, a healthy step stays below 3.4x the median while a destructive one is ~2000x it. 5 is the smallest value that rejects NOTHING on any healthy system measured; lower it (2 is the measured sweet spot) for a system that still gains energy, at the price of rejecting healthy steps too.", "Algorithm", {})
    PARAM(adaptive_step_tol, Double, 1.0, "Ceiling for the rejection threshold, as a fraction of the thermal energy N_dof*kB*T/2. Also used before enough steps have been accepted to form the running median. The healthy maximum measured is 0.65 of it, destructive steps reach 123.", "Algorithm", {})
    PARAM(adaptive_step_history, Int, 64, "Number of accepted steps the running median is taken over.", "Algorithm", {})
    PARAM(adaptive_step_warmup, Int, 10, "Accepted steps required before the running median replaces the thermal ceiling.", "Algorithm", {})
    PARAM(adaptive_step_substeps, Int, 8, "Number of substeps a rejected step is redone with.", "Algorithm", {})
    PARAM(adaptive_step_max_retry, Int, 2, "How often a step may be subdivided again when the redone step still violates the tolerance (substeps multiply each time).", "Algorithm", {})
    PARAM(adaptive_step_local, Bool, true, "In addition to the total-energy criterion, reject a step in which one atom becomes far hotter than the rest. The global criterion loses contrast with system size; this one does not, because a violating step stays local. Only has an effect while adaptive_step is on.", "Algorithm", {})
    PARAM(adaptive_step_hot_factor, Double, 10.0, "Reject a step whose hottest atom exceeds this multiple of the running median of that same ratio. Measured on polymer_2x (7320 atoms): healthy steps sit at 15-23x the per-atom mean and hold that value steadily, the breaking step reaches 3733x - so the separation is about two orders of magnitude and 10 is far from both ends.", "Algorithm", {})
    PARAM(initial_velocity_scale, Double, 1.0, "Initial velocity scaling factor.", "System", {"velo"})

    // --- Output & Restart ---
    PARAM(dump_frequency, Int, 50, "Save coordinates every N steps.", "Output", {"dump"})
    PARAM(print_frequency, Double, 1000.0, "Print the status line every N fs of simulated time (not steps; fractional values such as 0.5 are allowed). At most one line per step; with dt < 1 fs and an integer value every step whose truncated time is a multiple prints (dt 0.5: two rows per grid time). A value <= 0 prints every step.", "Output", {"print"})
    PARAM(write_xyz, Bool, true, "Write trajectory to XYZ file.", "Output", {"writeXYZ"})
    PARAM(write_initial_state, Bool, false, "Write initial conditions to a .init.json file.", "Output", {"writeinit"})
    PARAM(restart_file, String, "none", "Restart file to load initial state from.", "Restart", {"initfile"})
    PARAM(write_restart_frequency, Int, 1000, "Write restart file every N steps.", "Restart", {"writerestart"})
    PARAM(no_restart, Bool, false, "Disable automatic loading from restart files.", "Restart", {"norestart"})
    PARAM(compute_pressure, Bool, false, "With a unit cell and the periodic GFN-FF energy (coulomb_ewald; CPU, or CUDA with -gfnff.gpu_periodic true since Nov 16, 2026): compute the atomic virial Xi = -dE/d(strain) with every step and print the instantaneous pressure P = (2 Ekin + tr Xi)/(3 V) in bar, the cell volume (A^3) and the mass density (g/cm^3) as extra columns. No effect without a cell. Refused with RATTLE (constraint virial not implemented), with a GPU-evaluated energy, the ensemble charge model or an implicit solvent. See docs/WP-PERIODIC-NONBONDED.md N1.", "Output", {})

    // --- Barostat (Claude Generated, Nov 2026, WP-PERIODIC-NONBONDED N2) ---
    PARAM(barostat, String, "none", "Isotropic barostat for a unit cell with the periodic CPU GFN-FF energy (method gfnff, coulomb_ewald): none | berendsen (Berendsen et al. 1984: weak coupling, mu^3 = 1 - (N dt/tau_p) beta (P0 - P), suppresses the volume fluctuations) | crescale (stochastic cell rescaling, Bernetti and Bussi 2020: Berendsen drift plus the noise sqrt(2 kB T beta N dt/(V tau_p)) dW on ln V, samples the NPT volume distribution; meant for use with a thermostat). Every pcoupl_interval steps the cell and all atom positions are scaled by mu (crescale also the velocities by 1/mu), using the full instantaneous pressure P = (2 Ekin + tr Xi)/(3 V) of that step (compute_pressure is switched on). The evaluation radii of the force field are frozen at absolute values when the run starts (D4 radius chosen so that the density may rise by 15 percent); when the cell shrinks below one of them the run stops with a restart file of the last valid state. Refused with RATTLE, cleanenergy, a GPU energy other than the GFN-FF CUDA/ROCm hybrid (-gfnff.gpu_periodic true, coulomb_ewald; it carries the virial and the cell update) and native gfn1/gfn2, walls, a non-periodic energy or without a cell. Skewed (triclinic) GFN-FF cells are scaled isotropically as well (shape and the reduction of the cell kept; the limit is the smallest perpendicular width w_min); anisotropic or shape-changing coupling is not implemented and refused; revgfnff and the rev-gfnff extensions refuse a skewed cell. Pressure, volume, density and cell edge are printed, the restart file carries cell and barostat state, the trajectory comment line carries `unitcell a b c alpha beta gamma` of the current cell. See docs/NPT.md.", "Barostat", {})
    PARAM(pressure, Double, 1.01325, "Target pressure of the barostat in bar (1 atm = 1.01325 bar).", "Barostat", {},
        "unit=bar")
    PARAM(tau_p, Double, 1000.0, "Pressure coupling time constant in fs: the relaxation time of the volume (Berendsen) or of the cell-rescaling process (crescale).", "Barostat", {},
        "unit=fs; min=0")
    PARAM(compressibility, Double, 4.5e-5, "Isothermal compressibility beta used by the barostat, in 1/bar (liquid water at 300 K: 4.5e-5; it sets the strength of the coupling, not the result).", "Barostat", {},
        "unit=1/bar; min=0")
    PARAM(pcoupl_interval, Int, 10, "Apply the barostat every N MD steps; the coupling time step is N x dt (the pair lists and HB/XB lists of the force field are rebuilt at every cell change).", "Barostat", {},
        "min=1")

    // --- RATTLE Constraints ---
    PARAM(rattle, Int, 0, "RATTLE constraint algorithm (0:off, 1:on, 2:H-only). Not available with gfnff topology_mode=react (constraints are frozen at initialisation).", "RATTLE", {})
    PARAM(rattle_12, Bool, true, "Constrain 1-2 bond distances.", "RATTLE", {})
    PARAM(rattle_13, Bool, false, "Constrain 1-3 distances (angles).", "RATTLE", {})
    PARAM(rattle_tol_12, Double, 1e-4, "Tolerance for 1-2 constraints (squared Bohr).", "RATTLE", {})
    PARAM(rattle_tol_13, Double, 1e-3, "Tolerance for 1-3 constraints (squared Bohr).", "RATTLE", {})
    PARAM(rattle_max_iterations, Int, 100, "Maximum RATTLE iterations.", "RATTLE", {"rattle_maxiter"})
    // Claude Generated (Dec 2026): held atoms and held bond lengths, docs/HOLD_ATOMS_BONDS.md
    PARAM(hold_atoms, String, "", "Atoms that keep their position for the whole run (zero force, zero velocity, infinite mass), 1-based: 'none', 'heavy', 'hydrogens' or a selection like '1:4,7,F2' (same grammar as -opt -hold_atoms). Held atoms are excluded from the thermostat and from the kinetic energy; the degrees of freedom drop by 3 per held atom. With held atoms the COM/rotation removal only removes the rotation about the held atom (one held atom) or the held axis (collinear held atoms), nothing for three or more non-collinear ones. Not with a barostat.", "Hold", {})
    PARAM(hold_bonds, String, "", "Atom pairs whose distance RATTLE keeps at its start value, 1-based 'i-j,k-l' (e.g. '1-2,5-9'). An exact holonomic constraint (tolerance rattle_tol_12 on d^2), one DOF per pair, works with -rattle 0 (only these pairs) or added to the -rattle 1/2 list, and with held atoms. Not with gfnff topology_mode=react.", "Hold", {})

    // --- Wall Potentials ---
    PARAM(wall_type, String, "none", "Wall type: none|spheric|rect.", "Walls", {"wall"},
        "enum=none|spheric|rect")
    PARAM(wall_potential, String, "harmonic", "Wall behaviour: logfermi|harmonic push escaping atoms back (and do work on them); pbc exerts no force and instead moves a whole molecule that left the container back in on the opposite side. Without a periodic energy pbc is a container, not a periodic cell: interactions are not continued across the boundary and a molecule whose destination is occupied is reflected instead. With a unit cell, a box and native CPU GFN-FF (coulomb_ewald) the energy is periodic and pbc is the plain cell wrap (no clearance test, no reflection; the cell, not the wall bounds, defines it). See docs/WP-PERIODIC-NONBONDED.md A6.", "Walls", {},
        "enum=logfermi|harmonic|pbc; requires=wall_type!=none")
    PARAM(wall_radius, Double, 0.0, "Radius for spherical wall (Angstrom). Auto-sized if 0.", "Walls", {"wall_spheric_radius"},
        "unit=A; min=0; requires=wall_type=spheric")
    PARAM(wall_temp, Double, 298.15, "Wall temperature/strength in K.", "Walls", {},
        "unit=K; min=0; requires=wall_type!=none")
    PARAM(wall_beta, Double, 6.0, "Steepness parameter for wall potential.", "Walls", {},
        "min=0; requires=wall_type!=none")
    PARAM(wall_x_min, Double, 0.0, "Min x-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")
    PARAM(wall_x_max, Double, 0.0, "Max x-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")
    PARAM(wall_y_min, Double, 0.0, "Min y-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")
    PARAM(wall_y_max, Double, 0.0, "Max y-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")
    PARAM(wall_z_min, Double, 0.0, "Min z-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")
    PARAM(wall_z_max, Double, 0.0, "Max z-boundary for rectangular wall (Angstrom).", "Walls", {},
        "unit=A; requires=wall_type=rect")

    // --- Metadynamics (PLUMED) ---
    PARAM(mtd, Bool, false, "Enable PLUMED metadynamics.", "Metadynamics", {})
    PARAM(plumed_file, String, "plumed.dat", "PLUMED input file.", "Metadynamics", {"plumed"})
    PARAM(no_plumed_redirect, Bool, false, "Disable automatic routing of PLUMED output files into BMT/plumed-files subdirectory. When false (default), FILE= paths in plumed.dat are rewritten to point into BMT/plumed-files/.", "Metadynamics", {})

    // --- RMSD-based Metadynamics (Internal) ---
    PARAM(rmsd_mtd, Bool, false, "Enable internal RMSD-based metadynamics.", "RMSD-MTD", {})
    PARAM(rmsd_mtd_k, Double, 0.01, "Hill-height constant: bias height W_i = k * counter_i (Eh). The force is the exact gradient of the bias, so k is ~100x smaller than the pre-2026 value.", "RMSD-MTD", {"k_rmsd"},
        "requires=rmsd_mtd")
    PARAM(gyration_bias, Bool, false, "Add a bias on the RADIUS OF GYRATION to the dynamics: E = 1/2 * k * (Rg - Rg0)^2, with the analytic gradient. A second collective variable next to the RMSD bias, and it addresses a gap that variable cannot: the RMSD bias drives AWAY from visited structures but has no preference in compactness, so a search can sit in an extended family indefinitely. Measured on a 107-atom peptide: the deep basin sits at Rg = 4.076 A; of a run that found it, 38 of 2210 structures lie below 4.20, and of a run that did not, 0 of 1513 -- the compact corner was simply never entered. Imposing the same compaction as a STATIC restraint in an optimisation was tried and does not work (0 of 45 restrained builds survive the clash gate: a harmonic restraint between two distant atoms satisfies its distance along the shortest path, which runs through the molecule). During dynamics the molecule folds along a physical trajectory instead, which is why this belongs here and not in the proposal generator. Off by default -- new term, measure before trusting.", "Bias", {})
    PARAM(gyration_target, Double, -1.0, "Target radius of gyration Rg0 in Angstrom for -gyration_bias. -1 = derive it from the starting structure as 0.95 * Rg(start), i.e. ask for a 5 percent contraction relative to where the run begins. Set an absolute value when a target compactness is known from a reference structure.", "Bias", {},
        "requires=gyration_bias")
    PARAM(gyration_force, Double, 0.1, "Force constant k of the gyration bias in Eh/Angstrom^2. Scale reference: at k = 0.1 a deviation of 0.5 A costs 0.0125 Eh = 33 kJ/mol, which is the order of the conformer spread on a peptide of this size -- strong enough to matter, not strong enough to dominate the force field. The RMSD hills next to it are k_hill * counter with k_hill = 0.01 Eh.", "Bias", {},
        "requires=gyration_bias")
    PARAM(gyration_one_sided, Bool, true, "Act only when Rg EXCEEDS the target, like a wall. The bias then pushes towards compactness and never resists a structure that is already compact enough -- which is the asymmetry the measurement calls for (the missing region is compact, not extended). false = a plain two-sided harmonic that also holds the molecule away from over-collapse.", "Bias", {},
        "requires=gyration_bias")
    PARAM(gyration_heavy_only, Bool, true, "Compute Rg over heavy atoms only. Hydrogens follow their host and add noise without adding a coordinate; the reference numbers this term was designed against are heavy-atom radii.", "Bias", {},
        "requires=gyration_bias")
    PARAM(rg_flood, Bool, false, "Target-free compactness sampling: well-tempered 1-D metadynamics on the heavy-atom radius of gyration, V(Rg) = SUM_j w_j exp(-(Rg-Rg_j)^2/(2 sigma^2)), a hill deposited every rmsd_mtd_deposit_stride at the CURRENT Rg with height w = W0 exp(-V(Rg)/(kB dT)) (Barducci). It has no target value: it pushes the trajectory away from the Rg values already visited, towards BOTH the compact and the extended side. Why (measured on a 107-atom peptide, 17343 bias deposits of two production runs): the RMSD bias alone leaves the seed's Rg upwards in 90 percent of deposits, +0.7 to +0.85 A median at every temperature, because expansion is the cheapest way to gain RMSD against every deposited hill; a direct A/B from the same seed (450 K, 1000 fs) gave +0.20 A without and +0.52 A with the RMSD bias. In all four pools examined the mean energy is worst exactly in the Rg bins where those deposits land. Compact products were only ever inherited from compact seeds. This term corrects the distribution of candidates; it is NOT a ranking criterion (Spearman Rg-E only 0.2-0.5) and knows nothing about any reference structure. Off by default -- new term, A/B pending.", "Bias", {})
    PARAM(rg_flood_sigma, Double, -1.0, "Hill width sigma in Angstrom for -rg_flood. -1 = adaptive: the standard deviation of Rg over the first rg_flood_warmup fs of THIS trajectory, i.e. the fluctuation inside the starting basin (the textbook choice of a metadynamics hill width). Measured on 299 walkers of a peptide search: median 0.17 A (quartiles 0.12-0.24). Fallback 0.15 A when the warm-up gives less than 0.05 A.", "Bias", {},
        "requires=rg_flood")
    PARAM(rg_flood_w0, Double, -1.0, "Initial hill height W0 in Hartree for -rg_flood. -1 = kB*T/4 of the run temperature (about 0.9 kJ/mol at 450 K). With the well-tempered damping (rg_flood_dt) the bias converges to dT/(T+dT) times the free-energy profile along Rg -- it can level that profile, it can never grow into a mountain (the lesson of the RMSD counter runaway).", "Bias", {},
        "requires=rg_flood")
    PARAM(rg_flood_dt, Double, 2000.0, "Well-tempered bias temperature dT in Kelvin for -rg_flood: each new hill is damped by exp(-V(Rg)/(kB dT)). Same default as rmsd_mtd_dt.", "Bias", {},
        "requires=rg_flood")
    PARAM(rg_flood_wall, Double, -1.0, "Soft upper wall for -rg_flood in Angstrom: above this Rg a one-sided harmonic 1/2 k (Rg-wall)^2 (k = rg_flood_wall_force) is added, so the flooding does not spend its budget filling the extended side first. -1 = no wall. ConfSearch sets it per repetition from the search's OWN pool (the rg_flood_wall_quantile of the heavy-atom Rg of the optimised minima found so far), i.e. data-driven and reference-free; measured, 98-100 percent of the 50 lowest conformers of every pool lie below its 95th percentile.", "Bias", {},
        "requires=rg_flood")
    PARAM(rg_flood_wall_force, Double, 0.05, "Force constant of the -rg_flood_wall in Eh/Angstrom^2 (0.05: a 0.5 A excursion beyond the wall costs 16 kJ/mol).", "Bias", {},
        "requires=rg_flood")
    PARAM(rg_flood_warmup, Double, 300.0, "Warm-up in fs before -rg_flood starts acting: Rg is only recorded (for the adaptive sigma), no hill and no force. Measured basin fluctuation settles within 300 fs.", "Bias", {},
        "requires=rg_flood")
    PARAM(rmsd_mtd_alpha, Double, 10.0, "Width parameter for RMSD Gaussians.", "RMSD-MTD", {"alpha_rmsd"},
        "requires=rmsd_mtd")
    PARAM(rmsd_mtd_pace, Int, 1, "DEPRECATED and ignored under the strided scheme (use rmsd_mtd_deposit_stride). Only honoured by rmsd_mtd_scheme=legacy.", "RMSD-MTD", {"mtd_steps"})
    PARAM(rmsd_mtd_max_gaussians, Int, -1, "Maximum number of stored bias structures.", "RMSD-MTD", {"max_rmsd_N"})
    PARAM(rmsd_mtd_ref_file, String, "none", "File with reference structures for RMSD-MTD.", "RMSD-MTD", {"rmsd_ref_file"})
    PARAM(rmsd_mtd_atoms, String, "-1", "Atom indices to use for RMSD calculation.", "RMSD-MTD", {"rmsd_atoms"},
        "requires=rmsd_mtd")
    PARAM(rmsd_mtd_dt, Double, 2000.0, "Well-tempered bias temperature Delta_T (K). Only used when wtmtd=true, and only for the reported well-tempered energy -- it never affects the force or the exploration.", "RMSD-MTD", {"rmsd_DT"},
        "unit=K; requires=wtmtd")
    PARAM(rmsd_mtd_max_height, Int, 0, "Cap the per-structure hill counter used in the bias force: W_i = k * min(counter_i, cap). 0 = unbounded (legacy). Stops the shared bias pool from heating the dynamics over many runs (counter_i grows on every visit).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_freeze_inherited, Bool, false, "Freeze the hill heights of bias structures already present at this MD run's start; only structures deposited during this run gain height. Bounds the cumulative bias force across successive shared-pool runs (geometry sharing is preserved).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_screen, Bool, true, "Skip bias hills whose Gaussian contribution is provably negligible, using a rotation/translation-invariant RMSD lower bound (principal radii of gyration of the RMSD subset) plus a Gaussian cutoff. Physics-preserving: energy, force and the visited set are unaffected. false = evaluate every hill (legacy).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_cutoff_tol, Double, 1.0e-8, "Gaussian tolerance for rmsd_mtd_screen: a hill is skipped when its lower-bound exp(-alpha*RMSD^2) falls below this (further tightened to global_count/rmsd_econv so the deposition/visited bookkeeping is preserved). Smaller = more conservative (closer to legacy).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_screen_margin, Double, 0.0, "Extra safety radius (RMSD length units) added to the screen cutoff. 0 relies on the rigorous lower bound; increase only when experimenting with heuristic descriptors.", "RMSD-MTD", {})
    // --- Strided scheme (Jul 2026, replaces counter/econv). See docs/RMSD_MTD_TEXTBOOK.md ---
    PARAM(rmsd_mtd_scheme, String, "strided", "RMSD-MTD deposition scheme: 'strided' (interpretable V_min spacing, soft residence counter, deposition on a fs cadence) or 'legacy' (pre-2026 counter/econv scheme, kept transiently for A/B validation).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_deposit_stride, Double, 10.0, "Strided scheme: deposition / counter-growth cadence in fs (converted to steps via time_step). The bias force still acts every step. Structures change slowly, so 10-20 fs is enough.", "RMSD-MTD", {})
    PARAM(rmsd_mtd_transition_fraction, Double, 1.0, "Strided scheme (Milestone 2): force-ramp length as a fraction of deposit_stride, in (0,1]. 1.0 glides continuously. Unused while the force is evaluated every step.", "RMSD-MTD", {})
    PARAM(rmsd_mtd_r_dep, Double, -1.0, "Strided scheme: hill spacing in RMSD space (Angstrom) setting V_min = k*exp(-alpha*r_dep^2). -1 = auto FWHM(alpha) = 2.3548/sqrt(2*alpha) (0.5 A at alpha=10).", "RMSD-MTD", {})
    PARAM(rmsd_mtd_gap_guard, Bool, true, "Strided scheme (Milestone 2): force an early deposition test when the walker moves > r_dep from the last deposited hill within a stride (closes coverage gaps). Inert while the force is evaluated every step.", "RMSD-MTD", {})
    PARAM(rmsd_mtd_diag, Bool, true, "Write RMSD-MTD provenance diagnostics (basename.mtd_hills / mtd_coverage CSV + gnuplot scripts) via the BMT output path at verbosity>=1. false = COLVAR only.", "RMSD-MTD", {})
    PARAM(rmsd_econv, Double, 1e8, "Energy convergence threshold for bias structure addition. Lower = more frequent structure addition (aggressive); higher = rarer addition (conservative). Default effectively disables the filter.", "RMSD-MTD", {})
    PARAM(wtmtd, Bool, false, "Enable well-tempered metadynamics (adaptive bias deposition).", "RMSD-MTD", {})

    // --- Coarse Graining (CG) Parameters --- Claude Generated (Nov 2025)
    PARAM(cg_write_vtf, Bool, true, "Write VTF trajectory for CG systems.", "CG", {"write_vtf"})
    PARAM(cg_timestep_scaling, Bool, true, "Enable automatic timestep scaling for pure CG systems.", "CG", {"cg_dt_scaling"})
    PARAM(cg_timestep_factor, Double, 10.0, "Timestep multiplication factor for pure CG systems.", "CG", {})

    // --- WP-S2 Diagnostics (May 2026) ---
    PARAM(md_diagnostics, Bool, false, "Write per-step diagnostics to <basename>.diag.jsonl (energy decomposition, charges, CN, gradient norms, HB/XB counts). Frequency follows dump_frequency. One JSON object per line.", "Output", {})
    // --- WP-P1 Timing Instrumentation (May 2026) ---
    PARAM(md_diagnostics_timing, Bool, false, "Add a timing_ms block to each <basename>.diag.jsonl record (per-phase wall-clock: CN/EEQ/dcn/D4-weights/FF/integrator/HBXB/I-O). GPU runs add a gpu sub-block with per-kernel-category times. Requires md_diagnostics=true. ~1-2 us per hook.", "Output", {})
    PARAM(umbrella_q, String, "", "Umbrella restraint on a distance difference, 'i,j,k,q0,kappa': q = d(i,j) - d(i,k) (atoms 1-based), W = kappa/2 (q - q0)^2 with q0 in Angstrom and kappa in kcal/mol/A^2. Empty = off. Plain -md only (not with NEB-MD). Writes <basename>.umbrella_q.csv. See docs/UMBRELLA_Q.md.", "System", {})
    PARAM(umbrella_q_frequency, Int, 20, "Write a line to <basename>.umbrella_q.csv every N steps (only with umbrella_q).", "System", {})
    PARAM(umbrella_cv, String, "", "Umbrella restraint on a collective variable, W = kappa/2 (q - q0)^2, atoms 1-based: 'sum,i,j,k,l,q0,kappa' (q = d(i,j) + d(k,l), q0 in Angstrom, kappa in kcal/mol/A^2), 'dihedral,i,j,k,l,phi0,kappa' (signed IUPAC dihedral, trans 180, gauche +-60; phi0 in degrees, kappa in kcal/mol/rad^2, periodic), 'diff,i,j,k,q0,kappa' (same as umbrella_q), 'com,A,B,q0,kappa' (q = distance of the mass-weighted centres of the atom groups A and B, lists joined by '+' with ranges, e.g. 'com,1-146,147-173,8.0,2.0'; q0 in Angstrom, kappa in kcal/mol/A^2). Empty = off. Excludes umbrella_q and NEB-MD. Writes <basename>.umbrella_cv.csv. See docs/UMBRELLA_Q.md.", "System", {})
    PARAM(umbrella_cv_frequency, Int, 20, "Write a line to <basename>.umbrella_cv.csv every N steps (only with umbrella_cv).", "System", {})

    // --- CSV Status Output (Claude Generated 2026) ---
    PARAM(write_csv, Bool, true, "Write per-step energies/temperatures to <basename>.md.csv in the output directory.", "Output", {})
    PARAM(csv_delimiter, String, ";", "Delimiter for the CSV status file (e.g. ';', ',', or '\\t' for tab).", "Output", {})
    // Claude Generated (Oct 2026): opt-in hydrogen-bond log by GFN-FF triple energy. Off (0) = nothing runs.
    PARAM(hb_log_frequency, Int, 0, "Log the hydrogen bonds every N steps to <basename>.hbonds.csv: number of GFN-FF triples (A-H...B) with an energy below hb_log_energy_limit, per direction, and the sum of the triple energies. GFN-FF only; 0 = off (the run is then exactly as without this option). Recording the triple energies costs one write per triple and step.", "Output", {}, "min=0")
    PARAM(hb_log_energy_limit, Double, 0.0, "hb_log_frequency: a triple counts when its energy is below this (kJ/mol, negative = attractive; 0 counts every attractive triple). Calibrate with `-trajprops -hb_criterion energy` and its histogram.", "Output", {})
    PARAM(hb_log_selection, Selection, "", "hb_log_frequency: first atom group (selection grammar, a leading ! means all atoms except the rest); empty = all atoms.", "Output", {})
    PARAM(hb_log_selection_b, Selection, "", "hb_log_frequency: second group; bonds between the two groups are counted per direction, empty counts bonds inside the first group.", "Output", {})

    // --- ConfSearch robustness gates (Jun 2026, Claude Generated) ---
    PARAM(topo_check, Bool, false, "Abort the MD run when the molecule fragments (number of connected components grows above the start value). Off by default so reactive paths are still sampled.", "ConfSearch", {})
    PARAM(topo_check_interval, Int, 0, "Steps between topology checks (0 -> use dump_frequency).", "ConfSearch", {})
    PARAM(epot_abort, Bool, false, "Abort the MD run when the running-mean potential energy climbs more than epot_abort_window above the run's starting energy.", "ConfSearch", {})
    PARAM(epot_abort_window, Double, 250.0, "Energy window (kJ/mol) above the starting energy for epot_abort. Must exceed the thermal baseline (~N_dof*kT/2) plus typical barriers.", "ConfSearch", {})
    PARAM(rmsd_mtd_target, Double, 0.0, "End the RMSD-MTD run once the walker stands at least this far (best-fit RMSD in Angstrom) from EVERY structure in the bias pool, its own starting structure included. 0 = off, run for the full max_time. Turns the run length into a property of the exploration instead of a fixed number of femtoseconds: a walker that escapes early stops early, one that is still circling its start keeps going. The distance is measured to the NEAREST visited structure, not to the start -- on a 107-atom peptide the conformers already sat 4-6 Angstrom from the input while the closest approach to a known reference conformer was still 2.7 Angstrom, i.e. the radius was never the limitation, the coverage of directions was.", "ConfSearch", {})
    PARAM(temp_abort, Bool, false, "Abort the MD run when the running-mean temperature runs away from the target (catches bias-driven heating). Uses temp_abort_factor and/or temp_abort_delta.", "ConfSearch", {})
    PARAM(temp_abort_factor, Double, 1.5, "Abort when <T> exceeds temp_abort_factor * target T. <= 0 disables this threshold. Only active when temp_abort=true.", "ConfSearch", {})
    PARAM(temp_abort_delta, Double, 300.0, "Abort when <T> exceeds (target T + temp_abort_delta) Kelvin. <= 0 disables this threshold. Only active when temp_abort=true.", "ConfSearch", {})
    PARAM(geometry_abort_factor, Double, 10.0, "Abort the MD when the molecule's largest coordinate span grows beyond this factor times its span at the start (never below 50 Angstrom, so small molecules keep room). Unlike topo_check this is not about chemistry -- it catches a trajectory that has been torn apart and is no longer sampling anything. Measured on a 107-atom peptide (span 16 Angstrom) whose accumulated RMSD-MTD bias reached 27-98 Eh: the span grew past 1000 Angstrom, the run continued to its last step and kept depositing the debris into the shared bias pool. 0 disables the check.", "ConfSearch", {})

    // --- Temperature Ramp (Jun 2026, Claude Generated) ---
    // Claude Generated 2026 - Registered at last. It was read from the controller by
    // ParseThermalRegions() but never declared, so it had no default, never showed up
    // in -export_config, and no schema could describe it.
    PARAM(external_potentials, Json, "[]", "Directed external potentials: a list of {kind, atoms, ...} objects. kind is constant_force (direction, magnitude in Eh/A), centroid_harmonic (target, k in Eh/A^2) or distance_harmonic (atoms_b, k, r0 in A). atoms uses the selection grammar. Persistent, unlike the transient force injection, and changeable while the run is going.", "External Potentials", {},
        "tier=primary")
    PARAM(temp_regions, Json, "[]", "Per-region thermostats: a list of {atoms, temperature, schedule} objects. atoms uses the selection grammar.", "Temperature Ramp", {},
        "tier=advanced")
    PARAM(temp_ramp, Bool, false, "Enable a multi-stage temperature ramp schedule (see temp_schedule). A live GUI slider / setTargetTemperature() overrides it for the rest of the run.", "Temperature Ramp", {})
    PARAM(temp_schedule, String, "", "Ramp schedule 'target:mode:value;...'. mode=steps ramps the setpoint linearly from the previous target to <target> over <value> integration steps; mode=reach jumps the setpoint to <target> and advances once |<T>-target| < value Kelvin. Example: '500:steps:5000;500:steps:2000;300:reach:10'.", "Temperature Ramp", {},
        "requires=temp_ramp")

    END_PARAMETER_DEFINITION
    // ^^^^^^^^^^^^ PARAMETER DEFINITION BLOCK ^^^^^^^^^^^^
};

// Claude Generated (October 2025): Replace static JSON with ParameterRegistry
// This ensures consistency with the parameter definitions above and enables
// automatic help generation, validation, and JSON export/import capabilities
inline json getSimpleMDJson() {
    return ParameterRegistry::getInstance().getDefaultJson("simplemd");
}

// Legacy static reference for backward compatibility - Claude Generated
// NOTE: This creates the JSON on first access, so it's safe for initialization order
#define SimpleMDJson getSimpleMDJson()

class MDThread : public CxxThread {
public:
    MDThread(const json& controller)
        : m_controller(controller)
    {
        setAutoDelete(true);
    }
    ~MDThread() { delete m_mddriver; }
    void setBasename(const std::string& basename) { m_basename = basename; }
    inline void setMolecule(const Molecule& molecule) { m_molecule = molecule; }
    SimpleMD* MDDriver() const { return m_mddriver; }

    // Claude Generated (Apr 2026): shared bias pool for parallel ConfSearch
    void setSharedBiasPool(SharedBiasPool* pool) { m_shared_pool = pool; }

    // Claude Generated (Jul 2026): completion hook for the ConfSearch verbosity-1 run counter.
    // Invoked from the worker thread once the MD finishes, with the run wall-time in seconds.
    // Formatting/serialisation lives in the caller (ConfSearch) so it can bypass the global
    // logger level, which is unreliable across pool workers.
    void setOnComplete(std::function<void(double)> cb) { m_on_complete = std::move(cb); }

    virtual int execute() override
    {
        // One MD run among many under a molecule-level pool: keep intra-molecule
        // fan-out suppressed so methods that honor the flag stay serial.
        curcuma::SuppressIntraParallel intra_guard;
        // Multi-GPU batch (Sep 2026): borrow a device slot for this task; no-op without a GPU pool.
        curcuma::GpuDeviceLease gpu_lease;

        const auto t0 = std::chrono::steady_clock::now();
        m_mddriver = new SimpleMD(m_controller, false);
        m_mddriver->setMolecule(m_molecule);
        m_mddriver->overrideBasename(m_basename + ".t" + std::to_string(getThreadId()));
        m_mddriver->setSharedBiasPool(m_shared_pool);
        m_mddriver->Initialise();
        m_mddriver->start();
        if (m_on_complete)
            m_on_complete(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        return 0;
    }

protected:
    Molecule m_molecule;
    std::string m_basename;
    std::string m_result;
    json m_controller;
    SimpleMD* m_mddriver;
    SharedBiasPool* m_shared_pool = nullptr;  // Claude Generated (Apr 2026)
    std::function<void(double)> m_on_complete; // Claude Generated (Jul 2026): run-completion hook
};
