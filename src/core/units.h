/*
 * <Centralized Unit System and Physical Constants for Curcuma>
 * Copyright (C) 2025 - 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 * Claude Generated: Educational unit system designed under Conrad's instruction
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * EDUCATIONAL PURPOSE: All physical constants and unit conversions centralized
 * for transparency and consistency across the Curcuma codebase
 */

#pragma once

#include <cmath>
#include <string>

namespace CurcumaUnit {

// ===== FUNDAMENTAL PHYSICAL CONSTANTS =====
// Reference: CODATA-2018 internationally recommended values
// Units: Atomic units (Hartree, Bohr, electron mass, elementary charge)

namespace Constants {
    // Mathematical constants
    constexpr double PI = 3.141592653589793238462643383279502884;
    constexpr double E_EULER = 2.718281828459045235360287471352662498;

    // Speed of light (atomic units)
    constexpr double SPEED_OF_LIGHT_AU = 137.035999084;

    // Boltzmann constant in different units
    constexpr double BOLTZMANN_HARTREE_K = 3.1668115634556e-6; // Eh/K
    constexpr double BOLTZMANN_SI = 1.380649e-23; // J/K
    constexpr double BOLTZMANN_EV_K = 8.617333262e-5; // eV/K
    // Gas constant, kJ/(mol K) (CODATA 2018: N_A kB)
    constexpr double GAS_CONSTANT_KJ_MOL_K = 8.314462618e-3;
    // kB in Eh/K as written in xtb and tblite (3.166808578545117e-6 there; the SCF smearing of the native
    // GFN1/GFN2 uses the 7-digit value 3.166808e-6 so that energies stay at the 1e-8 Eh level of tblite).
    // A reference-matching value, deliberately NOT CODATA 2018 (3.1668115634556e-6): do not replace it.
    constexpr double BOLTZMANN_HARTREE_K_XTB = 3.166808e-6; // Eh/K
    // CODATA 2018 kB in Eh/K, or `legacy` in a USE_LEGACY_UNIT_CONSTANTS build (Claude Generated, Nov 2026).
    inline constexpr double boltzmann_hartree_or_legacy([[maybe_unused]] double legacy)
    {
#ifdef CURCUMA_LEGACY_UNIT_CONSTANTS
        return legacy;
#else
        return BOLTZMANN_HARTREE_K;
#endif
    }

    // Avogadro's number
    constexpr double AVOGADRO = 6.02214076e23; // mol^-1

    // Gas constant
    constexpr double GAS_CONSTANT = 8.31446261815324; // J/(mol·K)

    // Atomic mass unit
    constexpr double ATOMIC_MASS_UNIT = 1.66053906660e-27; // kg
    constexpr double AMU_TO_AU = 1822.8884850; // m_e units

    // Time conversion factor
    constexpr double FS_TO_AMU = 41.34137314; // fs·amu conversion
    constexpr double ATOMIC_TIME_TO_FS = 24.188843265857; // aut to fs

    // Claude Generated (Sep 2026): the time unit implied by the Angstrom / amu / Hartree
    // unit system that SimpleMD integrates in.
    //
    //   x[A] += dT * v + ... ,   v = sqrt(kb_Eh * T / m)  has the unit sqrt(Eh/amu)
    //
    // so the step multiplying a velocity to give an Angstrom must carry the unit
    //
    //   A * sqrt(amu/Eh) = sqrt(amu * A^2 / Eh)
    //     = sqrt(1.66053906660e-27 kg * 1e-20 m^2 / 4.359744722207e-18 J)
    //     = 1.9516144204e-15 s = 1.9516144204 fs        -- NOT one femtosecond.
    //
    // (Cross-check in atomic units, same constants: sqrt(AMU_TO_AU) * ANGSTROM_TO_BOHR
    //  = 80.68242 atomic time units = 1.95161442 fs.)
    //
    // Every user-facing time (-md.time_step, -md.MaxTime, -md.coupling, the reported Time
    // column) is in REAL femtoseconds; the conversion is applied only where such a time
    // enters the integrator. Verified against vibrational periods: an O-H stretch whose
    // Hessian frequency is 3635.7 cm^-1 (period 9.1745 fs) must complete one oscillation in
    // 9.1745 fs of reported time, and before this conversion existed it did so in 4.6961.
    constexpr double MD_TIME_UNIT_FS = 1.9516144204; // sqrt(amu*A^2/Eh) in fs
    constexpr double FS_TO_MD_TIME = 1.0 / MD_TIME_UNIT_FS; // 0.5123963

    // Claude Generated 2026: Planck constant and the Hartree energy in SI (CODATA-2018, h exact
    // since the 2019 SI redefinition). Needed for the Eyring prefactor kB T / h of a rate:
    // kB T / h [1/s] = kT[Eh] * HARTREE_TO_JOULE / PLANCK_SI.
    constexpr double PLANCK_SI = 6.62607015e-34; // J s
    constexpr double HARTREE_TO_JOULE = 4.3597447222071e-18; // J per Eh
}

// ===== UNIT CONVERSION FUNCTIONS =====
// Educational focus: Clear function names and comprehensive coverage

namespace Energy {
    // Base conversion factors (CODATA-2018)
    constexpr double HARTREE_TO_KJMOL = 2625.4996394798;
    constexpr double HARTREE_TO_KCALMOL = 627.5094740631;
    constexpr double HARTREE_TO_EV = 27.211386245988;
    constexpr double HARTREE_TO_WAVENUMBER = 219474.6313632; // cm^-1
    constexpr double EV_TO_HARTREE = 1.0 / HARTREE_TO_EV;

    // Same build switch as Length::bohr_radius_or_legacy (Claude Generated, Sep 2026): CODATA 2018
    // by default, the old per-site factor in a USE_LEGACY_UNIT_CONSTANTS build.
    /// Hartree -> kcal/mol: CODATA 2018, or `legacy` in a USE_LEGACY_UNIT_CONSTANTS build.
    inline constexpr double hartree_to_kcalmol_or_legacy([[maybe_unused]] double legacy)
    {
#ifdef CURCUMA_LEGACY_UNIT_CONSTANTS
        return legacy;
#else
        return HARTREE_TO_KCALMOL;
#endif
    }
    /// Hartree -> eV: CODATA 2018, or `legacy` in a USE_LEGACY_UNIT_CONSTANTS build.
    inline constexpr double hartree_to_ev_or_legacy([[maybe_unused]] double legacy)
    {
#ifdef CURCUMA_LEGACY_UNIT_CONSTANTS
        return legacy;
#else
        return HARTREE_TO_EV;
#endif
    }

    // Forward conversions (from Hartree)
    inline constexpr double hartree_to_kjmol(double eh) { return eh * HARTREE_TO_KJMOL; }
    inline constexpr double hartree_to_kcalmol(double eh) { return eh * HARTREE_TO_KCALMOL; }
    inline constexpr double hartree_to_ev(double eh) { return eh * HARTREE_TO_EV; }
    inline constexpr double hartree_to_wavenumber(double eh) { return eh * HARTREE_TO_WAVENUMBER; }

    // Reverse conversions (to Hartree)
    inline constexpr double kjmol_to_hartree(double kjmol) { return kjmol / HARTREE_TO_KJMOL; }
    inline constexpr double kcalmol_to_hartree(double kcalmol) { return kcalmol / HARTREE_TO_KCALMOL; }
    inline constexpr double ev_to_hartree(double ev) { return ev * EV_TO_HARTREE; }
    inline constexpr double wavenumber_to_hartree(double cm1) { return cm1 / HARTREE_TO_WAVENUMBER; }

    // Inter-unit conversions (bypassing Hartree for efficiency)
    inline constexpr double kjmol_to_kcalmol(double kjmol) { return kjmol / 4.184; }
    inline constexpr double kcalmol_to_kjmol(double kcalmol) { return kcalmol * 4.184; }
}

namespace Length {
    // Base conversion factor (CODATA-2018)
    constexpr double BOHR_TO_ANGSTROM = 0.529177210903;
    constexpr double ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM;

    // ----- One unit system, with the old per-site values behind a build switch -----
    // Claude Generated (Sep 2026): curcuma carried seven different Bohr radii (CODATA 2018,
    // 2014, 2010, 1986, the GFN-FF Fortran literal 0.52917726, two truncations) spread over
    // its code paths; CPU and GPU GFN-FF differed by 5e-7 Eh on 7320 atoms because of it.
    // Every conversion site now calls one of these with the value it used to hard-code:
    //   default build                    -> CODATA 2018 (the constants above)
    //   -DUSE_LEGACY_UNIT_CONSTANTS=ON   -> exactly the old per-site value (bit for bit),
    //                                       for reproducing earlier results and for exact
    //                                       comparison with reference codes that carry
    //                                       their own constant (pprcht/xtb GFN-FF: 0.52917726).
    // Inventory of the old values: docs/UNIT_CONSTANTS.md.
    /// Bohr radius in Angstrom: CODATA 2018, or `legacy` in a USE_LEGACY_UNIT_CONSTANTS build.
    inline constexpr double bohr_radius_or_legacy([[maybe_unused]] double legacy)
    {
#ifdef CURCUMA_LEGACY_UNIT_CONSTANTS
        return legacy;
#else
        return BOHR_TO_ANGSTROM;
#endif
    }
    /// Angstrom -> Bohr factor: 1/CODATA 2018, or `legacy` in a USE_LEGACY_UNIT_CONSTANTS build.
    inline constexpr double angstrom_to_bohr_or_legacy([[maybe_unused]] double legacy)
    {
#ifdef CURCUMA_LEGACY_UNIT_CONSTANTS
        return legacy;
#else
        return ANGSTROM_TO_BOHR;
#endif
    }
    constexpr double BOHR_TO_METER = 5.29177210903e-11;
    constexpr double ANGSTROM_TO_METER = 1.0e-10;
    constexpr double BOHR3_TO_ANGSTROM3 = BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM;

    // Length conversions
    inline constexpr double bohr_to_angstrom(double bohr) { return bohr * BOHR_TO_ANGSTROM; }
    inline constexpr double angstrom_to_bohr(double ang) { return ang * ANGSTROM_TO_BOHR; }
    inline constexpr double bohr_to_meter(double bohr) { return bohr * BOHR_TO_METER; }
    inline constexpr double angstrom_to_meter(double ang) { return ang * ANGSTROM_TO_METER; }
    inline constexpr double bohr_to_nm(double bohr) { return bohr * BOHR_TO_ANGSTROM * 0.1; }
    inline constexpr double angstrom_to_nm(double ang) { return ang * 0.1; }
}

// Claude Generated (Nov 2026, WP-PERIODIC-NONBONDED N1): pressure of a periodic cell, atomic units Eh/Bohr^3
namespace Pressure {
    constexpr double HARTREE_TO_JOULE = 4.3597447222071e-18;  // CODATA 2018
    /// 1 Eh/Bohr^3 = 4.3597447222071e-18 J / (5.29177210903e-11 m)^3 = 2.9421016e13 Pa
    constexpr double HARTREE_PER_BOHR3_TO_PASCAL = HARTREE_TO_JOULE
        / (Length::BOHR_TO_METER * Length::BOHR_TO_METER * Length::BOHR_TO_METER);
    constexpr double HARTREE_PER_BOHR3_TO_BAR = HARTREE_PER_BOHR3_TO_PASCAL * 1.0e-5;  // 2.9421016e8 bar
    inline constexpr double au_to_bar(double p_au) { return p_au * HARTREE_PER_BOHR3_TO_BAR; }
    /// Mass density from a total mass in amu and a volume in Angstrom^3: amu / A^3 -> g/cm^3 (1 amu = 1.66053906660e-24 g, 1 A^3 = 1e-24 cm^3)
    inline constexpr double amu_per_angstrom3_to_gcm3(double m_amu, double v_ang3)
    {
        return m_amu * (Constants::ATOMIC_MASS_UNIT * 1.0e3) / (v_ang3 * 1.0e-24);
    }
}

namespace Time {
    // Base conversion factors
    constexpr double ATOMIC_TIME_TO_FS = 24.188843265857; // aut to fs
    constexpr double FS_TO_ATOMIC_TIME = 1.0 / ATOMIC_TIME_TO_FS;

    // Time conversions
    inline constexpr double atomic_time_to_fs(double aut) { return aut * ATOMIC_TIME_TO_FS; }
    inline constexpr double fs_to_atomic_time(double fs) { return fs * FS_TO_ATOMIC_TIME; }
    inline constexpr double atomic_time_to_ps(double aut) { return aut * ATOMIC_TIME_TO_FS * 1e-3; }
    inline constexpr double ps_to_atomic_time(double ps) { return ps * 1e3 / ATOMIC_TIME_TO_FS; }
}

namespace ElectricDipole {
    // Dipole moment conversions
    // Reference: 1 Debye = 3.33564e-30 C·m = 0.208194 e·Å
    constexpr double DEBYE_TO_E_ANGSTROM = 0.208194;
    constexpr double E_ANGSTROM_TO_DEBYE = 1.0 / DEBYE_TO_E_ANGSTROM;

    inline constexpr double debye_to_e_angstrom(double debye) { return debye * DEBYE_TO_E_ANGSTROM; }
    inline constexpr double e_angstrom_to_debye(double e_ang) { return e_ang * E_ANGSTROM_TO_DEBYE; }
}

namespace Temperature {
    // Temperature conversions
    inline constexpr double celsius_to_kelvin(double celsius) { return celsius + 273.15; }
    inline constexpr double kelvin_to_celsius(double kelvin) { return kelvin - 273.15; }
    inline constexpr double fahrenheit_to_kelvin(double fahrenheit)
    {
        return (fahrenheit - 32.0) * 5.0 / 9.0 + 273.15;
    }
    inline constexpr double kelvin_to_fahrenheit(double kelvin)
    {
        return (kelvin - 273.15) * 9.0 / 5.0 + 32.0;
    }
}

// ===== FORCE FIELD UNIT CONVERSIONS =====
// Special conversions needed for different force field implementations

namespace ForceField {
    // Common force field energy unit conversions
    constexpr double HARTREE_TO_KCALMOL_FACTOR = 1.0 / 627.5094740631; // For FF parameters
    constexpr double KCALMOL_TO_HARTREE_FACTOR = 627.5094740631;

    // UFF/QMDFF specific conversion (historical factor used in codebase)
    constexpr double LEGACY_CONVERSION_FACTOR = 1.0 / 2625.15 * 4.19; // Used in legacy FF code

    inline constexpr double kcalmol_force_to_hartree(double kcalmol)
    {
        return kcalmol * HARTREE_TO_KCALMOL_FACTOR;
    }
    inline constexpr double hartree_force_to_kcalmol(double hartree)
    {
        return hartree * KCALMOL_TO_HARTREE_FACTOR;
    }
}

// ===== UTILITY FUNCTIONS =====
// Smart unit formatting for educational output

namespace Format {
    // Automatic unit selection based on value ranges
    inline std::string format_energy_relative(double hartree_diff)
    {
        double kjmol = Energy::hartree_to_kjmol(std::abs(hartree_diff));
        if (kjmol < 1.0) {
            return std::to_string(Energy::hartree_to_ev(hartree_diff) * 1000.0) + " meV";
        } else if (kjmol < 100.0) {
            return std::to_string(kjmol) + " kJ/mol";
        } else {
            return std::to_string(Energy::hartree_to_kcalmol(hartree_diff)) + " kcal/mol";
        }
    }

    inline std::string format_energy_absolute(double hartree)
    {
        return std::to_string(hartree) + " Eh";
    }

    inline std::string format_length(double bohr)
    {
        double angstrom = Length::bohr_to_angstrom(bohr);
        if (angstrom < 100.0) {
            return std::to_string(angstrom) + " Angstrom";
        } else {
            return std::to_string(Length::bohr_to_nm(bohr)) + " nm";
        }
    }

    inline std::string format_dipole(double e_angstrom)
    {
        return std::to_string(ElectricDipole::e_angstrom_to_debye(e_angstrom)) + " D";
    }
}

// ===== COMPATIBILITY ALIASES =====
// For backward compatibility with existing code

namespace Legacy {
    // Aliases for existing scattered constants
    constexpr double au = Length::BOHR_TO_ANGSTROM; // From global.h
    constexpr double eV2Eh = Energy::EV_TO_HARTREE; // From global.h
    constexpr double fs2amu = Constants::FS_TO_AMU; // From global.h
    constexpr double au2eV = Energy::HARTREE_TO_EV; // From gfn2-xtb_param.hpp
}

} // namespace CurcumaUnit