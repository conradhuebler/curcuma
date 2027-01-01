/*
 * < Native GFN1/GFN2: density matrix from localised occupied orbitals, CPU >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). Divide and conquer that does not stop at the pieces. The orbitals of the pieces (xtb_pieces.h) are the start; every
 * SCF step then solves the first-order equations for all occupied orbitals together,
 *     F X - S X G + sigma S C (C^T S X) = -(F C - S C G),   G = C^T F C,
 * by conjugate gradients, C <- C + X, P = 2 C (C^T S C)^-1 C^T. Each orbital lives on the blocks of atoms within `reach` of its own block; this is
 * the only approximation besides the filling at 0 K. The energy is not variational in the reach, and the gradient is the exact derivative only
 * where no orbital is cut off. All products are over blocks of about 100 functions, so the work grows linearly with the number of atoms once the
 * system is larger than the reach. Neutral closed shell with a gap. See docs/SQM_LOCAL_DENSITY_2026-12.md.
 */
#pragma once
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace curcuma::xtb {

class LocalCgDevice;

struct LocalDensityInput {
    std::vector<int> z, first_ao, n_ao;      ///< per atom
    std::vector<double> xyz;                 ///< Bohr, 3 per atom
    std::vector<double> valence;             ///< valence electrons per atom
    std::vector<double> q;                   ///< start charges per atom, to find charged pieces
    int nocc = 0;                            ///< occupied orbitals
    double reach = 10.0;                     ///< Bohr
    int threads = 1;
    bool single_residual = false;            ///< the device may make the residual in FP32 (loose SCF threshold)
};

class LocalDensity {
public:
    /// Blocks of one matrix by atom pairs, iat <= jat: element (a, b) = block[a * n_ao(jat) + b].
    using Pairs = std::function<void(int jat, const std::function<void(int iat, double* block)>& visit)>;

    LocalDensity();
    ~LocalDensity();
    /// Conjugate-gradient steps on this device (xtb_local_device.h); nullptr: CPU. Claude Generated.
    void setDevice(std::shared_ptr<LocalCgDevice> device);
    /// Blocks, reach and overlap of a geometry; the next step() starts from the orbitals of its pieces.
    bool begin(const LocalDensityInput& in, const Pairs& overlap);
    /// One SCF step: P for this F. accuracy: wanted relative accuracy of the correction.
    bool step(const Pairs& fock, double accuracy, const Pairs& density);
    /// Energy-weighted density for the F of the last step.
    bool weighted(const Pairs& w);
    /// After the last step(): gives back all memory weighted() does not need. The next step() needs begin() before it.
    void release();
    bool released() const;
    double homo() const;   ///< highest occupied level of the pieces, an estimate
    double lumo() const;
    double maxAngle() const;
    const std::string& error() const;

private:
    struct Impl;
    std::unique_ptr<Impl> m;
};

} // namespace curcuma::xtb
