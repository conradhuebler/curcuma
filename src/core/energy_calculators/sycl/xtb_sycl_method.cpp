/*
 * < gfn1/gfn2 on Intel GPUs: method class >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): host code of the CUDA backend, compiled under the names of xtb_sycl_names.h.
 */
#include "xtb_sycl_names.h"

void syclrtSetHostThreads(int n);   // syclrt_mkl.cpp
int syclrtHostLimit();
void syclrtWarmUp(int nao, int nocc, int host_limit);   // syclrt_warmup.cpp

#include "src/core/energy_calculators/qm_methods/xtb_gpu_method.cpp"
#include "src/core/energy_calculators/qm_methods/cuda/xtb_distributed_eigensolver_loader.cpp"
