/*
 * < GFN-FF class names of the SYCL backend >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026): the plugins are loaded with RTLD_GLOBAL and must not export colliding symbols, so the shared
 * CUDA sources get their own class names here (same scheme as rocm/ff_workspace_hip.h). Include first.
 */
#pragma once
#define FFWorkspaceGPU FFWorkspaceSycl
#define FFWorkspaceGPUImpl FFWorkspaceSyclImpl
#define EEQSolverGPU EEQSolverSycl
#define EEQSolverGPUImpl EEQSolverSyclImpl
#define GfnffEwaldGPU GfnffEwaldSycl
#define GPUUtils GPUUtilsSycl
