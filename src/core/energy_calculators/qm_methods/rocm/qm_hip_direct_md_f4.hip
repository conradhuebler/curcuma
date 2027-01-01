/*
 * < HIP integral-direct J/K: fixed kernels for the classes with one f shell, part 4 of 9 >
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software under GPL-3.0
 */

// Claude Generated (Dec 31 2026). One of nine translation units with the FP64 instances of eriMdFKernel
// (qm_hip_direct_md_impl.hiph) for the 54 classes (LA LB | LC LD) with exactly one f shell and no g shell (port of the
// SYCL variant cuda/qm_gpu_direct_md_f.cu). The classes are spread over the parts by an estimate of the unrolled code
// (slices x body size), largest first; the class list lives in this file only, so changing it rebuilds this part alone.
// Dispatch: qmhip::mdLaunchF (qm_hip_direct_md.hip); switch CURCUMA_QM_GPU_DIRECT_MD_F=1 (qm_hip_direct.hip).

#include "qm_hip_direct_md_impl.hiph"

namespace qmhip {

bool mdLaunchF_p4(int key, const DevTables& d, const MdTables& m, const QSrc& src, long long nq, long long grid_cap,
                   hipStream_t st)
{
    switch (key) {
        QG3F_CASE(0, 0, 0, 3) QG3F_CASE(0, 0, 3, 0) QG3F_CASE(0, 2, 0, 3) QG3F_CASE(0, 2, 3, 1) QG3F_CASE(0, 3, 1, 2) QG3F_CASE(0, 3, 2, 2) QG3F_CASE(1, 2, 3, 0) QG3F_CASE(2, 1, 2, 3)
    default: return false;
    }
}

} // namespace qmhip
