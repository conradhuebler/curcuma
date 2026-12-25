/*
 * <Developer options of GFN-FF, given as -gfnff.dev_* command line parameters.>
 * Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Claude Generated (Dec 2026). The store lives in the executable; the GPU plugins resolve it at dlopen time.
 */

#include "gfnff_dev_options.h"

#include <map>
#include <mutex>

namespace curcuma {
namespace gfnff {

namespace {

const char* const known_options[] = {
    "dev_cn_cells",
    "dev_cuda_coulomb_xe",
    "dev_cuda_eeq_free_rel",
    "dev_cuda_eeq_loads",
    "dev_cuda_hb_shared",
    "dev_cuda_row_lists",
    "dev_cuda_soa_forces",
    "dev_rep_cells",
    "dev_rocm_fail_schur",
    "dev_rocm_eeq_small",
    "dev_rocm_eeq_fp32_delta",
    "dev_rocm_eeq_fp32",
    "dev_rocm_eeq_dense_check_log",
    "dev_bonddump",
    "dev_coulomb_rowwise",
    "dev_d4_compact",
    "dev_d4_compact_build",
    "dev_d4_rows",
    "dev_dc6dcn_tables",
    "dev_disp_share",
    "dev_disp_split",
    "dev_eeq_cpu_share",
    "dev_eeq_cpu_share_timing",
    "dev_eeq_cpu_threads",
    "dev_eeq_f32_acc",
    "dev_eeq_fp32_free",
    "dev_eeq_fp32_matvec",
    "dev_eeq_fp32_maxfree",
    "dev_eeq_fp32_packed",
    "dev_eeq_fp32_rho",
    "dev_eeq_fp32_variant",
    "dev_eeq_gpu_force_reject",
    "dev_eeq_gpu_free",
    "dev_eeq_mixed",
    "dev_eeq_no_reuse",
    "dev_eeq_p1_test_min_atoms",
    "dev_eeq_p1_trace",
    "dev_ewald_cells",
    "dev_ewald_device_fail",
    "dev_ewald_profile",
    "dev_gpu_disp_sort",
    "dev_gpu_leak",
    "dev_gpu_resident_hbq",
    "dev_hb_cells",
    "dev_hb_dump",
    "dev_huckeldump",
    "dev_hybdiff",
    "dev_invdbg",
    "dev_lgfnff_grid_min_atoms",
    "dev_listhash",
    "dev_localinv_dump",
    "dev_localinv_host_build",
    "dev_li_fp32",
    "dev_li_split",
    "dev_li_threads",
    "dev_localinv_test_indefinite",
    "dev_localinv_test_reject",
    "dev_memcp",
    "dev_nbdiag",
    "dev_phase",
    "dev_pibo_dump",
    "dev_ppcg_gpu_timing",
    "dev_ppcg_iters",
    "dev_ppcg_matvec_block",
    "dev_profile",
    "dev_rocm_coul_tile",
    "dev_rocm_disp_fused",
    "dev_rocm_fail_dc6tab",
    "dev_rocm_fail_repdev",
    "dev_rocm_hb_gather",
    "dev_rocm_hb_light",
    "dev_rocm_spheres",
    "dev_rocm_d4_pairs",
    "dev_rocm_coul_pairs",
    "dev_rocm_nm_pairs",
    "dev_ws_parts_per_thread",
    "dev_cpu_recip",
    "dev_rocm_lean_step",
    "dev_rocm_rep_dump",
    "dev_rocm_rep_gather",
    "dev_rocm_single_stream",
    "dev_rocm_split_same_device",
    "dev_stepphase",
    "dev_vram",
    // revgfnff / GFN-FF diagnostics, former CURCUMA_* variables (Dec 19, 2026)
    "dev_react_eventlog",
    "dev_reactscan",
    "dev_react_scan_check",
    "dev_react_fd",
    "dev_react_fd_h",
    "dev_react_fd_h2",
    "dev_react_fd_every",
    "dev_react_fd_form",
    "dev_react_fd_undo",
    "dev_react_fd_any",
    "dev_react_fd_after_begin",
    "dev_react_q10",
    "dev_react_r5_check",
    "dev_react_r5_diff",
    "dev_react_r5_prof",
    "dev_react_gpu_summary",
    "dev_fragens_trace",
    "dev_revdump",
    "dev_sharedump",
    "dev_welldump",
    "dev_blenddump",
    "dev_pair_dump",
    "dev_hbcoop_dump",
    "dev_hbq_dump",
    "dev_ionq2_dump",
    "dev_virial_dump",
    "eeq_p1_sparse"
};

std::map<std::string, std::string>& store()
{
    static std::map<std::string, std::string> s;
    return s;
}
std::mutex g_mutex;

} // namespace

const char* devopt(const char* name)
{
    std::lock_guard<std::mutex> lock(g_mutex);
    auto it = store().find(name);
    return it == store().end() ? nullptr : it->second.c_str();
}

bool devflag(const char* name)
{
    const char* v = devopt(name);
    return v && *v && std::string(v) != "0";
}

void setDevOption(const char* name, const char* value)
{
    std::lock_guard<std::mutex> lock(g_mutex);
    if (value)
        store()[name] = value;
    else
        store().erase(name);
}

void loadDevOptions(const nlohmann::json& parameters)
{
    if (!parameters.is_object())
        return;
    if (parameters.contains("gfnff") && parameters["gfnff"].is_object())
        loadDevOptions(parameters["gfnff"]);
    for (const char* name : known_options) {
        auto it = parameters.find(name);
        if (it == parameters.end() || it->is_null())
            continue;
        std::string v = it->is_string() ? it->get<std::string>() : it->is_boolean() ? (it->get<bool>() ? "1" : "0") : it->dump();
        if (v == "true") v = "1";
        if (v == "false") v = "0";
        if (v.empty())
            continue;
        std::lock_guard<std::mutex> lock(g_mutex);
        auto& slot = store()[name];
        if (slot != v)
            slot = v;
    }
}

} // namespace gfnff
} // namespace curcuma
