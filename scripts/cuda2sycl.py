#!/usr/bin/env python3
"""Rewrite the CUDA syntax of a .cu/.cuh file so that a SYCL compiler accepts it (Intel GPU backend).

Claude Generated (Dec 2026). Usage: cuda2sycl.py <in> <out>. Purely textual, no change of the arithmetic:
  k<..><<<g, b, m, s>>>(args)      -> syclrt::launch<id>(g, b, m, s, k<..>, [](auto... a) { k<..>(a...); }, args)
  __shared__ T a[N], b[M][N];      -> work_group_static storage plus references a, b
  extern __shared__ T s[];         -> work-group scratch memory
  __constant__ T x[N] = v;         -> device_global x_dg, uses become x_dg.get()
  threadIdx.x, atomicAdd, llrint.. -> syclrt:: functions
A construct it does not know is left alone and fails in the compiler. Names: src/core/energy_calculators/sycl/syclrt.h.
"""
import os
import re
import sys
import zlib

RENAME = {
    "threadIdx.x": "syclrt::tid_x()", "blockIdx.x": "syclrt::bid_x()", "blockIdx.y": "syclrt::bid_y()",
    "blockDim.x": "syclrt::bdim_x()", "threadIdx.y": "syclrt::tid_y()", "blockDim.y": "syclrt::bdim_y()", "gridDim.x": "syclrt::gdim_x()", "gridDim.y": "syclrt::gdim_y()",
    "__syncthreads": "syclrt::sync_threads", "__syncwarp": "syclrt::sync_warp",
    "__shfl_down_sync": "syclrt::shfl_down", "__shfl_sync": "syclrt::shfl", "__ballot_sync": "syclrt::ballot", "__popc": "syclrt::m_popc",
    "atomicAdd": "syclrt::atomic_add", "atomicOr": "syclrt::atomic_or", "atomicMax": "syclrt::atomic_max",
    "atomicExch": "syclrt::atomic_exch",
    "__dmul_rn": "syclrt::m_dmul_rn", "__dadd_rn": "syclrt::m_dadd_rn", "__dsqrt_rn": "syclrt::m_dsqrt_rn",
    "__float_as_uint": "syclrt::m_bits<unsigned>", "__uint_as_float": "syclrt::m_bits<float>",
    "__float2ll_rn": "syclrt::m_float2ll_rn", "__double2ll_rn": "syclrt::m_double2ll_rn", "sincospi": "syclrt::m_sincospi",
    "__int_as_float": "syclrt::m_bits<float>", "__double_as_longlong": "syclrt::m_bits<long long>",
    "__dsub_rn": "syclrt::m_dsub_rn", "__activemask": "syclrt::activemask", "__ffs": "syclrt::m_ffs", "__ldg": "syclrt::m_ldg",
    "__expf": "syclrt::m_expf", "sincos": "syclrt::m_sincos", "lround": "syclrt::m_lround",
}
for _f in ("nan", "llrint", "rint", "rintf", "trunc", "copysign", "rsqrt", "rsqrtf", "fma", "fmaf"):
    RENAME[_f] = "syclrt::m_" + _f


# Kernels with their own SYCL version (sycl/gfnff_kernels_sycl.cu, same arguments): the launch starts that one.
SYCL_KERNELS = {k: k + "_sycl" for k in ("k_coulomb_tiles", "k_dispersion_compact_rows", "k_repulsion",
                                        "k_eeq_build_matrix_f32_tiles", "k_eeq_matvec_f32_tiles", "k_eeq_free_reduce",
                                        "k_li_csr_spmv", "k_eeq_matvec_free_tiles", "k_eeq_matvec_free_tiles_f32",
                                        "k_generate_cn_pairs_count",
                                        "k_generate_cn_pairs_write", "k_hb_ab_pairs", "k_hb_hnb", "k_rep_rows_count", "k_rep_rows_build")}


# Kernels with many FP64 values per lane and no warp operation: sub-groups of 16 with 256 registers (64 FP64 values per lane; 32 lanes
# with 128 registers hold 16 and spill the rest to memory).
LARGE_GRF = {"eriMdKernel": ", 16, true", "gradMdKernel": ", 16, true",
             # J engine: only where the Hermite integrals do not fit into 128 registers
             "jKernel": ", 16, (nSim(LP + LQ) * sizeof(RT) > 300)", "jLoopKernel": ", 16, true"}


def blank_comments(s):
    """Comments and string literals replaced by blanks of the same length: positions stay valid."""
    def sub(m):
        t = m.group(0)
        return re.sub(r"[^\n]", " ", t)
    return re.sub(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"', sub, s, flags=re.S)


def close(s, i, a, b):
    """Index behind the bracket that closes the one before position i."""
    d = 1
    while d:
        c = s[i]
        d += (c == a) - (c == b)
        i += 1
    return i


def split(s):
    out, d, last = [], 0, 0
    for i, c in enumerate(s):
        d += (c in "([{") - (c in ")]}")
        if c == "," and d == 0:
            out.append(s[last:i].strip())
            last = i + 1
    out.append(s[last:].strip())
    return out


def launches(s, first_id):
    ids = [first_id]
    while True:
        b = blank_comments(s)
        p = b.find("<<<")
        if p < 0:
            return s
        q = b.index(">>>", p)
        cfg = split(b[p + 3:q])
        cfg += ["0"] * (3 - len(cfg)) + ["nullptr"] if len(cfg) < 4 else []
        j = p
        while b[j - 1].isspace():
            j -= 1
        k = j
        if b[k - 1] == ")":        # (cond ? k1 : k2)<<<...>>>
            d = 0
            while True:
                k -= 1
                d += (b[k] == ")") - (b[k] == "(")
                if d == 0:
                    break
            name = b[k + 1:j - 1]
        else:                      # kernel name with optional template arguments
            if b[k - 1] == ">":
                d = 0
                while True:
                    k -= 1
                    d += (b[k] == ">") - (b[k] == "<")
                    if d == 0:
                        break
            k = re.search(r"[\w:]+$", b[:k]).start()
            name = b[k:j]
            local = list(re.finditer(rf"\bauto\s+{re.escape(name)}\s*=\s*([^;]+);", b[:k]))
            if local:              # auto kern = <kernel>; the device needs the function, not a pointer
                name = local[-1].group(1)
        o = b.index("(", q)
        e = close(b, o + 1, "(", ")")
        args = b[o + 1:e - 1].strip()

        def one(n):
            n = re.sub(r"^\w+", lambda m: SYCL_KERNELS.get(m.group(0), m.group(0)), n.strip())
            ids[0] += 1   # makes the kernel name unique, see syclrt::launch
            opt = LARGE_GRF.get(re.match(r"\w+", n).group(0), "")
            return (f"syclrt::launch<{ids[0]}{opt}>({', '.join(cfg[:4])}, {n}, [](auto... a_) {{ {n}(a_...); }}"
                    + (f", {args}" if args else "") + ")")
        t = re.match(r"(.*?)\?(.*):(.*)$", name.replace("::", "\0"), re.S)
        if t:
            c, x, y = (g.strip().replace("\0", "::") for g in t.groups())
            call = f"(({c}) ? {one(x)} : {one(y)})"
        else:
            call = one(name)
        s = s[:k] + call + "\n" * s[k:e].count("\n") + s[e:]


def template_sized(b, pos, dims):
    """True if an array extent names a parameter of the template the declaration at pos belongs to."""
    f = b.rfind("__global__", 0, pos)
    t = re.search(r"template\s*<([^<>]*)>\s*$", b[:f])
    if not t:
        return False
    names = [p.split()[-1] for p in t.group(1).split(",")]
    names += re.findall(r"constexpr\s+int\s+(\w+)\s*=", b[f:pos])   # local constants of a template
    return any(re.search(rf"\b{n}\b", dims) for n in names)


def shared(s):
    b = blank_comments(s)
    out, last = [], 0
    for m in re.finditer(r"(extern\s+)?__shared__\s+([^;]+);", b):
        decl = m.group(2).strip()
        t = re.match(r"((?:typename\s+)?(?:unsigned\s+long\s+long|long\s+long|signed\s+char|unsigned|[\w:]+))\s+(.*)", decl, re.S)
        typ, rest = t.group(1), t.group(2)
        r = ""
        for v in split(rest):
            n = re.match(r"(\w+)(.*)", v, re.S)
            name, dims = n.group(1), n.group(2).strip()
            if m.group(1):
                r += f"{typ}* {name} = static_cast<{typ}*>(syclrt::sx::get_work_group_scratch_memory()); "
            elif template_sized(b, m.start(), dims):   # icpx rejects a static of dependent type in a kernel
                r += (f"{typ} (&{name}){dims} = *sycl::ext::oneapi::group_local_memory_for_overwrite<{typ}{dims}>"
                      "(syclrt::tw::get_work_group<3>()); ")
            else:
                r += f"static syclrt::sx::work_group_static<{typ}{dims}> {name}_wgs; {typ} (&{name}){dims} = {name}_wgs; "
        out.append(s[last:m.start()] + r)
        last = m.end()
    return "".join(out) + s[last:]


def symbols(s):
    b = blank_comments(s)
    names = []
    out, last = [], 0
    for m in re.finditer(r"^(?:__constant__|__device__)\s+(double|int|float|signed char)\s+(\w+)\s*(\[[^;=]*\])?\s*(?:=\s*([^;]+))?;", b, re.M):
        typ, name, dims, val = m.group(1), m.group(2), m.group(3) or "", m.group(4)
        names.append(name)
        r = f"static syclrt::sx::device_global<{typ}{dims}> {name}_dg;"
        if val:
            r += (f" static const {typ} {name}_v0{dims} = {val};"
                  f" static syclrt::GlobalInit {name}_in(syclrt::init_global<{name}_dg, {typ}{dims}>, &{name}_v0);")
        out.append(s[last:m.start()] + r)
        last = m.end()
    s = "".join(out) + s[last:]
    for n in names:
        s = re.sub(rf"(cudaMemcpy(?:To|From)Symbol(?:Async)?\((?:&?\w+\s*,\s*)?){n}\b", rf"\1{n}_dg", s)
        s = re.sub(rf"\b{n}\b", f"({n}_dg.get())", s)
    s = re.sub(r"cudaMemcpyFromSymbol\((&?\w+), (\w+), ", r"syclrt::from_symbol(\1, \2, ", s)
    s = re.sub(r"cudaMemcpyFromSymbolAsync\((.*?)\);", r"syclrt::from_symbol(\1, true);", s)
    return s


def main():
    src, dst = sys.argv[1:3]
    s = open(src, encoding="utf-8").read()
    s = symbols(shared(launches(s, zlib.crc32(os.path.basename(src).encode()) % 100000 * 1000)))
    keys = sorted(RENAME, key=len, reverse=True)
    rx = re.compile(r"(?<![\w:.>])(" + "|".join(re.escape(k) for k in keys) + r")(?!\w)")
    s = rx.sub(lambda m: RENAME[m.group(1)], s)
    if os.path.basename(src).startswith("qm_gpu_"):   # plugins are loaded with RTLD_GLOBAL: own entry points and namespaces
        s = s.replace("curcuma_cuda_", "curcuma_sycl_").replace('"cuda:"', '"sycl:"')
        s = re.sub(r"\b(qmgpu|qmgpu_emu)\b", r"\1_sycl", s)
    with open(dst, "w", encoding="utf-8") as f:
        f.write(f"// Generated by scripts/cuda2sycl.py from {src} - do not edit.\n#line 1 \"{src}\"\n" + s)


if __name__ == "__main__":
    main()
