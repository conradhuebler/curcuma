#!/usr/bin/env python3
"""Per-kernel resource table of the ROCm objects (VGPR, spills, scratch, occupancy, LDS).

Claude Generated (Nov 30, 2026). Reads the log of a hipcc compile with
-Rpass-analysis=kernel-resource-usage and writes a markdown table to stdout.

Make the logs (one per object; take the hipcc line of the object from
release/CMakeFiles/curcuma_rocm.dir/build.make, append the flag, send stderr to <name>.log):

    hipcc <flags of build.make> -o /tmp/x.o -Rpass-analysis=kernel-resource-usage <file>.hip 2> <name>.log

Usage: rocm_resource_report.py LOGDIR NAME [NAME ...]   (NAME = log file stem, e.g. gfnff_rocm)
The occupancy column is the compiler's estimate from VGPR and LDS use, not a measurement.
"""
import re
import subprocess
import sys


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    logdir, names = sys.argv[1], sys.argv[2:]
    rows = []
    for b in names:
        cur = None
        for ln in open(f"{logdir}/{b}.log", errors="replace"):
            m = re.search(r"Function Name: (\S+)", ln)
            if m:
                cur = {"file": b, "mangled": m.group(1)}
                rows.append(cur)
                continue
            m = re.search(r"remark:\s+([A-Za-z ]+(?:\[[^\]]*\])?): (\d+) \[", ln)
            if m and cur is not None:
                cur[m.group(1).strip()] = int(m.group(2))
    dem = subprocess.run(["c++filt", "-p"], input="\n".join(r["mangled"] for r in rows),
                         capture_output=True, text=True).stdout.split("\n")
    out = []
    for r, d in zip(rows, dem):
        d = re.sub(r"^void ", "", d)
        d = re.sub(r"\s+\[clone.*$", "", d)
        out.append((r["file"], d, r.get("VGPRs", 0), r.get("VGPRs Spill", 0),
                    r.get("ScratchSize [bytes/lane]", 0), r.get("Occupancy [waves/SIMD]", 0),
                    r.get("LDS Size [bytes/block]", 0)))
    print("| Datei | Kernel | VGPR | Spill VGPR | Scratch B/Lane | Occupancy (Waves/SIMD) | LDS B/Block |")
    print("|---|---|---|---|---|---|---|")
    for o in sorted(out, key=lambda x: (x[0], x[5], -x[2], x[1])):
        print("| %s | `%s` | %d | %d | %d | %d | %d |" % o)
    print("kernels: %d, with spill or scratch: %d" % (len(out), sum(1 for o in out if o[3] > 0 or o[4] > 0)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
