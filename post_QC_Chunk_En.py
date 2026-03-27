#!/usr/bin/env python3
import sys, gzip, io, argparse, re, math
from typing import Dict, Tuple, Optional, List

# -------------------- I/O helpers --------------------
def open_any_reader(path: str):
    if path == "-" or path is None:
        return sys.stdin
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")

def open_any_writer(path: str):
    if path == "-" or path is None:
        return sys.stdout
    # buffered text writer for speed; level=5 is a good speed/size tradeoff
    if path.endswith(".gz"):
        gz = gzip.open(path, "wt", compresslevel=5)
        return gz
    return open(path, "w")

# -------------------- parsing helpers --------------------
def parse_info(info_str: str) -> Dict[str, str]:
    # key1=val1;key2=val2;...
    out = {}
    for kv in info_str.split(";"):
        if not kv:
            continue
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k.strip()] = v.strip()
    return out

def parse_float_safe(x: str) -> Optional[float]:
    try:
        return float(x)
    except:
        return None

# -------- HWE exact test (Wigginton et al., 2005), mid-p --------
def hwe_pvalue(obs_hom1: int, obs_het: int, obs_hom2: int) -> float:
    # Arrange so homc = rarer homozygote
    obs_homc = min(obs_hom1, obs_hom2)
    obs_homo = max(obs_hom1, obs_hom2)
    obs_heto = obs_het
    n = obs_homc + obs_homo + obs_heto
    if n == 0:
        return 1.0
    rare = 2 * obs_homc + obs_heto
    mid = int(rare * (2 * n - rare) / (2 * n))
    if (rare % 2) ^ (mid % 2):
        mid += 1

    prob_mid = 1.0
    p_total = prob_mid  # not used later but kept to mirror standard derivation

    # left tail
    prob = prob_mid
    i = mid
    while i > 0:
        prob *= i * (i - 1) / (4.0 * (((rare - i) // 2) + 1) * ((((2 * n - rare) - i) // 2) + 1))
        p_total += prob
        i -= 2

    # right tail
    prob = prob_mid
    i = mid
    while i <= rare - 2:
        prob *= ((((rare - i) // 2) * (((2 * n - rare) - i) // 2)) * 4.0) / ((i + 2) * (i + 1))
        p_total += prob
        i += 2

    # mid-p tail: sum of probabilities <= prob_mid
    tail = 0.0
    prob = prob_mid
    tail += prob

    probL = prob_mid
    j = mid
    while j > 0:
        probL *= j * (j - 1) / (4.0 * (((rare - j) // 2) + 1) * ((((2 * n - rare) - j) // 2) + 1))
        if probL <= prob_mid + 1e-15:
            tail += probL
        j -= 2

    probR = prob_mid
    k = mid
    while k <= rare - 2:
        probR *= ((((rare - k) // 2) * (((2 * n - rare) - k) // 2)) * 4.0) / ((k + 2) * (k + 1))
        if probR <= prob_mid + 1e-15:
            tail += probR
        k += 2

    return min(1.0, tail)

def infer_genotype_counts(parts: list, col_idx: dict, controls: bool = True) -> Optional[Tuple[int,int,int]]:
    # Controls_* vs Cases_* columns
    if controls:
        ref_col = col_idx.get("Controls_Ref")
        het_col = col_idx.get("Controls_Het")
        alt_col = col_idx.get("Controls_Alt")
    else:
        ref_col = col_idx.get("Cases_Ref")
        het_col = col_idx.get("Cases_Het")
        alt_col = col_idx.get("Cases_Alt")

    if ref_col is not None and het_col is not None and alt_col is not None:
        if ref_col < len(parts) and het_col < len(parts) and alt_col < len(parts):
            try:
                return (
                    int(float(parts[ref_col])),
                    int(float(parts[het_col])),
                    int(float(parts[alt_col]))
                )
            except:
                return None
    return None

def infer_counts_from_info(info: Dict[str,str]) -> Optional[Tuple[int,int,int]]:
    # Try several key triplets
    for a,b,c in [
        ("N_HOMREF","N_HET","N_HOMALT"),
        ("OBS_HOM1","OBS_HET","OBS_HOM2"),
        ("hom_ref","het","hom_alt"),
    ]:
        if a in info and b in info and c in info:
            try:
                return (int(float(info[a])), int(float(info[b])), int(float(info[c])))
            except:
                return None
    return None

def emac_from_fields(aaf: Optional[float], n_eff: Optional[float]) -> Optional[float]:
    if aaf is None or n_eff is None:
        return None
    maf = aaf if aaf <= 0.5 else 1.0 - aaf
    return 2.0 * n_eff * maf

# -------------------- core filtering --------------------
def process_block(
    lines: List[str],
    cols: List[str],
    col_idx: dict,
    args,
    id_i: Optional[int],
    aaf_i: Optional[int],
    n_i: Optional[int],
    neff_i: Optional[int],
    info_i: Optional[int],
    debug_offset: int,
) -> Tuple[List[str], int, int, int]:
    out_lines = []
    filtered_emac = 0
    filtered_hwe = 0
    kept = 0

    for i, line in enumerate(lines, start=1):
        s = line.rstrip("\n")
        if not s:
            continue
        parts = s.split("\t")
        info = {}
        if info_i is not None and info_i < len(parts):
            info = parse_info(parts[info_i])

        # HWE
        hwe_p = parse_float_safe(info["HWE"]) if "HWE" in info else None
        if hwe_p is None:
            counts = infer_genotype_counts(parts, col_idx, controls=args.use_controls)
            if counts is None:
                counts = infer_counts_from_info(info)
            if counts:
                homref, het, homalt = counts
                hwe_p = hwe_pvalue(homref, het, homalt)

        # EMAC
        if args.use_mac_from_info and "MAC" in info:
            emac = parse_float_safe(info["MAC"])
        elif "EMAC" in info:
            emac = parse_float_safe(info["EMAC"])
        else:
            aaf = parse_float_safe(parts[aaf_i]) if (aaf_i is not None and aaf_i < len(parts)) else None
            # prefer N_eff if provided
            neff = None
            if neff_i is not None and neff_i < len(parts):
                neff = parse_float_safe(parts[neff_i])
            elif n_i is not None and n_i < len(parts):
                neff = parse_float_safe(parts[n_i])
            emac = emac_from_fields(aaf, neff)

        pass_hwe  = (hwe_p is not None) and (hwe_p >= args.hwe_minp)
        pass_emac = (emac is not None) and (emac >= args.emac_min)

        # early debug for first few records overall
        global_idx = debug_offset + i
        if global_idx <= args.debug_n:
            vid = parts[id_i] if (id_i is not None and id_i < len(parts)) else "N/A"
            sys.stderr.write(
                f"Variant {global_idx} ({vid}): EMAC={emac} pass={pass_emac} | HWE p={hwe_p} pass={pass_hwe}\n"
            )

        if not pass_emac: filtered_emac += 1
        if not pass_hwe:  filtered_hwe += 1

        if pass_emac and pass_hwe:
            out_lines.append(s)
            kept += 1

    return out_lines, kept, filtered_emac, filtered_hwe

# -------------------- main --------------------
def main():
    ap = argparse.ArgumentParser(description="Post-filter REGENIE-like TSV by EMAC and HWE p-value (chunked, fast I/O)")
    ap.add_argument("--in", dest="inp", default="-", help="Input TSV/TSV.GZ (with header), or '-' for stdin")
    ap.add_argument("--out", dest="out", default="-", help="Output TSV/TSV.GZ or '-' for stdout")
    ap.add_argument("--emac-min", type=float, default=100.0, help="Minimum EMAC (default 100)")
    ap.add_argument("--hwe-minp", type=float, default=1e-12, help="Minimum HWE p-value (default 1e-12)")
    ap.add_argument("--id-col", default="Name", help="Variant ID column (default: Name)")
    ap.add_argument("--aaf-col", default="AAF", help="ALT/effect allele frequency column (default: AAF)")
    ap.add_argument("--n-col", default="Num_Cases", help="Sample size column (default: Num_Cases)")
    ap.add_argument("--neff-col", default=None, help="Effective N column if available (preferred over --n-col)")
    ap.add_argument("--info-col", default="Info", help="INFO key=val;... column (default: Info)")
    ap.add_argument("--use-controls", action="store_true", help="Use Controls_* genotype counts (else Cases_*)")
    ap.add_argument("--use-mac-from-info", action="store_true", help="Use MAC from INFO if present (skips EMAC calc)")
    ap.add_argument("--chunksize", type=int, default=100_000, help="Lines per block (default: 100000)")
    ap.add_argument("--progress-every", type=int, default=1_000_000, help="Report progress every N lines (default: 1e6; 0 disables)")
    ap.add_argument("--debug-n", type=int, default=3, help="Print debug for first N variants (default: 3)")
    args = ap.parse_args()

    inp = open_any_reader(args.inp)
    out = open_any_writer(args.out)

    header = inp.readline().rstrip("\n")
    if not header:
        sys.stderr.write("Error: empty file or missing header\n")
        if out is not sys.stdout:
            out.close()
        return

    cols = header.split("\t")
    col_idx = {c:i for i,c in enumerate(cols)}

    id_i   = col_idx.get(args.id_col, None)
    aaf_i  = col_idx.get(args.aaf_col, None)
    n_i    = col_idx.get(args.n_col, None)
    neff_i = col_idx.get(args.neff_col, None) if args.neff_col else None
    info_i = col_idx.get(args.info_col, None)

    if id_i is None:   sys.stderr.write(f"⚠️ Column '{args.id_col}' not found\n")
    if aaf_i is None:  sys.stderr.write(f"⚠️ Column '{args.aaf_col}' not found\n")
    if n_i is None and neff_i is None:
        sys.stderr.write(f"⚠️ Neither '{args.n_col}' nor '--neff-col' provided; EMAC may be unavailable\n")
    if info_i is None: sys.stderr.write(f"⚠️ Column '{args.info_col}' not found (HWE/EMAC via INFO unavailable)\n")

    sys.stderr.write(f"Detected columns: {', '.join(cols)}\n")
    sys.stderr.write(f"Filters: EMAC >= {args.emac_min}, HWE p-value >= {args.hwe_minp}\n\n")

    # Write header through
    print(header, file=out)

    kept = 0
    total = 0
    filtered_emac = 0
    filtered_hwe = 0

    block: List[str] = []
    debug_offset = 0

    def flush_block(block_lines: List[str], debug_offset: int):
        nonlocal kept, filtered_emac, filtered_hwe
        out_lines, k, fe, fh = process_block(
            block_lines, cols, col_idx, args, id_i, aaf_i, n_i, neff_i, info_i, debug_offset
        )
        if out_lines:
            out.write("\n".join(out_lines))
            out.write("\n")
        kept += k
        filtered_emac += fe
        filtered_hwe += fh

    for line in inp:
        block.append(line)
        total += 1
        if args.progress_every and (total % args.progress_every == 0):
            sys.stderr.write(f"[post_QC] {total:,} lines read…\n")
        if len(block) >= args.chunksize:
            flush_block(block, debug_offset)
            debug_offset += len(block)
            block = []

    if block:
        flush_block(block, debug_offset)

    if out is not sys.stdout:
        out.close()

    sys.stderr.write(f"\n{'='*60}\n")
    sys.stderr.write(f"Filtering stats:\n")
    sys.stderr.write(f"  Total variants: {total}\n")
    sys.stderr.write(f"  Filtered (EMAC < {args.emac_min}): {filtered_emac}\n")
    sys.stderr.write(f"  Filtered (HWE p < {args.hwe_minp}): {filtered_hwe}\n")
    sys.stderr.write(f"  Kept variants: {kept}\n")
    sys.stderr.write(f"  Retention rate: {100*kept/total:.2f}%\n")
    sys.stderr.write(f"{'='*60}\n")

if __name__ == "__main__":
    main()

