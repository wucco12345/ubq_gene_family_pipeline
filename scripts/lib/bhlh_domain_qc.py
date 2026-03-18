#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

HYDRO = set("AILMFWVY")
BASIC = set("RK")


def str2bool(x):
    if isinstance(x, bool):
        return x
    s = str(x).strip().lower()
    return s in ("1", "true", "yes", "y", "on")


def read_fasta(path):
    seqs = {}
    sid = None
    buf = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if sid is not None:
                    seqs[sid] = "".join(buf)
                sid = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if sid is not None:
            seqs[sid] = "".join(buf)
    return seqs


def parse_pfam(path, pf_acc, evalue_max, protein_col, acc_col, ali_from_col, ali_to_col, ie_col):
    hits = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            need = max(protein_col, acc_col, ali_from_col, ali_to_col, ie_col)
            if len(parts) < need:
                continue

            acc = parts[acc_col - 1].strip()
            if not acc.startswith(pf_acc):
                continue

            try:
                ie = float(parts[ie_col - 1])
            except ValueError:
                continue
            if ie > evalue_max:
                continue

            pid = parts[protein_col - 1].strip()
            try:
                s = int(float(parts[ali_from_col - 1]))
                e = int(float(parts[ali_to_col - 1]))
            except ValueError:
                continue

            if s > e:
                s, e = e, s

            hits.setdefault(pid, []).append((s, e, ie, acc))
    return hits


def parse_interpro(path):
    support = {}
    conflict = {}
    if not path or not Path(path).exists():
        return support, conflict

    positive_keywords = ("bhlh", "helix-loop-helix", "hlh")
    conflict_keywords = (
        "myb", "ap2", "erf", "nac", "wrky", "mads", "tcp",
        "bzip", "homeobox", "c2h2", "zinc finger", "kinase",
        "nb-arc", "leucine-rich repeat", "lrr"
    )

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 13:
                continue

            pid = parts[0].strip()
            sig_desc = parts[5].strip().lower() if len(parts) > 5 else ""
            ipr_desc = parts[12].strip().lower() if len(parts) > 12 else ""
            txt = sig_desc + " " + ipr_desc

            if any(k in txt for k in positive_keywords):
                support[pid] = True

            if any(k in txt for k in conflict_keywords) and not any(k in txt for k in positive_keywords):
                conflict[pid] = True

    return support, conflict


def domain_features(seq, start, end):
    dom = seq[start - 1:end]
    dom_span = len(dom)

    basic_region = dom[:17] if len(dom) >= 17 else dom
    rk = sum(1 for aa in basic_region if aa in BASIC)

    has_E = "E" in dom
    has_L = "L" in dom

    hydro_ratio = 0.0
    if dom:
        hydro_ratio = sum(1 for aa in dom if aa in HYDRO) / len(dom)

    return {
        "dom_seq": dom,
        "dom_span": dom_span,
        "rk_in_basic": rk,
        "has_E": has_E,
        "has_L": has_L,
        "hydro_ratio": round(hydro_ratio, 3),
    }


def choose_best_hit(seq, hit_list):
    best = None
    for s, e, ie, acc in hit_list:
        feat = domain_features(seq, s, e)
        rank = (
            feat["dom_span"],
            feat["rk_in_basic"],
            1 if feat["has_L"] else 0,
            1 if feat["has_E"] else 0,
            feat["hydro_ratio"],
            -ie,
        )
        row = {
            "start": s,
            "end": e,
            "ievalue": ie,
            "pf_acc": acc,
            **feat,
        }
        if best is None or rank > best["rank"]:
            best = {"rank": rank, **row}
    return best


def classify(
    prot_len,
    dom_span,
    rk,
    has_E,
    has_L,
    hydro_ratio,
    interpro_supported,
    interpro_conflict,
    cfg,
):
    if dom_span < cfg["extreme_min_dom_span"]:
        return "rejected", "extreme_short_domain_fragment"

    if prot_len < cfg["extreme_min_prot_len"]:
        return "rejected", "extreme_short_protein_truncation"

    if interpro_conflict:
        return "rejected", "interpro_conflict"

    high_interpro_ok = (interpro_supported or (not cfg["require_interpro_for_high_conf"]))

    if (
        high_interpro_ok
        and dom_span >= cfg["high_min_dom_span"]
        and rk >= cfg["high_min_rk"]
        and has_E
        and has_L
        and hydro_ratio >= cfg["high_min_hydro_ratio"]
        and prot_len >= cfg["high_min_prot_len"]
        and prot_len <= cfg["high_max_prot_len"]
    ):
        return "high_conf", "pfam+interpro+strict_canonical_bhlh"

    if (
        interpro_supported
        and dom_span >= cfg["amb_min_dom_span"]
        and rk >= cfg["amb_min_rk"]
        and has_E
        and has_L
        and hydro_ratio >= cfg["amb_min_hydro_ratio"]
    ):
        return "ambiguous", "interpro_supported_but_borderline_structure"

    if (
        cfg["allow_rescue_without_interpro"]
        and (not interpro_supported)
        and dom_span >= cfg["amb_min_dom_span"]
        and rk >= cfg["amb_min_rk"]
        and has_E
        and has_L
        and hydro_ratio >= cfg["amb_min_hydro_ratio"]
    ):
        return "ambiguous", "pfam_strong_but_no_interpro_support"

    return "rejected", "weak_domain_support"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteome", required=True)
    ap.add_argument("--pfam", required=True)
    ap.add_argument("--interpro", required=False, default="")
    ap.add_argument("--out", required=True)

    ap.add_argument("--pf_acc", default="PF00010")
    ap.add_argument("--evalue_max", type=float, default=1e-5)
    ap.add_argument("--protein_col", type=int, default=3)
    ap.add_argument("--acc_col", type=int, default=2)
    ap.add_argument("--ali_from_col", type=int, default=12)
    ap.add_argument("--ali_to_col", type=int, default=13)
    ap.add_argument("--ie_col", type=int, default=9)

    ap.add_argument("--extreme_min_dom_span", type=int, default=30)
    ap.add_argument("--extreme_min_prot_len", type=int, default=90)

    ap.add_argument("--amb_min_dom_span", type=int, default=40)
    ap.add_argument("--amb_min_rk", type=int, default=4)
    ap.add_argument("--amb_min_hydro_ratio", type=float, default=0.30)

    ap.add_argument("--high_min_dom_span", type=int, default=45)
    ap.add_argument("--high_min_rk", type=int, default=5)
    ap.add_argument("--high_min_prot_len", type=int, default=100)
    ap.add_argument("--high_max_prot_len", type=int, default=900)
    ap.add_argument("--high_min_hydro_ratio", type=float, default=0.34)

    ap.add_argument("--require_interpro_for_high_conf", default="true")
    ap.add_argument("--allow_rescue_without_interpro", default="false")

    args = ap.parse_args()

    seqs = read_fasta(args.proteome)
    hits = parse_pfam(
        args.pfam,
        pf_acc=args.pf_acc,
        evalue_max=args.evalue_max,
        protein_col=args.protein_col,
        acc_col=args.acc_col,
        ali_from_col=args.ali_from_col,
        ali_to_col=args.ali_to_col,
        ie_col=args.ie_col,
    )
    interpro_support, interpro_conflict = parse_interpro(args.interpro)

    cfg = {
        "extreme_min_dom_span": args.extreme_min_dom_span,
        "extreme_min_prot_len": args.extreme_min_prot_len,
        "amb_min_dom_span": args.amb_min_dom_span,
        "amb_min_rk": args.amb_min_rk,
        "amb_min_hydro_ratio": args.amb_min_hydro_ratio,
        "high_min_dom_span": args.high_min_dom_span,
        "high_min_rk": args.high_min_rk,
        "high_min_prot_len": args.high_min_prot_len,
        "high_max_prot_len": args.high_max_prot_len,
        "high_min_hydro_ratio": args.high_min_hydro_ratio,
        "require_interpro_for_high_conf": str2bool(args.require_interpro_for_high_conf),
        "allow_rescue_without_interpro": str2bool(args.allow_rescue_without_interpro),
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([
            "id",
            "prot_len",
            "pf00010_hit_count",
            "best_start",
            "best_end",
            "best_ievalue",
            "dom_span",
            "rk_in_basic",
            "has_E",
            "has_L",
            "hydro_ratio",
            "interpro_supported",
            "interpro_conflict",
            "best_domain_seq",
            "final_class",
            "final_reason",
        ])

        for pid in sorted(hits):
            if pid not in seqs:
                continue

            seq = seqs[pid]
            best = choose_best_hit(seq, hits[pid])

            final_class, final_reason = classify(
                prot_len=len(seq),
                dom_span=best["dom_span"],
                rk=best["rk_in_basic"],
                has_E=best["has_E"],
                has_L=best["has_L"],
                hydro_ratio=best["hydro_ratio"],
                interpro_supported=interpro_support.get(pid, False),
                interpro_conflict=interpro_conflict.get(pid, False),
                cfg=cfg,
            )

            w.writerow([
                pid,
                len(seq),
                len(hits[pid]),
                best["start"],
                best["end"],
                best["ievalue"],
                best["dom_span"],
                best["rk_in_basic"],
                str(best["has_E"]),
                str(best["has_L"]),
                best["hydro_ratio"],
                str(interpro_support.get(pid, False)),
                str(interpro_conflict.get(pid, False)),
                best["dom_seq"],
                final_class,
                final_reason,
            ])


if __name__ == "__main__":
    main()
