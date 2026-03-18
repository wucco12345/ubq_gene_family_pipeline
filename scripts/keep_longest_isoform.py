#!/usr/bin/env python3
import re
import sys

if len(sys.argv) != 3:
    print("Usage: python keep_longest_isoform.py input.fa output.fa", file=sys.stderr)
    sys.exit(1)

infile = sys.argv[1]
outfile = sys.argv[2]

def parse_fasta(path):
    name = None
    seq = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
        if name is not None:
            yield name, "".join(seq)

def locus_id(header):
    # header examples:
    # AT|AT1G01260.1
    # OSJ|LOC_Os01g01600.1
    # ZM|GRMZM2G114873_P01
    # TA|TRAES3BF011300020CFD_t1
    # PH|PH01000002G3170

    parts = header.split("|", 1)
    if len(parts) == 2:
        sp, gid = parts
    else:
        sp = "UNK"
        gid = header

    gid0 = gid

    # Arabidopsis / rice like .1 .2 .3 isoforms
    gid0 = re.sub(r"\.\d+$", "", gid0)

    # maize like _P01 _P02
    gid0 = re.sub(r"_P\d+$", "", gid0)

    # wheat like _t1 _t2
    gid0 = re.sub(r"_t\d+$", "", gid0)

    return f"{sp}|{gid0}"

best = {}
order = []

for header, seq in parse_fasta(infile):
    locus = locus_id(header)
    seqlen = len(seq)

    if locus not in best:
        best[locus] = (header, seq, seqlen)
        order.append(locus)
    else:
        old_header, old_seq, old_len = best[locus]
        if seqlen > old_len:
            best[locus] = (header, seq, seqlen)

with open(outfile, "w") as out:
    for locus in order:
        header, seq, seqlen = best[locus]
        out.write(f">{header}\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i:i+60] + "\n")
