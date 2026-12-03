#!/usr/bin/env python3
"""Write one FunSeq2 BED per donor, in two coordinate conventions.

  asis : what GECCO src/process_SSMs.py wrote from ICGC SSMs: chromosome_start and
         chromosome_end copied verbatim (1-based, start == end for an SNV)
  fixed: proper 0-based BED (start = pos - 1, end = pos)

REF is checked against hg19 first; mismatching records are dropped.
Usage: donor_beds.py snv_hg19.tsv hg19.fasta hg19.fasta.fai donor_filter.tsv rna_patients.txt pilot_n
pilot_n = 0 keeps every donor; otherwise pilot_n donors with RNA, spread over sources."""
import os
import sys
from collections import defaultdict

src, fasta, fai, dfilt, rna_file, pilot_n = sys.argv[1:7]
pilot_n = int(pilot_n)

idx = {}
for line in open(fai):
    name, length, offset, lb, lbytes = line.split("\t")[:5]
    idx[name] = (int(length), int(offset), int(lb), int(lbytes))


def load(chrom):
    name = chrom if chrom in idx else "chr" + chrom
    length, offset, lb, lbytes = idx[name]
    nlines = (length + lb - 1) // lb
    with open(fasta, "rb") as f:
        f.seek(offset)
        raw = f.read(nlines * lbytes)
    return raw.replace(b"\n", b"").replace(b"\r", b"")[:length].upper()


rna = {l.strip() for l in open(rna_file) if l.strip()}
donors = {}
hdr = None
for line in open(dfilt):
    p = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = p
        continue
    r = dict(zip(hdr, p))
    if r["keep"] == "TRUE":
        donors[r["gecco_id"]] = (r["donor"], r["source"])

if pilot_n > 0:
    by_src = defaultdict(list)
    for g, (pt, s) in sorted(donors.items()):
        if pt in rna:
            by_src[s].append(g)
    chosen, i = [], 0
    while len(chosen) < pilot_n and any(by_src.values()):
        for s in sorted(by_src):
            if by_src[s] and len(chosen) < pilot_n:
                chosen.append(by_src[s].pop(0))
        i += 1
    use = set(chosen)
else:
    use = set(donors)

rows = defaultdict(list)
for line in open(src):
    p = line.rstrip("\n").split("\t")
    if p[0] == "donor" or p[0] not in use:
        continue
    rows[p[1]].append(p)

os.makedirs("beds_asis", exist_ok=True)
os.makedirs("beds_fixed", exist_ok=True)
out = {m: defaultdict(list) for m in ("asis", "fixed")}
n = {"in": 0, "kept": 0, "ref_mismatch": 0}
for chrom in sorted(rows):
    seq = load(chrom)
    for d, c, pos, ref, alt in rows[chrom]:
        n["in"] += 1
        pos = int(pos)
        if seq[pos - 1:pos].decode() != ref:
            n["ref_mismatch"] += 1
            continue
        n["kept"] += 1
        out["asis"][d].append(f"chr{c}\t{pos}\t{pos}\t{ref}\t{alt}")
        out["fixed"][d].append(f"chr{c}\t{pos - 1}\t{pos}\t{ref}\t{alt}")
    del seq

for m in out:
    for d, lines in out[m].items():
        with open(f"beds_{m}/{d}.bed", "w") as o:
            o.write("\n".join(sorted(set(lines))) + "\n")

with open("donors_used.tsv", "w") as o:
    o.write("gecco_id\tpatient\tsource\thas_rna\tn_snv\n")
    for g in sorted(use):
        pt, s = donors[g]
        o.write(f"{g}\t{pt}\t{s}\t{pt in rna}\t{len(out['fixed'].get(g, []))}\n")
with open("ref_check.tsv", "w") as o:
    for k, v in n.items():
        o.write(f"{k}\t{v}\n")
print(n, "donors", len(use))
