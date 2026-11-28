#!/usr/bin/env python3
"""Guard against the committed tables drifting out of step with the code.

Recomputes every scenario in nmd_results.tsv from the Ensembl CDS and compares
it against the committed numbers, then re-derives the headline position counts
from catalogue_seed.tsv. Prints how many comparisons it actually made and exits
non-zero on the first mismatch.

The count matters: a check that silently compares nothing looks like a pass.
That happened once in this project, which is why this script reports it.

Usage:  python3 verify.py
"""
import csv, json, pathlib, subprocess, sys, time
from collections import Counter

from nmd_core import (load, junctions, translate_from, ptc_of_frameshift,
                      nmd_call, mutant_junctions, CODON, AA3)

TRANSCRIPTS = {"BUB1B": "ENST00000287598", "CEP57": "ENST00000325542",
               "TRIP13": "ENST00000166345"}
BASE = "https://rest.ensembl.org"


def ensure_ref():
    """Fetch the pinned transcripts if ref/ is absent. Nothing is bundled."""
    pathlib.Path("ref").mkdir(exist_ok=True)
    for g, t in TRANSCRIPTS.items():
        for url, out in (
            (f"{BASE}/lookup/id/{t}?expand=1;content-type=application/json", f"ref/{g}_lookup.json"),
            (f"{BASE}/sequence/id/{t}?type=cds;content-type=text/x-fasta",   f"ref/{g}_cds.fa"),
        ):
            p = pathlib.Path(out)
            if p.exists() and p.stat().st_size:
                continue
            for attempt in range(1, 4):
                r = subprocess.run(["curl", "-sS", "--fail", "-m", "90", "-o", out, url],
                                   capture_output=True, text=True)
                if r.returncode == 0 and p.stat().st_size:
                    break
                p.unlink(missing_ok=True)
                if attempt == 3:
                    sys.exit(f"could not fetch {url} - Ensembl REST may be down; retry later")
                time.sleep(2 ** attempt)


ensure_ref()
G = {g: load(g) for g in TRANSCRIPTS}
J = {g: junctions(G[g][1]) for g in G}

NONSENSE = [("BUB1B", "c.580C>T", 194), ("BUB1B", "c.670C>T", 224),
            ("CEP57", "c.241C>T", 81), ("CEP57", "c.312T>G", 104),
            ("CEP57", "c.451C>T", 151), ("CEP57", "c.523C>T", 175),
            ("CEP57", "c.778A>T", 260), ("CEP57", "c.973C>T", 325),
            ("CEP57", "c.1015C>T", 339), ("CEP57", "c.1117C>T", 373),
            ("TRIP13", "c.1060C>T", 354)]

FRAMESHIFT = [("BUB1B", "c.1833delT", 1833, 1, ""),
              ("BUB1B", "c.2211_2212insGTTA", 2211, 0, "GTTA"),
              ("BUB1B", "c.826delG", 826, 1, ""),
              ("BUB1B", "c.498_505delAAACTTTA", 498, 8, ""),
              ("CEP57", "c.520_521delGA", 520, 2, ""),
              ("CEP57", "c.915_925dup11", 925, 0, "CAATGTTCAGC"),
              ("CEP57", "c.679delA", 679, 1, "")]

b, c57, t = G["BUB1B"][0], G["CEP57"][0], G["TRIP13"][0]
SPLICE = [
    ("BUB1B",  "IVS10-1G>T (= c.1402-1G>T)", b[:1401] + b[1517:],        dict(skip_exon_start=1402)),
    ("BUB1B",  "c.1402-5A>G",                b[:1401] + "ACAG" + b[1401:], dict(edit_pos=1402, delta=+4)),
    ("BUB1B",  "AluYa5 intron 8",            b[:1058] + b[1288:],        dict(skip_exon_start=1059)),
    ("TRIP13", "c.673-1G>C",                 t[:672] + t[674:],          dict(edit_pos=673, delta=-2)),
    ("CEP57",  "c.382+2T>C",                 c57[:202] + c57[382:],      dict(skip_exon_start=203)),
]

rows = {(r["gene"], r["allele"]): r
        for r in csv.DictReader(open("nmd_results.tsv"), delimiter="\t")}
assert len(rows) == 24, f"nmd_results.tsv holds {len(rows)} scenarios, expected 24"

fails, n_codon, n_dist, n_struct = [], 0, 0, 0


def codon_of(row):
    v = (row["ptc_codon"] or "").replace("codon", "").strip()
    return int(v) if v.isdigit() else None


def check(gene, allele, ptc_codon, dist):
    global n_codon, n_dist
    row = rows.get((gene, allele))
    if row is None:
        fails.append(f"{gene} {allele}: absent from nmd_results.tsv")
        return
    want_codon = codon_of(row)
    if want_codon is not None:
        n_codon += 1
        if want_codon != ptc_codon:
            fails.append(f"{gene} {allele}: PTC codon {ptc_codon} computed, table says {want_codon}")
    want_dist = (row["dist_to_last_junction_nt"] or "").strip()
    if want_dist not in ("", "n/a", "-"):
        n_dist += 1
        if int(want_dist) != dist:
            fails.append(f"{gene} {allele}: distance {dist:+d} computed, table says {want_dist}")


for gene, allele, codon in NONSENSE:
    cds = G[gene][0]
    ref = CODON.get(cds[(codon - 1) * 3:(codon - 1) * 3 + 3], "X")
    if ref == "X" or AA3.get(ref) is None:
        fails.append(f"{gene} {allele}: codon {codon} does not read as a codon")
    ptc = (codon - 1) * 3 + 1
    check(gene, allele, codon, J[gene][-1] - ptc)

for gene, allele, pos, dele, ins in FRAMESHIFT:
    cds = G[gene][0]
    first, ptc_codon, ptc_pos, _ = ptc_of_frameshift(cds, pos, dele, ins)
    delta = len(ins) - dele
    Jm, n_mut = mutant_junctions(G[gene][1], edit_pos=pos, delta=delta)
    assert n_mut == len(cds) + delta, f"{allele}: mutant transcript length mismatch"
    check(gene, allele, ptc_codon, Jm[-1] - ptc_pos)

for gene, allele, mut, kw in SPLICE:
    cds, lens = G[gene]
    dlen = len(mut) - len(cds)
    fc = next((i // 3 + 1 for i in range(min(len(cds), len(mut))) if cds[i] != mut[i]), None)
    aas, stop_i = translate_from(mut, (fc - 1) * 3)
    normal_stop = stop_i is not None and stop_i + 3 == len(mut)
    row = rows[(gene, allele)]
    if dlen % 3 == 0 and normal_stop:                      # in frame, no PTC
        n_struct += 1
        if "NO PTC" not in row["ptc_codon"].upper():
            fails.append(f"{gene} {allele}: computed in-frame with no PTC, table says {row['ptc_codon']!r}")
        continue
    Jm, n_mut = mutant_junctions(lens, **kw)
    assert n_mut == len(mut), f"{allele}: mutant length {len(mut)} != {n_mut} from mutant_junctions"
    check(gene, allele, fc + len(aas) - 1, Jm[-1] - (stop_i + 1))

# the one scenario deliberately carried as unresolved
unres = rows[("BUB1B", "c.1288+5G>A")]
n_struct += 1
if "UNRESOLVED" not in unres["nmd_prediction"].upper():
    fails.append(f"BUB1B c.1288+5G>A: table no longer carries it as unresolved")

# headline position counts, re-derived from the seed table
ALIAS = {"c.IVS10-5A>G": "c.1402-5A>G", "IVS10-5A>G": "c.1402-5A>G",
         "c.IVS10-1G>T": "c.1402-1G>T", "IVS10-1G>T (= c.1402-1G>T)": "c.1402-1G>T"}
recs = [a for a in csv.DictReader(
            [l for l in open("catalogue_seed.tsv") if not l.startswith("#")], delimiter="\t")
        if a.get("gene")]
excluded = [a for a in recs
            if "misassigned" in (a.get("source") or "")
            or "DO NOT COUNT" in (a.get("source") or "").upper()
            or "see rows above" in (a.get("protein_published") or "")]
keys = set()
for a in recs:
    if a in excluded:
        continue
    al = (a["allele_published"] or "-").strip()
    al = ALIAS.get(al, al)
    keys.add((a["gene"], al if al != "-" else "PROT:" + (a["protein_published"] or "").strip()))
unresolved = {k for k in keys if "unknown" in k[1].lower() or "no transcript" in k[1].lower()}
by_gene = dict(Counter(g for g, _ in keys))

EXPECT = {"records": 46, "positions": 42, "variant": 41,
          "by_gene": {"BUB1B": 26, "CEP57": 14, "TRIP13": 2}}
got = {"records": len(recs), "positions": len(keys),
       "variant": len(keys) - len(unresolved), "by_gene": by_gene}
for k, v in EXPECT.items():
    if got[k] != v:
        fails.append(f"catalogue {k}: {got[k]} derived, memo states {v}")

print(f"compared {n_codon} PTC codons and {n_dist} distances against nmd_results.tsv,"
      f" plus {n_struct} structural calls")
print(f"catalogue: {got['records']} source records -> {got['positions']} positions"
      f" ({got['variant']} variant), by gene {got['by_gene']}")
assert n_codon >= 22 and n_dist >= 22, (
    f"only {n_codon} codon and {n_dist} distance comparisons were made - the check "
    f"did not cover the table, so a pass here would mean nothing")
if fails:
    print(f"\nFAILED ({len(fails)}):")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all checks passed")
