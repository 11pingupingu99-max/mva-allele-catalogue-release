"""Apply QC + NMD prediction to every truncating MVA allele with a resolved CDS position."""
import sys
sys.path.insert(0, "/home/claude/mva")
from nmd_core import (load, junctions, translate_from, ptc_of_frameshift,
                      nmd_call, mutant_junctions, CODON, AA3)

G = {g: load(g) for g in ("BUB1B", "CEP57", "TRIP13")}
J = {g: junctions(G[g][1]) for g in G}

for g in G:
    cds, lens = G[g]
    print(f"{g}: CDS {len(cds)} nt, {len(lens)} coding exons, last junction at CDS {J[g][-1]}, "
          f"last exon {len(cds)-J[g][-1]} nt")
print()

# (gene, published c., published p., kind, pos, deleted, inserted)
NONSENSE = [
    ("BUB1B",  "c.580C>T",  "R194X",            194),
    ("BUB1B",  "c.670C>T",  "R224X",            224),
    ("CEP57",  "c.241C>T",  "p.R81X",            81),
    ("CEP57",  "c.312T>G",  "p.Tyr104*",        104),
    ("CEP57",  "c.451C>T",  "p.Arg151Ter",      151),
    ("CEP57",  "c.523C>T",  "p.Arg175Ter",      175),
    ("CEP57",  "c.778A>T",  "p.Lys260Ter",      260),
    ("CEP57",  "c.973C>T",  "p.Arg325Ter",      325),
    ("CEP57",  "c.1015C>T", "p.Arg339Ter",      339),
    ("CEP57",  "c.1117C>T", "p.Gln373Ter",      373),
    ("TRIP13", "c.1060C>T", "p.Arg354X",        354),
]
FRAMESHIFT = [
    ("BUB1B", "c.1833delT",            "F611fsX625",            1833, 1, ""),
    ("BUB1B", "c.2211_2212insGTTA",    "S738fsX753",            2211, 0, "GTTA"),
    ("BUB1B", "c.826delG",             "p.Asp276Metfs*21",       826, 1, ""),
    ("BUB1B", "c.498_505delAAACTTTA",  "(none given in source)",  498, 8, ""),
    ("CEP57", "c.520_521delGA",        "p.(Glu174ThrfsTer4)",    520, 2, ""),
    ("CEP57", "c.915_925dup11",        "p.(Leu309ProfsTer9)",    925, 0, "CAATGTTCAGC"),
    ("CEP57", "c.679delA",             "p.(Met227CysfsTer12)",   679, 1, ""),
    ("CEP57", "c.697delA",             "p.Lys235Argfs*31",       697, 1, ""),
]

print("=" * 108)
print("NONSENSE / STOP-GAIN")
print("=" * 108)
for g, c, p_pub, codon in NONSENSE:
    cds = G[g][0]
    ref = CODON.get(cds[(codon-1)*3:(codon-1)*3+3], "X")
    ptc_pos = (codon - 1) * 3 + 1
    call, dist, notes = nmd_call(ptc_pos, len(cds), J[g])
    ok = "OK " if AA3.get(ref, "?") in p_pub or ref in p_pub else "!! "
    print(f"{ok}{g:6s} {c:22s} published {p_pub:18s} ref codon {codon}={ref}({AA3.get(ref)})  "
          f"PTC@CDS {ptc_pos:5d}  d(last junction)={dist:+6d}  {call}")
    for n in notes:
        print(f"       note: {n}")

print()
print("=" * 108)
print("FRAMESHIFT / INDEL")
print("=" * 108)
for g, c, p_pub, pos, dele, ins in FRAMESHIFT:
    cds = G[g][0]
    first, ptc_codon, ptc_pos, fs_len = ptc_of_frameshift(cds, pos, dele, ins)
    ref = CODON.get(cds[(first-1)*3:(first-1)*3+3], "X")
    if ptc_codon is None:
        print(f"!! {g:6s} {c:24s} no in-frame stop found downstream")
        continue
    computed = f"p.{AA3.get(ref,'?')}{first}fsTer{fs_len}"
    # The margin is measured on the MUTANT transcript: an indel shifts every
    # exon-exon junction downstream of the edit.
    delta = len(ins) - dele
    Jm, n_mut = mutant_junctions(G[g][1], edit_pos=pos, delta=delta)
    call, _, notes = nmd_call(ptc_pos, n_mut, Jm)
    dist = Jm[-1] - ptc_pos
    print(f"   {g:6s} {c:24s} published {p_pub:24s}")
    print(f"          computed first affected codon {first} ({ref}/{AA3.get(ref)}), "
          f"PTC at codon {ptc_codon} (CDS {ptc_pos}), {computed}")
    print(f"          d(last junction)={dist:+6d}  {call}")
    for n in notes:
        print(f"          note: {n}")
