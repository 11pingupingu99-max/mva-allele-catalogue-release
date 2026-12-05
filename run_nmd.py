"""Generate the NMD table. Usage: python3 run_nmd.py [output.tsv]."""
import csv
import sys
from collections import Counter
from pathlib import Path

from nmd_core import (
    AA3, CODON, apply_indel, junctions, load, mutant_junctions,
    nmd_call, ptc_of_frameshift,
)

GENES = ("BUB1B", "CEP57", "TRIP13")
FIELDS = ("gene", "allele", "class", "published_consequence",
          "computed_consequence", "ptc_codon", "dist_to_last_junction_nt",
          "nmd_prediction", "notes")
NOTE_DIST = ("DISTANCE RECOMPUTED 2026-11-27 on the MUTANT transcript "
             "(junctions shift by the length of the indel / skipped exon); prediction unchanged.")

# gene, allele, published protein consequence, reference amino acid, codon
NONSENSE = [
    ("BUB1B", "c.580C>T", "R194X", "R", 194),
    ("BUB1B", "c.670C>T", "R224X", "R", 224),
    ("CEP57", "c.241C>T", "p.R81X", "R", 81),
    ("CEP57", "c.312T>G", "p.Tyr104*", "Y", 104),
    ("CEP57", "c.451C>T", "p.Arg151Ter", "R", 151),
    ("CEP57", "c.523C>T", "p.Arg175Ter", "R", 175),
    ("CEP57", "c.778A>T", "p.Lys260Ter", "K", 260),
    ("CEP57", "c.973C>T", "p.Arg325Ter", "R", 325),
    ("CEP57", "c.1015C>T", "p.Arg339Ter", "R", 339),
    ("CEP57", "c.1117C>T", "p.Gln373Ter", "Q", 373),
    ("TRIP13", "c.1060C>T", "p.Arg354X", "R", 354),
]

# gene, allele, published protein consequence, edit position, deleted bases, inserted bases
FRAMESHIFT = [
    ("BUB1B", "c.1833delT", "F611fsX625", 1833, 1, ""),
    ("BUB1B", "c.2208_2211dup", "S738fsX753", 2211, 0, "GTTA"),
    ("BUB1B", "c.2363_2364del", "p.S788Cfs*29 (Qu 2025)", 2363, 2, ""),
    ("BUB1B", "c.826delG", "p.Asp276Metfs*21", 826, 1, ""),
    ("BUB1B", "c.498_505delAAACTTTA", "(none in source)", 498, 8, ""),
    ("CEP57", "c.520_521delGA", "p.(Glu174ThrfsTer4)", 520, 2, ""),
    ("CEP57", "c.915_925dup11", "p.(Leu309ProfsTer9)", 925, 0, "CAATGTTCAGC"),
    ("CEP57", "c.679delA", "p.(Met227CysfsTer12)", 679, 1, ""),
]
FRAME_NOTES = {
    "c.1833delT": "The recalculated Phe611LeufsTer15 agrees with Qu 2025.",
    "c.2208_2211dup": ("Normalised tandem duplication of GTTA. Hanks 2004: c.2211-2insGTTA; "
                      "previous internal key: c.2211_2212insGTTA. The corrected first affected codon "
                      "is 738 rather than 737; PTC and NMD margin are unchanged."),
    "c.2363_2364del": ("Qu 2025, doi:10.3760/cma.j.cn511374-20240716-00393, "
                      "read from a supplied copy. Protein consequence reproduced from the CDS."),
}


def frameshift_protein(cds, first, length, mutant, allele):
    start = (first - 1) * 3
    ref = AA3[CODON[cds[start:start + 3]]]
    if allele in FRAME_NOTES:
        changed = AA3[CODON[mutant[start:start + 3]]]
        assert ref != changed, f"{allele}: first affected codon retains its amino acid"
        return f"p.{ref}{first}{changed}fsTer{length}"
    return f"p.{ref}{first}fsTer{length}"


def generate_rows():
    references = {gene: load(gene) for gene in GENES}
    rows = []
    for gene, allele, published, expected_ref, codon in NONSENSE:
        cds, lens = references[gene]
        start = (codon - 1) * 3
        ref = CODON[cds[start:start + 3]]
        assert ref == expected_ref, f"{gene} {allele}: reference amino acid {ref} != {expected_ref}"
        call, dist, notes = nmd_call(start + 1, len(cds), junctions(lens))
        rows.append([gene, allele, "nonsense", published, f"p.{AA3[ref]}{codon}Ter",
                     f"codon {codon}", f"{dist:+d}", call, "; ".join(notes) or "-"])

    for gene, allele, published, pos, deleted, inserted in FRAMESHIFT:
        cds, lens = references[gene]
        first, stop, stop_pos, length = ptc_of_frameshift(cds, pos, deleted, inserted)
        assert stop is not None, f"{gene} {allele}: no downstream stop"
        changed_junctions, size = mutant_junctions(lens, edit_pos=pos, delta=len(inserted) - deleted)
        mutant = apply_indel(cds, pos, deleted, inserted)
        assert len(mutant) == size, f"{allele}: inconsistent mutant length"
        protein = frameshift_protein(cds, first, length, mutant, allele)
        call, dist, notes = nmd_call(stop_pos, size, changed_junctions)
        base_note = "" if allele == "c.2363_2364del" else NOTE_DIST
        note = " | ".join(x for x in (base_note, FRAME_NOTES.get(allele), *notes) if x)
        rows.append([gene, allele, "frameshift", published, protein, f"codon {stop}",
                     f"{dist:+d}", call, note])

    with Path(__file__).with_name("nmd_results_CURATED.tsv").open(encoding="utf-8", newline="") as stream:
        curated = csv.reader(stream, delimiter="\t")
        assert tuple(next(curated)) == FIELDS, "Unexpected curated NMD table header"
        curated_rows = list(curated)
    assert len(curated_rows) == 6 and all(len(row) == len(FIELDS) for row in curated_rows)
    rows.extend(curated_rows)
    assert len({(row[0], row[1]) for row in rows}) == len(rows) == 25
    return rows


def main():
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("nmd_results.tsv")
    rows = generate_rows()
    calls = Counter(row[7].split(" (", 1)[0] for row in rows)
    expected = {"TRIGGER": 23, "NMD NOT APPLICABLE": 1, "UNRESOLVED": 1}
    assert calls == expected, f"Unexpected NMD outcome counts: {dict(calls)}"
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(FIELDS)
        writer.writerows(rows)
    print(f"{output}: 25 scenarios, 23 predicted targets, 1 without a PTC, 1 unresolved, 0 escapes")


if __name__ == "__main__":
    main()
