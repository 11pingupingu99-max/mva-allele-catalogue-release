# A normalised, mechanistically classified catalogue of MVA alleles

Alleles of mosaic variegated aneuploidy - **BUB1B** (MVA1), **CEP57** (MVA2) and
**TRIP13** (MVA3) - normalised onto fixed transcripts, with protein consequences
recomputed from the coding sequence rather than copied from publications.

Built entirely on public data: published literature, ClinVar, gnomAD and Ensembl.

**Scope.** This is research scoping and hypothesis generation. No non-public patient
data was used, and the catalogue makes no claim about any individual. Decisions
concerning any individual patient belong to that patient's treating clinical team.

## Headline numbers

| | |
|---|---|
| Source records -> positions | 47 -> **43** after deduplication (42 variant + 1 unresolved paternal allele of Hanks family 5) |
| By gene | BUB1B 27, CEP57 14, TRIP13 2 |
| Classes of defect found in the canonical allele table | **7** |
| NMD assessed | 25 scenarios: 23 predicted NMD targets, 1 with no PTC in the scenario assessed, 1 unresolved, **zero predicted PTC escapes** |
| VEP snapshot (v0.9) | 33 variants - GRCh38, consequence terms, rs IDs, ClinVar VCVs, gnomAD per-population |

Two methodological points the catalogue insists on. NMD margins are measured on the
**mutant** transcript, not the wild type: an indel or a skipped exon shifts every
junction downstream of the edit, so wild-type junctions give the wrong distance.
And transcripts are **fixed throughout** - BUB1B `ENST00000287598.11`, CEP57
`ENST00000325542.10`, TRIP13 `ENST00000166345.8` - because isoform choice, not
RefSeq version drift, is the pitfall that actually bites here.

Smallest margin in the set is TRIP13 R354X at +143 nt, the one allele with
published experimental proof of NMD - so the method is tested at its weakest point.

## Files

| file | what it is |
|---|---|
| `MVA_allele_catalogue.ipynb` | the notebook: narrative, derivation and every figure quoted above. Self-contained - see below |
| `catalogue_seed.tsv` | v0.9 - 47 source records with provenance tags and a normalised identifier where reconciled |
| `nmd_results.tsv` | the 25 NMD scenarios, with distances on the mutant transcript |
| `vep_annotations.tsv` | Ensembl VEP output for 33 variants. SpliceAI and MaxEntScan were retrieved in a separate pass and are reported alongside, never merged into this table |
| `vep_in.json` | the HGVS list submitted to VEP |
| `nmd_core.py` | exon/CDS map, protein-consequence QC, the 50-nt rule with the last-exon and start-proximal cases handled explicitly, and `mutant_junctions()` |
| `nmd_results_CURATED.tsv` | six curated splice or structural scenarios used as generator inputs |
| `run_nmd.py` | generates the NMD table from reference data and the curated inputs |
| [Qu et al. addendum](ADDENDUM_Qu2025_table_audit.md) | audit of Table 1, including source corrections and unresolved interpretations |
| `verify.py` | drift guard: recomputes the committed tables and fails if they no longer match the code |
| `memo/` | the two-page memo sent to the MVA Society in November 2026, preserved as a dated snapshot, and its build script |

## Running it

```bash
python3 verify.py                                  # fetches reference data if missing
python3 run_nmd.py                                 # regenerates the table using ref/
jupyter nbconvert --execute --to notebook MVA_allele_catalogue.ipynb
```

The notebook runs **from an empty directory**. Its first code cell writes
the NMD module, seed, VEP input, NMD generator and curated NMD scenarios from
embedded data if
they are not already beside it, and the next cell fetches the reference sequences
from the Ensembl REST API with retries, validating each response rather than
trusting the exit code. No reference files are bundled, so nothing can drift out
of step with Ensembl. Requirements: `python3` and `curl`; network access to
`rest.ensembl.org`. The committed VEP snapshot covers all 33 submitted positions,
including the Qu deletion and the revised GTTA representation.

Files already present are never overwritten, so a local edit to `nmd_core.py` or
the seed table survives a re-run.

## Known limits

Everything here is computational prediction on public data. No allele is called a
confirmed null - only a predicted NMD target on the stated transcript. SpliceAI and
the 50-nt rule are both imperfect, the latter understood to misclassify a minority
of premature stop codons, which is why uncertain calls are carried as unresolved
rather than smoothed over. Two of my own assumptions failed on checking and are
recorded in the package rather than quietly dropped: TRIP13 `c.673-1G>C` is
unlikely to skip its exon, and BUB1B `c.1288+5G>A` is not the in-frame loss of one
codon I first took it for. Qu et al. 2025 was consulted in a supplied copy and is cited by DOI. The
new deletion and the revised GTTA representation were checked against the
CDS. Table 1 PCS values are descriptive and incompletely phased. They do
not determine the mechanism of the unresolved paternal allele in Hanks family 5.

Two limits are specific to the VEP snapshot. Neither allele added in v0.9 carries an
rs ID, a ClinVar record or a gnomAD frequency in VEP's colocated set, so those columns
are empty for both; Qu et al. report a gnomAD frequency of 1.065e-05 for `c.2363_2364del`,
obtained by position rather than through dbSNP, so the blank column here is correct for
the method and is not a contradiction of the paper. And for five rows VEP returns more
than one ClinVar VCV under the same rs ID, in an order that is not stable between calls:
BUB1B `c.580C>T` and `c.2763G>C`, CEP57 `c.451C>T` and `c.523C>T`, TRIP13 `c.1060C>T`.
The committed value is always among the candidates but not always the first, so the rule
that originally selected it is not recoverable from the file. Those choices are carried
forward unchanged; resolving which VCV belongs to which allele needs a ClinVar query
rather than VEP.

MVA has at least seven numbered OMIM forms. This catalogue covers three of them.

## Versions, not DOIs

Deliberately no DOI. The catalogue is meant to be live and correctable, and a frozen
list that stops being updated would be worse than none. A DOI would be the right
step only if someone needs to cite a fixed version, and then it should be minted
from a release, not from the working tree.

## Not in this repository

- **Source-article PDFs** - not redistributable. Every record cites its source;
  DOIs and PMIDs are in `catalogue_seed.tsv`.
- **`ref/`** - fetched at run time, by design, as above.
- **The working log** - the full journal of observations, every error found and its
  correction. It is in Polish and kept outside the repository; available on request.

## Licence

Code MIT, data tables and memo CC BY 4.0. See `LICENSE`. The underlying facts
belong to their sources - cite those alongside this catalogue, not in place of it.
