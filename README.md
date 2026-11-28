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
| Source records -> positions | 46 -> **42** after deduplication (41 variant + 1 unresolved paternal allele of Hanks family 5) |
| By gene | BUB1B 26, CEP57 14, TRIP13 2 |
| Classes of defect found in the canonical allele table | **7** |
| NMD assessed | 24 scenarios: 22 predicted NMD targets, 1 with no PTC in the scenario assessed, 1 unresolved, **zero predicted PTC escapes** |
| VEP annotated | 31 variants - GRCh38, consequence terms, rs IDs, ClinVar VCVs, gnomAD per-population |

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
| `catalogue_seed.tsv` | v0.8 - the 46 source records, each with its primary source and a source-type tag |
| `nmd_results.tsv` | the 24 NMD scenarios, with distances on the mutant transcript |
| `vep_annotations.tsv` | Ensembl VEP output for 31 variants. SpliceAI and MaxEntScan were retrieved in a separate pass and are reported alongside, never merged into this table |
| `vep_in.json` | the HGVS list submitted to VEP |
| `nmd_core.py` | exon/CDS map, protein-consequence QC, the 50-nt rule with the last-exon and start-proximal cases handled explicitly, and `mutant_junctions()` |
| `run_nmd.py` | batch run over every truncating allele with a resolved CDS position |
| `verify.py` | drift guard: recomputes the committed tables and fails if they no longer match the code |
| `memo/` | the two-page memo prepared for the MVA Society, and the script that builds its PDF |

## Running it

```bash
python3 verify.py                                  # ~5 s, needs network
jupyter nbconvert --execute --to notebook MVA_allele_catalogue.ipynb
```

The notebook runs **from an empty directory**. Its first code cell writes
`nmd_core.py`, `catalogue_seed.tsv` and `vep_in.json` out of embedded base64 if
they are not already beside it, and the next cell fetches the reference sequences
from the Ensembl REST API with retries, validating each response rather than
trusting the exit code. No reference files are bundled, so nothing can drift out
of step with Ensembl. Requirements: `python3` and `curl`; network access to
`rest.ensembl.org`. Verified end to end from a clean clone, zero errors.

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
codon I first took it for. One Chinese-language 2025 report remains inaccessible to
me. No phenotype linkage is attempted - deliberately, so the allele layer can be
checked on its own before anything is built on top of it.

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
