# Addendum - audit of Qu et al. 2025 against the MVA allele catalogue

Qu Jiangbo, Zhu Wenjuan, Wang Ju, Gao Lu, Yu Dongyi.
*Chin J Med Genet* **42**(4), April 2025, pp. 446-453. DOI 10.3760/cma.j.cn511374-20240716-00393.
Corresponding author: Yu Dongyi. Shandong Provincial Maternal and Child Health Care Hospital
(Qingdao University), Jinan; Zaozhuang Maternal and Child Health Hospital.

K. Jurkowski · 3 December 2026 · reconciled 5 December 2026 for catalogue v0.9

> **Provenance.** Qu et al. is a published primary source. The author read a supplied copy,
> recorded as `SUPPLIED-COPY` in the catalogue. Cite DOI 10.3760/cma.j.cn511374-20240716-00393.
> Cases 18 and 19 are two fetuses from one family.

## 0. What was computed, and how

All positions recomputed against **ENST00000287598.11** (BUB1B, forward strand, CDS 3,153 nt,
23 coding exons, last exon-exon junction at c.2957, terminal exon 196 nt), reference sequence and
exon structure pulled live from Ensembl REST. NMD calls use the catalogue's own `nmd_core.py`
with the first-codon fix in §7. The 50-nt rule, last-exon rule and start-proximal flag are unchanged, with distances
measured on the **mutant** transcript via `mutant_junctions()`.

## 1. One new allele absent from the November catalogue and Malumbres 2024 Table 1

**`c.2363_2364del`** (deletes `CT`), coding exon 18, inherited from the father in both fetuses.

| quantity | computed here | as published |
|---|---|---|
| first affected codon | 788 (Ser → Cys) | 788 |
| frameshift length | 29 aa | 29 |
| PTC | codon **816**, c.2446 on the mutant transcript | 816 |
| p. | `p.(Ser788CysfsTer29)` | `p.S788Cfs*29` |
| distance to last junction (mutant) | **+509 nt** | - |
| NMD | **TRIGGER** | not assessed |

Qu et al. report a gnomAD frequency of 1.065 × 10⁻⁵ and classify the deletion as likely pathogenic (PVS1 + PM2_Supporting).

The three published protein numbers reproduce exactly from the CDS, so this annotation needs no
correction - unusual in this literature and worth recording as such.

**Consequence for the catalogue.** 43rd position (BUB1B 27). Modality group: frameshift, i.e.
**not** a readthrough candidate.

`nmd_results.tsv` regenerated 2026-12-03: **25 scenarios, 23 TRIGGER, 1 with no PTC in the scenario
assessed, 1 unresolved, 0 predicted escapes.** The §3 negative result therefore stands on 25
scenarios rather than 24, and the script now asserts the zero-escape count rather than leaving it to
be read off by eye - if a future allele escapes, the run fails until the catalogue summary is reviewed.

## 2. Resolved: `c.2208_2211dup` and `c.2211-2insGTTA` are one allele (class 2)

Table 1 lists `c.2208_2211dup` where the catalogue carries Hanks' `c.2211-2insGTTA`. Two
independent lines of evidence that these are the same allele:

1. **Sequence.** `c.2208_2211` in the CDS is `GTTA` - exactly the sequence Hanks reports inserting.
   Inserting `GTTA` after c.2211 gives first affected codon **738** (Ser → Val) and a stop at codon
   **753**, reproducing Hanks' published `S738fsX753` on both numbers. NMD TRIGGER, +704 nt.
2. **Pairing.** Table 1 pairs `c.2208_2211dup` with `c.2441G>A` (case 2) and with `c.3035T>C`
   (case 3). The catalogue pairs `c.2211-2insGTTA` with the same two alleles - Hanks families 2
   and 3. The cases are the same families.

**Hanks' notation is the invalid one.** The `c.X-n` offset form requires c.X to be the first
nucleotide of an exon. **c.2211 lies inside coding exon 17 (c.2144-c.2284)**, so `c.2211-2` points
nowhere. `c.2208_2211dup` is the correct normalisation.

**The November package carried this allele under two different notations.**
`catalogue_seed.tsv` has `c.2211-2insGTTA` (Hanks' form); `run_nmd.py` has `c.2211_2212insGTTA`.
The first uses an invalid intronic anchor. The second describes the same edit, which is normalised as a tandem duplication.

Version 0.9 keys the variant on `c.2208_2211dup` and preserves the published form in the seed
and the previous internal form in the NMD notes.

## 3. Defects in Table 1, by the catalogue's classes

Exon boundaries verified computationally. c.1402 **is** the first nucleotide of coding exon 11, so
`c.1402-1` and `c.1402-5` (intron 10 acceptor) are the valid forms; `c.1402+n` from that anchor is
not a position. c.1288 and c.2385 are exon-terminal, so `c.1288+5` and `c.2386-11` check out.

| class | finding |
|---|---|
| **2** | **`c.1402+5A>G` (case 7) and `c.1402-5A>G` (case 14) most likely describe one allele.** The exon boundary supports the minus sign. |
| **2** | `c.2208_2211dup` vs the catalogue's `c.2211-2insGTTA` - §2 above. |
| **5/6** | `c.1402+1G>T` (case 4) for the intron 10 acceptor allele `c.1402-1G>T`. Sign wrong; `+1` from an exon-initial anchor is not a position. |
| **5/6** | `c.1402+5A>G` (case 7), same error on the same anchor - while case 14 writes it correctly. |
| **5** | Qu et al. use both `ss804270619` and `ss802470619`. The latter also appears in Ochiai et al.'s text. NCBI RefSNP lists `ss804270619` under [`rs576524605`](https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/576524605), which is the catalogue's normalised identifier. The published spellings are retained for traceability. |
| arithmetic | Qu et al. report 20 sites, split into 9 missense, 6 splice-site and 5 frameshift variants. Collapsing the two signs at `c.1402±5A>G` yields 19 distinct putative alleles from the table. The published breakdown gives no separate regulatory category, so the category counts should not be carried over. |

## 4. Omissions relative to the catalogue (class 4)

Absent from Table 1, present in the catalogue with a traced primary source:
`c.670C>T` (R224X), `c.2179C>T` (R727C), `c.464A>G` (Y155C), `c.1156C>T` (Q386X),
`c.2144-2A>G` (the 731X label), the Kawakami 2024 ~3 kb intron-2 transposon insertion, and a second allele for Hanks family 5. The latter is an unresolved catalogue entry and is
excluded from the count of omitted identified variants.

The Kato 2017 intron-8 AluYa5 insertion **is** discussed in the paper's text (with the upstream SNP
in the same patient) but does not appear as a Table 1 row. Worth stating precisely: it is a
table-level omission, not an omission from the paper.

The pointed version: a paper whose own finding is a non-coding second allele tabulates neither of
the two published transposon-insertion alleles.

## 5. Upgrades to existing catalogue entries

- **`c.1833delT`:** Qu pairs it with `rs576524605` in cases 6, 9, 10 and 11. The CDS-derived
  `p.Phe611LeufsTer15` agrees with Qu's description. The Matsuura source record retains its
  original 6G3 haplotype context.
- **2018 Chinese case:** case 17 pairs `c.826del` with `c.2441G>A`. Table 1 gives no PCS
  percentages for this case. The values in the row above belong to case 16.
- **Regulatory allele alone:** the printed table lists only the upstream variant in cases 13
  and 16, while §2.3 says one patient carried only that variant. A single listed variant is
  insufficient to establish zygosity. No homozygous genotype is inferred from these rows.

## 6. Parental PCS and allele phase

Transcribed directly from the printed Table 1 on page 450. The percentages follow the order
proband, father and mother.

| Case | Alleles shown or normalised | Proband | Father | Mother | Allele phase |
|---|---|---:|---:|---:|---|
| 4 | `c.1402-1G>T` + `c.1649G>A` | 47.00% | 17.00% | 3.60% | from Hanks/Plaja |
| 5 | `c.2726T>C` + unresolved paternal allele | 81.00% | 16.00% | 3.00% | from Hanks/Plaja |
| 6 | `c.1833del` + `rs576524605` | 82.00% | 5.00% | 42.00% | not given in Qu Table 1 |
| 7 | `c.1402-5A>G` + `rs576524605` | 48.00% | 8.50% | 3.50% | not given in Qu Table 1 |
| 13 | `rs576524605` only listed | 80.00% | 9.00% | 11.00% | zygosity unspecified |
| 16 | `rs576524605` only listed | 67.00% | 14.00% | 16.00% | zygosity unspecified |
| 17 | `c.826del` + `c.2441G>A` | - | - | - | no PCS reported |
| 18 and 19 | paternal `c.2363_2364del` + maternal `rs576524605` | - | 20.00% | 4.29% | one phased family |

The family in cases 18 and 19 contributes one parental comparison. The 42% value belongs to
case 6, where the parent-to-allele mapping is not given. These observations do not establish PCS
ranges by mechanism and cannot rank structural versus regulatory explanations for Hanks family 5.

## 7. A bug in `nmd_core.py`, surfaced by this allele

`ptc_of_frameshift()` computes `first_codon = (pos1 - 1) // 3 + 1`. That is correct when `pos1` is
the first **deleted** base, and off by one when `pos1` is the base **after which** an insertion is
placed - which is how `apply_indel()` treats the insertion case. For `c.2211insGTTA` it returns
codon 737 and fs = 17 aa; the correct values are codon **738** and fs = **16 aa**, which are the
ones that reproduce Hanks' `S738fsX753`.

The PTC codon, the distance and the NMD call are unaffected, because all three derive from the
translation rather than from `first_codon`. What is wrong is the reported `p.` label and the
frameshift length, for pure insertions only.

**The error is conditional, which is why it survived review.** For an insertion placed after `pos1`,
the codon containing `pos1` stays intact only when `pos1` ends a codon, i.e. `pos1 % 3 == 0`. The
old formula is therefore correct for every other insertion point and wrong only at codon
boundaries. Of the two pure insertions in the catalogue:

| allele | `pos1` | `pos1 % 3` | old | corrected |
|---|---|---|---|---|
| BUB1B `c.2208_2211dup` | 2211 | **0** | `p.Leu737fsTer17` | **`p.Ser738ValfsTer16`** |
| CEP57 `c.915_925dup11` | 925 | 1 | `p.Leu309fsTer9` | unchanged |

So one row changes, and it is the one that matters: the old value made Hanks' published
`S738fsX753` look like a disagreement with the catalogue's own recomputation, when in fact Hanks
was right and the recomputation was off by one. For a document whose stated method is "protein
consequences recomputed from the CDS, not copied from publications", a wrong recomputation
presented as a check on the literature is the worst single defect in the package. It is now fixed.

Fix applied in `nmd_core.ptc_of_frameshift`: branch on whether an insertion or a deletion was
applied - `first_codon = pos1 // 3 + 1` when `deleted == 0`, otherwise as before.

Relative to the English November table, v0.9 changes the GTTA row and the computed
protein annotation for `c.1833delT`, and adds the Qu deletion. The other 22 rows,
including the six curated scenarios, are carried over unchanged.

## 8. Qu et al. propose a protein-dose threshold

The Discussion advances an explicit **dose-threshold** model: `ss804270619:G>A` homozygotes show
reduced BUB1B protein but a smaller decrement than LoF-variant carriers; compound heterozygotes
land in an intermediate band that produces the typical MVA phenotype, while SNP homozygotes require
a larger decrement before disease appears. It also cites chromosome-conformation-capture evidence
that the SNP physically contacts the BUB1B promoter, supporting its role as a distal cis-regulatory
element.

The Qu discussion concerns steady-state protein abundance. The catalogue's exploratory
Suijkerbuijk comparison concerns transcript levels and protein retained after a translation
block. The endpoints and data sources differ, so the Qu model is recorded as a published
hypothesis rather than as evidence for allele-specific PCS thresholds.

## 9. Remaining questions

The zygosity of cases 13 and 16 and the parent carrying each variant in case 6 remain
unresolved from Qu's Table 1. The underlying reports would be needed to resolve them.
