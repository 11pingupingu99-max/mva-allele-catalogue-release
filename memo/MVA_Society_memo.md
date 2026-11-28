# A normalised, mechanistically classified catalogue of MVA alleles

**Built entirely on public data - BUB1B (MVA1), CEP57 (MVA2), TRIP13 (MVA3)**

K. Jurkowski · 26 November 2026 · prepared for the MVA Society

> **Scope.** This is research scoping and hypothesis generation from published,
> publicly available data. No non-public patient data or hackathon datasets were used, and it
> makes no claim about any individual. Decisions concerning any individual patient belong to that
> patient's treating clinical team.

---

## 1. The problem this addresses

The current reference list of MVA alleles is Table 1 of Malumbres & Villarroya-Beltri,
*Nature Reviews Genetics* 2024 - the only aggregated allele table in the field. It is the
table a new group, a diagnostic laboratory or a drug-repurposing screen will start from.

Working through it allele by allele against the primary literature and the coding
sequences themselves, the catalogue finds **seven distinct classes of defect**:

| # | Class | Example found |
|---|---|---|
| 1 | Variant assigned to the wrong gene | `c.2441G>A` under *CEP57*; the position lies outside that CDS (1,503 nt) and the change is identical to *BUB1B* R814H |
| 2 | Duplicate - one allele, two notations | `c.IVS10-5A>G` and `c.1402-5A>G` listed as separate entries |
| 3 | Duplicate - same position listed twice | `c.1833delT` appears twice |
| 4 | Omitted alleles | the AluYa5 insertion (Kato 2017); six *CEP57* variants present in ClinVar |
| 5 | Malformed notation | `"c.2530C>T, p.2530C>T"`; `"c.107G>A-"` |
| 6 | Position conflict between primary sources | `c.679delA` vs `c.697delA` for the same allele |
| 7 | Isoform-numbering error carried from the literature | `c.834_844dup`, published as novel in 2026, is `c.915_925dup` on a transcript 81 nt longer at the 5' end; ClinVar carries both in one record, VCV000030691 |

For *CEP57* specifically: 14 distinct alleles exist across the literature and ClinVar; the
canonical table lists 8, one of which is wrong.

The same check against the 2011 Atlas review, by the group that described these families,
finds two more single-digit position errors, both resolvable against the reference CDS
(Y155C is `c.464A>G`, not `c.454A>G`; R931W is `c.2791C>T`, not `c.2291C>T`). That figure
also supplies nucleotide positions for four alleles the literature otherwise reports at
protein level only: R727C (`c.2179C>T`), 386X (`c.1156C>T`), Y155C, and 731X, which it links
to `c.2144-2A>G`. For that last one, simulating the loss of one nucleotide at the exon 17
acceptor places the stop at codon 731 exactly, reproducing the historical label - so 731X is
carried as a label, not a substitution, and the real splicing consequence stays unresolved.

## 2. What was built

One reproducible notebook, self-downloading its reference sequences from the Ensembl REST
API at run time (no bundled reference files, nothing to drift):

- **46 source records**, normalising to **42 positions after deduplication** - *BUB1B* 26,
  *CEP57* 14, *TRIP13* 2 - of which 41 are variant positions and one is the unresolved
  paternal allele of Hanks family 5, retained as a placeholder. Each record carries its
  primary source and a source-type tag. Row count exceeds position count by design: the
  seed keeps the canonical-table entry alongside the traced primary source, plus one
  misassigned record and one cross-reference row, all flagged rather than deleted.
- **Protein consequences recomputed from the CDS**, not copied from publications. This is
  what surfaced defect classes 6 and 7.
- **NMD assessment for 24 alleles**, using the 50-nt rule with the last-exon rule and
  start-proximal reinitiation handled explicitly, distances measured on the mutant
  transcript rather than the wild type, and the uncertain calls flagged rather than hidden.
- **Ensembl VEP annotation for 31 variants** - GRCh38 coordinates, consequence terms, rs IDs,
  ClinVar VCVs and gnomAD per-population frequencies - with **SpliceAI and MaxEntScan scores
  retrieved in a separate pass** and reported alongside, not merged into the same table.

Transcripts are fixed throughout (*BUB1B* ENST00000287598.11, *CEP57* ENST00000325542.10,
*TRIP13* ENST00000166345.8). Isoform choice - not RefSeq version drift - is the pitfall
that actually bites here, which is why defect class 7 exists at all.

**Five independent validation anchors, all consistent with published experiment:** *TRIP13*
R354X, the one experimentally proven NMD target, is predicted TRIGGER on the smallest margin
in the set (+143 nt); and `c.1402-5A>G`, `c.2386-11A>G`, `c.1402-1G>T` and `c.382+2T>C`
reproduce the published minigene, de novo acceptor, 482-aa product and exon-3 skip.

Two of my own assumptions failed on checking, and both are recorded in the package rather
than quietly dropped: *TRIP13* `c.673-1G>C` is unlikely to skip its exon, and *BUB1B*
`c.1288+5G>A` is not the in-frame loss of one codon I first took it for - its scores are
weak enough that the allele may largely splice normally, so it is carried as unresolved.

## 3. The result that matters, including where the premise failed

The project set out to stratify alleles by **NMD fate**. The data refuted that premise:
of the 24 alleles put through the analysis, 22 are predicted NMD targets on the chosen
transcript, one carries no PTC in the scenario assessed, one is unresolved, and there are
**zero predicted PTC escapes**: among the scenarios carrying a predicted premature stop
codon, none was predicted to escape NMD. Within this set the predicted NMD fate therefore
separates nothing. I am reporting this because a negative result on a plausible axis is
worth more to the field than a quiet substitution.

What *does* stratify is the **mechanism of truncation**, because it determines which
pharmacological modality could even apply:

| Group | n | Consequence for modality |
|---|---|---|
| Nonsense | 11 | Readthrough coherent; it restores the frame |
| Frameshift / indel | 7 | Readthrough useless; product stays out of frame |
| Splice-disrupting → PTC | 4 | Target is splice correction, not readthrough |
| In-frame, no PTC | 1 | Protein presence unverified |
| Regulatory | 1 | Target is raising expression |

This is the practical point: roughly half the truncating alleles in the published set are
*not* candidates for the readthrough approach, and the published table does not let you
tell which half.

There is published evidence that mechanism, rather than transcript dose, is the axis that
matters, and it carries an internal control most rare-disease datasets lack: unaffected
carrier parents. The 2010 study measured both *BUB1B* mRNA and protein turnover in the same
patient and parent lines. On mRNA the two groups overlap, and in two of
three families the affected child has *more* *BUB1B* mRNA than their unaffected carrier
parent (0.58 vs 0.47; 0.56 vs 0.51). On protein retention after translation block they do
not overlap: in both family comparisons a smaller fraction of BUBR1 remained in the patient
line than in the carrier parent's (0.29 against 0.56; 0.20 against 0.42). A pure
transcript-dose model cannot accommodate that; the stability of whatever protein the second
allele makes can. The caveats are heavy and belong with the claim: two patients, two
carriers and two controls; a single 5 h timepoint, so the ratio of retained fractions is not
a fold-change in degradation rate; and no error bars in the published figures. This is an
observation that says which question to ask next, not a result.

## 4. Three open questions the catalogue generates

**1. Two of the original Hanks families have an unexplained second allele.** Family 5:
Hanks 2004 reports no transcript from the paternal allele against a clean gene sequence and
names it a cryptic *BUB1B* mutation - open for 22 years. Family 4: the second allele is
R550Q, which three independent lines call benign (functional assay, gnomAD 3.47 × 10⁻⁴,
ClinVar benign/likely benign); the phenotype is nonetheless full, with a vaginal embryonal
rhabdomyosarcoma diagnosed at 5 months (Plaja 2001; Hanks 2006 states age 2, which conflicts
with both the primary report and Hanks 2004's own table).

Plaja's 2001 parental PCD measurements support this only for family 5 (Plaja case 2), where
the father - the parent with the undetectable transcript - shows 16.5% PCD against the
mother's 1-3%. **In family 4 (Plaja case 3) the direction is the other way:** the higher
fraction, 17%, is the father's, and he carries the known `c.1402-1G>T`; the mother, on whose
side a second allele would have to lie, is at 3.6%. The PCD data there is fully explained by
the known allele and is not evidence for a hidden one. (Plaja's own 17% is also printed
against the fraction 35/165, which is 21%; every other ratio in that paper checks out.)

Two variant classes with exactly this signature have since been found in *BUB1B*, both
invisible to sequencing the gene itself: a regulatory variant 44 kb upstream of the
transcription start site, and intronic transposon insertions. The first of these is not an
analogy - it is the same problem already solved for a different cohort. Seven Japanese
families had only one *BUB1B* allele identified; the search was extended to a 200 kb region
around the gene, a single substitution 44 kb upstream was found to cosegregate, and TALEN
editing of that one base into cultured cells reproduced reduced *BUB1B* transcripts, raised
PCS frequency and mosaic aneuploidy. The second class was resolved in a Japanese girl whose
exome gave only a maternal `c.1402-5A>G`: targeted long-read sequencing found a ~3 kb
transposon insertion on the paternal allele that short reads had rendered as a handful of
clipped reads.

**What makes family 5 tractable rather than merely interesting:** the material was built
and characterised, and the experiment has a built-in positive control. The 2010 functional
study used a complete lymphoblastoid trio for this family - father `absent/WT`, mother
`WT/I909T`, patient `absent/I909T`. The father's line carries the unidentified allele on a
clean gene sequence and already shows the phenotype to screen against: *BUB1B* mRNA at 0.54
of control, against 0.80 in the mother carrying the known missense allele. Any candidate a
long read turns up therefore has something to be tested against, rather than only a
cosegregation argument.

Where that trio is held is the open question, and I could not settle it from public
catalogues. The 2010 methods name ECACC and Coriell as sources, alongside samples taken with
family consent under a multicentre ethics approval. But Coriell's *BUB1B* holdings are one
individual, and ECACC's Chromosomal Abnormality Collection returns a single
mosaic-aneuploidy line whose donor's sex rules it out as this family. The trio is most
likely held by the originating groups rather than deposited. **Confirming that it still exists is the first step, and a question the Society
is better placed to ask than I am.**

**Proposal: targeted long-read resequencing of the family 5 trio, covering *BUB1B* and at
least 50 kb upstream, with the father's line as the primary target** - conditional on the
material being locatable. That is one bounded experiment with a built-in readout, not a
cohort study. Family 4 is the same question asked of the maternal chromosome tagged by
R550Q, and is worth adding only if its lines exist too.

One separate opportunity turned up while looking: ECACC supplies a mosaic-aneuploidy
lymphoblastoid line (MVA28C, 06011807) as frozen cells and as DNA, recorded as affected and
autosomal recessive, with no genotype and no publication attached to the record. If that
genotype is genuinely unreported, sequencing the three genes covered by this catalogue and the upstream region
in one orderable sample either adds an allele to this catalogue or identifies a case none of
the three explains. Both outcomes are worth having, and the sample needs no family tracing.

**2. `c.1402-5A>G` looks like an East Asian founder allele.** gnomAD East Asian
7.59 × 10⁻⁵, every other population 0; three independent reports (Japan ×2, Hong Kong).
In those populations this is a sensible target for a cheap, directed assay.

**3. A pattern worth testing, stated as a pattern.** Among the MVA1 cases described in this
catalogue, no published genotype pairs two alleles that are both predicted NMD targets. That
is consistent with a dose threshold and with the absence of a null/null genotype, but it is
not a demonstrated rule.
These are transcript-level predictions rather than measurements, the catalogue covers
reported genotypes only, and two of the original families still have an unidentified second
allele - so the patients who would test the rule hardest are precisely the ones who cannot
yet be assessed.

## 5. One immediately actionable deliverable

L1012P and L844F sit in ClinVar as variants of uncertain significance although published
2010 functional evidence reports protein destabilisation for both. This is not evidence
ClinVar has missed - the record already cites that work, and at L1012P a submitter addresses
it directly - so the useful contribution is narrower than "nobody noticed": it is a single
submission that assembles the functional data, the phase, and the independent observations in
one place, with VCV, RCV and SCV kept apart. That is something the Society or a member group
could file at no cost, and it is what would move a reviewer.

## 6. What I am asking

Whether this is useful, and if so whether it belongs as a versioned community resource or a
short methods note. I am equally glad to be told it duplicates work already under way.

**Limitations, stated plainly.** Everything here is computational prediction on public data;
no allele is called a confirmed null, only a predicted NMD target on the stated transcript;
SpliceAI and the 50-nt rule are both imperfect (the latter is understood to misclassify a
minority of PTCs), which is why the uncertain calls are flagged rather than smoothed over.
One Chinese-language 2025 report remains inaccessible to me. No phenotype linkage is attempted in this version - deliberately, so
that the allele layer can be checked on its own before anything is built on top of it.

*Notebook, catalogue, NMD and VEP outputs, and a full working log are available on request.*
