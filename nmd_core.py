"""
MVA allele catalogue - exon/CDS map, protein-consequence QC and NMD prediction.
Reference data from Ensembl REST (downloaded to ref/).
Canonical transcripts: BUB1B ENST00000287598.11, CEP57 ENST00000325542.10, TRIP13 ENST00000166345.8
"""
import json, re

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
AA3 = {'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln','E':'Glu','G':'Gly',
       'H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe','P':'Pro','S':'Ser',
       'T':'Thr','W':'Trp','Y':'Tyr','V':'Val','*':'Ter'}


def load(gene):
    """Return (cds_sequence, list_of_cds_exon_lengths). Forward-strand genes only."""
    d = json.load(open(f"ref/{gene}_lookup.json"))
    assert d["strand"] == 1, f"{gene} is not forward-strand; code assumes +1"
    cds = open(f"ref/{gene}_cds.fa").read().split("\n", 1)[1].replace("\n", "")
    cs, ce = d["Translation"]["start"], d["Translation"]["end"]
    lens = []
    for ex in sorted(d["Exon"], key=lambda x: x["start"]):
        lo, hi = max(ex["start"], cs), min(ex["end"], ce)
        if hi >= lo:
            lens.append(hi - lo + 1)
    assert sum(lens) == len(cds), f"{gene}: exon lengths {sum(lens)} != CDS {len(cds)}"
    return cds, lens


def junctions(lens):
    """Cumulative CDS positions of exon-exon junctions (1-based, last base of each exon)."""
    out, acc = [], 0
    for L in lens[:-1]:
        acc += L
        out.append(acc)
    return out


def translate_from(cds, start0):
    """Translate from 0-based offset until a stop; return (aa_string, stop_codon_index_or_None)."""
    aas = []
    i = start0
    while i + 3 <= len(cds):
        aa = CODON.get(cds[i:i+3], 'X')
        aas.append(aa)
        if aa == '*':
            return "".join(aas), i
        i += 3
    return "".join(aas), None


def apply_indel(cds, pos1, deleted=0, inserted=""):
    """pos1 = 1-based CDS position of the first deleted base, or of the base after which to insert."""
    i = pos1 - 1
    if deleted:
        return cds[:i] + inserted + cds[i + deleted:]
    return cds[:i + 1] + inserted + cds[i + 1:]


def ptc_of_frameshift(cds, pos1, deleted=0, inserted=""):
    """Return the first affected codon, PTC codon, PTC position and frameshift length.

    The insertion coordinate is the base before the edit. If it ends a
    codon, the insertion first affects the next codon.
    """
    mut = apply_indel(cds, pos1, deleted, inserted)
    if deleted:
        first_codon = (pos1 - 1) // 3 + 1
    else:
        first_codon = pos1 // 3 + 1
    start0 = (first_codon - 1) * 3
    aas, stop_i = translate_from(mut, start0)
    if stop_i is None:
        return first_codon, None, None, None
    ptc_codon = first_codon + len(aas) - 1
    return first_codon, ptc_codon, stop_i + 1, len(aas)


def nmd_call(ptc_cds_pos, cds_len, juncs):
    """
    Rule-based NMD prediction. Returns (call, distance_to_last_junction, notes).
    50-nt rule: PTC more than 50 nt upstream of the LAST exon-exon junction -> NMD-triggering.
    Last-exon rule and <50 nt -> escape. Start-proximal (<~200 nt / first ~150 nt) -> possible escape.
    """
    notes = []
    if not juncs:
        return "ESCAPE (single-exon CDS)", None, notes
    last_j = juncs[-1]
    dist = last_j - ptc_cds_pos           # >0 means PTC lies upstream of the last junction
    if ptc_cds_pos > last_j:
        return "ESCAPE (PTC in last exon)", dist, notes
    if dist <= 50:
        return f"ESCAPE (only {dist} nt upstream of last junction)", dist, notes
    if ptc_cds_pos <= 150:
        notes.append("start-proximal: reinitiation may allow escape")
        return "TRIGGER (uncertain: start-proximal)", dist, notes
    return "TRIGGER", dist, notes


def hgvs_p(cds, codon, new_aa=None, fs_len=None):
    ref = CODON.get(cds[(codon-1)*3:(codon-1)*3+3], 'X')
    if fs_len is not None:
        return f"p.({AA3.get(ref,'?')}{codon}{AA3.get(new_aa,'?')}fsTer{fs_len})"
    return f"p.{AA3.get(ref,'?')}{codon}{AA3.get(new_aa,'?')}"


def mutant_junctions(lens, edit_pos=None, delta=0, skip_exon_start=None):
    """Exon-exon junctions in the MUTANT transcript.

    The 50-nt rule concerns the distance from the PTC to the last junction of
    the transcript that actually reaches the ribosome - not of the wild type.
    An indel or a skipped exon shifts every junction downstream of the edit, so
    measuring on the wild-type transcript over- or under-states the margin.

    edit_pos/delta  - indel inside an exon (delta <0 deletion, >0 insertion)
    skip_exon_start - CDS position of the first nt of the skipped exon
    Returns (junction_list, mutant_CDS_length).
    """
    L = list(lens)
    if skip_exon_start is not None:
        acc = 0
        for i, l in enumerate(L):
            if acc + 1 == skip_exon_start:
                L.pop(i)
                break
            acc += l
        else:
            raise ValueError(f"no exon starts at c.{skip_exon_start}")
    elif delta:
        acc = 0
        for i, l in enumerate(L):
            if acc < edit_pos <= acc + l:
                L[i] = l + delta
                break
            acc += l
        else:
            raise ValueError(f"position c.{edit_pos} is outside the CDS")
    J, acc = [], 0
    for l in L[:-1]:
        acc += l
        J.append(acc)
    return J, sum(L)
