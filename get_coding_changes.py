#!/usr/bin/env python3
import csv
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq, MutableSeq

#This code finds variants within coding sequences using the ASM294v3 annotation set as a reference. Outputs a csv with all coding sequences variants and some other details
#Third step in this pipeline
#Made with ChatGPT

ref_fasta     = "GCF_000002945.2_ASM294v3_genomic.fna"
gff_file      = "GCF_000002945.2_ASM294v3_genomic.gff"
variants_gff3 = "SZY7388_20_unique_variants.gff3"
output_csv    = "CDS_variants_ASM294v3_vs_SZY7388_20.csv"

#load ref seqs
ref_seqs = {rec.id: rec.seq for rec in SeqIO.parse(ref_fasta, "fasta")}

# ----------------------------
# PARSE GFF: GROUP CDS BY CDS ID
# ----------------------------
cds_by_id = defaultdict(list)
name_by_cdsid = {}

def parse_attrs(attr_str):
    d = {}
    for f in attr_str.strip().split(";"):
        if not f:
            continue
        if "=" in f:
            k, v = f.split("=", 1)
            d[k] = v
    return d

with open(gff_file) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        chrom, src, feature, start, end, score, strand, phase, attrs = line.rstrip("\n").split("\t")
        if feature != "CDS":
            continue
        start, end = int(start), int(end)
        p = 0
        if phase.isdigit():
            p = int(phase)
        attr = parse_attrs(attrs)
        cds_id   = attr.get("ID") or attr.get("protein_id") or attr.get("Parent") or "CDS_without_ID"
        gene     = attr.get("gene") or attr.get("locus_tag") or "NA"

        cds_by_id[cds_id].append({
            "chrom": chrom,
            "start": start,
            "end": end,
            "strand": strand,
            "phase": p
        })
        if cds_id not in name_by_cdsid or name_by_cdsid[cds_id] == "NA":
            name_by_cdsid[cds_id] = gene

# ----------------------------
# BUILD CDS SEQ + GENOMIC→CDS MAP
# ----------------------------
def build_cds_and_map(cds_pieces, chrom):
    """
    Returns:
      cds_seq (str, 5'->3' transcript orientation)
      strand ('+'|'-')
      g2c (dict: genomic_pos -> cds_index)
    We respect 'phase' by trimming that many bases from the 5' end in transcript
    orientation for each CDS piece.
    """
    if not cds_pieces:
        return "", "+", {}

    strand = cds_pieces[0]["strand"]
    pieces = sorted(cds_pieces, key=lambda x: x["start"])
    g2c = {}
    cds_chunks = []
    cds_idx = 0

    if strand == "+":
        for ex in pieces:
            seq_piece = ref_seqs[chrom][ex["start"]-1:ex["end"]]
            if ex["phase"] > 0:
                trimmed = seq_piece[ex["phase"]:] if ex["phase"] < len(seq_piece) else Seq("")
                valid_start = ex["start"] + ex["phase"]
                for i, gp in enumerate(range(valid_start, ex["end"]+1)):
                    g2c[gp] = cds_idx + i
            else:
                trimmed = seq_piece
                for i, gp in enumerate(range(ex["start"], ex["end"]+1)):
                    g2c[gp] = cds_idx + i
            cds_chunks.append(trimmed)
            cds_idx += len(trimmed)
        cds_seq = "".join([str(x) for x in cds_chunks]).upper()
        return cds_seq, strand, g2c

    else:
        for ex in reversed(pieces):
            seq_piece = ref_seqs[chrom][ex["start"]-1:ex["end"]]
            rc = seq_piece.reverse_complement()
            if ex["phase"] > 0:
                trimmed_rc = rc[ex["phase"]:] if ex["phase"] < len(rc) else Seq("")
                valid_end = ex["end"] - ex["phase"]
                length = max(0, valid_end - ex["start"] + 1)
                for i in range(length):
                    gp = valid_end - i
                    g2c[gp] = cds_idx + i
            else:
                trimmed_rc = rc
                length = ex["end"] - ex["start"] + 1
                for i in range(length):
                    gp = ex["end"] - i
                    g2c[gp] = cds_idx + i
            cds_chunks.append(trimmed_rc)
            cds_idx += len(trimmed_rc)
        cds_seq = "".join([str(x) for x in cds_chunks]).upper()
        return cds_seq, strand, g2c

# ----------------------------
# HELPERS
# ----------------------------
def revcomp_if_minus(s, strand):
    s = s.upper()
    return str(Seq(s).reverse_complement()) if strand == "-" else s

def aa_contexts(ref_cds, alt_cds, cds_index):
    """Return (Context_REF_AA, Context_ALT_AA) with [brackets] around the
    amino acid(s) affected starting at aa_index = cds_index//3 (±5 aa window)."""
    ref_aa = str(Seq(ref_cds).translate(to_stop=False))
    alt_aa = str(Seq(alt_cds).translate(to_stop=False))

    aa_index = cds_index // 3
    left = max(0, aa_index - 5)
    right = aa_index + 6

    ref_slice = list(ref_aa[left:right])
    alt_slice = list(alt_aa[left:right])

    pos_in_slice = aa_index - left
    if 0 <= pos_in_slice < len(ref_slice):
        ref_slice[pos_in_slice] = "[" + ref_slice[pos_in_slice] + "]"
    if 0 <= pos_in_slice < len(alt_slice):
        alt_slice[pos_in_slice] = "[" + alt_slice[pos_in_slice] + "]"

    return "".join(ref_slice), "".join(alt_slice)

def genomic_nt_contexts(chrom_seq, start_1based, ref, alt, flank=10):
    """
    Build NT contexts directly in genomic orientation (NO reverse-complement anywhere).
    start_1based: variant start on genome (1-based)
    ref/alt: as reported in variants GFF3 (genomic orientation)
    Returns (Context_REF_NT, Context_ALT_NT) with [REF] / [ALT] bracketed.
    """
    ref = ref.upper()
    alt = alt.upper()
    ref_len = len(ref)

    # zero-based slices
    left_start = max(1, start_1based - flank) - 1
    left_end   = start_1based - 1
    ref_mid_start0 = start_1based - 1
    ref_mid_end0   = ref_mid_start0 + ref_len

    left  = str(chrom_seq[left_start:left_end]).upper()
    mid   = str(chrom_seq[ref_mid_start0:ref_mid_end0]).upper()  # should equal REF
    right = str(chrom_seq[ref_mid_end0:ref_mid_end0 + flank]).upper()

    # REF context (always brackets the REF allele)
    ctx_ref = f"{left}[{mid}]{right}"

    # ALT context: same left/right boundaries, but replace REF segment by ALT
    ctx_alt = f"{left}[{alt}]{right}"

    return ctx_ref, ctx_alt

# ----------------------------
# PROCESS VARIANTS
# ----------------------------
rows = []
with open(variants_gff3) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        chrom, src, vtype, start, end, score, vstrand, phase, attrs = line.rstrip("\n").split("\t")
        start, end = int(start), int(end)
        if vtype not in ("SNP", "INS", "DEL"):
            continue

        attr = parse_attrs(attrs)
        vref = (attr.get("Ref", "")).upper()
        valt = (attr.get("Alt", "")).upper()

        # Build genomic-orientation NT contexts (NO strand logic)
        if chrom not in ref_seqs:
            continue
        ctx_ref_nt, ctx_alt_nt = genomic_nt_contexts(ref_seqs[chrom], start, vref, valt, flank=10)

        # Try each CDS on this chromosome for overlap
        for cds_id, pieces in cds_by_id.items():
            if not pieces or pieces[0]["chrom"] != chrom:
                continue

            # quick overlap check
            overlaps = False
            for ex in pieces:
                if (start >= ex["start"] and end <= ex["end"]):
                    overlaps = True
                    break
            if not overlaps:
                continue

            # Build CDS and map genomic→CDS
            ref_cds, cds_strand, g2c = build_cds_and_map(pieces, chrom)
            if not ref_cds:
                continue

            # Ensure we can map the starting genomic base into the CDS index
            if start not in g2c:
                # Try nudging rightwards within the variant span (helps phased-away starts)
                mapped = False
                max_try = max(end, start + max(len(vref), 1) - 1)
                for gp in range(start, max_try + 1):
                    if gp in g2c:
                        start = gp
                        mapped = True
                        break
                if not mapped or start not in g2c:
                    continue

            cds_index = g2c[start]

            # Convert REF/ALT to transcript orientation ONLY for applying the mutation in CDS
            ref_tr = revcomp_if_minus(vref, cds_strand)
            alt_tr = revcomp_if_minus(valt, cds_strand)

            # Apply mutation generically at cds_index (works for SNP/INS/DEL)
            if len(ref_tr) == 0:
                # purely defensive; shouldn't happen
                continue
            mut_cds = ref_cds[:cds_index] + alt_tr + ref_cds[cds_index + len(ref_tr):]
            alt_cds = mut_cds

            # AA contexts (strand-aware because ref_cds/alt_cds already in transcript orientation)
            ctx_ref_aa, ctx_alt_aa = aa_contexts(ref_cds, alt_cds, cds_index)

            rows.append({
                "Gene":      name_by_cdsid.get(cds_id, "NA"),
                "CDS_ID":    cds_id,
                "Chrom":     chrom,
                "Pos":       start,
                "Strand":    cds_strand,
                "Type":      vtype,
                "Ref":       vref,
                "Alt":       valt,
                "Context_REF_NT": ctx_ref_nt,
                "Context_ALT_NT": ctx_alt_nt,
                "Context_REF_AA": ctx_ref_aa,
                "Context_ALT_AA": ctx_alt_aa
            })

# ----------------------------
# WRITE CSV
# ----------------------------
fieldnames = [
    "Gene","CDS_ID","Chrom","Pos","Strand","Type","Ref","Alt",
    "Context_REF_NT","Context_ALT_NT","Context_REF_AA","Context_ALT_AA"
]
with open(output_csv, "w", newline="") as out:
    w = csv.DictWriter(out, fieldnames=fieldnames)
    w.writeheader()
    for r in rows:
        w.writerow(r)

print(f"Done. Wrote {len(rows)} CDS-overlapping variants to {output_csv}")





