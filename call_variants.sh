#!/bin/bash

ml minimap2/2.26
ml samtools/1.20
ml bcftools/1.16

#This script uses minimap2 to map a reference genome to another genome and look for mutations. It will  detect SNPs, INS, and DEL, but not large structural rearrangements
#It is primarily meant for comparing isolates of the same species / strain, such as for identifying genes that could contribute to a phenotype in multiple lab pombe strains
#The script outputs a gff3 file and gtf, although the gtf does not properly include the REF and ALT allele annotations as of this version.
#SZY5521 = Med, SZY5658 = Small, SZY5827 = Large, SZY7388 = Jumbo
#First step in this pipeline
#Made with ChatGPT

#Reference genome and alternate genome
REF="GCF_000002945.2_ASM294v3_genomic.fna"
ALT="SZY7388_polished_assembly.fasta"

OUTDIR="SNP_comparisons"
PREFIX="ASM294v3_vs_SZY7388"
THREADS=8
MIN_ALIGN_LEN=1000 #This sets the minimum length mapped regions the variant caller considers (a mapped contig must be at least X basepairs)

mkdir -p "$OUTDIR"


# ----------- Output names -----------
PAF="${OUTDIR}/${PREFIX}.paf"
RAW_VCF="${OUTDIR}/${PREFIX}.raw.vcf"
VCF="${OUTDIR}/${PREFIX}.vcf.gz"
BAM="${OUTDIR}/${PREFIX}.bam"
GFF3="${OUTDIR}/${PREFIX}_variants.gff3"
GTF="${OUTDIR}/${PREFIX}_variants.gtf"


#PAF for paftools downstream
minimap2 -t "${THREADS}" -cx asm5 --cs=long "${REF}" "${ALT}" \
  | LC_ALL=C sort -k6,6 -k8,8n > "${PAF}"
#sorting by target (ref) and tStart is important for paftools to walk the genome in order,
#even across minus-strand (inverted) segments.

#BAM for visualization
minimap2 -t $THREADS -ax asm5 "$REF" "$ALT" \
  | samtools sort -@ $THREADS -o "$BAM" -
samtools index "$BAM"

#paftools.js comes with minimap2 and is used to call variants
paftools.js call -L "${MIN_ALIGN_LEN}" -f "${REF}" "${PAF}" > "${RAW_VCF}"

#sort the vcf
bcftools sort "${RAW_VCF}" \
  | bcftools norm -m -both -f "${REF}" -Oz -o "${VCF}"
bcftools index -f "${VCF}"


#building gff3 with awk
{
  echo "##gff-version 3"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "${VCF}" \
  | awk -v OFS="\t" '
    {
      chrom=$1; pos=$2; ref=$3; alt=$4;
      rl=length(ref); al=length(alt);
      start=pos; end=pos + rl - 1;
      if (rl==1 && al==1)      type="SNP";
      else if (al>rl)          type="INS";
      else if (al<rl)          type="DEL";
      else                     type="MNV";
      id   = sprintf("var:%s:%s:%s>%s", chrom, pos, ref, alt);
      name = sprintf("%s:%s %s>%s (%s)", chrom, pos, ref, alt, type);
      # IMPORTANT: use capitalized keys (Ref, Alt, Type) and no spaces around semicolons
      printf "%s\tVCF\t%s\t%d\t%d\t.\t.\t.\tID=%s;Name=%s;Ref=%s;Alt=%s;Type=%s\n",
             chrom, type, start, end, id, name, ref, alt, type;
    }'
} > "${GFF3}"


#building gtf with awk
awk -v OFS="\t" '
  $0 !~ /^#/ {
    chrom=$1; src=$2; type=$3; start=$4; end=$5; attr=$9;
    Ref=""; Alt=""; VType=type; ID="";
    n=split(attr, A, ";");
    for(i=1;i<=n;i++){
      split(A[i],B,"=");
      key=B[1]; val=B[2];
      if(key=="Ref")  Ref=val;
      else if(key=="Alt")  Alt=val;
      else if(key=="Type") VType=val;
      else if(key=="ID")   ID=val;
    }
    if (ID=="") ID=sprintf("var:%s:%s:%s>%s", chrom, start, Ref, Alt);
    Name = sprintf("%s:%s %s>%s (%s)", chrom, start, Ref, Alt, VType);

    # Column 3 = VType (SNP/INS/DEL/MNV) so Geneious colors by type
    # Use capitalized attribute keys in GTF too
    print chrom,"VCF",VType,start,end,".",".",".",
          "gene_id \"" ID "\"; transcript_id \"" ID "\"; Name \"" Name "\"; Ref \"" Ref "\"; Alt \"" Alt "\"; Type \"" VType "\";";
  }' "${GFF3}" > "${GTF}"

echo "Outputs:"
echo "  BAM   : $BAM "
echo "  VCF   : $VCF "
echo "  GFF3  : $GFF3 "
echo "  GTF   : $GTF  "
