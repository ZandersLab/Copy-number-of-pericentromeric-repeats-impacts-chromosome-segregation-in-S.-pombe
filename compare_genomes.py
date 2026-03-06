#!/usr/bin/env python3
from collections import defaultdict
from typing import Dict, Tuple, Set, List

#This script compares variant GFF3 files across the four swap strains. For each strain it writes an output gff3 with:
#1) variants present only in that strain
#2) variants present in the other three strains put absent in that strain
#Excludes large structural indels with MAX_INDEL_LEN
#Second step in this pipeline
#Made with ChatGPT


strain_files = {
    "SZY5521": "ASM294v3_vs_SZY5521_final_polish_variants.gff3",
    "SZY5658": "ASM294v3_vs_SZY5658_final_polish_variants.gff3",
    "SZY5827": "ASM294v3_vs_SZY5827_final_polish_variants.gff3",
    "SZY7388_20": "ASM294v3_vs_SZY7388_20_final_polish_variants.gff3",
}

output_template = "{strain}_unique_variants.gff3"
MAX_INDEL_LEN = 1000

# ---------------- END SETTINGS ----------------


VariantKey = Tuple[str, str, int, int, str, str]  # (chrom, type, start, end, ref, alt)


def parse_ref_alt(attr_str: str) -> Tuple[str | None, str | None]:
    ref = None
    alt = None
    for field in attr_str.split(";"):
        field = field.strip()
        if not field or "=" not in field:
            continue
        key, value = field.split("=", 1)
        key = key.strip()
        value = value.strip()
        if key == "Ref":
            ref = value
        elif key == "Alt":
            alt = value
    return ref, alt


def read_gff_variants(path: str) -> Dict[VariantKey, str]:
    variants: Dict[VariantKey, str] = {}

    with open(path, "r") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            if len(cols) < 9:
                continue

            chrom = cols[0]
            vtype = cols[2]  # SNP / INS / DEL (or other)
            start = cols[3]
            end = cols[4]
            attrs = cols[8]

            ref, alt = parse_ref_alt(attrs)
            if ref is None:
                ref = "."
            if alt is None:
                alt = "."

            try:
                start_i = int(start)
                end_i = int(end)
            except ValueError:
                continue

            # Skip large INS/DEL (based on |len(Alt) - len(Ref)|)
            if vtype in ("INS", "DEL"):
                indel_len = abs(len(alt) - len(ref))
                if indel_len > MAX_INDEL_LEN:
                    continue

            key: VariantKey = (chrom, vtype, start_i, end_i, ref, alt)

            # Keep the first occurrence if duplicates exist
            if key not in variants:
                variants[key] = line

    return variants


def add_unique_pattern_attr(line: str, pattern_value: str) -> str:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 9:
        return line

    attrs = cols[8]
    if attrs == "." or attrs.strip() == "":
        new_attrs = f"UniquePattern={pattern_value}"
    else:
        new_attrs = attrs + f";UniquePattern={pattern_value}"
    cols[8] = new_attrs
    return "\t".join(cols)


def compute_overlap_flags(presence: Dict[VariantKey, Set[str]]) -> Dict[VariantKey, bool]:
    """
    Given presence dict { key -> set(strain_ids) }, compute whether each key
    overlaps any other key with a different presence pattern.

    Returns:
      has_overlap: { key -> bool }
    """
    has_overlap = {key: False for key in presence}

    # Group keys by chromosome
    keys_by_chrom: Dict[str, List[VariantKey]] = defaultdict(list)
    for key in presence:
        chrom = key[0]
        keys_by_chrom[chrom].append(key)

    # For each chromosome, sort by start and sweep
    for chrom, keys in keys_by_chrom.items():
        keys.sort(key=lambda k: k[2])  # start

        n = len(keys)
        for i in range(n):
            start_i = keys[i][2]
            end_i = keys[i][3]
            patt_i = presence[keys[i]]

            for j in range(i + 1, n):
                start_j = keys[j][2]
                end_j = keys[j][3]

                # No more overlaps possible for this i
                if start_j > end_i:
                    break

                # Overlap if intervals intersect
                if start_j <= end_i and end_j >= start_i:
                    patt_j = presence[keys[j]]
                    if patt_i != patt_j:
                        has_overlap[keys[i]] = True
                        has_overlap[keys[j]] = True

    return has_overlap


def pattern_for_set(strains_here: Set[str], strains_all: List[str]) -> str:
    """
    Create a stable label like:
      only_SZY5521
      present_SZY5521_SZY5658_SZY5827
      present_all_four
    """
    if len(strains_here) == 1:
        return f"only_{next(iter(strains_here))}"

    if len(strains_here) == len(strains_all):
        return "present_all_four"

    ordered = [s for s in strains_all if s in strains_here]
    return "present_" + "_".join(ordered)


def main():
    if len(strain_files) != 4:
        raise SystemExit("strain_files must contain exactly 4 strains")

    # Read variants for each strain
    variants_by_strain: Dict[str, Dict[VariantKey, str]] = {}
    presence: Dict[VariantKey, Set[str]] = defaultdict(set)

    for strain, path in strain_files.items():
        vdict = read_gff_variants(path)
        variants_by_strain[strain] = vdict
        for key in vdict:
            presence[key].add(strain)

    strains = list(strain_files.keys())

    # Compute overlap flags for all variants
    has_overlap = compute_overlap_flags(presence)

    # For each strain, determine variants "unique" to that strain
    for strain in strains:
        others = [s for s in strains if s != strain]
        others_set = set(others)

        out_path = output_template.format(strain=strain)
        with open(out_path, "w") as out:
            out.write("##gff-version 3\n")
            out.write(f"##Unique variants for {strain} relative to the other three strains\n")
            out.write("##Includes variants present only in this strain (1-of-4), "
                      "and variants present in the other three strains but absent in this one (3-of-4).\n")

            # 1) Variants present only in this strain
            keys_this = sorted(
                variants_by_strain[strain].keys(),
                key=lambda k: (k[0], k[2], k[3], k[1], k[4], k[5])
            )

            for key in keys_this:
                strains_here = presence[key]
                if strains_here == {strain}:
                    line = variants_by_strain[strain][key]
                    base_pattern = f"{strain}_only"
                    pattern = base_pattern + ("_overlap" if has_overlap.get(key, False) else "_no_overlap")
                    out.write(add_unique_pattern_attr(line, pattern) + "\n")

            # 2) Variants present in the other three strains but not this one (3-of-4)
            # Take the line from any source strain that contains the key.
            for key, strains_here in presence.items():
                if strains_here == others_set:
                    # choose a source strain that has the record (first of others)
                    source_strain = None
                    for s in others:
                        if key in variants_by_strain[s]:
                            source_strain = s
                            break
                    if source_strain is None:
                        continue

                    line = variants_by_strain[source_strain][key]
                    base_pattern = f"{'_and_'.join(others)}_not_{strain}"
                    pattern = base_pattern + ("_overlap" if has_overlap.get(key, False) else "_no_overlap")
                    out.write(add_unique_pattern_attr(line, pattern) + "\n")


if __name__ == "__main__":
    main()
