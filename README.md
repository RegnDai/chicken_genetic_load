## Software and resources

| Software | Version |
|---|---|
| BCFtools (incl. `+setGT`, `+fill-tags`, `+split-vep`) | 1.22 |
| Ensembl VEP (merged cache 114) | 114.2 |
| PLINK | 2.0 a7.3 |
| R | 4.5.3 |
| brms | 2.23.0 |

| Resource | Source |
|---|---|
| Reference | GRCg7b (bGalGal1.mat.broiler.GRCg7b) |
| Ancestral alleles (Anc26) | Ensembl release 112, Fowl 10-way alignment |
| Consequences and SIFT | Ensembl VEP merged cache, release 114 |
| Protein sequences | Ensembl release 114 chicken peptides |
| VESM_3B | [ntranoslab/vesm](https://github.com/ntranoslab/vesm) |
| GPN-Star | [songlab/gpn-star-scores](https://huggingface.co/datasets/songlab/gpn-star-scores), `gpn-star-galGal6-v77-85m` |

## References
Ancestral allele inference
- [Bortoluzzi et al.](https://peercommunityjournal.org/item/10.24072/pcjournal.474.pdf)

Singleton enrichment
- [Ye et al.](https://www.nature.com/articles/s41586-026-11005-5)

Code adapted from Oliver P. Stuart:
- [Deleterious mutation analysis](https://github.com/OliverPStuart/Daustralis_Purging_Manuscript/blob/main/Scripts/RScripts/deleterious_mutation_analysis.R)
- [Jackknife analysis](https://github.com/OliverPStuart/2025_Jackknife_Review/blob/main/code/analysis_code.R)

## 1. Assemble the SNP panels and annotate derived alleles

Start with the joint, site-QC-passed autosomal SNP VCF, retaining per-sample DP and GQ. Mask individual GTs first. A single `|` combines conditions within each sample. Recalculate missingness after each group subset and recompute pooled AC and AN from all 415 genotypes.

```bash
set -euo pipefail
bcftools view -m2 -M2 -v snps -Ou siteQC.autosomes.vcf.gz |
  bcftools +setGT -Oz -o qc.autosomes.vcf.gz -- -t q -n . \
    -i 'FMT/DP<8 | FMT/GQ<20 | FMT/DP="." | FMT/GQ="."'
bcftools index -f qc.autosomes.vcf.gz
mkdir -p callable_panels
panels=()
for group in G16_A1 G16_A2 G16_A3 G21_A1 G21_A2 G21_A3; do
  panel="callable_panels/${group}.bcf"
  bcftools view -S "groups/${group}.txt" -Ou qc.autosomes.vcf.gz |
    bcftools +fill-tags -Ou -- -t F_MISSING |
    bcftools view -i 'INFO/F_MISSING<=0.05' -G -Ob -o "$panel"
  bcftools index -f "$panel"
  panels+=("$panel")
done
bcftools isec -n=6 -c none -w1 -Ob -o common.keys.bcf "${panels[@]}"
bcftools index -f common.keys.bcf
bcftools isec -n=2 -c none -w1 -Ou qc.autosomes.vcf.gz common.keys.bcf |
  bcftools +fill-tags -Ou -- -t AC,AN,AF,F_MISSING |
  bcftools view -i 'INFO/AC>0 && INFO/AC<INFO/AN' -Oz -o callable.vcf.gz
bcftools index -f callable.vcf.gz
```

Exact allele matching in `isec` preserves CHROM, POS, REF and ALT. The second intersection takes genotypes from the joint VCF. The expected common-callable output contains 4,736,939 SNPs.

### Ancestral allele, VEP/SIFT, chCADD and GERP

Set `ANN_DIR` to the absolute directory containing the indexed Anc26 and chCADD files. Set `VEP_CACHE`, `GERP_BIGWIG` and `JVARKIT_JAR` to absolute paths. The loop runs chromosomes 1–39. Use the same GRCg7b contig names in the VCF and annotation resources. The Anc26 table from the Ensembl 112 Fowl 10-way alignment has chromosome, 1-based position, chicken base and ancestral base. The chCADD v2 table has chromosome, position, REF, ALT, raw score and PHRED score. Both tables must be coordinate-sorted, bgzip-compressed and tabix-indexed (`tabix -s 1 -b 2 -e 2`). The cohort contains **3,312,851** common-callable SNPs with an uppercase A/C/G/T ancestral call equal to REF across autosomes. ALT is derived on this restricted panel. The filter below excludes AA = ALT and any lowercase or ambiguous AA strings as supplied by the annotation file. Alleles and genotypes retain their original orientation.

```bash
set -euo pipefail
root="$PWD"
mkdir -p annotation
for chr in $(seq 1 39); do
  mkdir -p "annotation/chr${chr}"
  (
    set -euo pipefail
    cd "annotation/chr${chr}"
    printf '%s\n' '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele">' > AA.hdr
    printf '%s\n' '##INFO=<ID=CADD,Number=1,Type=Float,Description="chCADD v2 PHRED score">' > CADD.hdr
    bcftools view -r "$chr" -Oz -o chr.vcf.gz "$root/callable.vcf.gz"
    bcftools index -f chr.vcf.gz
    bcftools annotate -a "$ANN_DIR/anc26.chr${chr}.tsv.gz" -c CHROM,POS,-,INFO/AA -h AA.hdr -Ou chr.vcf.gz |
      bcftools view -i '(REF="A" && AA="A") || (REF="C" && AA="C") || (REF="G" && AA="G") || (REF="T" && AA="T")' \
        -Oz -o aa.vcf.gz

    vep --input_file aa.vcf.gz --output_file vep.vcf.gz --vcf --compress_output bgzip \
        --offline --cache --merged --cache_version 114 --dir_cache "$VEP_CACHE" \
        --species gallus_gallus --assembly bGalGal1.mat.broiler.GRCg7b --sift b --fork 8
    bcftools index -f vep.vcf.gz
    bcftools annotate -a "$ANN_DIR/chCADD.chr${chr}.tsv.gz" -c CHROM,POS,REF,ALT,-,INFO/CADD \
      -h CADD.hdr -Oz -o cadd.vcf.gz vep.vcf.gz
    java -jar "$JVARKIT_JAR" vcfbigwig -T GERP -B "$GERP_BIGWIG" -o gerp.vcf.gz cadd.vcf.gz
    bcftools index -f gerp.vcf.gz
  )
done
printf 'annotation/chr%s/gerp.vcf.gz\n' $(seq 1 39) > chromosome_vcfs.txt
bcftools concat -f chromosome_vcfs.txt -Oz -o genome.vcf.gz
bcftools index -f genome.vcf.gz
```

VEP version was 114.2. Hereafter `genome.vcf.gz` is the combined GRCg7b AA=REF panel. Keep the full merged-cache CSQ for protein matching. The coding-class filters use the worst consequence **among Ensembl transcripts**. The genome-wide score filters use all eligible polarized sites, including those without an Ensembl consequence.

### VESM-3B missense scores

Use Ensembl release 114 chicken protein sequences keyed by transcript. Trim terminal stops, exclude sequences shorter than two residues and keep the first sequence per duplicated transcript ID. The study used VESM_3B for all 19 alternate residues per position in proteins handled by the full-sequence run, then added scores for **observed** missense substitutions in longer proteins. Downstream annotation uses substitution scores from both runs. For a sequence accepted by the full-length model, use the following scoring kernel after loading `VESM_3B` and its tokenizer with the authors’ example. The tokenizer prepends a start token, so a one-based residue position indexes the corresponding logit row. [VESM scoring example](https://github.com/ntranoslab/vesm)

```python
import torch

def substitution_score(model, tokenizer, sequence, position, ref_aa, alt_aa):
    if not (2 <= len(sequence) <= 1022 and 1 <= position <= len(sequence)):
        raise ValueError("Expected 2–1022 residues and a one-based position within this sequence")
    if sequence[position - 1] != ref_aa:
        raise ValueError("Reference residue disagrees with the protein sequence")
    model.eval()
    inputs = tokenizer([sequence], return_tensors="pt").to(next(model.parameters()).device)
    with torch.inference_mode():
        row = model(**inputs).logits[0, position]
    vocab = tokenizer.get_vocab()
    return (row[vocab[alt_aa]] - row[vocab[ref_aa]]).item()
```

Export transcript-level VEP records before choosing the worst transcript. Match VEP's transcript ID (`Feature`), 1-based protein position and amino-acid change to the protein scores. The combined protein-score TSV has columns `seq_id`, `mut_name` (e.g. `A123V`) and `vesm3_score`. The archived scoring output uses versionless ENSGALT identifiers. In an Ensembl peptide FASTA, take the ID from the `transcript:` header field. Normalize both join columns by removing only a terminal dot plus numeric version. If normalization creates conflicting scores for a substitution, stop and resolve the source sequences before joining. The VCF tags `VESM3_*` and archived column `vesm3_score` refer to the **VESM_3B checkpoint** throughout; VESM3 is a separate model.

```bash
bcftools +split-vep genome.vcf.gz -d -s SOURCE=Ensembl \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%Feature\t%Protein_position\t%Amino_acids\t%Consequence\n' \
  > ensembl.transcripts.tsv
```

```r
library(dplyr)
tx_cols <- c("chrom", "pos", "ref", "alt", "seq_id", "residue", "change", "consequence")
tx <- read.delim("ensembl.transcripts.tsv", header = FALSE, col.names = tx_cols,
                 na.strings = ".", stringsAsFactors = FALSE)
stable_id <- function(x) sub("\\.[0-9]+$", "", x)
tx$seq_id <- stable_id(tx$seq_id)
vep_missense <- tx |>
  filter(grepl("(^|&)missense_variant(&|$)", consequence),
         grepl("^[0-9]+$", residue), grepl("^[ACDEFGHIKLMNPQRSTVWY]/[ACDEFGHIKLMNPQRSTVWY]$", change)) |>
  mutate(mut_name = paste0(substr(change, 1, 1), residue, substr(change, 3, 3))) |>
  distinct(chrom, pos, ref, alt, seq_id, mut_name)
protein_scores <- read.delim("vesm3.substitutions.tsv.gz") |>
  transmute(seq_id = stable_id(seq_id), mut_name, vesm3_score) |>
  distinct()
stopifnot(!anyDuplicated(protein_scores[c("seq_id", "mut_name")]))
joined <- left_join(vep_missense, protein_scores, by = c("seq_id", "mut_name"),
                    relationship = "many-to-one")
print(summarise(joined, rows = n(), matched_rows = sum(is.finite(vesm3_score)),
                variants = n_distinct(chrom, pos, ref, alt)))
vesm_sites <- joined |>
  filter(is.finite(vesm3_score)) |>
  group_by(chrom, pos, ref, alt) |>
  summarise(VESM3_MIN_SCORE = min(vesm3_score), VESM3_MEAN_SCORE = mean(vesm3_score),
            VESM3_N_TX = n_distinct(seq_id), .groups = "drop")
write.table(vesm_sites, "vesm.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
```

```bash
LC_ALL=C sort -k1,1V -k2,2n vesm.tsv | bgzip -c > vesm.tsv.gz
tabix -f -s 1 -b 2 -e 2 vesm.tsv.gz
cat > vesm.hdr <<'HDR'
##INFO=<ID=VESM3_MIN_SCORE,Number=1,Type=Float,Description="Minimum VESM-3B substitution score">
##INFO=<ID=VESM3_MEAN_SCORE,Number=1,Type=Float,Description="Mean VESM-3B substitution score">
##INFO=<ID=VESM3_N_TX,Number=1,Type=Integer,Description="Number of matched Ensembl transcripts">
HDR
bcftools index -f genome.vcf.gz
bcftools annotate -a vesm.tsv.gz -h vesm.hdr \
  -c CHROM,POS,REF,ALT,VESM3_MIN_SCORE,VESM3_MEAN_SCORE,VESM3_N_TX \
  -Oz -o genome.vesm.vcf.gz genome.vcf.gz
bcftools +split-vep genome.vesm.vcf.gz -s SOURCE=Ensembl -c CSQ -x -Ou |
  bcftools +split-vep -s worst -p WORST_ -c Consequence,SIFT,SOURCE -x -Oz -o coding.worst.vcf.gz
```

The 1.22 plugin treats the name of its structured annotation tag (`CSQ`) specially in `-c`. The first invocation rewrites CSQ with retained transcripts. The second selects the worst of those transcripts. The SIFT category therefore describes one worst Ensembl transcript. VESM-3B summarizes the most damaging score among all exactly matched Ensembl missense substitutions for that allele and is intersected with the worst-missense site class for load. The Fig. 2 comparison is allele-level and can reflect differences in transcript choice as well as predictor scores.

```bash
bcftools query -f '%WORST_SOURCE\n' coding.worst.vcf.gz |
  awk '{n[$0]++} END {k=0; for (s in n) {print s, n[s]; k++}; exit !(k==1 && ("Ensembl" in n))}'
```

**Matching and score availability.** In the study's autosomal annotation run, 160,825 of 160,832 transcript–substitution rows matched exactly (99.9956%). Scores were recovered for 68,295 of 68,301 distinct variants (99.9912%). These counts precede the final common-callable, AA=REF and worst-missense restrictions.

**Score files.** The study's scoring output comprises per-chromosome `*.with_long_observed.csv.gz` files (columns `seq_id,mut_name,vesm_score`), which combine the full-sequence run with the observed long-protein supplement, and `*.long_observed_rescue.csv.gz` files holding the long-protein subset alone. The substitution tables are not distributed with this document. The sequence-window implementation used for the long proteins was not recovered, so those scores can be reused but not regenerated. To build the join table `vesm3.substitutions.tsv.gz` from the combined files without changing the score strings:

```python
import csv, gzip
from pathlib import Path

files = sorted(Path("output/vesm-3b_ensembl-114_by-chrom_with_long_observed").glob("*.with_long_observed.csv.gz"))
if not files:
    raise FileNotFoundError("Combined *.with_long_observed.csv.gz files required")
with gzip.open("vesm3.substitutions.tsv.gz", "wt", newline="") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["seq_id", "mut_name", "vesm3_score"])
    for f in files:
        with gzip.open(f, "rt", newline="") as stream:
            for r in csv.DictReader(stream):
                w.writerow([r["seq_id"], r["mut_name"], r["vesm_score"]])
```

### slivar rules and individual genotype counts

The Bash variables below expand to the site expressions passed to `slivar expr --info`. Synonymous requires the exact consequence. LoF and missense inspect each term of a compound consequence. For SIFT, remove the score in parentheses and compare the remaining label exactly. Low-confidence SIFT predictions enter the separate Fig. 2 stratification. For numeric annotations, test presence before applying the cutoff so that a genuine score of zero remains eligible.

```bash
has_csq='("WORST_Consequence" in INFO) && INFO.WORST_Consequence && INFO.WORST_Consequence!="."'
terms='INFO.WORST_Consequence.split("&")'
syn="$has_csq && INFO.WORST_Consequence==\"synonymous_variant\""
miss="$has_csq && $terms.indexOf(\"missense_variant\")>=0"
lof="$has_csq && ($terms.indexOf(\"stop_gained\")>=0 || $terms.indexOf(\"splice_donor_variant\")>=0 || $terms.indexOf(\"splice_acceptor_variant\")>=0)"
has_sift='("WORST_SIFT" in INFO) && INFO.WORST_SIFT && INFO.WORST_SIFT!="."'
sift_label='INFO.WORST_SIFT.split("(")[0]'
sift_del="$miss && $has_sift && $sift_label==\"deleterious\""
sift_tol="$miss && $has_sift && $sift_label==\"tolerated\""
vesm="$miss && (\"VESM3_MIN_SCORE\" in INFO) && INFO.VESM3_MIN_SCORE!=\".\" && INFO.VESM3_MIN_SCORE<-7.5"
cadd_del='("CADD" in INFO) && INFO.CADD!="." && INFO.CADD>=20'
cadd_ref='("CADD" in INFO) && INFO.CADD!="." && INFO.CADD<3'
gerp_del='("GERP" in INFO) && INFO.GERP!="." && INFO.GERP>1.35'
gerp_ref='("GERP" in INFO) && INFO.GERP!="." && INFO.GERP<0'
```

```bash
count_class() {
  local category="$1" input="$2" rule="$3"
  SLIVAR_SUMMARY_FILE="${category}.counts.tsv" slivar expr \
    --vcf "$input" --out-vcf "${category}.vcf.gz" --pass-only --info "$rule" \
    --sample-expr "${category}_het: sample.het" \
    --sample-expr "${category}_hom_alt: sample.hom_alt" \
    --sample-expr "${category}_hom_ref: sample.hom_ref" \
    --sample-expr "${category}_unknown: sample.unknown"
}
tx=coding.worst.vcf.gz
count_class synonymous "$tx" "$syn"
count_class lof "$tx" "$lof"
count_class missense_deleterious "$tx" "$sift_del"
count_class missense_tolerated "$tx" "$sift_tol"
count_class vesm3_lt_minus7p5 "$tx" "$vesm"
count_class cadd_ge20 genome.vcf.gz "$cadd_del"
count_class cadd_lt3 genome.vcf.gz "$cadd_ref"
count_class gerp_gt1p35 genome.vcf.gz "$gerp_del"
count_class gerp_lt0 genome.vcf.gz "$gerp_ref"
```

The archived VESM-3B class contains **2,336 sites**. For the slivar GERP filter, use the stored VCF Float directly. A GERP score displayed as 1.35 can be stored as 1.35000002384 and pass `>1.35`. Applying this threshold to rounded text can change membership.

For each class and bird, `called = het + hom_alt + hom_ref`. Exclude `unknown` from the denominator in Section 4. For coding-class comparisons, use synonymous as reference. For chCADD and GERP, use the corresponding low-score class.

### GPN-Star lookup on galGal6 and transfer to GRCg7b

Use the precomputed `gpn-star-galGal6-v77-85m` scores. For a fresh liftover, `lookup_input_7b.vcf.gz` denotes the GRCg7b SNP set submitted for scoring. With the archived scored galGal6 VCF and its original variant keys, start at the `bcftools query` step. Give each SNP its original GRCg7b key **before** changing contig names. In the example `7b.to_chain.tsv` maps numeric GRCg7b labels to the names in the source chain. Match the galGal6 FASTA to the chain target. `--chromid s` produces short names (e.g. `1`) for matching the indexed score table. Keep galGal6 autosomes 1–33.

```bash
bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Ou lookup_input_7b.vcf.gz |
  bcftools annotate --rename-chrs 7b.to_chain.tsv -Oz -o keyed.7b.vcf.gz
CrossMap vcf --chromid s GCF_016699485.2ToGalGal6.over.chain.gz keyed.7b.vcf.gz galGal6.fa lifted.vcf
bcftools sort -Oz -o lifted.vcf.gz lifted.vcf
bcftools index -f lifted.vcf.gz
bcftools view -r "$(seq -s, 1 33)" -Oz -o lifted.auto.vcf.gz lifted.vcf.gz
bcftools index -f lifted.auto.vcf.gz
printf '%s\n' '##INFO=<ID=GPNSTAR_SCORE,Number=1,Type=Float,Description="GPN-Star galGal6 score">' > gpn6.hdr
bcftools annotate -a gpnstar_lookup.galGal6.tsv.gz -h gpn6.hdr \
  -c CHROM,POS,REF,ALT,INFO/GPNSTAR_SCORE -Oz -o scored.6a.vcf.gz lifted.auto.vcf.gz
bcftools query -f '%ID\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/GPNSTAR_SCORE\n' scored.6a.vcf.gz > lifted.tsv
```

Build a GRCg7b score table from unique, allele-consistent mappings. This Python example uses the source keys generated above and preserves the original GRCg7b allele orientation.

```python
import pandas as pd

m = pd.read_csv("lifted.tsv", sep="\t", header=None, dtype=str, na_values=["."],
                names=["id7", "chr6", "pos6", "ref6", "alt6", "score"])
src = m["id7"].str.rsplit(":", n=3, expand=True)
src.columns = ["chrom", "pos", "ref", "alt"]
complement = str.maketrans("ACGT", "TGCA")
same = (src.ref == m.ref6) & (src.alt == m.alt6)
reverse = (src.ref.str.translate(complement) == m.ref6) & (src.alt.str.translate(complement) == m.alt6)
unique = ~m.id7.duplicated(False) & ~m.duplicated(["chr6", "pos6", "ref6", "alt6"], keep=False)
keep = unique & (same | reverse) & m.score.notna() & src.notna().all(axis=1)
src.assign(score=m.score).loc[keep].to_csv("scores7.tsv", sep="\t", header=False, index=False)
m.loc[keep, "id7"].to_csv("gpn.keep.ids", header=False, index=False)  # for the galGal6 class VCFs
```

```bash
LC_ALL=C sort -k1,1V -k2,2n scores7.tsv | bgzip -c > scores7.tsv.gz
tabix -f -s 1 -b 2 -e 2 scores7.tsv.gz
printf '%s\n' '##INFO=<ID=GPNSTAR_SCORE_6A,Number=1,Type=Float,Description="galGal6 score linked to GRCg7b">' > gpn7.hdr
bcftools annotate -a scores7.tsv.gz -h gpn7.hdr -c CHROM,POS,REF,ALT,INFO/GPNSTAR_SCORE_6A \
  -Oz -o genome.gpn7.vcf.gz genome.vcf.gz
bcftools view -i 'INFO/GPNSTAR_SCORE_6A!="." && INFO/GPNSTAR_SCORE_6A<=-7' \
  -Oz -o gpn.del.vcf.gz genome.gpn7.vcf.gz
bcftools view -i 'INFO/GPNSTAR_SCORE_6A!="." && ABS(INFO/GPNSTAR_SCORE_6A)<=0.5' \
  -Oz -o gpn.ref.vcf.gz genome.gpn7.vcf.gz
```

To obtain per-bird counts from the two selected VCFs, reuse the genotype expressions above:

```bash
count_class gpn_le_minus7 gpn.del.vcf.gz 'true'
count_class gpn_ref_abs_le0p5 gpn.ref.vcf.gz 'true'
```

For GPN-Star R_XY on galGal6, select the allele-consistent records from the scored galGal6 VCF. Retained records carry the GRCg7b alleles or their complements, so ALT remains the derived allele.

```bash
set -euo pipefail
bcftools view -i 'ID=@gpn.keep.ids && INFO/GPNSTAR_SCORE<=-7' -Oz -o gpn6.del.vcf.gz scored.6a.vcf.gz
bcftools view -i 'ID=@gpn.keep.ids && ABS(INFO/GPNSTAR_SCORE)<=0.5' -Oz -o gpn6.ref.vcf.gz scored.6a.vcf.gz
bcftools index -f gpn6.del.vcf.gz
bcftools index -f gpn6.ref.vcf.gz
# galGal6 autosome lengths for the physical blocks (strip any chr prefix to match --chromid s)
awk '{c=$1; sub(/^chr/, "", c)} c ~ /^([1-9]|[12][0-9]|3[0-3])$/ {print c "\t" $2}' galGal6.fa.fai > galGal6.autosomes.genome
```

The study panel had 1,982,328 scored GRCg7b SNPs, including 3,083 deleterious and 952,972 reference sites. Intersect these GRCg7b SNPs with GRCg7b ROH.

**Coordinates used by each analysis**

| Analysis | Variant keys and physical coordinates |
|---|---|
| SIFT, VESM-3B, chCADD and GERP primary annotations | GRCg7b. chCADD and GERP values attached here are carried as INFO during liftover. |
| Fig. 2d overlap and Fig. 2e matched score tails | galGal6 autosomes 1–33 on the mapped dataset. GPN-Star is joined on galGal6. chCADD and GERP keep their original GRCg7b values. |
| GPN-Star normalized R_XY | galGal6 positions and chromosome lengths for physical blocks. Counts and frequencies use the group genotypes and derived alleles at the retained allele-consistent records. |
| Other normalized R_XY comparisons | GRCg7b positions and chromosome lengths for physical blocks. |
| Window scans and both ROH enrichment analyses | GRCg7b SNP positions and GRCg7b ROH intervals, including GPN-Star after score transfer. |
| Per-bird GPN-Star load and phenotype models | Scores carried back to original GRCg7b variants and cohort genotypes. The model score always refers to galGal6 sequence context. |

## 2. Call ROH and summarize genomic diversity (Figs. 1 and 3)

Select complete genotypes across all 415 birds before subsetting. Repeat the group commands for all six groups. BCFtools 1.22 estimates allele frequencies from GTs in the group VCF and uses default transitions without a genetic map.

```bash
bcftools view -f PASS,. -m2 -M2 -v snps -g '^miss' -Oz \
  -o roh.panel.vcf.gz qc.autosomes.vcf.gz
group=G16_A1
bcftools view -S "groups/${group}.txt" -Ob -o "${group}.bcf" roh.panel.vcf.gz
bcftools roh -G 30 --estimate-AF GT,- -O r -o "${group}.roh.tsv" "${group}.bcf"
awk 'BEGIN{OFS="\t"} $1=="RG" && $6>=500000 && $7>=100 && $8>=30 \
     {print $3,$4-1,$5,$2}' "${group}.roh.tsv" > "${group}.roh.bed"
```

The BED contains chromosome, zero-based start, exclusive end and bird ID. `-G 30` uses FORMAT/GT, ignores FORMAT/PL and assigns PL = 30 to unobserved genotypes. The last filter requires segment quality ≥ 30. Individual F_ROH is retained ROH length / **945,968,431 bp**, the summed physical reference lengths of GRCg7b autosomes 1–39 in the genome FASTA index. For Fig. 1, start 1-Mb windows at zero. Average the individual fraction covered, including zeros, within each group. Use actual window lengths for both coverage and pooled site density (sites/Mb). Leave ROH coverage blank on chromosomes shorter than 500 kb. Average the three lines equally for generation summaries.

**Fig. 1 window track.** Make a two-column autosome length file from the GRCg7b FASTA index. The code assumes numeric chromosome names. If the index uses RefSeq IDs, apply the same one-to-one 1–39 alias map as for the VCF. The per-group BED file below retains one row per interval per bird; the caller produces disjoint intervals within each bird. Preserve overlaps between different birds. Averaging individual covered fractions equals summing overlapping base pairs and dividing by (group size × window length).

```bash
awk '$1 ~ /^([1-9]|[12][0-9]|3[0-9])$/ {print $1"\t"$2}' GRCg7b.fa.fai > autosomes.genome
awk '{s+=$2} END{exit !(NR==39 && s==945968431)}' autosomes.genome
bedtools makewindows -g autosomes.genome -w 1000000 > windows.bed
group=G16_A1
n=$(awk 'NF{n++} END{print n}' "groups/${group}.txt")
bedtools intersect -a windows.bed -b "${group}.roh.bed" -wao |
  awk -v n="$n" 'BEGIN{OFS="\t"; OFMT=CONVFMT="%.15g"} NR==FNR{len[$1]=$2;next}
    {key=$1 FS $2 FS $3; if (!(key in bp)) order[++k]=key; bp[key]+=$NF}
    END{for(i=1;i<=k;i++){key=order[i];split(key,w,FS);
      print w[1],w[2],w[3],(len[w[1]]<500000 ? "NA" : bp[key]/(n*(w[3]-w[2])))}}' \
    autosomes.genome - > "${group}.windows.tsv"

# Pooled SNP density. Repeat for vesm3_lt_minus7p5.vcf.gz.
bcftools query -f '%CHROM\t%POS0\t%POS\n' gpn.del.vcf.gz > class.sites.bed
bedtools intersect -a windows.bed -b class.sites.bed -c |
  awk 'BEGIN{OFS="\t"; OFMT=CONVFMT="%.15g"} {print $1,$2,$3,$4,1e6*$4/($3-$2)}' > gpn.density.tsv
```

Use PLINK 2.0 (a.7.3) on the common-callable panel:

```bash
plink2 --vcf callable.vcf.gz --chr-set 39 no-xy --autosome \
  --set-all-var-ids '@:#:$r:$a' --make-pgen --out cohort
plink2 --pfile cohort --chr-set 39 no-xy --het --out diversity
plink2 --pfile cohort --chr-set 39 no-xy --maf 0.05 --geno 0.05 \
  --indep-pairwise 200kb 0.2 --out ld
plink2 --pfile cohort --chr-set 39 no-xy --extract ld.prune.in --pca 10 --out pca
```

Individual H_o = (`OBS_CT` − `O(HOM)`) / `OBS_CT` in the PLINK `.het` output. The PCA retained 7,444 SNPs.

## 3. Compare predictions and singleton enrichment (Fig. 2)

Define pooled singletons as derived AC = 1 and common variants as derived AC/AN > 0.20. For panel a, restrict the overlap to high-confidence SIFT calls. For panels b–c, cross SIFT labels `tolerated`, `deleterious_low_confidence` and `deleterious` with the two VESM-3B classes. Exclude `tolerated_low_confidence` from these strata. Panels b and c use jointly tolerated variants as reference. Panel c displays the three high-confidence SIFT/VESM groups (SIFT only, VESM only, both). Separately, the three within-SIFT tests compare VESM calls within the same stratum and form one BH family. S2 reports their one-sided raw log10 P values; their BH values are listed at the end of Section 5.

Panel d uses GPN-Star < −7, chCADD ≥ 20 and GERP > 1.35. The load and ROH analyses use GPN-Star ≤ −7.

For panel d, count allele-key overlaps among the GPN-Star, chCADD and GERP sets in the lifted galGal6 autosomal SNP table (chromosomes 1–33). For panel e, require all three scores and pooled call rate ≥ 95%. Set each inclusive cutoff at the 30th most deleterious **common** variant and compare the tail with its complement. Check: 30 common variants per tail, with 668, 166 and 16 singletons for GPN-Star, chCADD and GERP, respectively.

```r
tab <- rbind(target = c(single_target, common_target),
             reference = c(single_ref, common_ref))
OR <- (tab[1,1] * tab[2,2]) / (tab[1,2] * tab[2,1])
p <- fisher.test(tab, alternative = "greater")$p.value
# Within-SIFT tests only: collect all three raw one-sided P values, then
# p.adjust(within_sift$p_raw, method = "BH")
# Preserve very small, one-sided P values on a log10 scale.
log10_p <- phyper(tab[1,1] - 1, sum(tab[,1]), sum(tab[,2]), sum(tab[1,]),
                  lower.tail = FALSE, log.p = TRUE) / log(10)
```

For the published S2 point estimate, use the sample OR above. Its 95% interval is the two-sided, equal-tailed conditional exact interval, whereas the P value is one-sided (enrichment). R's `fisher.test()$estimate` is the conditional maximum-likelihood point estimate. The following reproduces the archived S2 interval endpoints, including the extreme score-tail table.

```python
from scipy.stats.contingency import odds_ratio
table = [[single_target, common_target], [single_ref, common_ref]]
ci = odds_ratio(table, kind="conditional").confidence_interval(confidence_level=0.95)
```

## 4. Estimate generational changes in genetic load and predicted deleterious allele frequency (Figs. 3–4)

The generational primary analysis specifies four annotations (LoF, VESM-3B, chCADD, GPN-Star). The separate exploratory phenotype screen includes SIFT as a fifth predictor. The four-class BH families below belong to the genomic comparisons. Table S1 gives model-specific posterior intervals.

Within each bird and target class, let `called` count nonmissing diploid genotypes, `het` heterozygotes and `hom_alt` derived homozygotes.

| Realized load | Masked load | Total load |
|---|---|---|
| `hom_alt/called` | `het/called` | `(2*hom_alt + het)/(2*called)` |

To convert a slivar count table to one row per bird, use the category prefix in the header. Repeat across classes and join by sample ID.

```r
individual_load <- function(category) {
  t <- read.delim(paste0(category, ".counts.tsv"), check.names = FALSE)
  n <- function(gt) t[[paste(category, gt, sep = "_")]]
  called <- n("het") + n("hom_alt") + n("hom_ref")
  denom <- ifelse(called > 0, called, NA_real_)
  data.frame(sample = t$sample, annotation = category, called = called,
             realized = n("hom_alt")/denom, masked = n("het")/denom,
             total = (2*n("hom_alt") + n("het"))/(2*denom))
}
```

Fit the following model to H_o, F_ROH and each load component. Use `~ generation | line` for line-specific contrasts and Holm-adjust the three P values per outcome.

```r
contrast_one <- function(d) {
  d$generation <- factor(d$generation, levels = c("G16", "G21"))
  d$line <- factor(d$line, levels = c("A1", "A2", "A3"))
  fit <- lm(value ~ generation * line, data = d)
  V <- sandwich::vcovHC(fit, type = "HC3")
  delta <- list("G21 - G16" = c(-1, 1))
  raw <- function(m) as.data.frame(summary(emmeans::contrast(m, delta),
                                           infer = c(TRUE, TRUE), adjust = "none"))
  line <- raw(emmeans::emmeans(fit, ~ generation | line, vcov. = V))
  stopifnot(nrow(line) == 3L)
  line$p_holm <- p.adjust(line$p.value, method = "holm")
  overall <- raw(emmeans::emmeans(fit, ~ generation, weights = "equal", vcov. = V))
  cells <- emmeans::emmeans(fit, ~ generation * line, vcov. = V)
  joint <- as.data.frame(emmeans::joint_tests(cells))
  interaction <- joint[trimws(as.character(joint[[1]])) == "generation:line", ]
  stopifnot(nrow(interaction) == 1L)
  list(line = line, overall = overall, interaction = interaction)
}
```

Keep the unadjusted marginal 95% CIs and apply multiplicity correction to P values. The following builds the two BH families from the twelve primary load models. Here `load_long` has one row per bird, annotation and component, with columns `value, generation, line, annotation, component`. Run `contrast_one()` separately for H_o and F_ROH. Their overall and interaction P values remain raw, and their line-specific P values use Holm.

```r
primary <- subset(load_long, annotation %in% c("LoF", "VESM-3B", "chCADD", "GPN-Star"))
results <- lapply(split(primary, list(primary$annotation, primary$component), drop = TRUE), function(d) {
  a <- contrast_one(d)
  data.frame(annotation = d$annotation[1], component = d$component[1],
             p_overall = a$overall$p.value, p_interaction = a$interaction$p.value)
})
tests <- do.call(rbind, results)
stopifnot(nrow(tests) == 12L, all(table(tests$component) == 4L))
tests$q_overall <- ave(tests$p_overall, tests$component, FUN = function(p) p.adjust(p, "BH"))
tests$q_interaction <- p.adjust(tests$p_interaction, "BH")
```

For proportions, multiply the estimated contrast and its CI by 100 for percentage points. Relative change (%) = 100 × Δ / G16 mean.

For normalized R_XY, calculate ALT frequencies separately for G21 (X) and G16 (Y) within each line. Exclude sites lacking calls in either group. Use galGal6 blocks for GPN-Star and GRCg7b blocks for the other three classes.

For each target or reference VCF, extract both generations on the same allele keys. `class_vcf` is the relevant GRCg7b class VCF, or `gpn6.del.vcf.gz` / `gpn6.ref.vcf.gz` for GPN-Star R_XY (blocks from `galGal6.autosomes.genome`). Count all called alleles. A site fixed in one generation is informative here.

```bash
line=A3
class_vcf=lof.vcf.gz
for gen in G16 G21; do
  bcftools view -S "groups/${gen}_${line}.txt" -Ou "$class_vcf" |
    bcftools +fill-tags -Ou -- -t AC,AN |
    bcftools query -i 'INFO/AN>0' -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\n' \
    > "${gen}.af_counts.tsv"
done
```

```r
read_daf <- function(path, name) {
  a <- read.delim(path, header = FALSE, col.names = c("chrom","pos","ref","alt","ac","an"))
  a[[name]] <- a$ac/a$an
  a[c("chrom","pos","ref","alt",name)]
}
target <- merge(read_daf("G21.af_counts.tsv","p21"), read_daf("G16.af_counts.tsv","p16"),
                by = c("chrom","pos","ref","alt"))
# Use the same two operations on the reference-class inputs to obtain reference.
```

```r
rxy <- function(x, y) sum(x * (1 - y)) / sum(y * (1 - x))
theta <- rxy(target$p21, target$p16) / rxy(reference$p21, reference$p16)
```

Set the target block size to the included chromosome length sum / 100. Divide each chromosome into `max(1, round(chr_length/block_size))` equal physical blocks. Delete one occupied block at a time and recompute the normalized ratio. Weight deletions by the sites removed from the analysis family (the LoF run included synonymous, LoF and SIFT-deleterious/tolerated sites). Given deletion estimates `x`, removed-site counts `m`, `B = length(m)` and `n = sum(m)`:

```r
estimate <- B * theta - sum((1 - m/n) * x)
se <- sqrt(mean(((n - m)/m) * (x - weighted.mean(x, m))^2))
```

These are the variance and point-estimate formulas used for the reported R_XY results. The reported SE is a weighted block-jackknife approximation centred on the site-weighted mean of the delete-one estimates. The unequal-block pseudovalue variance in Busing et al. is a distinct estimator. Substituting it changes SEs, intervals and tests and requires the deletion replicates and re-computation of the associated BH family. For a sensitivity analysis on the same deletions, use `h <- n/m`, `tau <- h*theta - (h-1)*x` and `sqrt(mean((tau - estimate)^2/(h-1)))` (use it only when all h > 1). [Weighted jackknife](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/wjack.pdf)

Use a two-sided t test against 1 with B − 1 df. After collecting one row per line and target, run `rxy_results$q <- ave(rxy_results$p, rxy_results$line, FUN = function(p) p.adjust(p, "BH"))`.

## 5. Test ROH enrichment at the individual and population levels (Fig. 5)

[code modified from OliverPStuart](https://github.com/OliverPStuart/Daustralis_Purging_Manuscript/blob/main/Scripts/RScripts/deleterious_mutation_analysis.R)

**Panel a.** For each bird, count derived homozygotes inside and outside its own ROH for the target and reference sets. Exclude birds with zero target or zero reference homozygotes. For remaining tables with a zero cell, add 0.5 to all four cells. Fit the HC3 model to `log((target_in * ref_out)/(target_out * ref_in))`. Exponentiate marginal means and the temporal contrast to obtain generation-specific ORs and the G21/G16 OR ratio. BH-adjust the six temporal tests.

**Panel b.** For each class and group, recompute AC/AN and keep segregating sites. Count group members whose own ROH covers each SNP. BED SNP intervals are `[POS-1, POS)`. Use per-class GRCg7b files, including the two GPN-Star back-mapped sets.

```bash
group=G16_A1
n=$(awk 'NF{n++} END{print n}' "groups/${group}.txt")
site_coverage() {
  local annotation="$1" class="$2" vcf="$3"
  local stem="${group}.${annotation}.${class}"
  bcftools view -S "groups/${group}.txt" -Ou "$vcf" |
    bcftools +fill-tags -Ou -- -t AC,AN |
    bcftools query -i 'INFO/AC>0 && INFO/AC<INFO/AN' \
      -f '%CHROM\t%POS0\t%POS\t%REF\t%ALT\n' > "${stem}.sites.bed"
  bedtools intersect -a "${stem}.sites.bed" -b "${group}.roh.bed" -c |
    awk -v n="$n" 'BEGIN{OFS="\t"; OFMT=CONVFMT="%.15g"} {if ($NF>n) exit 1; print $0,$NF/n}' \
    > "${stem}.coverage.tsv"
  awk -v a="$annotation" -v c="$class" 'BEGIN{OFS="\t"; OFMT=CONVFMT="%.15g"} {low+=($NF<0.5)}
    END{print a,c,NR,low+0,(NR ? low/NR : "NA")}' "${stem}.coverage.tsv"
}
set -euo pipefail
site_coverage GPNStar target gpn.del.vcf.gz
site_coverage GPNStar reference gpn.ref.vcf.gz
```

Site coverage is the number of birds whose ROH covers the base divided by group size. Within each group calculate `fraction_low(target) − fraction_low(reference)`, where low means coverage < 0.5, including zero. Take G21 − G16 within line and average lines equally. Negative values indicate a relative shift towards high coverage. For the CI, delete the same block across contributing groups and classes on a shared physical grid (~112 blocks) and recompute the contrast using the site-count-weighted jackknife and a t interval. Set `scope` to one of All, A1, A2 or A3; each has six P values. Use `ave(p, scope, FUN = function(x) p.adjust(x, "BH"))` on the population contrasts. For the six individual-ROH tests, use `p.adjust(p, "BH")` on their own six-row result table.

**Multiple-testing families verified against Table S2.** Recalculate from the raw P column within each family. Each family must contain every hypothesis that was adjusted together. The check below drops only display rows without an adjusted P value (e.g. baseline rows) and asserts the expected family size.

| S2 worksheet | Adjustment family | Verified values |
|---|---|---:|
| Generation by line | Holm across three lines for each of 14 outcomes | 42 |
| Generation overall | BH across four primary annotations within each load component | 12 |
| Generation interactions | BH across all four annotations × three components | 12 |
| Relative allele frequency | BH across four target–reference comparisons within each line | 12 |
| Individual ROH | BH across six temporal contrasts | 6 |
| Population ROH | BH across six temporal contrasts, separately for the overall result and each of three lines | 24 |

Across these 108 entries the maximum absolute recalculation difference was 4.2 × 10⁻¹⁶ (rounded up). In A1, for example, VESM-3B realized load had raw P = 0.04458291 and Holm P = 0.08916581. The overall masked VESM-3B result had raw P = 9.03462746 × 10⁻⁵ and BH P = 1.204616995 × 10⁻⁴. Outside those 108 entries, the three within-SIFT BH values (Section 3) are 7.144875 × 10⁻²⁰ (tolerated), 4.748589 × 10⁻⁹⁹ (deleterious) and 2.379506 × 10⁻¹³⁶ (low-confidence deleterious).

To check the adjusted columns against Supplementary Table S2 with base R and `readxl`, place the workbook in the working directory. Each worksheet's final two columns contain the raw and adjusted P values for these comparisons.

```r
check_adjustment <- function(sheet, method, grouping, n_expected) {
  d <- as.data.frame(readxl::read_excel("Supplementary_Table_S2_Genomic_Comparisons.xlsx", sheet = sheet))
  raw <- d[[ncol(d) - 1L]]
  saved <- d[[ncol(d)]]
  keep <- !is.na(saved)
  d <- d[keep, , drop = FALSE]
  raw <- raw[keep]
  saved <- saved[keep]
  family <- if (length(grouping)) do.call(paste, c(d[grouping], sep = "|")) else rep("all", nrow(d))
  checked <- ave(raw, family, FUN = function(x) p.adjust(x, method))
  err <- max(abs(checked - saved))
  stopifnot(length(checked) == n_expected, err < 1e-12)
  data.frame(sheet, method, n = length(checked), max_abs_difference = err)
}
rbind(check_adjustment("Generation by line", "holm", c("Measure","Annotation"), 42),
      check_adjustment("Generation overall", "BH", "Measure", 12),
      check_adjustment("Generation interactions", "BH", character(), 12),
      check_adjustment("Relative allele frequency", "BH", "Line", 12),
      check_adjustment("Individual ROH", "BH", character(), 6),
      check_adjustment("Population ROH", "BH", "Line", 24))
```

## 6. Fit phenotype models (Fig. 6 and Table S1)

Run the following R blocks in order. Each input is a tab-separated table with one row per male, `sample`, `generation`, `line`, `total_froh`, and the five total-load columns below. The daughter and sister tables contain family trait values by age (e.g. `EW36`, `ESS55`). The reproductive table contains `eggs_set`, `fertile_eggs` and `total_chicks_hatched`. Use all eggs set as the denominator for **both** reproductive outcomes.

### Model inputs and priors

```r
library(brms)                         # study: brms 2.23.0, R 4.5.3
read_family <- function(path) {
  d <- read.delim(path, na.strings = c("NA", ".", ""), check.names = FALSE)
  d$line <- factor(d$line, levels = c("A1", "A2", "A3"))
  d$generation <- factor(d$generation, levels = c("G16", "G21"))
  stopifnot(!anyNA(d$sample), !anyDuplicated(d$sample), !anyNA(d$generation), !anyNA(d$line))
  d
}
daughter <- subset(read_family("daughter.tsv"), generation == "G16")
sister <- read_family("sister.tsv")
fitness <- read_family("fitness.tsv")

load_cols <- c(LoF = "lof_total_load", SIFT = "missense_deleterious_total_load",
               VESM3B = "vesm3_lt_minus7p5_total_load", chCADD = "cadd_ge20_total_load",
               GPNStar = "gpn_le_minus7_total_load")
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
normal_priors <- c(prior(normal(0, 1), class = "b"),
                   prior(normal(0, 1), class = "Intercept"))
production_priors <- c(normal_priors, prior(exponential(1), class = "sigma"))
reproduction_priors <- c(normal_priors, prior(gamma(2, 0.1), class = "phi"))

fit_model <- function(form, dat, family, priors, seed) {
  brm(formula = form, data = dat, family = family, prior = priors,
      backend = "cmdstanr", chains = 4, cores = 4, iter = 5000, warmup = 1000,
      seed = seed, control = list(adapt_delta = 0.95, max_treedepth = 12))
}
```

### The 85 total-load associations

The screen comprises 40 daughter models, 35 sister models and 10 reproductive models. Each includes F_ROH. The slot numbers preserve the seeds of the reported fits (`20260823 + original model index`). The original grid had three load components per annotation; total load was third. Thus its one-based row index is `15*(trait_slot-1) + 3*j`. The daughter slots skip the two removed ESSH endpoints. Fertilization and hatchability each had their own grid beginning at slot 1; the same annotation therefore uses the same seed in the two independent fits.

```r
daughter_slots <- c(EW36=1L, EW55=2L, EW72=3L, EW80=4L,
                    ESS36=5L, ESS55=7L, ESS72=9L, ESS80=10L)
sister_slots <- c(EW36=1L, EW55=2L, EW80=3L, ESS36=4L, ESS55=5L, ESS72=6L, ESS80=7L)
reproduction_slots <- c(fertile_eggs=1L, total_chicks_hatched=1L)

screen <- function(d, slots, records) {
  d$z_froh <- z(d$total_froh)
  reproductive <- records == "Sire families"
  form <- if (reproductive) {
    successes | trials(eggs_set) ~ z_load + z_froh + generation * line
  } else if (records == "Daughters") {
    z_trait ~ z_load + z_froh + line
  } else {
    z_trait ~ z_load + z_froh + generation * line
  }
  family <- if (reproductive) beta_binomial(link = "logit") else gaussian()
  priors <- if (reproductive) reproduction_priors else production_priors
  out <- list()

  for (trait in names(slots)) {
    if (reproductive) d$successes <- d[[trait]] else d$z_trait <- z(d[[trait]])
    for (j in seq_along(load_cols)) {
      d$z_load <- z(d[[load_cols[j]]])
      dat <- na.omit(d[, unique(c("sample", all.vars(form))), drop = FALSE])
      if (reproductive) {
        stopifnot(all(dat$eggs_set > 0), all(dat$successes >= 0),
                  all(dat$successes <= dat$eggs_set),
                  all(dat$successes == floor(dat$successes)), all(dat$eggs_set == floor(dat$eggs_set)))
      }
      seed <- 20260823L + 15L * (slots[[trait]] - 1L) + 3L * j
      fit <- fit_model(form, dat, family, priors, seed)
      beta <- fixef(fit, summary = FALSE)[, "z_load"]
      effect <- c(mean(beta), unname(quantile(beta, c(.025, .975))))
      if (startsWith(trait, "EW")) effect <- effect * sd(d[[trait]], na.rm = TRUE)
      if (reproductive) effect <- exp(effect)
      out[[length(out) + 1L]] <- data.frame(
        records = records, trait = trait, annotation = names(load_cols)[j], n = nrow(dat),
        estimate = effect[1], lower95 = effect[2], upper95 = effect[3],
        pr_below_null = mean(beta < 0),
        events = if (reproductive) sum(dat$successes) else NA_real_,
        eggs_set = if (reproductive) sum(dat$eggs_set) else NA_real_)
    }
  }
  do.call(rbind, out)
}
s1 <- rbind(screen(daughter, daughter_slots, "Daughters"),
            screen(sister, sister_slots, "Sisters"),
            screen(fitness, reproduction_slots, "Sire families"))
stopifnot(nrow(s1) == 85L)
write.table(s1, "phenotype_total_load.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

Standardization uses the phenotype dataset before removing incomplete rows for the fit. Egg-weight effects are in grams, ESS effects in phenotypic SDs, and reproductive effects are odds ratios per SD of load. The point OR is `exp(mean(beta))`. The intervals are central 95% posterior intervals. In the source data, fertilization uses 414 males and hatchability uses 413. For Fig. 6a–b, group observed sire-family hatch rates into annotation-specific load quintiles and bootstrap records within fixed quintiles (2,000 resamples, seed 20261103). For each load value on the model curve, average predicted probabilities across the observed families within each posterior draw, retaining their F_ROH, generation and line.

### Follow-up fits

The joint hatchability model gives the SIFT effect conditional on VESM-3B and vice versa. The fit uses 413 sires, 71,618 eggs set and 53,097 hatched chicks.

```r
joint <- transform(fitness, z_sift_total = z(missense_deleterious_total_load),
                   z_vesm_total = z(vesm3_lt_minus7p5_total_load), z_froh = z(total_froh))
joint_form <- total_chicks_hatched | trials(eggs_set) ~
                z_sift_total + z_vesm_total + z_froh + generation * line
joint_data <- na.omit(joint[, c("sample", all.vars(joint_form))])
joint_fit <- fit_model(joint_form, joint_data, beta_binomial(link = "logit"),
                       reproduction_priors, 20260823L)
joint_draws <- fixef(joint_fit, summary = FALSE)[, c("z_sift_total", "z_vesm_total")]
apply(joint_draws, 2, function(b) exp(c(mean = mean(b), quantile(b, c(.025, .975)))))
```

In the repeated egg-weight model, standardize load and F_ROH **once per sire before reshaping**. Age is categorical for the fixed effects and continuous (10-week units, centred at 55 weeks) for the random slope. The analysis uses 802 sire-by-age observations from 211 G16 sires.

```r
ew <- transform(daughter, z_gpn_total = z(gpn_le_minus7_total_load), z_froh = z(total_froh))
long <- tidyr::pivot_longer(ew, cols = c(EW36, EW55, EW72, EW80),
                            names_to = "week", names_prefix = "EW", values_to = "egg_weight_g")
long$week <- as.integer(long$week)
long$age <- factor(long$week, levels = c(36, 55, 72, 80))
long$age10 <- (long$week - 55) / 10
age_form <- egg_weight_g ~ age * z_gpn_total + z_froh + line + (1 + age10 | sample)
age_data <- na.omit(long[, all.vars(age_form)])
age_priors <- c(prior(normal(0, 2), class = "b"), prior(normal(55, 10), class = "Intercept"),
                prior(student_t(3, 0, 5), class = "sigma"), prior(student_t(3, 0, 5), class = "sd"),
                prior(lkj(2), class = "cor"))
age_fit <- fit_model(age_form, age_data, gaussian(), age_priors, 20260823L)

b <- fixef(age_fit, summary = FALSE)
terms_age <- vapply(c(55, 72, 80), function(w) {
  candidates <- c(paste0("age", w, ":z_gpn_total"), paste0("z_gpn_total:age", w))
  hit <- intersect(candidates, colnames(b))
  stopifnot(length(hit) == 1L)
  hit
}, character(1))
delta36 <- b[, terms_age, drop = FALSE]
slopes <- cbind(week36 = b[, "z_gpn_total"], sweep(delta36, 1, b[, "z_gpn_total"], "+"))
colnames(slopes) <- paste0("week", c(36, 55, 72, 80))
summarize_draws <- function(x) c(mean = mean(x), quantile(x, c(.025, .975)), Pr_below_0 = mean(x < 0))
apply(slopes, 2, summarize_draws)     # g per SD of GPN-Star load at each age
apply(delta36, 2, summarize_draws)    # differences from the 36-week slope
```

**Software and model resources** · [BCFtools](https://samtools.github.io/bcftools/bcftools.html) · [PLINK 2](https://www.cog-genomics.org/plink/2.0/) · [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) · [JVarkit VCFBigWig](https://lindenb.github.io/jvarkit/VCFBigWig.html) · [CrossMap](https://crossmap.readthedocs.io/) · [VESM](https://github.com/ntranoslab/vesm) · [GPN-Star scores](https://huggingface.co/datasets/songlab/gpn-star-scores) · [slivar](https://github.com/brentp/slivar) · [brms](https://paulbuerkner.com/brms/reference/brm.html)
