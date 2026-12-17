# Preparing the nine BAM inputs

This portable command template reproduces the alignment options recorded for the study. The original data comprised three lanes per library, L004, L005 and L006. Supply matched R1 and R2 paths in the same lane order. For a deposited library with lanes already combined, give one corresponding file per mate. The study identifiers in `config/sample_metadata.tsv` determine the read groups and BAM names.

Use HISAT2 2.2.3 and SAMtools 1.24. Use uncompressed reference files matching `config/reference_sha256.tsv`. Build the linear index once and extract the known splice sites from the GTF. The aligner receives those splice sites during alignment. Use a new working directory for the reference index and BAM files.

```bash
set -euo pipefail
reference=/path/to/Homo_sapiens.GRCh38.dna.primary_assembly.fa
gtf=/path/to/Homo_sapiens.GRCh38.109.gtf
mkdir -p index bams logs
hisat2-build -p 4 --bmaxdivn 8 "$reference" index/GRCh38
hisat2_extract_splice_sites.py "$gtf" > index/splice_sites.tsv
```

Repeat the following commands for each sample, substituting its identifier and paired files. The original alignment retained all emitted records. Strand specificity was set at the rMATS stage.

```bash
sample=AN_002A-1
r1=/path/to/L004_R1.fastq.gz,/path/to/L005_R1.fastq.gz,/path/to/L006_R1.fastq.gz
r2=/path/to/L004_R2.fastq.gz,/path/to/L005_R2.fastq.gz,/path/to/L006_R2.fastq.gz
bam="bams/$sample.full.sorted.bam"
[[ ! -e "$bam" && ! -e "$bam.bai" ]] || exit 1
hisat2 -p 8 --seed 42 -k 10 --no-mixed --no-discordant --no-temp-splicesite \
  --known-splicesite-infile index/splice_sites.tsv -x index/GRCh38 \
  --rg-id "$sample" --rg "SM:$sample" --rg PL:ILLUMINA \
  -1 "$r1" -2 "$r2" --met-file "logs/$sample.metrics.tsv" --met 60 \
  2> "logs/$sample.hisat2.log" | \
  samtools sort -@ 2 -m 768M -T "bams/$sample.sorttmp" -o "$bam" -
samtools quickcheck -v "$bam"
samtools index -@ 2 "$bam"
```

Use the resulting `bams/` directory as `BAM_DIR` in the main workflow.
