# Trio WES analysis: Zellweger syndrome case

Whole-exome sequencing of a family trio (father, mother, daughter) from
the publicly available Corpas Family dataset. The goal was to find the
variant causing the daughter's disease using a standard NGS pipeline
plus trio-based filtering. The result: an autosomal recessive PEX26
variant, c.265G>A (p.Gly89Arg), known to cause Zellweger syndrome.

The dataset is public and was released by the family under a CC0
license (see Data below), so the analysis can be reproduced end to end.

## How it works

`runAnalysis.sh` (bash) runs the preprocessing:

- FASTQC on the raw reads
- BWA-MEM mapping to hg19 chr22, sorting and indexing
- duplicate removal, GATK indel realignment, base quality score recalibration
- exon target coverage (bedtools, GATK DepthOfCoverage)
- variant calling with samtools/bcftools mpileup and quality filtering
- annotation with ANNOVAR (refGene, 1000 Genomes, ESP, dbSNP, SIFT,
  PolyPhen2, ClinVar), output as a flat TSV

`wes_analysis.R` (R) then filters and interprets the variants:

- autosomal recessive model: both parents heterozygous, child homozygous
- de novo model: variant absent in both parents
- for each model: allele frequency filter (MAF < 0.05), consequence
  filter (frameshift, nonsense, splice), and damaging predictions
  (SIFT / PolyPhen2)
- coverage statistics for the candidate gene
- final candidate checked against gnomAD, ClinVar, VARSOME and
  MutationMapper

## Files

```
runAnalysis.sh               NGS preprocessing (FASTQ -> annotated variant table)
wes_analysis.R               trio filtering and candidate variant analysis
ZellwegerSyndrome_wes.Rproj  R project file
data/mm_table.tsv            MutationMapper annotation of the candidate variant
```

Note: the ANNOVAR Perl scripts are not included because ANNOVAR is a
third-party tool. Download it from
https://annovar.openbioinformatics.org (free for academic use) and put
it under `tools/annovar/`.

## Data

Corpas Family Trio Exome (Agilent SureSelect 44 Mb capture, Illumina
HiSeq), released under CC0:

- download: https://figshare.com/articles/dataset/6_files_with_1GB_per_file/106340
- publication: Corpas M. et al., Crowdsourced direct-to-consumer
  genomic analysis of a family quartet, BMC Genomics 16:910 (2015)

Put the FASTQ files in `corpasome/fastq/` as `dad.chr22.1.fq`,
`dad.chr22.2.fq`, etc. `wes_analysis.R` reads the pipeline outputs
(annotated variant table, FASTQC folders, BAM read statistics) from
`data/ZellwegerSyndrome/corpasome/`, which `runAnalysis.sh` generates.

## Reproducing

1. Download the Corpasome chr22 FASTQ files and the reference data
   (hg19 chr22 FASTA, exon targets BED, dbSNP and Mills indels VCF).
2. Install bwa, samtools, bcftools, GATK 3, bedtools and ANNOVAR, and
   adjust the paths at the top of `runAnalysis.sh`.
3. Run `bash runAnalysis.sh`.
4. Adjust the data paths in `wes_analysis.R` and run it.

## Result

The only variant passing all recessive-model filters was PEX26
c.265G>A (p.Gly89Arg), g.18562674G>A on chromosome 22 (ClinVar:
Pathogenic, dbSNP: rs28940308). The daughter is homozygous and both
parents are heterozygous carriers, which fits autosomal recessive
inheritance. Loss-of-function variants in PEX26 are strongly depleted
in gnomAD (pLI 0.93), and the variant falls in a protein region enriched
for known pathogenic mutations.
