#!/usr/bin/bash
# Trio WES analysis: FASTQ -> annotated, filtered variant table
# Usage: adjust the paths below, then: bash runAnalysis.sh

echo "# Analysis starts :"`date`

# --- set environment -------------------------------------------------

SOURCE_DIR=`pwd`   # main project directory
CORES=4            # cpus to use

TOOLS=$SOURCE_DIR/tools
ANNOVAR=$TOOLS/annovar

# genome data and resources
REF_GENOME=$SOURCE_DIR/data/hg19/chr22.fa
RAWDATA_DIR=$SOURCE_DIR/corpasome/fastq
TARGETS=$SOURCE_DIR/data/hg19/chr22.exons.bed
dbsnp=$SOURCE_DIR/data/hg19/dbsnp_138.b37.chr22.vcf
indels=$SOURCE_DIR/data/hg19/Mills_and_1000G_gold_standard.indels.b37.chr22.vcf
candidateGenes=$SOURCE_DIR/data/candidateGenes/genelist.ids

# the family trio
father=dad
mother=mom
child=daughter

pedfile=$SOURCE_DIR/corpasome/pedigree/corpasome.ped

cd $SOURCE_DIR/corpasome

# --- prepare genome ---------------------------------------------------

$TOOLS/bin/bwa index $REF_GENOME
$TOOLS/bin/samtools faidx $REF_GENOME

# --- read QC (fastqc) --------------------------------------------------
# http://www.bioinformatics.babraham.ac.uk/projects/fastqc

mkdir fastqc
cd fastqc

for i in $father $mother $child
do
    echo "# fastqc $i processing "`date`
    read1=$RAWDATA_DIR/${i}.chr22.1.fq
    read2=$RAWDATA_DIR/${i}.chr22.2.fq

    fastqc $read1 -o `pwd` >>$i.1.fastqc.log 2>>$i.1.fastqc.log
    fastqc $read2 -o `pwd` >>$i.2.fastqc.log 2>>$i.2.fastqc.log

    echo "# fastqc $i processing done: "`date`
done

# --- 1. read mapping (bwa) ---------------------------------------------

mkdir ../bam
cd ../bam

for i in $father $mother $child
do
    echo "# mapping $i reads started:"`date`
    read1=$RAWDATA_DIR/${i}.chr22.1.fq
    read2=$RAWDATA_DIR/${i}.chr22.2.fq
    readgroup='@RG\tID:'$i'\tPL:Illumina\tSM:corpasome_'$i'\tLB:unknown\tPU:unknown'

    $TOOLS/bin/bwa mem -M -R $readgroup -t $CORES $REF_GENOME $read1 $read2 >$i.chr22.sam

    echo "# mapping $i reads done:"`date`
done

# sort and index the bam files
for i in $father $mother $child
do
    echo "# sorting $i bam file started:"`date`

    $TOOLS/bin/samtools view -bS $i.chr22.sam | $TOOLS/bin/samtools sort - $i.chr22

    $TOOLS/bin/samtools index $i.chr22.bam

    echo "# sorting $i bam file done:"`date`
done

# --- 2. GATK3 best practices -------------------------------------------
# http://www.broadinstitute.org/gatk/guide/best-practices -> DNAseq

## 2.1 mark duplicates

for i in $father $mother $child
do
    echo "# mark duplicates for $i started:"`date`

    $TOOLS/bin/samtools rmdup -S $i.chr22.bam $i.chr22.markdup.bam
    $TOOLS/bin/samtools index $i.chr22.markdup.bam

    echo "# mark duplicates for $i done:"`date`
done

## 2.2 indel realignment

for i in $father $mother $child
do
    echo "# perform indel realignment for $i: "`date`

    input=$i.chr22.markdup.bam
    reference=$REF_GENOME
    output=$i.chr22.realn.bam
    intervals=$i.chr22.realn.intervals

    gatk3 -T RealignerTargetCreator -I $input -R $reference -o $intervals --fix_misencoded_quality_scores

    gatk3 -T IndelRealigner --fix_misencoded_quality_scores -targetIntervals ${intervals} -I ${input} -o ${output} -R ${reference}

    echo "# indel realignment for $i: "`date`
done

## 2.3 recalibrate base quality scores

for i in $father $mother $child
do
  echo "# recalibration of basecalling scores started for $i: "`date`

  input=$i.chr22.realn.bam
  reference=$REF_GENOME
  output=$i.chr22.recal.bam
  grp=$i.chr22.grp

  gatk3 -T BaseRecalibrator -I ${input} -R ${reference} -o ${grp} -knownSites ${dbsnp} -knownSites $indels --filter_reads_with_N_cigar -rf BadCigar

  gatk3 -T PrintReads -R ${reference} -I ${input} -BQSR ${grp} -o ${output} --filter_reads_with_N_cigar -rf BadCigar

  echo "# recalibration of basecalling scores ended for $i: "`date`
done

# --- 4. coverage over exon targets --------------------------------------

mkdir ../coverage
cd ../coverage

for i in $father $mother $child
do
    echo "# calculate exon $i coverages started: "`date`

    coverageBed -abam ../bam/$i.chr22.recal.bam -b $TARGETS >$i.coverage

    gatk3 -T DepthOfCoverage -R $REF_GENOME -o $i.depthOfCoverage.txt -I ../bam/$i.chr22.recal.bam \
          -geneList:REFSEQ $ANNOVAR/humandb_chr22/hg19_refGene.txt -L $TARGETS -ct 1 -ct 5 -ct 10 -ct 20 -ct 50

    echo "# calculate exon $i coverages done: "`date`
done

# --- 5. variant calling --------------------------------------------------

## 5.1 GATK HaplotypeCaller (alternative; slow on full exomes, run overnight)

#mkdir ../variants_gatk
#cd ../variants_gatk
#
#input1=../bam/$father.chr22.recal.bam
#input2=../bam/$mother.chr22.recal.bam
#input3=../bam/$child.chr22.recal.bam
#output=corpasome.trio.chr22.htc.vcf
#
#gatk3 -R $REF_GENOME -T HaplotypeCaller -I ${input1} -I ${input2} -I ${input3} \
#	-L $TARGETS --dbsnp ${dbsnp} -stand_call_conf 30.0 -minPruning 3 -nct $CORES -o ${output} 2>haplotypecaller.log &

## 5.2 samtools/bcftools (used here)

mkdir ../variants_samtools
cd ../variants_samtools

# mpileup over the target regions for all three samples together
echo "# samtools mpileup started : "`date`

$TOOLS/bin/samtools mpileup -u -l $TARGETS -f $REF_GENOME ../bam/$father.chr22.recal.bam ../bam/$mother.chr22.recal.bam ../bam/$child.chr22.recal.bam >corpasome.trio.chr22.raw.bcf 2>mpilup.log

echo "# samtools mpileup ended : "`date`

# call variants and filter by quality
echo "# bcftools started : "`date`

$TOOLS/bin/bcftools view -bvcg corpasome.trio.chr22.raw.bcf >corpasome.trio.chr22.snps.bcf

$TOOLS/bin/bcftools view corpasome.trio.chr22.snps.bcf | vcfutils.pl varFilter -d 20  - >corpasome.trio.chr22.snps.filtered.vcf

echo "# bcftools mpileup ended : "`date`

# --- 6. functional analysis ----------------------------------------------

## 6.1 preprocess vcf: split multi-allelic rows, convert to annovar input format

$TOOLS/bin/vcfbreakmulti corpasome.trio.chr22.snps.filtered.vcf >corpasome.trio.chr22.snps.filtered.singleallele.vcf
$TOOLS/bin/vcf-to-testvariant corpasome.trio.chr22.snps.filtered.singleallele.vcf >corpasome.trio.chr22.snps.filtered.singleallele.testvariant.vcf

## 6.2 annotate with ANNOVAR

input=corpasome.trio.chr22.snps.filtered.singleallele.testvariant.vcf
output=corpasome.trio.chr22.snps.filtered.annovarinput
perl $ANNOVAR/convert2annovar.pl --comment --includeinfo --format vcf4old $input | grep -v -P "^##" >$output

input=$output
output=corpasome.trio.chr22.snps.filtered
perl $ANNOVAR/table_annovar.pl $input $ANNOVAR/humandb_chr22 --outfile $output --remove --otherinfo --buildver hg19 \
                                -protocol refGene,1000g2012apr_eur,esp6500si_ea,snp138,ljb2_sift,ljb2_pp2hvar,clinvar_20140702 \
                                -operation g,f,f,f,f,f,f 2>annovar.log
addString=`grep "#CHROM" $output.hg19_multianno.txt | perl -ane '$_=~s/^#//;print $_;'`
perl $TOOLS/bin/changeHeader.pl $output.hg19_multianno.txt "^Chr" "Otherinfo$" " `echo $addString`" | grep -v -P "^#" >$output.annovar.tsv

## 6.3 filter pipeline: recessive model

mkdir recessive
cd recessive

# both parents carrier (01), child homozygous (11)
input=../$output.annovar.tsv
output=$output.annovar.recessive
perl $TOOLS/bin/filter/filterTestvariantForPattern.pl $input -i "corpasome_"$father",corpasome_"$mother",corpasome_"$child -p "01,01,11" >$output

# rare variants only (MAF < 0.05)
input=$output
output=$input.noncommon
perl $TOOLS/bin/filter/filterAnnovarBySmallerValue.pl $input -s esp6500si_ea,1000g2012apr_eur -v 0.05,0.05 >$output

# potentially deleterious exonic/splicing variants
input=$output
output=$input.exonsplicing
perl $TOOLS/bin/filter/filterTestvariantForPatternOR.pl $input -i Func.refGene,ExonicFunc.refGene \
                                                        -p "^(splicing|exonic;splicing)$","(frameshift|nonsynonymous|stopgain|stoploss)" >$output

# predicted damaging by SIFT or PolyPhen2
input=$output
output=$input.pred
perl $TOOLS/bin/filter/filterTestvariantForPatternOR.pl $input -i ljb2_sift,ljb2_pp2hvar -p "(D|P),(D|P)" >$output

# keep variants in the candidate gene list
input=$output
output=$input.cands
perl $TOOLS/bin/filter/filterColumnForList.pl $input -i Gene.refGene -l $candidateGenes -f 1 -e 1 >$output

## 6.4 filter pipeline: de novo model

mkdir ../denovo
cd ../denovo

# variant absent in both parents (00), present in the child (01)
input=../corpasome.trio.chr22.snps.filtered.annovar.tsv
output=corpasome.trio.chr22.snps.filtered.annovar.denovo

perl $TOOLS/bin/filter/filterTestvariantForPattern.pl $input -i "corpasome_"$father",corpasome_"$mother",corpasome_"$child -p "00,00,01" >$output

# very rare variants only
input=$output
output=$input.noncommon

perl $TOOLS/bin/filter/filterAnnovarBySmallerValue.pl $input -s esp6500si_ea,1000g2012apr_eur -v 0.00001,0.00001 >$output

# exclude variants already in dbSNP
input=$output
output=$input.notdbSNP
perl $TOOLS/bin/filter/filterAnnovarByIsEmpty.pl $input -s snp138 >$output

# potentially deleterious exonic/splicing variants
input=$output
output=$input.exonsplicing
perl $TOOLS/bin/filter/filterTestvariantForPatternOR.pl $input -i Func.refGene,ExonicFunc.refGene \
         -p "^(splicing|exonic;splicing)$","(frameshift|nonsynonymous|stopgain|stoploss)" >$output

# predicted damaging by SIFT and PolyPhen2
input=$output
output=$input.pred
perl $TOOLS/bin/filter/filterTestvariantForPatternOR.pl $input -i ljb2_sift,ljb2_pp2hvar -p D,D >$output

# keep variants in the candidate gene list
input=$output
output=$input.cands
perl $TOOLS/bin/filter/filterColumnForList.pl $input -i Gene.refGene -l $candidateGenes -f 1 -e 1 >$output

echo "# Analysis ends :"`date`
