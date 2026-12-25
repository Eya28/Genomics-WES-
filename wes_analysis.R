
# ============================================================
# Trio WES analysis: Zellweger syndrome case (Corpasome dataset)
# R analysis extracted from the project report.
# Data paths point to outputs of runAnalysis.sh - see README.
# ============================================================

#| include: false
library(tidyverse)
library(knitr)
library(ggplot2)
library(pedtools)
library(gt)


# -------------------------------------------------------------
# Pedigree for the family trio
# -------------------------------------------------------------
#| fig-width: 3
#| fig-height: 2

corpa_trio <- nuclearPed(father = "dad", 
                         mother = "mom", 
                         children = "daughter",
                         sex = 2)

m1 <-  marker(corpa_trio,
              dad = "O/1",
              mom = "O/1",
              daughter = "1/1")

plot(corpa_trio,
     marker = m1,
     aff = "daughter")


# -------------------------------------------------------------
# Variant annotation and filtering
# -------------------------------------------------------------
annotated_variants <- read_tsv("data/ZellwegerSyndrome/corpasome/variants_samtools/corpasome.trio.chr22.snps.filtered.annovar.tsv",
                               show_col_types = FALSE)


cand_genes <- read_tsv("data/ZellwegerSyndrome/data/candidateGenes/genelist.ids", 
                       col_names = "genes", 
                       show_col_types = FALSE)

# recessive filtering
annotated_variants|>
  filter(corpasome_dad == "01",
         corpasome_mom == "01",
         corpasome_daughter == "11") -> recessive_filter

# uncommon SNPs
recessive_filter |>   
  mutate(esp = replace_na(esp6500si_ea, 0)) |> 
  mutate(tg = replace_na(`1000g2012apr_eur`, 0)) |> 
  filter(esp <= 0.05,
         tg <= 0.05) -> uncommon_SNP

# exon-context
uncommon_SNP |> 
  filter(Func.refGene %in% c("exonic")) -> exonic

# exonic types
exonic |> 
  filter(ExonicFunc.refGene %in% c("frameshift",
                                   "nonsynonymous SNV", 
                                   "stopgain",
                                   "stoploss")) -> exonic_type

# variants predicted "damaging"
exonic_type |> 
  filter(str_detect(ljb2_sift, "D|P") | str_detect(ljb2_pp2hvar, "D|P")) -> dmg_variants

# filtering for candidate genes  
dmg_variants |> 
  inner_join(cand_genes, join_by(Gene.refGene == genes)) -> called_variant


# -------------------------------------------------------------
# Quality control
# -------------------------------------------------------------
# Function to create a tibble for all samples, indicating if the quality metrics were passed, warned or failed:

summary_report_processing <- function(main_folder) {
  folders <- list.dirs(main_folder, full.names = TRUE, recursive = FALSE)
  results_list <- list()
  for (folder in folders) {
    summary_file <- file.path(folder, "summary.txt")
    
    if (file.exists(summary_file)) {
      result <- read_delim(
        summary_file,
        delim = "\t",
        col_names = FALSE,
        show_col_types = FALSE) |>
        select(status = X1, metric = X2) |>
        pivot_wider(names_from = metric, values_from = status) |>
        mutate(folder = basename(folder)) |>
        relocate(folder)
      
      results_list[[folder]] <- result
    }
  }
  final_df <- bind_rows(results_list)
  return(final_df)
}

summary_report_processing("data/ZellwegerSyndrome/corpasome/fastqc") |> 
  mutate(clean_folder = str_c(str_extract(folder, ("^\\w+")),
                              str_extract(folder, "\\.(\\d+)_", group = 1),
                              sep = "_")) -> QC_metrics

# A visualization of all the quality metrics per sample. 
QC_metrics |> 
  pivot_longer(cols = -c(clean_folder, folder),  
               names_to = "Metric", 
               values_to = "Status") |> 
  ggplot(aes(x = clean_folder, fill = Status)) +
  geom_bar(position = "stack") +
  scale_fill_manual(values = c("PASS" = "darkgreen", 
                               "FAIL" = "darkred", 
                               "WARN" = "orange")) +
  labs(x = "FASTQC file", y = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
        axis.text.y=element_blank(), 
        axis.ticks.y=element_blank()) +
  facet_wrap(~ Metric) +
  labs(title = "Quality metrics status") -> all_QC
all_QC


# -------------------------------------------------------------
# Read statistics
# -------------------------------------------------------------
# Function to retrieve information (lines 2-8) about all the samples and to create a tibble:

basic_report_processing <- function(main_folder, skip, lines) {
  folders <- list.dirs(main_folder, full.names = TRUE, recursive = FALSE)
  results_list <- list()
  
  for (folder in folders) {
    fastqc_file <- file.path(folder, "fastqc_data.txt")
    
    if (file.exists(fastqc_file)) {
      quality_stats <- read_delim(
        fastqc_file,
        delim = "\t",
        col_names = TRUE,
        skip = skip,
        n_max = lines,
        show_col_types = FALSE)
      
      result <- quality_stats |>
        mutate(folder = basename(folder)) |>
        pivot_wider(names_from = `#Measure`, values_from = Value) |> 
        relocate(folder)
      
      results_list[[folder]] <- result
    } else {
      warning(paste("fastqc_data.txt not found in folder:", folder))
    }
  }
  
  qc_df <- bind_rows(results_list)
  return(qc_df)
}

basic_report_processing("data/ZellwegerSyndrome/corpasome/fastqc", 2, 8) |> 
  select(Filename, `Total Sequences`, `Total Bases`, `Sequence length`, `%GC`) -> fastqc_control1

gt(fastqc_control1) |> 
  tab_footnote(footnote = md("Table 1: Summary of the read statistics for all three samples")) |> 
  tab_options(table.align = "left") -> table1


# -------------------------------------------------------------
# Quality scores across all bases
# -------------------------------------------------------------
# Function to create a tibble for all samples with information from lines 13 to 50, needed to create the plots for per base sequence quality:

rqm <- function(main_folder, skip, lines) {
  folders <- list.dirs(main_folder, full.names = TRUE, recursive = FALSE)
  results_list <- list()
  
  for (folder in folders) {
    fastqc_file <- file.path(folder, "fastqc_data.txt")
    
    if (file.exists(fastqc_file)) {
      quality_stats <- read_delim(
        fastqc_file,
        delim = "\t",
        col_names = TRUE,
        skip = skip,
        n_max = lines,
        show_col_types = FALSE)
      
      result <- quality_stats |>
        mutate(folder = basename(folder)) |>
        relocate(folder)
      
      results_list[[folder]] <- result
      
    } else {
      warning(paste("fastqc_data.txt not found in folder:", folder))
    }
  }
  
  qc_df <- bind_rows(results_list)
  return(qc_df)
}

rqm("data/ZellwegerSyndrome/corpasome/fastqc", 13, 50) -> fastqc_control_2


# -------------------------------------------------------------
# Quality scores across all bases
# -------------------------------------------------------------
# Plots for per base sequence quality (quality scores across all bases) for each sample:

fastqc_control_2 |>
  group_by(folder) |> 
  mutate(`#Base` = factor(`#Base`, levels = `#Base`)) |> 
  ggplot(aes(x = `#Base`, y = Mean, fill = folder)) +
  geom_boxplot(aes(ymin = `10th Percentile`,
                   lower = `Lower Quartile`,
                   middle = `Median`,
                   upper = `Upper Quartile`,
                   ymax = `90th Percentile`), 
               stat = "identity", 
               staplewidth = 0.5) +
  geom_hline(aes(yintercept = 28),
             linetype = "dashed",
             color = "orange") + 
  geom_hline(aes(yintercept = 20),
             linetype = "dashed",
             color = "red") +
  geom_line(aes(x = `#Base`, y = Mean, group = folder),
            linetype = "solid",
            color = "blue") +
  labs(x = "Position in read (bp)", 
       y = "Mean Quality Score") +
  theme_minimal() +
  facet_wrap(vars(folder), ncol = 2) +  
  scale_fill_discrete(name = "Folder") + 
  scale_x_discrete(breaks = fastqc_control_2$`#Base`[seq(1, nrow(fastqc_control_2), by = 10)]) +
  coord_cartesian(ylim = c(0, 45)) +
  theme(legend.position = "none") -> qc_graph_pbsq
qc_graph_pbsq


# -------------------------------------------------------------
# Read statistics
# -------------------------------------------------------------
read_stats <- read_delim("data/bam_summary.txt",
                         col_names = c("Individual", "Reads", "File"),
                         show_col_types = FALSE)

read_stats |> 
  mutate(step = case_when(str_detect(File, "chr22.bam") ~ "After initial mapping",
                                       str_detect(File, "markdup.bam") ~ "After duplicate removal",
                                       str_detect(File, "realn.bam") ~ "After indel realignment",
                                       str_detect(File, "recal.bam") ~ "After recalibration of quality scores")) |> 
  gt() |>
  cols_label(Individual = md("**Individual**"),
             Reads = md("**Reads**"),
             File = md("**File**"),
             step = md("**Processing step**")) |> 
  tab_footnote(footnote = md("Table 2: Read statistics")) |> 
  tab_options(table.align = "left") -> table2


# -------------------------------------------------------------
# Exonic and intronic variants
# -------------------------------------------------------------
annotated_variants|>
  filter(Func.refGene %in% c("exonic")) -> exonic_var

annotated_variants|>
  filter(Func.refGene %in% c("intronic")) -> intronic_var

annotated_variants|>
  filter(Func.refGene %in% c("splicing")) -> splicing_var

# Table containing exonic, intronic and splicing variants:
annotated_variants |>
  filter(Func.refGene %in% c("exonic", "intronic", "splicing")) |> 
  group_by(Func.refGene) |> 
  summarise(n = n()) |> 
  gt() |> 
  cols_label(Func.refGene = md("**Variant type**"),
             n = md("**Amount**")) |> 
  tab_footnote(footnote = md("Table 3.1: Exonic and intronic variants")) |> 
  tab_options(table.align = "left") -> table3_1


# -------------------------------------------------------------
# Exonic and intronic variants
# -------------------------------------------------------------
annotated_variants|>
# recessive filtering
  filter(corpasome_dad == "01",
         corpasome_mom == "01",
         corpasome_daughter == "11") |> 
  # uncommon SNPs
  mutate(esp = replace_na(esp6500si_ea, 0)) |> 
  mutate(tg = replace_na(`1000g2012apr_eur`, 0)) |> 
  filter(esp <= 0.05,
          tg <= 0.05) |> 
  # intron-context
  filter(Func.refGene %in% c("intronic")) -> intronic

# Table containing exonic, intronic and splicing variants after all the filtering steps:
uncommon_SNP |> 
  filter(Func.refGene %in% c("intronic", "exonic", "splicing")) |> 
  group_by(Func.refGene) |> 
  summarise(n = n()) |> 
  gt() |> 
  cols_label(Func.refGene = md("**Exonic variant type**"),
             n = md("**amount**")) |> 
  tab_footnote(footnote = md("Table 3.2: Exonic and intronic variants")) |> 
  tab_options(table.align = "left") -> table3_2


# -------------------------------------------------------------
# Exonic variant types
# -------------------------------------------------------------
# Table containing different exonic variant types:
annotated_variants|>
  filter(Func.refGene %in% c("exonic")) |> 
  group_by(ExonicFunc.refGene) |> 
  summarise(n = n()) |> 
  gt() |>
  cols_label(ExonicFunc.refGene = md("**Exonic variant type**"),
             n = md("**amount**")) |> 
  tab_footnote(footnote = md("Table 3.3: Exonic variant types")) |> 
  tab_options(table.align = "left") -> table3_3


# -------------------------------------------------------------
# Exonic variant types
# -------------------------------------------------------------
# Table containing different exonic variant types fter all the filtering steps:
exonic |> 
  group_by(ExonicFunc.refGene) |> 
  summarise(n = n()) |> 
  gt() |>
  cols_label(ExonicFunc.refGene = md("**Exonic variant type**"),
             n = md("**amount**")) |> 
  tab_footnote(footnote = md("Table 3.4: Exonic variant types")) |> 
  tab_options(table.align = "left") -> table3_4


# -------------------------------------------------------------
# Transition vs transversion ratio
# -------------------------------------------------------------
#| warning: false

annotated_variants |>
  filter(str_detect(Ref, "^[ACTG]$"), 
         str_detect(Alt, "^[ACTG]$")) |> 
  group_by(Ref, Alt) |> 
  summarise(Count = n()) |> 
  mutate(Transition = paste(Ref, "to", Alt)) |> 
  
  #Transition: purine -> purine or pyrimidine -> pyrimidine
  #Transversion: purine <-> pyrimidine
  
  mutate(Type = case_when((Ref == "A" & Alt %in% c("G")) | 
                          (Ref == "G" & Alt %in% c("A")) |
                          (Ref == "C" & Alt %in% c("T")) | 
                          (Ref == "T" & Alt %in% c("C")) 
                          ~ "Transition",
                          TRUE ~ "Transversion")) |> 
  ungroup() -> ts_tv

ts_tv |> 
  gt() |> 
  cols_label(Ref = md("**Ref**"),
             Alt = md("**Alt**"),
             Count = md("**Count**"),
             Transition = md("**Transition**"),
             Type = md("**Type**")) |> 
  tab_footnote(footnote = md("Table 4.1: Mutation types - transversion or transition")) |> 
  tab_options(table.align = "left") -> table4_1 


# -------------------------------------------------------------
# Transition vs transversion ratio
# -------------------------------------------------------------
ts_tv |> 
  summarize(t_sum = sum(Count), .by = Type) |> 
  pivot_wider(names_from = Type, 
              values_from = t_sum) |> 
  mutate(ratio = round(Transition/Transversion, 2)) -> ts_tv_ratio

ts_tv_ratio |> 
  gt() |> 
  cols_label(Transversion = md("**Transversion**"),
             Transition = md("**Transition**"),
             ratio = md("**Ratio**")) |> 
  tab_footnote(footnote = md("Table 4.2: Transition vs transversion ratio")) |> 
  tab_options(table.align = "left") -> table4_2


# -------------------------------------------------------------
# Non-synonymous vs synonymous ratio
# -------------------------------------------------------------
annotated_variants |>
  filter(str_detect(ExonicFunc.refGene , c("synonymous"))) |> 
  group_by(ExonicFunc.refGene) |> 
  summarise(Count = n()) |> 
  ungroup() -> ns_s

ns_s |> 
  pivot_wider(names_from = ExonicFunc.refGene, 
              values_from = Count) |> 
  
  #synonymous: a.a. sequence of a protein do not change,
  #non-synonymous: a.a. sequence of a protein changes
  
  mutate(ratio = round(`nonsynonymous SNV`/`synonymous SNV`, 3)) -> ns_s_ratio

ns_s_ratio |> 
  gt() |> 
  cols_label(`nonsynonymous SNV` = md("**Non-synonymous SNV**"),
             `synonymous SNV` = md("**Synonymous SNV**"),
             ratio = md("**Ratio**")) |> 
  tab_footnote(footnote = md("Table 5: Non-synonymous SNVs vs synonymous SNVs ratio")) |> 
  tab_options(table.align = "left") -> table5


# -------------------------------------------------------------
# Candidate variants
# -------------------------------------------------------------
# Candidate genes
#cand_genes

# Our variant found in the candidate genes
#annotated_variants|> 
#  inner_join(cand_genes, join_by(Gene.refGene == genes)) 

# Data frame of the results obtained with the IGV software:
results_IGV <- data.frame(Individual = c("Dad", "Daughter", "Mom"),
                          Total = c(118, 119, 117),
                          A = c("50 (42%, 28+, 22-)", 
                                "106 (89%, 63+, 43-)", 
                                "48 (41%, 26+, 22-"),
                          C = c(0, 0, 0),
                          G = c("68 (58%, 36+, 32-)", 
                                "13 (11%, 2+, 11-)", 
                                "69 (59%, 37+, 32-)"),
                          T = c(0, 0, 0),
                          N = c(0, 0, 0),
                          DEL = c(0, 0, 0),
                          INS = c(0, 0, 0)) 

results_IGV |> 
  gt() |> 
  cols_label(Individual = md("**Individual**"),
             Total = md("**Total**"),
             A = md("**A**"),
             C = md("**C**"),
             G = md("**G**"),
             T = md("**T**"),
             N = md("**N**"),
             DEL = md("**DEL**"),
             INS = md("**INS**")) |> 
  tab_footnote(footnote = md("Table 6: Read coverage")) |> 
  tab_options(table.align = "left") -> table6


# -------------------------------------------------------------
# Gene and exon coverage
# -------------------------------------------------------------
#These results were obtained from shell - using the following code:

#position=18562674	
#chromosome=chr22

#exon=`cat dad.depthOfCoverage.txt.sample_interval_summary | cut -f 1| \
#grep $chromosome |  cut -f 2 -d ":" | perl -nE '/(\d+)-(\d+)/; print \
#"'$chromosome':$1-$2\n" if (($1<='$position') and ('$position'<=$2));'`
#echo $exon

#grep PEX26 dad.depthOfCoverage.txt.sample_gene_summary
#grep $exon dad.depthOfCoverage.txt.sample_interval_summary
# -> same for mom and daughter

# With the results, we created 2 data frames and then 2 tables for gene and exon coverage:
gene_coverage_s <- data.frame(Individual = c("Dad", "Daughter", "Mom"),
                              Total = c(42546, 41325, 35905),
                              Avg_coverage = c(3.01, 2.92, 2.54),
                              "1x_coverage" = c("34.1%", "24.1%", "33.7%"),
                              "50x_coverage" = c("1.5%", "1.7%", "1.6%")) 
gene_coverage_s |> 
  gt() |> 
  cols_label(Individual = md("**Individual**"),
             Total = md("**Total**"),
             Avg_coverage = md("**Average**"),
             "X1x_coverage" = md("**1X**"),
             "X50x_coverage" = md("**50X**")) |> 
  tab_footnote(footnote = md("Table 7.1: Gene coverage")) |> 
  tab_options(table.align = "left") -> table7_1

exon_coverage_s <- data.frame(Individual = c("Dad", "Daughter", "Mom"),
                              Total = c(6546, 6592, 6429),
                              Avg_coverage = c(46.76, 47.09, 45.92),
                              "20x_coverage" = c("100%", "100%", "100%"),
                              "50x_coverage" = c("52.1%", "57.1%", "55%"))
exon_coverage_s |> 
  gt() |> 
  cols_label(Individual = md("**Individual**"),
             Total = md("**Total**"),
             Avg_coverage = md("**Average**"),
             "X20x_coverage" = md("**20X**"),
             "X50x_coverage" = md("**50X**")) |> 
  tab_footnote(footnote = md("Table 7.2: Exon coverage")) |> 
  tab_options(table.align = "left") -> table7_2


# -------------------------------------------------------------
# Pathogenicity
# -------------------------------------------------------------
# MUTATION DATA pasted in the MutationMapper:
# Sample_ID	Mutation_Type	Chromosome	Start_Position	End_Position	Reference_Allele	Variant_Allele
# Variant1	Missense_Mutation 	22	18562674	18562674	G	A


# Data obtained from https://www.cbioportal.org/mutation_mapper:
read_tsv("data/mm_table.tsv", 
         show_col_types = FALSE) |> 
  select(c("Protein Change", "Mutation Type", "Variant Type", "Chromosome", "Ref", "Var", "HGVSg", "HGVSc", "ClinVar", "dbSNP")) |> 
  gt() |> 
  tab_footnote(footnote = md("Table 9: Variant information.")) |> 
  tab_options(table.align = "left") -> table9
