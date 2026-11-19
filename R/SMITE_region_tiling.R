#!/usr/bin/env Rscript
# by: Austin Southard-Smith
start_time <- Sys.time()
library(Seurat)
library(SeuratObject) # needed to subset specific seurat assays since the subset.Assay5() method for Assay objects is not exported from the SeuratObject or Seurat namespace.
library(tidyverse)
library(ggplot2)
library(optparse)
library(epitools)
library(effectsize)
library(ggrastr)
library(ggpubr)
library(scCustomize)

options(show.error.locations = TRUE)
options(keep.source = TRUE)
options(keep.source.pkgs = TRUE)
options(error = function() {
    cat("\nExiting with error. Traceback call:\n")
    traceback(3) # Prints the call stack with line numbers
    if (!interactive()) quit(status = 1)
})
options(Seurat.memsafe=TRUE)
options(future.globals.maxSize= +Inf)
# you can try the following in your shell if you continue to get errors similar to: "Error: C stack usage  7973716 is too close to the limit"
# ulimit -s 8388608 # increase stack size from default 8MB to 8GB 
# ulimit -s unlimited # last resort this can cause your machine to crash if it doesn't have appropriate protections in place when handling out of memory errors.
options(expressions=500000)

source("/diskmnt/Users2/austins2/tools/subset_obj_seurat.R")
# install.packages(c('scCustomize','RCurl','RcppHungarian','dbscan','aricode'), repos='http://cran.us.r-project.org', dependencies=FALSE)
# remotes::install_github(c('prabhakarlab/Banksy'), dependencies=FALSE, upgrade_dependencies = FALSE)
# remotes::install_github(c('satijalab/seurat-wrappers'), dependencies=FALSE, upgrade_dependencies = FALSE)
set.seed(1234)
option_list = list(
    make_option(c("-i", "--input"),
                type="character",
                default=NULL, 
                help="path to input rds objects",
                metavar="character"),
    make_option(c("-o", "--output"),
                type="character",
                default="./", 
                help="output folder path",
                metavar="character"),
    make_option(c("-c", "--cell_types"),
                type="character",
                default="", 
                help="path to tsv file with cell types for the object. All cells must have a cell type. the cell barcode needs to be the first column. the cell type needs to be the second column. The columns need to have a header.",
                metavar="character"),
    make_option(c("-f", "--fov"),
                type="character",
                default="fov.with.snvs",
                help="Specify the name of an image (seurat fov) in the object that contains the centroids (x,y) for all of the cells in the object. If this also contains cell segmentation polygon masks then those will also be used for plotting.",
                metavar="character"),
    make_option(c("-v", "--variant_alleles"),
                type="character",
                default="", 
                help="tsv file with the variant probes in the first column",
                metavar="character"),
    make_option(c("-r", "--reference_alleles"),
                type="character",
                default="", 
                help="tsv file with the reference probes in the first column",
                metavar="character"),
    make_option(c("-s", "--sample"),
                type="character",
                default="test", 
                help="name of the sample for the test. Output file names will contain the sample.",
                metavar="character"),
    make_option(c("-t", "--tumor_cell_label"),
                type="character",
                default="Tumor,Cancer,Cancer cells,Cancer cells proliferating,PC,ITPN,Tumor_proliferating,Tumor_Proliferative",
                help="comma separated list of neoplastic cell labels in the object. All cells with these labels will be included in the 'Cancer_cell' label in the contingency table.",
                metavar="character"),
    make_option(c("-u", "--unknown_cell_label"),
                type="character",
                default="",
                help="comma separated list of unknown/necrotic cell labels in the object. All cells with these labels will be excluded completely from the contingency table and significance testing calculations.",
                metavar="character"),
    make_option(c("-b", "--blacklist_variants"),
                type="character",
                default="",
                help="comma separated list of Variant probes to exclude from the list of variants to evaluate for subclonal labeling",
                metavar="character"),
    make_option(c("-w", "--whitelist_variants"),
                type="character",
                default="",
                help="Comma separated list of Variant probes to include from the list of variants to evaluate for subclonal labeling. Whitelist probes must be present in the xenium.with.snvs assay in order to be evaluated. Any probe provided here will be evaluated across the entire section regardless of the sample level calls that are also provided. If a probe is provide to both the whitelist and the blacklist options then the probe will still be evaluated.",
                metavar="character"),
    make_option(c("-p", "--proportion_tests"),
                type="character",
                default="",
                help="previously run sample level proportion test results containing variants to interrogate for spatial clustering",
                metavar="character"),
    make_option(c("--image_qc_plots"),
                type="integer",
                default=1,
                help="This flag controls how many and how detailed the output QC plots are. values are 0-4. Default is 1. At 2 and above plots are generated for each tile size that is evaluated. This will increase run time (a lot). 0 = no plots are generated. 1 (default) = only the final mutant tile frequency plot is generated. 2 = In additon to all prior plots script also generates `[sample]_[tile_size]_probe_only_classification.pdf` (includes 3 spatial plots) for each tile iteration. 3 = In additon to all prior plots script also generates `[sample]_[tile_size]_probe_proportion_scatterplot.pdf` and `[sample]_[tile_size]_probe_only_classification.pdf` (now includes 6 spatial plots) for each tile iteration. 4 = In additon to all prior plots script also generates `[sample]_largest_smallest_tiles_[tile_size_str]_pre_adjustment.pdf` and `[sample]_highlight_missed_[tile_size_str].pdf` and `[sample]_largest_smallest_tile_[tile_size_str]_post_adjustment.pdf` for each tile iteration. Example usage: `--image_qc_plots 1`",
                metavar="integer"),
    make_option(c("--tile_qc_tables"),
                type="integer",
                default=1,
                help="This flag controls how many and which output QC tables are generated. values are 0-4. Default is 1. At 1 and above tables are generated for each tile size that is evaluated. At 2 and above increases run time a lot. 0 = Writes `[sample]_meta.data_variant_iterative_tiles.csv.gz` at the end of the run (it is required for the next step). 1 (default) = Writes `[sample]_probe_tile_classification_[tile_size_str]micron.tsv` and `[sample]_probe_tile_classification_[tile_size_str]micron.csv` for each tile iteration. 2 = Writes `[sample]_tile_[tile_size_str]_probe_specificity_table.csv` for each tile iteration. 3 = Writes `[sample]_cell_coordinate_df_tile_[tile_size_str]micron.tsv` for each tile iteration. Example usage: `--tile_qc_tables 1`",
                metavar="integer"),
    make_option(c("-n", "--normal_comparison"),
                type="character",
                default="sample",
                help="Options are: 'sample' or 'tile'. Default is 'sample'. This controls how a tile is determined to be significantly mutated or not. 'sample' results in comparing the proportion of probes that are variant in cancer cells within a tile to the proportion of probes that are variant in normal cells across the entire sample. 'tile' results in comparing the proportion of probes that are variant in cancer cells within a tile to the proportion of probes that are variant in normal cells of the same tile.",
                metavar="character")
)
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)
out_sink <- file(paste0(opt$output, "/", opt$sample,"_genotyping_results.txt"), open = "wt")
sink(file = out_sink, append = FALSE, type = c("output", "message"), split = TRUE)
print(opt)

# opt$input = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/individual_objects/xr_v2_0/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_processed.rds"
# opt$output = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v8/v6_tiling/"
# opt$cell_types = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v2/HT260C1-Th1K1L1U1/Manual_individual_cell_type_v3_subclone.tsv"
# opt$proportion_tests = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_v6_subclone/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_probe_specificity_table.csv"
# opt$variant_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes_hyphens2.tsv"
# opt$reference_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes_hyphens2.tsv"
# opt$sample = "HT260C1-Th1K1L1U1"
# opt$tumor_cell_label = "Tumor_1,Tumor_2"
# opt$unknown_cell_label = "Necrosis?,LowCount"
# opt$blacklist_variants = "BRAF-p-V600E-ALT-T,IDH1-p-R132H-ALT-T,ASXL1-p-Q733---ALT-T,EEF1A1-p-D442H-ALT-G" # testing providing blacklist of probes.
# print(opt)
# Some probes are detected at much higher rates than others. 
# I have not yet figured out a way to dynamically determine which tile size should be used for different probes based on the frequencey with which they show up in the data AND THEN RECOMBINE THE RESULTS to a single consensus region. 
# Prior attempts at doing this kind of this just used a 1 size fits all tile approach which may not be best. For now providing a black list is intended to help until I can come up with a better approach. 

# opt$input = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.2.1_5k_v8/SP044P1-A4-S1Fp1U1/SP044P1-A4-S1Fp1U1_processed.rds"
# opt$output = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v8/v6_tiling/"
# opt$cell_types = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/merged_analysis/v4_freeze/integration/pre-cancer/cell_barcode_csv_files/SP044P1-A4-S1Fp1U1_PDAC_pre_Xen_5K_DHYHMW_MutvWT_og_Xen_bc_cell_type_int_v3.tsv"
# opt$proportion_tests = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_rev_v8/SP044P1-A4-S1Fp1U1/SP044P1-A4-S1Fp1U1_probe_specificity_table.csv"
# opt$variant_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_variant_allele_probes_hyphens.tsv"
# opt$reference_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_reference_allele_probes_hyphens.tsv"
# opt$sample = "SP044P1-A4-S1Fp1U1"
# opt$tumor_cell_label = "LGD_IPMN,HGD_IPMN,CHGA+IPMN,Cancer_cell" # this sample only has LGD_IPMN and CHGA+IPMN in it. Including the others does not change anything about the processing.
# opt$unknown_cell_label = "LowCount"
# opt$blacklist_variants = "BRAF-p-V600E-ALT-T"
print(start_time)

if (opt$normal_comparison == 'sample') {
    normal_mode <- 'sample'
} else if (opt$normal_comparison == 'tile') {
    normal_mode <- 'tile'
} else {
    print("--normal_comparison options are 'sample' or 'tile'. Check that you spelled the argument correctly before running again.")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    normal_mode = 'sample' # if the script still doesn't stop then just inform the user that you are falling back to use the max (default).
    print(paste0("[WARNING]: The value provided by --normal_comparison ", opt$normal_comparison, " does not match one of the two available options: 'sample', and 'tile'. Using the default value 'sample'. If this script is followed by calling variant cells based on tiling this will result in certain areas always being called as mutant. Variants that are not mutant in the sample based on manual review will need to be specified with the blacklist option at that step."))
}

obj <- readRDS(opt$input)
cell_types <- read.table(opt$cell_types, header = T, sep = '\t')
out_dir <- paste0(opt$output, "/", opt$sample, "/")
sample <- opt$sample
dir.create(out_dir, showWarnings = F, recursive = T)
tumor_cell_labels <- opt$tumor_cell_label
tumor_cell_labels <- unlist(strsplit(tumor_cell_labels, ","))
unknown_labels <- opt$unknown_cell_label
unknown_labels <- unlist(strsplit(unknown_labels, ","))
setwd(out_dir)

# use the provided variant and reference alleles to filter the input whitelist. Only include stuff if it is present.
variant_alleles <- read.table(opt$variant_alleles, sep='\t', header=F)[, 1] # index to convert to vector.
reference_alleles <- read.table(opt$reference_alleles, sep='\t', header=F)[, 1] # index to convert to vector.
blacklist_probes <- unlist(strsplit(opt$blacklist_variants, ","))
whitelist_probes <- unlist(strsplit(opt$whitelist_variants, ","))
new_white <- c()
for (probe_ in whitelist_probes) {
    if (probe_ %in% variant_alleles) {
    # if (probe_ %in% variant_alleles[,1]) {
        new_white <- c(new_white, probe_)
    } else{
        print(paste0("[WARNING]: The probe ",probe_," was specified with the --whitelist_variants option is not present in the provided list of variant alleles in the object and will not be evaluated."))
    }
}
whitelist_probes <- new_white
# instead of using all variant and reference alleles as input we can narrow it down by only trying to look at variant and reference alleles in the samples that were found to be mutant in the sampele when evaluating the entire sample:
# I have three scripts that can serve this function and have implemented using them to filter and reduce the number of variants we are interested in as described below:
# The first option tests for an increase in the proportion of variant allele targeting probes relative to the number of reference allele targeting probes across all specified neoplastic cell labels vs all normal cell labels. Labels specified as belonging to unknown low-quality/low-count cells are excluded. This script looks at the raw counts.
# * * This option uses the script: 
# * * * probe_pseudobulk_scripts/check_xenium_snv_genotype_results_remove_unknown_v5.R
# * * Example usage:
# Rscript /diskmnt/Users2/austins2/tools/xenium_snvs/cell_binary_classification_based/check_xenium_snv_genotype_results_remove_unknown_v5.R \
# -i /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/individual_objects/xr_v2_0/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_processed.rds \
# -o /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_v7_subclone/HT260C1-Th1K1L1U1/ \
# -c /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/compiled_cell_types/revision_1/v5_freeze/cell_barcode_csv_file/HT260C1-Th1K1L1U1_cell_type_rev1.tsv \
# -v /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes_hyphens2.tsv \
# -r /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes_hyphens2.tsv \
# -s HT260C1-Th1K1L1U1 \
# -t 'Tumor_2' \
# -u 'Necrosis?,LowCount'
# * * The output file "[sample_ID]/[sample_ID]_probe_specificity_table.csv" is the input when using this methods for pre-filtering of variants that are input for SMITE region calling.
# The second option checks for an increase in the proportion of variant allele positive cells (mutant) in the specified neoplastic cells vs normal cell labels. Labels specified as belonging to unknown low-quality/low-count cells are excluded. This script does not look at raw counts. It flattens them to a binary cell label of mutant or non-mutant and tests for an increase in proportion of those labels in the specified groups.
# * * This option uses the following script: 
# * * * probe_pseudobulk_scripts/check_xenium_snv_genotype_results_remove_unknown_v5.R
# * * Example usage:
# # Rscript /diskmnt/Users2/austins2/tools/xenium_snvs/check_xenium_snv_genotype_results_counts_remove_unknown_v5.R \
# -i /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/individual_objects/xr_v2_0/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_processed.rds \
# -o /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_v7_subclone/counts_based/HT260C1-Th1K1L1U1/ \
# -c /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/compiled_cell_types/revision_1/v5_freeze/cell_barcode_csv_file/HT260C1-Th1K1L1U1_cell_type_rev1.tsv \
# -v /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes_hyphens2.tsv \
# -r /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes_hyphens2.tsv \
# -s HT260C1-Th1K1L1U1 \
# -t 'Tumor_2' \
# -u 'Necrosis?,LowCount'
# * * The output file "[sample_ID]/[sample_ID]_probe_specificity_table.csv" is the input when using this methods for pre-filtering of variants that are input for SMITE region calling.
# The third option does the same test as the second but it iterates over all provided labels and checks for variant enrichment in each on individually compared to the average of all other labels.
# * * Third option uses: 
# * * * check_xenium_snv_genotype_results_remove_unknown_v5_iterate_all_labels_v2.R
# * * Example usage:
# Rscript /diskmnt/Users2/austins2/tools/xenium_snvs/check_xenium_snv_genotype_results_remove_unknown_v5_iterate_all_labels_v2.R \
# -i /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.2.1_5k_v8/SP044P1-A4-S1Fp1U1/SP044P1-A4-S1Fp1U1_processed.rds \
# -o /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/merged_analysis/v4_freeze/integration/pre-cancer/probe_specificity_test/cell_type_int_v3.expr/SP044P1-A4-S1Fp1U1/ \
# -c /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/merged_analysis/v4_freeze/integration/pre-cancer/cell_barcode_csv_files/SP044P1-A4-S1Fp1U1_PDAC_pre_Xen_5K_DHYHMW_MutvWT_og_Xen_bc_cell_type_int_v3.expr.tsv \
# -v /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_variant_allele_probes_hyphens.tsv \
# -r /diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_reference_allele_probes_hyphens.tsv \
# -s SP044P1-A4-S1Fp1U1 -l cell_type_int_v3.expr \
# -u 'LowCount'
# * * The output file "[sample_ID]/[sample_ID]_iterative_[label_name]_probe_specificity_table.csv" is the input when using this methods for pre-filtering of variants that are input for SMITE region calling.
# However, the output of running check_xenium_snv_genotype_results_remove_unknown_v5_iterate_all_labels_v2.R can be somewhat noisy sometimes because it evaluates each cell type individually against the combination of all other cell types. 
# Usually this isn't a big problem, but if there is a cell type that is commonly found in close proximity to the tumor cells (e.g. inflammatory macrophages or CAFs) then we can run into issues where the probe diffusion combined with off-target binding might result in a few random cell types here and there being flagged as significantly mutant more often than not.
# In order to avoid this we can just allow the user to blacklist certain probes if some have a high false positive rate or whitelist others if they specifically want to look at it. 
# Other benefit of a blacklist is that if there are some probes that have known high off-target binding then they can be excluded from the analysis here.
if (opt$proportion_tests != '') {
    # if the user has provided a sample level probe file then use that here to only use probes that were found to be significant at the sample level.
    sample_probe_spec_df <- read.table(opt$proportion_tests, sep = ',', header=TRUE)
    spsdf_cols <- colnames(sample_probe_spec_df)
    # check if the provided cell labels are present in any column to identify the cell type label column. 
    # If using the check_xenium_snv_genotype_results_remove_unknown_v5_iterate_all_labels_v2.R instead of either check_xenium_snv_genotype_results_remove_unknown_v5.R or check_xenium_snv_genotype_results_counts_remove_unknown_v5.R then we only want to take var_alleles significantly enriched in the cell labels of interest.
    cell_type_col <- ""
    for (col_ in spsdf_cols) {
        check_values <- sample_probe_spec_df[,col_]
        for (neo_label in tumor_cell_labels) {
            if (any(grepl(neo_label, check_values))) {
                cell_type_col <- col_
            }
        }
    }
    sig_mask <- sample_probe_spec_df$bonferroni.corrected.prop.test.pval < 0.05 & !(is.na(sample_probe_spec_df$bonferroni.corrected.prop.test.pval))
    blacklist_mask <- !(sample_probe_spec_df$Variant.probe.name %in% blacklist_probes)
    whitelist_mask <- sample_probe_spec_df$Variant.probe.name %in% whitelist_probes
    if (cell_type_col != '') {
        neo_label_spsdf_mask <- sample_probe_spec_df[, cell_type_col] %in% tumor_cell_labels
        allele_df <- sample_probe_spec_df[((sig_mask & blacklist_mask & neo_label_spsdf_mask) | (whitelist_mask)), c('Variant.probe.name', 'Reference.probe.name')]
    } else {
        allele_df <- sample_probe_spec_df[((sig_mask & blacklist_mask) | (whitelist_mask)), c('Variant.probe.name', 'Reference.probe.name')]
    }
    unique_vars <- unique(allele_df$Variant.probe.name)
    variant_alleles <- c()
    reference_alleles <- c()
    # need to do this in a loop because if using check_xenium_snv_genotype_results_remove_unknown_v5_iterate_all_labels_v2.R to pre-filter variants alleles the variant will be listed multiple times.
    for (var_ in unique_vars) {
        var_mask <- allele_df$Variant.probe.name == var_
        variant_alleles <- c(variant_alleles, allele_df$Variant.probe.name[var_mask][1])
        reference_alleles <- c(reference_alleles, allele_df$Reference.probe.name[var_mask][1])
    }
} else {
    probe_exclude_mask <- variant_alleles %in% blacklist_probes
    probe_include_mask <- variant_alleles %in% whitelist_probes
    variant_alleles <- variant_alleles[(!(probe_exclude_mask)) | probe_include_mask]
    reference_alleles <- reference_alleles[(!(probe_exclude_mask)) | probe_include_mask]
}
print('variant_alleles')
print(variant_alleles)
print('reference_alleles')
print(reference_alleles)

correction_number_of_variants <- length(unique(variant_alleles))

# sink(file = out_sink, append = FALSE, type = "message", split = FALSE)
# add the cell type labels to the object metadata
colnames(cell_types) <- c("barcode","cell_type")
rownames(cell_types) <- cell_types$barcode
cell_types$barcode <- NULL
obj <- AddMetaData(object = obj, metadata = cell_types, col.name = "cell_type")
#print("removing the following cell types before calculation:")
#print(unknown_labels)
cell_type_vector <- unique(cell_types$cell_type)
retain_cell_types <- cell_type_vector[(!(cell_type_vector %in% unknown_labels))]
#print(retain_cell_types)
# source("subset_obj_seurat.R")
# which Seuratobject version are we working with?
newer_seurat_object <- utils::packageVersion('SeuratObject') >= '5.2.0'
obj <- UpdateSeuratObject(obj)
if (newer_seurat_object) {
    obj <- subset(obj, subset = cell_type %in% retain_cell_types)
} else {
    # obj <- UpdateSeuratObject(obj)
    obj <- subset_opt(obj, subset = cell_type %in% retain_cell_types)
}
#print("proceeding with just the following cell types:")
#print(unique(obj$cell_type))

obj$neoplasm_normal_unknown <- NA
# obj$neoplasm_normal_unknown[(obj$cell_type %in% tumor_cell_labels)] <- "neoplastic"
obj$neoplasm_normal_unknown[(!(obj$cell_type %in% tumor_cell_labels))] <- "normal"
obj$neoplasm_normal_unknown[(obj$cell_type %in% unknown_labels)] <- "low_quality/unknown"
for (tumor_cell_label in tumor_cell_labels) {
    obj$neoplasm_normal_unknown[(obj$cell_type == tumor_cell_label)] <- tumor_cell_label
}

# Bin cells as normal or tumor (initially based on transcriptional data)
obj$tumor_cell_call <- "Normal_cell" 
input_cancer_cell_boolean_mask <- c(obj$cell_type %in% tumor_cell_labels)
obj$tumor_cell_call[input_cancer_cell_boolean_mask] <- "Cancer_cell"
obj_cancer_cell_mask <- c(obj@meta.data[, 'tumor_cell_call'] == "Cancer_cell")
obj_normal_cell_mask <- c(obj@meta.data[, 'tumor_cell_call'] == "Normal_cell")


# while handling assay selection everything we will reduce the object size (assay removal/slimming) to only those absolutely needed for this script to run.
# Mostly this is done because Xenium 5K objects can be massive.
# DefaultAssay(obj) <- "Xenium"
retain_assays <- c('Xenium','RNA')
assay_list <- Assays(obj)
retain_assays <- retain_assays[retain_assays %in% assay_list]
if (length(retain_assays) > 0) {
    default_assay <- retain_assays[1]
}
# removing the SCT assay for this analysis to shrink the memory footprint while running. 
# It is not currently used by SMITE.
# Now doing this below.
# if ('SCT' %in% assay_list) {
#     obj[['SCT']] <- NULL
#     assay_list <- assay_list[assay_list != 'SCT']
# }
# gc()

assays_with_snv_probes <- c()
#print("variant_alleles[1,'V1']")
#print(variant_alleles[1,'V1'])
for (assay in assay_list) {
    # DefaultAssay(obj) <- assay
    # feature_vector <- dimnames(obj)[1][[1]]
    feature_vector <- Features(obj[[assay]])
    #print("feature_vector")
    #print(feature_vector)
    if (variant_alleles[1] %in% feature_vector) {
        assays_with_snv_probes <- c(assays_with_snv_probes, assay)
    }
}
print("assays with snv probes:")
print(assays_with_snv_probes) # "Xenium.with.snvs" for my data based on how objects are generated by my preprocessing scripts.

#get the Xenium snv probe assay
assay = assays_with_snv_probes[1]

if (length(retain_assays) > 0) {
    DefaultAssay(obj) <- default_assay
} else {
    default_assay <- DefaultAssay(obj)
}
# reducing the memory footprint prior to running.
for (assay_trim in assay_list) {
    if (assay_trim != assay & (!(assay_trim %in% retain_assays)) & assay_trim != default_assay) {
        obj[[assay_trim]] <- NULL
    }
}
gc()

# DefaultAssay(obj) <- "Xenium"
# retain_assays <- c('Xenium','RNA') # the RNA assay should not be present in any Xenium objects if they were created using my scripts. However I am including it here for when this code is shared with others as they may call their assay RNA.
# xen_features <- Features(obj)
DefaultAssay(obj) <- assay
# do NOT do this. It can result in cells that are all zeros which are then also subset out of just this assay but not any others. This will break things. 
# snv_xen_features <- Features(obj)
# retain_snvs <- snv_xen_features[ (!(snv_xen_features %in% xen_features)) ]
# print('snvs retained following subsetting:')
# print(retain_snvs)
# assay_to_sub <- obj[[assay]]
# assay_to_sub <- subset(assay_to_sub, features = retain_snvs)
# obj[[assay]] <- assay_to_sub
# rm(assay_to_sub, retain_snvs, snv_xen_features, xen_features, feature_vector)
# gc()
# get the counts_df
assay_class = class(obj[[assay]])
if (assay_class == "Assay5") {
    #print(1)
    counts_df <- t(as.matrix(GetAssayData(object = obj, assay = assay, layer = "counts")))
    counts_df <- as.data.frame(counts_df)
    #print(counts_df[1:5,1:5])
} else {
    counts_df <- as.data.frame(t(as.matrix(GetAssayData(object = obj, assay = assay, slot = "counts"))))
}

print(obj)
# slim down the df to only the counts was want to look at to reduce memory usage during next steps.
counts_df <- counts_df[, c(variant_alleles, reference_alleles)]

print(head(counts_df))

# check if the specified fov is present in the object. If it is not, then check if there is another suitable FOV instead and notify the user.
fov_with_snvs_vec <- c()
query_fov <- ''
obj_cells <- Cells(obj)
image_names <- Images(obj)
specified_fov <- opt$fov
fov_found <- FALSE
fov_check <- specified_fov %in% image_names
if (fov_check) {
    boundary_names <- names(obj[[specified_fov]]@boundaries)
    centroids_check <- 'centroids' %in% boundary_names
    segmentation_check <- 'segmentation' %in% boundary_names
    if (centroids_check & segmentation_check) {
        default_boundary <- 'segmentation'
        fov_found <- TRUE
        query_fov <- specified_fov
    } else if (centroids_check) {
        default_boundary <- 'centroids'
        fov_found <- TRUE
        query_fov <- specified_fov
    }
}
# if the user provided fov is not present then check all other images to see if they are suitable. 
if (!(fov_found)) {
    print(paste0('specified fov (',opt$fov,') not suitable or missing. checking for other suitable fov in the provided seurat object.'))
    for (image_ in image_names) {
        image_features <- Features(obj[[image_]])
        if (variant_alleles[1] %in% image_features) {
            fov_with_snvs_vec <- c(fov_with_snvs_vec, image_)
        }
    }
    if (length(fov_with_snvs_vec) > 0) {
        check_fovs <- fov_with_snvs_vec
    } else {
        check_fovs <- image_names
    }
    # set the default. if segmentation is present use that instead.
    default_boundary <- 'centroids'
    both_boundaries <- FALSE
    for (fov_ in check_fovs) {
        boundary_names <- names(obj[[fov_]]@boundaries)
        print(boundary_names)
        centroids_check <- 'centroids' %in% boundary_names
        segmentation_check <- 'segmentation' %in% boundary_names
        cell_check <- length(obj_cells) == length(Cells(obj[[fov_]]))
        if (centroids_check & segmentation_check & cell_check) {
            both_boundaries <- TRUE
            query_fov <- fov_
            default_boundary <- 'segmentation'
        }
    }
    # the fov doesn't technically need to variant/reference probe molecules. so if the above fails fall back to just finding the first image with all of the cells in the object and the cell centroids.
    if (!(both_boundaries)) {
        default_boundary <- 'centroids'
        for (fov_ in check_fovs) {
            centroids_check <- 'centroids' %in% boundary_names
            cell_check <- length(obj_cells) == length(Cells(obj[[fov_]]))
            if (centroids_check & cell_check) {
                query_fov <- fov_
            }
        }
    }
    # just in case explicitly check all images in the object as a fallback.
    if (query_fov == '') {
        for (fov_ in image_names) {
            boundary_names <- names(obj[[fov_]]@boundaries)
            print(boundary_names)
            centroids_check <- 'centroids' %in% boundary_names
            segmentation_check <- 'segmentation' %in% boundary_names
            cell_check <- length(obj_cells) == length(Cells(obj[[fov_]]))
            if (centroids_check & segmentation_check & cell_check) {
                both_boundaries <- TRUE
                query_fov <- fov_
                default_boundary <- 'segmentation'
            }
        }
    }
    if (query_fov == '') {
        for (fov_ in image_names) {
            centroids_check <- 'centroids' %in% boundary_names
            cell_check <- length(obj_cells) == length(Cells(obj[[fov_]]))
            if (centroids_check & cell_check) {
                query_fov <- fov_
            }
        }
    }
}
if (query_fov == '') {
    stop('[ERROR]: provided object must have at least one image (seurat fov) containing all of the cells in the filtered object and the cell centroids as part the object')
}
print(paste0("using fov: ",query_fov))

# get the dimensions of the fov
# save the dimensions here
obj_bbox <- as.data.frame(obj[[query_fov]]@boundaries$centroids@bbox)
print(obj_bbox)
#         min      max
# x 11.692659 7843.498
# y  9.405839 7820.156
# get the max number of tiles in the x and y directions give a specific tile size
print("Seurat object summary")
print(obj)
print(paste0("Number of cells in fov: ", length(Cells(obj[[query_fov]]))))

print("Starting tiling")
# tile_size = 100 # this is in microns # For testing purposes only
# tile_sizes = c(10,20,30,40,50,60,70,80,90,100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000) # For testing purposes only
# tile_sizes = c(100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000,2400,2600,2800,3000) # For testing purposes only

######
# USE THIS ONE
min_num_cells = 30 # this number is used when scanning across tiles. If fewer than this number of cells are present in a tile then it will be merged with adjacent tiles until the minimum number of 30 is met. 
# We use 30 for the cut off because it is approximately the number of samples required from a distribution for the mean of that sample size to be normally distributed regardless of what the population distribution is (refer to the Central Limit Theorem). 
# I cannot recommend this number being below 30. Using a higher number might be okay, but that would result in more tiles being merged and therfore lower spatial resolution.
# The exact number can vary depending on the distribution but since I don't yet know what the distribution should be I'm just going to go with well established precedent
tile_sizes <- seq(50,1000,10) # see below for lower bound reasoning. Upper bound reasoning is that you will get diminishing returns over time and 1000 seems massive. Some probes however are really sparse and require that we use tile sizes upwards of 500. This is becuase we are not binning the probes but rather treating them all separately since for most of my analysis I am looking at 1 variant per sample.
# seq(start, stop, step) # start and stop are inclusive 
# For now use min 40. We require a min cutoff of 30 cells. In early Xenium 
# Calculations assuming we are using HT260C1 (subclone previously identified in bulk WES). Values from metrics_sumary.csv in the Xenium dataset.
# Total cell Area: 22753870.52 um^2
# Total cells: 305178
# Estimated number of cells in 30x30 tile (assuming perfect uniform packing): 12.07092217 cells
# Estimated number of cells in 40x40 tile (assuming perfect uniform packing): 21.45941718 cells
# Estimated number of cells in 50x50 tile (assuming perfect uniform packing): 33.53033935 cells
# We require a tile to contain at minimum 30 cells and would like to avoid recombining tiles more than once because were are trying to interrogate local spatial effect as best we can. 
# By recombining tiles we have to spread out the regions we are looking at so that the effect is no longer local.
# So assuming perfect packing a tile size of 40 would result in an average of 14 out of every 20 tiles being re-combined with the adjacent tile which would result in 13 tiles (6 unmodified and 7 bins of two tiles).
# The goal is that after we re-bin the tiles we don't have end up with fewer than half of the tiles that we started with.
# Now cells do not pack perfectly so if we assume that half of the area on the slide is lost due to cells not being perfectly packed squares,
# then the estimated results would be:
# Estimated number of cells in 40x40 tile (assuming 1/2 perfect uniform packing): 10.72970859 cells
# Estimated number of cells in 50x50 tile (assuming 1/2 perfect uniform packing): 16.76516967 cells
# Estimated number of cells in 60x60 tile (assuming 1/2 perfect uniform packing): 24.14184433 cells
# Estimated number of cells in 70x70 tile (assuming 1/2 perfect uniform packing): 32.85973256 cells
# Estimated number of cells in 80x80 tile (assuming 1/2 perfect uniform packing): 42.91883437 cells
# Estimated number of cells in 90x90 tile (assuming 1/2 perfect uniform packing): 54.31914974 cells
# Estimated number of cells in 100x100 tile (assuming 1/2 perfect uniform packing): 67.0606787 cells
# Estimated number of cells in 110x110 tile (assuming 1/2 perfect uniform packing): 81.14342122 cells
# Approximating the shape of a cell as a circles of uniform area (which is close if we are relying solely on nuclear boundary expansion for our segmentation) and a hexagonal lattice packing then the resulting packing efficiency is 0.9069 (refer to https://en.wikipedia.org/wiki/Circle_packing for an intro to this topic. I strongly recommend it as packing efficiency comes up in chemistry, biochemistry, and lots of other areas).
# In this case we still require a tile to contain at minimum 30 cells and would like to avoid recombining tiles more than once.
# As a result the smallest tile size that we can proceed with and still end up with on average 50% or more of the starting number of tiles is 50µm.
# Calculations assuming we are using C3L-01287 (subclone previously identified in bulk WES). Values are from metrics_sumary.csv in the Xenium dataset.
# Total cell Area: 9287596.995 um^2
# Total cells: 113566
# Estimated number of cells in 30x30 tile (assuming perfect uniform square packing): 11.00493487 cells
# Estimated number of cells in 40x40 tile (assuming perfect uniform square packing): 19.56432865 cells
# Estimated number of cells in 50x50 tile (assuming perfect uniform square packing): 30.56926352 cells
# Again 
# then the estimated results would be:
# Estimated number of cells in 40x40 tile (assuming 1/2 perfect uniform packing): 10.72970859 cells
# Estimated number of cells in 50x50 tile (assuming 1/2 perfect uniform packing): 16.76516967 cells
# Estimated number of cells in 60x60 tile (assuming 1/2 perfect uniform packing): 24.14184433 cells
# Estimated number of cells in 70x70 tile (assuming 1/2 perfect uniform packing): 32.85973256 cells
# Estimated number of cells in 80x80 tile (assuming 1/2 perfect uniform packing): 42.91883437 cells
# Estimated number of cells in 90x90 tile (assuming 1/2 perfect uniform packing): 54.31914974 cells
# Estimated number of cells in 100x100 tile (assuming 1/2 perfect uniform packing): 67.0606787 cells
# Estimated number of cells in 110x110 tile (assuming 1/2 perfect uniform packing): 81.14342122 cells
# Again while a 40x40 tile might be sufficient for perfect packing efficiency a minimum 50x50 tile size would be needed for 1/2 packing efficiency.
# Because there is no guarantee that the tissue we are looking at will have a high packing efficiency I will err on the side of caution and use a minimum tile size of 50x50
# Calculations assuming we are using SP044P1-A4 (subclone not identified in bulk WES but variant allele is not uniformly distributed across the pre-cancer in this section). Values are from metrics_sumary.csv in the Xenium dataset.

# While I could build a smarter way of combining tiles based on the total number of cells in each tile and the density of cells in adjacent regions, I am choosing not to for one important reason.
# My goal with this approach is to treat them as random samples of the tissue. 
# Cells do not grow randomly or independent of each other. Cells exist in a very closely packed state. At the tissue level these cells appear to follow a very regular patterned structure. 
# As we zoom in however we can observe regions that appear more regularly ordered than others. 
# Normal epithelium or endothelial cells appear to follow a near uniform distribution on the surface that the construct.
# However, if we observe them in the plane perpendicular to the surface they exist on then they are not uniformly distributed.
# Immune cells in [insert your favorite tissue here] also appear to follow non-uniform density distributions depending on where they are in the organism and what they are doing (cell state).
# Therefore if I tried to recombine the tiles based on the density of cells in adjacent cells I would not be getting a random sample of the tissue in each tile.
# We will increment the tile size by 10 to ensure that they are not all multiples of each other up to a tile size of 1000.
######
# tile_sizes = c(50,100,150,200,250,300,350,400,450,500,550,600,650,700,750,800,850,900,950,1000) # v6. This was okay but because the tile sizes are all multiples of 50 it means that there is still the potential for everything to line up exactly on the 50um border. Especially for sparse probe binding distributions it will likely still result in hard lines. Addittionally, I don't seem to do a great job of capturing the upper tail of the mutant tile distribution which makes modeling it difficult. Using tile sizes that are not all multiples of each other should help with this a lot with reducing the straight boundary lines. Using a smaller tile resolution may help to capture the upper bound of the distribution and. (just going to try )
# KRAS probes tend to be the worst performing probes where we can still successfully detect cancer cells. This is just because it is a 3-way probe design so the detection rate is pretty low compared to the 2-way probe designs.
# When manually evaluating the results of this script and comparing it to the raw data in Xenium explorer it seems that the results tend to stabilize around specific region at around 500µm.
# tile_sizes = c(50,100,150,200) # for testing.
# tile_sizes = c(100,125,150,175,200) # for testing.
# tile_sizes = c(450,500,600,700,800) # for testing.

# while this is written in R with spatial object sizes ever increaseing in the number of cells. 
# I anticipate having to lift this over to python (yay integer size limits). 
# As a result I tried to write this in such a way that most things can be easily switched between pandas/numpy in python and R as well as Anndata and Seurat.

tile_size_col_lookup <- setNames(list(c()), paste0('tile_', tile_sizes[1])) # initialize named list with empty vector for quick reference of which columns go with which tile sizes
obj_size_col_lookup <- setNames(list(c()), paste0('tile_', tile_sizes[1]))
gc()

tile_time_start <- Sys.time()
print(tile_time_start)
for (tile_size in tile_sizes) {
    tile_size_str <- as.character(tile_size)
    
    print(paste0("Testing tile size: ",tile_size_str))
    
    # out_dir <- paste0(opt$output, "/", opt$sample,"/")
    out_dir <- paste0(opt$output, "/", opt$sample,"/", as.character(tile_size),"_micron_tile_size/")
    dir.create(out_dir, showWarnings = F, recursive = T)
    # dir.create(paste0(out_dir,"/",opt$sample,"/"))
    x_tile_upper <- ceiling((obj_bbox["x", "max"] - obj_bbox["x", "min"])/tile_size)
    y_tile_upper <- ceiling((obj_bbox["y", "max"] - obj_bbox["y", "min"])/tile_size)
    
    # don't reset the coords_df at the start of the loop.
    if (tile_size == tile_sizes[1]) {
        coords_df <- as.data.frame(obj[[query_fov]]@boundaries$centroids@coords) 
        coords_df$barcode <- as.vector(obj[[query_fov]]@boundaries$centroids@cells)
    }
    
    tile_size_str <- as.character(tile_size)
    tile_str <- paste0('tile_', tile_size_str)
    
    original_tile_str <- paste0('original_tile_', tile_size_str)
    
    x_tile_coord_str <- paste0('x_tile_',tile_size_str,'_coord')
    y_tile_coord_str <- paste0('y_tile_',tile_size_str,'_coord')
    
    num_cell_original_tile_str <- paste0('num_cell_original_tile_', tile_size_str)
    num_cell_tile_str <- paste0('num_cell_tile_', tile_size_str)
    
    tile_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(tile_str, original_tile_str, x_tile_coord_str, y_tile_coord_str, num_cell_original_tile_str, num_cell_tile_str)
    print(tile_size_col_lookup)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(tile_str, original_tile_str, x_tile_coord_str, y_tile_coord_str, num_cell_original_tile_str, num_cell_tile_str)
    
    coords_df[, tile_str] <- NA #this is me trying to group tiles together to ensure a min number of cells per tile
    coords_df[, original_tile_str] <- NA # this is if we don't enforce a min number of cells per tile.
    coords_df[, x_tile_coord_str] <- NA
    coords_df[, y_tile_coord_str] <- NA
    coords_df[, num_cell_original_tile_str] <- NA
    coords_df[, num_cell_tile_str] <- NA
    # note that the way I am currently doing this uses a flexible tiling approach
    # It is flexible in that it is intended to target a minimum number of cells to bin together for calculating the variant frequencies.
    # As a result of this approach though, if there is a window with very few tumor cells it is possible that the data will be too sparse to properly assign a clone
    current_tile = 1
    current_cells = c()
    initial_tile = 1
    for (x_tile in 1:x_tile_upper) {
        # get the tile x coordinates
        if (x_tile == 1) {
            x_tile_min = obj_bbox["x", "min"]
            x_tile_max = x_tile_min + tile_size
        } else if (x_tile == x_tile_max) {
            # handle edge case for upper bound here
            x_tile_min = x_tile_max
            x_tile_max = x_tile_min + tile_size + 1 
            # if there is a cell where the coordinate is exactly equal to the tile box give +1 micron to ensure it is included in a tile
        } else {
            x_tile_min = x_tile_max
            x_tile_max = x_tile_min + tile_size
        }
        for (y_tile in 1:y_tile_upper) {
            # get the tile y coordinates
            if (y_tile == 1) {
                y_tile_min = obj_bbox["y", "min"]
                y_tile_max = y_tile_min + tile_size
            } else if (y_tile == y_tile_max) {
                # handle edge case for upper bound here
                y_tile_min = y_tile_max
                y_tile_max = y_tile_min + tile_size + 1 
                # if there is a cell where the coordinate is exactly equal to the tile box give +1 micron to ensure it is included in a tile
            } else {
                y_tile_min = y_tile_max
                y_tile_max = y_tile_min + tile_size
            }
            # get all of the cell barcodes 
            cells_in_tile <- coords_df$barcode[(coords_df$x >= x_tile_min) & (coords_df$x < x_tile_max) & (coords_df$y >= y_tile_min) & (coords_df$y < y_tile_max)]
            cells_in_tile_boolean_mask <- coords_df$barcode %in% cells_in_tile
            if (length(cells_in_tile) > 0) {
                coords_df[(cells_in_tile_boolean_mask), original_tile_str] <- initial_tile
                initial_tile = initial_tile + 1
                coords_df[(cells_in_tile_boolean_mask), x_tile_coord_str] <- x_tile
                coords_df[(cells_in_tile_boolean_mask), y_tile_coord_str] <- y_tile
                coords_df[(cells_in_tile_boolean_mask), num_cell_original_tile_str] <- length(cells_in_tile)
            }
            # The below commented line shows that some of the initial cells missed are in space adjacent to the section.
            # for (cell in cells_in_tile) { if (cell %in% barcodes_without_tile) {print(paste0("missing cell: x=",x_tile," y=",y_tile," cells in tile: ",cells_in_tile))}}
            current_cells <- unique(c(current_cells, cells_in_tile))
            current_cells_boolean_mask <- coords_df$barcode %in% current_cells
            if (length(current_cells) > min_num_cells) {
                # if there are more than 30 cells present in the tile then assign all of the cells the same label. # so the min num should be 30 (excluding the first tile potentially)
                # This ensures there are no tiles that are evaulated by just a single cell (done becuase the data is sparse)
                coords_df[(current_cells_boolean_mask), tile_str] <- current_tile
                coords_df[(current_cells_boolean_mask), num_cell_tile_str] <- length(current_cells)
                current_tile = current_tile + 1
                current_cells <- c()
                current_cells_boolean_mask <- NULL
            } else {
                # check if y-tile is the max. If it is then give the cells in the current tile the same tile number as the prior tile. 
                # This is to ensure that tiles are not split across the tissue. 
                if (y_tile == y_tile_upper) {
                    if (current_tile == 1) {
                        # in this situation it would be possible to have a tile with less than the minimum number of cells.
                        # This would occur if the first tile overlapped a few thin piece of the tissue with less than the min number of cells before reaching the edge of the section
                        # In this situation cells in the thin piece(s) would be the first tile and the next x values would start a new tile.
                        # This is allowed because if the piece of tissue has a concave edge then it might otherwise be possible to have dis-jointed
                        # tiles. As it is the current tile merging solution can already allow for that but this is to try to help reduce it.
                        coords_df[(current_cells_boolean_mask), tile_str] <- current_tile
                        coords_df[(current_cells_boolean_mask), num_cell_tile_str] <- length(current_cells)
                        current_tile = current_tile + 1
                        current_cells <- c()
                        current_cells_boolean_mask <- NULL
                    } else {
                        previous_tile_barcodes <- coords_df$barcode[(coords_df$tile == (current_tile - 1))]
                        num_previous_tile <- length(previous_tile_barcodes)
                        # this new check of the number of cells in the previous tile is intended to prevent the creation of tiles with more than 3x the min number of cells
                        # this could happen especially at the corners of the tissue if there were large regions with fewer cells where entire strips of tiles might then be combined.
                        # The problem is that it can now result in some regions with fewer than the target number of cells.
                        # the solution will be to loop through all of the tiles at the end of the loop and implement a new check where the tiles are re-numbered if there are some present that are less than the minimum number.
                        # this fix should ignore the first tile to avoid tiles combining pieces of tissue that are not directly adjacent.
                        if (num_previous_tile <= 2 * min_num_cells) {
                            # this could result in tile sizes up to 90 I think  
                            coords_df[current_cells_boolean_mask, tile_str] <- current_tile - 1
                            coords_df[(coords_df$barcode %in% coords_df$barcode[coords_df$tile == (current_tile - 1)]), num_cell_tile_str] <- length(coords_df$barcode[coords_df$tile == (current_tile - 1)])
                            current_cells <- c()
                            current_cells_boolean_mask <- NULL
                        } else {
                            coords_df[current_cells_boolean_mask, tile_str] <- current_tile
                            coords_df[(coords_df$barcode %in% coords_df$barcode[coords_df$tile == (current_tile - 1)]), num_cell_tile_str] <- length(current_cells)
                            current_tile = current_tile + 1
                            current_cells <- c()
                            current_cells_boolean_mask <- NULL
                        }
                    }
                    # only need to do this check on the y-axis since it is the internal loop. If the y and x loops were switched then check the x-axis instead
                }
            }
        }
    }
    # warning that the above implementation can reuslt in some tiles being skipped as it adjust the current_tile.
    # we fix this below by re-numbering all of the tiles while ensuring that none are below the min number.
    initial_tile_str <- paste0('initial_tile_', tile_size_str)
    tile_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(tile_size_col_lookup[[paste0('tile_', tile_size_str)]], initial_tile_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(obj_size_col_lookup[[paste0('tile_', tile_size_str)]], initial_tile_str)
    
    coords_df[, initial_tile_str] <- coords_df[, original_tile_str]
    
    barcodes_without_tile = coords_df$barcode[is.na(coords_df[, tile_str])]
    print(paste0("Number of cells missed in current tiling approach: ", length(barcodes_without_tile)))
    
    print(head(coords_df))
    num_cells_in_tile_table <- as.data.frame(table(coords_df[, tile_str]))
    # drop the first tile since that one can have fewer than the min_number_of cells by design
    # num_cells_in_tile_table <- num_cells_in_tile_table[ num_cells_in_tile_table$Var1 != 1, ] # Not anymore.
    
    #### testing (remove below when done)
    print("Histogram table of number of cells in each tile: ")
    print(table(num_cells_in_tile_table$Freq))
    #   1   2   3   4   5   6   7   8  10  11  12  13  14  15  16  17  19  20  22  23 
    #   3   3   4   1   2   2   1   2   3   1   2   2   3   3   2   5   1   3   1   3 
    #  24  25  27  28  30  31  32  33  34  35  36  37  38  39  40  41  42  43  44  45 
    #   4   2   1   1   2  62  49  52  55  58  70  45  52  54  51  51  61  55  45  65 
    #  46  47  48  49  50  51  52  53  54  55  56  57  58  59  60  61  62  63  64  65 
    #  49  58  64  63  50  60  52  62  64  48  61  39  44  43  36  41  43  41  37  38 
    #  66  67  68  69  70  71  72  73  74  75  76  77  78  79  80  81  82  83  84  85 
    #  36  34  43  21  24  26  16  25  20  12  18  21  15  18  22  19  18  19  13  17 
    #  86  87  88  89  90  91  92  93  94  95  96  97  98  99 100 101 102 103 104 105 
    #   8  14  11  13   9   7   8   7   8   8  13   8   3   9   8   3   8  10   6   2 
    # 106 107 108 109 110 112 113 114 115 116 118 119 120 121 123 124 125 126 127 130 
    #   7   4   2   1   2   3   1   3   5   3   1   1   2   1   3   3   3   2   1   1 
    # 131 132 133 136 141 
    #   1   1   1   2   1 
    # tile_size = 10
    #  1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16 
    # 18   21   26   15   25   32   22   32   16   30   28   15   20   28   20   26 
    # 17   18   19   20   21   22   23   24   25   26   27   28   29   30   31   32 
    # 33   24   30   26   24   26   21   15   11   27   25   26   20   21 3711  427 
    # 33   54 
    # 31    1
    
    rownames(coords_df) = coords_df$barcode
    coords_df$barcode <- NULL # don't overwrite the barcode column if it is present in the object metadata.
    obj$barcode <- rownames(obj@meta.data)
    
    obj <- AddMetaData(object = obj, metadata = coords_df)
    # the above adds the following columns to the object meta.data structure
    # obj$tile  <- NULL
    # obj$x <- NULL
    # obj$y <- NULL
    # obj$original_tile <- NULL
    # obj$initial_tile <- NULL
    # obj$x_tile_coord <- NULL
    # obj$y_tile_coord <- NULL
    # obj$num_cell_original_tile <- NULL
    # obj$num_cell_tile <- NULL
    # obj$largest_tile <- NULL
    # obj$smallest_tile <- NULL
    
    # because the above implementation can result in re-combining and skipping tiles we need to use the factor level to get the value of the largest tile.
    Largest_tile_factor_level <- as.numeric(num_cells_in_tile_table$Var1[num_cells_in_tile_table$Freq == max(num_cells_in_tile_table$Freq)])
    Largest_tile <- as.numeric(levels(num_cells_in_tile_table$Var1)[Largest_tile_factor_level])
    # tile is 2061 and num cells is 141 when testing tile size 100 on HT260C1
    Smallest_tile_factor_level <- as.numeric(num_cells_in_tile_table$Var1[num_cells_in_tile_table$Freq == min(num_cells_in_tile_table$Freq)])
    Smallest_tile <- as.numeric(levels(num_cells_in_tile_table$Var1)[Smallest_tile_factor_level])
    # tiles are 1261 1863 2507 and num cells is 1 when testing tile size 100 on HT260C1
    # there can be multiple smallest and largest tiles if several tiles have the same number of cells.
    largest_tile_str <- paste0('largest_tile_', tile_size_str)
    smallest_tile_str <- paste0('smallest_tile_', tile_size_str)
    # tile_size_col_lookup[[paste0('tile_', tile_size)]] <- c(tile_size_col_lookup[[paste0('tile_', tile_size)]], largest_tile_str, smallest_tile_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(obj_size_col_lookup[[paste0('tile_', tile_size_str)]], largest_tile_str, smallest_tile_str)
    
    obj@meta.data[, largest_tile_str] <- "smaller"
    obj@meta.data[(obj@meta.data[, tile_str] %in% Largest_tile), largest_tile_str] <- paste0("Largest_tile_", tile_size_str)
    
    obj@meta.data[, smallest_tile_str] <- "larger"
    obj@meta.data[(obj@meta.data[, tile_str] %in% Smallest_tile), smallest_tile_str] <- paste0("Smallest_tile_", tile_size_str)
    
    DefaultAssay(obj) <- default_assay
    Idents(obj) <- "seurat_clusters"
    DefaultFOV(obj, assay=default_assay) <- query_fov
    DefaultBoundary(obj[[query_fov]]) <- default_boundary
    if (opt$image_qc_plots > 3) {
        pdf(paste0(out_dir, "/", sample, "_largest_smallest_tiles_", tile_size_str, "_pre_adjustment.pdf"), useDingbats = F,height=6, width = 8)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=smallest_tile_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=largest_tile_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        dev.off()
    } else {
        print(paste0(smallest_tile_str," table summary:"))
        print(table(obj@meta.data[ , smallest_tile_str]))
        print(paste0(largest_tile_str, " table summary:"))
        print(table(obj@meta.data[ , largest_tile_str]))
    }
    
    coords_df$barcode <- rownames(coords_df)
    rownames(coords_df) <- 1:length(coords_df$x)
    #### testing (remove above when done)
    
    
    coords_df[, original_tile_str] <- coords_df[, tile_str]
    num_cells_in_og_tile_table <- as.data.frame(table(coords_df[, original_tile_str]))
    # drop the first tile since that one can have fewer than the min_number_of cells by design
    # num_cells_in_og_tile_table <- num_cells_in_og_tile_table[ num_cells_in_og_tile_table$Var1 != 1, ]
    # decided against doing that and to just accept the consequences.
    
    # TBH I'm not sure all of this is necessary and I think some edge cases are handled repeatedly 
    # but I have a concussion right now and it is hard enough to keep track of everything as it has taken me multiple days to write this because of the concussion.
    # As it stands the below does what I need to to do so I'm going to leave it.
    iteration = 1
    new_tile_str <- paste0('new_tile_',tile_size_str)
    
    tile_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(tile_size_col_lookup[[paste0('tile_', tile_size_str)]], new_tile_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(obj_size_col_lookup[[paste0('tile_', tile_size_str)]], new_tile_str)
    
    if (any(num_cells_in_og_tile_table$Freq < min_num_cells)) {
        while (any(num_cells_in_og_tile_table$Freq < min_num_cells)) {
            coords_df[, new_tile_str] <- NA
            tiles <- sort(unique(coords_df[, original_tile_str])) # original tile is a tmp column intended to be used for reassignment mapping.
            num_original_tiles <- length(tiles)
            current_tile = 1
            previous_strip_reassigned = F
            print(paste0("while loop iteration: ", iteration))
            for (i in 1:num_original_tiles) {
                tile <- tiles[i]
                # check if the number of cells in the tile is greater than the min number of cells. If so then assign current tile and increment.
                original_tile_boolean_mask <- coords_df[, original_tile_str] == tile
                current_cells <- unique(coords_df$barcode[original_tile_boolean_mask])
                num_current_cells <- length(current_cells)
                if (num_current_cells > min_num_cells) {
                    coords_df[original_tile_boolean_mask, new_tile_str] <- current_tile
                    current_tile = current_tile + 1
                    # the first and last tiles are special cases
                } else if (i == 1) {
                    print("updated first tile")
                    # we combine the first tile with the next one if it has less than the min number of cells.
                    coords_df[(coords_df$barcode %in% current_cells), original_tile_str] <- tiles[i + 1]
                } else if (i == num_original_tiles) { 
                    print("updated last tile")
                    # we combine the last tile with the prior one if it has less than the min number of cells.
                    coords_df[(original_tile_boolean_mask), new_tile_str] <- current_tile - 1
                } else {
                    # find the x_tile coordinate of the current tile. 
                    # take the max here in case there the tile takes up a strip of y_tile coordinates for all values of x across the tissue. 
                    # This will make it more likely to compare the cell counts between the prior and next tiles rather than just preferentially assigning to the prior tile.
                    # This only really becomes an issue at very small tile sizes (<20 microns) or with tissue that is mostly acellular.
                    current_x_tile <- max(unique(coords_df[(original_tile_boolean_mask), x_tile_coord_str]))
                    # this returns an empty integer when we update a tile to the next tile or previously change a tile to even earlier one because then suddenly a tile that should be there may not be.
                    # need to find the prior tile if it has not been updated. If it has been updated then return the next lowest tile number.
                    j = i
                    prior_x_tile = c()
                    prior_is_current = F
                    while ( (j > 0) & (length(prior_x_tile) == 0) ) {
                        prior_x_tile <- unique(coords_df[(coords_df[, original_tile_str] == tiles[(j - 1)]), x_tile_coord_str])
                        j = j - 1
                    }
                    if (length(prior_x_tile) == 0) {
                        prior_x_tile <- current_x_tile
                        prior_is_current = T
                        print("setting prior as current")
                    }
                    # take the max here instead of in the loop in case the prior_x_tile does not exist 
                    prior_x_tile <- max(prior_x_tile)
                    # the next_x_tile should never be a problem because the i == num_original_tiles comparison above specially handles the last tile.
                    next_x_tile <- min(unique(coords_df[(coords_df$original_tile == tiles[(i + 1)]), x_tile_coord_str]))
                    # Check if the previous and following tile have the same x_tile coordinate.
                    # If they do then check which has the most cells
                    original_tile_boolean_mask <- coords_df[, original_tile_str] == tile
                    if (current_x_tile == prior_x_tile & current_x_tile == next_x_tile) {
                        # to be honest I don't think this part of the if block will ever be the case with how the prior block is set up 
                        # but I'm including it here in case I missed thinking of an edge case
                        if (prior_is_current == T) {
                            prior_cell_num <- num_current_cells
                        } else {
                            prior_cell_num <- length(unique(coords_df[(coords_df[, original_tile_str] == tiles[i - 1]), 'barcode']))
                        }
                        next_cells <- length(unique(coords_df[(coords_df[, original_tile_str] == tiles[i + 1]), 'barcode']))
                        if (prior_cell_num <= next_cells) {
                            # this can only occur if you have 3 tiles in a row where the middle tile is less than the min number of cells which shouldn't happen
                            if (current_tile > 1) {
                                coords_df[original_tile_boolean_mask, new_tile_str] <- current_tile - 1
                            } else {
                                # this handles the edge case where the first tile is combined with the second tile above,
                                # but the current_tile still = 1 in which case if we do current_tile-1 then it could be 0 which would break things.
                                coords_df[original_tile_boolean_mask, new_tile_str] <- current_tile 
                            }
                        } else {
                            # assign the cells off the current tile to the next tile
                            coords_df[(coords_df$barcode %in% current_cells), original_tile_str] <- tiles[i + 1]
                        }
                        # Check if the previous or following tile have the same x_tile coordinate.
                        # If it is the same then assign those cells to the tile (prior or later) (should be prior) that have the same x_tile (this should avoid splitting tiles across the tissue)
                    } else if (current_x_tile == prior_x_tile) {
                        if (current_tile > 1) {
                            coords_df[original_tile_boolean_mask, new_tile_str] <- current_tile - 1
                        } else {
                            coords_df[original_tile_boolean_mask, new_tile_str] <- current_tile
                        }
                    } else if (current_x_tile == next_x_tile) {
                        # easiest way to do this is to re-assign the cells to the next tile and not touch the tile count. 
                        # They will then get picked up by the length(current_cells) > min_num_cells check above
                        # This way we don't increment the current_tile value and don't have to deal with skipping tile numbers.
                        coords_df[(coords_df$barcode %in% current_cells), original_tile_str] <- tiles[i + 1]
                    } else {
                        # If the x_tile is different from both the prior and the later then there is a strip of the tissue that has few cells.
                        # in this case we will combine it with the next tile until there is enough cells to reach the minimum number
                        # don't need to account for the first tile because that will be handled by the edge case above i == 1
                        # don't need to account for the last tile because that will be handled by the edge case above i == num_original_tiles
                        coords_df[(coords_df$barcode %in% current_cells), original_tile_str] <- tiles[i + 1]
                    }
                }
            }
            coords_df[, original_tile_str] <- coords_df[, new_tile_str]
            num_cells_in_og_tile_table <- as.data.frame(table(coords_df[, original_tile_str]))
            iteration = iteration + 1
        }
    } else {
        coords_df[, new_tile_str] <- coords_df[, tile_str]
    }
    coords_df[, tile_str] <- coords_df[, new_tile_str]
    coords_df[, new_tile_str] <- NULL
    coords_df[, original_tile_str] <- NULL
    barcodes_without_tile = coords_df[is.na(coords_df[, tile_str]), 'barcode']
    # if this is not zero then something has gone wrong and I need to figure out what.
    print(paste0("Number of cells missed in current corrected tiling approach: ", length(barcodes_without_tile)))
    
    # if there are cells that were missed in the tiling approach you can view them using the below
    highlight_missed_str <- paste0('highlight_missed_', tile_size_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(obj_size_col_lookup[[paste0('tile_', tile_size_str)]], highlight_missed_str)
    
    obj@meta.data[, highlight_missed_str] <- paste0("tiled_", tile_size_str)
    obj@meta.data[obj$barcode %in% barcodes_without_tile, highlight_missed_str] <- "missing"
    if (opt$image_qc_plots > 3) {
        pdf(paste0(out_dir,"/",sample,"_highlight_missed_",tile_size_str,".pdf"), useDingbats = F,height=5, width = 7)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=highlight_missed_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        dev.off()
    } else {
        print(paste0(highlight_missed_str, " table summary:"))
        print(table(obj@meta.data[, highlight_missed_str]))
    }
    
    tiles <- sort(unique(coords_df[, tile_str]))
    for (tile in tiles) {
        tile_boolean_mask <- c(coords_df[, tile_str] == tile)
        coords_df[tile_boolean_mask, num_cell_tile_str] <- length(coords_df[tile_boolean_mask, 'barcode'])
    }
    
    if (opt$tile_qc_tables > 2) {
        write.table(coords_df, paste0(out_dir,"/",opt$sample,"_cell_coordinate_df_tile_",tile_size_str,"micron.tsv"), sep="\t", quote=F)
    }
    
    num_cells_in_tile_table <- as.data.frame(table(coords_df[, tile_str]))
    print("Histogram table of number of cells in each tile: ")
    print(table(num_cells_in_tile_table$Freq))
    #  31  32  33  34  35  36  37  38  39  40  41  42  43  44  45  46  47  48  49  50 
    #  57  45  47  49  56  67  46  52  56  51  50  63  55  43  64  50  62  62  62  53 
    #  51  52  53  54  55  56  57  58  59  60  61  62  63  64  65  66  67  68  69  70 
    #  60  51  64  62  50  62  40  44  42  38  42  45  41  40  36  35  35  43  23  24 
    #  71  72  73  74  75  76  77  78  79  80  81  82  83  84  85  86  87  88  89  90 
    #  28  17  25  21  12  18  21  15  19  23  19  19  19  13  18   8  13  10  13  10 
    #  91  92  93  94  95  96  97  98  99 100 101 102 103 104 105 106 107 108 109 110 
    #   7   8   7   7   8  14   8   4   9   8   3   8  10   6   2   7   4   2   1   2 
    # 112 113 114 115 116 117 118 119 120 121 123 124 125 126 127 130 131 132 133 136 
    #   3   1   3   5   3   1   1   1   2   1   3   3   3   2   1   1   1   1   1   2 
    # 141 
    #   1
    # tile_size = 10
    #   31   32   33   34   35   36   37   38   39   40   41   42   43   44   45   46 
    # 3148  398   44   21   10   19   29   19   27   15   24   27   20   19   28   17 
    #   47   48   49   50   51   52   53   54   55   56   57   58   59   60   61   62 
    #   22   31   25   29   21   23   23   21   13   13   22   24   21   19   20    1 
    #   66   67   71 
    #    1    1    1
    #### testing (remove below when done)
    rownames(coords_df) = coords_df$barcode
    coords_df$barcode <- NULL
    flattened_cols <- unlist(tile_size_col_lookup, recursive=TRUE)
    obj_meta_cols <- colnames(obj@meta.data)
    for (colname in flattened_cols) {
        if (colname %in% obj_meta_cols) {
            obj@meta.data[, colname] <- NULL
        }
    }
    obj <- AddMetaData(object = obj, metadata = coords_df)
    
    # now reset the coords_df$barcode field in preparation for th next loop.
    coords_df$barcode <- rownames(coords_df)
    rownames(coords_df) <- 1:1:length(coords_df$x)
    
    # because the above implementation can result in re-combining and skipping tiles we need to use the factor level to get the value of the largest tile.
    Largest_tile_factor_level <- as.numeric(num_cells_in_tile_table$Var1[num_cells_in_tile_table$Freq == max(num_cells_in_tile_table$Freq)])
    Largest_tile <- as.numeric(levels(num_cells_in_tile_table$Var1)[Largest_tile_factor_level])
    
    Smallest_tile_factor_level <- as.numeric(num_cells_in_tile_table$Var1[num_cells_in_tile_table$Freq == min(num_cells_in_tile_table$Freq)])
    Smallest_tile <- as.numeric(levels(num_cells_in_tile_table$Var1)[Smallest_tile_factor_level])
    
    
    obj@meta.data[, largest_tile_str] <- "smaller"
    obj@meta.data[(obj@meta.data[, tile_str] %in% Largest_tile), largest_tile_str] <- paste0("largest_tile_", tile_size_str)
    
    obj@meta.data[, smallest_tile_str] <- "larger"
    obj@meta.data[(obj@meta.data[, tile_str] %in% Smallest_tile), smallest_tile_str] <- paste0("smallest_tile_", tile_size_str)
    
    if (opt$image_qc_plots > 3) {
        pdf(paste0(out_dir,"/",sample,"_largest_smallest_tile_",tile_size_str,"_post_adjustment.pdf"), useDingbats = F,height=6, width = 8)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by = smallest_tile_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by = largest_tile_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        dev.off()
    } else {
        print(paste0(smallest_tile_str, " table summary:"))
        print(table(obj@meta.data[, smallest_tile_str]))
        print(paste0(largest_tile_str, " table summary:"))
        print(table(obj@meta.data[, largest_tile_str]))
    }
    
    #### testing (remove above when done)
    
    
    # The below lines are to check that there are not any cells that were missed by the current tiling approach
    
    # write.table(coords_df, paste0(out_dir,"/",opt$sample,"/",opt$sample,"_coord_tile_df.tsv"), sep="\t", quote=F)
    # Now add the tiles to the seurat object meta data
    # coords_df = read.table(paste0(out_dir,"/",opt$sample,"/",opt$sample,"_coord_tile_df.tsv"),sep='\t',header=T)
    
    # rownames(coords_df) = coords_df$barcode
    # coords_df$barcode <- NULL
    # obj$barcode <- rownames(obj@meta.data)
    # # obj$tile  <- NULL
    # # obj$highlight <- NULL
    # # obj$x <- NULL
    # # obj$y <- NULL
    # # obj$original_tile <- NULL
    # # obj$x_tile_coord <- NULL
    # # obj$y_tile_coord <- NULL
    # # obj$num_cell_original_tile <- NULL
    # # obj$num_cell_tile <- NULL
    # obj <- AddMetaData(object = obj, metadata = coords_df)
    
    # DefaultAssay(obj) <- "Xenium" # this needs to be done before you crop or the crop will not be associated with the correct assay and you can't plot variant probes
    # Idents(obj) <- "cell_type"
    # DefaultFOV(obj, assay='Xenium') <- 'fov.with.snvs'
    # DefaultBoundary(obj[["fov.with.snvs"]]) <- "segmentation"
    if (opt$image_qc_plots > 3) {
        print("Plotting tiles")
        pdf(paste0(out_dir,"/",sample,"_tiles_",tile_size_str,".pdf"), useDingbats = F,height=6, width = 8)
        # print(rasterize(ImageDimPlot(obj, fov = "fov.with.snvs", group.by="cell_type", border.color = NA, axes = TRUE) + 
        #                     theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
        #                     coord_fixed(ratio=1), layers="Polygon", dpi=600))
        # print(rasterize(ImageFeaturePlot(obj, fov = "fov.with.snvs", features = "KRAS", border.color= NA, axes = TRUE) + 
        #                     scale_fill_continuous(low="red3", high="blue3", 
        #                                           guide="colorbar", na.value="white") + 
        #                     theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
        #                     coord_fixed(ratio=1) , layers="Polygon", dpi=1200))
        # if the tiles missed any of the cells then the tile column will have NA values present
        # when trying to plot an image feature plot or an image dim plot with the default boundary as "segmentation"
        # this will result in a bunch of broken polygons that will make the image look like it has been corrupted to some extent
        suppressWarnings(print(rasterize(ImageFeaturePlot(obj, fov = query_fov, features = tile_str, border.color= NA, axes = TRUE) + 
                                             scale_fill_continuous(type="viridis", 
                                                                   na.value="white") + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1) , layers="Polygon", dpi=1200))) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        suppressWarnings(print(rasterize(ImageFeaturePlot(obj, fov = query_fov, features = initial_tile_str, border.color= NA, axes = TRUE) + 
                                             scale_fill_continuous(type="viridis", 
                                                                   na.value="white") + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1) , layers="Polygon", dpi=1200)))
        dev.off()
    } else {
        print(paste0(tile_str, " table summary:"))
        print(table(obj@meta.data[, smallest_tile_str]))
        print(paste0(initial_tile_str, " table summary:"))
        print(table(obj@meta.data[, initial_tile_str]))
    }
    
    # get the reference/tumor tiles
    obj@meta.data[input_cancer_cell_boolean_mask, tile_str]
    tiles_with_tumor_cells <- sort(unique(obj@meta.data[input_cancer_cell_boolean_mask, tile_str]))
    all_tiles <- sort(unique(obj@meta.data[, tile_str]))
    tiles_with_only_normal <- sort(unique(obj@meta.data[(!(input_cancer_cell_boolean_mask)), tile_str]))
    
    # make a df of all the tiles 
    # add the counts of each variant in tumor and variant in normal and reference in tumor and reference in normal  allele as columns
    # try just plotting 
    # we don't need to preserve the tile_df in mem between iterations because it is the cells that we ultimately care about comparing 
    # and we are preserving the tile assignments in the coord_df and the obj_meta.data
    # (we will save the tile_df to storage in case we need to reference it later) 
    number_of_tiles <- length(all_tiles)
    tile_df <- data.frame(tile = all_tiles,
                          tile_transcriptional_only_classification = rep("cancer_cell_absent", number_of_tiles),
                          total.number.cancer.cells.in.tile = rep(NA, number_of_tiles),
                          total.number.normal.cells.in.tile = rep(NA, number_of_tiles),
                          row.names = c(1:number_of_tiles))
    
    tile_df$tile_transcriptional_only_classification[ tile_df$tile %in% tiles_with_tumor_cells ] <- "neoplastic_cell_present"
    
    # input list of only subclonal variants and reference 
    # variant_alleles <- c("TPD52L1-p-A21---ALT-T","LDHB-p-Q307---ALT-T","APC-p-S1298Ffs--3-ALT-T")
    # reference_alleles <- c("TPD52L1-p-A21---WT","LDHB-p-Q307---WT","APC-p-S1298Ffs--3-WT")
    print("Evaluating which tiles are significantly enriched for which variant")
    number_of_variants = length(variant_alleles) # redefined above.
    for (i in 1:number_of_variants) {
        variant_key <- variant_alleles[i]
        reference_key <- reference_alleles[i]
        print(variant_key)
        print(reference_key)
        
        alt_tmp <- as.data.frame(counts_df[ ,variant_key], row.names=rownames(counts_df))
        wt_tmp <- as.data.frame(counts_df[ ,reference_key], row.names=rownames(counts_df))
        
        var_assay_count_meta_col <- paste0(variant_key, "_", assay, "_count")
        ref_assay_count_meta_col <- paste0(reference_key, "_", assay, "_count")
        
        obj <- AddMetaData(object = obj, metadata = alt_tmp, col.name = var_assay_count_meta_col)
        obj <- AddMetaData(object = obj, metadata = wt_tmp, col.name = ref_assay_count_meta_col)
        
        # get probe counts for all normal cells in the sample for use in proportion testing 
        variant_probes_cancer_sample <- sum(obj@meta.data[(obj_cancer_cell_mask), var_assay_count_meta_col])
        reference_probes_cancer_sample <- sum(obj@meta.data[(obj_cancer_cell_mask),ref_assay_count_meta_col])
        variant_probes_normal_sample <- sum(obj@meta.data[(obj_normal_cell_mask), var_assay_count_meta_col])
        reference_probes_normal_sample <- sum(obj@meta.data[(obj_normal_cell_mask), ref_assay_count_meta_col])
        
        print(head(variant_probes_cancer_sample))
        print(head(reference_probes_cancer_sample))
        print(head(variant_probes_normal_sample))
        print(head(reference_probes_normal_sample))
        
        # necessary count columns to the tile_df
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Number.of.variant.probes.in.cancer.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Number.of.reference.probes.in.cancer.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Number.of.variant.probes.in.non.cancer.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Number.of.reference.probes.in.non.cancer.cells")
        colnames(tile_df) <- tile_colnames
        
        # add the necessary proportion columns to the tile_df
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.of.reference.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.of.reference.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")
        colnames(tile_df) <- tile_colnames
        
        # add the necessary columns for proportion test results
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.test.p.value")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_bonferroni.corrected.prop.test.pval")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.test.95CI.low")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Proportion.test.95CI.high")
        colnames(tile_df) <- tile_colnames
        
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_fisher.oddsratio")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_fisher.oddsratio.95CI.low")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_fisher.oddsratio.95CI.high")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_Chi.square.p.value")
        colnames(tile_df) <- tile_colnames
        new_column <- rep(NA, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_bonferroni.corrected.chisq.test.pval")
        colnames(tile_df) <- tile_colnames
        
        new_column <- rep(normal_mode, number_of_tiles)
        tile_df <- cbind(tile_df, new_column)
        tile_colnames <- colnames(tile_df)
        tile_colnames[length(tile_colnames)] <- paste0(variant_key, "_normal_comparison_mode")
        colnames(tile_df) <- tile_colnames
        
        # loop over all of the tiles
        for (tile in all_tiles) {
            # add the number of cancer/normal cells in the tile
            obj_tile_mask <- c(obj@meta.data[, tile_str] == tile)
            tile_df_tile_mask <- tile_df$tile == tile
            tile_df$total.number.cancer.cells.in.tile[tile_df_tile_mask] = length(obj@meta.data$barcode[(obj_tile_mask) & (obj_cancer_cell_mask)])
            tile_df$total.number.normal.cells.in.tile[tile_df_tile_mask] = length(obj@meta.data$barcode[(obj_tile_mask) & (obj_normal_cell_mask)])
            
            # get the probe counts for each type of cell in each tile
            variant_probes_cancer_tile <- sum(obj@meta.data[(obj_cancer_cell_mask) & 
                                                                (obj_tile_mask), 
                                                            var_assay_count_meta_col])
            reference_probes_cancer_tile <- sum(obj@meta.data[(obj_cancer_cell_mask) & 
                                                                  (obj_tile_mask), 
                                                              ref_assay_count_meta_col])
            if (normal_mode == 'sample') {
                variant_probes_normal_tile <- sum(obj@meta.data[(obj_normal_cell_mask) & 
                                                                    (obj_tile_mask), 
                                                                var_assay_count_meta_col])
                reference_probes_normal_tile <- sum(obj@meta.data[(obj_normal_cell_mask) & 
                                                                      (obj_tile_mask), 
                                                                  ref_assay_count_meta_col])
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.variant.probes.in.non.cancer.cells")] <- variant_probes_normal_sample
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.reference.probes.in.non.cancer.cells")] <- reference_probes_normal_sample
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")] <- variant_probes_normal_sample / (variant_probes_normal_sample + reference_probes_normal_sample)
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.reference.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")] <- reference_probes_normal_sample / (variant_probes_normal_sample + reference_probes_normal_sample)
            } else if (normal_mode == 'tile') {
                variant_probes_normal_tile <- sum(obj@meta.data[(obj_normal_cell_mask) & 
                                                                    (obj_tile_mask), 
                                                                var_assay_count_meta_col])
                reference_probes_normal_tile <- sum(obj@meta.data[(obj_normal_cell_mask) & 
                                                                      (obj_tile_mask), 
                                                                  ref_assay_count_meta_col])
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.variant.probes.in.non.cancer.cells")] <- variant_probes_normal_tile
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.reference.probes.in.non.cancer.cells")] <- reference_probes_normal_tile
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")] <- variant_probes_normal_tile / (variant_probes_normal_tile + reference_probes_normal_tile)
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.reference.allele.probes.out.of.total.number.of.variant.site.probes.in.normal.cells")] <- reference_probes_normal_tile / (variant_probes_normal_tile + reference_probes_normal_tile)
            }
            # add the probe counts to the tile_df
            tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.variant.probes.in.cancer.cells")] <- variant_probes_cancer_tile
            tile_df[tile_df_tile_mask, paste0(variant_key,"_Number.of.reference.probes.in.cancer.cells")] <- reference_probes_cancer_tile
            # add the proportion to the tile_df
            tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")] <- variant_probes_cancer_tile / (variant_probes_cancer_tile + reference_probes_cancer_tile)
            tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.of.reference.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")] <- reference_probes_cancer_tile / (variant_probes_cancer_tile + reference_probes_cancer_tile)
            # calculate proportion test of cancer alt tile vs normal alt sample
            # setting up contingency table as data
            #           ALT     WT
            # Cancer    
            # Normal
            # Input for proportion test
            # x is (alt_cancer_tile, alt_normal_sample)
            # n is (all_probes_cancer_tile, all_probes_normal_sample)
            data <- data.frame( ALT = c(0,0), # Cancer_cell, Normal_Cell
                                WT = c(0,0), # Cancer_cell, Normal_Cell
                                row.names = c("Cancer_cell", "Normal_cell"))
            data["Cancer_cell","ALT"] <- variant_probes_cancer_tile
            data["Cancer_cell","WT"] <- reference_probes_cancer_tile
            if (normal_mode == 'sample') {
                data["Normal_cell","ALT"] <- variant_probes_normal_sample
                data["Normal_cell","WT"] <- reference_probes_normal_sample
            } else if (normal_mode == 'tile') {
                data["Normal_cell","ALT"] <- variant_probes_normal_tile
                data["Normal_cell","WT"] <- reference_probes_normal_tile
            }
            # print("tile:")
            # print(tile)
            # print("data:")
            # print(data)
            if ((sum(data["Normal_cell",]) !=0) & (sum(data["Cancer_cell",]) !=0)) {
                # chi square test
                variant_chisq_test <- chisq.test(data, simulate.p.value=TRUE, correct=FALSE)
                x <- data[,'ALT']
                n <- rowSums(data)
                # proportion test
                variant_prop_test <- prop.test(x, n , alternative = "greater", correct = FALSE) 
                # append proportion test results to tile_df
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.test.p.value")] <- variant_prop_test$p.value
                tile_df[tile_df_tile_mask, paste0(variant_key,"_bonferroni.corrected.prop.test.pval")] <- p.adjust(variant_prop_test$p.value, method = "bonferroni", n = correction_number_of_variants)
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.test.95CI.low")] <- variant_prop_test$conf.int[1]
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Proportion.test.95CI.high")] <- variant_prop_test$conf.int[2]
                tile_df[tile_df_tile_mask, paste0(variant_key,"_Chi.square.p.value")] <- variant_chisq_test$p.value
                tile_df[tile_df_tile_mask, paste0(variant_key,"_bonferroni.corrected.chisq.test.pval")] <- p.adjust(variant_chisq_test$p.value, method = "bonferroni", n = correction_number_of_variants)
                if ((sum(data[,'WT']) != 0) & sum(data[,'ALT'] != 0)) {
                    # Fisher odds ratio
                    oddsratio.out = oddsratio(as.matrix(data), method = "fisher")
                    tile_df[tile_df_tile_mask, paste0(variant_key,"_fisher.oddsratio")] <- oddsratio.out$Odds_ratio
                    tile_df[tile_df_tile_mask, paste0(variant_key,"_fisher.oddsratio.95CI.low")] <- oddsratio.out$CI_low
                    tile_df[tile_df_tile_mask, paste0(variant_key,"_fisher.oddsratio.95CI.high")] <- oddsratio.out$CI_high    
                }
            }
        }
    }
    # try plotting proportion of clone 1 variant on x-axis and proportion of clone 2 variant on y-axis
    #tile_df <- read.table(paste0(out_dir, "/", opt$sample, "/", opt$sample, "_tile_probe_specificity_table.csv"), sep=",",header=T)
    # tile_df_colnames <- colnames(tile_df)
    # gsub("-", "_",tile_df_colnames)
    # colnames(tile_df) <- tile_df_colnames
    # variant_1_key <- "TPD52L1-p-A21---ALT-T"
    # variant_2_key <- "LDHB-p-Q307---ALT-T"
    
    tile_df$is_significant <- "not_significant"
    # var_1 <- "TPD52L1_p.A21="
    # var_2 <- "LDHB_p.Q307="
    # var_3 <- "APC_p.S1298Ffs*3"
    # APC.p.S1298Ffs..3.ALT.T
    # APC.p.S1298Ffs..3.ALT.T_bonferroni.corrected.prop.test.pval
    print("per tile significance labeling")
    for (tile in all_tiles) {
        sig_label <- "not_significant"
        #print(tile)
        for (i in 1:number_of_variants) {
            var_allele <- variant_alleles[i]
            #print("var_allele")
            #print(var_allele)
            gvar_allele <- gsub("-", ".", var_allele)
            ref_allele = reference_alleles[i]
            #print("gvar_allele")
            #print(gvar_allele)
            #print(paste0(gvar_allele,"_bonferroni.corrected.prop.test.pval"))
            
            #print(head(tile_df))
            if (!(is.na(tile_df[(tile_df$tile == tile), paste0(var_allele,"_bonferroni.corrected.prop.test.pval")]))) {
                var_p <- tile_df[(tile_df$tile == tile), paste0(var_allele,"_bonferroni.corrected.prop.test.pval")]
                if (var_p <= 0.05) {
                    if (sig_label == "not_significant"){
                        sig_label = "significant"
                    }
                    sig_label <- paste0(sig_label,"_",var_allele)
                }
            }
        }
        tile_df$is_significant[tile_df$tile == tile] <- sig_label
    }
    print("plotting variant frequency comparison")
    if (opt$image_qc_plots > 2) {
        if (number_of_variants > 1) {
            pdf(paste0(out_dir, "/", opt$sample, "_tile_",tile_size_str,"_probe_proportion_scatterplot.pdf"), useDingbats = F, height = 5, width = 8)
            for (i in 1:number_of_variants) {
                var_allele_1 = variant_alleles[i]
                gvar_allele_1 <- gsub("-",".", var_allele_1)
                x_name = paste0(var_allele_1,"_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")
                for (j in 1:number_of_variants) {
                    var_allele_2 = variant_alleles[j]
                    gvar_allele_2 <- gsub("-",".", var_allele_2)
                    y_name = paste0(var_allele_2,"_Proportion.of.variant.allele.probes.out.of.total.number.of.variant.site.probes.in.cancer.cells")
                    p1 <- ggplot(tile_df, aes(x = .data[[x_name]],
                                              y = .data[[y_name]],
                                              color = is_significant)) +
                        geom_point() +
                        theme_classic() +
                        theme(#axis.text.x = element_blank(),# axis.text.x = element_text(color = "black", angle = 90, vjust = 0.5, hjust=1),
                            #axis.text.y = element_blank(), #axis.text.y = element_text(color = "black", size = 12),
                            axis.line.x = element_line(color="black", linewidth = 0.5),
                            axis.line.y = element_line(color="black", linewidth = 0.5),
                            axis.title = element_text(size=12),
                            axis.ticks = element_line(color = "black"),
                            panel.grid.major = element_blank(),
                            panel.grid.minor = element_blank(),
                            panel.background = element_blank(),
                            panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                            aspect.ratio=1,
                            plot.title=element_text(size=18, hjust=0.5, face="bold", colour="black", vjust=1)) + #color = "black", size = 12),
                        labs( x = paste0("Proportion ",gvar_allele_1),
                              y = paste0("Proportion ",gvar_allele_2),
                              title = paste0("Proportion of variant probes in cancer cells by ",tile_size_str," micron tile"))
                    print(p1)
                    
                }
            }
            dev.off()
        }
    }
    print("Transferring significance labeling from tiles to cells")
    # check if tiles are significantly different and assign based on that
    tile_df$tile_probe_only_clone_classification <- "Normal"
    tile_df$tile_probe_only_clone_classification[ tile_df$tile_transcriptional_only_classification == "neoplastic_cell_present" ] <- "Neoplastic_cell_present"
    sig_labels <- unique(tile_df$is_significant)
    sig_labels <- sig_labels[ !(sig_labels == "not_significant") ]
    tile_class_labels <- c("Normal", "Neoplastic_cell_present")
    
    for (sig_label in sig_labels) {
        parsed_sig_label = str_sub(sig_label, 13, nchar(sig_label)) # start and stop are inclusive here. First 12 characters are "significant_"
        tile_class <- paste0(parsed_sig_label,"_neoplastic_region")
        tile_df$tile_probe_only_clone_classification[tile_df$is_significant == sig_label] <- tile_class
        tile_class_labels <- c(tile_class_labels, tile_class)
    }
    
    tile_probe_only_clone_classification_str <- paste0("tile_probe_only_clone_classification_", tile_size_str)
    probe_only_clone_classification_str <- paste0("probe_only_clone_classification_", tile_size_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(obj_size_col_lookup[[paste0('tile_', tile_size_str)]], tile_probe_only_clone_classification_str, probe_only_clone_classification_str)
    
    obj@meta.data[, tile_probe_only_clone_classification_str] <- "Normal"
    for (tile in all_tiles) {
        obj@meta.data[(obj@meta.data[, tile_str] == tile), tile_probe_only_clone_classification_str] <- tile_df$tile_probe_only_clone_classification[tile_df$tile == tile]
    }
    
    obj@meta.data[, probe_only_clone_classification_str] <- "Normal"
    for (tile_class in tile_class_labels) {
        if (tile_class != "Normal") {
            obj@meta.data[(obj@meta.data[, tile_probe_only_clone_classification_str] == tile_class) & (input_cancer_cell_boolean_mask), probe_only_clone_classification_str] <- tile_class
        }
    }
    
    # for (tile in all_tiles) {
    #     clone_label <- tile_df$tile_probe_only_clone_classification[tile_df$tile == tile]
    #     if (grepl("clone_2", clone_label)) {
    #         obj$probe_only_clone_classification[obj$tile == tile & obj$cell_type %in% tumor_cell_labels] <- "Clone_2"
    #     }
    # }
    if (opt$image_qc_plots > 2) {
        print("the rights of the many shall not fall to the PLOTS of few")
        pdf(paste0(out_dir, "/", opt$sample, "_tiles_", tile_size_str, "_probe_only_classification.pdf"), useDingbats = F,height=6, width = 8)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by="cell_type", border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        # if the tiles missed any of the cells then the tile column will have NA values present
        # when trying to plot an image feature plot or an image dim plot with the default boundary as "segmentation"
        # this will result in a bunch of broken polygons that will make the image look like it has been corrupted to some extent. Learned from experience.
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by="neoplasm_normal_unknown", border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        suppressWarnings(print(rasterize(ImageFeaturePlot(obj, fov = query_fov, features = tile_str, border.color= NA, axes = TRUE) + 
                                             scale_fill_continuous(type="viridis", 
                                                                   na.value="white") + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1) , layers="Polygon", dpi=1200))) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=tile_probe_only_clone_classification_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=probe_only_clone_classification_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        dev.off()
    } else if (opt$image_qc_plots > 1) {
        print("the rights of the many shall not fall to the PLOTS of few")
        pdf(paste0(out_dir, "/", opt$sample, "_tiles_", tile_size_str, "_probe_only_classification.pdf"), useDingbats = F,height=6, width = 8)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by="cell_type", border.color = NA, axes = TRUE) +
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        # if the tiles missed any of the cells then the tile column will have NA values present
        # when trying to plot an image feature plot or an image dim plot with the default boundary as "segmentation"
        # this will result in a bunch of broken polygons that will make the image look like it has been corrupted to some extent. Learned from experience.
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by="neoplasm_normal_unknown", border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=probe_only_clone_classification_str, border.color = NA, axes = TRUE) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=600)))
        dev.off()
        print(paste0("neoplasm_normal_unknown", " table summary:"))
        print(table(obj@meta.data[, "neoplasm_normal_unknown"]))
        print(paste0(tile_str, " table summary:"))
        print(table(obj@meta.data[, tile_str]))
        print(paste0(tile_probe_only_clone_classification_str, " table summary:"))
        print(table(obj@meta.data[, tile_probe_only_clone_classification_str]))
        print(paste0(probe_only_clone_classification_str, " table summary:"))
        print(table(obj@meta.data[, probe_only_clone_classification_str]))
    }
    
    obj$original_xenium_barcode <- rownames(obj@meta.data) # doing this again in case the object doesn't already have it present. since it lets you inspect the results in Xenium explorer.
    print(paste0("Writing output tables for tile size: ", tile_size_str))
    if (opt$tile_qc_tables > 1) {
        write.table(tile_df, paste0(out_dir, "/", opt$sample, "_tile_",tile_size_str,"_probe_specificity_table.csv"), quote=F, sep=',', row.names = F)
    }
    if (opt$tile_qc_tables > 0) {
        tmp_df <- obj@meta.data[, c("original_xenium_barcode", tile_probe_only_clone_classification_str, probe_only_clone_classification_str) ]
        tile_classification_tsv = paste0(out_dir,"/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.tsv")
        tile_classification_csv = paste0(out_dir,"/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.csv")
        write.table(tmp_df, tile_classification_tsv, sep="\t", row.names = F, quote=F)
        write.table(tmp_df, tile_classification_csv, sep=",", row.names = F, quote=F)
        if (file.exists(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.tsv.gz"))) {
            # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
            file.remove(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.tsv.gz"))
        }
        if (file.exists(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.csv.gz"))) {
            # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
            file.remove(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.csv.gz"))
        }
        if(suppressWarnings(require('R.utils', quietly = TRUE))) {
            suppressWarnings(R.utils::gzip(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.tsv")))
            suppressWarnings(R.utils::gzip(paste0(out_dir, "/", opt$sample, "_probe_tile_classification_",tile_size_str,"micron.csv")))
        }
    }
}
out_dir <- paste0(opt$output, "/", opt$sample,"/")
# save.image(file=paste0(out_dir, "/", opt$sample, '_SMITE_tiling_session.RData'))
probe_cell_assignment_cols <- c()
probe_cell_assignment_cols <- paste0("probe_only_clone_classification_", as.character(tile_sizes))
probe_cell_assignment_cols_vb <- paste0("probe_only_clone_classification_", as.character(tile_sizes),'_var_binary')
tile_cell_assignment_cols <- paste0("tile_probe_only_clone_classification_", as.character(tile_sizes))
tile_cell_assignment_cols_vb <- paste0("tile_probe_only_clone_classification_", as.character(tile_sizes),'_var_binary')
var_frequency_df <- obj@meta.data[, c("barcode", probe_cell_assignment_cols, tile_cell_assignment_cols)]
for (i in 1:number_of_variants) {
    var_allele <- variant_alleles[i]
    gvar_allele <- gsub("-",".", var_allele)
    var_frequency_df[, probe_cell_assignment_cols_vb] <- 0
    for (j in 1:length(tile_sizes)) {
        pca_col <- probe_cell_assignment_cols[j]
        pcavb_col <- probe_cell_assignment_cols_vb[j]
        var_frequency_df[, pcavb_col] <- as.numeric(grepl(var_allele, var_frequency_df[, pca_col]))
        tca_col <- tile_cell_assignment_cols[j]
        tcavb_col <- tile_cell_assignment_cols_vb[j]
        var_frequency_df[, tcavb_col] <- as.numeric(grepl(var_allele, var_frequency_df[, tca_col]))
    }
    cancer_mut_tile_freq <- paste0("mutant_tile_frequency_", var_allele)
    var_mut_tile_freq_col <- paste0('all_cells_', cancer_mut_tile_freq) 
    normal_mut_tile_freq <- paste0('normal_cell_', cancer_mut_tile_freq)
    var_frequency_df[, cancer_mut_tile_freq] <- rowSums(var_frequency_df[, probe_cell_assignment_cols_vb])
    var_frequency_df[, var_mut_tile_freq_col] <- rowSums(var_frequency_df[, tile_cell_assignment_cols_vb])
    var_frequency_df[, normal_mut_tile_freq] <- rowSums(var_frequency_df[, tile_cell_assignment_cols_vb])
    var_frequency_df[obj_cancer_cell_mask, normal_mut_tile_freq] <- 0
    tmp_df <- var_frequency_df[, c('barcode', cancer_mut_tile_freq)]
    rownames(tmp_df) <- tmp_df[, "barcode"]
    tmp_df[, "barcode"] <- NULL
    obj <- AddMetaData(obj, metadata=tmp_df, col.name = cancer_mut_tile_freq)
    tmp_df <- var_frequency_df[, c('barcode', var_mut_tile_freq_col)]
    rownames(tmp_df) <- tmp_df[, "barcode"]
    tmp_df[, "barcode"] <- NULL
    obj <- AddMetaData(obj, metadata=tmp_df, col.name = var_mut_tile_freq_col)
    tmp_df <- var_frequency_df[, c('barcode', normal_mut_tile_freq)]
    rownames(tmp_df) <- tmp_df[, "barcode"]
    tmp_df[, "barcode"] <- NULL
    obj <- AddMetaData(obj, metadata=tmp_df, col.name = normal_mut_tile_freq)
    # obj@meta.data[, var_mut_tile_freq_col] <- 0
    # obj@meta.data[, normal_mut_tile_freq] <- 0
    # obj@meta.data[obj_cancer_cell_mask, var_mut_tile_freq_col] <- obj@meta.data[obj_cancer_cell_mask, var_mut_tile_freq_col]
    # obj@meta.data[obj_normal_cell_mask, normal_mut_tile_freq] <- obj@meta.data[obj_normal_cell_mask, var_mut_tile_freq_col]
}

if (opt$image_qc_plots > 0) {
    pdf(paste0(out_dir, "/", opt$sample,"_",var_allele,"_mutant_tile_frequency_imagedimplot.pdf"), useDingbats = F, height = 7, width = 8)
    for (var_allele in variant_alleles) {
        cancer_mut_tile_freq <- paste0("mutant_tile_frequency_", var_allele)
        var_mut_tile_freq_col <- paste0('all_cells_', cancer_mut_tile_freq) 
        normal_mut_tile_freq <- paste0('normal_cell_', cancer_mut_tile_freq)
        p1 <- rasterize(ImageFeaturePlot(obj, fov = query_fov, features = var_mut_tile_freq_col, border.color= NA, axes = TRUE) + 
                            scale_fill_continuous(type="viridis", 
                                                  na.value="grey30") + 
                            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                            coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        print(p1)
        p2 <- rasterize(ImageFeaturePlot(obj, fov = query_fov, features = cancer_mut_tile_freq, border.color= NA, axes = TRUE) + 
                            scale_fill_continuous(type="viridis", 
                                                  na.value="grey30") + 
                            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                            coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        print(p2)
        p3 <- rasterize(ImageFeaturePlot(obj, fov = query_fov, features = normal_mut_tile_freq, border.color= NA, axes = TRUE) + 
                            scale_fill_continuous(type="viridis", 
                                                  na.value="grey30") + 
                            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                            coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        print(p3)
    }
    dev.off()
}

tile_time_stop <- Sys.time()
print(tile_time_stop)

# The current next step for region calling relies on this output file. Always write this output file.
write.table(obj@meta.data, paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv"), quote=F, sep=",")

# for testing purposes
# meta.data <- read.table(paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv.gz"), sep=",", header=T)
# obj@meta.data <- meta.data
if (file.exists(paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv.gz"))) {
    file.remove(paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv.gz")) # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
}
if(suppressWarnings(require('R.utils', quietly = TRUE))) {
    suppressWarnings(R.utils::gzip(paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv")))
}

print("FINISHED!")
sink()
