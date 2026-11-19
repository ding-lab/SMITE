#!/usr/bin/env Rscript
# By : Austin Southard-Smith
# This script is the last step of the SMITE workflow. It does 2 things:
# 1) Call mutant regions based on the results of step 2 tiling.
# 2) Bin mutant regions together into clone regions based on bootstrapping of region co-occurrence under a binomial distribution. This part can be improved a lot as if there are two clones that have a high degree of mixing but low variant detection it alone is insufficient to separate them.
# This code is a mess. It works, but I am sorry for how un-optimized it is.
# I hope to have time to work on this in the future to get around to optimizing and fixing some stuff
# README:
# * If you plan to edit any of this code I strongly recommend uncommenting the lines that save a .RData file. When the code breaks you can manually re-load the run in an interactive session and step through stuff from the checkpoint in order to pick up where stuff crashed for troubleshooting purposes.
library(Seurat) # working with Seurat objects
library(tidyverse) # helpful stuff
library(ggplot2) 
library(optparse) # args
library(ggrastr) # used for rastering
# library(ggpubr) # 
library(future)
library(future.apply)
library(progressr)
library(scCustomize) # used for varibow colors
library(ggtext) # needed for theme(plot.title = element_textbox_simple())
library(ggh4x) # needed for force_panelsizes()
library(scales) # needed for color pallete selection for models plotted.
library(sp) # used for cell-cell distance calc
library(kde1d) # used for discrete KDE evaluation
library(R.utils) # gzip output metadata file.
# library(MASS) # used by fitdistrplus 
# library(survival) # used by fitdistrplus
# library(multimode) # used by multimode::sizer, multimode::locmodes, multimode::modetree
installed_packages <- utils::installed.packages()
fit_plot <- FALSE
if ("fitdistrplus" %in% unname(installed_packages[,1])) {
    library(fitdistrplus) # used for gaussian (normal) distribution fitting QC plot
    fit_plot <- TRUE
}
source("/diskmnt/Users2/austins2/tools/xenium_snvs/bw_mode_elbow_point.R") # for finding the elbow point of curve.
source("/diskmnt/Users2/austins2/tools/subset_obj_seurat.R") # correctly handles fov when subsetting in early versions of Seurat 5.
plan(sequential)
options(show.error.locations = TRUE)
options(keep.source = TRUE)
options(keep.source.pkgs = TRUE)
options(progressr.enable = TRUE) # make sure progress bar shows up in non-interactive sessions like when using Rscript. https://github.com/futureverse/progressr/issues/170
# options(progressr.delay_stdout = FALSE) # added because of https://github.com/futureverse/progressr/issues/170 but sometimes results in the "Error: ‘inherits(stdout_file, "connection")’ is not TRUE" # proposed fix is https://github.com/HenrikBengtsson/Wishlist-for-R/issues/81 # this might be fixed in newer versions of R but I'm trying to keep all of my analysis done on the same version.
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
# alternative is to skip the spline estimation 
options(expressions=500000) # this is aggressive but can help to mitigate if you get an error like: "Error: C stack usage  7973716 is too close to the limit"
start_time <- Sys.time()

option_list = list(
    make_option(c("-i", "--input"),
                type="character",
                default=NULL, 
                help="path to input rds objects",
                metavar="character"),
    make_option(c("-m", "--tile_meta_data"),
                type="character",
                default='', 
                help="path to the meta.data table that is saved as output by the SMITE_region_tiling.R script. Its location is saved to `/path/to/tiling/folder/output/[sample_ID]/[sample_ID]_meta.data_variant_iterative_tiles.csv.gz`",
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
    make_option(c("-f", "--fov"),
                type="character",
                default="fov.with.snvs",
                help="Specify the name of an image (seurat fov) in the object that contains the centroids (x,y) for all of the cells in the object. If this also contains cell segmentation polygon masks then those will also be used for plotting.",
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
                help="Comma separated list of Variant probes to include from the list of variants to evaluate for variant region labeling. Whitelist probes must be present in the xenium.with.snvs assay in order to be evaluated. Any probe provided here will be evaluated across the entire section regardless of the sample level calls that are also provided. If a probe is provide to both the whitelist and the blacklist options then the probe will still be evaluated.",
                metavar="character"),
    make_option(c("-p", "--proportion_tests"),
                type="character",
                default="",
                help="previously run sample level proportion test results containing variants to interrogate for spatial clustering",
                metavar="character"),
    make_option(c("--image_qc_plots"),
                action="store_true",
                type="logical",
                default=FALSE,
                help="This flag controls whether or not the script generates plotting spatial QC which are not generated. Using `--image_qc_plots` drastically slows down run time.\nThe default is FALSE (meaning image qc plots are not generated). Example usage: `--image_qc_plots`",
                metavar="logical"),
    make_option(c("--no_plots"),
                action="store_true",
                type="logical",
                default=FALSE,
                help="If this flag is specified. No plots will be generated.",
                metavar="logical"),
    make_option(c("--bootstrap_trials"),
                type="integer",
                default=1000,
                help="How many iterations are used for bootstrap calculations of the thresholds for cutoffs.",
                metavar="integer"),
    make_option(c("--noise_floor"),
                type='character',
                default='-1',
                help="When a value less than 0 is specified the mutant tile noise floor is automatically determined based on the frequency of normal cells occuring in mutant tiles. Use this argument to specify the default minimum number of times that a cell must occur in a mutant tile for it to be considered to be part of the variant region. Provide the value as a quoted integer or as a quoted fraction. If a fraction is supplied then that fraction multiplied by the number of tiles sizes evaluated in the prior script will be the noise threshold. During emprical testing a value between 3/20 and 1/4 the total number of tile sizes evaluated was found to perform best depending on the variant and sample. Default is -1 (noise threshold determined automatically). Example1: Rscript script.R --noise_floor '14'    Example2: Rscript script.R --noise_floor '3/20' ",
                metavar="character"),
    make_option(c("--normal_bootstrap_iterations"),
                type='integer',
                default=1000,
                help="Specifies the number of times that the normal cell mutant tile calls are bootstrapped during noise floor calculation. Default is 1000. Example: --normal_bootstrap_iterations 1000. (realistically this value normally stabilizes after about 100 iterations).",
                metavar="integer"),
    make_option(c("--neo_subsample_number"),
                type='integer',
                default=-1,
                help="Determines if and how neoplastic cells are subsampled during bootstrapping. When a value less than or equal to 0 is specified, the neoplastic cells are not subsampled during bootstrapping. If a value greater than 1 is provided then the neoplastic cells are subsampled to the nearest whole number during bootstrapping. If a value between 0 and 1 (decimal) is specified then that proportion of the total neoplastic cells in the sample are used during neoplastic cell mutant tile bootstrapping. Neoplastic cell minimum that is at least 10x the number of tile sizes is enforced to ensure appropriate kernel density estimations. Default is number equivalent to all cell in the object.",
                metavar="integer"),
    make_option(c("--normal_subsample_number"),
                type='integer',
                default=-1,
                help="Determines if and how normal cells are subsampled during bootstrapping. When a value less than or equal to 0 is specified, the normal cells are not subsampled during bootstrapping. If a value greater than 1 is provided then the normal cells are subsampled to the nearest whole number during bootstrapping. If a value between 0 and 1 (decimal) is specified then that proportion of the total normal cells in the sample are used during normal cell mutant tile bootstrapping. Normal cell minimum that is at least 10x the number of tile sizes is enforced to ensure appropriate kernel density estimations. Default is -1.",
                metavar="integer"),
    make_option(c("--normal_bandwidth_elbow_selection_method"),
                type='character',
                default='kneedle',
                help="Determines the method used for identifying the elbow of the bandwidth-mode elbow plot. Options are: 'max', 'kneedle', 'spline_curve', and 'SJ'. Default is 'kneedle'. Example: 'Rscript script.R --normal_bandwidth_elbow_selection_method kneedle'. 'kneedle' uses the bandwidth as selected using the kneedle approximation method from the bandwidth-mode plot. 'SJ' uses the Sheather and Jones estimated bw as implemented by kde1d. 'spline' fits a modified spline to the data and then take the second order maximum curvature as the elbow. 'max' uses both the SJ and kneedle approaches and takes the maximum. 'spline' is not included in the max calculation because it can sometimes result in C stack usage errors during spline calculation.",
                metavar="character"),
    make_option(c("--neoplastic_bandwidth_elbow_selection_method"),
                type='character',
                default='max',
                help="Determines the method used for identifying the elbow of the bandwidth-mode elbow plot. Options are: 'max', 'kneedle', 'empirical_curve', 'spline_curve', and 'SJ'. Default is 'max'. Example: 'Rscript script.R --neoplastic_bandwidth_elbow_selection_method kneedle'. 'kneedle' uses the bandwidth as selected using the kneedle approximation method from the bandwidth-mode plot. 'SJ' uses the Sheather and Jones estimated bw as implemented by kde1d. 'spline' fits a modified spline to the data and then take the second order maximum curvature as the elbow. 'max' uses both the SJ and kneedle approaches and takes the maximum. 'spline' is not included in the max calculation because it can sometimes result in C stack usage errors during spline calculation. Max is the strictest and generally performs well.",
                metavar="character"),
    make_option(c("--distance_threshold"),
                type='character',
                default='variant',
                help="Determines how distances are thresholded. Options are 'variant' or 'cancer'. Default is 'variant'. When the 'variant' option is specified the upper bound of the 95% confidence interval of the minimum, non-zero distance between just cancer cells with variant probes is used to as the maximum distance threshold. When the 'cancer' option is specified the upper bound of the 95% confidence interval of the minimum, non-zero distance between each cancer cell and the nearest cancer cell with a variant allele probe is used as the maximum distance threshold. 'variant' is better and intended for use with subclonal variants. 'cancer' is better for pan-clonal variants (variants spread evenly across cancer in the whole section).",
                metavar="character"),
    make_option(c("--minimum_variant_probes"),
                type='integer',
                default=5,
                help="This specifies the minimum number of probes required to be present inside of a varaint region for it to not be filtered out. It is used to filter out small sporadic/disparate variant regions that can occur due to noise from off-target binding. Default is 5. Value must be integer greater than or equal to 0. Example: Sometimes a variant region can be called as multiple disparate regions with only a single variant positive cell in each subregion. Increasing this parameter can be useful for filtering out these values.",
                metavar="integer"),
    make_option(c("--region_distance_filtration_method"),
                type='character',
                default='flexible',
                help="Determines which distance metric is used for identifying separate variant regions during variant region filtration. Options are: 'max', 'threshold', 'mean', and 'flexible'. Default is 'flexible'. 'max' uses the maximum of the observed minimum distances between variant positive cells. 'threshold' uses the same distance threshold that was used to call variant regions (selected via the '--distance_threshold' flag). 'flexible' uses the minimum of the 'max' and 'threshhold' options. 'mean' uses the mean of the observed minimum distances between variant positive cells ('mean' is not considered if 'flexible' is specified).",
                metavar="character"),
    make_option(c("--workers"),
                type='integer',
                default=-1,
                help="specified how many threads are used during bootstrapping. Default is -1. Value less than 0 means that the number of threads available on the system will be detected and used. This utilizes the Future package multisession implementation if the value is not equal to 1. If the value is equal to 1 then the future package sequential implementation is used and the bootstrapping is done single threaded.",
                metavar="integer"),
    make_option(c("--seed"),
                type='integer',
                default=1234,
                help="seed to use",
                metavar="integer")
    
)
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)
print(opt)
# opt$input = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/individual_objects/C3L-01287-11Us2_1/C3L-01287-11Us2_1_processed.rds"
# opt$output = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v8/v19_tiling/"
# opt$cell_types = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/compiled_cell_types/C3L-01287-11Us2_1_cell_types_v7.tsv"
# opt$proportion_tests = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_v6_subclone/C3L-01287-11Us2_1/C3L-01287-11Us2_1_probe_specificity_table.csv"
# opt$variant_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes_hyphens2.tsv"
# opt$reference_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes_hyphens2.tsv"
# opt$sample = "C3L-01287-11Us2_1"
# opt$tumor_cell_label = "cancer cell,cancer cell region 2"
# opt$unknown_cell_label = ""
# opt$blacklist_variants = "ATM-p-Q628fs-ALT-T,DNAH11-p-F1662fs-ALT--,LDHB-p-Q307---ALT-T,PIK3CA-p-E545K-ALT-A"
# opt$bootstrap_trials = 10000
# opt$noise_floor = '-1'
# opt$normal_bootstrap_iterations = 5000
# opt$neo_subsample_number = 100000
# opt$normal_subsample_number = 100000
# opt$normal_bandwidth_elbow_selection_method = 'kneedle'
# opt$neoplastic_bandwidth_elbow_selection_method = 'max'
# opt$distance_threshold = "variant"
# opt$image_qc_plots <- F

# opt$input = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/individual_objects/xr_v2_0/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_processed.rds"
# opt$output = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v8/v25_tiling/"
# opt$cell_types = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/compiled_cell_types/HT260C1-Th1K1L1U1_cell_types_v7.tsv"
# opt$proportion_tests = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/probe_specificity_test/new/removed_unknown_v6_subclone/HT260C1-Th1K1L1U1/HT260C1-Th1K1L1U1_probe_specificity_table.csv"
# opt$variant_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes_hyphens2.tsv"
# opt$reference_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes_hyphens2.tsv"
# opt$sample = "HT260C1-Th1K1L1U1"
# opt$tumor_cell_label = "Tumor_1,Tumor_2"
# opt$unknown_cell_label = "Necrosis?,LowCount"
# opt$blacklist_variants = "BRAF-p-V600E-ALT-T,IDH1-p-R132H-ALT-T,ASXL1-p-Q733---ALT-T,EEF1A1-p-D442H-ALT-G"
# opt$bootstrap_trials = 10
# opt$noise_floor = '-1'
# opt$normal_bootstrap_iterations = 10
# opt$neo_subsample_number = 100000
# opt$normal_subsample_number = 100000
# opt$normal_bandwidth_elbow_selection_method = 'kneedle'
# opt$neoplastic_bandwidth_elbow_selection_method = 'max'
# opt$distance_threshold = "variant"
# opt$image_qc_plots <- F
# opt$workers <- 24
# opt$region_distance_filtration_method <- 'flexible'
# opt$minimum_variant_probes <- 2
# print(opt)

# opt$input = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.2.1_5k_v8/SP044P1-A4-S1Fp1U1/SP044P1-A4-S1Fp1U1_processed.rds"
# opt$output = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/cell_types/manual_individual_cell_types_v8/v25_tiling/"
# opt$cell_types = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/merged_analysis/v5_freeze/integration/pre-cancer/cell_barcode_csv_files/SP044P1-A4-S1Fp1U1_PDAC_precancer_Xen_5K_DHYHMW_MutvWT_cell_type_int_v8.tsv"
# opt$proportion_tests = "/diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/snvs_project/merged_analysis/v5_freeze/integration/pre-cancer/probe_specificity_test/cell_type_int_v8/SP044P1-A4-S1Fp1U1/SP044P1-A4-S1Fp1U1_iterative_cell_type_int_v8_probe_specificity_table.csv"
# opt$variant_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_variant_allele_probes_hyphens.tsv"
# opt$reference_alleles = "/diskmnt/Users2/austins2/tools/xenium_snvs/Xenium_human_panel_5k_v1_DHYHMW_reference_allele_probes_hyphens.tsv"
# opt$sample = "SP044P1-A4-S1Fp1U1"
# opt$tumor_cell_label = 'LGD_IPMN,CHGA+LGD_IPMN,HGD_IPMN,CHGA+HGD_IPMN,PDAC'
# opt$unknown_cell_label = "LowCount"
# opt$blacklist_variants = 'BRAF-p-V600E-ALT-T,KRAS-p-G12V-ALT-A,PIK3CA-p-E545K-ALT-A'
# opt$bootstrap_trials = 10
# opt$noise_floor = '-1'
# opt$normal_bootstrap_iterations = 10
# opt$neo_subsample_number = 100000
# opt$normal_subsample_number = 100000
# opt$normal_bandwidth_elbow_selection_method = 'kneedle'
# opt$neoplastic_bandwidth_elbow_selection_method = 'max'
# opt$distance_threshold = "variant"
# opt$image_qc_plots <- F
# opt$workers <- 24
# opt$region_distance_filtration_method <- 'flexible'
# opt$minimum_variant_probes <- 2
# print(opt)

out_dir <- paste0(opt$output, "/", opt$sample, "/")
trial_dir <- format(Sys.time(), format = "%Y%m%d%H%M%S")
dir.create(paste0(out_dir, "/", trial_dir))
out_sink <- file(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_genotyping_call.txt"), open = "wt")
sink(file = out_sink, append = FALSE, type = c("output", "message"), split = TRUE)

tile_meta_found <- FALSE
if (opt$tile_meta_data != '') {
    tile_meta_path <- opt$tile_meta_data
    check_tile_meta_path <- file.exists(tile_meta_path)
    if (check_tile_meta_path) {
        tile_meta_found <- TRUE
    } else {
        print(paste0('[WARNING]: The file path specified with the `--tile_meta_data` flag does not exist. Checking if the required meta.data table `',opt$sample,'_meta.data_variant_iterative_tiles.csv.gz` is located in the sample run folder.'))
        tile_meta_path <- paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv.gz")
        check_tile_meta_path <- file.exists(tile_meta_path)
        if (check_tile_meta_path) {
            tile_meta_found <- TRUE
            print(paste0('[INFO]: Proceeding with requisite tile metadata file found at path: ', tile_meta_path))
        }
    }
} else {
    tile_meta_path <- paste0(out_dir, "/", opt$sample, "_meta.data_variant_iterative_tiles.csv.gz")
    check_tile_meta_path <- file.exists(tile_meta_path)
    if (check_tile_meta_path) {
        tile_meta_found <- TRUE
        print(paste0('[INFO]: Proceeding with requisite tile metadata file found at path: ', tile_meta_path))
    }
}
if (!(tile_meta_found)) {
    print('[ERROR]: The output from the initial SMITE tiling approach does not exist at the specified location specified with `--tile_meta_data` and is not located in the specified output folder. Check that the provided `[sample_ID]/[sample_ID]_meta.data_variant_iterative_tiles.csv.gz` exists at the specified location, the path provided when calling this script was correct, and that the file is readable. You might also need to specify the full file path name with the --tile_meta_data flag.')
    stop()
    quit(save="no")
    # if this doesn't work the script will crash. The SMITE tiling table result is a required input.
}

noise_error <- FALSE
tryCatch({
    noise_str <- opt$noise_floor
    fraction_check <- grepl("/", noise_str)
    if (!(fraction_check)) {
        noise_floor_num <- as.numeric(noise_str)
    } else {
        numerator_str <- unlist(strsplit(noise_str, "/"))[1]
        denominator_str <- unlist(strsplit(noise_str, "/"))[2]
        noise_floor_num <- as.numeric(numerator_str)/as.numeric(denominator_str)
    }
}, error = function(e) {
    cat(paste0("[ERROR]: Unable to parse provided noise floor string '",opt$noise_floor,"' to a number for thresholding. Proceeding with the default option of estimating the noise floor from the normal cells."))
    print(e)
    noise_error <- TRUE
})
if (noise_error) {
    noise_floor_num <- -1
}
if ((noise_floor_num%%1==0) & noise_floor_num > 1) {
    noise_floor_num <- ceiling(noise_floor_num)
    cat(paste0("[WARNING]: Provided noise floor string ('",opt$noise_floor,"') evaluated to a fraction whose value is greater than 1. Proceeding to use the ceiling of the provided value (",noise_floor_num,") as the mutant tile noise floor threshold."))
} 

# for notes on why these options are available see the comments below when bw_used is called in the script below.
if (opt$normal_bandwidth_elbow_selection_method == "SJ") {
    bw_used = 'SJ'
} else if (opt$normal_bandwidth_elbow_selection_method == "kneedle") {
    bw_used = 'kneedle'
} else if (opt$normal_bandwidth_elbow_selection_method == "spline_curve") {
    bw_used = 'spline'
} else if (opt$normal_bandwidth_elbow_selection_method == "max") {
    bw_used = 'max'
} else {
    print("--normal_bandwidth_elbow_selection_method options are 'max', kneedle', 'spline' and 'SJ'. Check that you spelled the argument correctly before running again.")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    bw_used = 'kneedle' # if the script still doesn't stop then just inform the user that you are falling back to use the max (default).
    print(paste0("[WARNING]: The value provided by --normal_bandwidth_elbow_selection_method ", opt$bandwidth_elbow_selection_method, " does not match one fo the three available options: 'max', kneedle', and 'SJ'. Using the default value 'kneedle'."))
}

if (opt$neoplastic_bandwidth_elbow_selection_method == "SJ") {
    neo_bw_used = 'SJ'
} else if (opt$neoplastic_bandwidth_elbow_selection_method == "kneedle") {
    neo_bw_used = 'kneedle'
} else if (opt$neoplastic_bandwidth_elbow_selection_method == "spline_curve") {
    neo_bw_used = 'spline'
} else if (opt$neoplastic_bandwidth_elbow_selection_method == "empirical_curve") {
    neo_bw_used = 'empirical'
} else if (opt$neoplastic_bandwidth_elbow_selection_method == "max") {
    neo_bw_used = 'max'
} else {
    print("--neoplastic_bandwidth_elbow_selection_method options are 'max', 'kneedle', 'empirical_curve, 'spline_curve', and 'SJ'. Check that you spelled the argument correctly before running again.")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    neo_bw_used = 'max' # if the script still doesn't stop then just inform the user that you are falling back to use the max (default).
    print(paste0("[WARNING]: The value provided by --neoplastic_bandwidth_elbow_selection_method ", opt$bandwidth_elbow_selection_method, " does not match one of the available options: 'max', 'kneedle', 'empirical_curve, 'spline_curve', and 'SJ'. Using the default value 'max'."))
}

if (opt$distance_threshold == 'variant') {
    distance_type = 'variant'
} else if (opt$distance_threshold == 'cancer') {
    distance_type = 'cancer'
} else {
    print("--distance_threshold options are 'variant', or 'cancer'. Check that you spelled the argument correctly before running again.")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    distance_type = 'variant' # if the script still doesn't stop then just inform the user that you are falling back to use the max (default).
    print(paste0("[WARNING]: The value provided by --distance_threshold ", opt$distance_threshold, " does not match one of the two available options: 'variant', or 'cancer'. Using the default value 'variant'."))
}
request_workers <- as.numeric(opt$workers)
ncores <- parallelly::availableCores()
print(paste0("Number of cores available: ", ncores))
if (request_workers <= 0) {
    ncores <- ncores - 1
    print("Requested all available cores for bootstrapping")
} else if ((request_workers > 0) & (request_workers < 1)) {
    ncores <- floor(ncores * request_workers) # floor ensures that there is always one unused core for system processes.
    print(paste0('Requested ',request_workers,'% of available cores for bootstrapping'))
} else if ((request_workers == 1)) {
    ncores <- 1
    print(paste0('Requested 1 core for bootstrapping.'))
} else if (request_workers > 1) {
    request_workers <- ceiling(request_workers) # make sure it is an integer.
    if (ncores < request_workers) {
        print('Requested number of cores (',request_workers,') exceeds number of cores available. Proceeding with number available.')
        ncores <- ncores - 1
    } else if (request_workers == ncores) {
        print('Requested number of cores (',request_workers,') equal to number of cores available')
        ncores <- ncores - 1
    } else {
        print(paste0("Requested number of cores for bootstrapping: ", request_workers))
        ncores <- request_workers
    }
}
print(paste0("Number of cores to use during bootstrapping: ", ncores, " (one excluded for other processes)"))
if (ncores == 1) {
    print(paste0("Bootstrapping will be single threaded and run sequentially"))
}

if ((typeof(opt$minimum_variant_probes) == 'integer') & (typeof(opt$minimum_variant_probes) == 'numeric')) {
    print("[ERROR]: value provided to --minimum_variant_probes is not an integer/numeric")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    min_var_probe <- 2 # in case that doesn't work use the default value as a fallback.
    print(paste0("[WARNING]: The value provided by --minimum_variant_probes ", opt$minimum_variant_probes, " is not a number greater than or equal to 0. Using the default value 2."))
} else {
    if (opt$minimum_variant_probes < 0) {
        print("[ERROR]: value provided to --minimum_variant_probes is not greater than or equal to 0")
        stop()
        quit(save="no") # in case the stop doesn't work try quit
        min_var_probe <- 2 # in case that doesn't work use the default value as a fallback.
        print(paste0("[WARNING]: The value provided by --minimum_variant_probes ", opt$minimum_variant_probes, " is not a number greater than or equal to 0. Using the default value 2."))
    } else {
        min_var_probe <- opt$minimum_variant_probes
    }
}

if (opt$region_distance_filtration_method == "flexible") {
    reg_dist_filt_method = 'flexible'
} else if (opt$region_distance_filtration_method == "max") {
    reg_dist_filt_method = 'max'
} else if (opt$region_distance_filtration_method == "threshold") {
    reg_dist_filt_method = 'threshold'
} else if (opt$region_distance_filtration_method == "mean") {
    reg_dist_filt_method = 'mean'
} else {
    print("--region_distance_filtration_method options are 'flexible', 'max', 'mean', and 'threshold'. Check that you spelled the argument correctly before running again.")
    stop()
    quit(save="no") # in case the stop doesn't work try quit
    reg_dist_filt_method = 'flexible' # if the script still doesn't stop then just inform the user that you are falling back to use the max (default).
    print(paste0("[WARNING]: The value provided by --region_distance_filtration_method ", opt$bandwidth_elbow_selection_method, " does not match one of the available options: 'flexible', 'max', 'mean' and 'threshold'. Using the default value 'flexible'."))
}

if (!(is.numeric(opt$seed))) {
    print("Seed provided is not an integer. Falling back to using the default seed: 1234")
    seed <- 1234
} else if (opt$seed %% 1 == 0) {
    print(paste0("Using the provided seed: ", opt$seed))
    seed <- opt$seed
} else {
    print("Seed provided is not an integer. Falling back to using the default seed: 1234")
    seed <- 1234
}

set.seed(seed)

print(paste0('start: ', start_time))
print("writing variant region identification output to:")
print(paste0(out_dir, "/", trial_dir))
n_bootstrap = opt$bootstrap_trials
print("Loading input object")
obj <- readRDS(opt$input)
obj@meta.data[,'barcode'] <- rownames(obj@meta.data) # this needs to be present. I already add it to my objects anyways but in case it is not there already make sure that it is.

cell_types <- read.table(opt$cell_types, header = T, sep = '\t')
sample <- opt$sample
dir.create(out_dir, showWarnings = F, recursive = T)
tumor_cell_labels <- opt$tumor_cell_label
tumor_cell_labels <- unlist(strsplit(tumor_cell_labels, ","))
unknown_labels <- opt$unknown_cell_label
unknown_labels <- unlist(strsplit(unknown_labels, ","))
setwd(out_dir)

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

g_var_alleles <- gsub("\\+",".", gsub("-",".", variant_alleles))
g_ref_alleles <- gsub("\\+",".", gsub("-",".", reference_alleles))

# re-load the metadata from the previous tiling script.
# do this first so that subsequent meta.data updates are not over-written.
print("Loading post-tiling metadata")
tile_meta.data <- read.table(tile_meta_path, sep=",", header=T)
tile_meta.data_cols <- colnames(tile_meta.data)
# include only necessary columns to increase speed of the AddMetaData call (safest way to do this).
# tile_probe_only_clone_classification_cols <- tile_meta.data_cols[grepl("tile_probe_only_clone_classification_", tile_meta.data_cols)]
classification_str_cols <- tile_meta.data_cols[grepl("probe_only_clone_classification_", tile_meta.data_cols)] # retains tile_probe_only_clone_classification_ and probe_only_clone_classification_
var_count_cols <- lapply(variant_alleles, function(var_) {
    g_var_ <- gsub("\\+",".", gsub("-",".", var_))
    var_col <- tile_meta.data_cols[grepl("_count", tile_meta.data_cols) & grepl(var_, tile_meta.data_cols)]
    g_var_col <- tile_meta.data_cols[grepl("_count", tile_meta.data_cols) & grepl(g_var_, tile_meta.data_cols)]
    c(var_col, g_var_col)
})
ref_count_cols <- lapply(reference_alleles, function(ref_) {
    g_ref_ <- gsub("\\+",".", gsub("-",".", ref_))
    ref_col <- tile_meta.data_cols[grepl("_count", tile_meta.data_cols) & grepl(ref_, tile_meta.data_cols)]
    g_ref_col <- tile_meta.data_cols[grepl("_count", tile_meta.data_cols) & grepl(g_ref_, tile_meta.data_cols)]
    c(ref_col, g_ref_col)
})
count_cols <- unique(c(unname(unlist(var_count_cols)), unname(unlist(ref_count_cols))))
tile_meta.data <- tile_meta.data[, c(count_cols, classification_str_cols)]
obj <- AddMetaData(object = obj, metadata = tile_meta.data)

# sink(file = out_sink, append = FALSE, type = "message", split = FALSE)

# while handling assay selection everything we will reduce the object size (assay removal/slimming) to only those absolutely needed for this script to run.
# Mostly this is done because Xenium 5K objects can be massive.
# DefaultAssay(obj) <- "Xenium"
retain_assays <- c('Xenium','RNA') # the RNA assay is not present in any Xenium objects created using my scripts. However I am including it here for when this code is shared with others as they may call their assay RNA.

assay_list <- Assays(obj)
retain_assays <- retain_assays[retain_assays %in% assay_list]
if (length(retain_assays) > 0) {
    default_assay <- retain_assays[1]
    DefaultAssay(obj) <- default_assay
} else {
    default_assay <- DefaultAssay(obj)
}
# removing the SCT assay for this analysis to shrink the memory footprint.
# if ('SCT' %in% assay_list) {
#     obj[['SCT']] <- NULL
#     assay_list <- assay_list[(!grepl("SCT", assay_list))]
# }
# gc()

assays_with_snv_probes <- c()
#print("variant_alleles[1,'V1']")
#print(variant_alleles[1,'V1'])
assay_feature_count_vec <- c()
for (assay in assay_list) {
    # DefaultAssay(obj) <- assay
    # feature_vector <- dimnames(obj)[1][[1]]
    feature_vector <- Features(obj[[assay]])
    #print("feature_vector")
    #print(feature_vector)
    if (variant_alleles[1] %in% feature_vector) {
        assays_with_snv_probes <- c(assays_with_snv_probes, assay)
        assay_feature_count_vec <- c(assay_feature_count_vec, length(feature_vector))
    }
}
print("assays with snv probes:")
print(assays_with_snv_probes) # "Xenium.with.snvs" for my data based on how objects are generated by my preprocessing scripts.

#get the Xenium snv probe assay

# assay = assays_with_snv_probes[1]
assay = assays_with_snv_probes[assay_feature_count_vec == min(assay_feature_count_vec)][1]
retain_assays <- c(retain_assays, assay, default_assay)

# reducing the memory footprint prior to running.
for (assay_check in assay_list) {
    if (!(assay_check %in% retain_assays)) {
        obj[[assay_check]] <- NULL
    }
}
gc()

# DefaultAssay(obj) <- "Xenium"
# xen_features <- Features(obj[["Xenium"]])
DefaultAssay(obj) <- assay
# do NOT do this. It can result in cells that are all zeros which are then also subset out of just this assay but not any others. This will break things. 
# snv_xen_features <- Features(obj)
# retain_snvs <- snv_xen_features[ (!(snv_xen_features %in% xen_features)) ]
# assay_to_sub <- obj[[assay]]
# # assay_to_sub <- subset(assay_to_sub, features = retain_snvs)
# obj[[assay]] <- assay_to_sub
# rm(assay_to_sub, retain_snvs, snv_xen_features, xen_features, feature_vector)
# gc()
print(obj)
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
for (var_ in variant_alleles) {
    var_assay_count_meta_col <- paste0(var_, "_", assay, "_count")
    if (!(var_assay_count_meta_col %in% colnames(obj@meta.data))) {
        alt_tmp <- data.frame(counts = counts_df[ ,var_], row.names=rownames(counts_df))
        obj <- AddMetaData(object = obj, metadata = alt_tmp, col.name = var_assay_count_meta_col)
    }
}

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
DefaultFOV(obj, assay=assay) <- query_fov
DefaultBoundary(obj[[query_fov]]) <- default_boundary
# get the dimensions of the fov
# save the dimensions her[e
# query_fov <- "fov.with.snvs"
obj_bbox <- as.data.frame(obj[[query_fov]]@boundaries$centroids@bbox)
print(obj_bbox)
#         min      max
# x 11.692659 7843.498
# y  9.405839 7820.156
# get the max number of tiles in the x and y directions give a specific tile size

# add the cell type labels to the object metadata and subset to the non-unknown cells. Do this after slimming down the assays in the object as it is faster.
colnames(cell_types) <- c("barcode","cell_type")
rownames(cell_types) <- cell_types$barcode
cell_types$barcode <- NULL
obj <- AddMetaData(object = obj, metadata = cell_types, col.name = "cell_type")
#print("removing the following cell types before calculation:")
#print(unknown_labels)
cell_type_vector <- unique(cell_types$cell_type)
retain_cell_types <- cell_type_vector[(!(cell_type_vector %in% unknown_labels))]
# which Seuratobject version are we working with?
newer_seurat_object <- utils::packageVersion('SeuratObject') >= '5.2.0'
obj <- UpdateSeuratObject(obj)
if (newer_seurat_object) {
    obj <- subset(obj, subset = cell_type %in% retain_cell_types)
} else {
    obj <- subset_opt(obj, subset = cell_type %in% retain_cell_types) # correctly handles FOVS
}
#print(retain_cell_types)
# obj <- subset(obj, subset = cell_type %in% retain_cell_types) # correctly handles assays prior to 5.2.1 but not FOVs
# obj <- subset_opt(obj, subset = cell_type %in% retain_cell_types) # correctly handles FOVS
# Idents(obj) <- "cell_type"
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


# print("Starting tiling")
# tile_size = 100 # this is in microns # For testing purposes only
# tile_sizes = c(10,20,30,40,50,60,70,80,90,100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000) # For testing purposes only
# tile_sizes = c(100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000,2400,2600,2800,3000) # For testing purposes only

######
# USE THIS ONE
min_num_cells = 30 # this number is used when scanning across tiles. If fewer than this number of cells are present in a tile then it will be merged with adjacent tiles until the minimum number of 30 is met.
# We use 30 for the cut off because it is approximately the number of samples required from a distribution for the mean of that sample size to be normally distributed regardless of what the population distribution is (refer to the Central Limit Theorem). 
# I cannot recommend this number being below 30. Using a higher number might be okay, but that would result in more tiles being merged and therfore lower spatial resolution.
# The exact number can vary depending on the distribution but since I don't yet know what the distribution should be I'm just going to go with well established precedent
tile_sizes <- seq(50, 1000, 10) # In theory you could expand the upper bound to be the full size of the tissue but that defeats the point of a tiling approach because then there would be exactly 1 tile for the whole section of tissue.
# see below for lower bound reasoning. Upper bound reasoning is that you will get diminishing returns as the tile size increases. On the scale of a cell 1000µm is massive. 
# Some probes however are really sparse and require that we use tile sizes upwards of 500. This is becuase we are not binning the probes but rather treating them all separately since for most of my analysis I am looking at 1 variant per sample.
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

out_dir <- paste0(opt$output, "/", opt$sample,"/")

obj_size_col_lookup <- setNames(list(c()), paste0('tile_', tile_sizes[1]))
for (tile_size in tile_sizes) {
    tile_size_str <- as.character(tile_size)
    tile_probe_only_clone_classification_str <- paste0("tile_probe_only_clone_classification_", tile_size_str)
    probe_only_clone_classification_str <- paste0("probe_only_clone_classification_", tile_size_str)
    obj_size_col_lookup[[paste0('tile_', tile_size_str)]] <- c(tile_probe_only_clone_classification_str, probe_only_clone_classification_str)
}

# Get the probe tile assignment columns from the metadata.
# we only care about predicting tumor cells accurately here so not going to look at the tile_probe_only_clone_classification_ column for now.
probe_cell_assignment_cols <- c()
for (i in 1:length(tile_sizes)) {
    tile_size = tile_sizes[i]
    tile_size_str <- as.character(tile_size)
    probe_cell_assignment_cols <- c(probe_cell_assignment_cols, obj_size_col_lookup[[paste0('tile_', tile_size_str)]][ !(grepl( "tile_probe_only_clone_classification_", obj_size_col_lookup[[paste0('tile_', tile_size_str)]])) & (grepl( "probe_only_clone_classification_", obj_size_col_lookup[[paste0('tile_', tile_size_str)]]))]) # For now just compare the final result across probe_only_clone_classification_str and evaluate the distribution of them.
    # I could also try multiplying the proportions together rescaled from 2-1 (2 being proportion = 1 and 1 being proportion = 0) based on the num_cell_tile_str for that tile size out of the sum of all num_cell_tile_str columns. but I'm not sure if that would be a valid approach yet so I will leave that idea to the side for now
}
# print("proceeding with clone frequency evaluation utilizing: ")
# print(probe_cell_assignment_cols)

clone_frequency_df <- obj@meta.data[, c("barcode", probe_cell_assignment_cols)]

# automate background floor based on normal frequency in mutant tile. 
tile_cell_assignment_cols <- c()
for (i in 1:length(tile_sizes)) {
    tile_size = tile_sizes[i]
    tile_size_str <- as.character(tile_size)
    tile_cell_assignment_cols <- c(tile_cell_assignment_cols, obj_size_col_lookup[[paste0('tile_', tile_size_str)]][ (grepl( "tile_probe_only_clone_classification_", obj_size_col_lookup[[paste0('tile_', tile_size_str)]]))]) # For now just compare the final result across probe_only_clone_classification_str and evaluate the distribution of them.
    # I could also try multiplying the proportions together rescaled from 2-1 (2 being proportion = 1 and 1 being proportion = 0) based on the num_cell_tile_str for that tile size out of the sum of all num_cell_tile_str columns. but I'm not sure if that would be a valid approach yet so I will leave that idea to the side for now
}
normal_var_frequency_df <- obj@meta.data[obj_normal_cell_mask, c("barcode", tile_cell_assignment_cols)]

# it is possible that a variant is only siginficant at the scale of the whole tissue being evaluated and so would not be found by our tiling approach.
# If that is the case we should exclude it from the list of variant alleles before proceeding.
# get list of all tile assignment labels.
unique_assignments <- c()
for (probe_cell_assignment_col in probe_cell_assignment_cols) {
    unique_assignments <- c(unique_assignments, unique(obj@meta.data[, probe_cell_assignment_col]))
}
# retain only variant labels
unique_assignments <- unique_assignments[(grepl("_neoplastic_region",unique_assignments))]
unique_variants <- c()
# print(unique_assignments)
for (assignment in unique_assignments) {
    assign_vec <- unlist(strsplit(assignment, "_"))
    unique_variants <- unique(c(unique_variants, assign_vec))
}
# print(unique_variants)
revised_variant_alleles <- c()
for (var_allele in variant_alleles) {
    if (var_allele %in% unique_variants) {
        revised_variant_alleles <- c(revised_variant_alleles, var_allele)
    }
}

variant_alleles.bak <- variant_alleles
variant_alleles <- revised_variant_alleles
if (!(all(sort(variant_alleles.bak) == sort(variant_alleles)))) {
    print("The following variants were not significantly enriched in the tiling approach. These will be excluded from clonal analysis.")
    print(variant_alleles.bak[!(variant_alleles.bak %in% variant_alleles)])
}
print("Proceeding to evaluate the following variants:")
print(variant_alleles)
# I don't think I need to make this prior to the variant_loop at this time but I am leaving it here in case I change my mind.
# var_cell_mutant_list <- setNames(list(c()), paste0('classify_', variant_alleles[1]))
# # list$var_allele = df_of_frequency_of_that_allele_being_called_as_significant 
# for (var_allele in variant_alleles) {
#     # evaluate the frequency of each allele across the cancer cells in the sample:
#     var_cell_mutant_df <- clone_frequency_df
#     # loop over and convert all of the tile size probe classifications to counts data.
#     for (tile_size in tile_sizes) {
#         tile_size_str <- as.character(tile_size)
#         print(tile_size_str)
#         probe_only_clone_classification_str <- paste0("probe_only_clone_classification_", tile_size_str)
#         var_cell_mutant_df_tile_size_col <- probe_cell_assignment_cols[probe_cell_assignment_cols == probe_only_clone_classification_str] 
#         print(var_cell_mutant_df_tile_size_col)
#         var_cell_mutant_df[, var_cell_mutant_df_tile_size_col] <- as.numeric(grepl(var_allele, var_cell_mutant_df[, var_cell_mutant_df_tile_size_col]))
#     }
#     print(head(var_cell_mutant_df))
#     var_cell_mutant_df_col <- paste0("mutant_tile_frequency_", var_allele)
#     var_cell_mutant_df[, var_cell_mutant_df_col] <- rowSums(var_cell_mutant_df[,probe_cell_assignment_cols])
#     var_cell_index <- paste0('classify_count_', var_allele)
#     var_cell_mutant_list[[var_cell_index]] <- var_cell_mutant_df
#     tmp_df <- var_cell_mutant_df[, c('barcode', var_cell_mutant_df_col)]
#     rownames(tmp_df) <- tmp_df[, "barcode"]
#     tmp_df[, "barcode"] <- NULL
#     obj <- AddMetaData(obj, metadata=tmp_df, col.name = var_cell_mutant_df_col)
# }

# decided that this wouldn't work.
# library(MASS)
# library(VGAM) # needed for zero_truncated models() https://stats.oarc.ucla.edu/r/dae/zero-truncated-negative-binomial/
# library(pscl)
# library(lme4) # neeeded for generalized linear mixed models
# library(broom) # needed for the augment() function 
# library(glmmTMB) # alternative option for generalized linear mixed models. #decided this probably won't work.
# library(mclust) # not used
# Warning messages:
# 1: package ‘glmmTMB’ was built under R version 4.3.3  
# 2: In checkDepPackageVersion(dep_pkg = "TMB") :
#   Package version inconsistency detected.
# glmmTMB was built with TMB version 1.9.16
# Current TMB version is 1.9.17
# Please re-install glmmTMB from source or restore original ‘TMB’ package (see '?reinstalling' for more information)

# so I tried using the distance from the nearest variant transcript to the mutant cell centroid but that didn't work.
# It is not uncommon for image spatial data to have signal (i.e. transcripts/molecules proteins) 
# outside of the cells or in cells that are not properly segmented. The end result is that if I try to use that distance 
# then it doesn't perform that well (see call_xenium_variant_tiles.v4.R).
# There are two options to work around this:
# 1) remove all transcripts that are not present in the cell (this would require accessing the transcript file and pulling data from there)
# 2) approximate that by measuring the distance from each cell to the nearest cell with a variant transcript present.

# Decided to go with option 2 because it doesn't require having access to the transcript.parquet or transcript.csv.gz file which is faster, saves on memory, and in most cases should be sufficient.
# The downside to option 2 is that I am using cell centroids and it is possible to get a value of 0 because if a cell has a variant transcript in it then the nearest cell with a variant transcript is itself.
# This will result in a gap in the distribution if we don't exclude those zero values. So i will probably have to do that.
# cell_coords is used at several different stages of the evaluation. Don't change this part without checking that it doesn't break:
# *    initial cancer cell to variant distance calculations 
# *    variant positive cell to variant positive cell distance calculation
# *    unfiltered region subdivision by distance to nearest variant positive cell.
cell_coords <- as.data.frame(obj@images[[query_fov]]@boundaries$centroids@coords)
cell_coords$barcode <- obj@images[[query_fov]]@boundaries$centroids@cells
rownames(cell_coords) <- cell_coords$barcode

# only look at the cancer cells
cancer_cell_coords <- cell_coords[obj_cancer_cell_mask, ]
# this should already be ordered by cell barcode because that is how Seurat orders there objects but in case it isn't doing that now.
cancer_cell_coords <- cancer_cell_coords[order(cancer_cell_coords$barcode, decreasing=FALSE),]
cancer_cell_coords$barcode <- NULL

# library(sp)
# var_allele_sp_list_indices <- c()
# obj@images[[query_fov]]@molecules$molecules@names

get_min_x_y_cell_by_col <- function(dist_vec, bar_vec, cell_coords_df) {
    # wrap min() in case there are multiple with equal value
    value_mask <- c(dist_vec == min(dist_vec))
    if (sum(value_mask) > 1) {
        cat("multiple minima detected. returning only the first.")
    }
    # min_index <- min(c(1:ncol(dist_vec)[value_mask])
    min_dist <- min(dist_vec)
    min_index <- which(dist_vec == min_dist, arr.ind = TRUE)[1]
    x_y <- cell_coords_df[min_index,]
    tmp_df <- data.frame(x = x_y[1],
                         y = x_y[2],
                         distance = min_dist,
                         barcode = bar_vec[min_index])
    return(tmp_df)
}

min_distance_parallel <- function(brrrr, b_vec, cc_df_copy, vcc_df) { 
    # function go brrrr 
    # min_distance_parallel(brrrr == 1:nrow(cancer_cell_coords_copy), b_vec = var_barcodes_vec, cc_df_copy = cancer_cell_coords_copy, vcc_df = var_cell_coords)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    dist.list <- future_lapply(brrrr, future.seed = TRUE, b_vec=b_vec, cc_df_copy=cc_df_copy, vcc_df=vcc_df, FUN = function(j, b_vec=b_vec, cc_df_copy=cc_df_copy, vcc_df=vcc_df) {
        cancer_cell <- cc_df_copy[j, ] # cancer_cell_coords_copy[j, ]
        distance_matrix <- sp::spDists(x = as.matrix(cancer_cell), y = as.matrix(vcc_df))
        rownames(distance_matrix) <- rownames(cancer_cell)
        colnames(distance_matrix) <- rownames(vcc_df)
        min_dist_x_y <- apply(distance_matrix, 1, FUN = get_min_x_y_cell_by_col, bar_vec = b_vec, cell_coords_df = vcc_df )
        min_dist_x_y <- bind_rows(min_dist_x_y, .id = "cell_coord_barcode") # do this or you don't get the cell you are calculating for.
        p()
        min_dist_x_y
    })
    print("recombining outputs")
    min_dist_df <- do.call(rbind, dist.list)
    return(min_dist_df)
}

min_distance_parallel_globals <- function(brrrr) { # function go brrrr (brrrr == c(1:n_bootstrap))
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    dist.list <- future_lapply(brrrr, future.seed = TRUE, FUN = function(j) {
        cancer_cell <- cancer_cell_coords_copy[j, ]
        distance_matrix <- sp::spDists(x = as.matrix(cancer_cell), y = as.matrix(var_cell_coords))
        rownames(distance_matrix) <- rownames(cancer_cell)
        colnames(distance_matrix) <- rownames(var_cell_coords)
        min_dist_x_y <- apply(distance_matrix, 1, FUN = get_min_x_y_cell_by_col, bar_vec = var_barcodes_vec, cell_coords_df = var_cell_coords )
        min_dist_x_y <- bind_rows(min_dist_x_y, .id = "cell_coord_barcode") # do this or you don't get the cell you are calculating for.
        p()
        min_dist_x_y
    })
    print("recombining outputs")
    min_dist_df <- do.call(rbind, dist.list)
    return(min_dist_df)
}

get_min_x_y_cell_by_col_exclude_zeros <- function(dist_vec, bar_vec, cell_coords_df) {
    # wrap min() in case there are multiple with equal value
    non_zero_mask <- dist_vec != 0
    dist_vec <- dist_vec[non_zero_mask]
    bar_vec <- bar_vec[non_zero_mask]
    cell_coords_df <- cell_coords_df[rownames(cell_coords_df) %in% bar_vec, ]
    value_mask <- c(dist_vec == min(dist_vec))
    if (sum(value_mask) > 1) {
        cat("multiple minima detected. returning only the first.")
    }
    # min_index <- min(c(1:ncol(dist_vec)[value_mask])
    min_dist <- min(dist_vec)
    min_index <- which(dist_vec == min_dist, arr.ind = TRUE)[1]
    x_y <- cell_coords_df[min_index,]
    tmp_df <- data.frame(x = x_y[1],
                         y = x_y[2],
                         distance = min_dist,
                         barcode = bar_vec[min_index])
    return(tmp_df)
}

min_distance_parallel_exclude_zeros <- function(brrrr, b_vec, cc_df_copy, vcc_df) { # function go brrrr (brrrr == c(1:n_bootstrap))
    # min_distance_parallel(brrrr = 1:nrow(cancer_cell_coords_copy), b_vec=var_barcodes_vec, cc_df_copy=cancer_cell_coords_copy, vcc_df=var_cell_coords)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    dist.list <- future_lapply(brrrr, future.seed = TRUE, b_vec=b_vec, cc_df_copy=cc_df_copy, vcc_df=vcc_df, FUN = function(j, b_vec=b_vec, cc_df_copy=cc_df_copy, vcc_df=vcc_df) {
        cancer_cell <- cc_df_copy[j, ] # cancer_cell_coords_copy[j, ]
        distance_matrix <- sp::spDists(x = as.matrix(cancer_cell), y = as.matrix(vcc_df))
        rownames(distance_matrix) <- rownames(cancer_cell)
        colnames(distance_matrix) <- rownames(vcc_df)
        min_dist_x_y <- apply(distance_matrix, 1, FUN = get_min_x_y_cell_by_col_exclude_zeros, bar_vec = b_vec, cell_coords_df = vcc_df )
        min_dist_x_y <- bind_rows(min_dist_x_y, .id = "cell_coord_barcode") # do this or you don't get the cell you are calculating for.
        p()
        min_dist_x_y
    })
    print("recombining outputs")
    min_dist_df <- do.call(rbind, dist.list)
    return(min_dist_df)
}

min_distance_parallel_exclude_zeros_globals <- function(brrrr) { # function go brrrr (brrrr == c(1:n_bootstrap))
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    dist.list <- future_lapply(brrrr, future.seed = TRUE, FUN = function(j) {
        cancer_cell <- cancer_cell_coords_copy[j, ]
        distance_matrix <- sp::spDists(x = as.matrix(cancer_cell), y = as.matrix(var_cell_coords))
        rownames(distance_matrix) <- rownames(cancer_cell)
        colnames(distance_matrix) <- rownames(var_cell_coords)
        min_dist_x_y <- apply(distance_matrix, 1, FUN = get_min_x_y_cell_by_col_exclude_zeros, bar_vec = var_barcodes_vec, cell_coords_df = var_cell_coords )
        min_dist_x_y <- bind_rows(min_dist_x_y, .id = "cell_coord_barcode") # do this or you don't get the cell you are calculating for.
        p()
        min_dist_x_y
    })
    print("recombining outputs")
    min_dist_df <- do.call(rbind, dist.list)
    return(min_dist_df)
}

cancer_cell_coords_backup <- cancer_cell_coords
print("Calculating minimum distance to next closest cell with a variant allele. Depending on the number of variant probes this can take a while.")
# save.image(file=paste0(out_dir, "/", opt$sample, '_SMITE_session.RData'))
for (var_allele in variant_alleles) {
    print(var_allele)
    # don't use the raw molecules here because it is possible for probe to bind to extra cellular material, or segmentation to be in-accurate.
    # Instead measure distance to nearest cell containing variant transcript.
    # get list of cell barcodes where variant allele count > 0.
    var_assay_count_meta_col <- paste0(var_allele, "_", assay, "_count")
    # don't need to do the following if running all as one script. Only do if re-starting from checkpoint
    # if (!(var_assay_count_meta_col %in% colnames(obj@meta.data))) {
    #     alt_tmp <- data.frame(counts = counts_df[ ,var_allele], row.names=rownames(counts_df))
    #     obj <- AddMetaData(object = obj, metadata = alt_tmp, col.name = var_assay_count_meta_col)
    # }
    # ref_assay_count_meta_col <- paste0(reference_allele, "_", assay, "_count")
    var_barcodes <- obj@meta.data[ (obj@meta.data[, "neoplasm_normal_unknown"] != "normal") & (obj@meta.data[, var_assay_count_meta_col] > 0), "barcode"]
    cancer_cell_coords_var_mask <- rownames(cancer_cell_coords_backup) %in% var_barcodes
    var_cell_coords <- cancer_cell_coords_backup[cancer_cell_coords_var_mask, ]
    var_barcodes_vec <- rownames(var_cell_coords)
    if (distance_type == 'variant') {
        cancer_cell_coords_copy <- cancer_cell_coords_backup[cancer_cell_coords_var_mask, ] # need to create a version we can iterate upon during testing.
    } else {
        cancer_cell_coords_copy <- cancer_cell_coords_backup
    }
    # This next line can take a lot of memory if you are working with a high-sensitivity variant.
    # lapply over cancer cells return just the min distance. 
    # This takes longer but it is more memory efficient because the var_cell_coords will always be a subset of the cancer cells 
    # and we are not calculating the full cancer_cell_coords_copy by var_cell_coords matrix
    if (distance_type == 'variant') {
        # use get_min_x_y_cell_by_col_exclude_zeros for the min function
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L))
        min_dist_x_y <- min_distance_parallel_exclude_zeros_globals(1:nrow(cancer_cell_coords_copy)) # faster and scales better to more threads.
        # min_dist_x_y <- min_distance_parallel_exclude_zeros(brrrr=1:nrow(cancer_cell_coords_copy), b_vec = var_barcodes_vec, cc_df_copy = cancer_cell_coords_copy, vcc_df = var_cell_coords)
        progressr::handlers(global = FALSE)
        plan(sequential)
    } else {
        # use get_min_x_y_cell_by_col for the min function 
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L))
        min_dist_x_y <- min_distance_parallel_globals(1:nrow(cancer_cell_coords_copy)) # scales better to more threads.
        # min_dist_x_y <- min_distance_parallel(brrrr=1:nrow(cancer_cell_coords_copy), b_vec = var_barcodes_vec, cc_df_copy = cancer_cell_coords_copy, vcc_df = var_cell_coords)
        progressr::handlers(global = FALSE)
        plan(sequential)
    }
    rownames(min_dist_x_y) <- min_dist_x_y$cell_coord_barcode
    min_dist_x_y <- min_dist_x_y[order(min_dist_x_y$cell_coord_barcode, decreasing=FALSE),]
    min_dist_x_y$cell_coord_barcode <- NULL
    colnames(min_dist_x_y) <- paste0("nearest_", var_allele, "___", colnames(min_dist_x_y))
    for (col_name in colnames(min_dist_x_y)) {
        if (grepl('barcode', col_name)) {
            cancer_cell_coords[, col_name] <- NA 
        } else {
            # use a place holder value here or the plotting breaks (imagefeatureplot and imagedimplot)
            # use -1 here instead of 0 in case we are using the function above (get_min_x_y_cell_by_col) that allows for distance = 0.
            cancer_cell_coords[, col_name] <- -1
        }
        if (distance_type == 'variant') {
            cancer_cell_coords[cancer_cell_coords_var_mask, col_name] <- min_dist_x_y[, col_name]
        } else {
            cancer_cell_coords[, col_name] <- min_dist_x_y[, col_name]
        }
    }
    # cancer_cell_coords <- cbind(cancer_cell_coords, min_dist_x_y)
    if (distance_type == 'variant') {
        print("Minimum distance between cancer cells with variant alleles detected summary")
    } else {
        print("Minimum distance from cancer cell to cancer cell with variant allele summary")
    }
    print(summary(cancer_cell_coords[(cancer_cell_coords[,paste0("nearest_", var_allele, "___distance")] >= 0),paste0("nearest_", var_allele, "___distance")]))
    cancer_cell_coords[, paste0("min_distance_to_", var_allele)] <- cancer_cell_coords[, paste0("nearest_", var_allele, "___distance")]
}


cancer_cell_coords$cell_centroid_x <- cancer_cell_coords$x
cancer_cell_coords$cell_centroid_y <- cancer_cell_coords$y
cancer_cell_coords$y <- NULL
cancer_cell_coords$x <- NULL

obj <- Seurat::AddMetaData(object = obj, metadata = cancer_cell_coords)
# the above columns are what we will use for determining the distance thresholds.
# however in the case that distance_type == 'variant' we still need to then apply that distance threshold to something.
# if the distance_type == 'cancer' then we can just continue to use the same columns as above
if (distance_type == 'variant') {
    # cell_coords <- as.data.frame(obj@images$fov.with.snvs@boundaries$centroids@coords)
    # cell_coords$barcode <- obj@images$fov.with.snvs@boundaries$centroids@cells
    # rownames(cell_coords) <- cell_coords$barcode
    # only look at the cancer cells (include zeros for now)
    cancer_cell_coords <- cell_coords[obj_cancer_cell_mask, ]
    cancer_cell_coords$barcode <- NULL
    # re-using previous version of above loop for the all cancer cell to variant cancer cell distance calc.
    cancer_cell_coords_copy <- cancer_cell_coords
    for (var_allele in variant_alleles) {
        print(var_allele)
        # don't use the raw molecules here because it is possible for probe to bind to extra cellular material, or segmentation to be in-accurate.
        # Instead measure distance to nearest cell containing variant transcript.
        # get list of cell barcodes where variant allele count > 0.
        var_assay_count_meta_col <- paste0(var_allele, "_", assay, "_count")
        # don't need to do the following if running all as one script. Only do if re-starting from checkpont
        # if (!(var_assay_count_meta_col %in% colnames(obj@meta.data))) {
        #     alt_tmp <- as.data.frame(counts_df[ ,var_allele], row.names=rownames(counts_df))
        #     obj <- AddMetaData(object = obj, metadata = alt_tmp, col.name = var_assay_count_meta_col)
        # }
        # ref_assay_count_meta_col <- paste0(reference_allele, "_", assay, "_count")
        var_barcodes <- obj@meta.data[ (obj@meta.data[, "neoplasm_normal_unknown"] != "normal") & (obj@meta.data[, var_assay_count_meta_col] > 0), "barcode"]
        var_cell_coords <- cancer_cell_coords_copy[rownames(cancer_cell_coords_copy) %in% var_barcodes, ]
        var_barcodes_vec <- rownames(var_cell_coords)
        # This next line can take a lot of memory if you are working with a high-sensitivity variant. Might need to look into alternatives.
        # alternative lapply over cancer cells return just the min distance. 
        # This takes longer but it is more memory efficient because the var_cell_coords will always be a subset of the cancer cells.
        # dist.list <- lapply(c(1:nrow(cancer_cell_coords_copy)), function(j) { 
        #     cancer_cell <- cancer_cell_coords_copy[j, ]
        #     distance_matrix <- sp::spDists(x = as.matrix(cancer_cell), y = as.matrix(var_cell_coords))
        #     rownames(distance_matrix) <- rownames(cancer_cell)
        #     colnames(distance_matrix) <- rownames(var_cell_coords)
        #     min_dist_x_y_df <- as.data.frame(matrix(nrow = 0, ncol = 3))
        #     colnames(min_dist_x_y_df) <- c("x","y", "barcode")
        #     min_dist_x_y <- apply(distance_matrix, 1, FUN = get_min_x_y_cell_by_col, var_barcodes_vec = var_barcodes_vec, var_cell_coords = var_cell_coords )
        #     min_dist_x_y <- bind_rows(min_dist_x_y, .id = "cell_coord_barcode") # do this or you don't get the cell you are calculating for.
        #     return(min_dist_x_y)
        # })
        # min_dist_x_y <- do.call(rbind, args=dist.list)
        # rownames(min_dist_x_y) <- min_dist_x_y$cell_coord_barcode
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L))
        min_dist_x_y <- min_distance_parallel_globals(1:nrow(cancer_cell_coords_copy)) # scales better to more threads. maybe doesn't have to copy memory as much?
        # min_dist_x_y <- min_distance_parallel(brrrr=1:nrow(cancer_cell_coords_copy), b_vec = var_barcodes_vec, cc_df_copy = cancer_cell_coords_copy, vcc_df = var_cell_coords)
        progressr::handlers(global = FALSE)
        plan(sequential)
        rownames(min_dist_x_y) <- min_dist_x_y$cell_coord_barcode
        min_dist_x_y$cell_coord_barcode <- NULL
        colnames(min_dist_x_y) <- paste0("nearest_", var_allele, "___", colnames(min_dist_x_y),'_thresholding')
        cancer_cell_coords <- cbind(cancer_cell_coords, min_dist_x_y)
        print("Minimum distance from cancer cell to cancer cell with variant allele summary")
        print(summary(cancer_cell_coords[,paste0("nearest_", var_allele, "___distance_thresholding")]))
        # only add the distance column here to save on memory and storage.
        tmp_df <- data.frame('tmp_col' = cancer_cell_coords[, paste0("nearest_", var_allele, "___distance_thresholding")],
                             row.names = rownames(cancer_cell_coords))
        colnames(tmp_df) <- paste0("min_distance_to_", var_allele,"_thresholding")
        obj <- Seurat::AddMetaData(object = obj, metadata = tmp_df)
    }
} else {
    for (var_allele in variant_alleles) {
        # not the most memory or storage efficient here but for the sake of simplicity just diplicate all of the columns.
        # this only becomes an issue if a sample has many variants present in it.
        meta_cols <- colnames(obj@meta.data)
        var_dist_col <- meta_cols[grepl(paste0("nearest_", var_allele, "___distance"), meta_cols)]
        obj@meta.data[,paste0("min_distance_to_", var_allele,"_thresholding")] <- obj@meta.data[, var_dist_col]
    }
}

# I swear to god stop changing my numbers into strings
for (var_allele in variant_alleles) {
    col <- paste0("min_distance_to_", var_allele)
    obj@meta.data[, col] <- as.numeric(obj@meta.data[, col])
    col <- paste0("min_distance_to_", var_allele,'_thresholding')
    obj@meta.data[, col] <- as.numeric(obj@meta.data[, col])
}

if (!(opt$no_plots)) {
    print("Preparing object for image plotting")
    DefaultAssay(obj) <- assay # this needs to be done before you crop or the crop will not be associated with the correct assay and you can't plot variant probes
    DefaultFOV(obj, assay=assay) <- query_fov
    DefaultBoundary(obj[[query_fov]]) <- default_boundary
    non_na_cells <- obj$barcode[obj_cancer_cell_mask]
    sqrt_sub <- subset_opt(obj, cells = non_na_cells)
    cancer_sub_fov_snv <- paste0("cancer.sub.", query_fov)
    obj[[cancer_sub_fov_snv]] <- sqrt_sub[[query_fov]]
    DefaultBoundary(obj[[cancer_sub_fov_snv]]) <- default_boundary
    rm(sqrt_sub)
}
gc()

# function for getting the empirical PMF 90%, 95% and 99% lower bounds as well as the empirical 1-PMF 90%, 95%, and 99% upper bounds.
# get_PMF_95ci_threshold <- function(input_data, pmf_col, var) {
#     input_data_copy <- input_data # do not modify the original df
#     frequency_df <- as.data.frame(table(input_data_copy[,pmf_col]))
#     colnames(frequency_df) <- c(pmf_col, "Frequency") #fix column labels
#     frequency_df[, pmf_col] <- as.numeric(as.character(frequency_df[, pmf_col])) # convert counts to frequency of counts for modeling
#     frequency_df$prop <- frequency_df$Frequency/sum(frequency_df$Frequency)
#     frequency_df$cumulative_prop <- cumsum(frequency_df$prop)
#     empirical95_frequency_cutoff <- min(frequency_df[frequency_df$cumulative_prop > 0.05, pmf_col])
#     empirical975_frequency_cutoff <- min(frequency_df[frequency_df$cumulative_prop > 0.025, pmf_col])
#     empirical995_frequency_cutoff <- min(frequency_df[frequency_df$cumulative_prop > 0.005, pmf_col])
#     
#     flip_pmf_col <- paste0("inverted.", pmf_col)
#     # Flipped-Max approach for mutant cell calling:
#     input_data_copy[, flip_pmf_col] <- rep(length(tile_sizes), nrow(input_data_copy)) - input_data_copy[, pmf_col]
#     # Flipped-rescaled approach for mutant cell calling:
#     input_data_copy[, flip_pmf_col] <- rep(max(input_data_copy[, pmf_col]), nrow(input_data_copy)) - input_data_copy[, pmf_col]
#     
#     flip_frequency_df <- as.data.frame(table(input_data_copy[, flip_pmf_col])) # table() makes factors which we don't want.
#     colnames(flip_frequency_df) <- c(flip_pmf_col, "Frequency")
#     flip_frequency_df[, flip_pmf_col] <- as.numeric(as.character(frequency_df[, pmf_col])) # make sure it is not a factor.
#     flip_frequency_df$prop <- flip_frequency_df$Frequency/sum(flip_frequency_df$Frequency)
#     flip_frequency_df$cumulative_prop <- cumsum(flip_frequency_df$prop)
#     null95_percent_frequency_cutoff <- min(flip_frequency_df[, flip_pmf_col][flip_frequency_df$cumulative_prop > 0.95]) # by making this cutoff strictly greater than 0.95 I can say any mutant_tile fequency greater than or equal to on the 
#     null975_percent_frequency_cutoff <- min(flip_frequency_df[, flip_pmf_col][flip_frequency_df$cumulative_prop > 0.975])
#     null995_percent_frequency_cutoff <- min(flip_frequency_df[, flip_pmf_col][flip_frequency_df$cumulative_prop > 0.995])
#     pmf_ci_vec <- c(empirical95_frequency_cutoff, empirical975_frequency_cutoff, empirical995_frequency_cutoff, 
#                     null95_percent_frequency_cutoff, null975_percent_frequency_cutoff, null995_percent_frequency_cutoff)
#     raw_cutoff_df <- data.frame(thresholds = pmf_ci_vec)
#     row.names(raw_cutoff_df) <- c('empirical_90%_ci_lower_bound',
#                                   'empirical_95%_ci_lower_bound',
#                                   'empirical_99%_ci_lower_bound',
#                                   'empirical_flipped_90%_ci_upper_bound',
#                                   'empirical_flipped_95%_ci_upper_bound',
#                                   'empirical_flipped_99%_ci_upper_bound')
#     colnames(raw_cutoff_df) <- var
#     return(raw_cutoff_df)
# }

# function modified from https://stats.stackexchange.com/questions/427979/finding-minimum-maximum-peaks-in-a-n-modal-distribution. 
findmodes <- function(kde1d.obj.df) {
    # Check if y value is greater than prior and subsequent y value. # this is why we needed to correct the y values at the extremes of modal.kde.fit.df$y above by what the dkde1d returned.
    # which returns index where both are True.
    # return the x values at those indices
    kde1d.obj.df$x[which(c(kde1d.obj.df$y[-1], kde1d.obj.df$y[length(kde1d.obj.df$y)]) < kde1d.obj.df$y & kde1d.obj.df$y > c(kde1d.obj.df$y[1], kde1d.obj.df$y[-length(kde1d.obj.df$y)]))] # duplicate the first and last value when checking to ensure it is never a mode.
}

findantimodes <- function(kde1d.obj.df) {
    # Check if y value is greater than prior and subsequent y value. # this is why we needed to correct the y values at the extremes of modal.kde.fit.df$y above by what the dkde1d returned.
    # which returns index where both are True.
    # return the x values at those indices
    kde1d.obj.df$x[which(c(kde1d.obj.df$y[-1], kde1d.obj.df$y[length(kde1d.obj.df$y)]) > kde1d.obj.df$y & kde1d.obj.df$y < c(kde1d.obj.df$y[1], kde1d.obj.df$y[-length(kde1d.obj.df$y)]))]
}

# the stats::quantile() function I had previously been relying on during testing seems to work fine
# on objects of class 'density' when it was used in a for loop during testing. 
# however, it seems that trying to use stats::quantile() inside of future_lapply() does not work for lists of class 'density' 
# The below function does works so I'm using this instead.
density_quantile <- function(density_obj, q_vec=c(0,0.05,0.5,0.95,1), percentile_names=T) {
    # print('Filtering provided probability/quantile vector to valid probilities.') # this is used in a loop and gets really annoying.
    q_vec <- q_vec[(q_vec >= 0) & (q_vec <= 1) & !(is.na(q_vec))] 
    if (length(q_vec) < 1) {
        stop('Stopping. Probabilities must be greater than or equal to 0 and less than or equal to 1')
    }
    num_q <- length(q_vec)
    x <- density_obj$x
    y <- density_obj$y
    n <- length(density_obj$x)
    # wait integration was just finding the area of many boxes? Always has been.
    step_x <- c(0, x[2:length(x)]-x[1:length(x)-1])
    step_under_curve <- y * step_x
    cumulative_under_curve <- cumsum(step_under_curve)
    # re-scale to 1
    normalized_density_integral <- cumulative_under_curve/cumulative_under_curve[n]
    # get teh quants
    quants_list <- lapply(q_vec, function(q) {
        min_greater <- min(normalized_density_integral[normalized_density_integral >= q])
        min(x[normalized_density_integral == min_greater])
    })
    # name me up. before you go go. 
    # your honor, I was very sleep deprived when I wrote this. I'm not deleting it though because I think its funny.
    quants <- unlist(quants_list)
    if (percentile_names) {
        q_perc <- q_vec * 100
        q_names <- paste0(format(q_perc, trim=T, digits=3), "%")
        names(quants) <- q_names
    }
    return(quants)
}

bootstrap_distance_parallel <- function(brrrr, dist_data=dist_data) { # function go brrrr (brrrr == c(1:n_bootstrap))
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    dense.dist.df.list <- future_lapply(brrrr, future.seed = TRUE, dist_data=dist_data, FUN = function(i, dist_data=dist_data) {
        # boot_samples <- base::sample(x = distance_data, size=n_neo, replace=TRUE)
        # bw_val <- stats::bw.SJ(boot_samples, method = 'ste')
        too_sparse_error <- TRUE
        error_counter <- 0
        while(too_sparse_error) {
            boot_samples <- base::sample(x = distance_data, size=n_neo, replace=TRUE)
            bw_val <- tryCatch(stats::bw.SJ(boot_samples, method = 'ste'), error = identity)
            if (!is(bw_val, "error")) {
                too_sparse_error <- FALSE
            }
        }
        if (error_counter > 3) {
            stop('[ERROR]: insufficient measurments to to accurately bootstrap the distance threshold.')
        }
        dist_density <- density(x = boot_samples,
                                bw = bw_val,
                                kernel = "biweight",
                                n = 1024)
        # while using higher n gives finer resolution on the density curve as found above it also makes the computation take a lot longer.
        boot_density_threshold <- unname(density_quantile(dist_density, q_vec = 0.975, percentile_names=T)) # this is what we are interested in # also by pulling the quantile here instead of the median we should be able to get values different from the original distance input which may be necessary if we use the distance_type = 'variant'
        density_resolution <- length(dist_density$x) # I'm pretty sure this is just whatever integer value `x` is provided to density(n=x) above.
        i_dense.dist.df <- data.frame(x = dist_density$x,
                                      y = dist_density$y,
                                      bootstrap_iter = rep(i, times = density_resolution),
                                      threshold = rep(boot_density_threshold, times = density_resolution))
        # print(paste0('i: ',i))
        # print(paste0('bootstrap distance threshold i: ',boot_density_threshold))
        p()
        i_dense.dist.df
    })
    print("recombining outputs")
    boot_dense_dist_df <- do.call(rbind, dense.dist.df.list)
    return(boot_dense_dist_df)
}

# used for variant region subdivision and filtering variant regions based on min number of variant positive cells in region. 
# This method is slow for what it is used for but I don't have time to come up with a better method right now.
update_nonfactor_categorical_meta.data <- function(metadata, update_df, col.name=c()) {
    update_cols <- colnames(update_df)
    n_cols <- length(update_cols)
    n_names <- length(col.name)
    if (n_names != 0) {
        if (n_cols != n_names) {
            stop("col.name length not equal to number of columns in update_df")
        }
    } else {
        col.name <- colnames(update_df)
    }
    for (i in 1:n_cols) {
        update_col <- update_cols[i]
        col_name <- col.name[i]
        if (!(col_name %in% colnames(metadata))) {
            metadata[, col_name] <- NA
        }
        categories <- unique(update_df[, update_col])
        for (cat in categories) {
            cat_codes <- rownames(update_df)[(update_df[, update_col] == cat)]
            metadata[(rownames(metadata) %in% cat_codes), col_name] <- cat
        }
    }
    return(metadata)
}
# This method is slow for what it is used for but I don't have time to come up with a better method right now.
get_radial_neighbors_parallel <- function(brrrr, dist, rcc_df_copy) { 
    # function go brrrr (brrrr == c(1:nrows(rcc_df_copy))) (can also do subsets)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    neighbor.list <- future_lapply(brrrr, future.seed = TRUE, dist=dist, rcc_df_copy=rcc_df_copy, FUN = function(j, dist=dist, rcc_df_copy=rcc_df_copy) {
        cell <- rcc_df_copy[j, c('x','y')] # region_cell_coords_copy[j, c('x','y')]
        distance_matrix <- sp::spDists(x = as.matrix(cell), y = as.matrix(rcc_df_copy[,c('x','y')]))
        rownames(distance_matrix) <- rcc_df_copy[j, 'cell_i']
        colnames(distance_matrix) <- rcc_df_copy[, 'cell_i']
        close_clone_cells <- colnames(distance_matrix)[as.vector(distance_matrix[1,] < dist)]
        p()
        as.character(close_clone_cells) # need to explicitly call as.character() here or the returned list of vectors can be converted to numerics.
    })
    return(neighbor.list)
}
# this function is the same as above but it relies on globally defined variables.
get_radial_neighbors_parallel_globals <- function(brrrr) { 
    # function go brrrr (brrrr == c(1:nrows(rcc_df_copy))) (can also do subsets)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    neighbor.list <- future_lapply(brrrr, future.seed = TRUE, FUN = function(j) {
        cell <- rcc_df_copy[j, c('x','y')] # region_cell_coords_copy[j, c('x','y')]
        distance_matrix <- sp::spDists(x = as.matrix(cell), y = as.matrix(rcc_df_copy[,c('x','y')]))
        rownames(distance_matrix) <- rcc_df_copy[j, 'cell_i']
        colnames(distance_matrix) <- rcc_df_copy[, 'cell_i']
        close_clone_cells <- colnames(distance_matrix)[as.vector(distance_matrix[1,] < dist)]
        p()
        as.character(close_clone_cells) # need to explicitly call as.character() here or the returned list of vectors can be converted to numerics.
    })
    return(neighbor.list)
}

# This loop is a monstrosity. I am sorry.
# save.image(file=paste0(out_dir, "/", opt$sample, '_SMITE_session.RData'))
for (var_allele in variant_alleles) {
    # when it is working place the below in a loop
    # var_allele = "LDHB-p-Q307---ALT-T"
    # var_allele = "APC-p-S1298Ffs--3-ALT-T"
    # var_allele = "TPD52L1-p-A21---ALT-T"
    # var_allele = "KRAS-p-G12D-ALT-T"
    # var_allele = "BAP1-p-T93A-ALT-C"
    # var_allele = 'GNAS-p-R201C-ALT-T'
    print(paste0("Determining mutant tile thresholds for: ", var_allele))
    g_var_allele <- gsub("\\+",".", gsub("-",".", var_allele)) # ggplot breaks if you include "-" or "+" in column name.
    # preserve integrity of clone_frequency_df in case you need to come back to it.
    var_cell_mutant_df <- clone_frequency_df
    # loop over and convert all of the tile size probe classifications to counts data.
    for (tile_size_str in probe_cell_assignment_cols) {
        var_cell_mutant_df[, tile_size_str] <- as.numeric(grepl(var_allele, var_cell_mutant_df[, tile_size_str]))
    }
    # print(head(var_cell_mutant_df, n = 3))
    var_cell_mutant_col <- paste0("mutant_tile_frequency_", var_allele)
    var_cell_mutant_df[, var_cell_mutant_col] <- rowSums(var_cell_mutant_df[,probe_cell_assignment_cols])
    tmp_df <- var_cell_mutant_df[, c('barcode', var_cell_mutant_col)]
    rownames(tmp_df) <- tmp_df[, "barcode"]
    tmp_df[, "barcode"] <- NULL
    obj <- AddMetaData(obj, metadata=tmp_df, col.name = var_cell_mutant_col)
    
    # rename the input to remove certain special characters from col names that are not compatible with formula
    # not using glm's or glmm's anymore so this can be skipped but leaving the infrastructure here in case anyone wants to comeback to try it.
    # I wasted so much time trying different structured modeling approaches.
    var_cell_dist_col <- paste0("min_distance_to_", var_allele)
    var_cell_dist_thresh_col <- paste0("min_distance_to_", var_allele,"_thresholding")
    input_counts_data_no_zeros <- obj@meta.data[(obj_cancer_cell_mask & (obj@meta.data[, var_cell_mutant_col]!= 0)), c('barcode', var_cell_mutant_col, var_cell_dist_col, var_cell_dist_thresh_col)]
    var_cell_mutant_col.frm <- gsub("-",".", var_cell_mutant_col)
    var_cell_mutant_col.frm <- gsub("\\+",".", var_cell_mutant_col.frm)
    var_cell_dist_col.frm <- gsub("-",".",var_cell_dist_col)
    var_cell_dist_col.frm <- gsub("\\+",".", var_cell_dist_col.frm)
    var_cell_dist_thresh_col.frm <- gsub("-",".",var_cell_dist_thresh_col)
    var_cell_dist_thresh_col.frm <- gsub("\\+",".", var_cell_dist_thresh_col.frm)
    input_counts_data_no_zeros[, var_cell_mutant_col.frm] <- input_counts_data_no_zeros[, var_cell_mutant_col]
    input_counts_data_no_zeros[, var_cell_dist_col.frm] <- input_counts_data_no_zeros[, var_cell_dist_col]
    input_counts_data_no_zeros[, var_cell_dist_thresh_col.frm] <- input_counts_data_no_zeros[, var_cell_dist_thresh_col]
    input_counts_data_no_zeros[, var_cell_mutant_col] <-NULL
    input_counts_data_no_zeros[, var_cell_dist_col] <-NULL
    input_counts_data_no_zeros[, var_cell_dist_thresh_col] <-NULL
    print(head(input_counts_data_no_zeros))
    
    
    # automate noise floor fallback based on normal cells.
    var_normal_mutant_col <- paste0("normal_mutant_tile_frequency_", var_allele)
    var_normal_mutant_df <- normal_var_frequency_df
    for (tile_size_str in tile_cell_assignment_cols) {
        var_normal_mutant_df[, tile_size_str] <- as.numeric(grepl(var_allele, var_normal_mutant_df[, tile_size_str]))
    }
    # print(head(var_cell_mutant_df, n = 3))
    var_normal_mutant_df[, var_normal_mutant_col] <- rowSums(var_normal_mutant_df[,tile_cell_assignment_cols])
    tmp_df <- var_normal_mutant_df[, c('barcode', var_normal_mutant_col)]
    rownames(tmp_df) <- tmp_df[, "barcode"]
    tmp_df[, "barcode"] <- NULL
    
    obj <- AddMetaData(obj, metadata=tmp_df, col.name = var_normal_mutant_col)
    var_normal_mutant_col.frm <- gsub("-",".", var_normal_mutant_col)
    var_normal_mutant_col.frm <- gsub("\\+",".", var_normal_mutant_col.frm)
    
    if (!(opt$no_plots)) {
        if (opt$image_qc_plots) {
            if (distance_type == 'variant') {
                pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_variant_distance_cell_scatter.pdf"), useDingbats = F,height=6, width = 8)
                p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[var_cell_dist_col.frm]], y = .data[[var_cell_mutant_col.frm]])) + 
                    force_panelsizes(rows = unit(4, "in"),
                                     cols = unit(4, "in")) +
                    rasterize(geom_point(alpha = 0.1, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=300) + # rasterize this just this layer for more efficient pdf loading. It only rasterizes the points.
                    theme_classic() +
                    labs( x = paste0(gsub("_"," ",var_cell_dist_col)),
                          y = paste0(gsub("_"," ",var_cell_mutant_col)),
                          title = paste0("Distribution of cancer cells present in mutant ",var_allele," tiles by minimum distance between cancer cells with variant probes")) +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(color='black',size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          aspect.ratio=1,
                          plot.title = element_textbox_simple(color='black', hjust = 2, vjust=0))
                suppressWarnings(print(p1))
                dev.off()
            }
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_distance_threshold_on_cell_scatter.pdf"), useDingbats = F,height=6, width = 8)
            p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[var_cell_dist_thresh_col.frm]], y = .data[[var_cell_mutant_col.frm]])) + 
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.1, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=300) + # rasterize this just this layer for more efficient pdf loading. It only rasterizes the points.
                theme_classic() +
                labs( x = paste0(gsub("_"," ",var_cell_dist_thresh_col)),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      title = paste0("Distribution of cancer cells present in mutant ",var_allele," tiles by distance to closest variant transcript detected")) +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color='black',size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      plot.title = element_textbox_simple(color='black', hjust = 2, vjust=0))
            suppressWarnings(print(p1))
            dev.off()
        }
    }
    if (!(opt$no_plots)) {
        if (opt$image_qc_plots) {
            pdf(paste0(out_dir,"/", trial_dir, "/", opt$sample,"_",var_allele,"_mutant_distance_imagedimplot.pdf"), useDingbats = F, height = 7, width = 8)
            p1 <- rasterize(ImageFeaturePlot(obj, fov = query_fov, features = var_cell_mutant_col, border.color= NA, axes = TRUE) + 
                                scale_fill_continuous(type="viridis", 
                                                      na.value="grey30") + 
                                theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
            print(p1)
            # the column sqrt.var_cell_dist_col.frm has NA values in the compelete object because we did not include any normal cells in the measurements. 
            # This causes the cell polygons on the plot to look really weird and broken up. In order to fix this we need to need to either assing some non-NA values to the cells with NA or we need to create a new FOV without the. 
            # I am going to do the second becuase it keeps the plot cleaner by retaining a focus on the cancer cells.
            p1 <- rasterize(ImageFeaturePlot(obj, fov = cancer_sub_fov_snv, features = var_cell_dist_thresh_col, border.color= NA, axes = TRUE) + 
                                scale_fill_continuous(type="viridis", 
                                                      na.value="grey30") + 
                                theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
            print(p1)
            dev.off()
            if (distance_type =='variant') {
                p1 <- rasterize(ImageFeaturePlot(obj, fov = cancer_sub_fov_snv, features = var_cell_dist_col, border.color= NA, axes = TRUE) + 
                                    scale_fill_continuous(type="viridis", 
                                                          na.value="grey30") + 
                                    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                    coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
                print(p1)
                dev.off()
            }
        }
    }
    
    # use the square root of distance. This is more robust for if the dataset has not been filtered to exclude stuff outside of the section area (can sometimes get cells way out in space that )
    sqrt.var_cell_dist_col.frm <- paste0("sqrt.", var_cell_dist_col.frm)
    input_counts_data_no_zeros[, sqrt.var_cell_dist_col.frm] <- input_counts_data_no_zeros[, var_cell_dist_col.frm] # first copy to handle the -1 values (don't break plots)
    distance_mask <- input_counts_data_no_zeros[, var_cell_dist_col.frm] >= 0
    input_counts_data_no_zeros[distance_mask, sqrt.var_cell_dist_col.frm] <- sqrt(input_counts_data_no_zeros[distance_mask, var_cell_dist_col.frm]) # then replace the non-negative values.
    obj@meta.data[, sqrt.var_cell_dist_col.frm] <- obj@meta.data[, var_cell_dist_col]
    distance_mask <- ((obj@meta.data[, var_cell_dist_col] >= 0) & !(is.na(obj@meta.data[, var_cell_dist_col])))
    obj@meta.data[distance_mask, sqrt.var_cell_dist_col.frm] <- sqrt(obj@meta.data[distance_mask, var_cell_dist_col])
    
    sqrt.var_cell_dist_thresh_col.frm <- paste0("sqrt.", var_cell_dist_thresh_col.frm)
    input_counts_data_no_zeros[, sqrt.var_cell_dist_thresh_col.frm] <- input_counts_data_no_zeros[, var_cell_dist_thresh_col.frm] # first copy to handle the -1 values (don't break plots)
    distance_mask <- input_counts_data_no_zeros[, sqrt.var_cell_dist_thresh_col.frm] >= 0
    input_counts_data_no_zeros[distance_mask, sqrt.var_cell_dist_thresh_col.frm] <- sqrt(input_counts_data_no_zeros[distance_mask, var_cell_dist_thresh_col.frm]) # then replace the non-negative values.
    obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm] <- obj@meta.data[, var_cell_dist_thresh_col]
    distance_mask <- ((obj@meta.data[, var_cell_dist_thresh_col] >= 0) & !(is.na(obj@meta.data[, var_cell_dist_thresh_col])))
    obj@meta.data[distance_mask, sqrt.var_cell_dist_thresh_col.frm] <- sqrt(obj@meta.data[distance_mask, var_cell_dist_thresh_col])
    
    # initial sqrt plot
    # if (opt$image_qc_plot) { 
    # decided to always generate this plot as I think it is important for the interpretation of the data.
    if (!(opt$no_plots)) {
        pdf(paste0(out_dir,"/", trial_dir, "/", opt$sample,"_",var_allele,"_mutant_sqrt_distance_imagedimplot.pdf"), useDingbats = F, height = 7, width = 8)
        p1 <- rasterize(ImageFeaturePlot(obj, fov = query_fov, features = var_cell_mutant_col, border.color= NA, axes = TRUE) + 
                            scale_fill_continuous(type="viridis", 
                                                  na.value="grey30") + 
                            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                            coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        print(p1)
        p1 <- rasterize(ImageFeaturePlot(obj, fov = cancer_sub_fov_snv, features = sqrt.var_cell_dist_thresh_col.frm, border.color = NA, axes = TRUE) + 
                            scale_fill_continuous(type="viridis", 
                                                  na.value="grey30") + 
                            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                            coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
        print(p1)
        if (distance_type == 'variant') {
            p1 <- rasterize(ImageFeaturePlot(obj, fov = cancer_sub_fov_snv, features = sqrt.var_cell_dist_col.frm, border.color = NA, axes = TRUE) + 
                                scale_fill_continuous(type="viridis", 
                                                      na.value="grey30") + 
                                theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                coord_fixed(ratio=1) , layers="Polygon", dpi=1200) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
            print(p1)
        }
        dev.off()
        if (opt$image_qc_plot) {
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_sqrt_distance_threshold_on_cell_scatter.pdf"), useDingbats = F,height=6, width = 8)
            p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], y = .data[[var_cell_mutant_col.frm]])) + 
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.05, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=300) +
                labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_thresh_col)," positive cell)"),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      title = paste0("Distribution of cancer cells present in mutant ",var_allele," tiles by distance to closest variant cell.")) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color='black',size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color='black', hjust = 2, vjust=0)) #color = "black", size = 12),
            suppressWarnings(print(p1))
            dev.off()
            if (distance_type == 'variant') {
                pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_sqrt_distance_cell_scatter.pdf"), useDingbats = F,height=6, width = 8)
                p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_col.frm]], y = .data[[var_cell_mutant_col.frm]])) + 
                    force_panelsizes(rows = unit(4, "in"),
                                     cols = unit(4, "in")) +
                    rasterize(geom_point(alpha = 0.05, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi = 300) +
                    labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                          y = paste0(gsub("_"," ",var_cell_mutant_col)),
                          title = paste0("Distribution of cancer cells present in mutant ",var_allele," tiles by square root of the minimum distance between cancer cells with variant probes")) +
                    theme_classic() +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(color='black',size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          aspect.ratio=1,
                          # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                          plot.title = element_textbox_simple(color='black', hjust = 2, vjust=0))
                suppressWarnings(print(p1))
                dev.off()
            }
        }
    }
    # okay so the scatter plots show that there appears to be multiple distributions.
    # I say this because it looks like the distribution on the y-axis is bimodal.
    # and the cloud of points on the lower part of the y-axis separates into two distinct clusters.
    # One of which looks like it could be a normal distribution and the other one looks like it could be the result of an inverse power
    # I am wondering if one of these belongs to certain cells either randomly caught or resulting in one off tiles of their own past a certain size 
    # while the other might belongs to neoplastic cells at the edge of a tumor region. Need some way to determine noise. 
    
    # After extensively testing different distributions and modeling approaches I think I need to just fallback to density estimation instead. Travis was right.
    # The distribution in n-modal over a where n is the dependent on number of clone regions with varying density of cancer cells/variant expression patterns. 
    # This cannot be easily modeled with a standard distribution and because of the diversity of disease presentations probably cannot be accurately simply modeled
    # So we need to use density estimation approaches as a fallback.
    
    # observations on HT260C1 during testing:
    # Okay after looking at the above two plots it seems clear that in the event there is a single solid chunk of tumor that it will kind of form it's own distribution.
    # That is the red solid chunk of mutant tumor.
    # The scattered points we see above the line are scattered cells far out in either the stroma or necrotic region that were still labeled as cancer during cell typing.
    # These were the cells that I was expecting to see.
    # However, it appears that when there are less dense regions of the mutant population it is possible to get a multimodal distribution. 
    # This second grouping then forms it's own smaller distribution that appears to be a scaled down version of the first 
    # we can pretend that it is gaussian even though I am 95% sure it is not going to be.
    # The second smaller grouping also appears to have a similar short tail that follows it.
    
    # The best I can reason out is if I wanted to build a density model the way I had been thinking of trying to approach it then,
    # I would have to figure out how to simulate the density of mixing based on known regions of maximal density.
    # And I would have to do that N times where N is the number of clones in the sample (yay damped harmonics).
    # The frequency of these regions being classified as mutant tiles would probably look something like kp, kp/2, kp/3, ... kp/N assuming you have multiple clones mixed together 
    # In this k would be the proportion of the clone being evaluated in the mixture. p would be the proportion of cancer in that region. 
    # Depending on the localized region this could differ for each sample.
    # After extensive testing of trying different approaches for modeling I don't think this is going to work all that well. 
    # To do this though I would need each section to have a region that is nearly pure for the clone we are interested in evaluating and this may not be realistic.
    
    
    ######
    # V23 commented out the below parts.
    ######
    normal_counts_data <- obj@meta.data[((obj@meta.data["neoplasm_normal_unknown"] == "normal")), c('barcode', var_normal_mutant_col)]
    normal_counts_data[, var_normal_mutant_col.frm] <- normal_counts_data[, var_normal_mutant_col]
    # normal_counts_data[,var_normal_mutant_col] <-NULL
    # normal_emprirical_pmf_ci_thesholds <- get_PMF_95ci_threshold(input_data = normal_counts_data, pmf_col = var_normal_mutant_col.frm, var = var_allele)
    # print("Normal 95CI thresholds With zeros:")
    # print(normal_emprirical_pmf_ci_thesholds)
    normal_counts_data_no_zeros <- obj@meta.data[((obj@meta.data["neoplasm_normal_unknown"] == "normal") & (obj@meta.data[, var_normal_mutant_col]!= 0)), c('barcode', var_normal_mutant_col)]
    normal_counts_data_no_zeros[, var_normal_mutant_col.frm] <- normal_counts_data_no_zeros[, var_normal_mutant_col]
    # normal_counts_data_no_zeros[,var_normal_mutant_col] <-NULL
    # normal_emprirical_pmf_ci_thesholds_no_zeros <- get_PMF_95ci_threshold(input_data = normal_counts_data_no_zeros, pmf_col = var_normal_mutant_col.frm, var = var_allele)
    # print("Normal 95CI thresholds No zeros:")
    # print(normal_emprirical_pmf_ci_thesholds_no_zeros)
    
    
    # I am implementing a the fallback noise threshold for removing stuff. 
    # My hope is that this will help to mitigate against mutant cells taking up a small fraction of total cells. 
    # If this were to happen it would result in any sort of 95% CI thresholds including mostly cells only present in a small number of tiles and are unlikely to be mutant.
    # The default value specified here was determined empirically through initial testing on HT260C1 LDHB1,
    # which found that decent specificity to probe positive region was in cells found to be mutant in 14/96 tile sizes evaluated. This is about 15%. 
    # This is not to say that the current value wouldn't change with increasing tiles size. 
    # I suspect that the floor would need to increase as we evaluate larger and larger tile sizes, but for a max of 1mm x 1mm tile this seems to work. 
    # If there are any probes that are even less sensitive than the ones we have evaluated so far then this may need to be adjusted.
    # noise_floor_fallback_freq <- (3/20)*(length(tile_sizes)) # used during early testing (96 tile sizes used during testing)
    if (noise_floor_num < 0) {
        # for (i in 1:1000) {
        #     eval_scale <- 10^seq(1,-1, length.out = i)
        #     if (1 %in% eval_scale) {
        #         print(i)
        #     }
        # }
        # num_bw_eval = 202 
        # eval_scale <- 10^seq(2,-1, length.out = num_bw_eval)
        num_bw_eval = 201 
        # This is the first value above 200 that ensures the bw.SJ estimation is one of the evaluated bw when checking the number of modes.
        # Increasing this further beyond 200 just makes the bootstrap take a lot (and I do mean a lot) longer without an large change in bw estimation.
        eval_scale <- 10^seq(1,-1, length.out = num_bw_eval)
        n_bootstrap_normal <- ceiling(as.numeric(opt$normal_bootstrap_iterations))
        if (n_bootstrap_normal > 0 ) {
            noise_floor_vec <- c()
            normal_subsample_number <- as.numeric(opt$normal_subsample_number)
            input_norm_boot_data <- normal_counts_data[, var_normal_mutant_col.frm]
            total_norm <- length(input_norm_boot_data)
            if (normal_subsample_number <= 0) {
                n_normal <- total_norm
            } else if (normal_subsample_number > 1) {
                n_normal <- round(normal_subsample_number)
            } else {
                n_normal <- ceiling(normal_subsample_number*length(normal_subsample_number)) # use ceiling so you don't accidentally use 0 cells.
            }
            if (n_normal > total_norm) {
                n_normal <- total_norm
            }
            n_tile_sizes10 <- 10*length(tile_sizes)
            if (n_normal < n_tile_sizes10) {
                n_normal <- n_tile_sizes10
            }
            print(paste0("Using ",n_normal," cells during normal bootstrapping."))
            print(paste0(var_allele, " beginning normal tile bootstrap to identify noise floor threshold. This can take a while."))
            start_boot_time <- Sys.time()
            if (ncores > 1) {
                plan(multisession, workers=ncores)
            } else {
                plan(sequential)
            }
            progressr::handlers(global = TRUE)
            progressr::handlers(handler_txtprogressbar(style = 3L)) # Don't set `file = stdout()` of handler_txtprogressbar(file = stdout()) or the progress bar is only printed after all of the iterations complete.
            bootstrap_normal_noise_parallel <- function(brrrr) { # function go brrrr
                p <- progressr::progressor(along = brrrr)
                set.seed(seed) # makes it reproducible
                normal.kde.fit.df.list <- future_lapply(brrrr, future.seed = TRUE, FUN = function(i) {
                    normal_data <- base::sample(x = input_norm_boot_data, size=n_normal, replace=TRUE)
                    min_normal <- min(normal_data)
                    max_normal <- max(normal_data)
                    normal_set <- c(min_normal:max_normal)
                    normal_set_length <- length(normal_set)
                    ordered_normal_set <- ordered(normal_set, levels = normal_set)
                    ordered_normal_data <- ordered(normal_data, levels = normal_set)
                    normal.kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, type = "discrete", deg = 2) 
                    normal.pmf <- dkde1d(x = ordered_normal_set, normal.kde.fit)
                    normal.kde.fit.df <- data.frame(x = normal_set,
                                                    y = normal.pmf,
                                                    bootstrap_iter=rep(i, length(normal_set)))
                    # If you want to use the grid points and value approximation from kde1d then uncomment this block. Often times this can take longer.
                    # normal.kde.fit.df <- data.frame(x = (normal.kde.fit$grid_points)+min_normal,
                    #                                 y = normal.kde.fit$values)
                    # normal.kde.fit.df <- normal.kde.fit.df[((normal.kde.fit.df$x >= min_normal) & (normal.kde.fit.df$x <= max_normal)), ]
                    # normal.kde.fit.df[(normal.kde.fit.df$x == min_normal), "y"] = normal.pmf[0]
                    # normal.kde.fit.df[(normal.kde.fit.df$x == max_normal), "y"] = normal.pmf[length(normal.pmf)]
                    normal.bw <- normal.kde.fit$bw
                    # the estimated bw for the normal data is typically very low (due to a near constant large peak at 0).
                    normal.bw_eval <- normal.bw * eval_scale
                    # if we want to try using a spline() loess() or gam() fit and curvature method then we should use the following to regularly space the intervals that we evaluate the bw at (it takes a lot longer and the results are not as good.)
                    # normal.bw_eval <- unique(c((c(1:15)*(normal.bw/15)), seq(normal.bw, 100*normal.bw, normal.bw/15))) # need near uniform spaced steps for manual approximation if it is selected.
                    normal.bw_eval <- sort(normal.bw_eval, decreasing=TRUE)
                    m <- mean(normal.kde.fit.df$x)
                    id <- 1
                    all_ids <- c(id)
                    normal_modes_lst <- lapply(normal.bw_eval, function(h) {
                        kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, bw = h, type = "discrete", deg = 2)
                        # kde.fit.df <- data.frame(x = (kde.fit$grid_points) + min_normal, # don't use values from grid points because sometimes the spline that is generated by kde1d gives weired results if the data is very sparse at the tail end of the distributions. The raw pmf does not have this problem so use that instead.
                        #                          y = kde.fit$values)
                        pmf <- dkde1d(x = ordered_normal_set, kde.fit)
                        # kde.fit.df <- kde.fit.df[(kde.fit.df$x >= min_normal) & kde.fit.df$x <= max_normal, ]
                        # kde.fit.df[(kde.fit.df$x == min_normal), "y"] = pmf[1]
                        # kde.fit.df[(kde.fit.df$x == max_normal), "y"] = pmf[length(pmf)]
                        kde.fit.df <- data.frame(x = normal_set,
                                                 y = pmf)
                        m.new <- sort(findmodes(kde.fit.df)) # get modes in KDE at bw=h
                        # If the very edge of the normal_set has a higher value than the next closest by the current calculations it could be considered a mode. 
                        # The findmodes function as it is currently written cannot handle this. We handle the edges here.
                        # If you are using grid points approximation for the pmf then comment out this if block.
                        len_pmf <- length(pmf)
                        if (len_pmf > 1) {
                            if (pmf[1] > pmf[2]) {
                                m.new <- sort(unique(c(normal_set[1], m.new)))
                            } 
                            if (pmf[len_pmf - 1] < pmf[len_pmf]) {
                                m.new <- sort(unique(c(m.new, normal_set[len_pmf])))
                            }
                        }
                        # Associate each previous mode with a nearest new mode.
                        d <- outer(m.new, m, function(x,y) abs(x-y)) # calculate distance from each m.new to m
                        j <- apply(d, 2, which.min) # find the index of the min value.
                        g <- rep(NA_integer_, length(m.new)) # create empty vector for assigning mode ids.
                        g[j] <- id[1:ncol(d)] # assign each mode with id the nearest mode in the prior iteration.
                        # Create new ids for new modes that appear.
                        k <- is.na(g) # boolean mask of unassigned
                        # g[k] <- (sum(!k)+1):length(g) # create vector of new ids and assign at boolean masked positions to g
                        # it is possible for one mode to disappear into another. This can cause g to shrink. If this happens the next time g expands it will repeat an id across different modes. need to track all ids assigned and update g based only on new ids rather than length of g.
                        new_ids <- c((max(all_ids)+1):(max(all_ids)+1+sum(k)))[] # use the universal all_ids list to keep track of all previously assigned ids to then only assign updates.
                        g[k] <- new_ids[1:sum(k)]
                        # It is safe to use `<<-` here because we pre-define id, all_ids, and m in each future_lapply() iteration local environemnt that this lapply is nested in. `<<-` only goes up the global > local > local nested env chain until it reaches a point where the variable is already defined and then updates it. # Source - https://stackoverflow.com/a/10904810 # Posted by Dason, modified by community.
                        id <<- g # update id with g
                        all_ids <<- unique(c(all_ids, id))
                        id <<- g # update id with g
                        m <<- m.new # update m with new
                        data.frame(bw=h, Mode=m.new, id=g) # return dataframe of stuff as entry for position h in list.
                    })
                    bwh.modes <- do.call(rbind, args=normal_modes_lst)
                    bwh.modes$id <- factor(bwh.modes$id)
                    # print('bwh.modes')
                    # print(bwh.modes)
                    bw_elbow_lst <- lapply(c(1:length(normal.bw_eval)), function(h) {
                        h.bw <- normal.bw_eval[h]
                        n.modes <- nrow(bwh.modes[bwh.modes$bw == h.bw,])
                        data.frame(bw=h.bw, n.Modes=n.modes, scale = h)
                    })
                    bw_normal_elbow_df <- do.call(rbind, args=bw_elbow_lst)
                    bw_normal_elbow_df <- bw_normal_elbow_df[order(bw_normal_elbow_df$bw, decreasing=FALSE),]
                    # print('bw_normal_elbow_df')
                    # print(bw_normal_elbow_df)
                    # need to filter to only the first instance of a specific number of modes occurring otherwise we end up with a lot of points with zero curvature that throws everything off if we try to use the spline.
                    first_mode_points <- c()
                    mode_list <- c()
                    for (j in 1:nrow(bw_normal_elbow_df)) {
                        n_modes <- bw_normal_elbow_df$n.Modes[j]
                        if (!(n_modes %in% mode_list)) {
                            mode_list <- c(mode_list, n_modes)
                            first_mode_points <- c(first_mode_points, j)
                        }
                    }
                    if (bw_used == 'spline') { 
                        # spline implementation can result in C stack usage errors so only do this if the user asks for it.
                        # the method of fitting a smooth spline to the data (even just a subset of the data) and then taking the max curvature from the 2nd derivative of that curve 
                        # does not work consistently now that we are increasing the bw up very high to make sure that we are looking at where the number of modes becomes 1. 
                        # This is because the number of modes is a discrete measurement and the number of unique values is much less than the number of measurements a strict spline fit will wiggle up and down. 
                        # I tried switching to using loess() instead of smooth.spline(), changing the span and spar values respectively and they didn't work.
                        # I then tried gam() but that also didn't make much of a difference..
                        # so far the current elbow_point() function seems to work best but it is still not as consistent as I would like.
                        # I recommend just sticking with the kneedle or max method used below.
                        bw_normal_elbow_df_nozero <- bw_normal_elbow_df[first_mode_points,]
                        elbow <- elbow_point( x=bw_normal_elbow_df$scale, y=bw_normal_elbow_df$n.Modes)
                        # elbow <- elbow_point_gam( x=bw_normal_elbow_df$scale, y=bw_normal_elbow_df$n.Modes) 
                        # no not use the nozero / noconstant estimation method.
                        # the spline elbow_point() uses sometimes deviated by a large amount during testing which resulted in inconsistent bw estimates when using the nozero/noconstant method.
                        # elbow_noconstants <- elbow_point( x=bw_normal_elbow_df_nozero$scale, y=bw_normal_elbow_df_nozero$n.Modes) 
                        elbow_x <- round(elbow$x)
                        # I'm not 100% certain that the below is necessary but am including it just in case
                        if (elbow_x > max(bw_normal_elbow_df$scale)) {
                            elbow_x <- max(bw_normal_elbow_df$scale)
                        } else if (elbow_x < min(bw_normal_elbow_df$scale)) {
                            elbow_x <- min(bw_normal_elbow_df$scale)
                        }
                        spline_curve_bw = bw_normal_elbow_df[(bw_normal_elbow_df$scale == elbow_x), 'bw']
                        # max_curve_bw_spar = bw_normal_elbow_df[(bw_normal_elbow_df$scale == round(elbow_spar$x)), 'bw']
                        # # max_curve_bw_noconstants = bw_normal_elbow_df[(bw_normal_elbow_df$scale == round(elbow_noconstants$x)), 'bw']
                        elbow_spline_df <- data.frame(x = bw_normal_elbow_df$bw,
                                                      y = rev(elbow$fitApprox$y))
                        # # elbow_spline_noconstants_df <- data.frame(x = bw_normal_elbow_df_nozero$bw,
                        # #                                           y = rev(elbow_noconstants$fitApprox$y))
                        # elbow_spline_gam_df <- data.frame(x = bw_normal_elbow_df_nozero$bw,
                        #                                    y = rev(elbow_spar$fitApprox$y))
                    }
                    # I can also try fitting a line from one end to the other of my data and just find the point with the maximum absolute deviation from that line. 
                    # I looked it up later and it turns out this is called the kneedle algorithm. https://raghavan.usc.edu/papers/kneedle-simplex11.pdf
                    # the actual implementation describes fitting a spline which I do not want to do because sometimes the spline will form a sharp early dip before rising back up to where the rest of the data is. 
                    # Then it continues down. This early local minima will have high curvature and sometimes the kneedle is called there as well but there are no actual data points in the sharp dip of the spline at the local minima.
                    # So for this purpose I will skip the spline approximation for now.
                    x1_bw <- min(bw_normal_elbow_df$bw) # x1
                    x2_bw <- max(bw_normal_elbow_df$bw) # x2
                    y1_n_mode <- bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == x1_bw] # y1
                    y2_n_mode <- bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == x2_bw] # y2
                    normal_bw_mode_slope <- (y2_n_mode - y1_n_mode)/(x2_bw-x1_bw)
                    y_int <- y1_n_mode - (normal_bw_mode_slope * x1_bw)
                    residual_vec <- c()
                    for (bw in bw_normal_elbow_df$bw) {
                        y_measured <-  bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == bw]
                        y_calc <- (normal_bw_mode_slope * bw) + y_int
                        residual <- y_measured - y_calc
                        residual_vec <- c(residual_vec, residual)
                    }
                    bw_normal_elbow_df$knee_residual <- residual_vec
                    # print('residual_vec')
                    # print(residual_vec)
                    if (all(residual_vec >=0)) {
                        max_abs_residual <- residual_vec[length(residual_vec)] 
                        # if all bw are above the line then a strict application of the kneedle algorithm optimizing for maximum absolute value of the residuals is probably not a good approach.
                        # it would result in us selecting something with a really high number of modes. 
                        # For such a spiky distribution the rest of the implementation would result in an extremely low approximation of the noise floor.
                        # If instead we are using the kneedle approximation to try to get the point on the curve with the minimum residual (not absolute value),
                        # then we would need to select between the two ends of the curve would have residuals of 0.
                        # From that we could either take the average/middle value or one of the two values at the ends of the curve. 
                        # For now, I think it would be best to just take the value at the end of the curve. With the way things are currently implemented this is a more stringent approach (results in higher noise floor estimates).
                        # As far as I can tell during testing this only really becomes a problem for very small regions of mutant cancer cells.
                    } else {
                        max_abs_residual <- residual_vec[which((residual_vec == min(residual_vec)))][length(residual_vec[which((residual_vec == min(residual_vec)))])] # requiring that value be below the curve to # if there is a tie then get the larger bw.
                    }
                    # print('max_abs_residual')
                    # print(max_abs_residual)
                    kneedle_max_residual_bw <- bw_normal_elbow_df$bw[bw_normal_elbow_df$knee_residual == max_abs_residual]
                    # print('kneedle_max_residual_bw')
                    # print(kneedle_max_residual_bw)
                    max_bw <- max(c(kneedle_max_residual_bw, normal.bw))
                    # print('max_bw')
                    # print(max_bw)
                    if (bw_used == 'max') {
                        elbow_bw <- max_bw
                    } else if (bw_used == 'kneedle') {
                        elbow_bw <- kneedle_max_residual_bw
                    } else if (bw_used == 'spline') {
                        elbow_bw <- spline_curve_bw
                    } else {
                        elbow_bw <- normal.bw
                    }
                    # print('elbow_bw')
                    # print(elbow_bw)
                    elbow_bw <- elbow_bw[length(elbow_bw)]
                    # critical bandwidth estimation
                    normal_dkde1d.n.modes <- length(bwh.modes[bwh.modes$bw == elbow_bw, 'id']) # initial modality assuming the max_bw is a good estimate.
                    # print('normal_dkde1d.n.modes')
                    # print(normal_dkde1d.n.modes)
                    
                    bw_normal_elbow_df_crit <- bw_normal_elbow_df[bw_normal_elbow_df$bw <= elbow_bw,] 
                    
                    normal_dkde1d.bw.crit.bw.below <- max(bw_normal_elbow_df_crit[bw_normal_elbow_df_crit$n.Modes > normal_dkde1d.n.modes, "bw"])
                    # print('normal_dkde1d.bw.crit.bw.below')
                    # print(normal_dkde1d.bw.crit.bw.below)
                    
                    normal_dkde1d.bw.crit <- normal.bw_eval[which(normal.bw_eval == normal_dkde1d.bw.crit.bw.below)-1] # one bw size up
                    # print('normal_dkde1d.bw.crit')
                    # print(normal_dkde1d.bw.crit)
                    
                    # modes at the critical bandwidth
                    normal_modes_vec <- sort(bwh.modes[bwh.modes$bw == normal_dkde1d.bw.crit, 'Mode'])
                    # print('normal_modes_vec')
                    # print(normal_modes_vec)
                    # 
                    # print('normal_dkde1d.bw.crit')
                    # print(normal_dkde1d.bw.crit)
                    kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, bw = normal_dkde1d.bw.crit, type = "discrete", deg = 2)
                    # the following error results from the above line if normal_dkde1d.bw.crit is empty or zero. If this happens it means the crit bw was not selected correctly.
                    # Progress interrupted by Rcpp::not_compatible condition: Expecting a single value: [extent=0]. 
                    # Error in eval(expr, p) : Expecting a single value: [extent=0].                 
                    # Calls: bootstrap_normal_noise_parallel ... resolve.list -> signalConditionsASAP -> signalConditions
                    pmf <- dkde1d(x = ordered_normal_set, kde.fit)
                    kde.fit.df <- data.frame(x = normal_set,
                                             y = pmf)
                    # get antimodes in KDE at bw = dkde1d.bw.crit
                    m.count <- length(normal_modes_vec)
                    if (m.count > 1) {
                        # get the antimodes
                        antimodes_vec <- sort(findantimodes(kde.fit.df))
                        # filter to only include values contained between the modes. due to how we are running the calc it can return antimodes outside the modes.
                        antimodes_vec <- antimodes_vec[ (antimodes_vec > normal_modes_vec[1]) & (antimodes_vec < normal_modes_vec[m.count])]
                    } else {
                        antimodes_vec <- c()
                    }
                    print(paste0('i: ',i))
                    print(paste0('modes: ', paste(normal_modes_vec, collapse=', ')))
                    print(paste0('anitmodes: ', paste(antimodes_vec, collapse=', ')))
                    zero_PMF_normal <- TRUE
                    while (zero_PMF_normal) {
                        if (length(antimodes_vec) > 0) {
                            lowest_antimode <- antimodes_vec[1]    
                        } else {
                            lowest_antimode <- max_normal
                        }
                        eval_range <- min_normal:floor(lowest_antimode)
                        pmf_vec <- sapply(eval_range, function(val) {
                            dkde1d(ordered(val, levels = normal_set), normal.kde.fit)
                        })
                        if (any(pmf_vec != 0)) {
                            zero_PMF_normal <- FALSE
                            cumsum_pmf_vec <- cumsum(pmf_vec)
                            upper95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) > 0.975
                            noise_floor <- eval_range[upper95ci_bool_mask][1]
                        } else {
                            antimodes_vec <- antimodes_vec[antimodes_vec > lowest_antimode]
                            if (length(antimodes_vec) == 0) {
                                antimodes_vec <- c()
                                noise_floor <- max_normal
                                zero_PMF_normal <- FALSE
                                break
                            }
                        }
                    }
                    print(paste0('iteration noise floor: ', noise_floor))
                    normal.kde.fit.df$noise_floor <- rep(noise_floor, times=length(normal.kde.fit.df$x))
                    p()
                    normal.kde.fit.df
                })
                print("recombining outputs")
                composite.normal.kde.fit.df <- do.call(rbind, normal.kde.fit.df.list)
                return(composite.normal.kde.fit.df)
            }
            bootstrapped_normal.kde.fit.df <- bootstrap_normal_noise_parallel(1:n_bootstrap_normal)
            progressr::handlers(global = FALSE)
            plan(sequential)
        }
        print(paste0('Bootstrapping normal cells in mutant tile frequency finished!'))
        print(paste0("Bootstrapping normal cell duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
        print('Running noise floor detection on the empirical data')
        # handle it normally in one final one in case it is decided to skip bootstrapping (not recommended).
        normal_data <- input_norm_boot_data
        min_normal <- min(normal_data)
        max_normal <- max(normal_data)
        normal_set <- c(min_normal:max_normal)
        normal_set_length <- length(normal_set)
        ordered_normal_set <- ordered(normal_set, levels = normal_set)
        ordered_normal_data <- ordered(normal_data, levels = normal_set)
        # get the jittered KDE using the Sheather and Jones method for an initial bandwidth estimate. deg=2 was found to work best during early testing.
        normal.kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, type = "discrete", deg = 2) 
        normal.pmf <- dkde1d(x = ordered_normal_set, normal.kde.fit)
        normal.kde.fit.df <- data.frame(x = normal_set,
                                        y = normal.pmf,
                                        bootstrap_iter=rep((n_bootstrap_normal + 1), length(normal_set)))
        # Decided against using multimode since it is not implemented with discrete data handling in mind.
        # multimode implementation without elbow check
        # n.modes <- multimode::nmodes(data = normal_data, bw = normal.bw, full.result = TRUE) # use nmodes from multimode to automatically determine how many modes we should be looking for. Start with the bandwidth detected from kde1d since that is intended for discrete data and I'm not sure that multimode is.
        # n.modes.eval <- n.modes$nmodes 
        # mode_locmodes <- multimode::locmodes(normal_data, mod0=n.modes.eval, lowsup=min_normal, uppsup = max_normal, n=2^15, tol=10^(-10), display=F) 
        # # this should always result in multiple modes but in case it doesn't I will use this to determine where to go instead
        # lowest_antimode <- mode_locmodes$locations[2] 
        # 
        # eval_range <- min_normal:floor(lowest_antimode)
        # pmf_vec <- sapply(eval_range, function(val) {
        #     dkde1d(ordered(val, levels = normal_set), normal.kde.fit)
        # })
        # cumsum_pmf_vec <- cumsum(pmf_vec)
        # upper95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.975
        # normal_modal_noise_floor <- eval_range[upper95ci_bool_mask][1]
        # [1] 32 # for LDHB
        # [1] 17 # for APC
        normal.bw <- normal.kde.fit$bw
        # the estimated bw for the normal data is typically very low (due to a near constant large peak at 0).
        normal.bw_eval <- normal.bw * eval_scale
        normal.bw_eval <- sort(normal.bw_eval, decreasing=TRUE)
        m <- mean(normal.kde.fit.df$x)
        id <- 1
        all_ids <- c(id)
        normal_modes_lst <- lapply(normal.bw_eval, function(h) {
            kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, bw = h, type = "discrete", deg = 2)
            # kde.fit.df <- data.frame(x = (kde.fit$grid_points) + min_normal, # don't use values from grid points because sometimes the spline that is generated gives weired results if the data is very sparse at the tail end of the distributions. The raw pmf does not have this problem so use that instead.
            #                          y = kde.fit$values)
            pmf <- dkde1d(x = ordered_normal_set, kde.fit)
            # kde.fit.df <- kde.fit.df[(kde.fit.df$x >= min_normal) & kde.fit.df$x <= max_normal, ]
            # kde.fit.df[(kde.fit.df$x == min_normal), "y"] = pmf[1]
            # kde.fit.df[(kde.fit.df$x == max_normal), "y"] = pmf[length(pmf)]
            kde.fit.df <- data.frame(x = normal_set,
                                     y = pmf)
            # get modes in KDE at bw=h
            m.new <- sort(findmodes(kde.fit.df))
            # If the very edge of the normal_set has a higher value than the next closest by the current calculations it could be considered a mode. 
            # The findmodes function as it is currently written cannot handle this. We handle the edges here.
            # If you are using grid points approximation fo the pmf then comment out this if block.
            len_pmf <- length(pmf)
            if (len_pmf > 1) {
                if (pmf[1] > pmf[2]) {
                    m.new <- sort(unique(c(normal_set[1], m.new)))
                } 
                if (pmf[len_pmf - 1] < pmf[len_pmf]) {
                    m.new <- sort(unique(c(m.new, normal_set[len_pmf])))
                }
            }
            # Associate each previous mode with a nearest new mode.
            d <- outer(m.new, m, function(x,y) abs(x-y)) # calculate distance from each m.new to m
            j <- apply(d, 2, which.min) # find the index of the min value.
            g <- rep(NA_integer_, length(m.new)) # create empty vector for assigning mode ids.
            g[j] <- id[1:ncol(d)] # assign each mode with id the nearest mode in the prior iteration.
            # Create new ids for new modes that appear.
            k <- is.na(g) # boolean mask of unassigned
            # g[k] <- (sum(!k)+1):length(g) # create vector of new ids and assign at boolean masked positions to g
            # it is possible for one mode to disappear into another. This can cause g to shrink. If this happens the next time g expands it will repeat an id across different modes. need to track all ids assigned and update g based only on new ids rather than length of g.
            new_ids <- c((max(all_ids)+1):(max(all_ids)+1+sum(k)))[] # use the universal all_ids list to keep track of all previously assigned ids to then only assign updates.
            g[k] <- new_ids[1:sum(k)]
            id <<- g # update id with g
            all_ids <<- unique(c(all_ids, id))
            id <<- g # update id with g
            m <<- m.new # update m with new
            data.frame(bw=h, Mode=m.new, id=g) # return dataframe of stuff as entry for position h in list.
        })
        bwh.modes <- do.call(rbind, args=normal_modes_lst)
        bwh.modes$id <- factor(bwh.modes$id)
        
        bw_elbow_lst <- lapply(c(1:length(normal.bw_eval)), function(h) {
            h.bw <- normal.bw_eval[h]
            n.modes <- nrow(bwh.modes[bwh.modes$bw == h.bw,])
            data.frame(bw=h.bw, n.Modes=n.modes, scale = h)
        })
        bw_normal_elbow_df <- do.call(rbind, args=bw_elbow_lst)
        bw_normal_elbow_df <- bw_normal_elbow_df[order(bw_normal_elbow_df$bw, decreasing=FALSE),]
        # need to filter to only the first instance of a specific number of modes occurring otherwise we end up with a lot of points with zero curvature that throws everything off.
        first_mode_points <- c()
        mode_list <- c()
        for (j in 1:nrow(bw_normal_elbow_df)) {
            n_modes <- bw_normal_elbow_df$n.Modes[j]
            if (!(n_modes %in% mode_list)) {
                mode_list <- c(mode_list, n_modes)
                first_mode_points <- c(first_mode_points, j)
            }
        }
        # to get elbow point based on modified spline curvature curvature
        bw_normal_elbow_df_nozero <- bw_normal_elbow_df[first_mode_points,]
        if (bw_used == 'spline') { 
            # current spline implementation can result in C stack usage errors so only do this if the user asks for it.
            elbow <- elbow_point( x=bw_normal_elbow_df$scale, y=bw_normal_elbow_df$n.Modes)
            elbow_x <- round(elbow$x)
            if (elbow_x > max(bw_normal_elbow_df$scale)) {
                elbow_x <- max(bw_normal_elbow_df$scale)
            } else if (elbow_x < min(bw_normal_elbow_df$scale)) {
                elbow_x <- min(bw_normal_elbow_df$scale)
            }
            spline_curve_bw = bw_normal_elbow_df[(bw_normal_elbow_df$scale == elbow_x), 'bw']
            elbow_spline_df <- data.frame(x = bw_normal_elbow_df$bw,
                                          y = rev(elbow$fitApprox$y))
        }
        # simplified kneedle approach # https://raghavan.usc.edu/papers/kneedle-simplex11.pdf
        # the actual implementation describes fitting a spline which I do not want to do because sometimes the spline will form a sharp early dip before rising back up to where the rest of the data is. 
        # Then it continues down. This early local minima will have high curvature and sometimes the kneedle is called there as well but there are no actual data points in the sharp dip of the spline at the local minima.
        x1_bw <- min(bw_normal_elbow_df$bw) # x1
        x2_bw <- max(bw_normal_elbow_df$bw) # x2
        y1_n_mode <- bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == x1_bw] # y1
        y2_n_mode <- bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == x2_bw] # y2
        normal_bw_mode_slope <- (y2_n_mode - y1_n_mode)/(x2_bw-x1_bw)
        y_int <- y1_n_mode - (normal_bw_mode_slope * x1_bw)
        residual_vec <- c()
        for (bw in bw_normal_elbow_df$bw) {
            y_measured <-  bw_normal_elbow_df$n.Modes[bw_normal_elbow_df$bw == bw]
            y_calc <- (normal_bw_mode_slope * bw) + y_int
            residual <- y_measured - y_calc
            residual_vec <- c(residual_vec, residual)
        }
        bw_normal_elbow_df$knee_residual <- residual_vec
        if (all(residual_vec >=0)) {
            max_abs_residual <- residual_vec[length(residual_vec)] 
            # if all bw are above the line then a strict application of the kneedle algorithm optimizing for maximum absolute value of the residuals is probably not a good approach.
            # it would result in us selecting something with a really high number of modes. 
            # For such a spiky distribution the rest of the implementation would result in an extremely low approximation of the noise floor.
            # If instead we are using the kneedle approximation to try to get the point on the curve with the minimum residual (not absolute value),
            # then we would need to select between the two ends of the curve would have residuals of 0.
            # From that we could either take the average/middle value or one of the two values at the ends of the curve. 
            # For now, I think it would be best to just take the value at the end of the curve.
            # As far as I can tell during testing this only really becomes a problem for very small regions of mutant cancer cells.
        } else {
            max_abs_residual <- residual_vec[which((residual_vec == min(residual_vec)))][length(residual_vec[which((residual_vec == min(residual_vec)))])] # requiring that value be below the curve to and if there is a tie then get the larger bw.
        }
        kneedle_max_residual_bw <- bw_normal_elbow_df$bw[bw_normal_elbow_df$knee_residual == max_abs_residual] 
        max_bw <- max(c(kneedle_max_residual_bw, normal.bw))
        # if there is tie then take the larger one.
        if (bw_used == 'max') {
            elbow_bw <- max_bw[length(max_bw)]
        } else if (bw_used == 'kneedle') {
            elbow_bw <- kneedle_max_residual_bw[length(kneedle_max_residual_bw)]
        } else if (bw_used == 'spline') {
            elbow_bw <- spline_curve_bw[length(spline_curve_bw)]
        } else {
            elbow_bw <- normal.bw[length(normal.bw)]
        }
        if (!(opt$no_plots)) {
            print('Plotting Elbow plot of normal cell in mutant tile')
            if (bw_used == 'spline') {
                caption = paste0('Bandwidth used for critical bw estimation: ', elbow_bw, ' (',bw_used,')<br>pink = Sheather and Jones estimated bw (kde1d) (',normal.bw,')<br>orange = kneedle estimated bw (',kneedle_max_residual_bw,')<br>green = modified spline 2nd order max curavture from (',spline_curve_bw,')')
                pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".normal_mutant_tile_bw_mode_elbow_plot.pdf"), useDingbats = F, height = 5, width = 6)
                p1 <- ggplot(bw_normal_elbow_df, aes(x=bw, y = n.Modes)) +
                    geom_point(size=0.5, alpha = 0.5, position = "identity") +
                    geom_line(data=elbow_spline_df, aes(x=.data[['x']], y=.data[['y']]), colour = "#56B4E9", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
                    geom_vline(xintercept = spline_curve_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + # spline curvature
                    geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) + # kneedle # this one is probably the most robust.
                    geom_vline(xintercept = normal.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) + # original bw estimated by the SJ method built into kde1d.
                    theme_classic() +
                    labs( x = paste0("Bandwidth"),
                          y = paste0("Number of modes"),
                          title = paste0("Bandwidth Mode Elbow Plot"),
                          caption = caption) +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(color="black",size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          aspect.ratio=1,
                          legend.position="none",
                          plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                          plot.caption = element_textbox(color="black",size=6))
                print(p1)
                dev.off()
            } else {
                caption = paste0('Bandwidth used for critical bw estimation: ', elbow_bw, ' (',bw_used,')<br>pink = Sheather and Jones estimated bw (kde1d) (',normal.bw,')<br>orange = kneedle estimated bw (',kneedle_max_residual_bw,')')
                pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".normal_mutant_tile_bw_mode_elbow_plot.pdf"), useDingbats = F, height = 5, width = 6)
                p1 <- ggplot(bw_normal_elbow_df, aes(x=bw, y = n.Modes)) +
                    geom_point(size=0.5, alpha = 0.5, position = "identity") +
                    geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                    geom_vline(xintercept = normal.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) + 
                    theme_classic() +
                    labs( x = paste0("Bandwidth"),
                          y = paste0("Number of modes"),
                          title = paste0("Bandwidth Mode Elbow Plot"),
                          caption = caption) +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(color="black", size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          aspect.ratio=1,
                          legend.position="none",
                          plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                          plot.caption = element_textbox(color="black", size=6))
                print(p1)
                dev.off()
            }
        }
        # critical bandwidth estimation
        normal_dkde1d.n.modes <- length(bwh.modes[bwh.modes$bw == elbow_bw, 'id']) # initial modality assuming the max_bw is a good estimate.
        normal_dkde1d.bw.crit.bw.below <- max(bwh.modes[bwh.modes$id == normal_dkde1d.n.modes+1, "bw"])
        normal_dkde1d.bw.crit <- normal.bw_eval[which(normal.bw_eval == normal_dkde1d.bw.crit.bw.below)-1] # one bw size up
        # modes at the critical bandwidth
        normal_modes_vec <- sort(bwh.modes[bwh.modes$bw == normal_dkde1d.bw.crit, 'Mode'])
        if (!(opt$no_plots)) {
            print('Plotting normal cell in mutant tile mode trace of KDE')
            normal_mode_df <- data.frame(bw = rep(normal_dkde1d.bw.crit, length(normal_modes_vec)),
                                         Mode = normal_modes_vec)
            # plot the modes and mark them on the plot:
            caption = paste0('blue dash = critical bw for ',length(normal_modes_vec),' modes (',normal_dkde1d.bw.crit,')<br>green dash = elbow plot selected bw for critical bw estimation: ', elbow_bw, ' (',bw_used,')<br>pink dash = Sheather Jones method estimated bandwidth from kde1d jittered data (',normal.bw,')')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".normal_mode_trace.pdf"), useDingbats = F, height=5, width=6)
            p1 <- ggplot(bwh.modes, aes(bw, Mode)) +
                geom_line(aes(col=id), linewidth=0.7, show.legend=FALSE, position = "identity") +
                geom_point(aes(bw, Mode), data=normal_mode_df, size=3, colour="black", alpha=0.5, position = "identity") +
                geom_vline(xintercept = normal_dkde1d.bw.crit, linetype = 2, color = "#56B4E9", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = normal.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) + # include the original bw on the plot so that we can see where the modes would have been if we just used that.
                geom_vline(xintercept = elbow_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + # include the elbow_bw on the plot so we can see what was used to find the crit.
                scale_x_log10() +
                coord_flip() +
                labs(caption = caption,
                     title = "Mode Trace of mutant tile frequency") +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
        }
        kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, bw = normal_dkde1d.bw.crit, type = "discrete", deg = 2)
        pmf <- dkde1d(x = ordered_normal_set, kde.fit)
        kde.fit.df <- data.frame(x = normal_set,
                                 y = pmf)
        # get antimodes in KDE at bw = dkde1d.bw.crit
        m.count <- length(normal_modes_vec)
        if (m.count > 1) {
            # get the antimodes
            antimodes_vec <- sort(findantimodes(kde.fit.df))
            # filter to only include values contained between the modes. due to how we are running the calc it can return antimodes outside the modes.
            antimodes_vec <- antimodes_vec[ (antimodes_vec > normal_modes_vec[1]) & (antimodes_vec < normal_modes_vec[m.count])]
        } else {
            antimodes_vec <- c()
        }
        zero_PMF_normal <- TRUE
        while (zero_PMF_normal) {
            if (length(antimodes_vec) > 0) {
                lowest_antimode <- antimodes_vec[1]    
            } else {
                lowest_antimode <- max_normal
            }
            eval_range <- min_normal:floor(lowest_antimode)
            pmf_vec <- sapply(eval_range, function(val) {
                dkde1d(ordered(val, levels = normal_set), normal.kde.fit)
            })
            if (any(pmf_vec != 0)) {
                zero_PMF_normal <- FALSE
                cumsum_pmf_vec <- cumsum(pmf_vec)
                upper95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) > 0.975
                noise_floor <- eval_range[upper95ci_bool_mask][1]
            } else {
                antimodes_vec <- antimodes_vec[antimodes_vec > lowest_antimode]
                if (length(antimodes_vec) == 0) {
                    antimodes_vec <- c()
                    noise_floor <- max_normal
                    zero_PMF_normal <- FALSE
                    break
                }
            }
        }
        normal.kde.fit.df$noise_floor <- rep(noise_floor, times=length(normal.kde.fit.df$x))
        # combine the empirical with the bootstrapped noise floors if bootstrapping was done. 
        if (n_bootstrap_normal > 0) {
            composite_normal.kde.fit.df <- rbind(bootstrapped_normal.kde.fit.df, normal.kde.fit.df)
        } else {
            composite_normal.kde.fit.df <- normal.kde.fit.df
        }
        # get the noise floor from each iteration to calculate the final noise floor for the variant
        noise_floor_list <- lapply(1:(n_bootstrap_normal + 1), function(i) {
            composite_normal.kde.fit.df[composite_normal.kde.fit.df$bootstrap_iter == i,'noise_floor'][1]
        })
        noise_floor_vec <- unname(unlist(noise_floor_list))
        noise_floor_fallback_freq <- ceiling(median(noise_floor_vec))
        print("Normal cell determined mutant tile noise floor:")
        print(noise_floor_fallback_freq)
        if (!(opt$no_plots)) {
            caption = paste0('pink dash = mutant tile noise threshold (',noise_floor_fallback_freq,', median of bootstrap thresholds)<br>yellow = bootstrap noise thresholds<br>green = normal cell mutant tile empirical kernel density estimation')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".normal_mutant_tile_frequency_histogram.KDE_boostrap",n_bootstrap_normal,".pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(normal_counts_data) + 
                # use color blind friendly pallete for collaborators
                geom_histogram(aes(x = .data[[var_normal_mutant_col.frm]], y = after_stat(density)), bins = 50, fill = "#56B4E9") +
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                # geom_line(data = dense.dist.df, aes(x = x, y = y, colour = bootstrap_iter), linetype = 1, linewidth = 0.5, alpha = 0.7) +
                rasterize(geom_line(data = composite_normal.kde.fit.df, aes(x = x, y = y, group=bootstrap_iter), colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.3, stat='identity', position = "identity",show.legend=F), dpi=600) + # position = "identity" added in v7
                rasterize(geom_vline(xintercept = noise_floor_vec, colour = '#F0E442', linetype=1, alpha = 0.5, linewidth=1), dpi=600) +
                geom_vline(xintercept = noise_floor_fallback_freq, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
                labs( x = paste0(gsub("_"," ",var_normal_mutant_col.frm)),
                      y = paste0("Density"),
                      title = paste0("Distribution of normal cells in mutant ",var_allele," tiles (","Kernel_density_estimation",")."),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color='black',size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color='black',hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))# +
            # force_panelsizes(rows = unit(4, "in"),
            #                  cols = unit(4, "in"))
            # suppressWarnings(print(rasterize(p1, layer="Line", dpi = 100)))
            print(p1)
            dev.off()
        }
    } else if (noise_floor_num%%1==0) {
        noise_floor_fallback_freq <- noise_floor_num
        normal_data <- normal_counts_data[, var_normal_mutant_col.frm]
        min_normal <- min(normal_data)
        max_normal <- max(normal_data)
        normal_set <- c(min_normal:max_normal)
        normal_set_length <- length(normal_set)
        ordered_normal_set <- ordered(normal_set, levels = normal_set)
        ordered_normal_data <- ordered(normal_data, levels = normal_set)
        normal.kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, type = "discrete", deg = 2) 
        normal.pmf <- dkde1d(x = ordered_normal_set, normal.kde.fit)
        normal.kde.fit.df <- data.frame(x = normal_set,
                                        y = normal.pmf)
        if (!(opt$no_plots)) {
            caption = paste0('pink dash = user specified mutant tile noise threshold (',noise_floor_fallback_freq,')<br>green = mutant tile empirical kernel density estimation')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".normal_mutant_tile_frequency_histogram.KDE.pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(normal_counts_data) + 
                # use color blind friendly pallete where possible for collaborators. Information is more important than looking pretty.
                geom_histogram(aes(x = .data[[var_normal_mutant_col.frm]], y = after_stat(density)), bins = 50, fill = "#56B4E9") + 
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                geom_line(data = normal.kde.fit.df, aes(x = x, y = y), colour = "#009E73", linetype = 1, linewidth = 0.8, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = noise_floor_fallback_freq, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
                labs( x = paste0(gsub("_"," ",var_normal_mutant_col.frm)),
                      y = paste0("Density"),
                      title = paste0("Distribution of normal cells in ",var_allele," mutant tiles (","Kernel_density_estimation",")."),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p1))
            dev.off()
        }
    } else {
        noise_floor_fallback_freq <- round((noise_floor_num)*(length(tile_sizes)))
        normal_data <- normal_counts_data[, var_normal_mutant_col.frm]
        min_normal <- min(normal_data)
        max_normal <- max(normal_data)
        normal_set <- c(min_normal:max_normal)
        normal_set_length <- length(normal_set)
        ordered_normal_set <- ordered(normal_set, levels = normal_set)
        ordered_normal_data <- ordered(normal_data, levels = normal_set)
        normal.kde.fit <- kde1d(ordered_normal_data, xmin = min_normal, xmax = max_normal, type = "discrete", deg = 2) 
        normal.pmf <- dkde1d(x = ordered_normal_set, normal.kde.fit)
        normal.kde.fit.df <- data.frame(x = normal_set,
                                        y = normal.pmf)
        if (!(opt$no_plots)) {
            caption = paste0('pink dash = user specified mutant tile noise threshold (',noise_floor_fallback_freq,')<br>green = mutant tile empirical kernel density estimation')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".normal_mutant_tile_frequency_histogram.KDE.pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(normal_counts_data) + 
                # use color blind friendly pallete for collaborators
                geom_histogram(aes(x = .data[[var_normal_mutant_col.frm]], y = after_stat(density)), bins = 50, fill = "#56B4E9") + 
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                geom_line(data = normal.kde.fit.df, aes(x = x, y = y), colour = "#009E73", linetype = 1, linewidth = 0.8, alpha = 0.5, position = "identity") + 
                geom_vline(xintercept = noise_floor_fallback_freq, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
                labs( x = paste0(gsub("_"," ",var_normal_mutant_col.frm)),
                      y = paste0("Density"),
                      title = paste0("Distribution of normal cells in ",var_allele," mutant tiles (","Kernel_density_estimation",")."),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color='black', size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color='black', hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p1))
            dev.off()
        }
    }
    
    ##########
    # Mutant Tile KDE Bootstrap
    ##########
    # okay so I tried the current PMF via bootstrap discrete KDE implementation on HT260C1 and it seemed to work decently well there. the method seems to work less well on the sparse variant and thin strips of tumor (less dense tumor regions).
    # I think at this point I need to just implement a modality detection solution and based on that proceed with either the current implementation (simple 95% CI lower bound of the PMF) or an alternate solution (95% CI lower bound of the PMF of the first mode greater than the smallest mode).
    # In case there are multiple modes and they all occur on the very low end of the mutant tile frequency spectrum we are evaluating I'm going to include a noise floor fallback threshold and require any PMF be above that.
    input_boot_data <- input_counts_data_no_zeros[, var_cell_mutant_col.frm]
    # found the package kde1d online which can handle discrete kde modeling. Going to use that.
    print("Proceeding to mutant tile frequency evaluation with the following noise floor:")
    print(noise_floor_fallback_freq)
    # the last "bootstrap" iteration is just the raw data.
    if (n_bootstrap > 0) {
        neo_subsample_number <- as.numeric(opt$neo_subsample_number)
        if (neo_subsample_number <= 0) {
            n_neo <- length(input_boot_data)
        } else if (neo_subsample_number > 1) {
            n_neo <- round(neo_subsample_number)
        } else {
            n_neo <- ceiling(neo_subsample_number*length(neo_subsample_number)) # use ceiling so you don't accidentally use 0 cells.
        }
        n_tile_sizes10 <- 10*length(tile_sizes)
        if (n_neo < n_tile_sizes10) {
            n_neo <- n_tile_sizes10
        }
        if (n_neo > length(input_boot_data)) {
            n_neo <- length(input_boot_data)
        }
        # num_bw_eval = 101 # I would prefer to use 501 or more but that takes way too long when boostrapping.
        print(paste0(var_allele, " beginning mutant tile KDE bootstrap. This can take a while."))
        start_boot_time <- Sys.time()
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L)) 
        # at this point this should be the only option. In which case we need to determine the smallest mode and then remove the distribution centered around it before proceeding. This should be essentially the more robust approach.
        bootstrap_mutant_threshold_parallel <- function(brrrr) { # function go brrrr (brrrr == c(1:n_bootstrap))
            p <- progressr::progressor(along = brrrr)
            set.seed(seed)
            boot.tile.kde.list <- future_lapply(brrrr, future.seed = TRUE, FUN = function(i) {
                print(paste0('i: ',i))
                modal_data <- base::sample(x = input_boot_data, size=n_neo, replace=TRUE)
                min_modal <- min(modal_data)
                max_modal <- max(modal_data)
                modal_set <- c(min_modal:max_modal)
                modal_set_length <- length(modal_set)
                ordered_modal_set <- ordered(modal_set, levels = modal_set)
                ordered_modal_data <- ordered(modal_data, levels = modal_set)
                modal.kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, type = "discrete", deg = 2) 
                # kde1d uses Sheather-Jones method by default which is what I decided on using after evaluating different bw selection methods that are default implemented in R after using `jitter_mode_data <- kde1d::equi_jitter(ordered_modal_data)` to jitter the data.
                # Sheather S. J., Jones M. C. (1991). “A Reliable Data-Based Bandwidth Selection Method for Kernel Density Estimation.” Journal of the Royal Statistical Society Series B: Statistical Methodology, 53(3), 683–690. doi:10.1111/j.2517-6161.1991.tb01857.x. 
                modal_kde_density <- dkde1d(x = ordered_modal_set, modal.kde.fit) # retained for QC plotting.
                neo.bw <- modal.kde.fit$bw # get initial bw estimation.
                # evaluate along range of 20*bw to bw/20 # next parts are not computationally intense so we can do a lot. 
                # the assumption here is that the bw identified by jittering and the SJ method in kde1d is off by no more than an order of magnitude. 
                # Will need to plot the Mode tree and values so user can evaluate if that is the case or not. 
                # Then will need to implement args for specifying specific cutoffs instead if they are better. 
                # Having a higher number than 100 will improve our ability to more accurately detect the critical bandwidth where the next mode appears as we shrink neo.bw
                # eval_scale <- 10^seq(1,-1, length.out = num_bw_eval) # I would prefer to use 501 bw steps or more but that takes too long when boostrapping.
                neo.bw_eval <- unique(c((c(1:20)*(neo.bw/20)), seq(neo.bw, 20*neo.bw, neo.bw/20))) # make them evenly spaced to make curvature calc easier if we decide to use curvature (spline or not)
                # neo.bw_eval <- unique(c((c(1:20)*(neo.bw/10)), seq(neo.bw, 10*neo.bw, neo.bw/10))) # this was too few.
                neo.bw_eval <- sort(neo.bw_eval, decreasing=TRUE)
                # I found Multimode which lets me detect modes given a certain bandwidth.
                # Other potential solutions for mode detection and bw estimation.
                # In the case of some samples where the distribution has one large mode and many smaller modes we need a way to evaluate if we should try to increase the bw beyond what we started out evaluating 
                # https://stackoverflow.com/questions/77466599/is-there-a-way-to-find-multiple-modes-automatically-in-r shows a few ways of doing this.
                # modal.sizer <- multimode::sizer(modal_data, method = 2, display=FALSE)
                # summary(modal.sizer) # not good. likely because the data is both discrete and there are a lot of overlapping points so initial bw estimates are small.
                # modal.sizer <- multimode::sizer(modal_data, method = 3, display=FALSE) # better # still estimates 26 modes in C3L-01287 results. Still higher than if we just used the default neo.bw.
                # summary(modal.sizer) # better # still estimates 26 modes in C3L-01287 results. Still higher than if we just used the default neo.bw.
                # modal.sizer <- multimode::sizer(modal_data, method = 4, display=FALSE) # best # estimates only 3 modes. in C3L-01287. 
                # summary(modal.sizer) # best # estimates only 3 modes. in C3L-01287. 
                # okay so if I'm just going to rely on sizer then I think that method4 is the best in this use case.
                # 
                # But modetree() doesn't seem to plot antimodes which I want to do for QC and determining where I should draw the thresholds. So I'm going to just implement an critical bw search 
                # Also multimode uses the basic R density() function by default with a guassian kernel which is not implemented for handling of discrete data. https://github.com/cran/multimode/blob/master/R/mode_testing_lin.R
                # again modifying from https://stats.stackexchange.com/questions/427979/finding-minimum-maximum-peaks-in-a-n-modal-distribution # Side note: I would like to give a loving thank you to everyone who explains what their code is and why they use/write it like they do. I am not a trained statistician. My background is experimental wetlab. I started before LLM models were okay-ish and they are still not great.
                # @MISC {428083,
                #     TITLE = {Finding minimum/maximum peaks in a n-modal distribution},
                #     AUTHOR = {whuber (https://stats.stackexchange.com/users/919/whuber)},
                #     HOWPUBLISHED = {Cross Validated},
                #     NOTE = {URL:https://stats.stackexchange.com/q/428083 (version: 2019-09-23)},
                #     EPRINT = {https://stats.stackexchange.com/q/428083},
                #     URL = {https://stats.stackexchange.com/q/428083}
                # }
                m <- mean(modal_data)
                id <- 1
                all_ids <- c(id)
                # This part takes a long time (especially when bootstrapping).
                modes.lst <- lapply(neo.bw_eval, function(h) {
                    # KDE with new bw
                    kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, bw = h, type = "discrete", deg = 2)
                    # get x and y from KDE
                    pmf <- dkde1d(x = ordered_modal_set, kde.fit) # returns the modal.kde.fit pdf as though it were resized the the values presented in the 
                    # uncomment this block if you want to use the grid points approximation instead. # due to spline fitting this can sometimes be inaccurate and result in abnormal modes.
                    # kde.fit.df <- data.frame(x = (kde.fit$grid_points) + min_modal,
                    #                          y = kde.fit$values)
                    # # Fix values at the end.
                    # kde.fit.df <- kde.fit.df[(kde.fit.df$x >= min_modal) & kde.fit.df$x <= max_modal, ]
                    # kde.fit.df[(kde.fit.df$x == min_modal), "y"] = pmf[1]
                    # kde.fit.df[(kde.fit.df$x == max_modal), "y"] = pmf[length(pmf)]
                    # uncomment this block if you want to use the actual pmf. # this seem
                    kde.fit.df <- data.frame(x = modal_set,
                                             y = pmf)
                    # get modes in KDE at bw=h
                    m.new <- sort(findmodes(kde.fit.df))
                    len_pmf <- length(pmf)
                    if (len_pmf > 1) {
                        if (pmf[1] > pmf[2]) {
                            m.new <- sort(unique(c(modal_set[1], m.new))) # if either tail of the distirbution is higher than the point next to it we will treat it as a mode.
                        } 
                        if (pmf[len_pmf - 1] < pmf[len_pmf]) {
                            m.new <- sort(unique(c(m.new, modal_set[len_pmf])))
                        }
                    }
                    # Associate each previous mode with a nearest new mode.
                    d <- outer(m.new, m, function(x,y) abs(x-y)) # calculate distance from each m.new to m
                    j <- apply(d, 2, which.min) # find the index of the min value.
                    g <- rep(NA_integer_, length(m.new)) # create empty vector for assigning mode ids.
                    g[j] <- id[1:ncol(d)] # assign each mode with id the nearest mode in the prior iteration.
                    # Create new ids for new modes that appear.
                    k <- is.na(g) # boolean mask of unassigned
                    # g[k] <- (sum(!k)+1):length(g) # create vector of new ids and assign at boolean masked positions to g
                    # it is possible for one mode to disappear into another. This can cause g to shrink. If this happens the next time g expands it will repeat an id across different modes. need to track all ids assigned and update g based only on new ids rather than length of g.
                    new_ids <- c((max(all_ids)+1):(max(all_ids)+1+sum(k)))[] # use the universal all_ids list to keep track of all previously assigned ids to then only assign updates.
                    g[k] <- new_ids[1:sum(k)]
                    id <<- g # update id with g
                    all_ids <<- unique(c(all_ids, id))
                    id <<- g # update id with g
                    m <<- m.new # update m with new
                    data.frame(bw=h, Mode=m.new, id=g) # return dataframe of stuff as entry for position h in list.
                })
                bwh.modes <- do.call(rbind, args=modes.lst)
                bwh.modes$id <- factor(bwh.modes$id) # needed for plotting.
                bw_elbow_lst <- lapply(c(1:length(neo.bw_eval)), function(h) {
                    h.bw <- neo.bw_eval[h]
                    n.modes <- nrow(bwh.modes[bwh.modes$bw == h.bw,])
                    data.frame(bw=h.bw, n.Modes=n.modes, scale = h)
                })
                # Because the above approach is unstable (mode position can vary depending on bw used within a certain range - see mode tree) 
                # I'm re-implementing a simplified version of the critical bandwidth search below as described by Ameijeiras-Alonso, J. et. al. in https://doi.org/10.1007/s11749-018-0611-5 https://arxiv.org/pdf/1803.00472 .
                # This search will be based on our initial neo.bw estimate via the SJ method.
                # if we assume that neo.bw gives a good estimate for how many modes there actually are then we can look at that part of the bwh.modes df to find how many modes there are there and use that as the starting bandwidth estimation.
                bw_modes_elbow_df <- do.call(rbind, args=bw_elbow_lst)
                bw_modes_elbow_df <- bw_modes_elbow_df[order(bw_modes_elbow_df$bw, decreasing=FALSE),]
                # need to filter to only the first instance of a specific number of modes occurring otherwise we end up with a lot of points with zero curvature that throws everything off.
                first_mode_points <- c()
                mode_list <- c()
                for (j in 1:nrow(bw_modes_elbow_df)) {
                    n_modes <- bw_modes_elbow_df$n.Modes[j]
                    if (!(n_modes %in% mode_list)) {
                        mode_list <- c(mode_list, n_modes)
                        first_mode_points <- c(first_mode_points, j)
                    }
                }
                bw_modes_elbow_df_nozero <- bw_modes_elbow_df[first_mode_points,]
                bw_modes_elbow_df_nozero$index <- rownames(bw_modes_elbow_df_nozero)
                rownames(bw_modes_elbow_df_nozero) <- c(1:nrow(bw_modes_elbow_df_nozero))
                # Calculate the point of maximum curvature from the data with zeros removed.
                # Modified from Source - https://stackoverflow.com/a/62252396
                # In the past I've used a function for this in Scanpy or Seurat. Wanted to try this out 
                bw_modes_elbow_df_nozero$dx <- NA
                bw_modes_elbow_df_nozero$dy <- NA
                dx <- diff(c(bw_modes_elbow_df_nozero$bw, bw_modes_elbow_df_nozero$bw[1]))
                dxj <- dx[1:(length(dx)-1)]
                bw_modes_elbow_df_nozero$dx[2:nrow(bw_modes_elbow_df_nozero)] <- dxj
                dy <- diff(c(bw_modes_elbow_df_nozero$n.Modes, bw_modes_elbow_df_nozero$n.Modes[1]))
                dyj <- dy[1:(length(dy)-1)]
                bw_modes_elbow_df_nozero$dy[2:nrow(bw_modes_elbow_df_nozero)] <- dyj
                ds <- sqrt(dxj^2 + dyj^2)
                ddx <- dxj/ds
                ddy <- dyj/ds
                ds2 <- (ds + c(ds[-1], ds[1]))/2
                bw_modes_elbow_df_nozero$Cx <- NA
                bw_modes_elbow_df_nozero$Cy <- NA
                bw_modes_elbow_df_nozero$Cx[2:(nrow(bw_modes_elbow_df_nozero)-2)] <- c(diff(c(ddx, ddx[1]))/ds2)[c(1:(length(diff(c(ddx, ddx[1]))/ds2)-1))]
                bw_modes_elbow_df_nozero$Cy[2:(nrow(bw_modes_elbow_df_nozero)-2)] <- c(diff(c(ddy, ddy[1]))/ds2)[c(1:(length(diff(c(ddy, ddy[1]))/ds2)-1))]
                non_na_mask <- !(is.na(bw_modes_elbow_df_nozero$Cx))
                dd_index <- c(1:(length(ddy)-2))
                bw_modes_elbow_df_nozero$K <- NA
                bw_modes_elbow_df_nozero$K[non_na_mask] <- (ddy[dd_index] * bw_modes_elbow_df_nozero$Cx[non_na_mask] - ddx[dd_index] * bw_modes_elbow_df_nozero$Cy[non_na_mask])/((ddx[dd_index]^2 + ddy[dd_index]^2)^(3/2))
                # get the absolute values and then the empirical_curve_bw
                bw_modes_elbow_df_nona <- bw_modes_elbow_df_nozero[!(is.na(bw_modes_elbow_df_nozero$K)), ]
                bw_modes_elbow_df_nona$abs_K <- abs(bw_modes_elbow_df_nona$K)
                bw_modes_elbow_df_nona_neg <- bw_modes_elbow_df_nona[bw_modes_elbow_df_nona$K < 0, ] # make sure that the curvature is negative so we get a valley instead of hill
                empirical_curve_bw <- bw_modes_elbow_df_nona_neg$bw[which(bw_modes_elbow_df_nona_neg$abs_K == max(bw_modes_elbow_df_nona_neg$abs_K))]
                if (neo_bw_used == 'spline') { 
                    # current spline implementation can result in C stack usage errors so only do this if the user asks for it.
                    elbow <- elbow_point( x=bw_modes_elbow_df$scale, y=bw_modes_elbow_df$n.Modes)
                    elbow_x <- round(elbow$x)
                    # I'm not 100% certain that the below is necessary but I'm including it just in case.
                    if (elbow_x > max(bw_modes_elbow_df$scale)) {
                        elbow_x <- max(bw_modes_elbow_df$scale)
                    } else if (elbow_x < min(bw_modes_elbow_df$scale)) {
                        elbow_x <- min(bw_modes_elbow_df$scale)
                    }
                    spline_curve_bw = bw_modes_elbow_df[(bw_modes_elbow_df$scale == elbow_x), 'bw']
                    elbow_spline_df <- data.frame(x = bw_modes_elbow_df$bw,
                                                  y = rev(elbow$fitApprox$y))
                }
                # Kneedle bw-mode elbow approximation.
                x1_bw <- min(bw_modes_elbow_df$bw) # x1
                x2_bw <- max(bw_modes_elbow_df$bw) # x2
                y1_n_mode <- bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == x1_bw] # y1
                y2_n_mode <- bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == x2_bw] # y2
                normal_bw_mode_slope <- (y2_n_mode - y1_n_mode)/(x2_bw-x1_bw)
                y_int <- y1_n_mode - (normal_bw_mode_slope * x1_bw)
                residual_vec <- c()
                for (bw in bw_modes_elbow_df$bw) {
                    y_measured <-  bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == bw]
                    y_calc <- (normal_bw_mode_slope * bw) + y_int
                    residual <- y_measured - y_calc
                    residual_vec <- c(residual_vec, residual)
                }
                bw_modes_elbow_df$knee_residual <- residual_vec
                if (all(residual_vec >= 0)) {
                    max_abs_residual <- residual_vec[length(residual_vec)]
                } else {
                    max_abs_residual <- residual_vec[which(residual_vec == min(residual_vec))] # requiring that value be below the curve to 
                }
                kneedle_max_residual_bw <- bw_modes_elbow_df$bw[bw_modes_elbow_df$knee_residual == max_abs_residual]
                # mode selection based on the user provided option.
                max_bw <- max(c(empirical_curve_bw, neo.bw, kneedle_max_residual_bw))
                if (neo_bw_used == 'max') {
                    elbow_bw <- max_bw
                } else if (neo_bw_used == 'kneedle') {
                    elbow_bw <- kneedle_max_residual_bw
                } else if (neo_bw_used == 'spline') {
                    elbow_bw <- spline_curve_bw
                } else if (neo_bw_used == 'emprical') {
                    elbow_bw <- empirical_curve_bw
                } else {
                    elbow_bw <- neo.bw
                }
                elbow_bw <- elbow_bw[length(elbow_bw)]
                # Using the elbow_bw selected above in order to get the critical bw.
                dkde1d.n.modes <- length(bwh.modes[bwh.modes$bw == elbow_bw, 'id']) # initial modality assuming the elbow_bw is a good estimate.
                bw_modes_elbow_df_crit <- bw_modes_elbow_df[bw_modes_elbow_df$bw <= elbow_bw,] # get just the Mode count at the elbow_bw.
                dkde1d.bw.crit.bw.below <- max(bw_modes_elbow_df_crit[bw_modes_elbow_df_crit$n.Modes > dkde1d.n.modes, "bw"]) # find the closest bw that results in 1 + the mode count of the elbow_bw.
                dkde1d.bw.crit <- neo.bw_eval[which(neo.bw_eval == dkde1d.bw.crit.bw.below)-1] # one bw size up is then the critical bw that we will use.
                # mode of the each part of the distribution is then right as the new mode appears when we are increasing bw size
                modes_vec <- sort(bwh.modes[bwh.modes$bw == dkde1d.bw.crit, 'Mode'])
                kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, bw = dkde1d.bw.crit, type = "discrete", deg = 2) # get the kde of data at the critical bw.
                # sometimes results in the following error. 
                # This happens if there was a failure in appropriately calculating the dkde1d.bw.crit which results in kde1d being provided an empty numeric vector as the bw option. 
                # In order to fix you need to figure out why there critical bandwidth was not properly selected.
                # Error: Expecting a single value: [extent=0].
                # In addition: There were 50 or more warnings (use warnings() to see the first 50)
                # 
                # Exiting with error. Traceback call:
                # 3: stop(list(message = "Expecting a single value: [extent=0].", 
                #        call = NULL, cppstack = NULL))
                # 2: fit_kde1d_cpp(x = if (is.numeric(x)) x else (as.numeric(x) - 
                #        1), xmin = xmin, xmax = xmax, type = type, bandwidth = bw, 
                #        mult = mult, degree = deg, weights = weights)
                # 1: kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, 
                #        bw = dkde1d.bw.crit, type = "discrete", deg = 2)
                pmf <- dkde1d(x = ordered_modal_set, kde.fit)
                kde.fit.df <- data.frame(x = modal_set,
                                         y = pmf)
                m.new <- sort(findmodes(kde.fit.df))
                m.count <- length(m.new)
                if (m.count > 1) {
                    # get the antimodes
                    antimodes_vec <- sort(findantimodes(kde.fit.df))
                    # filter to only include values contained between the modes. due to how we are running the calc it can return antimodes outside the modes.
                    antimodes_vec <- antimodes_vec[ (antimodes_vec > m.new[1]) & (antimodes_vec < m.new[m.count])]
                } else {
                    antimodes_vec <- c()
                }
                ##########
                # Threshold identification
                ##########
                
                # If there are multiple modes it might be possible for each to be from real data and not noisy probe binding. If that were the case though we would expect the real modes to be larger than whatever the noise floor of the data is.
                # As a quick sanity check we will evaluate if any of the modes occurs in less than 1/4 of probe tiling approaches. 
                # If they do there is a strong chance the lowest mode present in that part of the data is part of the noise floor and so we will remove the part of the distribution surrounding that mode.
                # If the distribution has multiple modes and none of them occur below this 1/4 value then they are less likely to be noise. 
                # In that case we will separate the part of the distribution represented by the smallest node and use just that as input for our 95% confidence interval.
                n_modes <- length(modes_vec)
                print(paste0('modes: ', paste(normal_modes_vec, collapse=', ')))
                print(paste0('anitmodes: ', paste(antimodes_vec, collapse=', ')))
                # I wanted to avoid handling stuff in while/if-statements like this but I can't think of a better way to do this right now.
                zero_PMF <- TRUE # make sure there are no zero values in the PMF vector at the locations we are evaluating.
                possible_cutoff <- noise_floor_fallback_freq
                while (zero_PMF) {    
                    if ((n_modes > 1) & (modes_vec[1] <= noise_floor_fallback_freq)) { # there are multiple modes and at least one antimode.
                        # now subset out the data below the antimode and run a kde on just the data above the antimode. # then use the 95% threshold from the remainder as the frequency cutoff.
                        # Find the first mode greater than the fallback
                        mode_mask <- modes_vec > noise_floor_fallback_freq # this must be at least the second mode (could be higher)
                        # multimodal and at least one occurs above the noise floor.
                        if (any(mode_mask)) {
                            print("multimodal at least one below the floor and one above") # leave this here for de-bugging
                            min_mode <- modes_vec[which(mode_mask)[1]]
                            anti_mask <- antimodes_vec < min_mode # min_mode is always the 2nd or higher mode so there will always be at least 1 true value.
                            if (any(anti_mask)) {
                                min_anti <- antimodes_vec[which(anti_mask)][sum(anti_mask)] # take the highest value here in case there are multiple modes/anitmodes below the threshold.
                            } else {
                                min_anti <- ceiling(noise_floor_fallback_freq) 
                            }
                            anti_mask <- antimodes_vec > min_mode
                            if (any(anti_mask)) {
                                upper_anti <- antimodes_vec[which(anti_mask)][1] 
                            } else {
                                upper_anti <- max_modal
                            }
                            # dkde1d PMF calc requires integers
                            min_anti_floor <- floor(min_anti) # 
                            upper_anti_ceil <- ceiling(upper_anti)
                            eval_range <- min_anti_floor:upper_anti_ceil
                            pmf_vec <- sapply(eval_range, function(val) {
                                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                            })
                            # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
                            pmf_vec[which(is.na(pmf_vec))] <- 0
                            if (any(pmf_vec != 0)) {
                                zero_PMF <- FALSE # exit the loop. In theory it is possible for all of the values to be at a single point in the range so we exit if PMF contains a single non-zero value.
                                # this block only works if there is at least one non-zero value. 
                                # Zero values can happen if there is a region where the PMF falls to zero. 
                                # When this happens kde1d kde.fit$values returns many low probabilites (mostly below e-10) that can oscillate up and down just above zero. 
                                # In the mode detecion algo above this is found as many modes close together in a region all near zero.
                                # When we then try to calculate the PMF at those modes dkde1d returns zeros.
                                # This can happen if there are not enough measurments of different tile-sizes at various points along the distribution.
                                # This can be a problem specifically if there is a moderate to highly sensitive variant probe on a tissue with dense tumor and few to no scattered tumor cells. SP001P1 had this.
                                cumsum_pmf_vec <- cumsum(pmf_vec)
                                lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                                if (any(lower95ci_bool_mask)) {
                                    possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                                } else {
                                    possible_cuttoff <- min_anti_floor
                                } 
                            } else { 
                                # subset the modes_vec and antimodes vec up if any values are below max_modal
                                shrink_bound <- max(eval_range)
                                # print(paste0("shrink mode/antimode to ", shrink_bound))
                                modes_vec <- modes_vec[modes_vec > shrink_bound]
                                antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                                if (length(antimodes_vec) == 0) {
                                    antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                                }
                                if (length(modes_vec) == 0) {
                                    modes_vec <- c()
                                    possible_cuttoff <- noise_floor_fallback_freq
                                    zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                                }
                            }
                        } else { 
                            # mutlimodal and all occur below the noise floor.
                            print("multimodal none above") # leave this here for de-bugging
                            # option 1 (less stringent) # drop everything below the noise fallback and that the 95% CI lower bound of everything that remains.
                            # option 2 (potentially more stringent) # Remove everything below the 95% CI upper bound of unimodal distribution. Then retain the everything above the 95% CI lower bound of what is left after the initial removal. Tbh I really doubt that this would ever give anything other than eval_range[1] because then there would likely be a mode above the fallback but I could be wrong.
                            # below is option 2
                            modal_pmf_vec <- sapply(modal_set, function(val) {
                                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                            })
                            cumsum_modal_pmf_vec <- cumsum(modal_pmf_vec)
                            upper95noise_mask <- cumsum_modal_pmf_vec > 0.975
                            eval_range <- c(min_modal:max_modal)[upper95noise_mask]
                            pmf_vec <- sapply(eval_range, function(val) {
                                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                            })
                            # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
                            pmf_vec[which(is.na(pmf_vec))] <- 0
                            if (any(pmf_vec != 0)) {
                                zero_PMF <- FALSE
                                cumsum_pmf_vec <- cumsum(pmf_vec)
                                lower95ci_bool_mask <- (cumsum_pmf_vec/max(cumsum_pmf_vec)) >= 0.025
                                if (any(lower95ci_bool_mask)) {
                                    possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                                } else {
                                    possible_cuttoff <- eval_range[1]
                                }
                            } else {
                                shrink_bound <- max(eval_range)
                                # print(paste0("shrink mode/antimode to ", shrink_bound))
                                modes_vec <- modes_vec[modes_vec > shrink_bound]
                                antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                                if (length(antimodes_vec) == 0) {
                                    antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                                }
                                if (length(modes_vec) == 0) {
                                    modes_vec <- c()
                                    possible_cuttoff <- noise_floor_fallback_freq
                                    zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                                }
                            }
                        }
                    } else if ((n_modes > 1) & (modes_vec[1] > noise_floor_fallback_freq)) {
                        # multimodal (2 or more) where all modes are greater than the noise floor.
                        print("multimodal all above") # leave this here for de-bugging
                        # if there are multiple modes and the smallest is greater than the noise floor 
                        # then use find the 95% CI lower bound restricted to the PDF of the smallest node.
                        # poor man's way of approximating the lambda's intersection of the PDF during the excess mass calculation.
                        # check if it is greater than the noise_floor_fallback_freq. 
                        # if it is greater then use it.
                        mode_mask <- modes_vec > noise_floor_fallback_freq
                        min_mode <- modes_vec[which(mode_mask)[1]]
                        anti_mask <- antimodes_vec < min_mode
                        if (any(anti_mask)) {
                            min_anti <- antimodes_vec[anti_mask][sum(anti_mask)]
                        } else {
                            min_anti <- min_modal # okay to use min_modal here instead of the noise floor because if possible_cutoff is below the floor then we just fallback to the floor anyways.
                        }
                        anti_mask <- antimodes_vec > min_anti
                        if (length(antimodes_vec) > 1) {
                            upper_anti <- antimodes_vec[anti_mask][1]
                        } else {
                            upper_anti <- max_modal
                        }
                        # convert back to integers for pmf calc
                        min_anti_floor <- floor(min_anti)
                        upper_anti_ceil <- ceiling(upper_anti)
                        eval_range <- c(min_anti_floor:upper_anti_ceil)
                        pmf_vec <- sapply(eval_range, function(val) {
                            dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                        })
                        pmf_vec[which(is.na(pmf_vec))] <- 0
                        if (any(pmf_vec != 0)) {
                            zero_PMF <- FALSE
                            cumsum_pmf_vec <- cumsum(pmf_vec)
                            rescaled_cumsum_pmf_vec <- cumsum_pmf_vec/max(cumsum_pmf_vec)
                            lower95ci_bool_mask <- rescaled_cumsum_pmf_vec >= 0.025
                            if (any(lower95ci_bool_mask)) {
                                possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                            } else {
                                possible_cuttoff <- min_anti_floor
                            }
                        } else {
                            shrink_bound <- max(eval_range)
                            # print(paste0("shrink mode/antimode to ", shrink_bound))
                            modes_vec <- modes_vec[modes_vec > shrink_bound]
                            antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                            if (length(antimodes_vec) == 0) {
                                antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                            }
                            if (length(modes_vec) == 0) {
                                modes_vec <- c()
                                possible_cuttoff <- noise_floor_fallback_freq
                                zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                            }
                        }
                        # unimodal where mode is greater than noise_floor_fallback_freq. (no antimodes)
                    } else if (modes_vec[1] > noise_floor_fallback_freq) {
                        print("unimodal above floor") # leave this here for de-bugging
                        eval_range <- modal_set
                        pmf_vec <- sapply(eval_range, function(val) {
                            dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                        })
                        pmf_vec[which(is.na(pmf_vec))] <- 0
                        if (any(pmf_vec != 0)) {
                            zero_PMF <- FALSE
                            cumsum_pmf_vec <- cumsum(pmf_vec)
                            lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                            if (any(lower95ci_bool_mask)) {
                                possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                            } else {
                                possible_cuttoff <- min_modal
                            }
                        } else {
                            shrink_bound <- max(eval_range)
                            # print(paste0("shrink mode/antimode to ", shrink_bound))
                            modes_vec <- modes_vec[modes_vec > shrink_bound]
                            antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                            if (length(antimodes_vec) == 0) {
                                antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                            }
                            if (length(modes_vec) == 0) {
                                modes_vec <- c()
                                possible_cuttoff <- noise_floor_fallback_freq
                                zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                            }
                        }
                        # unimodal and mode occurs below the noise floor. # same logic as if multimodal distribution but all modes occur below the noise floor fallback
                    } else {
                        print("unimodal below floor") # leave this here for de-bugging
                        # option 1 (less stringent) # drop everything below the noise fallback and that the 95% CI lower bound of everything that remains.
                        # option 2 (potentially more stringent) # Remove everything below the 95% CI upper bound of unimodal distribution. Then retain the everything above the 95% CI lower bound of what is left after the initial removal. Tbh I really doubt that this would ever give anything other than eval_range[1] because then there would likely be a mode above the fallback but I could be wrong.
                        # below is option 1
                        min_val <- ceiling(noise_floor_fallback_freq)
                        eval_range <- c(min_val:max_modal)
                        pmf_vec <- sapply(eval_range, function(val) {
                            dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                        })
                        pmf_vec[which(is.na(pmf_vec))] <- 0
                        if (any(pmf_vec != 0)) {
                            zero_PMF <- FALSE
                            cumsum_pmf_vec <- cumsum(pmf_vec)
                            lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                            if (any(lower95ci_bool_mask)) {
                                possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                            } else {
                                possible_cuttoff <- eval_range[1]
                            }
                        } else {
                            shrink_bound <- max(eval_range)
                            # print(paste0("shrink mode/antimode to ", shrink_bound))
                            modes_vec <- modes_vec[modes_vec > shrink_bound]
                            antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                            if (length(antimodes_vec) == 0) {
                                antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                            }
                            if (length(modes_vec) == 0) {
                                modes_vec <- c()
                                possible_cuttoff <- noise_floor_fallback_freq
                                zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                            }
                        }
                    }
                }
                if (possible_cuttoff < noise_floor_fallback_freq) {
                    possible_cuttoff <- ceiling(noise_floor_fallback_freq)
                }
                i_tile_kde_df <- data.frame(x = modal_set,
                                          y = modal_kde_density,
                                          bootstrap_iter = rep(i, modal_set_length),
                                          threshold = rep(possible_cuttoff, modal_set_length))
                p()
                i_tile_kde_df
            })
            print("recombining outputs")
            boot_tile_kde_df <- do.call(rbind, boot.tile.kde.list)
            return(boot_tile_kde_df)
        }
        boot_tile_kde_df <- bootstrap_mutant_threshold_parallel(1:n_bootstrap)
        progressr::handlers(global = FALSE)
        plan(sequential)
    }
    print(paste0('Bootstrapping cancer cells in mutant tile frequency finished!'))
    print(paste0("Bootstrapping cancer cell duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
    print('Running mutant tile threshold detection on the empirical data')
    # handle the cancer cells normally in one final one in case it is decided to then skip bootstrapping (not recommended).
    modal_data <- input_boot_data
    min_modal <- min(modal_data)
    max_modal <- max(modal_data)
    modal_set <- c(min_modal:max_modal)
    modal_set_length <- length(modal_set)
    ordered_modal_set <- ordered(modal_set, levels = modal_set)
    ordered_modal_data <- ordered(modal_data, levels = modal_set)
    modal.kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, type = "discrete", deg = 2) 
    # retain kde.fit density values for QC plotting.
    modal_kde_density <- dkde1d(x = ordered_modal_set, modal.kde.fit)
    # Kde fit QC
    modal.kde.fit.df <- data.frame(x = (modal.kde.fit$grid_points)+min_modal,
                                   y = modal.kde.fit$values)
    modal.kde.fit.df <- modal.kde.fit.df[((modal.kde.fit.df$x >= min_modal) & (modal.kde.fit.df$x <= max_modal)), ]
    modal.kde.fit.df[(modal.kde.fit.df$x == min_modal), "y"] = dkde1d(x = ordered(min_modal, levels = modal_set), modal.kde.fit)
    modal.kde.fit.df[(modal.kde.fit.df$x == max_modal), "y"] = dkde1d(x = ordered(max_modal, levels = modal_set), modal.kde.fit)
    if (!(opt$no_plots)) {
        dkde1d.modal.kde.fit.df <- data.frame(x = modal_set,
                                              y = modal_kde_density)
        caption = paste0('green and pink = kernel density estimation model fit values (kde1d)<br>blue = kernel density estimation discrete PMF (kde1d)')
        pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,"_mutant_tile_freq.kde1d.pdf"), useDingbats = F, height=5, width=6)
        p1 <- ggplot(modal.kde.fit.df, aes(x = x, y = y)) +
            geom_line(colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
            geom_point(colour = '#CC79A7', size = 0.5, alpha = 0.3, position = "identity") +
            geom_point(data = dkde1d.modal.kde.fit.df, aes(x = x, y = y), colour = "#56B4E9", size = 0.5, alpha = 1, position = "identity") +
            theme_classic() + 
            labs(caption = caption) +
            theme(plot.caption = element_textbox(color="black", size=6))
        print(p1)
        dev.off()
        nearest_fit_grid_point <- c()
        nearest_fit_value <- c()
        for (j in dkde1d.modal.kde.fit.df$x) {
            grid_diff <- abs(modal.kde.fit.df$x - j)
            min_diff <- min(grid_diff)
            min_diff_point <- which(grid_diff == min_diff)
            nearest_fit_grid_point <- c(nearest_fit_grid_point, modal.kde.fit.df$x[min_diff_point])
            nearest_fit_value <- c(nearest_fit_value, modal.kde.fit.df$y[min_diff_point])
        }
        diff_df <- data.frame(x = nearest_fit_grid_point,
                              y = nearest_fit_value)
        diff_df$scale <- dkde1d.modal.kde.fit.df$y/diff_df$y
        # removing the tails since I manually corrected those earlier
        diff_df <- diff_df[2:(nrow(diff_df)-1),]
        print("Summary of scaled differences between PDF and PMF of mutant tile kde.fit (was about 0.97-0.98 in testing):")
        print(summary(diff_df$scale))
        # okay so it definitely seems like the dkde1d differs from the values at the grid points.
        # based on testing this difference is not a consistent scale across samples. 
        # Only use the dkde1d PMF for mode detection since the difference is not consistent across samples though with a sample it typically seems to differ by less than 10-15%
        # The variation because the grid points don't perfectly match the ordered levels used by dkde1d does not fully account for this difference.
        caption = paste0('green and pink = ratio of (kernel density estimation model fit values (kde1d))/(kernel density estimation discrete PMF (kde1d))')
        pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,"_mutant_tile_freq_kde1d_fit_pmf_vs_pdf_scaled_difference.pdf"), useDingbats = F, height=5, width=6)
        p1 <- ggplot(diff_df, aes(x = x, y = scale)) +
            geom_line(colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
            geom_point(colour = '#CC79A7', size = 0.5, alpha = 0.6, position = "identity") +
            theme_classic() + 
            labs(caption = caption) + 
            theme(plot.caption = element_textbox(color="black", size=6)) +
            ggtitle("Scaled difference between PMF and PDF (expect jagged)")
        print(p1)
        p1 <- ggplot(diff_df, aes(x = x, y = scale, ymin = 0, ymax = ceiling(max(diff_df$scale)))) +
            geom_line(colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
            geom_point(colour = '#CC79A7', size = 0.5, alpha = 0.6, position = "identity") +
            theme_classic() +
            labs(caption = caption) + 
            theme(plot.caption = element_textbox(color="black", size=6)) +
            ggtitle("Scaled difference between PMF and PDF (roughly flat is good)")
        print(p1)
        dev.off()
    }
    # initial bw for modal and antimodal search.
    neo.bw <- modal.kde.fit$bw
    neo.bw_eval <- unique(c((c(1:20)*(neo.bw/20)), seq(neo.bw, 20*neo.bw, neo.bw/20)))
    neo.bw_eval <- sort(neo.bw_eval, decreasing=TRUE)
    # Modality and Antimodality Calculations
    m <- mean(modal.kde.fit.df$x)
    id <- 1
    all_ids <- c(id)
    # This part takes a long time (especially when bootstrapping).
    modes.lst <- lapply(neo.bw_eval, function(h) {
        # KDE with new bw
        kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, bw = h, type = "discrete", deg = 2)
        pmf <- dkde1d(x = ordered_modal_set, kde.fit)
        kde.fit.df <- data.frame(x = modal_set,
                                 y = pmf)
        # get modes in KDE at bw=h
        m.new <- sort(findmodes(kde.fit.df))
        len_pmf <- length(pmf)
        if (len_pmf > 1) {
            if (pmf[1] > pmf[2]) {
                m.new <- sort(unique(c(modal_set[1], m.new))) # if either tail of the distribution is higher than the point next to it we will treat it as a mode.
            } 
            if (pmf[len_pmf - 1] < pmf[len_pmf]) {
                m.new <- sort(unique(c(m.new, modal_set[len_pmf])))
            }
        }
        # Associate each previous mode with a nearest new mode.
        d <- outer(m.new, m, function(x,y) abs(x-y)) # calculate distance from each m.new to m
        j <- apply(d, 2, which.min) # find the index of the min value.
        g <- rep(NA_integer_, length(m.new)) # create empty vector for assigning mode ids.
        g[j] <- id[1:ncol(d)] # assign each mode with id the nearest mode in the prior iteration.
        k <- is.na(g) # Create new ids for new modes that appear. # boolean mask of unassigned
        # it is possible for one mode to disappear into another. This can cause g to shrink. If this happens the next time g expands it will repeat an id across different modes. need to track all ids assigned and update g based only on new ids rather than length of g.
        new_ids <- c((max(all_ids)+1):(max(all_ids)+1+sum(k)))[] # create vector of new ids and assign at boolean masked positions to g # use the universal all_ids list to keep track of all previously assigned ids to then only assign updates.
        g[k] <- new_ids[1:sum(k)]
        id <<- g # update id with g
        all_ids <<- unique(c(all_ids, id))
        id <<- g # update id with g
        m <<- m.new # update m with new
        data.frame(bw=h, Mode=m.new, id=g) # return dataframe of stuff as entry for position h in list.
    })
    bwh.modes <- do.call(rbind, args=modes.lst)
    bwh.modes$id <- factor(bwh.modes$id) # needed for plotting.
    bw_elbow_lst <- lapply(c(1:length(neo.bw_eval)), function(h) {
        h.bw <- neo.bw_eval[h]
        n.modes <- nrow(bwh.modes[bwh.modes$bw == h.bw,])
        data.frame(bw=h.bw, n.Modes=n.modes, scale = h)
    })
    bw_modes_elbow_df <- do.call(rbind, args=bw_elbow_lst)
    bw_modes_elbow_df <- bw_modes_elbow_df[order(bw_modes_elbow_df$bw, decreasing=FALSE),]
    # need to filter to only the first instance of a specific number of modes occurring otherwise we end up with a lot of points with zero curvature that throws everything off.
    first_mode_points <- c()
    mode_list <- c()
    for (j in 1:nrow(bw_modes_elbow_df)) {
        n_modes <- bw_modes_elbow_df$n.Modes[j]
        if (!(n_modes %in% mode_list)) {
            mode_list <- c(mode_list, n_modes)
            first_mode_points <- c(first_mode_points, j)
        }
    }
    bw_modes_elbow_df_nozero <- bw_modes_elbow_df[first_mode_points,]
    bw_modes_elbow_df_nozero$index <- rownames(bw_modes_elbow_df_nozero)
    rownames(bw_modes_elbow_df_nozero) <- c(1:nrow(bw_modes_elbow_df_nozero))
    # Calculate the point of maximum curvature from the data with zeros removed.
    # Modified from Source - https://stackoverflow.com/a/62252396
    # In the past I've used a function for this in Scanpy or Seurat. Wanted to try this out 
    bw_modes_elbow_df_nozero$dx <- NA
    bw_modes_elbow_df_nozero$dy <- NA
    dx <- diff(c(bw_modes_elbow_df_nozero$bw, bw_modes_elbow_df_nozero$bw[1]))
    dxj <- dx[1:(length(dx)-1)]
    bw_modes_elbow_df_nozero$dx[2:nrow(bw_modes_elbow_df_nozero)] <- dxj
    dy <- diff(c(bw_modes_elbow_df_nozero$n.Modes, bw_modes_elbow_df_nozero$n.Modes[1]))
    dyj <- dy[1:(length(dy)-1)]
    bw_modes_elbow_df_nozero$dy[2:nrow(bw_modes_elbow_df_nozero)] <- dyj
    ds <- sqrt(dxj^2 + dyj^2)
    ddx <- dxj/ds
    ddy <- dyj/ds
    ds2 <- (ds + c(ds[-1], ds[1]))/2
    bw_modes_elbow_df_nozero$Cx <- NA
    bw_modes_elbow_df_nozero$Cy <- NA
    bw_modes_elbow_df_nozero$Cx[2:(nrow(bw_modes_elbow_df_nozero)-2)] <- c(diff(c(ddx, ddx[1]))/ds2)[c(1:(length(diff(c(ddx, ddx[1]))/ds2)-1))]
    bw_modes_elbow_df_nozero$Cy[2:(nrow(bw_modes_elbow_df_nozero)-2)] <- c(diff(c(ddy, ddy[1]))/ds2)[c(1:(length(diff(c(ddy, ddy[1]))/ds2)-1))]
    non_na_mask <- !(is.na(bw_modes_elbow_df_nozero$Cx))
    dd_index <- c(1:(length(ddy)-2))
    bw_modes_elbow_df_nozero$K <- NA
    bw_modes_elbow_df_nozero$K[non_na_mask] <- (ddy[dd_index] * bw_modes_elbow_df_nozero$Cx[non_na_mask] - ddx[dd_index] * bw_modes_elbow_df_nozero$Cy[non_na_mask])/((ddx[dd_index]^2 + ddy[dd_index]^2)^(3/2))
    # get the absolute values and then the empirical_curve_bw
    bw_modes_elbow_df_nona <- bw_modes_elbow_df_nozero[!(is.na(bw_modes_elbow_df_nozero$K)), ]
    bw_modes_elbow_df_nona$abs_K <- abs(bw_modes_elbow_df_nona$K)
    bw_modes_elbow_df_nona_neg <- bw_modes_elbow_df_nona[bw_modes_elbow_df_nona$K < 0, ] # make sure that the curvature is negative so we get a valley instead of hill
    empirical_curve_bw <- bw_modes_elbow_df_nona_neg$bw[which(bw_modes_elbow_df_nona_neg$abs_K == max(bw_modes_elbow_df_nona_neg$abs_K))]
    if (neo_bw_used == 'spline') { 
        # current spline implementation can result in C stack usage errors so only do this if the user asks for it.
        # For now only run spline if the user explicitly requests it. This will help to minimize errors and failed runs.
        elbow <- elbow_point( x=bw_modes_elbow_df$scale, y=bw_modes_elbow_df$n.Modes)
        elbow_x <- round(elbow$x)
        if (elbow_x > max(bw_modes_elbow_df$scale)) {
            elbow_x <- max(bw_modes_elbow_df$scale)
        } else if (elbow_x < min(bw_modes_elbow_df$scale)) {
            elbow_x <- min(bw_modes_elbow_df$scale)
        }
        spline_curve_bw = bw_modes_elbow_df[(bw_modes_elbow_df$scale == elbow_x), 'bw']
        elbow_spline_df <- data.frame(x = bw_modes_elbow_df$bw,
                                      y = rev(elbow$fitApprox$y))
    }
    # bw-mode elbow Kneedle approximation for neoplastic empirical data.
    x1_bw <- min(bw_modes_elbow_df$bw) # x1
    x2_bw <- max(bw_modes_elbow_df$bw) # x2
    y1_n_mode <- bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == x1_bw] # y1
    y2_n_mode <- bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == x2_bw] # y2
    normal_bw_mode_slope <- (y2_n_mode - y1_n_mode)/(x2_bw-x1_bw)
    y_int <- y1_n_mode - (normal_bw_mode_slope * x1_bw)
    residual_vec <- c()
    for (bw in bw_modes_elbow_df$bw) {
        y_measured <-  bw_modes_elbow_df$n.Modes[bw_modes_elbow_df$bw == bw]
        y_calc <- (normal_bw_mode_slope * bw) + y_int
        residual <- y_measured - y_calc
        residual_vec <- c(residual_vec, residual)
    }
    bw_modes_elbow_df$knee_residual <- residual_vec
    if (all(residual_vec >= 0)) {
        max_abs_residual <- residual_vec[length(residual_vec)]
    } else {
        max_abs_residual <- residual_vec[which(residual_vec == min(residual_vec))] # requiring that value be below the curve to 
    }
    kneedle_max_residual_bw <- bw_modes_elbow_df$bw[bw_modes_elbow_df$knee_residual == max_abs_residual]
    max_bw <- max(c(empirical_curve_bw, neo.bw, kneedle_max_residual_bw))
    if (neo_bw_used == 'max') {
        elbow_bw <- max_bw
    } else if (neo_bw_used == 'kneedle') {
        elbow_bw <- kneedle_max_residual_bw
    } else if (neo_bw_used == 'spline') {
        elbow_bw <- spline_curve_bw
    } else if (neo_bw_used == 'emprical') {
        elbow_bw <- empirical_curve_bw
    } else {
        elbow_bw <- neo.bw
    }
    if (!(opt$no_plots)) {
        if (neo_bw_used == 'spline') {
            caption = paste0('Bandwidth used for critical bw estimation: ', elbow_bw, ' (',neo_bw_used,')<br>pink = Sheather and Jones estimated bw (kde1d) (',neo.bw,')<br>orange = kneedle estimated bw (',kneedle_max_residual_bw,') <br>yellow = bw approximated by maxmimum empirical 2nd order absolute curvature (',empirical_curve_bw,')<br>modified spline 2nd order max curavture (',spline_curve_bw,')')
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_elbow.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df, aes(x=bw, y = n.Modes)) +
                geom_point(size=0.5, alpha = 0.5, position = "identity") +
                geom_line(data=elbow_spline_df, aes(x=.data[['x']], y=.data[['y']]), colour = "#56B4E9", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = spline_curve_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + 
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) + 
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = paste0("Bandwidth"),
                      y = paste0("Number of modes"),
                      title = paste0("Bandwidth Mode Elbow Plot"),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_empirical_2nd_order_abs_curvature_noconstants.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df_nona, aes(x=bw, y = abs_K)) +
                geom_point(size=1, alpha = 0.5, position = "identity") +
                geom_line(data=elbow_spline_df, aes(x=.data[['x']], y=.data[['y']]), colour = "#56B4E9", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = spline_curve_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + 
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = paste0("Bandwidth"),
                      y = paste0("absolute(Curvature)"),
                      title = paste0("Bandwidth Mode Curvature Plot"),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black",size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_elbow_noconstants.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df_nona, aes(x=bw, y = n.Modes)) +
                geom_point(size=1, alpha = 0.5, position = "identity") +
                geom_line(data=elbow_spline_df, aes(x=.data[['x']], y=.data[['y']]), colour = "#56B4E9", linetype = 1, linewidth = 0.5, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = spline_curve_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + 
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = paste0("Bandwidth"),
                      y = paste0("Number of modes"),
                      title = paste0("Bandwidth Mode Elbow Plot (only differences)"),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
        } else {
            caption = paste0('Bandwidth used for critical bw estimation: ', elbow_bw, ' (',neo_bw_used,')<br>pink = Sheather and Jones estimated bw (kde1d) (',neo.bw,')<br>orange = kneedle estimated bw (',kneedle_max_residual_bw,') <br>yellow = bw approximated by maxmimum empirical 2nd order absolute curvature (',empirical_curve_bw,')')
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_elbow.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df, aes(x=bw, y = n.Modes)) +
                geom_point(size=0.5, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = paste0("Bandwidth"),
                      y = paste0("Number of modes"),
                      title = paste0("Bandwidth Mode Elbow Plot"),
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color="black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour="black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_empirical_2nd_order_abs_curvature_noconstants.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df_nona, aes(x=bw, y = abs_K)) +
                geom_point(size=1, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = "Bandwidth",
                      y = "absolute(Curvature)",
                      title = "Bandwidth Mode Curvature Plot",
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
            pdf(paste0(out_dir,'/',trial_dir,'/',opt$sample,"_",var_allele,".neoplastic_bw_mode_elbow_noconstants.pdf"),useDingbats = F, height = 5, width = 6)
            p1 <- ggplot(bw_modes_elbow_df_nona, aes(x=bw, y = n.Modes)) +
                geom_point(size=1, alpha = 0.5, position = "identity") +
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                labs( x = "Bandwidth",
                      y = "Number of modes",
                      title = "Bandwidth Mode Elbow Plot (only differences)",
                      caption = caption) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color = "black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
        }
    }
    # get the critical bw from the elbow_bw.
    dkde1d.n.modes <- length(bwh.modes[bwh.modes$bw == elbow_bw, 'id']) # initial modality assuming the elbow_bw is a good estimate.
    bw_modes_elbow_df_crit <- bw_modes_elbow_df[bw_modes_elbow_df$bw <= elbow_bw,] # get just the Mode count at the elbow_bw.
    dkde1d.bw.crit.bw.below <- max(bw_modes_elbow_df_crit[bw_modes_elbow_df_crit$n.Modes > dkde1d.n.modes, "bw"]) # find the closest bw that results in 1 + the mode count of the elbow_bw.
    dkde1d.bw.crit <- neo.bw_eval[which(neo.bw_eval == dkde1d.bw.crit.bw.below)-1] # one bw size up is then the critical bw that we will use.
    # mode of the each part of the distribution is then right as the new mode appears when we are increasing bw size
    modes_vec <- sort(bwh.modes[bwh.modes$bw == dkde1d.bw.crit, 'Mode'])
    if (!(opt$no_plots)) {
        dkde1d_mode_df <- data.frame(bw = rep(dkde1d.bw.crit, length(modes_vec)),
                                     Mode = modes_vec)
        # plot the modes and mark them on the plot:
        if (neo_bw_used == 'spline') {
            caption = paste0('Points = ',length(modes_vec),' modes at critical bandwidth<br>Blue horizontal = critical bw (',dkde1d.bw.crit,')<br>Bandwidth used for critical bw estimation: ', elbow_bw, ' (',neo_bw_used,')<br>pink horizontal = Sheather and Jones estimated bw (kde1d) (',neo.bw,')<br>orange horizontal = kneedle estimated bw (',kneedle_max_residual_bw,')<br>green horizontal = bw from modified spline fit of 2nd order max curavture (',spline_curve_bw,')<br>yellow horizontal = bw approximated by maxmimum empirical 2nd order absolute curvature (',empirical_curve_bw,')')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".neoplastic_mode_trace.pdf"), useDingbats = F, height=5, width=6)
            p1 <- ggplot(bwh.modes, aes(bw, Mode)) +
                geom_line(aes(col=id), linewidth=0.7, show.legend=FALSE, position = "identity") +
                geom_point(aes(bw, Mode), data=dkde1d_mode_df, size=3, colour="black", alpha=0.5, position = "identity") + 
                force_panelsizes(rows = unit(3.7, "in"),
                                 cols = unit(3.7, "in")) +
                geom_vline(xintercept = dkde1d.bw.crit, linetype = 2, color = "#56B4E9", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = spline_curve_bw, linetype = 2, color = "#009E73", linewidth = 0.7, alpha = 0.7) + 
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                scale_x_log10() +
                coord_flip() +
                theme_classic() + 
                labs(caption = caption,
                     title = "Mode Trace of mutant tile frequency") + 
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
        } else {
            caption = paste0('Points = ',length(modes_vec),' modes at critical bandwidth<br>Blue horizontal = critical bw (',dkde1d.bw.crit,')<br>Bandwidth used for critical bw estimation: ', elbow_bw, ' (',neo_bw_used,')<br>pink horizontal = Sheather and Jones estimated bw (kde1d) (',neo.bw,')<br>orange horizontal = kneedle estimated bw (',kneedle_max_residual_bw,')<br>yellow horizontal = bw approximated by maxmimum empirical 2nd order absolute curvature (',empirical_curve_bw,')')
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,"_",var_allele,".neoplastic_mode_trace.pdf"), useDingbats = F, height=5, width=6)
            p1 <- ggplot(bwh.modes, aes(bw, Mode)) +
                geom_line(aes(col=id), linewidth=0.7, show.legend=FALSE, position = "identity") +
                geom_point(aes(bw, Mode), data=dkde1d_mode_df, size=3, colour="black", alpha=0.5, position = "identity") + 
                force_panelsizes(rows = unit(3.7, "in"),
                                 cols = unit(3.7, "in")) +
                geom_vline(xintercept = dkde1d.bw.crit, linetype = 2, color = "#56B4E9", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = neo.bw, linetype = 2, color = "#CC79A7", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = kneedle_max_residual_bw, linetype = 2, color = "#E69F00", linewidth = 0.7, alpha = 0.7) +
                geom_vline(xintercept = empirical_curve_bw, linetype = 2, color = "#F0E442", linewidth = 0.7, alpha = 0.7) +
                scale_x_log10() +
                coord_flip() +
                theme_classic() + 
                labs(caption = caption,
                     title = "Mode Trace of mutant tile frequency") + 
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color="black", size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.caption = element_textbox(color="black", size=6))
            print(p1)
            dev.off()
        }
    }
    # get kernel density estimation with critical bw.
    kde.fit <- kde1d(ordered_modal_data, xmin = min_modal, xmax = max_modal, bw = dkde1d.bw.crit, type = "discrete", deg = 2)
    pmf <- dkde1d(x = ordered_modal_set, kde.fit)
    kde.fit.df <- data.frame(x = modal_set,
                             y = pmf)
    # get antimodes in KDE at bw = dkde1d.bw.crit
    m.new <- sort(findmodes(kde.fit.df))
    m.count <- length(m.new)
    if (m.count > 1) {
        # get the antimodes
        antimodes_vec <- sort(findantimodes(kde.fit.df))
        # filter to only include values contained between the modes. due to how we are running the calc it can return antimodes outside the modes.
        antimodes_vec <- antimodes_vec[ (antimodes_vec > m.new[1]) & (antimodes_vec < m.new[m.count])]
    } else {
        antimodes_vec <- c()
    }
    # Neoplastic cell mutant tile threshold detection.
    n_modes <- length(modes_vec)
    print("modes_vec")
    print(modes_vec)
    print("antimodes_vec")
    print(antimodes_vec)
    zero_PMF <- TRUE # make sure there are no zero values in the PMF vector at the locations we are evaluating.
    possible_cutoff <- noise_floor_fallback_freq # pre-emptively set in case the below does not determine a different one.
    while (zero_PMF) {    
        if ((n_modes > 1) & (modes_vec[1] <= noise_floor_fallback_freq)) { # there are multiple modes and at least one antimode.
            # now subset out the data below the antimode and run a kde on just the data above the antimode. # then use the 95% threshold from the remainder as the frequency cutoff.
            # Find the first mode greater than the fallback
            mode_mask <- modes_vec > noise_floor_fallback_freq # this must be at least the second mode (could be higher)
            # multimodal and at least one occurs above the noise floor.
            if (any(mode_mask)) {
                print("multimodal at least one below the floor and one above") # leave this here for de-bugging
                min_mode <- modes_vec[which(mode_mask)[1]]
                anti_mask <- antimodes_vec < min_mode # min_mode is always the 2nd or higher mode so there will always be at least 1 true value.
                if (any(anti_mask)) {
                    min_anti <- antimodes_vec[which(anti_mask)][sum(anti_mask)] # take the highest value here in case there are multiple modes/anitmodes below the threshold.
                } else {
                    min_anti <- ceiling(noise_floor_fallback_freq) 
                }
                anti_mask <- antimodes_vec > min_mode
                if (any(anti_mask)) {
                    upper_anti <- antimodes_vec[which(anti_mask)][1] 
                } else {
                    upper_anti <- max_modal
                }
                # dkde1d PMF calc requires integers
                min_anti_floor <- floor(min_anti) # 
                upper_anti_ceil <- ceiling(upper_anti)
                eval_range <- min_anti_floor:upper_anti_ceil
                pmf_vec <- sapply(eval_range, function(val) {
                    dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                })
                # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
                pmf_vec[which(is.na(pmf_vec))] <- 0
                if (any(pmf_vec != 0)) {
                    zero_PMF <- FALSE # exit the loop. In theory it is possible for all of the values to be at a single point in the range so we exit if PMF contains a single non-zero value.
                    cumsum_pmf_vec <- cumsum(pmf_vec)
                    lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                    if (any(lower95ci_bool_mask)) {
                        possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                    } else {
                        possible_cuttoff <- min_anti_floor
                    } 
                } else { # subset the modes_vec and antimodes vec up if any values are below max_modal
                    shrink_bound <- max(eval_range)
                    print(paste0("shrink mode/antimode to ", shrink_bound))
                    modes_vec <- modes_vec[modes_vec > shrink_bound]
                    antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                    if (length(antimodes_vec) == 0) {
                        antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                    }
                    if (length(modes_vec) == 0) {
                        modes_vec <- c()
                        possible_cuttoff <- noise_floor_fallback_freq
                        zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                    }
                }
            } else { # mutlimodal and all occur below the noise floor.
                print("multimodal none above") # leave this here for de-bugging
                # option 1 (less stringent) # drop everything below the noise fallback and that the 95% CI lower bound of everything that remains.
                # option 2 (potentially more stringent) # Remove everything below the 95% CI upper bound of unimodal distribution. Then retain the everything above the 95% CI lower bound of what is left after the initial removal. Tbh I really doubt that this would ever give anything other than eval_range[1] because then there would likely be a mode above the fallback but I could be wrong.
                # below is option 2
                modal_pmf_vec <- sapply(modal_set, function(val) {
                    dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                })
                cumsum_modal_pmf_vec <- cumsum(modal_pmf_vec)
                upper95noise_mask <- cumsum_modal_pmf_vec > 0.975
                eval_range <- c(min_modal:max_modal)[upper95noise_mask]
                pmf_vec <- sapply(eval_range, function(val) {
                    dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
                })
                # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
                pmf_vec[which(is.na(pmf_vec))] <- 0
                if (any(pmf_vec != 0)) {
                    zero_PMF <- FALSE
                    cumsum_pmf_vec <- cumsum(pmf_vec)
                    lower95ci_bool_mask <- (cumsum_pmf_vec/max(cumsum_pmf_vec)) >= 0.025
                    if (any(lower95ci_bool_mask)) {
                        possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                    } else {
                        possible_cuttoff <- eval_range[1]
                    }
                } else {
                    shrink_bound <- max(eval_range)
                    print(paste0("shrink mode/antimode to ", shrink_bound))
                    modes_vec <- modes_vec[modes_vec > shrink_bound]
                    antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                    if (length(antimodes_vec) == 0) {
                        antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                    }
                    if (length(modes_vec) == 0) {
                        modes_vec <- c()
                        possible_cuttoff <- noise_floor_fallback_freq
                        zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                    }
                }
            }
            # left off here.
            # multimodal (2 or more) where all modes are greater than the noise floor.
        } else if ((n_modes > 1) & (modes_vec[1] > noise_floor_fallback_freq)) {
            print("multimodal all above") # leave this here for de-bugging
            # if there are multiple modes and the smallest is greater than the noise floor 
            # then use find the 95% CI lower bound restricted to the PDF of the smallest node.
            # poor man's way of approximating the lambda's intersection of the PDF during the excess mass calculation.
            # check if it is greater than the noise_floor_fallback_freq. 
            # if it is greater then use it.
            mode_mask <- modes_vec > noise_floor_fallback_freq
            min_mode <- modes_vec[which(mode_mask)[1]]
            anti_mask <- antimodes_vec < min_mode
            if (any(anti_mask)) {
                min_anti <- antimodes_vec[anti_mask][sum(anti_mask)]
            } else {
                min_anti <- min_modal # okay to use min_modal here instead of the noise floor because if possible_cutoff is below the floor then we just fallback to the floor anyways.
            }
            anti_mask <- antimodes_vec > min_anti
            if (length(antimodes_vec) > 1) {
                upper_anti <- antimodes_vec[anti_mask][1]
            } else {
                upper_anti <- max_modal
            }
            # convert back to integers for pmf calc
            min_anti_floor <- floor(min_anti)
            upper_anti_ceil <- ceiling(upper_anti)
            eval_range <- c(min_anti_floor:upper_anti_ceil)
            pmf_vec <- sapply(eval_range, function(val) {
                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
            })
            # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
            pmf_vec[which(is.na(pmf_vec))] <- 0
            if (any(pmf_vec != 0)) {
                zero_PMF <- FALSE
                cumsum_pmf_vec <- cumsum(pmf_vec)
                rescaled_cumsum_pmf_vec <- cumsum_pmf_vec/max(cumsum_pmf_vec)
                lower95ci_bool_mask <- rescaled_cumsum_pmf_vec >= 0.025
                if (any(lower95ci_bool_mask)) {
                    possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                } else {
                    possible_cuttoff <- min_anti_floor
                }
            } else {
                shrink_bound <- max(eval_range)
                print(paste0("shrink mode/antimode to ", shrink_bound))
                modes_vec <- modes_vec[modes_vec > shrink_bound]
                antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                if (length(antimodes_vec) == 0) {
                    antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                }
                if (length(modes_vec) == 0) {
                    modes_vec <- c()
                    possible_cuttoff <- noise_floor_fallback_freq
                    zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                }
            }
            # unimodal where mode is greater than noise_floor_fallback_freq. (no antimodes)
        } else if (modes_vec[1] > noise_floor_fallback_freq) {
            print("unimodal above floor") # leave this here for de-bugging
            eval_range <- modal_set
            pmf_vec <- sapply(eval_range, function(val) {
                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
            })
            # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
            pmf_vec[which(is.na(pmf_vec))] <- 0
            if (any(pmf_vec != 0)) {
                zero_PMF <- FALSE
                cumsum_pmf_vec <- cumsum(pmf_vec)
                lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                if (any(lower95ci_bool_mask)) {
                    possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                } else {
                    possible_cuttoff <- min_modal
                }
            } else {
                shrink_bound <- max(eval_range)
                print(paste0("shrink mode/antimode to ", shrink_bound))
                modes_vec <- modes_vec[modes_vec > shrink_bound]
                antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                if (length(antimodes_vec) == 0) {
                    antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                }
                if (length(modes_vec) == 0) {
                    modes_vec <- c()
                    possible_cuttoff <- noise_floor_fallback_freq
                    zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                }
            }
            # unimodal and mode occurs below the noise floor. # same logic as if multimodal distribution but all modes occur below the noise floor fallback
        } else {
            print("unimodal below floor") # leave this here for de-bugging
            # option 1 (less stringent) # drop everything below the noise fallback and that the 95% CI lower bound of everything that remains.
            # option 2 (potentially more stringent) # Remove everything below the 95% CI upper bound of unimodal distribution. Then retain the everything above the 95% CI lower bound of what is left after the initial removal. Tbh I really doubt that this would ever give anything other than eval_range[1] because then there would likely be a mode above the fallback but I could be wrong.
            # below is option 1
            min_val <- ceiling(noise_floor_fallback_freq)
            eval_range <- c(min_val:max_modal)
            pmf_vec <- sapply(eval_range, function(val) {
                dkde1d(ordered(val, levels = modal_set), modal.kde.fit)
            })
            # dkde1d() will return NA values at points where the pmf is zero. Need to set them to 0 or cumsum() will return an entire vector of NaN values.
            pmf_vec[which(is.na(pmf_vec))] <- 0
            if (any(pmf_vec != 0)) {
                zero_PMF <- FALSE
                cumsum_pmf_vec <- cumsum(pmf_vec)
                lower95ci_bool_mask <- cumsum_pmf_vec/max(cumsum_pmf_vec) >= 0.025
                if (any(lower95ci_bool_mask)) {
                    possible_cuttoff <- eval_range[min(which(lower95ci_bool_mask))]
                } else {
                    possible_cuttoff <- eval_range[1]
                }
            } else {
                shrink_bound <- max(eval_range)
                print(paste0("shrink mode/antimode to ", shrink_bound))
                modes_vec <- modes_vec[modes_vec > shrink_bound]
                antimodes_vec <- antimodes_vec[antimodes_vec > shrink_bound]
                if (length(antimodes_vec) == 0) {
                    antimodes_vec <- c() # reset to make sure loop comparisons behave as expected
                }
                if (length(modes_vec) == 0) {
                    modes_vec <- c()
                    possible_cuttoff <- noise_floor_fallback_freq
                    zero_PMF <- FALSE # if this happens then all of the data is below the noise floor cutoff and the only modes found above were noise from PMF calculation. In this case we fall back to using the noise floor cutoff.
                }
            }
        }
    }
    if (possible_cuttoff < noise_floor_fallback_freq) {
        possible_cuttoff <- ceiling(noise_floor_fallback_freq)
    }
    print("Empirical mutant tile frequency cutoff from automated modal detection: ")
    print(possible_cuttoff)
    tile_kde_df <- data.frame(x = modal_set,
                              y = modal_kde_density,
                              bootstrap_iter = rep((n_bootstrap + 1), modal_set_length),
                              threshold = rep(possible_cuttoff, modal_set_length))
    if (n_bootstrap > 0) {
        tile_kde_df <- rbind(boot_tile_kde_df, tile_kde_df)
    } else {
        tile_kde_df <- tile_kde_df
    }
    mutant_tile_cutoff_list <- lapply(1:(n_bootstrap + 1), function(i) {
        tile_kde_df[(tile_kde_df$bootstrap_iter == i),'threshold'][1]
    })
    cutoff_vec <- unname(unlist(mutant_tile_cutoff_list))
    tile_vline_kde_df <- data.frame(bootstrap_iter = c(1:(n_bootstrap + 1)),
                                    threshold = cutoff_vec)
    frequency_cutoff <- median(tile_vline_kde_df$threshold)
    # in case the median ends up being a fraction.
    if (frequency_cutoff < ceiling(noise_floor_fallback_freq)) {
        frequency_cutoff <- ceiling(noise_floor_fallback_freq)
    }
    if (!(opt$no_plots)) {
        caption = paste0('green = cancer cell mutant tile empirical kernel density estimation<br>yellow = bootstrap of cancer cell mutant tile frequency noise thresholds (n iterations: ',n_bootstrap,')<br>pink dash = cancer cell mutant tile noise threshold (',frequency_cutoff,' = median of bootstrap thresholds)<br>orange dash = normal cell determined mutant tile noise floor (',ceiling(noise_floor_fallback_freq),')')
        pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_tile_frequency_histogram.KDE_boostrap",n_bootstrap,".pdf"), useDingbats = F,height=6, width = 12)
        p1 <- ggplot(input_counts_data_no_zeros) + 
            # use color blind friendly pallete for collaborators
            geom_histogram(aes(x = .data[[var_cell_mutant_col.frm]], y = after_stat(density)), bins = 50, fill = "#56B4E9") + 
            force_panelsizes(rows = unit(4, "in"), 
                             cols = unit(4, "in")) + # set panel size first so if you need to rasterize the lines later they are plotted properly
            rasterize(geom_line(data = tile_kde_df, aes(x = x, y = y, group=bootstrap_iter), colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.3, position = "identity", stat='identity', show.legend = F), dpi=600) +
            rasterize(geom_vline(xintercept = tile_vline_kde_df$threshold, colour = '#F0E442', linetype=1, alpha = 0.5, linewidth=1, position = "identity"), dpi=600) +
            geom_vline(xintercept = frequency_cutoff, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
            geom_vline(xintercept = ceiling(noise_floor_fallback_freq), colour = '#D55E00', linetype=3, alpha = 1, linewidth=1) +
            labs( x = paste0(gsub("_"," ",var_cell_mutant_col)),
                  y = paste0("Density"),
                  caption = caption,
                  title = paste0("Distribution of cancer cells presence in mutant ",var_allele," tiles (","Kernel_density_estimation",").")) +
            theme_classic() +
            theme(axis.text.x = element_text(color = "black"),
                  axis.text.y = element_text(color = "black"),
                  axis.line.x = element_line(color="black", linewidth = 0.5),
                  axis.line.y = element_line(color="black", linewidth = 0.5),
                  axis.title = element_text(color="black", size=12),
                  axis.ticks = element_line(color = "black"),
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.background = element_blank(),
                  panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                  aspect.ratio=1,
                  legend.position="none",
                  # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                  plot.title = element_textbox_simple(color="black", hjust = 2, vjust=0),
                  plot.caption = element_textbox(color="black", size=6))
        suppressWarnings(print(p1))
        dev.off()
    }
    
    # After getting the frequency cutoff from the noise floor detection solution and the multimodal detection solution above show the user what the cutoffs would be had we strictly just relied on the bounds of the 95% confidence interval.
    # emprirical_pmf_ci_thesholds <- get_PMF_95ci_threshold(input_data = input_counts_data_no_zeros, pmf_col = var_cell_mutant_col.frm, var = var_allele)
    # print("Raw thresholds empirical 95% bound cutoff:")
    # print(emprirical_pmf_ci_thesholds)
    print("Mutant tile frequency cutoff from automated modal detection: ")
    print(frequency_cutoff)
    print("Mutant tile threshold used: ")
    print(frequency_cutoff)
    # apply the frequency cutoff to the data.
    barcodes_freq_95cutoff <- input_counts_data_no_zeros[(input_counts_data_no_zeros[, var_cell_mutant_col.frm] >= frequency_cutoff), "barcode"]
    freq_95cutoff_col <- paste0(g_var_allele,"_mut_call_by_tile_freq")
    obj@meta.data[, freq_95cutoff_col] <- paste0('Non-mutant_',var_allele)
    obj@meta.data[, freq_95cutoff_col] <- "Normal"
    obj@meta.data[obj_cancer_cell_mask, freq_95cutoff_col] <- paste0('Non-mutant_',var_allele)
    obj@meta.data[obj$barcode %in% barcodes_freq_95cutoff, freq_95cutoff_col] <- paste0("Mutant_",var_allele)
    input_counts_data_no_zeros[, freq_95cutoff_col] <- paste0('Non-mutant_',var_allele)
    input_counts_data_no_zeros[input_counts_data_no_zeros$barcode %in% barcodes_freq_95cutoff, freq_95cutoff_col] <- paste0('Mutant_',var_allele)
    
    # For distance there is a large spike at 0 and then a gap of almost no binned counts binned counts before the distribution begins to look more continuous.
    # The large spike at 0 followed by a gap is easily explained by my using centroid to centroid distance between cells rather than trying to calculate the strict polygon edge to polygon edge distance.
    # Any transcript regardless of where it occurs in the cell is just present at zero. This is an obvious artifact that results from how we are measuring distance.
    # As it is currently implemented we need to remove all 0 values in order to model this 
    # I may look into seeing if there is a way to calculate polygon to polygon distances in the future.
    input_counts_data_no_zeros_min_dist <- input_counts_data_no_zeros[(input_counts_data_no_zeros[, sqrt.var_cell_dist_col.frm] > 0), ] # this also handles the -1 "distance" value introduced if opt$distance_threshold=='variant' is True.
    
    #########
    # # Evaluating what bw estimation method and kernel should be used for distance thresholding.
    # bw_vec <- c()
    # for (i in 1:100) {
    #     sqrt_dist_sample <- sample(x = input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], size = 300)
    #     bwnrd0 <- stats::bw.nrd0(sqrt_dist_sample)
    #     bwnrd <- stats::bw.nrd(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])
    #     bwSJ_ste <- stats::bw.SJ(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], method = 'ste')
    #     bwSJ_dpi <- stats::bw.SJ(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], method = 'dpi')
    #     bwucv <- stats::bw.ucv(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])
    #     bwbcv <- stats::bw.bcv(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])
    # }
    # # documentation regarding different stats bandwidth methods: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/bandwidth.html#reference+bandwidth.Rd+R+3AScott+3A1992
    # bwnrd0 <- stats::bw.nrd0(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]) # This implements Silverman's rule which is innacurrate when the distribution deviates from normal (see: ISBN:978-0-412-24620-3 hosted: https://archive.org/details/densityestimatio00silv_0/page/44/mode/2up (simplified: https://en.wikipedia.org/wiki/Kernel_density_estimation)). Based on our prior attempts at modeling We know our distribution of distances more closely resembles something that of an extreme value distribution so we should not use this.
    # bwnrd <- stats::bw.nrd(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]) # Scott's rule of thumb also requires that the distribution be approximately normally distributed. This will also likely result in over-smoothing of the data. We don't want this because in theory it is possible for a sample to have multiple tumor microregions with shared clonality but varying expression levels. An example, would be if you have one region of dense tumor and another of sparse tumor invasion then you could end up with a distance distribution that is multimodal which would not be well suited to a normal approximation.
    # bwSJ_ste <- stats::bw.SJ(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], method = 'ste') # we will use this one.
    # bwSJ_dpi <- stats::bw.SJ(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], method = 'dpi') 
    # bwucv <- stats::bw.ucv(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]) 
    # bwbcv <- stats::bw.bcv(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]) # this one can sometimes give similar results to the parametric models when looking at multimodal distributions which is not good. Se we will avoid it. https://aakinshin.net/posts/kde-bw/
    # bw_name_vec <- c('bw.nrd0', 'bw.nrd', 'bw.SJ_ste', 'bw.SJ_dpi', 'bw.ucv', 'bw.bcv')
    # bw_vec <- c(bwnrd0, bwnrd, bwSJ_ste, bwSJ_dpi, bwucv, bwbcv)
    # print(bw_vec)
    # # [1] 0.11315027 0.13326588 0.08776657 0.08873114 0.08592818 0.08830284
    # # library(bench)
    # # bw.SJ(x, method = 'ste') and bw.ucv(x) seem to give similar results. While bw.ucv is faster (see below), as far as I can tell bw.SJ and its derivatives are more widely implemented and so will facilitate easier translations 
    # # print(bench::bench_time(stats::bw.ucv(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])))
    # # # process    real 
    # # #  3.32ms  3.34ms
    # # print(bench::bench_time(stats::bw.SJ(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm], method = 'ste')))
    # # # process    real 
    # # #  5.13ms  5.16ms
    # # after reviewing available literature and benchmarking by others it appears that Sheather and Jones method (SJ) is a robust method that can work on both parametric and non-parametric distributions.
    # # There is a similar implementation (Improved Sheather–Jones which builds upon SJ ste) method to this in the python KDEpy package (see: https://kdepy.readthedocs.io/en/latest/bandwidth.html and https://arxiv.org/pdf/1011.2602).
    # # At some point in the near future after this project is done I need to migrate my code base and methods to python as I am consistently running into the R vector size limit when working with image-based spatial datasets.
    # # The ucv seems to be less broadly implemented.
    # # to make sure this decision makes sense and see how it will affect the density distributions I am going to run every available kernel with every available bandwidth estimator to observe the results.
    # # tbh with this many data points I don't expect a large difference but I could be surprised.
    # 
    # # drafting code setup.
    # guass.bwnrd0.dens <- density(x = input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm],
    #                              bw = bwnrd0,
    #                              kernel = "gaussian")
    # # this and summary don't give much useful information for my purposes since the distribution is so strongly skewed.
    # # print(guass.bwnrd0.dens)
    # density_name <- "guass.bwnrd0.dens"
    # print(quantile(guass.bwnrd0.dens, p = 0.975))
    # #   97.5% 
    # # 10.9521
    # guass.bwnrd0.dens_95upper <- unname(quantile(guass.bwnrd0.dens, p = 0.975))
    # guass.bwnrd0.dens.df <- data.frame(x = guass.bwnrd0.dens$x,
    #                                    y = guass.bwnrd0.dens$y)
    # pdf(paste0(out_dir, "/20260303/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram.",density_name,".pdf"), useDingbats = F,height=6, width = 8)
    # p1 <- ggplot(input_counts_data_no_zeros_min_dist) + 
    #     geom_histogram(aes(x = .data[[sqrt.var_cell_dist_col.frm]], y = after_stat(density)), bins = 50, fill = "turquoise3") +
    #     geom_line(data = guass.bwnrd0.dens.df, aes(x = x, y = y), linetype = 1, linewidth = 0.5, alpha = 0.5) +
    #     # geom_point(alpha = 0.05, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE) +
    #     # scale_color_manual(values = col_list) +
    #     # scale_fill_manual(values = col_list) +
    #     geom_vline(xintercept=guass.bwnrd0.dens_95upper, linetype=3, color="pink2", linewidth=1) + 
    #     # geom_hline(yintercept=invweibull.mge.adl.fit_0.975_upper, linetype=3, color="pink2", linewidth=1) +
    #     theme_classic() +
    #     theme(axis.line.x = element_line(color="black", linewidth = 0.5),
    #           axis.line.y = element_line(color="black", linewidth = 0.5),
    #           axis.title = element_text(size=12),
    #           axis.ticks = element_line(color = "black"),
    #           panel.grid.major = element_blank(),
    #           panel.grid.minor = element_blank(),
    #           panel.background = element_blank(),
    #           panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
    #           aspect.ratio=1,
    #           plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1)) + #color = "black", size = 12),
    #     labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
    #           y = paste0("Density"),
    #           title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (",density_name,").")) +
    #     theme(plot.title = element_textbox_simple(hjust = 2, vjust=0)) +
    #     force_panelsizes(rows = unit(4, "in"),
    #                      cols = unit(4, "in"))
    # suppressWarnings(print(p1))
    # dev.off()
    # 
    # # implementing loop to check all
    # bw_name_vec <- c('bw.nrd0', 'bw.nrd', 'bw.SJ_ste', 'bw.SJ_dpi', 'bw.ucv', 'bw.bcv')
    # bw_vec <- c(bwnrd0, bwnrd, bwSJ_ste, bwSJ_dpi, bwucv, bwbcv)
    # kernel_vec <- c("gaussian", "rectangular", "triangular", "epanechnikov", "biweight", "cosine", "optcosine")
    # dense.dist.df <- NULL
    # vline.df <- NULL
    # for (i in 1:length(bw_name_vec)) {
    #     bw_name <- bw_name_vec[i]
    #     bw_val <- bw_vec[i]
    #     print(paste0(bw_name ,": ", as.character(bw_val)))
    #     for (kernel_func in kernel_vec) {
    #         dens_name <- paste0(kernel_func,".",bw_name,".",format(round(bw_val, 5), nsmall = 5))
    #         print(dens_name)
    #         dense.dist <- density(x = input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm],
    #                               bw = bw_val,
    #                               kernel = kernel_func,
    #                               n = 1024)
    #         print(quantile(dense.dist, p = 0.975))
    #         #   97.5% 
    #         # 10.9521
    #         dense.dist_95upper <- unname(quantile(dense.dist, p = 0.975))
    #         if (kernel_vec[1] == dens_name & bw_name == bw_name_vec[1]) {
    #             dense.dist.df <- data.frame(x = dense.dist$x,
    #                                         y = dense.dist$y,
    #                                         density_name = rep(dens_name, length(dense.dist$x)),
    #                                         upper95 = rep(dense.dist_95upper, length(dense.dist$x)),
    #                                         bw = rep(bw_val, length(dense.dist$x)))
    #             bw_name_kernel <- paste0(bw_name,'.', format(round(bw_val, 5), nsmall = 5), ".", kernel_func)
    #             vline.df <- data.frame(density_name = rep(bw_name_kernel, length(dens_name)),
    #                                    upper95 = rep(dense.dist_95upper, length(dense.dist_95upper)))
    #         } else {
    #             dense.dist.df.next <- data.frame(x = dense.dist$x,
    #                                              y = dense.dist$y,
    #                                              density_name = rep(dens_name, length(dense.dist$x)),
    #                                              upper95 = rep(dense.dist_95upper, length(dense.dist$x)),
    #                                              bw = rep(bw_val, length(dense.dist$x)))
    #             bw_name_kernel <- paste0(bw_name, '.', format(round(bw_val, 5), nsmall = 5), ".", kernel_func)
    #             vline.df.next <- data.frame(density_name = rep(bw_name_kernel, length(dens_name)),
    #                                    upper95 = rep(dense.dist_95upper, length(dense.dist_95upper)))
    #             dense.dist.df <- rbind(dense.dist.df, dense.dist.df.next)
    #             vline.df <- rbind(vline.df, vline.df.next)
    #         }
    #         # dense.dist.df <- data.frame(x = dense.dist$x,
    #         #                             y = dense.dist$y,
    #         #                             density_name = rep(density_name, length(dense.dist$x)),
    #         #                             upper95 = rep(dense.dist_95upper, length(dense.dist$x)))
    #         pdf(paste0(out_dir, "/20260303/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram.",dens_name,".pdf"), useDingbats = F,height=6, width = 8)
    #         p1 <- ggplot(input_counts_data_no_zeros_min_dist) +
    #             geom_histogram(aes(x = .data[[sqrt.var_cell_dist_col.frm]], y = after_stat(density)), bins = 50, fill = "turquoise3") +
    #             geom_line(data = dense.dist.df, aes(x = x, y = y), linetype = 1, linewidth = 0.5, alpha = 0.7) +
    #             geom_vline(xintercept=dense.dist_95upper, linetype=3, color="pink2", linewidth=1) +
    #             theme_classic() +
    #             theme(axis.line.x = element_line(color="black", linewidth = 0.5),
    #                   axis.line.y = element_line(color="black", linewidth = 0.5),
    #                   axis.title = element_text(size=12),
    #                   axis.ticks = element_line(color = "black"),
    #                   panel.grid.major = element_blank(),
    #                   panel.grid.minor = element_blank(),
    #                   panel.background = element_blank(),
    #                   panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
    #                   aspect.ratio=1,
    #                   plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1)) + #color = "black", size = 12),
    #             labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
    #                   y = paste0("Density"),
    #                   title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (",dens_name,").")) +
    #             theme(plot.title = element_textbox_simple(hjust = 2, vjust=0)) +
    #             force_panelsizes(rows = unit(4, "in"),
    #                              cols = unit(4, "in"))
    #         suppressWarnings(print(p1))
    #         dev.off()
    #     }
    # }
    # # everything on one plot to compare
    # varibow_pal <- DiscretePalette_scCustomize(num_colors = length(unique(dense.dist.df$density_name)), palette = "varibow")
    # pdf(paste0(out_dir, "/20260303/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram.","Kernel_density_estimation",".pdf"), useDingbats = F,height=6, width = 12)
    # p1 <- ggplot(input_counts_data_no_zeros_min_dist) + 
    #     geom_histogram(aes(x = .data[[sqrt.var_cell_dist_col.frm]], y = after_stat(density)), bins = 50, fill = "turquoise3") +
    #     geom_line(data = dense.dist.df, aes(x = x, y = y, colour = density_name), linetype = 1, linewidth = 0.5, alpha = 0.7) +
    #     geom_vline(xintercept = vline.df$upper95, colour = varibow_pal, linetype=3, alpha = 0.7, linewidth=1) + 
    #     scale_colour_manual(values = varibow_pal) +
    #     theme_classic() +
    #     theme(axis.line.x = element_line(color="black", linewidth = 0.5),
    #           axis.line.y = element_line(color="black", linewidth = 0.5),
    #           axis.title = element_text(size=12),
    #           axis.ticks = element_line(color = "black"),
    #           panel.grid.major = element_blank(),
    #           panel.grid.minor = element_blank(),
    #           panel.background = element_blank(),
    #           panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
    #           aspect.ratio=1,
    #           plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1)) + #color = "black", size = 12),
    #     labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
    #           y = paste0("Density"),
    #           title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (","Kernel_density_estimation",").")) +
    #     theme(plot.title = element_textbox_simple(hjust = 2, vjust=0)) +
    #     force_panelsizes(rows = unit(4, "in"),
    #                      cols = unit(4, "in"))
    # suppressWarnings(print(p1))
    # dev.off()
    # length(bw_name_vec)                                                                                                                                                                                              
    # # [1] 6                                                                                                                                                                                                              
    # length(unique(dense.dist.df$upper95))                                                                                                                                                                            
    # # [1] 6                                                                                                                                                                                                              
    # unique(dense.dist.df$upper95)                                                                                                                                                                                    
    # # [1] 10.94277 10.94969 10.94345 10.94210 10.94602 10.94270 
    # unique(dense.dist.df$upper95)^2
    # # [1] 119.7441 119.8956 119.7591 119.7296 119.8154 119.7427
    # table(vline.df$density_name, vline.df$upper95)
    # # this shows that with the number of samples of the current distribution that are 
    # # present the n=1024 setting results in minimal to no difference between kernel selections
    # # all of the difference is driven by bandwidth. 
    # # Checking what happens if we try increasing the n setting. 
    # # I don't anticipate it being necessary to use higher n
    # dense.dist.df <- NULL
    # vline.df <- NULL
    # for (i in 1:length(bw_name_vec)) {
    #     bw_name <- bw_name_vec[i]
    #     bw_val <- bw_vec[i]
    #     print(paste0(bw_name ,": ", as.character(bw_val)))
    #     for (kernel_func in kernel_vec) {
    #         dens_name <- paste0(kernel_func,".",bw_name,".",format(round(bw_val, 5), nsmall = 5))
    #         print(dens_name)
    #         n_vec <- c(length(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])*50, 1024) 
    #         # we use larger than the number of points in the dataset so that kernel choise actually makes a difference.
    #         # default to 2048 points if small data set size.
    #         if (n_vec[1] > n_vec[2]) {
    #             density_resolution = n_vec[1]
    #         } else {
    #             density_resolution = n_vec[2]
    #         }
    #         density_resolution 
    #         dense.dist <- density(x = input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm],
    #                               bw = bw_val,
    #                               kernel = kernel_func,
    #                               n = length(input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm])*10)
    #         print(quantile(dense.dist, p = 0.975))
    #         dense.dist_95upper <- unname(quantile(dense.dist, p = 0.975))
    #         if (kernel_vec[1] == dens_name & bw_name == bw_name_vec[1]) {
    #             dense.dist.df <- data.frame(x = dense.dist$x,
    #                                         y = dense.dist$y,
    #                                         density_name = rep(dens_name, length(dense.dist$x)),
    #                                         upper95 = rep(dense.dist_95upper, length(dense.dist$x)),
    #                                         bw = rep(bw_val, length(dense.dist$x)))
    #             bw_name_kernel <- paste0(bw_name,'.', format(round(bw_val, 5), nsmall = 5), ".", kernel_func)
    #             vline.df <- data.frame(density_name = rep(bw_name_kernel, length(dens_name)),
    #                                    upper95 = rep(dense.dist_95upper, length(dense.dist_95upper)))
    #         } else {
    #             dense.dist.df.next <- data.frame(x = dense.dist$x,
    #                                              y = dense.dist$y,
    #                                              density_name = rep(dens_name, length(dense.dist$x)),
    #                                              upper95 = rep(dense.dist_95upper, length(dense.dist$x)),
    #                                              bw = rep(bw_val, length(dense.dist$x)))
    #             bw_name_kernel <- paste0(bw_name, '.', format(round(bw_val, 5), nsmall = 5), ".", kernel_func)
    #             vline.df.next <- data.frame(density_name = rep(bw_name_kernel, length(dens_name)),
    #                                         upper95 = rep(dense.dist_95upper, length(dense.dist_95upper)))
    #             dense.dist.df <- rbind(dense.dist.df, dense.dist.df.next)
    #             vline.df <- rbind(vline.df, vline.df.next)
    #         }
    #     }
    # }
    # length(unique(dense.dist.df$upper95))
    # # [1] 25
    # # okay so increasing n made a differnece.
    # density_name_by_upper95_df <- as.matrix(table(dense.dist.df$density_name, dense.dist.df$upper95))
    # 
    # # as.data.frame()
    # write.table(density_name_by_upper95_df, paste0(out_dir, "/20260303/",opt$sample, "_", var_allele, "_sqrt_distance_cell_cell_density_parameters_by_upper95_cutoff.tsv"), sep='\t', quote=F)
    # 
    # # kernel_vec <- c("gaussian", "rectangular", "triangular", "epanechnikov", "biweight", "cosine", "optcosine")
    # # there is little difference in the resulting threshold values in the above table.
    # # I don't want to use finite kernels (uniform (aka box), triangle, cosine, Epanechnikov) 
    # # because the intent is to use this to try to identify the upper bound of the 95% confidence interval.
    # # if there are fewer variant cells (say there is only a small pocket of tumor), then
    # # it is not unlikely that we could miss the actual upper bound by quite a bit.
    # # This leaves us with the following options.
    # kernel_vec <- c("gaussian", "biweight", "cosine") 
    # # the cosine kernel in R is a smoother version of the cosine kernel than that is more often used and implemented in other packages. 
    # # The optcosine function which is more broadly used has a sharp intersection with the x-axis instead of asymptotically approaching it.
    # # https://www.rdocumentation.org/packages/stats/versions/3.6.2/topics/density
    # # https://github.com/twolodzko/kernelboot/blob/master/Rplots.pdf
    # # looking at the results from the above test comparison table  on the upper95 cutoff 
    # # gaussian more often resulted in a higher upper95 cutoff than either the biweight or cosine.
    # # cosine and biweight both performed similarly when comparing across each bandwidth evaluated. 
    # # Biweight (aka Quartic https://en.wikipedia.org/wiki/Kernel_%28statistics%29) 
    # # more often resulted in slightly smaller upper95 estimates than the cosine metric.
    # # this is probably fine so I will use the biweight kernel.
    ########
    
    # Bootstrap to try to get a more consistent measure of the 95% confidence interval upper bound
    distance_data <- input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]
    if (n_bootstrap > 0) {
        neo_subsample_number <- as.numeric(opt$neo_subsample_number)
        total_variant_cells <- length(distance_data)
        if (neo_subsample_number <= 0) {
            n_neo <- total_variant_cells
        } else if (neo_subsample_number > 1) {
            n_neo <- round(neo_subsample_number)
        } else {
            n_neo <- ceiling(neo_subsample_number*total_variant_cells) # use ceiling so you don't accidentally use 0 cells.
        }
        if (n_neo < 30) { # try to use minimum of 30 cells.
            n_neo <- 30
        }
        if (total_variant_cells < n_neo) { # n_neo is greater than the total number of samples to bootstrap from then bootstrap from that.
            n_neo <- total_variant_cells
        }
        print(paste0(var_allele, " beginning distance bootstrap"))
        print(paste0("Using random sample size of ",as.character(n_neo)," cells for distance booststrap"))
        start_boot_time <- Sys.time()
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L))
        # at this point this should be the only option. In which case we need to determine the smallest mode and then remove the distribution centered around it before proceeding. This should be essentially the more robust approach.
        boot_tile_kde_df <- bootstrap_distance_parallel(brrrr=1:n_bootstrap, dist_data=distance_data)
        progressr::handlers(global = FALSE)
        plan(sequential)
        print(paste0("Duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
    }
    bw_val <- stats::bw.SJ(distance_data, method = 'ste')
    dist_density <- density(x = distance_data,
                            bw = bw_val,
                            kernel = "biweight",
                            n = 1024)
    boot_n <- length(dist_density$x)
    dist_density_threshold <- unname(density_quantile(dist_density, q_vec = 0.975, percentile_names=T))
    dense.dist.df <- data.frame(x = dist_density$x,
                                y = dist_density$y,
                                bootstrap_iter = rep((n_bootstrap+1), times=boot_n),
                                threshold = rep(dist_density_threshold, times=boot_n))
    if (n_bootstrap > 0) {
        dense.dist.df <- rbind(boot_tile_kde_df, dense.dist.df)
    }
    distance_cutoff_list <- lapply(1:(n_bootstrap+1), function(i) {
        dense.dist.df[(dense.dist.df$bootstrap_iter == i),'threshold'][1]
    })
    dist_cutoff_vec <- unname(unlist(distance_cutoff_list))
    vline.df <- data.frame(bootstrap_iter = c(1:(n_bootstrap + 1)),
                           threshold = dist_cutoff_vec)
    kde_boot_dist_thresholdci <- median(vline.df$threshold)
    print(paste0(var_allele, " summary of upper bound of the 95% confidence interval of the kernel density estimate used for distance thresholding (using median):"))
    print(summary(vline.df$threshold))
    print(paste0('Empirical upper bound of the 95% confidence interval of the kernel density estimate for thresholding by the square root of the distance to nearest variant positive cell:'))
    print(dist_density_threshold)
    print(paste0('Threshold used for the square root of the distance to nearest variant positive cell:'))
    print(kde_boot_dist_thresholdci)
    if (!(opt$no_plots)) {
        if (distance_type == 'variant') {
            title_str <- paste0("Distribution of non-zero distance between just cancer cells with ",var_allele," probes")
        } else {
            title_str <- paste0("Distribution of minimum, non-zero distance between each cancer cell and the nearest cancer cell with a ",var_allele," probe")
        }
        caption = paste0('Green = KDE from all boostrap iterations<br>Orange = upper bound of 95% confidence interval of bootstrap KDE (n iterations: ',n_bootstrap,')<br>Pink dash = Median of upper bound of 95% confidence interval of bootstrap KDE (',median(vline.df$threshold),'= sqr(distance) threshold)<br>Blue = histogram of empirical square root of distance')
        pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram.","KDE_boostrap",n_bootstrap,".pdf"), useDingbats = F,height=6, width = 12)
        p1 <- ggplot(input_counts_data_no_zeros_min_dist) + 
            # use color blind friendly palette for collaborators
            geom_histogram(aes(x = .data[[sqrt.var_cell_dist_col.frm]], y = after_stat(density)), bins = 50, fill = "#56B4E9") + 
            force_panelsizes(rows = unit(4, "in"),
                             cols = unit(4, "in")) + # need to force the panel size prior to rasterization.
            rasterize(geom_line(data = dense.dist.df, aes(x = x, y = y, group=bootstrap_iter), colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.3, stat="identity", position = "identity",, show.legend = F), dpi=600) + 
            rasterize(geom_vline(xintercept = vline.df$threshold, colour = '#E69F00', linetype=1, alpha = 0.5, linewidth=1, stat="identity", position = "identity"), dpi=600) +
            geom_vline(xintercept = kde_boot_dist_thresholdci, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
            labs(x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                 y = paste0("Density"),
                 caption = caption,
                 title = title_str) +
            theme_classic() +
            theme(axis.text.x = element_text(color = "black"),
                  axis.text.y = element_text(color = "black"),
                  axis.line.x = element_line(color="black", linewidth = 0.5),
                  axis.line.y = element_line(color="black", linewidth = 0.5),
                  axis.title = element_text(colour="black", size=12),
                  axis.ticks = element_line(color="black"),
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.background = element_blank(),
                  panel.border = element_rect(colour="black", fill=NA, linewidth=2),
                  aspect.ratio=1,
                  legend.position="none",
                  # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                  plot.title = element_textbox_simple(colour="black", hjust=2, vjust=0),
                  plot.caption = element_textbox(color="black", size=6))
        suppressWarnings(print(p1))
        dev.off()
        # Show the user if the 95% confidence interval upper bound is normally distributed (it wasn't in testing).
        # at large sample sizes the mean is about normally distributed.
        if (fit_plot) {
            gaussian.mle.boot.threshold.fit <- fitdist(data = vline.df$threshold, 
                                                       distr = "norm",
                                                       method = "mle")
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram_break50.KDE_boot_threshold_gaussian_fit.pdf"), useDingbats = F,height=6, width = 8)
            print(plot(gaussian.mle.boot.threshold.fit, breaks = 50))
            dev.off()
        }
    }
    # while this is often roughly normally distributed sometimes it is sometimes slightly skewed see Q-Q plot from above gaussian.mle.boot.threshold.fit
    # I am going to use the median threshold value as the cutoff then since that is slighly more robust to skewing.
    # this also makes it easier because if I was using the mean then I would have to convert everything from sqrt(distance) to distance before calculating.
    # re-assign barcodes based on the distance
    # because this uses the input_counts data which is pre-filtered it will only give the distance label to cells that are involved downstream.
    kde_boot_dist_95cut_barcodes <- input_counts_data_no_zeros[input_counts_data_no_zeros[, sqrt.var_cell_dist_thresh_col.frm] < kde_boot_dist_thresholdci, "barcode"]
    ci_cutoff_kde_boot_dist_call <- paste0(freq_95cutoff_col, "_dist_eval_table_kde_boot")
    input_counts_data_no_zeros[, ci_cutoff_kde_boot_dist_call] <- input_counts_data_no_zeros[, freq_95cutoff_col]
    row_mask <- input_counts_data_no_zeros$barcode %in% kde_boot_dist_95cut_barcodes
    input_counts_data_no_zeros[row_mask, ci_cutoff_kde_boot_dist_call] <- paste0(input_counts_data_no_zeros[row_mask, ci_cutoff_kde_boot_dist_call],"_close_kde_boot_dist")
    row_mask <- obj$barcode %in% kde_boot_dist_95cut_barcodes
    obj@meta.data[, ci_cutoff_kde_boot_dist_call] <- obj@meta.data[, freq_95cutoff_col]
    obj@meta.data[row_mask, ci_cutoff_kde_boot_dist_call] <- paste0(obj@meta.data[row_mask, ci_cutoff_kde_boot_dist_call], "_close_kde_boot_dist")
    # reduce to binary (mutant, non-mutant label) - makes clone variant connection easier.
    meta.data_cols <- colnames(obj@meta.data)
    meta_col <- meta.data_cols[grepl(paste0(g_var_allele,"_mut_call_by_tile_freq"), meta.data_cols) & grepl("_dist_eval_table_kde_boot", meta.data_cols)]
    row_mask <- grepl(paste0("Mutant_",var_allele,"_close_kde_boot_dist"), obj@meta.data[,meta_col])
    variant_call_col <- paste0(g_var_allele, '_call')
    obj@meta.data[, variant_call_col] <- "Non-mutant"
    mutant_label <- paste0(var_allele, "_mutant")
    obj@meta.data[row_mask, variant_call_col] <- mutant_label
    
    # update object metadata with just the distance without pulling barcodes from the input_counts_data_no_zeros table.
    dist_95cutoff_col <- paste0(g_var_allele,"_mut_call_by_distance")
    obj@meta.data[, dist_95cutoff_col] <- "Normal"
    obj@meta.data[obj_cancer_cell_mask, dist_95cutoff_col] <- paste0(g_var_allele,"_far_kde_boot_dist")
    close_var_probe_cell_mask <- (obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm] <= kde_boot_dist_thresholdci) & (obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm] >= 0) & (!(is.na(obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm])))
    obj@meta.data[( distance_mask), dist_95cutoff_col] <- paste0(g_var_allele,"_close_kde_boot_dist")
    # update object metadata to inlcude both frequency and 
    freq_dist_cutoff_call <- paste0(freq_95cutoff_col, "_dist_kde")
    obj@meta.data[, freq_dist_cutoff_call] <- obj@meta.data[, freq_95cutoff_col]
    barcodes_close <- obj@meta.data[(obj_cancer_cell_mask & close_var_probe_cell_mask), "barcode"]
    close_mask <- (obj@meta.data[,'barcode'] %in% barcodes_close)
    obj@meta.data[close_mask, freq_dist_cutoff_call] <- paste0(obj@meta.data[close_mask, freq_95cutoff_col], '_close_sqrt_dist')
    far_var_probe_cell_mask <- (obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm] > kde_boot_dist_thresholdci) & (!(is.na(obj@meta.data[, sqrt.var_cell_dist_thresh_col.frm])))
    barcodes_far <- obj@meta.data[(obj_cancer_cell_mask & far_var_probe_cell_mask), "barcode"]
    far_mask <- (obj@meta.data[,'barcode'] %in% barcodes_far)
    obj@meta.data[far_mask, freq_dist_cutoff_call] <- paste0(obj@meta.data[far_mask, freq_95cutoff_col], '_far_sqrt_dist')
    
    # now that we have the cells labeled in a significantly mutated region we can expand them outwards based on the distance threshold.
    # this region expansion can be considered to be cells that are the next most likely cells to be variant region cells based on proximity.
    print("Calculating cells close to the unfiltered variant region(s).")
    
    # cell_coords <- as.data.frame(obj@images$fov.with.snvs@boundaries$centroids@coords)
    # cell_coords$barcode <- obj@images$fov.with.snvs@boundaries$centroids@cells
    # rownames(cell_coords) <- cell_coords$barcode
    # only look at the cancer cells (include zeros for now)
    cancer_cell_coords <- cell_coords[obj_cancer_cell_mask, ]
    cancer_cell_coords$barcode <- NULL
    cancer_cell_coords_copy <- cancer_cell_coords
    
    var_region_barcodes <- obj@meta.data[ (obj@meta.data[, variant_call_col] == mutant_label), "barcode"]
    var_cell_coords <- cancer_cell_coords_copy[rownames(cancer_cell_coords_copy) %in% var_region_barcodes, ]
    var_barcodes_vec <- rownames(var_cell_coords)
    # lapply over cancer cells return and the min distance. do this one cancer cell at a time instead of a cancer_cell x cancer_cell matrix distance (for sections with lots of cancer cells a matrix of floats takes too much memory)
    # This takes longer but it is more memory efficient because the var_cell_coords will always be a subset of the cancer cells.
    if (ncores > 1) {
        plan(multisession, workers=ncores)
    } else {
        plan(sequential)
    }
    progressr::handlers(global = TRUE)
    progressr::handlers(handler_txtprogressbar(style = 3L))
    min_dist_x_y <- min_distance_parallel_globals(1:nrow(cancer_cell_coords_copy))
    # min_dist_x_y <- min_distance_parallel(brrrr=1:nrow(cancer_cell_coords_copy), b_vec = var_barcodes_vec, cc_df_copy = cancer_cell_coords_copy, vcc_df = var_cell_coords)
    progressr::handlers(global = FALSE)
    plan(sequential)
    
    rownames(min_dist_x_y) <- min_dist_x_y$cell_coord_barcode
    min_dist_x_y$cell_coord_barcode <- NULL
    colnames(min_dist_x_y) <- paste0("nearest_", var_allele, "___", colnames(min_dist_x_y),'_region')
    cancer_cell_coords <- cbind(cancer_cell_coords, min_dist_x_y)
    print(paste0("Minimum distance from cancer cell to ",var_allele," mutant region summary"))
    reg_dist_col <- paste0("nearest_", var_allele, "___distance_region")
    print(summary(cancer_cell_coords[cancer_cell_coords[, reg_dist_col] > 0, reg_dist_col]))
    # only add the distance column here to save on memory and storage.
    tmp_df <- data.frame('tmp_col' = cancer_cell_coords[, reg_dist_col],
                         row.names = rownames(cancer_cell_coords))
    reg_dist_col <- paste0("min_distance_to_", var_allele,"_mutant_region_call")
    colnames(tmp_df) <- reg_dist_col
    obj <- Seurat::AddMetaData(object = obj, metadata = tmp_df)
    
    var_mut_reg_ext_col <- paste0(g_var_allele,"_mut_call_region_extension")
    obj@meta.data[, var_mut_reg_ext_col] <- obj@meta.data[, variant_call_col]
    close_var_region_mask <- (obj@meta.data[, reg_dist_col] <= (kde_boot_dist_thresholdci)^2) & (obj@meta.data[, variant_call_col] != mutant_label) & (!(is.na(obj@meta.data[, reg_dist_col])))
    barcodes_close <- obj@meta.data[(obj_cancer_cell_mask & close_var_region_mask), "barcode"]
    close_mask <- (obj@meta.data[,'barcode'] %in% barcodes_close)
    proximal_cell_label <- paste0("close_to_",var_allele, "_mutant")
    obj@meta.data[close_mask, var_mut_reg_ext_col] <- proximal_cell_label
    obj@meta.data[obj_normal_cell_mask, var_mut_reg_ext_col] <- "Normal"

    # Plot for the human
    if (!(opt$no_plots)) {
        sc_col_df <- data.frame(color=c(hue_pal()(5)[1:4], 'grey40'),
                                      value=c(paste0('Mutant_',var_allele,'_close_sqrt_dist'), paste0('Mutant_',var_allele,'_far_sqrt_dist'), paste0('Non-mutant_',var_allele,'_close_sqrt_dist'),paste0('Non-mutant_',var_allele,'_far_sqrt_dist'),'Normal'))
        names_sc_col_list <- unique(obj@meta.data[, freq_dist_cutoff_call])
        sc_col_list <- lapply(names_sc_col_list, function(x) {
            sc_col_df$color[sc_col_df$value == x]
        })
        sc_col_list <- unlist(sc_col_list)
        names(sc_col_list) <- names_sc_col_list
        
        close_mut_region_col_list <- c(hue_pal()(3), "grey40")
        names_close_mut_region_col_list <- c(paste0(var_allele,'_mutant'), paste0('close_to_',var_allele,'_mutant'), 'Non-mutant', 'Normal')
        names(close_mut_region_col_list) <- names_close_mut_region_col_list
        close_mut_region_col_df <- data.frame(color=unname(close_mut_region_col_list),
                                              value=names_close_mut_region_col_list)
        sc_close_mut_region_col_list <- c()
        uni_var_mut_reg_ext_col <- unique(obj@meta.data[, var_mut_reg_ext_col]) # preserves the metadata order to ensure that colors are always assigned to the same value as close_mut_region_col_list
        for (val in uni_var_mut_reg_ext_col) {
            sc_close_mut_region_col_list <- c(sc_close_mut_region_col_list, close_mut_region_col_df$color[close_mut_region_col_df$value == val])
        } 
        names(sc_close_mut_region_col_list) <- uni_var_mut_reg_ext_col
        obj@meta.data[, var_mut_reg_ext_col] <- factor(obj@meta.data[, var_mut_reg_ext_col], levels=names_close_mut_region_col_list)
        
        eval_col_list <- c(hue_pal()(5)[1:4], "grey40")  # as of right now there are 5 possible values here.
        names_ci_cutoff_kde_boot_dist_call <- c(paste0('Mutant_',var_allele,'_close_kde_boot_dist'), paste0('Mutant_',var_allele), paste0('Non-mutant_',var_allele,'_close_kde_boot_dist'), paste0('Non-mutant_',var_allele), 'Normal')
        names(eval_col_list) <- names_ci_cutoff_kde_boot_dist_call
        input_counts_data_no_zeros[, ci_cutoff_kde_boot_dist_call] <- factor(input_counts_data_no_zeros[, ci_cutoff_kde_boot_dist_call], levels=names_ci_cutoff_kde_boot_dist_call)
        eval_col_df <- data.frame(color=unname(eval_col_list),
                                  value=names_ci_cutoff_kde_boot_dist_call)
        sc_eval_col_list <- c()
        uni_ci_cutoff_kde_boot_dist_call <- unique(obj@meta.data[, ci_cutoff_kde_boot_dist_call]) # preserves the metadata order to ensure that colors are always assigned to the same value as close_mut_region_col_list
        for (val in uni_ci_cutoff_kde_boot_dist_call) {
            sc_eval_col_list <- c(sc_eval_col_list, eval_col_df$color[eval_col_df$value == val])
        } 
        names(sc_eval_col_list) <- uni_ci_cutoff_kde_boot_dist_call
        obj@meta.data[, ci_cutoff_kde_boot_dist_call] <- factor(obj@meta.data[, ci_cutoff_kde_boot_dist_call], levels=names_ci_cutoff_kde_boot_dist_call)
        
        binary_col_list <- hue_pal()(length(unique(obj@meta.data[, variant_call_col])))[2] # I like blue
        binary_col_list <- c(binary_col_list, 'grey40')
        names(binary_col_list) <- c(mutant_label, "Non-mutant")
        pdf(paste0(out_dir,"/", trial_dir, "/", opt$sample,"_",var_allele,"_mutant_tile_sqrt_dist_tail_kde_boot_call.pdf"), useDingbats = F, height = 7, width = 8)
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=var_mut_reg_ext_col, border.color = NA, axes = TRUE, 
                                                      cols = sc_close_mut_region_col_list) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=1200)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=variant_call_col, border.color = NA, axes = TRUE, 
                                                      cols = binary_col_list) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=1200))) 
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=ci_cutoff_kde_boot_dist_call, border.color = NA, axes = TRUE, 
                                                      cols = sc_eval_col_list) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=1200)))
        suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=freq_dist_cutoff_call, border.color = NA, axes = TRUE, 
                                                      cols = sc_col_list) + 
                                             theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                             coord_fixed(ratio=1), layers="Polygon", dpi=1200)))
        dev.off()
        caption = paste0('Pink line = cancer cell mutant tile freqeuncy threshold (',frequency_cutoff,')<br>
                          Blue line = square root of distance from each neoplastic cell to nearest variant positive neoplastic cell threshold (',kde_boot_dist_thresholdci,')')
        pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_tile_sqrt_dist_thresh_kde_boot_scatter.pdf"), useDingbats = F,height=6, width = 12)
        p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], 
                                                     y = .data[[var_cell_mutant_col.frm]], 
                                                     colour=.data[[ci_cutoff_kde_boot_dist_call]], 
                                                     fill=.data[[ci_cutoff_kde_boot_dist_call]])) +
            force_panelsizes(rows = unit(4, "in"),
                             cols = unit(4, "in")) +
            rasterize(geom_point(alpha = 0.05, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=600) +
            scale_color_manual(values = eval_col_list) +
            scale_fill_manual(values = eval_col_list) +
            geom_vline(xintercept=kde_boot_dist_thresholdci, linetype=3, color="turquoise3", linewidth=1) + 
            geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
            labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                  y = paste0(gsub("_"," ",var_cell_mutant_col)),
                  title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (bootstrap KDE 95CI thresholds).")) +
            theme_classic() +
            theme(axis.text.x = element_text(color = "black"),
                  axis.text.y = element_text(color = "black"),
                  axis.line.x = element_line(color="black", linewidth = 0.5),
                  axis.line.y = element_line(color="black", linewidth = 0.5),
                  axis.title = element_text(color = "black",size=12),
                  axis.ticks = element_line(color = "black"),
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.background = element_blank(),
                  panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                  aspect.ratio=1,
                  # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                  plot.title = element_textbox_simple(color = "black", hjust = 2, vjust=0),
                  plot.caption = element_textbox(color="black", size=6))
        suppressWarnings(print(p1))
        dev.off()
        if (distance_type == 'variant') {
            caption = paste0('Pink line = cancer cell mutant tile freqeuncy threshold (',frequency_cutoff,')<br>
                          Blue line = square root of minimal distance between variant positive neoplastic cells threshold (',kde_boot_dist_thresholdci,')')
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_mutant_tile_sqrt_dist_kde_boot_scatter.pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_col.frm]], 
                                                         y = .data[[var_cell_mutant_col.frm]])) + #, 
                                                         # colour=.data[[ci_cutoff_kde_boot_dist_call]], # don't include the colors and fill because the distance we are labeling by (sqrt.var_cell_dist_thresh_col.frm is different from sqrt.var_cell_dist_col.frm
                                                         # fill=.data[[ci_cutoff_kde_boot_dist_call]])) +
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.05, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=300) +
                scale_color_manual(values = eval_col_list) +
                scale_fill_manual(values = eval_col_list) +
                geom_vline(xintercept=kde_boot_dist_thresholdci, linetype=3, color="turquoise3", linewidth=1) + 
                geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
                labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (bootstrap KDE 95CI thresholds).")) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(colour = "black",size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(colour = "black", hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            # suppressWarnings(print(rasterize(p1, layers="Point", dpi = 600))) # need to do this one at the end because we set a manual color scale after creating the layer.
            suppressWarnings(print(p1))
            dev.off()
        }
    }
    threshold_df <- data.frame(thresholds = c(frequency_cutoff, kde_boot_dist_thresholdci),
                               row.names = c("tile_count_threshold_inclusive","sqrt_distance_95ci_upperbound_threshold_inclusive"))
    ######
    # V23 testing
    ######
    print(paste0('Filtering variant regions based on the specified minumum number of variant probes required: ', min_var_probe))
    var_sr_name <- paste0(g_var_allele, '_subregions')
    print(paste0("Identifying ", var_sr_name))
    sqrt_dist_between_var_pos_cells_col <- paste0('sqrt.min_distance_to_', g_var_allele,"_thresholding")
    mutant_call_mask <- grepl('_mutant', obj@meta.data[, paste0(g_var_allele, "_call")]) # only look at mutant cells for filtering.
    distance_mask <- (obj@meta.data[, sqrt_dist_between_var_pos_cells_col] > 0) # distance between cells.
    variant_positive_mask <- (!(is.na(obj@meta.data[, sqrt_dist_between_var_pos_cells_col]))) # exclude NA values. From what I can recall and re-going through everything shouldn't be any but this is a safety measure since I'm implementing this part after not working on this for a few months while I worked on other things.
    min_dist_between_var_pos_cell_in_regions_vec <- (obj@meta.data[(mutant_call_mask & variant_positive_mask & distance_mask), sqrt_dist_between_var_pos_cells_col])^2
    max_of_min_dist_between_var_pos_cell_in_regions_vec <- max(min_dist_between_var_pos_cell_in_regions_vec) # the max observed distance between variant positive cells
    mean_of_min_dist_between_var_pos_cell_in_regions_vec <- mean(min_dist_between_var_pos_cell_in_regions_vec)
    print("Possible region distance thresholds for region subdivision prior to filtration: 'max', 'threshold', 'mean', 'flexible'")
    print(paste0("'threshold': ", kde_boot_dist_thresholdci^2))
    print(paste0("'max': ", max_of_min_dist_between_var_pos_cell_in_regions_vec))
    print(paste0("'mean': ", mean_of_min_dist_between_var_pos_cell_in_regions_vec))
    print(paste0("'flexible': ", min(c(max_of_min_dist_between_var_pos_cell_in_regions_vec, kde_boot_dist_thresholdci^2))))
    
    # I considered using an approach similar to the nyquist rate (1/2 the minimum distance between observed variant positive cells) here but for high frequency variants that would not work.
    # For high sensitivity probes where most cells will have a variant probe it is highly likely that the minimum is just two cells next to each other.
    # If the tumor cells are more dense in some regions and less dense in other regions then it is entirely possible that for high sensitivity variant probes the nyquist distance/rate would result in many small regions which doesn't help us.
    # Additionally:
    # If the tumor cells are more dense in some regions and less dense in other regions then it is entirely possible that for high sensitivity variant probes the distances would only call the denser tumor regions.
    # This is already a problem and is why I have already tried implementing a region dilation/extension above.
    # If I were going to implement something like a nyquist rate approach for filtering then I would need to rescale it based on the local tumor density across the section.
    # I already think it would be better to compare the proportion in the cancer in the tile to only similar tumor density regions and sparser when calculating tile significance. 
    # I think I may then be able to attempt a scaled nyquist approach after I implement the cancer tile density vs similarly dense cancer tile approach during the stage 1 tiling script.
    # That said a scaled nyquist approach may not be the best because if the tumor density were to in theory be below or near the density of background variant probe binding then this could give a lot of false positives. 
    # I would need to run simulations and thoroughly benchmark such an approach first.
    # What I decided to do:
    # I think it would work best to take the maximum observed distance between cells in the mutant regions from variant positive cells.
    # What I am trying to capture is the maximum distance a variant positive cell is expected to be from the edge of each region based on the initial region calls.
    # Because each region represents where the variant positive cancer cells should be this distance effectively represents the farthest away we would expect to observe a mutant cancer cell from another mutant cancer cell.
    # Thus if there is a mutant regions that contains a small number of probes (say 1 - yes this can happen and was observed during testing), but that cell is further than this maximum distance from any other cell with a variant probe on the section then we can filter out/exclude that small region as a low-quality outlier region.
    # These low quality regions can occur when a gene is expressed more highly in a certain part of the slide and just inherently results in more variant positive probes there that more often result in mutant region miscalls when larger tile sizes expand to cover too large of an area.
    if (reg_dist_filt_method == "threshold") {
        filt_dist_thresh = kde_boot_dist_thresholdci^2
    } else if (reg_dist_filt_method == "max") {
        filt_dist_thresh = max_of_min_dist_between_var_pos_cell_in_regions_vec
    } else if (reg_dist_filt_method == "mean") {
        filt_dist_thresh = mean_of_min_dist_between_var_pos_cell_in_regions_vec
    } else if (reg_dist_filt_method == 'flexible') {
        filt_dist_thresh = min(c(max_of_min_dist_between_var_pos_cell_in_regions_vec, kde_boot_dist_thresholdci^2)) # most of the time this will select kde_boot_dist_thresholdci. The exception is low sensitivity or low expression vairants.
    }
    print(paste0('region distance threshold used for region subdivision prior to filtration: ', as.character(filt_dist_thresh)))
    cell_coords_sr <- cell_coords
    cell_coords_sr$source_barcode <- cell_coords_sr$barcode
    rownames(cell_coords_sr) <- cell_coords_sr$barcode
    cell_coords_sr$barcode <- NULL
    cell_coords_sr <- cell_coords_sr[order(cell_coords_sr$source_barcode, decreasing=FALSE),]
    cell_coords_sr$cell_i <- as.character(c(1:nrow(cell_coords_sr)))
    source_region_barcodes <- obj$barcode[mutant_call_mask]
    region_cell_coords <- cell_coords_sr[cell_coords_sr$source_barcode %in% source_region_barcodes, c('x','y','source_barcode','cell_i')]
    region_cell_coords_copy <- region_cell_coords[, c('x','y','source_barcode','cell_i')]
    region_cells_i <- region_cell_coords$cell_i
    print(paste0('Calculating radial neighbors for region:', g_var_allele))
    if (ncores > 1) {
        plan(multisession, workers=ncores)
    } else {
        plan(sequential)
    }
    progressr::handlers(global = TRUE)
    progressr::handlers(handler_txtprogressbar(style = 3L))
    # cell_neighbor_list <- get_radial_neighbors_parallel(1:nrow(region_cell_coords_copy), dist = filt_dist_thresh, rcc_df_copy = region_cell_coords_copy) 
    # define the global variables that the following function relies on 
    rcc_df_copy <- region_cell_coords_copy
    dist <- filt_dist_thresh
    cell_neighbor_list <- get_radial_neighbors_parallel_globals(brrrr=1:nrow(region_cell_coords_copy))
    progressr::handlers(global = FALSE)
    plan(sequential)
    # test <- cell_neighbor_list
    # test_c_list <- list()
    # tmp_vec <- lapply(1:length(test), function(j){
    #     test_c_list <<- c(test_c_list, test[[j]])
    #     # names(test_c_list) <<- c(names(test_c_list), names(test[[j]]))
    #     # [names(test[[j]])] <- test[[j]][[1]]
    #     j
    # })
    # rm(tmp_vec)
    names(cell_neighbor_list) <- as.character(region_cells_i) # this needs to be a character vector or list will include a ton of named entries with the element value being NULL which fucks up the next parts.
    # num_incorrect_matches = 0
    # for (val in names(cell_neighbor_list)) {
    #     if (any(!(cell_neighbor_list[[val]] == test_c_list[[val]]))) {
    #         num_incorrect_matches = num_incorrect_matches + 1
    #     }
    # }
    # print(num_incorrect_matches)
    # [1] 0 # When this returns 0, it means that the order of the results is correctly preserved.
    num_cells <- length(cell_neighbor_list)
    region_cell_coords[, var_sr_name] <- NA
    region_tracker <- 1
    update_interval <- round(num_cells*5/100)
    print('Initial shared neighbors identification progress:')
    for (i in 1:num_cells) {
        if (i %% update_interval == 0) {
            print(paste0(as.character(round(100*(i/num_cells))), '%'))
        }
        cell_index <- region_cells_i[i]
        neigbor_cells <- as.character(cell_neighbor_list[[cell_index]])
        old_neighbor_region_vector <- region_cell_coords[region_cell_coords$cell_i %in% neigbor_cells, var_sr_name]
        old_cell_i_region <- region_cell_coords[region_cell_coords$cell_i %in% cell_index, var_sr_name]
        neighbor_na_mask <- is.na(old_neighbor_region_vector)
        neighbor_na_check <- all(neighbor_na_mask)
        cell_i_na_check <- is.na(old_cell_i_region)
        if (neighbor_na_check & cell_i_na_check) {
            region_cell_coords[region_cell_coords$cell_i %in% c(cell_index, neigbor_cells), var_sr_name] <- region_tracker
            region_tracker <- region_tracker + 1
        } else {
            min_region <- min(c(old_neighbor_region_vector[(!(neighbor_na_mask))], old_cell_i_region[(!(cell_i_na_check))]))
            region_cell_coords[region_cell_coords$cell_i %in% c(cell_index, neigbor_cells), var_sr_name] <- min_region
        }
    }
    # the above loop can and will result in numbers that skip values. 
    # to make it easier to understand just reset the subregion numbers here.
    print("Initial region assignment summary:")
    print(table(region_cell_coords[, var_sr_name]))
    # save.image(file=paste0(out_dir, "/", opt$sample, '_SMITE_region_calling_',var_allele,'.RData'))
    # checking and re-assigning regions is faster if regions are numbered by size with the largest being the first and the smallest being the last.
    n_vsr_regions <- length(unique(region_cell_coords[, var_sr_name]))
    vsr_freq_df <- as.data.frame(table(region_cell_coords[, var_sr_name])) # colnames are 1 = 'vsr_number' and 2 = 'frequency'
    vsr_freq_df[, 1] <- as.numeric(as.character(vsr_freq_df[, 1])) # make sure it is not a factor. as of R 4.2.3 table() results in factor in column 1
    vsr_freq_df[, 2] <- as.numeric(as.character(vsr_freq_df[, 2])) # make sure it is not a factor 
    vsr_freq_df <- vsr_freq_df[order(vsr_freq_df[, 2], decreasing=TRUE), ]
    rownames(vsr_freq_df) <- 1:n_vsr_regions
    vsr_n_index <- region_cell_coords[, var_sr_name] # index based on this copy of the var_sr_name column instead of the column itself or some groups can be re-combined 
    for (i in 1:n_vsr_regions) {
        sr_name <- vsr_freq_df[i, 1]
        region_cell_coords[vsr_n_index == sr_name, var_sr_name] <- i
    }
    print("Initial region assignment summary renumber:")
    print(table(region_cell_coords[, var_sr_name]))
    # this initial first pass does not guarantee that everything is correct as cells that follow after each other in the region_cells_i can be scattered across different parts of the section
    # to address this we do multiple passes of the above in a while loop and continue until no more cells get updated. 
    # This typically takes 2-3 additional passes. The initial few correct missed regions and the last one checks that no further updates can be made.
    overlapping_count = 1
    check_iteration = 1
    var_sr_check <- paste0(var_sr_name, '_check')
    changed_cells <- region_cell_coords[, 'cell_i']
    start_overlap <- Sys.time()
    while (overlapping_count > 0) { 
        print(paste0('overlapping region check iteration: ', as.character(check_iteration)))
        check_iteration <- check_iteration + 1
        overlapping_count <- 0
        region_cell_coords[, var_sr_check] <- region_cell_coords[, var_sr_name]
        for (i in 1:length(changed_cells)) {
            if (i %% update_interval == 0) {
                print(paste0(as.character(round(100*(i/num_cells))), '%'))
            }
            cell_index <- changed_cells[i]
            # cell_index <- region_cells_i[changed_cell]
            neigbor_cells <- as.character(cell_neighbor_list[[cell_index]])
            c_i_neighbor_mask <- region_cell_coords$cell_i %in% c(cell_index, neigbor_cells)
            regions_check <- region_cell_coords[c_i_neighbor_mask, var_sr_check]
            if (length(unique(regions_check)) > 1) {
                c_sr_mask <- region_cell_coords[, var_sr_check] %in% regions_check # this will result in fewer iterations
                region_cell_coords[(c_i_neighbor_mask | c_sr_mask), var_sr_check] <- min(regions_check)
                overlapping_count <- overlapping_count + 1
            }
        }
        # record the cell that changed.
        changed_mask <- region_cell_coords[, var_sr_name] != region_cell_coords[, var_sr_check]
        # checking and re-assigning regions is faster if regions are numbered by size with the largest being the first and the smallest being the last.
        # re-assign region numbers based on region size
        n_vsr_regions <- length(unique(region_cell_coords[, var_sr_check]))
        vsr_freq_df <- as.data.frame(table(region_cell_coords[, var_sr_check])) # colnames are 1 = 'sr_number' and 2 = 'frequency'
        vsr_freq_df[, 1] <- as.numeric(as.character(vsr_freq_df[, 1])) # make sure it is not a factor. as of R 4.2.3 table() results in factor in column 1
        vsr_freq_df[, 2] <- as.numeric(as.character(vsr_freq_df[, 2])) # make sure it is not a factor 
        vsr_freq_df <- vsr_freq_df[order(vsr_freq_df[, 2], decreasing=TRUE), ]
        rownames(vsr_freq_df) <- 1:n_vsr_regions
        vsr_n_index <- region_cell_coords[, var_sr_check] # index based on this copy of the var_sr_name column instead of the column itself or some groups can be re-combined 
        for (i in 1:n_vsr_regions) {
            sr_name <- vsr_freq_df[i, 1]
            region_cell_coords[region_cell_coords[, var_sr_check] == sr_name, var_sr_check] <- i
        }
        # now record changed cells and update var_sr_name for next iteration
        # changed_cells <- region_cell_coords[(changed_mask & (region_cell_coords[,var_sr_name] != 1)), 'cell_i'] # I'm not 100% certain that this would be faster since it adds additional loops if subregions are trading back and forth for largest subregion.
        changed_cells <- region_cell_coords[(changed_mask), 'cell_i']
        region_cell_coords[, var_sr_name] <- region_cell_coords[, var_sr_check]
        
        print(paste0('corrected cells from overlapping regions: ', as.character(sum(changed_mask))))
        print("current iteration region summary:")
        print(table(region_cell_coords[, var_sr_name]))
    }
    print(paste0("Overlap Duration: ", format(Sys.time()-start_overlap, format = "%Y%m%d%H%M%S")))
    # the above loop can and will result in numbers that skip values. 
    # to make it easier to understand just reset the subregion numbers here.
    n_vsr_regions <- length(unique(region_cell_coords[, var_sr_name]))
    vsr_freq_df <- as.data.frame(table(region_cell_coords[, var_sr_name])) # colnames are 1 = 'vsr_number' and 2 = 'frequency'
    vsr_freq_df[, 1] <- as.numeric(as.character(vsr_freq_df[, 1])) # make sure it is not a factor. as of R 4.2.3 table() results in factor in column 1
    vsr_freq_df[, 2] <- as.numeric(as.character(vsr_freq_df[, 2])) # make sure it is not a factor 
    vsr_freq_df <- vsr_freq_df[order(vsr_freq_df[, 2], decreasing=TRUE), ]
    rownames(vsr_freq_df) <- 1:n_vsr_regions
    vsr_n_index <- region_cell_coords[, var_sr_name] # index based on this copy of the var_sr_name column instead of the column itself or some groups can be re-combined 
    for (i in 1:n_vsr_regions) {
        sr_name <- vsr_freq_df[i, 1]
        region_cell_coords[region_cell_coords[, var_sr_name] == sr_name, var_sr_name] <- i
    }
    # initialize variant subregion list entry
    if (var_allele == variant_alleles[1]) {
        var_subregion_list <- setNames(list(c()), g_var_allele)
    } else {
        var_subregion_list[[g_var_allele]] <- c(1)
    }
    # enter identified subregions:
    var_subregion_list[[g_var_allele]] <- c(1:n_vsr_regions)
    print(paste0(g_var_allele, " final subregion assignment summary:"))
    print(table(region_cell_coords[, var_sr_name]))
    # add to the object metadata for plotting.
    tmp_df <- region_cell_coords[, c('source_barcode', var_sr_name)]
    tmp_df$source_barcode <- NULL
    obj@meta.data <- update_nonfactor_categorical_meta.data(metadata=obj@meta.data, update_df=tmp_df, col.name=var_sr_name)
    # I want to see which part of the scatterplot is contributed by the larger regions.
    input_counts_data_no_zeros <- update_nonfactor_categorical_meta.data(input_counts_data_no_zeros, update_df=tmp_df, col.name=var_sr_name)
    input_counts_data_no_zeros[, var_sr_name] <- as.character(input_counts_data_no_zeros[, var_sr_name]) #needs to be a character for categorical plotting
    obj@meta.data[, var_sr_name] <- as.character(obj@meta.data[, var_sr_name])
    obj@meta.data[obj_normal_cell_mask, var_sr_name] <- 'Normal'
    obj@meta.data[obj_cancer_cell_mask & is.na(obj@meta.data[, var_sr_name]), var_sr_name] <- 'Non-mutant'
    if (!(opt$no_plots)) {
        print(paste0('Plotting sub regions: ', var_sr_name))
        var_sr_colors <- c(scales::hue_pal()(n_vsr_regions),'grey40','grey10')
        var_sr_color_df <- data.frame(region = c(as.character(1:n_vsr_regions), 'Non-mutant', 'Normal'),
                                      color = var_sr_colors)
        unique_labels <- sort(unique(as.character(obj@meta.data[, var_sr_name])))
        input_counts_data_no_zeros[, var_sr_name] <- factor(input_counts_data_no_zeros[, var_sr_name], levels = as.character(unique_labels))
        region_plot_cols <- c()
        for (val in unique_labels) {
            region_plot_cols <- c(region_plot_cols, var_sr_color_df$color[var_sr_color_df$region == val])
        }
        names(region_plot_cols) <- unique_labels
        pdf(paste0(out_dir,"/", trial_dir, "/", opt$sample,"_",var_allele,"_prefiltered_subregions.pdf"), useDingbats = F, height = 5, width = 8)
        p1 <- rasterize(ImageDimPlot(obj, fov = query_fov, group.by=var_sr_name, cols = region_plot_cols, border.color = NA, axes = TRUE) + 
                        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                        coord_fixed(ratio=1), layers="Polygon", dpi=1200)
        suppressWarnings(print(p1))
        caption = paste0('Pink line = cancer cell mutant tile freqeuncy threshold (',frequency_cutoff,')<br>
                          Blue line = square root of minimal distance between variant positive neoplastic cells threshold (',kde_boot_dist_thresholdci,')<br>
                          Distance (',reg_dist_filt_method,') used for subregion separation prior to filtration: ',filt_dist_thresh)
        p2 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], 
                                                     y = .data[[var_cell_mutant_col.frm]], 
                                                     colour=.data[[var_sr_name]], 
                                                     fill=.data[[var_sr_name]])) +
            force_panelsizes(rows = unit(4, "in"),
                             cols = unit(4, "in")) +
            rasterize(geom_point(alpha = 0.2, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=600) +
            scale_color_manual(values = region_plot_cols) +
            scale_fill_manual(values = region_plot_cols) +
            geom_vline(xintercept=kde_boot_dist_thresholdci, linetype=3, color="turquoise3", linewidth=1) + 
            geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
            labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                  y = paste0(gsub("_"," ",var_cell_mutant_col)),
                  title = paste0("Distribution cancer cells presence in mutant ",var_allele," tiles by distance to closest variant cell (bootstrap KDE 95CI thresholds)."),
                  caption = caption) +
            theme_classic() +
            theme(axis.text.x = element_text(color = "black"),
                  axis.text.y = element_text(color = "black"),
                  axis.line.x = element_line(color="black", linewidth = 0.5),
                  axis.line.y = element_line(color="black", linewidth = 0.5),
                  axis.title = element_text(color = "black",size=12),
                  axis.ticks = element_line(color = "black"),
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.background = element_blank(),
                  panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                  aspect.ratio=1,
                  # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                  plot.title = element_textbox_simple(color = "black", hjust = 2, vjust=0),
                  plot.caption = element_textbox(color="black", size=6))
        suppressWarnings(print(p2))
        dev.off()
        p1 <- NULL
        p2 <- NULL
    }
    input_counts_data_no_zeros[, var_sr_name] <- as.character(input_counts_data_no_zeros[, var_sr_name])
    var_assay_count_meta_col <- paste0(var_allele, "_", assay, "_count")
    var_cell_mask <- obj@meta.data[, var_assay_count_meta_col] > 0
    large_mutant_regions <- c() # this will be vector of mutant regions with probe counts greater than the min number of probes. 
    # vsr_ids <- unique(obj@meta.data[, var_sr_name])
    # identify the large regions.
    for (reg_id in as.character(var_subregion_list[[g_var_allele]])) {
        barcodes_in_vsr <- obj@meta.data[obj@meta.data[, var_sr_name] == reg_id, 'barcode']
        num_var_in_vsr <- max(c(0, sum((var_cell_mask & (obj@meta.data$barcode %in% barcodes_in_vsr)))))
        print(paste0(var_allele," positive cancer cells in variant sub region ", reg_id,": "))
        print(num_var_in_vsr)
        if (num_var_in_vsr >= min_var_probe) {
            large_mutant_regions <- c(large_mutant_regions, reg_id)
        }
    }
    # initialize the filtered_call column with appropriate values in case there are no regions that remain in the large_mutant_region column.
    gvar_filtered_call <- paste0(g_var_allele, '_filtered_call')
    fvsr_non_mutant_label <- paste0('Non-mutant_', var_allele)
    fvsr_mutant_label <- paste0('Mutant_', var_allele)
    obj@meta.data[obj_normal_cell_mask, gvar_filtered_call] <- 'Normal'
    obj@meta.data[obj_cancer_cell_mask, gvar_filtered_call] <- fvsr_non_mutant_label
    # check that there are large regions that pass the min_var_probe threshold before filtering and re-evaluating.
    if (length(large_mutant_regions) > 0) {
        fvsr_start_mask <- input_counts_data_no_zeros[, var_sr_name] %in% large_mutant_regions # filtered variant sub region mask
        non_zero_distance_mask <- (input_counts_data_no_zeros[, sqrt.var_cell_dist_col.frm] > 0)
        input_counts_data_no_zeros_min_dist <- input_counts_data_no_zeros[ (non_zero_distance_mask & fvsr_start_mask), ] # this also handles the -1 "distance" value introduced if opt$distance_threshold=='variant' is True.
        distance_data <- input_counts_data_no_zeros_min_dist[, sqrt.var_cell_dist_col.frm]
        if (n_bootstrap > 0) {
            neo_subsample_number <- as.numeric(opt$neo_subsample_number)
            total_variant_cells <- length(distance_data)
            if (neo_subsample_number <= 0) {
                n_neo <- total_variant_cells
            } else if (neo_subsample_number > 1) {
                n_neo <- round(neo_subsample_number)
            } else {
                n_neo <- ceiling(neo_subsample_number*total_variant_cells) # use ceiling so you don't accidentally use 0 cells.
            }
            if (n_neo < 30) { # try to use minimum of 30 cells.
                n_neo <- 30
            }
            if (total_variant_cells < n_neo) { # n_neo is greater than the total number of samples to bootstrap from then bootstrap from that.
                n_neo <- total_variant_cells
            }
            print(paste0(var_allele, " beginning distance bootstrap"))
            print(paste0("Using random sample size of ",as.character(n_neo)," cells for distance booststrap"))
            start_boot_time <- Sys.time()
            if (ncores > 1) {
                plan(multisession, workers=ncores)
            } else {
                plan(sequential)
            }
            progressr::handlers(global = TRUE)
            progressr::handlers(handler_txtprogressbar(style = 3L))
            # at this point this should be the only option. In which case we need to determine the smallest mode and then remove the distribution centered around it before proceeding. This should be essentially the more robust approach.
            boot_tile_kde_df <- bootstrap_distance_parallel(brrrr=1:n_bootstrap, dist_data=distance_data)
            progressr::handlers(global = FALSE)
            plan(sequential)
            print(paste0("Duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
        }
        bw_val <- stats::bw.SJ(distance_data, method = 'ste')
        dist_density <- density(x = distance_data,
                                bw = bw_val,
                                kernel = "biweight",
                                n = 1024)
        boot_n <- length(dist_density$x)
        dist_density_threshold <- unname(density_quantile(dist_density, q_vec = 0.975, percentile_names=T))
        dense.dist.df <- data.frame(x = dist_density$x,
                                    y = dist_density$y,
                                    bootstrap_iter = rep((n_bootstrap+1), times=boot_n),
                                    threshold = rep(dist_density_threshold, times=boot_n))
        if (n_bootstrap > 0) {
            dense.dist.df <- rbind(boot_tile_kde_df, dense.dist.df)
        }
        # get the cutoff from each bootstrap iteration. Done by boolean (logical) mask of first occurence of each iteration
        dup_mask <- (!(duplicated(dense.dist.df$bootstrap_iter)))
        fvsr_dist_cutoff_vec <- dense.dist.df$threshold[dup_mask]
        fvsr_dist_thresh <- median(fvsr_dist_cutoff_vec)
        fvsr_vline.df <- data.frame(bootstrap_iter = c(1:(n_bootstrap + 1)),
                                    threshold = fvsr_dist_cutoff_vec)
        if (!(opt$no_plots)) {
            title_str <- paste0("Distribution of non-zero distance between just cancer cells with ",var_allele," probes")
            caption = paste0('Green = KDE from all boostrap iterations<br>Orange = 95th percentile of bootstrap KDE (n iterations: ',n_bootstrap,')<br>Pink dash = Median of 95th percentile cutoffs across bootstraped KDE (',fvsr_dist_thresh,'= sqr(distance) threshold)<br>Blue = histogram of empirical square root of distance')
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_cell_cell_sqrt_dist_histogram_large_sub_regions.","KDE_boostrap",n_bootstrap,".pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(data.frame(sqrt_distance = distance_data,
                                    row.names=c(1:(length(distance_data))))) + 
                # use color blind friendly palette for collaborators
                geom_histogram(aes(x = .data[['sqrt_distance']], y = after_stat(density)), bins = 50, fill = "#56B4E9") + 
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) + # need to force the panel size prior to rasterization.
                rasterize(geom_line(data = dense.dist.df, aes(x = x, y = y, group=bootstrap_iter), colour = "#009E73", linetype = 1, linewidth = 0.5, alpha = 0.3, stat="identity", position = "identity",, show.legend = F), dpi=600) + 
                rasterize(geom_vline(xintercept = fvsr_vline.df$threshold, colour = '#E69F00', linetype=1, alpha = 0.02, linewidth=1), dpi=600) +
                geom_vline(xintercept = fvsr_dist_thresh, colour = '#CC79A7', linetype=3, alpha = 1, linewidth=1) +
                labs(x = paste0(paste0("sqrt(distance) to ",var_allele," positive cell (large_region_only)")),
                     y = paste0("Density"),
                     caption = caption,
                     title = title_str) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(colour="black", size=12),
                      axis.ticks = element_line(color="black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour="black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      legend.position="none",
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(colour="black", hjust=2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p1))
            dev.off()
        }
        # not sure if I want to do this part or just skip to applying the distance threshold as a dilation of the current regions. Will test and compare. V23 will be a re-application of the dist thresh followed by dilation. V24 will skip it and go straight to dilation.
        # re-apply the distance threshold for calling mutant regions based on the cells retained in the filtered mutant regions.
        mut_tile_fre_mask <- (input_counts_data_no_zeros[, var_cell_mutant_col.frm] >= frequency_cutoff)
        fvsr_dist_mask <- (input_counts_data_no_zeros[, sqrt.var_cell_dist_thresh_col.frm] <= fvsr_dist_thresh)
        fvsr_mask <- mut_tile_fre_mask & fvsr_start_mask & fvsr_dist_mask
        
        input_counts_data_no_zeros[, gvar_filtered_call] <- fvsr_non_mutant_label
        input_counts_data_no_zeros[fvsr_mask, gvar_filtered_call] <- fvsr_mutant_label
        
        gvar_filtered_call_scatterplot <- paste0(gvar_filtered_call, '_scatter')
        close_to_fvsr_non_mutant_label <- paste0(fvsr_non_mutant_label, '_close')
        close_to_fvsr_mutant_label <- paste0(fvsr_mutant_label, '_close')
        far_fvsr_non_mutant_label <- paste0(fvsr_non_mutant_label, '_far')
        far_fvsr_mutant_label <- paste0(fvsr_mutant_label, '_far')
        close_to_fvsr_non_mutant_label_fail_sr <- paste0(close_to_fvsr_non_mutant_label, '_fail_small_region_filter')
        far_fvsr_non_mutant_label_pass_sr <- paste0(far_fvsr_non_mutant_label, '_pass_small_region_filter')
        far_fvsr_non_mutant_label_fail_sr <- paste0(far_fvsr_non_mutant_label, '_fail_small_region_filter')
        input_counts_data_no_zeros[, gvar_filtered_call_scatterplot] <- 'NA' # there should be no "NA" values after I am done but I'm including it here as a character instead of NaN type R equivalent so that if there are they are plotted and I can go back and trace where I made a mistake.
        input_counts_data_no_zeros[fvsr_mask, gvar_filtered_call_scatterplot] <- close_to_fvsr_mutant_label
        input_counts_data_no_zeros[(mut_tile_fre_mask & (!(fvsr_start_mask)) & fvsr_dist_mask), gvar_filtered_call_scatterplot] <- paste0(close_to_fvsr_non_mutant_label, '_fail_small_region_filter')
        input_counts_data_no_zeros[((!(mut_tile_fre_mask)) & fvsr_dist_mask), gvar_filtered_call_scatterplot] <- close_to_fvsr_non_mutant_label # handles 2 cases: (!(fvsr_start_mask)) and (fvsr_start_mask)
        input_counts_data_no_zeros[(mut_tile_fre_mask & fvsr_start_mask & (!(fvsr_dist_mask))), gvar_filtered_call_scatterplot] <- paste0(far_fvsr_non_mutant_label, '_pass_small_region_filter')
        input_counts_data_no_zeros[(mut_tile_fre_mask & (!(fvsr_start_mask)) & (!(fvsr_dist_mask))), gvar_filtered_call_scatterplot] <- paste0(far_fvsr_non_mutant_label, '_fail_small_region_filter')
        input_counts_data_no_zeros[((!(mut_tile_fre_mask)) & (!(fvsr_dist_mask))), gvar_filtered_call_scatterplot] <- far_fvsr_non_mutant_label # handles 2 cases: (!(fvsr_start_mask)) and (fvsr_start_mask)
        
        fvsr_barcodes <- input_counts_data_no_zeros[fvsr_mask, "barcode"]
        obj@meta.data[obj@meta.data[,'barcode'] %in% fvsr_barcodes, gvar_filtered_call] <-  fvsr_mutant_label
        
        obj@meta.data[, gvar_filtered_call_scatterplot] <- 'Normal'
        obj@meta.data[obj_cancer_cell_mask, gvar_filtered_call_scatterplot] <- fvsr_non_mutant_label
        
        gvar_filtered_call_scatterplot_labels <- unique(input_counts_data_no_zeros[, gvar_filtered_call_scatterplot])
        for (lab_ in gvar_filtered_call_scatterplot_labels) {
            lab_barcodes <- input_counts_data_no_zeros[input_counts_data_no_zeros[, gvar_filtered_call_scatterplot] == lab_, 'barcode']
            obj@meta.data[obj@meta.data[, 'barcode'] %in% lab_barcodes, gvar_filtered_call_scatterplot] <- lab_
        }
        
        # re-calculate the dilation distance.
        print("Calculating filtered variant region(s) dilation.")
        cell_coords_fvsr <- cell_coords
        cell_coords_fvsr$barcode <- NULL
        cell_coords_fvsr <- cell_coords_fvsr[order(rownames(cell_coords_fvsr), decreasing=FALSE),]
        cell_coords_fvsr_copy <- cell_coords_fvsr
        var_cell_coords <- cell_coords_fvsr_copy[rownames(cell_coords_fvsr_copy) %in% fvsr_barcodes, ] # re-use variable "var_cell_coords" here so that we can re-use the same parallel distance function. I'm sure there is probably a better way to handle this but I don't know what it is right now.
        var_barcodes_vec <- rownames(var_cell_coords)
        
        # lapply over cancer cells return and the min distance. do this one cancer cell at a time instead of a cancer_cell x cancer_cell matrix distance (for sections with lots of cancer cells a matrix of floats takes too much memory)
        # This takes longer but it is more memory efficient because the var_cell_coords will always be a subset of the cancer cells.
        if (ncores > 1) {
            plan(multisession, workers=ncores)
        } else {
            plan(sequential)
        }
        progressr::handlers(global = TRUE)
        progressr::handlers(handler_txtprogressbar(style = 3L))
        # set up global variables for using min_distance_parallel_globals
        cancer_cell_coords_copy <- cell_coords_fvsr_copy
        var_cell_coords <- var_cell_coords
        var_barcodes_vec <- var_barcodes_vec
        dist_to_fvsr <- min_distance_parallel_globals(1:nrow(cancer_cell_coords_copy))
        # dist_to_fvsr <- min_distance_parallel(brrrr=1:nrow(cell_coords_fvsr_copy), b_vec = var_barcodes_vec, cc_df_copy = cell_coords_fvsr_copy, vcc_df = var_cell_coords)
        progressr::handlers(global = FALSE)
        plan(sequential)
        rownames(dist_to_fvsr) <- dist_to_fvsr$cell_coord_barcode
        dist_to_fvsr$cell_coord_barcode <- NULL
        colnames(dist_to_fvsr) <- paste0("nearest_", var_allele, "___", colnames(dist_to_fvsr),'_filtered_region')
        cell_coords_fvsr <- cbind(cell_coords_fvsr, dist_to_fvsr)
        print(paste0("Minimum distance from cancer cell to ",var_allele," mutant region summary"))
        fvsr_dist_col <- paste0("nearest_", var_allele, "___distance_filtered_region")
        print(summary(cell_coords_fvsr[cell_coords_fvsr[, fvsr_dist_col] > 0, fvsr_dist_col]))
        # only add the distance column here to save on memory and storage.
        tmp_df <- data.frame('tmp_col' = cell_coords_fvsr[, fvsr_dist_col],
                             row.names = rownames(cell_coords_fvsr))
        fvsr_dist_col <- paste0("min_distance_to_", var_allele,"_mutant_filtered_region_call")
        colnames(tmp_df) <- fvsr_dist_col
        obj <- Seurat::AddMetaData(object = obj, metadata = tmp_df)
        # now label the dilated_region
        gvar_filtered_call_dilation <- paste0(gvar_filtered_call, '_dilation') # gvar_filtered_call <- paste0(g_var_allele, '_filtered_call')
        obj@meta.data[, gvar_filtered_call_dilation] <- obj@meta.data[, gvar_filtered_call]
        # fvsr_dilation_mask <- obj_cancer_cell_mask & (obj@meta.data[, fvsr_dist_col] <= (fvsr_dist_thresh)^2) & (obj@meta.data[, gvar_filtered_call] != mutant_label) & (!(is.na(obj@meta.data[, fvsr_dist_col])))
        fvsr_dilation_mask <- obj_cancer_cell_mask & (obj@meta.data[, fvsr_dist_col] <= (fvsr_dist_thresh)^2) & (obj@meta.data[, gvar_filtered_call] != fvsr_mutant_label) & (!(is.na(obj@meta.data[, fvsr_dist_col])))
        fvsr_dilation_barcodes <- obj@meta.data[fvsr_dilation_mask, "barcode"]
        fvsr_dilation_label <- paste0("close_to_",fvsr_mutant_label)
        obj@meta.data[fvsr_dilation_mask, gvar_filtered_call_dilation] <- fvsr_dilation_label
        obj@meta.data[obj_normal_cell_mask, gvar_filtered_call_dilation] <- "Normal" # make sure you didn't overwrite any normal cell labels by accident.
        # transfer the dilated region labels back to input_counts_data_no_zeros for scatter plotting. This will probably look messy since the dilation only relied upon values plotted in the scatterplot.
        gvar_filtered_call_dilation_labels <- unique(obj@meta.data[, gvar_filtered_call_dilation])
        input_counts_data_no_zeros[, gvar_filtered_call_dilation] <- 'NA'
        for (lab_ in gvar_filtered_call_dilation_labels) {
            label_mask <- obj@meta.data[, gvar_filtered_call_dilation] == lab_
            lab_barcodes <- obj@meta.data[label_mask, 'barcode']
            input_counts_data_no_zeros[(input_counts_data_no_zeros[, 'barcode'] %in% lab_barcodes), gvar_filtered_call_dilation] <- lab_
        }
        # Plot for the plot god
        if (!(opt$no_plots)) {
            # colors for gvar_filtered_call <- paste0(g_var_allele, '_filtered_call') 
            # present in object (to plot). 
            # present in icdnz (input_counts_data_no_zeros)
            # c(fvsr_mutant_label fvsr_non_mutant_label, 'Normal') 
            # blue, light grey, dark grey
            filt_call_col_names <- c(fvsr_mutant_label, fvsr_non_mutant_label, 'Normal')
            filt_call_col_vec <- c(hue_pal()(2)[2], "grey50", "grey20")
            filt_call_color_df <- data.frame(color = filt_call_col_vec,
                                           value = filt_call_col_names) # I like blue.
            input_counts_data_no_zeros[, gvar_filtered_call] <- factor(input_counts_data_no_zeros[, gvar_filtered_call], levels=filt_call_col_names)
            names(filt_call_col_vec) <- filt_call_col_names
            uni_filt_call_val <- unique(obj@meta.data[, gvar_filtered_call])
            sc_filt_call_col_vec <- c()
            for (val_ in uni_filt_call_val) {
                sc_filt_call_col_vec <- c(sc_filt_call_col_vec, filt_call_color_df$color[filt_call_color_df$value == val_])
            }
            names(sc_filt_call_col_vec) <- uni_filt_call_val
            # colors for gvar_filtered_call_dilation <- paste0(gvar_filtered_call, '_dilation') 
            # present in object (to plot). 
            # absent in icdnz
            # c(fvsr_mutant_label, fvsr_non_mutant_label, fvsr_dilation_label, 'Normal') 
            # red, blue, green, grey
            filt_call_dilat_colors <- c(hue_pal()(3), "grey50")
            filt_call_dilat_names <- c(fvsr_mutant_label, fvsr_non_mutant_label, fvsr_dilation_label, 'Normal') 
            filt_call_dilat_color_df <- data.frame(color = filt_call_dilat_colors,
                                                   value = filt_call_dilat_names)
            input_counts_data_no_zeros[, gvar_filtered_call_dilation] <- factor(input_counts_data_no_zeros[, gvar_filtered_call_dilation], levels=filt_call_dilat_names)
            names(filt_call_dilat_colors) <- filt_call_dilat_names
            uni_filt_call_val <- unique(obj@meta.data[, gvar_filtered_call_dilation])
            sc_filt_call_dilat_vec <- c()
            for (val_ in uni_filt_call_val) {
                sc_filt_call_dilat_vec <- c(sc_filt_call_dilat_vec, filt_call_dilat_color_df$color[filt_call_dilat_color_df$value == val_])
            }
            names(sc_filt_call_dilat_vec) <- uni_filt_call_val
            # gvar_filtered_call_scatterplot <- paste0(gvar_filtered_call, 'scatter') 
            # present in obj and icdnz 
            # c(close_to_fvsr_mutant_label, paste0(close_to_fvsr_non_mutant_label, '_fail_small_region_filter'), close_to_fvsr_non_mutant_label, paste0(far_fvsr_non_mutant_label, '_pass_small_region_filter'), paste0(far_fvsr_non_mutant_label, '_fail_small_region_filter'), far_fvsr_non_mutant_label, fvsr_non_mutant_label, 'Normal')
            filt_call_scatter_names <- c(close_to_fvsr_mutant_label, paste0(close_to_fvsr_non_mutant_label, '_fail_small_region_filter'), close_to_fvsr_non_mutant_label, paste0(far_fvsr_non_mutant_label, '_pass_small_region_filter'), paste0(far_fvsr_non_mutant_label, '_fail_small_region_filter'), far_fvsr_non_mutant_label, fvsr_non_mutant_label, 'Normal')
            filt_call_scatter_col_vec <- c(hue_pal()(length(filt_call_scatter_names)-2), "grey50", "grey20")
            filt_call_scatter_color_df <- data.frame(color = filt_call_scatter_col_vec,
                                             value = filt_call_scatter_names)
            input_counts_data_no_zeros[, gvar_filtered_call_scatterplot] <- factor(input_counts_data_no_zeros[, gvar_filtered_call_scatterplot], levels=filt_call_scatter_names)
            uni_filt_call_scatter_icdnz <- unique(input_counts_data_no_zeros[, gvar_filtered_call_scatterplot])
            uni_filt_call_scatter_names <- c()
            uni_filt_call_scatter_colors <- c()
            for (val_ in filt_call_scatter_names) {
                if (val_ %in% uni_filt_call_scatter_icdnz) {
                    uni_filt_call_scatter_names <- c(uni_filt_call_scatter_names, val_)
                    uni_filt_call_scatter_colors <- c(uni_filt_call_scatter_colors, filt_call_scatter_color_df$color[filt_call_scatter_color_df$value == val_])
                }
            }
            names(uni_filt_call_scatter_colors) <- uni_filt_call_scatter_names
            
            uni_filt_call_scatter_val <- unique(obj@meta.data[, gvar_filtered_call_scatterplot])
            sc_filt_call_scatter_vec <- c()
            for (val_ in uni_filt_call_scatter_val) {
                sc_filt_call_scatter_vec <- c(sc_filt_call_scatter_vec, filt_call_scatter_color_df$color[filt_call_scatter_color_df$value == val_])
            }
            names(sc_filt_call_scatter_vec) <- uni_filt_call_scatter_val
            
            pdf(paste0(out_dir,"/", trial_dir, "/", opt$sample,"_",var_allele,"_filtered_SMITE_region_spatial.pdf"), useDingbats = F, height = 7, width = 8)
            suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=gvar_filtered_call, border.color = NA, axes = TRUE, 
                                                          cols = sc_filt_call_col_vec) + 
                                                 theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                                 coord_fixed(ratio=1), layers="Polygon", dpi=1200)))
            suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=gvar_filtered_call_dilation, border.color = NA, axes = TRUE, 
                                                          cols = sc_filt_call_dilat_vec) + 
                                                 theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                                 coord_fixed(ratio=1), layers="Polygon", dpi=1200))) 
            suppressWarnings(print(rasterize(ImageDimPlot(obj, fov = query_fov, group.by=gvar_filtered_call_scatterplot, border.color = NA, axes = TRUE, 
                                                          cols = sc_filt_call_scatter_vec) + 
                                                 theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
                                                 coord_fixed(ratio=1), layers="Polygon", dpi=1200)))
            dev.off()
            
            caption = paste0('Pink line = cancer cell mutant tile freqeuncy threshold (',frequency_cutoff,')<br>
                          Blue line = square root of distance from each neoplastic cell to nearest variant positive neoplastic cell threshold (',fvsr_dist_thresh,')')
            pdf(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_", var_allele, "_filtered_SMITE_region_scatter.pdf"), useDingbats = F,height=6, width = 12)
            p1 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], 
                                                         y = .data[[var_cell_mutant_col.frm]], 
                                                         colour=.data[[gvar_filtered_call]], 
                                                         fill=.data[[gvar_filtered_call]])) +
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.2, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=600) +
                scale_color_manual(values = filt_call_col_vec) +
                scale_fill_manual(values = filt_call_col_vec) +
                geom_vline(xintercept=fvsr_dist_thresh, linetype=3, color="turquoise3", linewidth=1) + 
                geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
                labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      caption = caption,
                      title = paste0(gsub("_"," ",gvar_filtered_call))) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color = "black",size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color = "black", hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p1))
            p2 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], 
                                                         y = .data[[var_cell_mutant_col.frm]], 
                                                         colour=.data[[gvar_filtered_call_dilation]], 
                                                         fill=.data[[gvar_filtered_call_dilation]])) +
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.2, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=600) +
                scale_color_manual(values = filt_call_dilat_colors) +
                scale_fill_manual(values = filt_call_dilat_colors) +
                geom_vline(xintercept=fvsr_dist_thresh, linetype=3, color="turquoise3", linewidth=1) + 
                geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
                labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      caption = caption,
                      title = paste0(gsub("_"," ",gvar_filtered_call_dilation))) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color = "black",size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color = "black", hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p2))
            p3 <- ggplot(input_counts_data_no_zeros, aes(x = .data[[sqrt.var_cell_dist_thresh_col.frm]], 
                                                         y = .data[[var_cell_mutant_col.frm]], 
                                                         colour=.data[[gvar_filtered_call_scatterplot]], 
                                                         fill=.data[[gvar_filtered_call_scatterplot]])) +
                force_panelsizes(rows = unit(4, "in"),
                                 cols = unit(4, "in")) +
                rasterize(geom_point(alpha = 0.2, stat="identity", position="identity", na.rm = FALSE, show.legend = TRUE), dpi=600) +
                scale_color_manual(values = uni_filt_call_scatter_colors) +
                scale_fill_manual(values = uni_filt_call_scatter_colors) +
                geom_vline(xintercept=fvsr_dist_thresh, linetype=3, color="turquoise3", linewidth=1) + 
                geom_hline(yintercept=frequency_cutoff, linetype=3, color="pink2", linewidth=1) +
                labs( x = paste0("sqrt(",gsub("_"," ",var_cell_dist_col)," positive cell)"),
                      y = paste0(gsub("_"," ",var_cell_mutant_col)),
                      caption = caption,
                      title = paste0(gsub("_"," ",gvar_filtered_call_scatterplot))) +
                theme_classic() +
                theme(axis.text.x = element_text(color = "black"),
                      axis.text.y = element_text(color = "black"),
                      axis.line.x = element_line(color="black", linewidth = 0.5),
                      axis.line.y = element_line(color="black", linewidth = 0.5),
                      axis.title = element_text(color = "black",size=12),
                      axis.ticks = element_line(color = "black"),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.background = element_blank(),
                      panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                      aspect.ratio=1,
                      # plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                      plot.title = element_textbox_simple(color = "black", hjust = 2, vjust=0),
                      plot.caption = element_textbox(color="black", size=6))
            suppressWarnings(print(p3))
            dev.off()
        }
        filt_threshold_df <- data.frame(thresholds = c(frequency_cutoff, fvsr_dist_thresh),
                                        row.names = c("filtered_call_tile_count_threshold_inclusive", "filtered_call_sqrt_distance_95ci_upperbound_threshold_inclusive"))
    } # don't need an else because we initialized the values above.
    print(paste0("Writing metrics and bootstrap result table for ", var_allele))
    print(paste0("If you want to try different thresholds than the ones automatically determined then apply them to the following columns in the ",opt$sample, '_',var_allele,"_variant_call_metrics.tsv file:"))
    print(paste0("tile_count_95_percent_tile_inclusive : ", var_cell_mutant_col.frm))
    print(paste0("sqrt_distance_95ci_upperbound_threshold_inclusive : ", sqrt.var_cell_dist_thresh_col.frm))
    print('Unfiltered region call thresholds used:')
    print(threshold_df)
    if (length(large_mutant_regions) > 0) {
        print('Filtered call threholds used:')
        print(filt_threshold_df)
    }
    write.table(input_counts_data_no_zeros, paste0(out_dir, "/", trial_dir, "/", opt$sample, '_',var_allele,"_variant_call_metrics.tsv"), sep='\t',quote=F)
    write.table(dense.dist.df, paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_distance_bootstrap_95ci_upperbound.tsv"), sep='\t',quote=F)
    write.table(threshold_df, paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_initial_call_thresholds.tsv"), sep = '\t',quote=F)
    write.table(filt_threshold_df, paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_filtered_call_thresholds.tsv"), sep = '\t',quote=F)
    if (file.exists(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_call_metrics.tsv.gz"))) {
        file.remove(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_call_metrics.tsv.gz")) # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
    }
    if (file.exists(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_distance_bootstrap_95ci_upperbound.tsv.gz"))) {
        file.remove(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_distance_bootstrap_95ci_upperbound.tsv.gz")) # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
    }
    if(suppressWarnings(require('R.utils', quietly = TRUE))) {
        suppressWarnings(R.utils::gzip(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_call_metrics.tsv")))
        suppressWarnings(R.utils::gzip(paste0(out_dir, "/", trial_dir, "/", opt$sample, '_', var_allele, "_variant_distance_bootstrap_95ci_upperbound.tsv")))
    }
}
out_meta_path <- paste0(out_dir, "/", opt$sample, "_meta.data_",trial_dir,"_variant_cell_calls.tsv")
# old_meta_path <- paste0(out_dir, "/HT260C1-Th1K1L1U1_meta.data_20260920195626_variant_cell_calls.tsv.gz")
write.table(obj@meta.data, out_meta_path, sep="\t", quote = F)
out_meta_gz_path <- paste0(out_meta_path,".gz")
print("Variant call meta data written")
if (file.exists(out_meta_gz_path)) {
    file.remove(out_meta_gz_path) # if this is a repeat run then remove the gzip file if it already exists otherwise we will get an error.
}
print("Compressing variant call meta data")
suppressWarnings(R.utils::gzip(out_meta_path))


print("Variant call thresholding finished.")
print(Sys.time())

# It would probably be more robust to treat each of the above metrics we worked to calculate 
# with as a value and then cluster our dataset on them in high dimensional space to where each 
# variant site has two dimensions associated with it (the ones I'm using for thresholding above).
# However, I want to see if I can simplify it down to bootstrapping instead where I randomly 
# assign cancer cells labels of mutant or not based on the proportion we just determined.
# I can then ask how often from that bootstrapped data the same variants co-occured in a given population.
# Then I can look at what we actually measured to determine if each of the two variants are from the same clone.
# I don't think this approach will scale well but it is faster for me to implement and then validate since I already know how to do it.
# loading prior run for testing purposes:
# print("Loading variant call metadata")
# trial_dir <- "20260316204411"
# meta.data <- read.table(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_meta.data_variant_cell_calls.tsv.gz"), sep="\t", header=T)
# trial_dir <- "20260316204411"
# meta.data <- read.table(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_TPD52L1-p-A21---ALT-T_meta.data_variant_cell_calls.tsv.gz"), sep="\t", header=T)
# obj@meta.data <- meta.data

# un-comment if you are testing new features or tweaking stuff so that you can re-start from a checkpoint if necessary:
# save.image(file=paste0(out_dir, "/", opt$sample, '_SMITE_session.RData'))

# I don't have enough data to properly test the following code but it worked on the sample that I was able to run it on.
# If anyone wants to better test this I recommend simulating data.
# You could assign groups of cells as "mutant" for a "variant" by circling randomly sampling barcodes from a crop fov 
# other methods to try (PCA clustering of variant frequency) to bin into groups of clones.
bootstrap_cooccurence_parallel <- function(brrrr, n_resample, v1_p, v2_p) { 
    # function go brrrr 
    # bootstrap_cooccurence_parallel(brrrr = c(1:n_bootstrap), n_resample=n_neo, v1_p=var1_prop, v2_p=var2_prop)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    v1_v2_co_df.list <- future_lapply(brrrr, future.seed = TRUE, n_resample=n_resample, v1_p=v1_p, v2_p=v2_p,  FUN = function(i, n_resample=n_resample, v1_p=v1_p, v2_p=v2_p) {
        # from all cell barcodes generate a random sample of barcodes equal to the total number of cells in the sample or 50,000 cells (use the minimum of the two)
        v1_sample <- base::sample(x=c(F,T), size = n_resample, replace=TRUE, prob = c((1-v1_p), v1_p)) # F/0 = non-variant cell, T/1 = variant cell
        v2_sample <- base::sample(x=c(F,T), size = n_resample, replace=TRUE, prob = c((1-v2_p), v2_p)) # F/0 = non-variant cell, T/1 = variant cell
        i_v1_v2_co_df <- data.frame(v1_iou_v2_sim = c(sum(v1_sample & v2_sample)/sum(v1_sample | v2_sample)),
                                    v1_given_v2_sim = c(sum(v1_sample[v2_sample])/sum(v2_sample)),
                                    v2_given_v1_sim = c(sum(v2_sample[v1_sample])/sum(v1_sample)),
                                    bootstrap_iter = c(i))
        p()
        i_v1_v2_co_df
    })
    print("recombining outputs")
    v1_v2_co_df <- do.call(rbind, v1_v2_co_df.list)
    return(v1_v2_co_df)
}

bootstrap_clone_parallel <- function(brrrr, n_resample, c1_p, c2_p) { 
    # function go brrrr 
    # bootstrap_clone_parallel(brrrr=c(1:n_bootstrap), n_resample=n_neo, c1_p=c1_prop, c2_p=c2_prop)
    p <- progressr::progressor(along = brrrr)
    set.seed(seed)
    c1_c2_co_df.list <- future_lapply(brrrr, future.seed = TRUE, n_resample=n_resample, c1_p=c1_p, c2_p=c2_p, FUN = function(i, n_resample=n_resample, c1_p=c1_p, c2_p=c2_p) {
        c1_sample <- base::sample(x=c(F,T), size = n_neo, replace=TRUE, prob = c((1-c1_prop), c1_prop)) # F/0 = non-variant cell, T/1 = variant cell # can also try neo_count
        c2_sample <- base::sample(x=c(F,T), size = n_neo, replace=TRUE, prob = c((1-c2_prop), c2_prop)) # F/0 = non-variant cell, T/1 = variant cell # can also try neo_count
        c1_c2_sim_df <- data.frame(clone1 = c1_sample, clone2 = c2_sample)
        c1_c2_bool <- (c1_sample * c2_sample)
        c1_c2_sim_count <- sum(c1_c2_bool)
        c1_given_c2_sim_count <- sum(c1_c2_sim_df[c1_c2_sim_df$clone2, 'clone1'])
        c2_given_c1_sim_count <- sum(c1_c2_sim_df[c1_c2_sim_df$clone1, 'clone2'])
        i_c1_c2_co_df <- data.frame(c1_and_c2_sim = c(c1_c2_sim_count/n_neo),
                                    c1_given_c2_sim = c(c1_given_c2_sim_count/sum(c2_sample)),
                                    c2_given_c1_sim = c(c2_given_c1_sim_count/sum(c1_sample)),
                                    bootstrap_iter = c(i))
        p()
        i_c1_c2_co_df
    })
    print("recombining outputs")
    c1_c2_co_df <- do.call(rbind, c1_c2_co_df.list)
    return(c1_c2_co_df)
}

n_var_alleles <- length(variant_alleles)
if (n_var_alleles > 1) {
    meta.data_cols <- colnames(obj@meta.data)
    print("Evaluating likelihood of variant call co-occurence for co-variant detection in clones.")
    # insert office "parkour" meme here but it says statistics (as though this didn't apply beforehand)
    g_var_alleles <- gsub("\\+",".", gsub("-",".", variant_alleles))
    var_mut_call_proportion_list <- setNames(list(c()), paste0('proportion_', g_var_alleles[1])) # initialize empty named list.
    neo_count <- sum(obj@meta.data[, 'tumor_cell_call'] == "Cancer_cell")
    for (g_var_allele in g_var_alleles) {
        # g_var_allele <- gsub("\\+",".", gsub("-",".", var_allele))
        # meta_col <- meta.data_cols[grepl(paste0(g_var_allele, '_filtered_call'), meta.data_cols)]
        meta_col <- paste0(g_var_allele, '_filtered_call')
        var_call_count <- sum(grepl("Mutant_", obj@meta.data[,meta_col]))
        measured_prop <- var_call_count/neo_count
        var_mut_call_proportion_list[[paste0('proportion_', g_var_allele)]] <- c(measured_prop, neo_count, var_call_count)
    }
    print(var_mut_call_proportion_list)
    g_var_alleles <- gsub("\\+",".", gsub("-",".", variant_alleles))
    v1_iou_v2_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                       ncol = n_var_alleles))
    v1_given_v2_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                         ncol = n_var_alleles))
    v2_given_v1_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                         ncol = n_var_alleles))
    v1_iou_v2_obs_freq_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                      ncol = n_var_alleles))
    v1_given_v2_obs_freq_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                        ncol = n_var_alleles))
    v2_given_v1_obs_freq_matrix <- as.data.frame(matrix(1, nrow = n_var_alleles,
                                                        ncol = n_var_alleles))
    v1_iou_v2_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_var_alleles,
                                                       ncol = n_var_alleles))
    v1_given_v2_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_var_alleles,
                                                         ncol = n_var_alleles))
    v2_given_v1_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_var_alleles,
                                                         ncol = n_var_alleles))
    colnames(v1_iou_v2_freq_call_matrix) <- g_var_alleles
    colnames(v1_given_v2_freq_call_matrix) <- g_var_alleles
    colnames(v2_given_v1_freq_call_matrix) <- g_var_alleles
    rownames(v1_iou_v2_freq_call_matrix) <- g_var_alleles
    rownames(v1_given_v2_freq_call_matrix) <- g_var_alleles
    rownames(v2_given_v1_freq_call_matrix) <- g_var_alleles
    colnames(v1_iou_v2_freq_prob_matrix) <- g_var_alleles
    colnames(v1_given_v2_freq_prob_matrix) <- g_var_alleles
    colnames(v2_given_v1_freq_prob_matrix) <- g_var_alleles
    rownames(v1_iou_v2_freq_prob_matrix) <- g_var_alleles
    rownames(v1_given_v2_freq_prob_matrix) <- g_var_alleles
    rownames(v2_given_v1_freq_prob_matrix) <- g_var_alleles
    clone_list <- setNames(list(c(g_var_alleles[1])), 'clone_1')
    next_clone_number <- 2
    start_boot_time <- Sys.time()
    pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,'_var1_and_var2_simulated_frequency.pdf'), useDingbats = F, height = 4.5, width = (1 + (3*3)))
    for (var1 in g_var_alleles) {
        for (var2 in g_var_alleles) {
            # Skip if above the diagonal. Only care about the stuff below the matrix diagonal. Stuff above the diagonal will be approximate (because bootstrap) reflection of what is above the diagonal.
            if (var1 == var2) {
                next
            }
            # if (vj <= vi) { # we might not want this check if we are also relying on directionality.
            #     next
            # }
            print(paste0("var1: ", var1, " / var2: ", var2))
            v1_meta_col <- paste0(var1, '_filtered_call')
            v2_meta_col <- paste0(var2, '_filtered_call')
            v1_occurence_observed <- grepl('Mutant_', obj@meta.data[, v1_meta_col])
            v2_occurence_observed <- grepl('Mutant_', obj@meta.data[, v2_meta_col])
            
            var1_count <- sum(v1_occurence_observed)
            var2_count <- sum(v2_occurence_observed)
            
            var1_var2_union_count <- sum(v1_occurence_observed | v2_occurence_observed)
            # P(V1 n V2)|P(V1 U V2) # this is the intersection over the union from the field of computer vision
            v1_iou_v2_obs_freq <- sum(v1_occurence_observed & v2_occurence_observed)/var1_var2_union_count
            print(v1_iou_v2_obs_freq)
            # P(V1 | V2)
            v1_given_v2_obs_freq <- sum(v1_occurence_observed[v2_occurence_observed])/var2_count
            print(v1_given_v2_obs_freq)
            # P(V2 | V1)
            v2_given_v1_obs_freq <- sum(v2_occurence_observed[v1_occurence_observed])/var1_count
            print(v2_given_v1_obs_freq)
            
            var1_prop <- var_mut_call_proportion_list[[paste0('proportion_', var1)]][1]
            var2_prop <- var_mut_call_proportion_list[[paste0('proportion_', var2)]][1]
            if (n_bootstrap <= 0) {
                n_bootstrap <- 10000
            }
            if (neo_subsample_number <= 0) {
                n_neo <- neo_count
            } else if (neo_subsample_number > 1) {
                n_neo <- round(neo_subsample_number)
            } else {
                n_neo <- ceiling(neo_subsample_number*neo_count) # use ceiling so you don't accidentally use 0 cells.
            }
            if (n_neo < 30) { # try to use minimum of 30 cells.
                n_neo <- 30
            }
            if (neo_count < n_neo) { # n_neo is greater than the total number of samples to bootstrap from then bootstrap from that.
                n_neo <- neo_count
            }
            if (ncores > 1) {
                plan(multisession, workers=ncores)
            } else {
                plan(sequential)
            }
            if (n_bootstrap < 10000) {
                n_boot <- 10000 # statistically should be minimum of 10,000 and for the ~140000 cells tested on this doesn't take too long for the number of variants we are evaluating.
            } else {
                n_boot <- n_bootstrap
            }
            progressr::handlers(global = TRUE)
            progressr::handlers(handler_txtprogressbar(style = 3L))
            # at this point this should be the only option. In which case we need to determine the smallest mode and then remove the distribution centered around it before proceeding. This should be essentially the more robust approach.
            print(paste0("Beginning co-occurence boostrap of ",var1," with ",var2))
            print(paste0("Using random sample size of ",as.character(n_neo)," cells"))
            print(paste0(var1,' observed frequency: ', var1_prop))
            print(paste0(var2,' observed frequency: ', var2_prop))
            start_boot_time <- Sys.time()
            # v1_v2_co_df <- bootstrap_cooccurence_parallel(1:n_boot)
            v1_v2_co_df <- bootstrap_cooccurence_parallel(brrrr=c(1:n_boot), n_resample=n_neo, v1_p=var1_prop, v2_p=var2_prop)
            progressr::handlers(global = FALSE)
            plan(sequential)
            print(paste0("Duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
            print('Variant co-occurence summary:')
            print(summary(v1_v2_co_df))
            
            # if one variant is present in a subclone that is more broadly expressing a larger variant this will not handle that. We will handle that below.
            # Right now we are only trying to figure out which variants commonly co-occur.
            # Right now we are just trying to group together variants based on the frequency that they co-occur as in theory this means they should arrise along the same branch point of the phylogenetic tree.
            # we will handle the ordering of the branchpoints (figuring out which clones are subclones of others after this).
            v1_iou_v2_sim_upper <- quantile(v1_v2_co_df$v1_iou_v2_sim, p = 0.975)
            v1_iou_v2_sim_lower <- quantile(v1_v2_co_df$v1_iou_v2_sim, p = 0.025)
            v1_given_v2_sim_upper <- quantile(v1_v2_co_df$v1_given_v2_sim, p = 0.975)
            v1_given_v2_sim_lower <- quantile(v1_v2_co_df$v1_given_v2_sim, p = 0.025)
            v2_given_v1_sim_upper <- quantile(v1_v2_co_df$v2_given_v1_sim, p = 0.975)
            v2_given_v1_sim_lower <- quantile(v1_v2_co_df$v2_given_v1_sim, p = 0.025)
            
            v1_iou_v2_mut_exclusion_pval <- sum(v1_v2_co_df$v1_iou_v2_sim <= v1_iou_v2_obs_freq)/n_boot # opposing point 1:if < 0.05, then regions do not overlap at a rate higher than expected by random chance (i.e. mutally exclusive variant regions. i.e. variants belong to separate branches of clonal tree (graph))
            v1_iou_v2_overlap_pval <- sum(v1_v2_co_df$v1_iou_v2_sim > v1_iou_v2_obs_freq)/n_boot # point 1: if < 0.05, then regions overlap at rate higher than expected by random chance (i.e.indicating they are clonally related)
            v1_given_v2_obs_le_sim <- sum(v1_v2_co_df$v1_given_v2_sim <= v1_given_v2_obs_freq)/n_boot 
            v1_given_v2_obs_g_sim <- sum(v1_v2_co_df$v1_given_v2_sim > v1_given_v2_obs_freq)/n_boot # point 2: if < 0.05, then v1 region overlaps v2 region at rate higher than expected by random chance (i.e. statisitcally v1 exists inside of/as part of the v2 region)
            v2_given_v1_obs_le_sim <- sum(v1_v2_co_df$v2_given_v1_sim <= v2_given_v1_obs_freq)/n_boot 
            v2_given_v1_obs_g_sim <- sum(v1_v2_co_df$v2_given_v1_sim > v2_given_v1_obs_freq)/n_boot # point 3: if < 0.05, then v2 region overlaps v1 region at rate higher than expected by random chance (i.e. statisitcally v2 exists inside of/as part of the v1 region)
            
            print(paste0("var1: ",var1," / var2: ",var2))
            print(paste0("v1_iou_v2: ",v1_iou_v2_overlap_pval))
            print(paste0("v1_given_v2: ",v1_given_v2_obs_g_sim))
            print(paste0("v2_given_v1: ",v2_given_v1_obs_g_sim))
            
            # observed frequency matrices
            v1_iou_v2_obs_freq_matrix[var1, var2] <- v1_iou_v2_obs_freq
            v1_given_v2_obs_freq_matrix[var1, var2] <- v1_given_v2_obs_freq
            v2_given_v1_obs_freq_matrix[var1, var2] <- v2_given_v1_obs_freq
            # observed probability matrices
            v1_iou_v2_freq_prob_matrix[var1, var2] <- v1_iou_v2_overlap_pval
            v1_given_v2_freq_prob_matrix[var1, var2] <- v1_given_v2_obs_g_sim
            v2_given_v1_freq_prob_matrix[var1, var2] <- v2_given_v1_obs_g_sim
            pval_vec <- c(v1_iou_v2_overlap_pval, v1_given_v2_obs_g_sim, v2_given_v1_obs_g_sim)
            if (v1_iou_v2_overlap_pval < 0.05 & v1_given_v2_obs_g_sim < 0.05 & v2_given_v1_obs_g_sim < 0.05) {
                v1_iou_v2_freq_call_matrix[var1, var2] <- 1
                v1_given_v2_freq_call_matrix[var1, var2] <- 1
                v2_given_v1_freq_call_matrix[var1, var2] <- 1
                clone_list_names <- names(clone_list)
                var1_assigned <- F
                var2_assigned <- F
                for (clone in clone_list_names) {
                    clone_vars <- clone_list[[clone]]
                    if ((var1 %in% clone_vars) | (var2 %in% clone_vars)) {
                        clone_list[[clone]] <- unique(c(clone_vars, var1, var2))
                        var1_assigned <- T
                        var2_assigned <- T
                        break
                    }
                }
                if ((!(var1_assigned)) & (!(var2_assigned))) {
                    clone_list[[paste0('clone_', next_clone_number)]] <- c(var1, var2)
                    next_clone_number <- next_clone_number + 1
                }
            }
            sim_prob_df <- data.frame(probability = c(v1_v2_co_df$v1_iou_v2_sim, # sim
                                                      v1_v2_co_df$v1_given_v2_sim, 
                                                      v1_v2_co_df$v2_given_v1_sim),
                                      type = factor(c(rep('simulated', n_boot), #sim
                                                      rep('simulated', n_boot), 
                                                      rep('simulated', n_boot))),
                                      comparison = factor(c(rep("var1 iou var2", n_boot), # sim
                                                            rep("var1 given var2", n_boot),
                                                            rep("var2 given var1", n_boot))))
            levels(sim_prob_df$type) <- c('simulated', 'observed','lower alpha','upper alpha')
            
            # factor_nums <- unique(as.numeric(sim_prob_df$comparison)) # x-axis position center
            factor_nums <- 1
            sort_levels <- sort(c(factor_nums - 0.25, factor_nums + 0.25)) # x-axis position width
            obs_freq_df <- data.frame(probability = c(rep(v1_iou_v2_obs_freq,2), # obs
                                                      rep(v1_given_v2_obs_freq, 2),
                                                      rep(v2_given_v1_obs_freq, 2)),
                                      type = factor(rep('observed', 6), levels = levels(sim_prob_df$type)), #obs
                                      comparison = factor(c(rep("var1 iou var2", 2), # obs
                                                            rep("var1 given var2", 2),
                                                            rep("var2 given var1",2))),
                                      points = sort_levels)
            obs_freq_df <- data.frame(probability = c(rep(v1_iou_v2_obs_freq,2), # obs
                                                      rep(v1_given_v2_obs_freq, 2),
                                                      rep(v2_given_v1_obs_freq, 2),
                                                      rep(v1_iou_v2_sim_lower,2), # obs
                                                      rep(v1_given_v2_sim_lower, 2),
                                                      rep(v2_given_v1_sim_lower, 2),
                                                      rep(v1_iou_v2_sim_upper,2), # obs
                                                      rep(v1_given_v2_sim_upper, 2),
                                                      rep(v2_given_v1_sim_upper, 2)),
                                      type = factor(rep(c('observed','lower alpha','upper alpha'), each=6), levels = levels(sim_prob_df$type)), #obs
                                      comparison = factor(c(rep("var1 iou var2", 2), # obs
                                                            rep("var1 given var2", 2),
                                                            rep("var2 given var1",2))),
                                      points = rep(sort_levels, times=9))
            col_scale = scales::hue_pal()(length(levels(sim_prob_df$type)))
            comparisons <- unique(obs_freq_df$comparison)
            for (f in 1:length(comparisons)) {
                val <- comparisons[f]
                pval <- pval_vec[f]
                if (pval == 0) {
                    pval_str <- paste0('pval <= 1e-', format(log10(n_boot), digits=ceiling(log10(n_boot))))
                } else {
                    pval_str <- paste0('pval = ', format(pval, digits=ceiling(log10(n_boot))))
                }
                new_p <- ggplot(sim_prob_df[sim_prob_df[,'comparison'] == val,], 
                                aes(x = comparison, y = probability, fill = type, colour = type)) +
                    geom_violin(#colour = "#000000",
                        linewidth = 0.25,
                        trim = TRUE) +
                    #geom_boxplot(width = 0.3, linewidth = 0.25, outlier.shape = NA) + 
                    geom_line(data = obs_freq_df[obs_freq_df[,'comparison'] == val,], 
                              aes(x = points, y = probability, group = type, colour = type)) +
                    force_panelsizes(rows = unit(3, "in"),
                                     cols = unit(3, "in")) +
                    labs( x = paste0("Comparison group"),
                          y = paste0("Frequency"),
                          title = paste0("Mutant call frequency"),
                          subtitle = paste0("var1: ", var1, "<br>var2: ", var2,'<br>',pval_str))+
                    theme_classic() +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(color="black", size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          # aspect.ratio=1,
                          # legend.position="none",
                          plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                          # plot.title = element_textbox_simple(color="black", hjust = 2, vjust=0),
                          plot.subtitle = element_textbox_simple(color="black"))
                if (val != comparisons[length(comparisons)]) {
                    new_p <- new_p + theme(legend.position="none")
                }
                if (val == comparisons[1]) {
                    p <- new_p
                } else {
                    p <- p + new_p
                }
            }
            print(p)
            p <- NULL
        }
    }
    dev.off()
    print("clone_list: ")
    print(clone_list)
    saveRDS(clone_list, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_clone_variant_list.rds"))
    write.table(v1_iou_v2_freq_call_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_given_v2_freq_prob_matrix.tsv"), sep='\t', quote=F)
    write.table(v1_given_v2_freq_call_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_given_v2_freq_call_matrix.tsv"), sep='\t', quote=F)
    write.table(v2_given_v1_freq_call_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v2_given_v1_freq_call_matrix.tsv"), sep='\t', quote=F)
    write.table(v1_iou_v2_obs_freq_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_iou_v2_obs_freq_matrix.tsv"), sep='\t', quote=F)
    write.table(v1_given_v2_obs_freq_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_given_v2_obs_freq_matrix.tsv"), sep='\t', quote=F)
    write.table(v2_given_v1_obs_freq_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v2_given_v1_obs_freq_matrix.tsv"), sep='\t', quote=F)
    write.table(v1_iou_v2_freq_prob_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_iou_v2_freq_prob_matrix.tsv"), sep='\t', quote=F)
    write.table(v1_given_v2_freq_prob_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v1_given_v2_freq_prob_matrix.tsv"), sep='\t', quote=F)
    write.table(v2_given_v1_freq_prob_matrix, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_v2_given_v1_freq_prob_matrix.tsv"), sep='\t', quote=F)
    
    # now figure out which clones are spatially co-localized. 
    # Store this in a list for now. since that can be more dynamic
    # once we know what is related and what goes where then we will convert it from a named list to a dataframe.
    clone_list_names <- names(clone_list)
    n_clones <- length(clone_list_names)
    if (n_clones > 1) {
        print("Variants detected in separate clones. Evaluating possible clone region relationships.")
        library(ggraph)
        library(tidygraph)
        print("Libraries loaded for clonal region relationship plotting.")
        c1_and_c2_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_clones,
                                                           ncol = n_clones))
        c1_given_c2_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_clones,
                                                             ncol = n_clones))
        c2_given_c1_freq_call_matrix <- as.data.frame(matrix(1, nrow = n_clones,
                                                             ncol = n_clones))
        c1_and_c2_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_clones,
                                                           ncol = n_clones))
        c1_given_c2_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_clones,
                                                             ncol = n_clones))
        c2_given_c1_freq_prob_matrix <- as.data.frame(matrix(0, nrow = n_clones,
                                                             ncol = n_clones))
        
        colnames(c1_and_c2_freq_call_matrix) <- clone_list_names
        colnames(c1_given_c2_freq_call_matrix) <- clone_list_names
        colnames(c2_given_c1_freq_call_matrix) <- clone_list_names
        rownames(c1_and_c2_freq_call_matrix) <- clone_list_names
        rownames(c1_given_c2_freq_call_matrix) <- clone_list_names
        rownames(c2_given_c1_freq_call_matrix) <- clone_list_names
        
        colnames(c1_and_c2_freq_prob_matrix) <- clone_list_names
        colnames(c1_given_c2_freq_prob_matrix) <- clone_list_names
        colnames(c2_given_c1_freq_prob_matrix) <- clone_list_names
        rownames(c1_and_c2_freq_prob_matrix) <- clone_list_names
        rownames(c1_given_c2_freq_prob_matrix) <- clone_list_names
        rownames(c2_given_c1_freq_prob_matrix) <- clone_list_names
        
        observed_clone_edge_list <- setNames(list(c()), clone_list_names[1])
        simulated_clone_edge_list <- setNames(list(c()), clone_list_names[1])
        # this is what I am envisioning. each time we find a subclone of another clone we append it to an entry under a name in the list under the parent clone
        # each time we find a new clone it becomes a new named entry in the list.
        # clone_edge_list <- list(c0 = c(c1, c3, c4), # there is one starting clone (c0) with 3 branches.
        #                         c1 = c(c5), # c1 has a subclone: c5
        #                         c2 = c(), # c2 has no subclones
        #                         c3 = c(), # c3 has no sublcones
        #                         c4 = c(c6, c2), # c4 has two subclones: c6 and c2
        #                         c5 = c(), has no subclones. 
        #                         c6 = c(), has no subclones.
        #                         c7 = c()) # c7 has no subclones and since there is significantly low overlap with c0 it is an independent clone from all others.
        
        #######
        # Do not rely on small variant probes alone to determine the direction of clonality (if clone 1 is a subclone of clone 2 or vice versa).
        # Just because one clone is present in a small piece of another does not mean that the smaller piece is a subclone of the bigger piece.
        # It is possible for a tumor to start small with a set of shared variants and then then lose some of them due to large structural deletions.
        # It is then possible for the clone with the larger deletions to outgrow the smaller clone that it came from. 
        # If this were to happen then the smaller clone would appear as a subclone if all we have is these small variant probes. 
        # Variant probe pairs alone are insufficient for the proper reconstruction of clonality trees.
        # You could design probes to detect the breakpoints of said larger structural variations but that would require prior knowledge of where those are at which point you likely already have the data you need to determine clonality.
        # Instead of clonality and subclonal relationships the following analysis should be conceptualized as rates of localization. 
        # E.g Are the cells from the clone1 region spatially located in or alongside the clone2 region?
        # This section is very preliminary and needs more work. Its goal is is to try to determine co-occurence rates of localization. While this may be an indicator of clonality it is not a guarantee.
        # Additionally if there are multiple clones in overlapping regions this analysis as it is currently done cannot distinguish which cells in the overlapped region belong to which clone or if they belong to both. 
        # That would probably require the targeting of more variants.
        #######
        if (!(opt$no_plots)) {
            pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,'_clone1_and_clone2_occurence_frequency.pdf'), useDingbats = F, height = 4.5, width = 6)
        }
        for (clone1 in clone_list_names) {
            obs_clone_edge_names <- names(observed_clone_edge_list)
            sim_clone_edge_names <- names(simulated_clone_edge_list)
            if (!(clone1 %in% sim_clone_edge_names)) {
                next_clone <- setNames(list(c()), clone1)
                simulated_clone_edge_list <- c(simulated_clone_edge_list, next_clone)
                
            }
            if (!(clone1 %in% obs_clone_edge_names)) {
                next_clone <- setNames(list(c()), clone1)
                observed_clone_edge_list <- c(observed_clone_edge_list, next_clone)
            }
            for (clone2 in clone_list_names) {
                if (clone1 == clone2) {
                    next
                }
                if (!(clone2 %in% sim_clone_edge_names)) {
                    next_clone <- setNames(list(c()), clone2)
                    simulated_clone_edge_list <- c(simulated_clone_edge_list, next_clone)
                }
                if (!(clone2 %in% obs_clone_edge_names)) {
                    next_clone <- setNames(list(c()), clone2)
                    observed_clone_edge_list <- c(observed_clone_edge_list, next_clone)
                }
                clone1_vars <- clone_list[[clone1]]
                clone2_vars <- clone_list[[clone2]]
                var1 <- clone1_vars[1]
                c1_var_length <- length(clone1_vars)
                g_var1 <- gsub("\\+",".", gsub("-",".", var1)) 
                clone1_obs_count <- grepl("Mutant_", obj@meta.data[obj_cancer_cell_mask, paste0(g_var1,"_filtered_call")])
                if (c1_var_length > 1) {
                    for (i in 2:c1_var_length) {
                        var1 <- clone1_vars[i]
                        g_var1 <- gsub("\\+",".", gsub("-",".", var1))
                        clone1_obs_new_count <- grepl("Mutant_", obj@meta.data[obj_cancer_cell_mask, paste0(g_var1, "_filtered_call")])
                        clone1_obs_count <- clone1_obs_count | clone1_obs_new_count
                    }
                }
                var2 <- clone2_vars[1]
                c2_var_length <- length(clone2_vars)
                g_var2 <- gsub("\\+",".", gsub("-",".", var2)) 
                clone2_obs_count <- grepl("Mutant_", obj@meta.data[obj_cancer_cell_mask, paste0(g_var2,"_filtered_call")])
                # if more than one var in clone then union the calls.
                if (c2_var_length > 1) {
                    for (i in 2:c2_var_length) {
                        var2 <- clone2_vars[i]
                        g_var2 <- gsub("\\+",".", gsub("-",".", var2))
                        clone2_obs_new_count <- grepl("Mutant_", obj@meta.data[obj_cancer_cell_mask, paste0(g_var2, "_filtered_call")])
                        clone2_obs_count <- clone2_obs_count | clone2_obs_new_count
                    }
                }
                # For evaluating clonality don't use neo_count. Use total_obs_count 
                # If you have a small parent clone relative to the total amount of neoplastic cells 
                # on the slide and are investigating subclones nothing will appear subclonal for the parent clone in the simulated data if you use neo_count here.
                # independent stuff should appear very extreme.
                total_obs_mask <- clone1_obs_count | clone2_obs_count
                total_obs_count <- sum(total_obs_mask)
                clone1_obs_count <- clone1_obs_count[total_obs_mask] # filter by total observed count first.
                clone2_obs_count <- clone2_obs_count[total_obs_mask]
                c1_c2_co_obs <- clone1_obs_count & clone2_obs_count
                c1_c2_obs_df <- data.frame(clone1 = clone1_obs_count, clone2 = clone2_obs_count)
                c1_c2_co_obs_count <- sum(c1_c2_co_obs)
                c1_and_c2_obs_freq <- c1_c2_co_obs_count/total_obs_count # can also try neo count.
                c1_given_c2_obs_count <- sum(c1_c2_obs_df[c1_c2_obs_df$clone2, 'clone1']) # boolean masks your columns.
                c2_given_c1_obs_count <- sum(c1_c2_obs_df[c1_c2_obs_df$clone1, 'clone2'])
                c1_given_c2_obs_freq <- c1_given_c2_obs_count/sum(clone2_obs_count)
                c2_given_c1_obs_freq <- c2_given_c1_obs_count/sum(clone1_obs_count)
                
                c1_and_c2_freq_call_matrix[clone1, clone2] <- c1_and_c2_obs_freq
                c1_given_c2_freq_call_matrix[clone1, clone2] <- c1_given_c2_obs_freq
                c2_given_c1_freq_call_matrix[clone1, clone2] <- c2_given_c1_obs_freq
                
                c1_prop <- sum(clone1_obs_count)/length(clone1_obs_count)
                c2_prop <- sum(clone2_obs_count)/length(clone2_obs_count)
                if (n_bootstrap > 0) {
                    if (neo_subsample_number <= 0) {
                        n_neo <- total_obs_count
                    } else if (neo_subsample_number > 1) {
                        n_neo <- round(neo_subsample_number)
                    } else {
                        n_neo <- ceiling(neo_subsample_number*total_obs_count) # use ceiling so you don't accidentally use 0 cells.
                    }
                    if (n_neo < 30) { # try to use minimum of 30 cells.
                        n_neo <- 30
                    }
                    if (total_obs_count < n_neo) { # n_neo is greater than the total number of samples to bootstrap from then bootstrap from that.
                        n_neo <- total_obs_count
                    }
                    print(paste0("Beginning co-occurence boostrap of ",clone1," with ",clone2))
                    print(paste0("Using random sample size of ",as.character(n_neo)," cells"))
                    start_boot_time <- Sys.time()
                    if (ncores > 1) {
                        plan(multisession, workers=ncores)
                    } else {
                        plan(sequential)
                    }
                    progressr::handlers(global = TRUE)
                    progressr::handlers(handler_txtprogressbar(style = 3L))
                    # at this point this should be the only option. In which case we need to determine the smallest mode and then remove the distribution centered around it before proceeding. This should be essentially the more robust approach.
                    # c1_c2_co_df <- bootstrap_clone_parallel(1:n_bootstrap)
                    c1_c2_co_df <- bootstrap_clone_parallel(brrrr=c(1:n_bootstrap), n_resample=n_neo, c1_p=c1_prop, c2_p=c2_prop)
                    progressr::handlers(global = FALSE)
                    plan(sequential)
                    print(paste0("Duration: ", format(Sys.time()-start_boot_time, format = "%Y%m%d%H%M%S")))
                }
                c1_and_c2_sim_vec <- c1_c2_co_df$c1_and_c2_sim
                c1_given_c2_sim_vec <- c1_c2_co_df$c1_given_c2_sim
                c2_given_c1_sim_vec <- c1_c2_co_df$c2_given_c1_sim
                sim_prob_df <- data.frame(probability = c(c1_and_c2_sim_vec, # sim
                                                          c1_given_c2_sim_vec, 
                                                          c2_given_c1_sim_vec),
                                          type = factor(c(rep('bootstrap simulated', n_bootstrap), #sim
                                                          rep('bootstrap simulated', n_bootstrap), 
                                                          rep('bootstrap simulated', n_bootstrap))),
                                          comparison = factor(c(rep("clone1 and clone2", n_bootstrap), # sim
                                                                rep("clone1 given clone2", n_bootstrap),
                                                                rep("clone2 given clone1", n_bootstrap))))
                levels(sim_prob_df$type) <- c('bootstrap simulated', 'observed')
                factor_nums <- unique(as.numeric(sim_prob_df$comparison))
                sort_levels <- sort(c(factor_nums - 0.25, factor_nums + 0.25))
                obs_freq_df <- data.frame(probability = c(rep(c1_and_c2_obs_freq,2), # obs
                                                          rep(c1_given_c2_obs_freq, 2),
                                                          rep(c2_given_c1_obs_freq, 2)),
                                          type = factor(rep('observed', 6), levels = levels(sim_prob_df$type)), #obs
                                          comparison = factor(c(rep("clone1 and clone2", 2), # obs
                                                                rep("clone1 given clone2", 2),
                                                                rep("clone2 given clone1",2))),
                                          points = sort_levels)
                col_scale = scales::hue_pal()(length(levels(sim_prob_df$type)))
                if (!(opt$no_plots)) {
                    p1 <- ggplot(sim_prob_df, aes(x = comparison, 
                                                  y = probability, 
                                                  fill = type,
                                                  colour = type)) +
                        geom_violin(#colour = "#000000", # sim
                            linewidth = 0.25,
                            trim = TRUE) +
                        geom_line(data = obs_freq_df, aes(x = points, # obs
                                                          y = probability,
                                                          group = comparison,
                                                          colour = type)) +
                        ylim(0, 1) +
                        scale_x_discrete(
                            guide = guide_axis(n.dodge = 2)) +
                        force_panelsizes(rows = unit(3, "in"),
                                         cols = unit(3, "in")) +
                        labs( x = paste0("Comparison group"),
                              y = paste0("Frequency"),
                              title = paste0("Cancer cell clone probability"),
                              subtitle = str_wrap(paste0("clone 1: ", clone1, " clone 2: ", clone2,"<br>clone 1 variants: ", paste(clone1_vars, collapse='; '), '<br>clone 2 variants: ', paste(clone2_vars, collapse='; ')))) + # <br> is new line (see https://wilkelab.org/ggtext/)
                        theme_classic() + 
                        theme(axis.text.x = element_text(color = "black"),
                              axis.text.y = element_text(color = "black"),
                              axis.line.x = element_line(color="black", linewidth = 0.5),
                              axis.line.y = element_line(color="black", linewidth = 0.5),
                              axis.title = element_text(colour = "black",size=12),
                              axis.ticks = element_line(color = "black"),
                              panel.grid.major = element_blank(),
                              panel.grid.minor = element_blank(),
                              panel.background = element_blank(),
                              panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                              # aspect.ratio=1,
                              plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                              # plot.title = element_textbox_simple(colour = "black", hjust = 2, vjust=0),
                              # plot.caption = element_textbox(color="black", size=6),
                              plot.subtitle = element_textbox(color='black'))
                    print(p1)
                }
                # evaluate possible region relationships.
                c1_given_c2_frac_less_than_half <- sum(c1_given_c2_sim_vec < 0.5)/n_bootstrap 
                c2_given_c1_frac_less_than_half <- sum(c2_given_c1_sim_vec < 0.5)/n_bootstrap
                c1_given_c2_frac_greater_than_half <- sum(c1_given_c2_sim_vec > 0.5)/n_bootstrap
                c2_given_c1_frac_greater_than_half <- sum(c2_given_c1_sim_vec > 0.5)/n_bootstrap
                wil_test <- stats::wilcox.test(x = c1_given_c2_sim_vec, y = c2_given_c1_sim_vec, paired = FALSE, alternative = "two.sided")
                if (wil_test$p.value > 0.05) {
                    simulated_clone_edge_list[[clone1]] <- unique(c(simulated_clone_edge_list[[clone1]], clone2)) # they are the same.
                    simulated_clone_edge_list[[clone2]] <- unique(c(simulated_clone_edge_list[[clone1]], clone1)) # they are the same.
                } else {
                    med_c1gc2 <- median(c1_given_c2_sim_vec)
                    med_c2gc1 <- median(c2_given_c1_sim_vec)
                    # using upper boundary of 95% CI of simulated values for check
                    # if both c2_given_c1 and c1_given_c2 are less than 0.5 then clones are independent. Checking that here.
                    if ((c1_given_c2_frac_less_than_half > 0.975) & (c2_given_c1_frac_less_than_half > 0.975 )) {
                        print(paste0("simulated ", clone1, " and ",clone2," as independent clones"))
                    } else if ((c1_given_c2_frac_greater_than_half > 0.975) & (c2_given_c1_frac_less_than_half > 0.975 )) {
                        # if c1 given c2 is larger than 0.5 and c2 given c1 is less than 0.5 then assign c1 as the parent clone because most of c2 occurs inside of c1.
                        simulated_clone_edge_list[[clone1]] <- unique(c(simulated_clone_edge_list[[clone1]], clone2))
                    } else if ((c2_given_c1_frac_greater_than_half > 0.975) & (c1_given_c2_frac_less_than_half > 0.975 )) {
                        # if c2 given c1 is larger than 0.5 and c2 given c1 is less than 0.5 then assign c1 as the parent clone because most of c2 occurs inside of c1.
                        simulated_clone_edge_list[[clone2]] <- unique(c(simulated_clone_edge_list[[clone2]], clone1))
                    } else {
                        # In this case the clones may not be spatially independent. 
                        # For now assign parent status to whichever is larger.
                        # This relies upon the assumption that the parent clone has been around longer and will more often be represented more abundantly in sections of the tumor.
                        # This assumption is wrong. It is possible for a subclone to outgrow the parent clone.
                        # Will need to think of an alternative approach later.
                        if (med_c1gc2 > med_c2gc1) {
                            # c1 given c2 is higher means c2 is subclone of c1 (c1 parent)
                            simulated_clone_edge_list[[clone1]] <- unique(c(simulated_clone_edge_list[[clone1]], clone2))
                        } else { # if (med_c1gc2 < med_c2gc1) { 
                            # c2 given c1 is higher means c1 is subclone of c2 (c2 parent) # the medians should never be equal.
                            simulated_clone_edge_list[[clone2]] <- unique(c(simulated_clone_edge_list[[clone2]], clone1))
                        }
                    }
                }
                if (c1_given_c2_obs_freq > 0.5 & c2_given_c1_obs_freq < 0.5) {
                    observed_clone_edge_list[[clone1]] <- unique(c(observed_clone_edge_list[[clone1]], clone2))
                } else if (c1_given_c2_obs_freq < 0.5 & c2_given_c1_obs_freq < 0.5) {
                    observed_clone_edge_list[[clone2]] <- unique(c(observed_clone_edge_list[[clone2]], clone1))
                } else if (c1_given_c2_obs_freq > 0.5 & c2_given_c1_obs_freq > 0.5) {
                    observed_clone_edge_list[[clone1]] <- unique(c(observed_clone_edge_list[[clone1]], clone2))
                    observed_clone_edge_list[[clone2]] <- unique(c(observed_clone_edge_list[[clone2]], clone1))
                } 
                # if none of the above then the observed clones are spatially independent 
            }
        }
        if (!(opt$no_plots)) {
            dev.off()
        }
        print("Observed clone edge list: ")
        print(observed_clone_edge_list)
        saveRDS(observed_clone_edge_list, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_observed_clone_graph.rds"))
        print("Simulated clone edge list: ")
        print(simulated_clone_edge_list)
        saveRDS(simulated_clone_edge_list, paste0(out_dir,"/",trial_dir,"/",opt$sample,"_simulated_clone_graph.rds"))
        ##########
        # Node-Edge graph plotting for the observed_clone_edge_list
        ##########
        print("Checking if clones region graph is a valid heirachical tree graph.")
        # pretty much all of my samples only have a single probe targeted variant present in them based on my current analysis with a single exception.
        # All of those single probed variant samples will thus only have one graph.
        # In the one case where we probed multiple variants for clonanlity it also has a single graph.
        # As a result I am fairly confident that almost none of the following code will ever be needed for my use case. 
        # However, I am including it here in case there is future work that needs it. 
        # Maybe someone will eventually convince my PI to target more than one variant per sample (in which case a lot of the following is more applicable). 
        # I was not able to convince them.
        # this graph_edge_df for testing contains 5 separate networks (neither 13 nor 22 are connected to any other nodes) that would need to be separated before we could move to plotting any of them. The last one is a valid hierarchical tree.
        # g_var_alleles <- c('KRAS','TP53','BRAF','BRCA1','BRCA2','GNAS','SOX10','SOX9','KRT17','INS','APC','FGFR2','PTPRC','CD3E', 'KLRK1', 'PDGFRA','VIM','C7','AMY2A','ONECUT2', 'TFF2','GCG')
        # clone_list <- setNames(list(c(g_var_alleles[1])), 't1')
        # clone_list_names <- c('t1','t2','t3','t4','t5','t6','t7','t8','t9','t10','t11','t12','t13','t14','t15', 't16', 't17', 't18', 't19', 't20', 't21', 't22')
        # for (j in 2:length(clone_list_names)) {
        #     next_clone <- setNames(list(c(g_var_alleles[j])), clone_list_names[j])
        #     clone_list <- c(clone_list, next_clone)
        # }
        # observed_clone_edge_list <- setNames(list(c()), clone_list_names[1])
        # for (j in 2:length(clone_list_names)) {
        #     next_clone <- setNames(list(c()), clone_list_names[j])
        #     observed_clone_edge_list <- c(observed_clone_edge_list, next_clone)
        # }
        # edge_df <- data.frame(from =    c(1, 2, 2, 2, 3, 1, 5, 5, 5, 6, 7, 9, 9, 10, 10, 12,  5, 14, 15, 17, 16, 16, 17, 20),
        #                            to = c(2, 1, 3, 4, 4, 4, 6, 7, 8, 8, 9, 6, 10, 5, 11,  5, 14, 15,  5, 20, 17, 18, 19, 21))
        # for (j in 1:nrow(edge_df)) {
        #     print(j)
        #     from_i <- edge_df[j, 'from']
        #     to_i <- edge_df[j, 'to']
        #     from_name <- clone_list_names[from_i]
        #     print(from_name)
        #     to_name <- clone_list_names[to_i]
        #     to_vec <- observed_clone_edge_list[[from_name]]
        #     print(to_vec)
        #     observed_clone_edge_list[[from_name]] <- c(to_vec, to_name)
        #     print(observed_clone_edge_list[[from_name]])
        # }
        # rm(clone_list, g_var_alleles, from_i, from_name, next_clone, to_i, to_name, observed_clone_edge_list, j, edge_df, clone_list_names)
        # node_names <- c('t1','t2','t3','t4','t5','t6','t7','t8','t9','t10','t11','t12','t13','t14','t15', 't16', 't17', 't18', 't19', 't20', 't21', 't22')
        # node_df <- data.frame(name = node_names)
        sender_node_names <- names(observed_clone_edge_list)
        edge_df <- data.frame(from = c(),
                              to = c())
        node_names <- c()
        for (node in sender_node_names) {
            reciever_nodes <- observed_clone_edge_list[[node]]
            node_names <- unique(c(node_names, node, reciever_nodes)) # unique() preserves the order in which elements first appear.
            node_i <- which(node_names == node)
            reciever_i <- c()
            for (reciever in reciever_nodes) {
                reciever_i <- c(reciever_i, which(node_names == reciever))
            }
            edge_df_next <- data.frame(from = rep(node_i, length(reciever_nodes)), 
                                       to = reciever_i)
            edge_df <- rbind(edge_df, edge_df_next)
        }
        node_df <- data.frame(name = node_names)
        # the above results in the following during testing.
        # print(node_names)
        # [1] "t1"  "t2"  "t4"  "t3"  "t5"  "t6"  "t7"  "t8"  "t14" "t9"  "t10" "t11"
        # [13] "t12" "t13" "t15" "t16" "t17" "t18" "t20" "t19" "t21" "t22"
        # print(edge_df)
        #    from to
        # 1     1  2
        # 2     1  3
        # 3     2  1
        # 4     2  4
        # 5     2  3
        # 6     4  3
        # 7     5  6
        # 8     5  7
        # 9     5  8
        # 10    5  9
        # 11    6  8
        # 12    7 10
        # 13   10  6
        # 14   10 11
        # 15   11  5
        # 16   11 12
        # 17   13  5
        # 18    9 15
        # 19   15  5
        # 20   16 17
        # 21   16 18
        # 22   17 19
        # 23   17 20
        # 24   19 21
        # need to first check if there are multiple graphs. i.e. separate clone regions with little to no overlap.
        # This would result in potentially separate networks of nodes that are not on the same graph.
        # I don't know of any other way to do this than walk the graph starting from each node to make sure it is connected to at least one other node.
        # this part needs to be tested.
        # in the event not all nodes are bi-directional (likely) we will swap the from and the to columns and combine it into one massive df for testing.
        edge_df$swap = 0
        edge_df$graph <- NA
        edge_df_copy <- edge_df
        edge_df_copy$from <- edge_df$to
        edge_df_copy$to <- edge_df$from
        edge_df_copy$swap <- 1
        current_graph <- 1
        testing_df <- rbind(edge_df, edge_df_copy)
        all_nodes <- sort(unique(c(testing_df$from, testing_df$to)))
        # this is ugly and takes a long time to run. I am sorry. I didn't know how to vectorize more.
        print("Beginning multi-graph detection (many clones in completely separate regions).")
        for (start_node in all_nodes) {
            start_mask <- testing_df$from == start_node
            if (any(is.na(testing_df$graph[start_mask]))){
                print(paste0('starting with node: ', start_node))
                print(paste0("current graph number: ", current_graph))
                current_nodes <- sort(unique(testing_df$to[start_mask]))
                new_nodes <- T
                j = 0
                while (new_nodes) {
                    print(paste0('j = ',j))
                    next_nodes <- c()
                    for (node in current_nodes) {
                        more_nodes <- testing_df$to[testing_df$from == node]
                        next_nodes <- sort(unique(c(next_nodes, more_nodes)))
                    }
                    # this is overkill
                    testing_df$graph[testing_df$from %in% next_nodes] <- current_graph
                    testing_df$graph[testing_df$to %in% next_nodes] <- current_graph
                    testing_df$graph[testing_df$from %in% current_nodes] <- current_graph
                    testing_df$graph[testing_df$to %in% current_nodes] <- current_graph
                    print(next_nodes)
                    print(current_nodes)
                    next_length <- length(next_nodes)
                    current_lengh <- length(current_nodes)
                    if (next_length == current_lengh) {
                        
                        
                        if (all(next_nodes == current_nodes)) {
                            new_nodes <- F
                            current_graph <- current_graph + 1
                        }
                    }
                    j <- j + 1
                    current_nodes <- sort(unique(c(current_nodes, next_nodes)))
                }
            }
        }
        edge_df <- testing_df[testing_df$swap == 0,]
        edge_df$swap <- NULL
        # as a work around to make sure that plots are generated for completely independent regions add them to the edge_df where the from and to columns are only pointing to that node.
        # otherwise users are confused why some clones aren't plotted: "why am I not seeing any network graphs for these clones?" 
        # "Idk, maybe it's because they completely independent from anything else and I would argue a network without any edges isn't a network. It is one node."
        unconnected_nodes <- node_names[(!(c(1:length(node_names)) %in% edge_df$from)) & (!(c(1:length(node_names)) %in% edge_df$to))]
        print("clone regions not overlapping with any other region: ")
        print(unconnected_nodes)
        current_graph <- max(edge_df$graph) + 1
        for (node in unconnected_nodes) {
            node_i <- which(node_names == node)
            edge_df_next <- data.frame(from = node_i, to = node_i, graph = current_graph)
            edge_df <- rbind(edge_df, edge_df_next)
            current_graph <- current_graph + 1
        }
        # now that we know how many graphs there are we can proceed with splitting out the edge_df by graph and the node_names
        valid_tree_vec <- c()
        bidirectional_vec <- c()
        graph_list <- setNames(list(c()), 1)
        if (length(unique(edge_df$graph)) > 1) {
            print("Multiple distinct clonal-region graph networks detected. Generating separate plot for each graph network.")
        }
        for (gr in unique(edge_df$graph)) {
            graph_edge_df <- edge_df[edge_df$graph == gr, ]
            graph_edge_df$key <- paste0(as.character(graph_edge_df$from),"_",as.character(graph_edge_df$to))
            graph_edge_df$key_swap <- paste0(as.character(graph_edge_df$to),"_",as.character(graph_edge_df$from))
            valid_tree <- TRUE
            # tree's can only go one way. 
            # This would not be the case if there was 2 or more clones with greater than 50% overlap that was not previously caught by the variant grouping into clonal regions.
            bi_directional_edge <- FALSE # not sure i need to know this later or not so for now keeping it.
            for (edge_key in graph_edge_df$key) {
                if (edge_key %in% graph_edge_df$key_swap) {
                    valid_tree <- FALSE
                    bi_directional_edge <- TRUE
                    break
                }
            }
            bidirectional_vec <- c(bidirectional_vec, bi_directional_edge)
            graph_edge_df$key <- NULL
            graph_edge_df$key_swap <- NULL
            # need to also check if there are multiple starting nodes
            root_node_count <- 0
            root_node_vec <- c()
            root_node_i_vec <- c()
            for (node in 1:length(node_df$name)) {
                from_mask <- c(node %in% graph_edge_df$from)
                to_mask <- c(node %in% graph_edge_df$to)
                if (from_mask | to_mask) {
                    if (any(from_mask) & !(any(to_mask))) {
                        root_node_count <- root_node_count + 1
                        root_node_i_vec <- c(root_node_i_vec, node)
                        root_node_vec <- c(root_node_vec, node_df[node, 'name'])
                    }
                }
            }
            if (root_node_count != 1) {
                valid_tree <- FALSE
            }
            valid_tree_vec <- c(valid_tree_vec, valid_tree)
            
            # Renumber nodes for each new graph object.
            node_conversion <- data.frame(node = c(unique(graph_edge_df$from), unique(graph_edge_df$to)))
            name_vec <- c()
            for (node in node_conversion$node) {
                name_vec <- c(name_vec, node_names[node])
            }
            node_conversion$name <- name_vec
            
            # node_df # row name is the node number in the edge_df
            #         name    
            # 1          c2
            # 2          c1
            # 3          c3
            # 4          c4
            
            current_nodes <- sort(unique(c(graph_edge_df$from, graph_edge_df$to))) # sort to preserve order of original of node numbering.
            new_nodes <- 1:length(current_nodes)
            new_names_vec <- c()
            for (node in current_nodes) {
                new_names_vec <- c(new_names_vec, node_df$name[rownames(node_df) == node])
            }
            conversion_df <- data.frame(current_node = current_nodes,
                                        new_node = new_nodes,
                                        name = new_names_vec)
            
            new_node_df <- data.frame(name = new_names_vec)
            
            graph_edge_df$new_from <- NA
            graph_edge_df$new_to <- NA
            convert_node_vec <- sort(unique(c(graph_edge_df$from, graph_edge_df$to)))
            for (node in convert_node_vec) {
                graph_node_from_mask <- graph_edge_df$from == node
                graph_node_to_mask <- graph_edge_df$to == node
                conversion_mask <- conversion_df$current_node == node
                if (any(graph_node_from_mask)) {
                    graph_edge_df$new_from[graph_node_from_mask] <- conversion_df$new_node[conversion_mask]
                }
                if (any(graph_node_to_mask)) {{
                    graph_edge_df$new_to[graph_node_to_mask] <- conversion_df$new_node[conversion_mask]
                }}
            }
            print(graph_edge_df)
            
            graph_edge_df$from <- graph_edge_df$new_from
            graph_edge_df$to <- graph_edge_df$new_to
            graph_edge_df$new_from <- NULL
            graph_edge_df$new_to <- NULL
            graph_edge_df$graph <- NULL
            # make the graph object
            node_graph <- tbl_graph(nodes = new_node_df, edges = graph_edge_df)
            # refer to here if you want to modify the plots: 
            # https://web.archive.org/web/20260122171100/https://ggraph.data-imaginist.com/articles/Layouts.html
            # https://web.archive.org/web/20260123193229/https://wilkelab.org/ggtext/
            # don't include caption when testing since it relies on stuff outside the node/edge block.
            node_1 <- new_node_df[1,'name']
            caption <- paste0("If a clone is not present on part of the graph it is separate from other clones on the graph.<br>A clone that is not shown on any graph is spatially separated from all other clones on the sample.<br>", node_1," variants: ", paste(clone_list[node_1], collapse=", "))
            clone_list_names <- names(clone_list)
            for (node in new_node_df$name) {
                if ((node != node_1) & (node %in% clone_list_names)) {
                    caption <- paste0(caption,'<br>', node," variants: ", paste(clone_list[[node]], collapse=", "))
                }
            }
            # Plot the graphs.
            if (!(opt$no_plots)) {
                if (valid_tree) {
                    # Put this in a try block because I haven't tested if the graph forms a large loop structure which can't be plotted with layout = 'tree'
                    FN_error <- FALSE
                    tryCatch( {
                        print("Clone regions might form a heirachical tree graph. Attempting to plot a dendrogram graph.")
                        p1 <- ggraph(node_graph, layout = 'tree') +
                            geom_edge_diagonal(start_cap = circle(0.25, 'cm'),
                                               end_cap = circle(0.25, 'cm'),
                                               arrow = grid::arrow(angle = 30, length = unit(0.25, "cm"),
                                                                   ends = "last", type = "closed")) +
                            geom_node_point(aes(colour = name)) + 
                            geom_node_text(aes(label = name)) +  
                            # coord_fixed(ratio=1) +
                            # don't include caption when testing since it relies on stuff outside the node/edge block.
                            labs(title = 'Clone region Dendrogram',
                                 caption = caption) +
                            theme_classic() +
                            theme(axis.text.x = element_text(color = "black"),
                                axis.text.y = element_text(color = "black"),
                                axis.line.x = element_line(color="black", linewidth = 0.5),
                                axis.line.y = element_line(color="black", linewidth = 0.5),
                                axis.title = element_text(colour = "black",size=12),
                                axis.ticks = element_line(color = "black"),
                                panel.grid.major = element_blank(),
                                panel.grid.minor = element_blank(),
                                panel.background = element_blank(),
                                panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                                # aspect.ratio=1,
                                plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                                # plot.title = element_textbox_simple(colour = "black", hjust = 2, vjust=0),
                                plot.caption = element_textbox(color="black", size=6))
                                # plot.subtitle = element_textbox(color='black'))
                        pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,'_clone_region_graph_',gr,'_heirarchal.pdf'), useDingbats = F, height = 4, width = 10)
                        print(p1)
                        dev.off()
                    },
                    error=function(e) {
                        cat(paste0('[ERROR]: Unable to plot tree graph for network ',gr, '. Only generating network igraph plot.'))
                        print(e)
                        FN_error <<- TRUE # global assignment operator since we need to use this to check if an error occurred to go to the next part
                    }) 
                    if (FN_error) {
                        tryCatch( {
                            dev.off() # in case the prior try block opened a PDF device make sure that it is closed and then remove it.
                            file.remove(paste0(out_dir,"/",trial_dir,"/",opt$sample,'_clone_region_graph_',gr,'_heirarchal.pdf'))
                        },
                        error=function(e) {
                            # do nothing if this fails 
                            # because it means the pdf device was never opened and no file was generated so we are safe to proceed.
                        })
                    }
                }
            }
            # this can handle bi-directional edges and larger loop structures in the graph. 
            # The labels will still sometimes overlap the edges of the graph but you can use the node colors in the legend to identify them.
            # Use set.seed(1) for plotting. For set.seed(1234) makes the results of plotting clone regions for HT260C1 look like a flat line that is covered by the x-axis.
            if (!(opt$no_plots)) {
                set.seed(1) # same seed as at the beginning.
                p1 <- ggraph(node_graph, layout = 'igraph', algorithm = 'nicely') + 
                    geom_edge_link(start_cap = circle(0.25, 'cm'),
                                   end_cap = circle(0.25, 'cm'),
                                   arrow = grid::arrow(angle = 30, length = unit(0.25, "cm"),
                                                       ends = "last", type = "closed")) +
                    geom_node_point(aes(colour = name)) + 
                    geom_node_text(aes(label = name),
                                   check_overlap = TRUE,
                                   repel = TRUE) +
                    coord_fixed(ratio=1) +
                    labs(title = paste0('Clone region igraph'),
                         caption = caption) +
                    theme_classic() +
                    theme(axis.text.x = element_text(color = "black"),
                          axis.text.y = element_text(color = "black"),
                          axis.line.x = element_line(color="black", linewidth = 0.5),
                          axis.line.y = element_line(color="black", linewidth = 0.5),
                          axis.title = element_text(colour = "black",size=12),
                          axis.ticks = element_line(color = "black"),
                          panel.grid.major = element_blank(),
                          panel.grid.minor = element_blank(),
                          panel.background = element_blank(),
                          panel.border = element_rect(colour = "black", fill=NA, linewidth=2),
                          # aspect.ratio=1,
                          plot.title=element_text(size=12, hjust=0.5, face="bold", colour="black", vjust=1),
                          # plot.title = element_textbox_simple(colour = "black", hjust = 2, vjust=0),
                          plot.caption = element_textbox(color="black", size=6))# ,
                          # plot.subtitle = element_textbox(color='black'))
                pdf(paste0(out_dir,"/",trial_dir,"/",opt$sample,'_clone_region_',gr,'_igraph.pdf'), useDingbats = F, height = 4, width = 10)
                set.seed(1)
                print(p1)
                dev.off()
                # switch back to the normal seed I use for everything else.
                set.seed(1234)
            }
        }
        print("Refer to the following files for the clone region edge list: ")
        print(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_observed_clone_graph.rds"))
        print(paste0(out_dir, "/", trial_dir, "/", opt$sample, "_simulated_clone_graph.rds"))
        print("Seed used to generate the igraph: set.seed(1). Sometimes a given seed will result in a plot that looks really weird. If that is the case. Read in the rds files ending in ... and run the script from the part with the comment: 'Node-Edge graph plotting' manually (copy/paste it into a notebook or terminal) but try using a different seed. Re-running the entire script on it's own will not result in the igraph plots looking different unless a different seed is used immediately before the ggraph igraph is plotted.")
    }
} else {
    print("[INFO]: Only 1 variant evaluated. Mutation clonal assignment and region detection not possible. Proceeding without evaluating clone region relationships.")
}







print("FINISHED!")
sink()
