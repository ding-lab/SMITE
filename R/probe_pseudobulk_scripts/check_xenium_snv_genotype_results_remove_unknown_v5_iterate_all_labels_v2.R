# cells
library(Seurat)
library(tidyverse)
library(optparse)
library(epitools)
library(effectsize)
set.seed(1234)
# Rscript /diskmnt/Projects/Users/austins2/tools/xenium_snvs/check_xenium_snv_genotype_results.R \
# -i /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.0.1_v2/S19-12431-A1U1//S19-12431-A1U1_processed.rds \
# -o /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.0.1_v2/S19-12431-A1U1/ \
# -c /diskmnt/Projects/HTAN_analysis_2/PDAC/xenium/individual_object/seurat_5.0.1_v2/S19-12431-A1U1/S19-12431-A1U1_cell_type_individual.tsv \
# -v /diskmnt/Projects/Users/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_variant_allele_probes.tsv \
# -r /diskmnt/Projects/Users/austins2/tools/xenium_snvs/Xenium_SNV_panel_v1_Z3DKDB_reference_allele_probes.tsv \
# -s S19-12431-A1U1
# -u Necrosis
# -l individual_cell_types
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
    # make_option(c("-t", "--tumor_cell_label"),
    #             type="character",
    #             default="Tumor,Cancer,Cancer cells,Cancer cells proliferating,PC,ITPN,Tumor_proliferating,Tumor_Proliferative",
    #             help="comma separated list of neoplastic cell labels in the object. All cells with these labels will be included in the 'Cancer_cell' label in the contingency table.",
    #             metavar="character"),
    make_option(c("-u", "--unknown_cell_label"),
                type="character",
                default="",
                help="comma separated list of unknown/necrotic cell labels in the object. All cells with these labels will be excluded completely from the contingency table and significance testing calculations.",
                metavar="character"),
    make_option(c("-l", "--label_name"),
                type="character",
                default="label_name",
                help="name of catecory/cell type label that is being provided with the -c flag that the output file name will contain.",
                metavar="character")
);
# read the inputs and create the outdir
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
obj <- readRDS(opt$input)
cell_types <- read.table(opt$cell_types, header = T, sep = '\t')
out_dir <- paste0(opt$output,"/")
dir.create(out_dir, showWarnings = F, recursive = T)
#tumor_cell_labels <- opt$tumor_cell_label
#tumor_cell_labels <- unlist(strsplit(tumor_cell_labels, ","))
unknown_labels <- opt$unknown_cell_label
unknown_labels <- unlist(strsplit(unknown_labels, ","))
setwd(out_dir)
variant_alleles <- read.table(opt$variant_alleles,sep='\t',header=F)
#print(variant_alleles)
reference_alleles <- read.table(opt$reference_alleles,sep='\t',header=F)
out_sink <- file(paste0(out_dir,opt$sample,"_genotyping_results.txt"), open = "wt")
sink(file = out_sink, append = FALSE, type = "output", split = TRUE)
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
obj <- subset(obj, subset = cell_type %in% retain_cell_types)
#print("proceeding with just the following cell types:")
#print(unique(obj$cell_type))
assay_list <- Assays(obj)
print("assay list:")
print(assay_list)
# assays_with_snv_probes <- c()
#print("variant_alleles[1,'V1']")
#print(variant_alleles[1,'V1'])
for (assay in assay_list) {
    DefaultAssay(obj) <- assay
    feature_vector <- Features(obj, assay = assay)
    #print("feature_vector")
    #print(feature_vector)
    if (variant_alleles[1,1] %in% feature_vector) {
        # assays_with_snv_probes <- c(assays_with_snv_probes, assay)
        assay_with_snv_probes <- assay
    }
}
print("assays with snv probes:")
print(assay_with_snv_probes)

labels_vector <- sort(unique(obj@meta.data[,"cell_type"]))
number_of_labels <- length(labels_vector)
# for (assay in assays_with_snv_probes) {
number_of_variants <- length(variant_alleles[,"V1"])
# statistics_table_results <- data.frame(Variant.probe.name = sort(rep(variant_alleles[,"V1"], times = number_of_labels)),
#                                        Reference.probe.name = sort(rep(reference_alleles[,"V1"], times = number_of_labels)),
#                                        Number.of.cancer.cells.with.the.variant.probe = rep(NA, number_of_variants*number_of_labels),
#                                        Number.of.cancer.cells.with.the.reference.probe = rep(NA, number_of_variants*number_of_labels),
#                                        Number.of.non.cancer.cells.with.the.variant.probe = rep(NA, number_of_variants*number_of_labels),
#                                        Number.of.non.cancer.cells.with.the.reference.probe = rep(NA, number_of_variants*number_of_labels),
#                                        Chi.square.p.value = rep(NA, number_of_variants*number_of_labels),
#                                        proportion.test.value.1..Proportion.of.cancer.cells.with.at.least.one.variant.allele.out.of.total.number.of.cancer.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels),
#                                        proportion.test.value.2..Proportion.of.normal.cells.with.at.least.one.variant.allele.out.of.total.number.of.normal.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels),
#                                        Proportion.test.95CI.low = rep(NA, number_of_variants*number_of_labels),
#                                        Proportion.test.95CI.high = rep(NA, number_of_variants*number_of_labels),
#                                        Proportion.test.p.value = rep(NA, number_of_variants*number_of_labels),
#                                        fisher.oddsratio = rep(NA, number_of_variants*number_of_labels),
#                                        bonferroni.corrected.chisq.test.pval = rep(NA, number_of_variants*number_of_labels),
#                                        bonferroni.corrected.prop.test.pval = rep(NA, number_of_variants*number_of_labels),
#                                        label.group = rep(sort(labels_vector), times = number_of_variants),
#                                        row.names = c(1:(number_of_variants*number_of_labels)))

statistics_table_results <- data.frame(Variant.probe.name = sort(rep(variant_alleles[,"V1"], times = number_of_labels)),
                                       Reference.probe.name = sort(rep(reference_alleles[,"V1"], times = number_of_labels)),
                                       label.group = rep(sort(labels_vector), times = number_of_variants),
                                       Number.of.cancer.cells.with.the.variant.probe = rep(NA, number_of_variants*number_of_labels),
                                       Number.of.cancer.cells.with.the.reference.probe = rep(NA, number_of_variants*number_of_labels),
                                       Number.of.non.cancer.cells.with.the.variant.probe = rep(NA, number_of_variants*number_of_labels),
                                       Number.of.non.cancer.cells.with.the.reference.probe = rep(NA, number_of_variants*number_of_labels),
                                       total.number.of.cancer.cells.with.either.variant.site.probe = rep(NA, number_of_variants*number_of_labels),
                                       total.number.of.normal.cells.with.either.variant.site.probe = rep(NA, number_of_variants*number_of_labels),
                                       proportion.test.value.1..Proportion.of.cancer.cells.with.at.least.one.variant.allele.out.of.total.number.of.cancer.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels), # proportion.test.value.1..Proportion.of.cancer.cells.with.at.least.one.variant.allele.out.of.total.number.of.cancer.cells.with.variant.site.probe # true positive rate
                                       proportion.test.value.2..Proportion.of.normal.cells.with.at.least.one.variant.allele.out.of.total.number.of.normal.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels), # proportion.test.value.2..Proportion.of.normal.cells.with.at.least.one.variant.allele.out.of.total.number.of.normal.cells.with.variant.site.probe
                                       Proportion.of.cancer.cells.with.only.reference.allele.out.of.total.number.cancer.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels), # new
                                       Proportion.of.normal.cells.with.only.reference.allele.out.of.total.number.normal.cells.with.variant.site.probe = rep(NA, number_of_variants*number_of_labels), # new
                                       # false.positive.rate.across.all.normal.cells.in.sample..sample.specific = rep(NA, number_of_variants*number_of_labels), # don't do this at the individual sample level as it is mis-representative. not every cancer population has every mutation
                                       # false.negative.rate.across.all.cancer.cells.in.sample..sample.specific = rep(NA, number_of_variants*number_of_labels), # don't do this at the individual sample level as it is mis-representative. not every cancer population has every mutation
                                       Chi.square.p.value = rep(NA, number_of_variants*number_of_labels),
                                       Proportion.test.95CI.low = rep(NA, number_of_variants*number_of_labels),
                                       Proportion.test.95CI.high = rep(NA, number_of_variants*number_of_labels),
                                       Proportion.test.p.value = rep(NA, number_of_variants*number_of_labels),
                                       fisher.oddsratio = rep(NA, number_of_variants*number_of_labels), 
                                       fisher.oddsratio.95CI.low = rep(NA, number_of_variants*number_of_labels), # new 
                                       fisher.oddsratio.95CI.high = rep(NA, number_of_variants*number_of_labels), # new
                                       pearsons.phi.effectsize = rep(NA, number_of_variants*number_of_labels), # new
                                       pearsons.phi.effectsize.95CI.low = rep(NA, number_of_variants*number_of_labels), # new
                                       pearsons.phi.effectsize.95CI.high = rep(NA, number_of_variants*number_of_labels), # new
                                       bonferroni.corrected.chisq.test.pval = rep(NA, number_of_variants*number_of_labels),
                                       bonferroni.corrected.prop.test.pval = rep(NA, number_of_variants*number_of_labels),
                                       total.number.of.cells.in.group.in.sample = rep(NA, number_of_variants*number_of_labels), # new
                                       total.number.of.cells.not.in.group.in.sample = rep(NA, number_of_variants*number_of_labels), # new
                                       total.number.of.cells.in.sample.after.low.quality.removed = rep(NA, number_of_variants*number_of_labels),
                                       row.names = c(1:(number_of_variants*number_of_labels)))
# rename the label.group column with the label_name variable
col_names <- colnames(statistics_table_results)
col_names[3] <- opt$label_name
colnames(statistics_table_results) <- col_names
label_name <- opt$label_name
print(paste0("SNV probes found in ",assay_with_snv_probes," assay. Currently testing ",assay_with_snv_probes," assay."))
assay_class = class(obj[[assay_with_snv_probes]])
if (assay_class == "Assay5") {
    #print(1)
    counts_df <- t(as.matrix(GetAssayData(object = obj, assay = assay_with_snv_probes, layer = "counts")))
    counts_df <- as.data.frame(counts_df)
    #print(counts_df[1:5,1:5])
} else {
    counts_df <- as.data.frame(t(as.matrix(GetAssayData(object = obj, assay = assay_with_snv_probes, slot = "counts"))))
}
for (label in labels_vector) {
    tumor_cell_labels = c(label)
    for (i in 1:length(variant_alleles[,"V1"])) {
        variant_key <- variant_alleles[i,'V1']
        wt_key <- reference_alleles[i,'V1']
        print(label)
        print(variant_key)
        print(wt_key)
        alt_tmp <- as.data.frame(counts_df[ ,variant_key], row.names=rownames(counts_df))
        wt_tmp <- as.data.frame(counts_df[ ,wt_key], row.names=rownames(counts_df))
        obj <- AddMetaData(object = obj, metadata = alt_tmp, col.name = paste0(variant_key,"_",assay_with_snv_probes,"_count"))
        obj <- AddMetaData(object = obj, metadata = wt_tmp, col.name = paste0(wt_key,"_",assay_with_snv_probes,"_count"))
        obj@meta.data[paste0(variant_key,"_",assay_with_snv_probes,"_call")] <- NA
        obj@meta.data[paste0(variant_key,"_",assay_with_snv_probes,"_call")][obj@meta.data[paste0(wt_key,"_",assay_with_snv_probes,"_count")] > 0] <- "WT"
        obj@meta.data[paste0(variant_key,"_",assay_with_snv_probes,"_call")][obj@meta.data[paste0(variant_key,"_",assay_with_snv_probes,"_count")] > 0] <- "ALT"
        obj$tumor_cell_call <- "Normal_cell" # compress the cell type labels to just normal or tumor
        #obj$tumor_cell_call[obj$cell_type %in% c("Tumor","Cancer","Cancer cells","Cancer cells proliferating","PC","ITPN","Tumor_proliferating","Tumor_Proliferative")] <- "Cancer_cell" # compress the cell type labels to just normal or tumor
        obj$tumor_cell_call[obj$cell_type %in% tumor_cell_labels] <- "Cancer_cell" # compress the cell type labels to just normal or tumor
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "total.number.of.cancer.cells.in.sample"] <- sum(obj$tumor_cell_call == "Cancer_cell")
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "total.number.of.normal.cells.in.sample"] <- sum(obj$tumor_cell_call == "Normal_cell")
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "total.number.of.cells.in.sample.after.low.quality.removed"] <- sum(obj$tumor_cell_call == "Normal_cell") + sum(obj$tumor_cell_call == "Cancer_cell")
        #data <- table(obj@meta.data$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")])
        data <- data.frame( ALT = c(0,0), # Cancer_cell, Normal_Cell
                            WT = c(0,0), # Cancer_cell, Normal_Cell
                            row.names = c("Cancer_cell", "Normal_cell"))
        data["Cancer_cell","ALT"] <- length(obj@meta.data[ (obj@meta.data$tumor_cell_call == "Cancer_cell") & (obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")] == "ALT") & (!(is.na(obj@meta.data$tumor_cell_call))) & (!(is.na(obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")]))), 'cell_type' ])
        data["Cancer_cell","WT"] <- length(obj@meta.data[ (obj@meta.data$tumor_cell_call == "Cancer_cell") & (obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")] == "WT" ) & (!(is.na(obj@meta.data$tumor_cell_call))) & (!(is.na(obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")]))) , 'cell_type' ])
        data["Normal_cell","ALT"] <- length(obj@meta.data[ (obj@meta.data$tumor_cell_call == "Normal_cell") & (obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")] == "ALT" ) & (!(is.na(obj@meta.data$tumor_cell_call))) & (!(is.na(obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")]))) , 'cell_type' ])
        data["Normal_cell","WT"] <- length(obj@meta.data[ (obj@meta.data$tumor_cell_call == "Normal_cell") & (obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")] == "WT" ) & (!(is.na(obj@meta.data$tumor_cell_call))) & (!(is.na(obj@meta.data[, paste0(variant_key,"_",assay_with_snv_probes,"_call")]))) , 'cell_type' ])
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Number.of.cancer.cells.with.the.variant.probe"] <- data["Cancer_cell","ALT"]
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Number.of.cancer.cells.with.the.reference.probe"] <- data["Cancer_cell","WT"]
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Number.of.non.cancer.cells.with.the.variant.probe"] <- data["Normal_cell","ALT"]
        statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Number.of.non.cancer.cells.with.the.reference.probe"] <- data["Normal_cell","WT"]
        if ((sum(counts_df[ ,variant_key]) > 0) & (sum(counts_df[ ,wt_key]) >0)) {
            if (("Normal_cell" %in% rownames(data)) & ("Cancer_cell" %in% rownames(data))) {
                if ((sum(data["Normal_cell",]) !=0) & (sum(data["Cancer_cell",]) !=0)) {
                    print(data)
                    variant_chisq_test1 <- chisq.test(data, simulate.p.value=TRUE, correct=FALSE)
                    #variant_chisq_test2 <- chisq.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=TRUE, correct=FALSE)
                    print("simulate.p.value=TRUE, correct=FALSE")
                    print(variant_chisq_test1)
                    #print("simulate.p.value=TRUE, correct=FALSE")
                    #print(variant_chisq_test2)
                    #variant_chisq_test <- chisq.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=FALSE, correct=FALSE)
                    #print("simulate.p.value=FALSE, correct=FALSE")
                    #print(variant_chisq_test)
                    #variant_chisq_test <- chisq.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=FALSE, correct=TRUE)
                    #print("simulate.p.value=FALSE, correct=TRUE")
                    #print(variant_chisq_test)
                    #variant_fisherexact_test <- fisher.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=FALSE)#,alternative="greater")
                    #print("simulate.p.value=FALSE")#, "alternative=greater")
                    #print(variant_fisherexact_test)
                    x <- data[,'ALT']
                    #print(x)
                    n <- rowSums(data)
                    #print(n)
                    variant_prop_test <- prop.test(x, n , alternative = "greater", correct = FALSE) 
                    print("prop_test alternative=greater")
                    print(variant_prop_test)
                    #variant_fisherexact_test <- fisher.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=FALSE,alternative="less")
                    #print("simulate.p.value=FALSE", "alternative=less")
                    #print(variant_fisherexact_test)
                    #variant_fisherexact_test <- fisher.test(obj$tumor_cell_call, obj@meta.data[,paste0(variant_key,"_",assay_with_snv_probes,"_call")], simulate.p.value=FALSE,alternative="two.sided")
                    #print("simulate.p.value=FALSE", "alternative=two.sided")
                    #print(variant_fisherexact_test)
                    oddsratio.out = oddsratio(as.matrix(data), method = "fisher")
                    print("Odds ratio")
                    print(oddsratio.out)
                    phi.effectsize <- phi(as.matrix(data), digits = 3)
                    print("Effect size (Pearson's phi)")
                    print(phi.effectsize)
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'proportion.test.value.1..Proportion.of.cancer.cells.with.at.least.one.variant.allele.out.of.total.number.of.cancer.cells.with.variant.site.probe'] <- variant_prop_test$estimate[1][[1]]
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'proportion.test.value.2..Proportion.of.normal.cells.with.at.least.one.variant.allele.out.of.total.number.of.normal.cells.with.variant.site.probe'] <- variant_prop_test$estimate[2][[1]]
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Proportion.of.cancer.cells.with.only.reference.allele.out.of.total.number.cancer.cells.with.variant.site.probe"] <- data["Cancer_cell","WT"] / (data["Cancer_cell","ALT"] + data["Cancer_cell","WT"]) #false.negative.rate if the sample actually has the mutation
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), "Proportion.of.normal.cells.with.only.reference.allele.out.of.total.number.normal.cells.with.variant.site.probe"] <- data["Normal_cell","WT"] / (data["Normal_cell","ALT"] + data["Normal_cell","WT"]) #true.negative.rate if the sample actually has the mutation
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'Chi.square.p.value'] <- variant_chisq_test1$p.value
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'Proportion.test.p.value'] <- variant_prop_test$p.value
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'bonferroni.corrected.chisq.test.pval'] <- p.adjust(variant_chisq_test1$p.value, method = "bonferroni", n = number_of_variants)
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'bonferroni.corrected.prop.test.pval'] <- p.adjust(variant_prop_test$p.value, method = "bonferroni", n = number_of_variants)
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'Proportion.test.95CI.low'] <- variant_prop_test$conf.int[1]
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'Proportion.test.95CI.high'] <- variant_prop_test$conf.int[2]
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'fisher.oddsratio'] <- oddsratio.out$Odds_ratio
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'fisher.oddsratio.95CI.low'] <- oddsratio.out$CI_low
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'fisher.oddsratio.95CI.high'] <- oddsratio.out$CI_high
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'pearsons.phi.effectsize'] <- phi.effectsize$phi_adjusted
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'pearsons.phi.effectsize.95CI.low'] <- phi.effectsize$CI_low
                    statistics_table_results[((statistics_table_results$Variant.probe.name == variant_key) & (statistics_table_results[,label_name] == label)), 'pearsons.phi.effectsize.95CI.high'] <- phi.effectsize$CI_high
                } else {
                    print(paste0(sum(data[ "Cancer_cell",])," counts of the alternate and wildtype allele were detected unable to run a chi-square or proportion test"))
                    print(paste0(sum(data[ "Normal_cell",])," counts of the alternate and wildtype allele were detected unable to run a chi-square or proportion test"))
                    print(paste0(sum(data["Cancer_cell","ALT"])," counts of the alternate allele in Cancer cells were detected unable to run a chi-square or proportion test"))
                    print(paste0(sum(data["Normal_cell","ALT"])," counts of the alternate allele Normal cells were detected unable to run a chi-square or proportion test"))
                    print(paste0(sum(data["Cancer_cell","WT"])," counts of the wildtype allele in Cancer cells were detected unable to run a chi-square or proportion test"))
                    print(paste0(sum(data["Normal_cell","WT"])," counts of the wildtype allele Normal cells were detected unable to run a chi-square or proportion test"))
                }
            } else {
                if ("Normal_cell" %in% rownames(data)) {
                    print("No counts of either allele in cancer cells ",sum(data["Normal_cell","ALT"])," counts of the alternate allele in Normal cells ",sum(data["Normal_cell","WT"])," counts of the wildtype allele in Normal cells were detected unable to run a chi-square or proportion test")
                } else {
                    print("No counts of either allele in Normal cells ",sum(data["Cancer_cell","ALT"])," counts of the alternate allele in Normal cells ",sum(data["Cancer_cell","WT"])," counts of the wildtype allele in Cancer cells were detected unable to run a chi-square or proportion test")
                }
            }
        } else {
            print(paste0(sum(counts_df[ ,variant_key])," counts of the alternate allele were detected unable to run a chi-square or proportion test"))
            print(paste0(sum(counts_df[ ,wt_key])," counts of the wildtype allele were detected unable to run a chi-square or proportion test"))
        }
    }
    statistics_table_results$fisher.oddsratio[is.infinite(statistics_table_results$fisher.oddsratio)] = NA
    write.table(statistics_table_results, paste0(out_dir, opt$sample,"_iterative_",opt$label_name,"_probe_specificity_table.csv"),quote=F,sep=',')
}
# }
sink()
# sink()
close(out_sink)
write.table(obj@meta.data,paste0(out_dir,opt$sample,"_genotyping_metadata.tsv"),quote=F,sep='\t')
