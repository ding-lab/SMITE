library(Seurat)
library(tidyverse)
library(future)
# library(scCustomize) # forgot to add this package to my docker image: austins2/seurat:v5.0.1_20260409
library(ggrastr)
library(optparse)
library(data.table)
set.seed(1234)
options(Seurat.object.assay.version = "v5")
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
# alternative is to skip the spline estimation 
options(expressions=500000) # this is aggressive but can help to mitigate if you get an error like: "Error: C stack usage  7973716 is too close to the limit"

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
    make_option(c("-c", "--cell_label_file"),
                type="character",
                default="", 
                help="path to tsv file with cell types for the object. All cells must have a cell type. the cell barcode needs to be the first column. the cell type needs to be the second column. The columns need to have a header.",
                metavar="character"),
    make_option(c("-l", "--label_name"),
                type="character",
                default="", 
                help="name of the metadata column that degs are to be calculated on",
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
                help="name of the sample. Output file names will contain the sample name.",
                metavar="character"),
    make_option(c("-t", "--baysor_vspp_file"),
                type="character",
                default="",
                help="path to tsv file containing the re-allocated variant site probe pair (VSPP) alleles counts following baysor that will be added to the object. Variant and reference probe names must be the column names. Cell barcodes must be in the row names. VSPP names must match those in the files provided by the `--variant_alleles` and `--reference_allele` labels.",
                metavar="character"),
    make_option(c("-m","--marker_table"),
                type="character",
                default="/storage1/fs1/dinglab/Active/Projects/austins2/tools/katmai_tools_backup/20251015/tools/markers/Cell_state_markers_PDAC_xen_377_hmulti_with_SNV_v20241113.txt",
                help="path to tsv file containing marker genes for dotplot. File must have at least 2 columns: 'Gene_set' (containing the cell type/state) and 'Gene' (containing the genes expressed in that state)",
                metavar="character")
)
opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser)

options(Seurat.object.assay.version = "v5")

out_dir <- paste0(opt$output, "/", opt$sample, "/")
run_dir <- opt$output
dir.create(run_dir)
dir.create(paste0(out_dir))
out_sink <- file(paste0(out_dir, "/", opt$sample, "_cell_marker_eval_log.txt"), open = "wt")
sink(file = out_sink, append = FALSE, type = c("output", "message"), split = TRUE)

print(opt)

ReadCSV = function(tsv_file) {
    # We need to filter out header lines beginning with '#';
    # however, the standard 'fread("grep ...")' causes issues with the default [gatk] Docker container, so we use a temporary file.
    # See https://github.com/broadinstitute/gatk/issues/4140.
    temp_file = tempfile() # if you are running this inside a docker container with the tmp folder mapped to a different system volume where to docker user does not have write access or with permission of the container so that the user does not have write access to the tmp folder then this will fail. You can sometimes avoid this by doing the following with your docker run commands: docker run -it -u $(id -u):$(id -g) <docker_repo/image:tag_goes_here>
    system(sprintf('grep -v ^# "%s" > %s', tsv_file, temp_file))
    return_table <- suppressWarnings(fread(temp_file, sep=",", stringsAsFactors=FALSE, header=TRUE, check.names=FALSE, data.table=FALSE, showProgress=FALSE, verbose=FALSE))
    # this section of if statement allows me to check if the file is a tsv, csv, or spaces separated file. In the event that the file only has one column and no field separators then it will still return a 1 column dataframe.
    if (ncol(return_table) == 1) {
        # this is here in case someone provides a tsv instead of a csv.
        return_table <- suppressWarnings(fread(temp_file, sep="\t", stringsAsFactors=FALSE, header=TRUE, check.names=FALSE, data.table=FALSE, showProgress=FALSE, verbose=FALSE))
    }
    if (ncol(return_table) == 1) {
        # on the off chance that someone is using a file with values separated by spaces then include this here. I don't expect this to every actually be needed.
        return_table <- suppressWarnings(fread(temp_file, sep=" ", stringsAsFactors=FALSE, header=TRUE, check.names=FALSE, data.table=FALSE, showProgress=FALSE, verbose=FALSE))
    }
    file.remove(temp_file)
    return(return_table)
}

eval_ref = FALSE
if (opt$reference_alleles != ''){
    reference_alleles <- read.table(opt$reference_alleles, sep='\t',header=F)
    colnames(reference_alleles) <- c("ref")
    num_ref <- length(reference_alleles[,"ref"])
    eval_ref = TRUE
}
eval_var = FALSE
if (opt$variant_alleles != ''){
    variant_alleles <- read.table(opt$variant_alleles, sep="\t",header=F)
    colnames(variant_alleles) <- c("var")
    num_var <- length(variant_alleles[,"var"])
    eval_var = TRUE
}

sample_ID <- opt$sample

obj <- readRDS(opt$input)
marker_table <- opt$marker_table

cell_label_file <- opt$cell_label_file
label_name <- opt$label_name
if (cell_label_file == '') {
    unified_subcluster_ident = "seurat_clusters"
    label_name = 'seurat_clusters'
} else {
    if (label_name == '') {
        unified_subcluster_ident = 'cell_label'
        label_name = 'cell_label'
    } else {
        unified_subcluster_ident = label_name
    }
    labels_table <- ReadCSV(cell_label_file)
    colnames(labels_table) <- c("barcode", label_name)
    rownames(labels_table) <- labels_table$barcode
    labels_table$barcode <- NULL
    obj <- AddMetaData(obj, labels_table)
    Idents(obj) <- label_name
}


if (opt$baysor_vspp_file != '') {
    print('Table of VSPP counts across cells prior to VSPP assignment:')
    print(table(obj$nFeature_Xenium.with.snvs))
    vspp_df <- read.table(opt$baysor_vspp_file, sep='\t', header=T, row.names=1, check.names=FALSE)
    barcode_whitelist <- Cells(obj)
    vspp_df <- vspp_df[rownames(vspp_df) %in% barcode_whitelist,]
    vspps <- Features(obj, assay='Xenium.with.snvs')
    print(dim(vspp_df))
    empty_cells <- barcode_whitelist[!(barcode_whitelist %in% rownames(vspp_df))]
    empty_df <- as.data.frame(matrix(0, nrow=length(empty_cells), ncol=length(vspps)))
    colnames(empty_df) <- colnames(vspp_df)
    rownames(empty_df) <- empty_cells
    vspp_df <- rbind(vspp_df, empty_df)
    print(sum(colnames(vspp_df) %in% vspps) == length(vspps)) # should print TRUE
    print(sum(barcode_whitelist %in% rownames(vspp_df)) == length(barcode_whitelist)) # should print TRUE
    vspp_matrix <- as.matrix(vspp_df)
    head(order(rownames(vspp_matrix), decreasing=T))
    vspp_matrix <- vspp_matrix[order(rownames(vspp_matrix), decreasing=F),]
    col_order <- lapply(colnames(vspp_matrix), FUN=function(v) {
        which(vspps == v)
    })
    col_order <- unlist(col_order)
    vspp_matrix <- vspp_matrix[,col_order]
    print(all(Cells(obj) == rownames(vspp_matrix))) # should print TRUE
    print(all(Features(obj, assay='Xenium.with.snvs') == colnames(vspp_matrix))) # should print TRUE
    vspp_matrix <- t(vspp_matrix)
    obj[['Xenium.with.snvs']] <- SeuratObject::CreateAssay5Object(counts = vspp_matrix)
    obj@meta.data[,'nFeature_Xenium.with.snvs'] <- colSums(vspp_matrix > 0)
    obj@meta.data[,'nCount_Xenium.with.snvs'] <- colSums(vspp_matrix)
    saveRDS(obj, paste0(out_dir,"/",sample_ID,"_processed.rds"))
}

print('Evaluating counts across all provided cell clusters/types/labels')
sample_feature_summary <- summary(obj@meta.data[, "nFeature_Xenium"])
print(sample_feature_summary)
labels_vec <- sort(unique(obj@meta.data[,label_name]))
labels_with_low_coverage <- c()
for (label in labels_vec) {
    label_feature_summary <- summary(obj@meta.data[obj@meta.data[label_name] == label, "nFeature_Xenium"])
    # print(label)
    # print(label_feature_summary)
    if (label_feature_summary[[5]] < sample_feature_summary[[2]]) {
        print(paste0(label_name," with low nFeature coverage: ",label))
        print(label_feature_summary)
        labels_with_low_coverage <- c(labels_with_low_coverage, label)
    }
}
print(paste0(label_name," with low nFeature coverage: ", paste(labels_with_low_coverage, collapse=", ")))
sample_count_summary <- summary(obj@meta.data[, "nCount_Xenium"])
print(sample_count_summary)
label_counts_df <- data.frame(low = rep(NA, 1),
                              first_quartile = rep(NA, 1),
                              median = rep(NA, 1),
                              mean = rep(NA, 1),
                              third_quartile = rep(NA, 1),
                              maximum = rep(NA, 1),
                              PC_num = rep(NA, 1),
                              cluster = rep(NA, 1))
label_counts_df[1, "low"] <- sample_count_summary[1]
label_counts_df[1, "first_quartile"] <- sample_count_summary[2]
label_counts_df[1, "median"] <- sample_count_summary[3]
label_counts_df[1, "mean"] <- sample_count_summary[4]
label_counts_df[1, "third_quartile"] <- sample_count_summary[5]
label_counts_df[1, "maximum"] <- sample_count_summary[6]
label_counts_df[1, "label_name"] <- "sample_overall"
label_counts_df[1, "cluster"] <- "sample_overall"
labels_vec <- sort(unique(obj@meta.data[,label_name]))
labels_with_low_coverage <- c()
for (label in labels_vec) {
    # print(label)
    label_count_summary <- summary(obj@meta.data[obj@meta.data[label_name] == label, "nCount_Xenium"])
    # print(label_count_summary)
    label_row <- c(label_count_summary[1], label_count_summary[2], label_count_summary[3], label_count_summary[4], label_count_summary[5], label_count_summary[6], label_name, label)
    label_counts_df <- rbind(label_counts_df, label_row)
    if (label_count_summary[[5]] < sample_count_summary[[2]]) {
        print(paste0(label_name," with low nCount coverage: ", label))
        print(label_count_summary)
        labels_with_low_coverage <- c(labels_with_low_coverage, label)
    }
}
label_counts_df$low <- as.numeric(label_counts_df$low)
label_counts_df$first_quartile <- as.numeric(label_counts_df$first_quartile)
label_counts_df$median <- as.numeric(label_counts_df$median)
label_counts_df$mean <- as.numeric(label_counts_df$mean)
label_counts_df$third_quartile <- as.numeric(label_counts_df$third_quartile)
label_counts_df$maximum <- as.numeric(label_counts_df$maximum)
label_counts_df$LowCount_cluster <- FALSE
label_counts_df$LowCount_cluster[label_counts_df$third_quartile < label_counts_df[label_counts_df$label_name == "sample_overall", "first_quartile"]] <- TRUE
write.table(label_counts_df, paste0(out_dir,"/",sample_ID,"_table_",label_name,"_counts.tsv"),sep="\t",quote=F)

print('Plotting cluster cell clusters/labels/types')
coordinates <- Embeddings(obj, reduction = "umap.30PC")
dim_names <- colnames(coordinates)
dim_xlims <- c(floor(x = min(coordinates[, dim_names[1]])), ceiling(x = max(coordinates[, dim_names[1]])))
dim_ylims <- c(floor(min(coordinates[, dim_names[2]])), ceiling(x = max(coordinates[, dim_names[2]])))
sorted_dim_ylims <- sort(dim_ylims)
sorted_dim_xlims <- sort(dim_xlims)
x_length <- sorted_dim_xlims[2] - sorted_dim_xlims[1]
y_length <- sorted_dim_ylims[2] - sorted_dim_ylims[1]
xy_ratio <- x_length/y_length
unified_cells_to_highlight <- list()
obj$barcode <- rownames(obj@meta.data)
sc_vec <- sort(unique(as.character(obj@meta.data[, label_name])))
merge_unified_subcluster_label <- sc_vec
unified_cells_to_highlight <- list()
for (unified_subcluster_label in sc_vec) {
    print(unified_subcluster_label)
    barcodes_in_sub <- obj@meta.data[(obj@meta.data[,unified_subcluster_ident] == unified_subcluster_label),"barcode"]
    unified_cells_to_highlight[[unified_subcluster_label]] <- barcodes_in_sub
}
col_pal <- scales::hue_pal()(length(sc_vec)) # I forgot to add scCustomize to the docker image :`( sad non-varibow noises.
ordered_labels_for_plotting <- c()
for (i in 0:(length(sc_vec)-1)) {
    unified_subcluster_label <- paste0(i)
    ordered_labels_for_plotting <- c(ordered_labels_for_plotting, unified_subcluster_label)
}
unified_cells_to_highlight <- unified_cells_to_highlight[ordered_labels_for_plotting]
pdf(paste0(out_dir,"/","Dimplot_",unified_subcluster_ident,"_",sample_ID,"_highlight.pdf"),useDingbats = F, width=8, height=6)
print(rasterize(DimPlot(obj, reduction = "umap.30PC", group.by = unified_subcluster_ident, cells.highlight = unified_cells_to_highlight, cols.highlight = col_pal, sizes.highlight=0.1, label=TRUE, label.size=4, raster=FALSE), layers='Point', dpi=300))
for (i in 1:length(ordered_labels_for_plotting)) {
    unified_subcluster_label <- ordered_labels_for_plotting[i]
    print(unified_subcluster_label)
    unified_cells_to_highlight_sep <- unified_cells_to_highlight[[unified_subcluster_label]]
    col_highlight <- col_pal[i]
    print(rasterize(DimPlot(obj, reduction = "umap.30PC", group.by = unified_subcluster_ident, cells.highlight = unified_cells_to_highlight_sep, cols.highlight = col_highlight, sizes.highlight=0.1, label=TRUE, label.size=4, raster=FALSE) + labs(title = paste0("highlight ",unified_subcluster_label)), layers='Point', dpi=300))
}
dev.off()
dir.create(paste0(run_dir,"/marker_dotplots/"))
dir.create(paste0(run_dir,"/deg_calculations/"))
print('Plotting marker genes')
system(paste0("Rscript /storage1/fs1/dinglab/Active/Projects/austins2/tools/katmai_tools_backup/20251015/tools/markers/dotplot_new_metadata_PDAC_xen_377_snv_v20241113.R ",marker_table," ",paste0(run_dir,"/marker_dotplots/")," ",paste0(run_dir,"/",sample_ID,"/",sample_ID,"_processed.rds")," ",paste0(run_dir,"/",sample_ID,"/",sample_ID,"_",unified_subcluster_ident,".csv")," ",paste0(unified_subcluster_ident)))
print('Calculating differentially expressed genes')
Idents(obj) <- unified_subcluster_ident
options(future.globals.maxSize= +Inf)
plan(multicore, workers = 4)
degs <- FindAllMarkers(obj, assay='SCT', slot='data', test.use='wilcox', logfc.threshold = 0, min.pct=0.1, min.diff.pct=0.1)
plan(sequential)
degs <- degs[order(degs$avg_log2FC, decreasing=T),]
degs$cluster <- as.character(degs$cluster)
degs <- degs[order(degs$cluster,decreasing=F),] 
write.table(degs, paste0(run_dir,"/deg_calculations/",sample_ID,"_FindAllMarkers_SCT_",unified_subcluster_ident,"_",format(Sys.Date(), format = "%Y%m%d"),".tsv"),sep="\t",quote=FALSE)
system(paste0("Rscript /storage1/fs1/dinglab/Active/Projects/austins2/tools/katmai_tools_backup/20251015/tools/markers/Shared_marker_comparison_from_seurat_degs.R -i ", paste0(run_dir,"/deg_calculations/",sample_ID,"_FindAllMarkers_SCT_",unified_subcluster_ident,"_",format(Sys.Date(), format = "%Y%m%d"),".tsv")))
print('Plotting variant site probes')
if (eval_ref | eval_var) {
    DefaultAssay(obj) <- "Xenium.with.snvs"
    pdf(paste0(out_dir,"/","FeaturePlot_",sample_ID,"_ref_var_probes.pdf"), useDingbats = F,height=5, width = 5)
    if (eval_ref & eval_var) {
        variant_alleles <- variant_alleles[order(variant_alleles$var, decreasing=F),]
        print(head(variant_alleles))
        reference_alleles <- reference_alleles[order(reference_alleles$ref, decreasing=F),]
        print(head(reference_alleles))
        if (num_var == num_ref) {
            for (i in 1:num_var) {
                p1 <- rasterize(FeaturePlot(obj, slot='counts', features = variant_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
                print(p1)
                p2 <- rasterize(FeaturePlot(obj, slot='counts', features = reference_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
                print(p2)
            }
        } else {
            for (i in 1:num_ref) {
                p1 <- rasterize(FeaturePlot(obj, slot='counts', features = reference_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
                print(p1)
            }
            for (i in 1:num_var) {
                p1 <- rasterize(FeaturePlot(obj, slot='counts', features = variant_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
                print(p1)
            }
        }
    } else if (eval_ref) {
        for (i in 1:num_ref) {
            p1 <- rasterize(FeaturePlot(obj, slot='counts', features = reference_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
            print(p1)
        }
    } else if (eval_var) {
        for (i in 1:num_var) {
            p1 <- rasterize(FeaturePlot(obj, slot='counts', features = variant_alleles[i], order = T, reduction = "umap.30PC", label=F, pt.size=0.3, raster=FALSE) + coord_fixed(ratio=xy_ratio), layers="Point", dpi=300) #, max.cutoff="q10")# first generate un-rastered plot or the "order = T" argument is ignored
            print(p1)
        }
    }
    dev.off()
}

