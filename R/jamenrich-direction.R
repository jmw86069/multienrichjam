
#' Add directionality to pathway enrichment
#'
#' Add directionality to pathway enrichment
#'
#' This function uses pathway enrichment data provided as an
#' `enrichResult` object. A new column `'direction'` is added
#' with `numeric` values indicating the direction of change.
#'
#' It requires `gene_hits` with the direction of change for each gene,
#' which is used to determine the up- and down-regulated genes
#' in each gene set.
#' 
#' The `numeric` values in `gene_hits` are converted to `sign()`
#' so it only captures positive and negative directionality, and
#' does not retain scalar magnitude.
#'
#' The default equation uses the IPA "activation z-score", derived
#' conceptually from the normal approximation of a binomial test
#' with success probability 0.5. It also assumes all genes have
#' equal weight.
#' 
#' Values are symmetric around zero, emphasize larger gene counts,
#' and imply reasonable thresholds similar to a z-score. For example,
#' `|z| > 2` might be a reasonable cutoff for statistical significance,
#' and `|z| > 1` might be a reasonable threshold for relevance.
#'
#' Note that when no genes involved in enrichment are present in the
#' `gene_hits` data, the resulting directional value is expected
#' to be `NA`, which will be treated as "non-directional" in downstream
#' visualization functions.
#'
#' ## IPA z-score activation calculation
#'
#' The IPA `'Activation z-score'` uses the following formula:
#'
#' ```R
#' z <- (N_genes_up - N_genes_down) / sqrt(N_genes_up + N_genes_down)
#' ```
#' 
#' Citation for IPA formula: [Kramer 2014](https://doi.org/10.1093/bioinformatics/btt703)
#' https://doi.org/10.1093/bioinformatics/btt703,
#' as referenced: [IPA FAQ - Statistical Calculations](https://qiagen.my.salesforce-sites.com/KnowledgeBase/KnowledgeNavigatorPage?id=kA41i000000L5nQCAS&categoryName=BioX)
#'
#' @family jam enrichment functions
#'
#' @returns `enrichResult` or `gseaResult` object to match input 'x',
#'    with directional values populated into a new column
#'    defined by `dir_colname`, default 'direction'.
#'    When no genes in a gene set are present in `gene_hits` the
#'    value is `NA`.
#'    * An attribute `'genes_signed'` is added, as `numeric` vector
#'    of signs, named by `character` genes. This attribute is recognized
#'    by `multiEnrichMap()` and stored in `geneIMdirection`.
#'
#' @param x `enrichResult` or `gseaResult` used by `clusterProfiler`.
#' @param gene_hits `numeric` vector, with values `c(-1, 1)` to
#'    indicate up or down, respectively, and whose `names(gene_hits)`
#'    should match the gene symbols (or values) in
#'    `x@result$geneID` for `enrichResult`, or
#'    `x@result$core_enrichment` for `gseaResult`.
#'    If no `names(gene_hits)` match the gene values,
#'    the direction score will be populated with `NA`.
#' @param delim `character` string with delimiter used in the
#'    `enrichResult` or `gseaResult` object, default: `'/'`
#' @param dir_colname `character` string indicating the column name to
#'    create, default `'direction'`.
#' @param verbose `logical` indicating whether to print verbose output.
#' @param ... additional arguments are ignored.
#' 
#' @export
add_pathway_direction <- function(
   x,
   gene_hits,
   delim="/",
   dir_colname="direction",
   verbose=FALSE,
   ...
) {
   #
   if (inherits(x, "enrichResult")) {
      result_genes <- strsplit(x@result$geneID, delim);
   } else if (inherits(x, "gseaResult")) {
      result_genes <- strsplit(x@result$core_enrichment, delim);
      #
   }
   if (verbose > 1) {
      jamba::printDebug("add_pathway_direction(): ",
         "length(result_genes): ",
         length(result_genes));
      print(jamba::middle(result_genes, 20));
   }

   # result_genes_im <- venndir::list2im_opt(result_genes, do_sparse=FALSE)
   result_genes_im <- list2im(result_genes)

   if (is.list(gene_hits)) {
      if (length(gene_hits) > 1) {
         stop("gene_hits may be a list of length one, or a single vector.")
      }
      gene_hits <- gene_hits[[1]];
   }
   if (!is.numeric(gene_hits)) {
      gene_hits <- as.numeric(gene_hits);
   }
   if (anyNA(gene_hits)) {
      stop("gene_hits must be numeric, coercible to numeric, and must not contain NA values.")
   }

   # gene_hits_im <- venndir::list2im_value(list(hits=gene_hits), do_sparse=FALSE)
   gene_hits_im <- list2imSigned(list(hits=gene_hits), emptyValue=0)

   if (verbose > 1) {
      jamba::printDebug("add_pathway_direction(): ",
         "dim(result_genes_im):");
      print(dim(result_genes_im));
      print(head(result_genes_im[,head(colnames(result_genes_im), 10)], 3));
      jamba::printDebug("add_pathway_direction(): ",
         "dim(gene_hits_im):");
      print(dim(gene_hits_im));
      print(head(gene_hits_im, 3));
   }

   shared_genes <- intersect(
      rownames(result_genes_im),
      rownames(gene_hits_im)
   );
   result_genes_im <- result_genes_im[shared_genes, , drop=FALSE];
   gene_hits_im <- gene_hits_im[shared_genes, , drop=FALSE];

   if (verbose > 1) {
      jamba::printDebug("add_pathway_direction(): ",
         "head(shared_genes, 20):");
      print(head(shared_genes, 20));
      jamba::printDebug("add_pathway_direction(): ",
         "dim(result_genes_im):");
      print(dim(result_genes_im));
      print(head(result_genes_im[,head(colnames(result_genes_im), 10)], 3));
      jamba::printDebug("add_pathway_direction(): ",
         "dim(gene_hits_im):");
      print(dim(gene_hits_im));
      print(head(gene_hits_im, 3));
   }


   results_hits_im <- sign(as.vector(gene_hits_im) * result_genes_im);
   if (verbose) {
      jamba::printDebug("add_pathway_direction(): ",
         "head(result_genes_im):");
      print(results_hits_im[head(seq_len(nrow(results_hits_im))),
         head(seq_len(ncol(results_hits_im))), drop=FALSE]);
   }

   # calculate "direction" - DEPRECATED
   # x@result$direction <- (colSums(results_hits_im) /
   #    colSums(abs(results_hits_im)))
   # x@result$direction <- jamba::log2signed(x@result$direction,
   #    offset=1.2);

   # calculate activation z-score defined by IPA
   x@result[[dir_colname]] <- (
      colSums(results_hits_im, na.rm=TRUE) /
      sqrt(colSums(abs(results_hits_im)))
   );

   # attribute
   attr(x, "genes_signed") <- jamba::nameVector(
      as.vector(gene_hits_im[, 1]),
      rownames(gene_hits_im)
   )

   return(x)
}
