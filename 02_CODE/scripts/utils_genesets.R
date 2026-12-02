# Gene set helpers shared by Q3 (enrichment) and Q5 (ageing scores).
# Every gene set is stored as a TERM2GENE data frame: columns gs_name, gene_symbol.

# Read a gene set file of 01_DATA/genesets/ (CSV with gs_name, gene_symbol).
read_geneset_file <- function(path) {
  sets <- read.csv(path)
  unique(sets[, c("gs_name", "gene_symbol")])
}

# Convert a TERM2GENE data frame into a named list of gene vectors.
term2gene_to_list <- function(term2gene) {
  split(term2gene$gene_symbol, term2gene$gs_name)
}

# Fraction of each gene set found in the data: a set with poor coverage gives unreliable results.
geneset_coverage <- function(set_list, genes_in_data) {
  n_genes   <- lengths(set_list)
  n_present <- sapply(set_list, function(g) sum(g %in% genes_in_data))
  data.frame(gs_name = names(set_list), n_genes, n_present,
             fraction_present = round(n_present / n_genes, 2), row.names = NULL)
}
