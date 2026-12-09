# Atlas step 2b: alias -> symbol map for gene look-up (so that, e.g., IL8 finds CXCL8).
# Source: Bioconductor org.Hs.eg.db (installed locally with the study's annotation packages; NCBI
# Gene aliases and previous symbols). Only aliases that are not themselves universe symbols and that
# map to a universe symbol are kept.
# Output: data/<VER>/gene_aliases.tsv
# Run: Rscript code/02b_gene_aliases.R
local({ a <- grep("--file=", commandArgs(FALSE), value = TRUE); source(file.path(dirname(sub("--file=", "", a)), "lib_atlas.R")) })
suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Hs.eg.db) })
U <- universe()
m <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "ALIAS"), columns = "SYMBOL", keytype = "ALIAS"))
m <- as.data.table(m)[!is.na(SYMBOL) & SYMBOL %in% U & !(toupper(ALIAS) %in% toupper(U)) & ALIAS != SYMBOL]
m <- unique(m[, .(alias = toupper(ALIAS), symbol = SYMBOL)])
setorder(m, alias, symbol)
m[, source := paste0("org.Hs.eg.db ", packageVersion("org.Hs.eg.db"))]
fwrite(m, file.path(out_dir, "gene_aliases.tsv"), sep = "\t")
cat("aliases:", nrow(m), "rows,", uniqueN(m$alias), "aliases ->", uniqueN(m$symbol), "universe symbols\n")
cat("examples:", paste(m[alias %in% c("IL8", "TNFA", "CALPROTECTIN", "OSMR", "TREM1", "IL23", "IL-8")][, paste(alias, symbol, sep = "->")], collapse = ", "), "\n")
write_provenance("02b_gene_aliases")
