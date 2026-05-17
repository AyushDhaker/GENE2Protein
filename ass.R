# ============================================
# INSTALL REQUIRED PACKAGES (FIRST TIME ONLY)
# ============================================

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

options(timeout = 1000)

BiocManager::install(c(
    "ensembldb",
    "GenomicRanges",
    "EnsDb.Hsapiens.v86"
), ask = FALSE, update = FALSE)

# ============================================
# LOAD LIBRARIES
# ============================================

library(ensembldb)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)

cat("Libraries loaded successfully\n")

# ============================================
# LOAD DATABASE
# ============================================

edb <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86

cat("Database loaded successfully\n")

# ============================================
# GENE SYMBOL
# ============================================

gene_symbol <- "TTN"

# ============================================
# FETCH TRANSCRIPTS
# ============================================

cat("\n===== FETCHING TRANSCRIPTS =====\n")

transcripts_df <- transcripts(
    edb,
    filter = GeneNameFilter(gene_symbol),
    return.type = "DataFrame"
)

print(transcripts_df)

# Save transcripts CSV
write.csv(
    transcripts_df,
    file = "TTN_transcripts.csv",
    row.names = FALSE
)

cat("Transcript CSV created\n")

# ============================================
# FETCH PROTEINS
# ============================================

cat("\n===== FETCHING PROTEINS =====\n")

proteins_df <- proteins(
    edb,
    filter = GeneNameFilter(gene_symbol),
    return.type = "DataFrame"
)

print(proteins_df)

# Save proteins CSV
write.csv(
    proteins_df,
    file = "TTN_proteins.csv",
    row.names = FALSE
)

cat("Protein CSV created\n")

# ============================================
# PROTEIN TO GENOME MAPPING
# ============================================

cat("\n===== PROTEIN TO GENOME MAPPING =====\n")

protein_ids <- unique(proteins_df$protein_id)

mapping_df <- data.frame()

for (pid in protein_ids) {

    cat("Processing:", pid, "\n")

    try({

        pr <- IRanges(start = 1, end = 20)

        names(pr) <- pid

        genome_map <- proteinToGenome(
            pr,
            edb
        )

        if (length(genome_map) > 0) {

            df <- as.data.frame(genome_map)

            df$protein_id <- pid

            mapping_df <- rbind(mapping_df, df)
        }

    }, silent = TRUE)
}

print(mapping_df)

# Save mapping CSV
write.csv(
    mapping_df,
    file = "TTN_protein_genome_mapping.csv",
    row.names = FALSE
)

cat("Protein-genome mapping CSV created\n")

# ============================================
# FINAL MESSAGE
# ============================================

cat("\n=====================================\n")
cat("ASSIGNMENT COMPLETED SUCCESSFULLY\n")
cat("Generated files:\n")
cat("- TTN_transcripts.csv\n")
cat("- TTN_proteins.csv\n")
cat("- TTN_protein_genome_mapping.csv\n")
cat("=====================================\n")