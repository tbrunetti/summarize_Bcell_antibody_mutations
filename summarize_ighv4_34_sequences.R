# usage
# Rscript extract_vdj_regions_updated_refined_10272026.R \
#   --filtered_contigs_10x ~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/from_Ryan_Sheridan/10X\ pelanda_vdj\ APDS2\ July\ 2021/1_APDS2_62921_IMMB_B_cell_filtered_contig_annotations.csv \
#   --mixbcr_clones ~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/pelanda_vdj_mixcr_bcr_reanalysis_imgt_10142026/1_APDS2_62921_IMMB_B_cell_mixcr_10232026/1_APDS2_62921_IMMB_B_cell_mixcr_bcr_results_10232026.clones.tsv \
#   --outname 1_APDS2_IMMB


library(optparse)
library(tidyverse)
library(Biostrings)
library(pwalign)
data("BLOSUM62", package = "Biostrings")

option_list <- list(
  make_option(
    c("--filtered_contigs_10x"),
    type = "character",
    help = "Path to 10x filtered contigs file"
  ),
  make_option(
    c("--mixbcr_clones"),
    type = "character",
    help = "Path to MiX BCR clones file"
  ),
  make_option(
    c("--outname"),
    type = "character",
    help = "Output name (no spaces or tabs allowed)"
  )
)

parser <- OptionParser(option_list = option_list)
opt <- parse_args(parser)

# Validate required arguments
required <- c("filtered_contigs_10x", "mixbcr_clones", "outname")

for (arg in required) {
  if (is.null(opt[[arg]]) || !nzchar(opt[[arg]])) {
    stop(sprintf("Missing required argument: --%s", arg))
  }
}

# Validate outname: no spaces or tabs
if (grepl("[ \t]", opt$outname)) {
  stop("Error: --outname cannot contain spaces or tabs.")
}

# Assign variables
filtered_contig_annotations_10x = opt[["filtered_contigs_10x"]]
mixcr_detailed = opt$mixbcr_clones
outname = opt$outname

# Validate input files
if (!file.exists(filtered_contig_annotations_10x)) {
  stop("10x filtered contigs file does not exist: ", filtered_contig_annotations_10x)
}

if (!file.exists(mixcr_detailed)) {
  stop("MiX BCR clones file does not exist: ", mixcr_detailed)
}

cat("10x filtered contigs:", filtered_contig_annotations_10x, "\n")
cat("MiX BCR clones:", mixcr_detailed, "\n")
cat("Output name:", outname, "\n")

selected_vGene="IGHV4-34" # IGHV4-34
#filtered_contig_annotations_10x = read.csv("~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/from_Ryan_Sheridan/10X pelanda_vdj APDS2 July 2021/1_APDS2_62921_IMMB_B_cell_filtered_contig_annotations.csv")
filtered_contig_annotations_10x = read.csv(file = filtered_contig_annotations_10x)

#airr_annots_per_cell_10x = read.delim2(file = "~/personal-drive/Roberta_Pelanda/scRNA_SLE_patients_05022023/roberta_sle_vdj_demux_only_11132025/1_ABA_015/outs/airr_rearrangement.tsv", header = T)
#airr_annots_per_cell_mixcr = read.delim2(file = "~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/pelanda_vdj_mixcr_bcr_reanalysis_imgt_10142026/1_APDS2_62921_IMMB_B_cell_mixcr_10232026/1_APDS2_62921_IMMB_B_cell_mixcr_bcr_results_10232026.airr.tsv")
#nt_consensus_fasta = Biostrings::readDNAStringSet(filepath = "~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/APDS1 andconsensus.fasta", format = "fasta")
#mixcr_detailed = read.delim2(file = "~/personal-drive/Roberta_Pelanda/scRNA_PI3K_patients_07142022/pelanda_vdj_mixcr_bcr_reanalysis_imgt_10142026/1_APDS2_62921_IMMB_B_cell_mixcr_10232026/1_APDS2_62921_IMMB_B_cell_mixcr_bcr_results_10232026.clones.tsv")
mixcr_detailed = read.delim2(file = mixcr_detailed)

# only extract cells that have a productive VDJ sequence and have exactly 1 IGH chain
# and between 1-2 IGL chains but at least 1 and no more than 2
# produces the summary of cells and their IGH, IGL counts$c_call
# based on 10x's filtered contigs
passing_cells_df = filtered_contig_annotations_10x %>% 
  mutate(chain = stringr::str_sub(c_gene, start = 1, end = 3)) %>% # add a chain column based on the first 3 characters of the constant region
  filter(chain != "") %>% # drop empty chains
  filter(productive == "true") %>% # only keep productive chains
  filter(is_cell == "true") %>% 
  count(barcode, chain) %>% # count the occurences of each chain for each barcode listed
  pivot_wider(names_from = chain, values_from = n, values_fill = 0) %>%
  filter(IGH == 1) %>% 
  filter(((IGK+IGL <=2) & (IGK+IGL >=1)))


# only extract cells that have a productive VDJ sequence and have exactly 1 IGH chain
# and between 1-2 IGL chains but at least 1 and no more than 2
# produces the summary of cells and their IGH, IGL counts$c_call
# based on mixcr deetection since this realigns everything more carefully
mixcr_keep_barcodes = mixcr_detailed %>% 
  count(cellId, chains) %>% 
  pivot_wider(names_from = chains, values_from = n, values_fill = 0) %>% 
  filter(IGH == 1) %>% 
  filter(((IGK+IGL <=2) & (IGK+IGL >=1))) %>%
  pull(cellId)



# take the barcodes from above and now subset the annotations to just the passing cell barcodes
# the barcodes from the 10x annotations have a -1 appended so must strip off to match the cell ids from mixcr
passing_annotations_df = mixcr_detailed %>% 
  filter(cellId %in% intersect(str_remove(passing_cells_df$barcode, pattern = "-1$"), mixcr_keep_barcodes))

#passing_annotations_df = mixcr_detailed[which(str_remove(passing_cells_df$barcode, pattern = "-1") %in% mixcr_keep_barcodes),]

# select sequences based on filtering criteria
seqs_passing_filter_df = passing_annotations_df %>% filter(str_starts(bestVHit, "IGHV4-34")) %>% 
  filter(if_all(everything(), ~ . != "region_not_covered" | is.na(.))) %>% # drop any rows that mention "region_not_covered" 
  filter(isotype != "cant_distinguish") %>% # drop any chains where the isotype cannot be determined
  mutate(across(c(nMutationsCountFR1, nMutationsCountCDR1, nMutationsCountFR2, nMutationsCountCDR2, nMutationsCountFR3, aaMutationsCountFR1, aaMutationsCountCDR1, aaMutationsCountFR2, aaMutationsCountCDR2, aaMutationsCountFR3), as.numeric)) %>%
  mutate(total_nt_somatic_muts = nMutationsCountFR1 + nMutationsCountCDR1 + nMutationsCountFR2 + nMutationsCountCDR2 + nMutationsCountFR3) %>%
  mutate(total_aa_somatic_muts = aaMutationsCountFR1 + aaMutationsCountCDR1 + aaMutationsCountFR2 + aaMutationsCountCDR2 + aaMutationsCountFR3) %>%
  mutate(heavy_chain_BCR_nt_sequence = targetSequences) %>% # this is only true because we prefilter for IHG on line 44 (IGHV4-34, otherwise, targetSequences is the full nt sequences of the BCR (includes fwr1-4 and cdr1-3)
  select(c(cloneId, cellId, chains, isotype, bestVHit, bestDHit, bestJHit, bestCHit, bestVGene, bestDGene, bestJGene, bestCGene, total_nt_somatic_muts, total_aa_somatic_muts, 
           aaSeqFR1, aaSeqCDR1, aaSeqFR2, aaSeqCDR2, aaSeqFR3, aaSeqCDR3, aaSeqFR4, nMutationsCountFR1, nMutationsCountCDR1, nMutationsCountFR2, nMutationsCountCDR2, nMutationsCountFR3,
           aaMutationsCountFR1, aaMutationsCountCDR1, aaMutationsCountFR2, aaMutationsCountCDR2, aaMutationsCountFR3, heavy_chain_BCR_nt_sequence, aaSeqFR1OfGermline, aaSeqCDR1OfGermline, aaSeqFR2OfGermline, aaSeqCDR2OfGermline, aaSeqFR3OfGermline))
 #select(c(cell_id, clone_id, sequence_id, sequence_aa, v_call, d_call, j_call, c_call,
  #         junction_aa, junction_aa_length)) %>%
  #dplyr::rename(contig_id = sequence_id)

light_chain_data = passing_annotations_df %>%
  filter(cellId %in% seqs_passing_filter_df$cellId) %>%
  filter(chains %in% c("IGK", "IGL")) %>%
  mutate(light_chain_VJ_pairing = paste(bestVGene, bestJGene, sep = ".."), light_chain_nt_seq = targetSequences) %>%
  group_by(cellId) %>%
  mutate(n = row_number()) %>%
  ungroup() %>%
  pivot_wider(
    id_cols = cellId,
    names_from = n,
    values_from = c(light_chain_VJ_pairing, light_chain_nt_seq),
    names_glue = "{.value}_{n}",
    names_vary = "slowest"
  )

final_seqs = #dplyr::full_join(x = seqs_passing_filter_df, filtered_contig_annotations_passing, by = "contig_id") %>%
  seqs_passing_filter_df %>% 
  dplyr::mutate(aaSeq_Vregion_fwr1_cdr1_fwr2_cdr2_fwr3 = paste(aaSeqFR1, aaSeqCDR1, aaSeqFR2, aaSeqCDR2, aaSeqFR3, sep = "")) %>%
  dplyr::mutate(aaSeq_germline = paste(aaSeqFR1OfGermline, aaSeqCDR1OfGermline, aaSeqFR2OfGermline, aaSeqCDR2OfGermline, aaSeqFR3OfGermline, sep = "")) %>%
  dplyr::mutate(fwr1_AVY = if_else(stringr::str_detect(aaSeqFR1, "AVY"), 1, 0)) %>%
  dplyr::mutate(total_mismatches = NA) %>%
  dplyr::mutate(total_insertions = NA) %>%
  dplyr::mutate(total_deletions = NA) %>%
  dplyr::mutate(total_aa_deviations = NA) %>%
  dplyr::mutate(somatically_mutated = NA) %>%
  left_join(y = light_chain_data, by = "cellId") 

# subset fasta to just the relevant passing sequences
#fasta_subset = nt_consensus_fasta[which(names(nt_consensus_fasta) %in% final_seqs$raw_consensus_id)]
#writeXStringSet(fasta_subset, filepath = "subset.fasta")



# ============================================================
# 2. FUNCTIONS FOR COLORED ALIGNMENTS
# ============================================================

# Format text using a monospaced font - makes alignment easier to see
format_aa <- function(text, color) {
  openxlsx2::fmt_txt(text,color = openxlsx2::wb_color(hex = color), font = "Consolas", size = 10)
}


# Group consecutive amino acids of the same color to reduce the number of Excel formatting runs.

make_rich_line <- function(letters, colors) {
  stopifnot(length(letters) == length(colors))
  if (length(letters) == 0L) {
    return(format_aa("", "#000000"))
  }
  
  groups <- rle(colors)
  
  ends <- cumsum(groups$lengths)
  starts <- ends - groups$lengths + 1L
  
  parts <- Map(
    function(start, end, color) {
      format_aa(paste0(letters[start:end], collapse = ""), color)
      },
    starts, ends, groups$values)
  
  Reduce(`+`, parts)
}


# ============================================================
# 3. ALIGN EACH SEQUENCE TO GERMLINE
# ============================================================

# Store rich-text objects separately from the dataframe.
# The dataframe itself will contain plain text alignments.

rich_alignments <- vector("list", nrow(final_seqs))

max_alignment_length <- 0L


for (i in seq_len(nrow(final_seqs))) {
  
  subject_aa <- final_seqs$aaSeq_Vregion_fwr1_cdr1_fwr2_cdr2_fwr3[i]
  germline_aa <- final_seqs$aaSeq_germline[i]
  
  # Skip missing or empty sequences
  if (is.na(subject_aa) ||!nzchar(subject_aa)) {
    next
  }
  
  # ----------------------------------------------------------
  # Perform local pairwise alignment
  # ----------------------------------------------------------
  
  testing <- pwalign::pairwiseAlignment(
    pattern = Biostrings::AAString(germline_aa),
    subject = Biostrings::AAString(subject_aa),
    type = "global",
    substitutionMatrix = BLOSUM62,
    gapOpening = 10,
    gapExtension = 0.5
  )
  
  
  # ----------------------------------------------------------
  # Extract aligned amino acid sequences
  # ----------------------------------------------------------
  
  pat <- strsplit(as.character(pattern(testing)), "")[[1]]
  sub <- strsplit(as.character(subject(testing)), "")[[1]]
  
  stopifnot(length(pat) == length(sub))
  
  max_alignment_length <- max(max_alignment_length,length(sub))
  
  
  # ----------------------------------------------------------
  # Count amino acid differences
  #
  # Pattern = germline
  # Subject = observed sequence
  # ----------------------------------------------------------
  
  # Substitutions (mismatches, excluding gaps)
  final_seqs$total_mismatches[i] <- as.integer(sum(pat != sub & pat != "-" & sub != "-"))
  
  # Insertions:
  # AA present in subject but absent from germline
  final_seqs$total_insertions[i] <- as.integer(sum(pat == "-" & sub != "-"))
  
  # Deletions:
  # AA present in germline but absent from subject
  final_seqs$total_deletions[i] <- as.integer(sum(sub == "-" & pat != "-"))
  
  
  # ----------------------------------------------------------
  # Assign colors
  #
  # Black  = match
  # Red    = mismatch
  # Orange = insertion/deletion
  # ----------------------------------------------------------
  
  colors <- ifelse(pat == "-" | sub == "-", "#E69138", ifelse(pat != sub, "#FF0000", "#000000"))
  
  
  # ----------------------------------------------------------
  # Create two-line colored alignment
  #
  # Subject on first line
  # Germline on second line
  # ----------------------------------------------------------
  
  alignment_rich <- make_rich_line(sub, colors) +
    openxlsx2::fmt_txt("\n", font = "Consolas", size = 10) +
    make_rich_line(pat, colors)
  
  # ----------------------------------------------------------
  # Store plain text alignment in dataframe
  # ----------------------------------------------------------
  
  final_seqs$alignment[i] <- paste0(paste0(sub, collapse = ""), "\n", paste0(pat, collapse = ""))
  
  # Store rich text for Excel
  rich_alignments[[i]] <- alignment_rich
}


final_seqs = final_seqs %>% dplyr::mutate(total_aa_deviations = total_mismatches + total_insertions + total_deletions) %>%
  dplyr::mutate(somatically_mutated = if_else(total_aa_deviations > 0, 1, 0))

# ============================================================
# 4. CREATE EXCEL WORKBOOK
# ============================================================

wb <- openxlsx2::wb_workbook()

# Summary first
wb$add_worksheet("Summary")

# Alignments second
wb$add_worksheet("Alignments")

# Write complete dataframe including headers
wb$add_data(sheet = "Alignments", x = final_seqs, dims = "A1", col_names = TRUE)

# ============================================================
# 5. ADD COLORED ALIGNMENTS TO EXCEL
# ============================================================

alignment_col <- which(names(final_seqs) == "alignment")

for (i in seq_len(nrow(final_seqs))) {
  if (is.null(rich_alignments[[i]])) {
    next
  }
  # Row 1 contains headers
  excel_row <- i + 1L
  
  cell_address <- openxlsx2::wb_dims(rows = excel_row, cols = alignment_col)
  
  # Replace plain text with colored rich text
  wb$add_data(sheet = "Alignments", x = rich_alignments[[i]], dims = cell_address, col_names = FALSE)
  
  # Enable wrapping
  wb$add_cell_style(sheet = "Alignments", dims = cell_address, wrap_text = TRUE)
}


# ============================================================
# 6. CREATE SUMMARY BY C_CALL
# ============================================================

c_call_summary <- final_seqs %>%
  dplyr::group_by(bestCGene) %>%
  dplyr::summarise(
    total_cells = dplyr::n(),
    total_cells_fwr1_AVY = sum(fwr1_AVY, na.rm = TRUE),
    total_somatically_mutated = sum(somatically_mutated, na.rm = TRUE),
    .groups = "drop"
  )

# Write summary dataframe
wb$add_data(sheet = "Summary", x = c_call_summary, dims = "A1", col_names = TRUE)

# Automatically adjust column widths
wb$set_col_widths(sheet = "Summary", cols = 1:ncol(c_call_summary), widths = "auto")

# ============================================================
# 7. AUTO-ADJUST ALL COLUMN WIDTHS
# ============================================================

# Set fixed row height for two-line alignments
wb$set_row_heights(sheet = "Alignments", rows = seq_len(nrow(final_seqs)) + 1L, heights = 35)

# Alignments sheet
wb$set_col_widths(sheet = "Alignments", cols = seq_len(ncol(final_seqs)), widths = "auto")

# C_Call_Summary sheet
wb$set_col_widths(sheet = "Summary", cols = seq_len(ncol(c_call_summary)), widths = "auto")

# ============================================================
# 8. SAVE EXCEL FILE
# ============================================================
# ============================================================
# FREEZE FIRST ROW AND FIRST COLUMN ON BOTH SHEETS
# ============================================================

for (sheet in c("Summary", "Alignments")) {
  wb$freeze_pane(sheet = sheet, first_active_row = 2, first_active_col = 2)
}

openxlsx2::wb_save(wb, paste(outname, "IGHV4-34_summary_alignments_and_statistics.xlsx", sep = "_"), overwrite = TRUE)

