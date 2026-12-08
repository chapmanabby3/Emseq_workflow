###############################################################################
# Add Atlantic cod GFF gene annotation to existing Atlantic cod BLASTP results
# Run AFTER your existing Atlantic cod BLASTP script
#
# Input:
#   - Existing DMR CSV files containing blast_atl_sseqid
#
# Output:
#   - Same CSV files with additional Atlantic cod gene annotation columns
#
# New columns added:
#   atl_accession
#   atl_gene_id
#   atl_gene_symbol
#   atl_gene_biotype
#   atl_transcript_id
#   atl_chromosome
#   atl_gene_start
#   atl_gene_end
#   atl_gene_strand
#   atl_product
#   atl_is_pseudogene
#   atl_gene_label_updated
#   atl_annotation_note
###############################################################################

library(data.table)
library(tidyverse)

###############################################################################
# 1. EDIT THESE SETTINGS
###############################################################################

setwd("<PATH/TO/WORKING_DIRECTORY>")

# Existing Atlantic cod BLASTP output files
input_files <- c(
  "group1_vs_group3/DMRs_with_gene_symbols_group1_vs_group3_pfg_with_atlantic_cod.csv",
  "group2_vs_group3/DMRs_with_gene_symbols_group2_vs_group3_pfg_with_atlantic_cod.csv",
  "group1_vs_group2/DMRs_with_gene_symbols_group1_vs_group2_pfg_with_atlantic_cod.csv"
)

output_files <- c(
  "group1_vs_group3/DMRs_atl_ann_blastp_group1_vs_group3_pfg.csv",
  "group2_vs_group3/DMRs_atl_ann_blastp_group2_vs_group3_pfg.csv",
  "group1_vs_group2/DMRs_atl_ann_blastp_group1_vs_group2_pfg.csv"
)

# Output files
# By default, this OVERWRITES the input files.
# Change overwrite_inputs to FALSE to write *_with_atl_gff.csv instead.
overwrite_inputs <- FALSE

# Atlantic cod GFF3 annotation
# gadMor3.0 / GCF_902167405.1
atl_gff_url <- "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/167/405/GCF_902167405.1_gadMor3.0/GCF_902167405.1_gadMor3.0_genomic.gff.gz"

atl_gff_gz <- "atlantic_cod_genomic.gff.gz"
atl_gff <- "atlantic_cod_genomic.gff"

###############################################################################

###############################################################################
# 2. Download and decompress Atlantic cod GFF if needed
###############################################################################

if (!file.exists(atl_gff)) {
  
  if (!file.exists(atl_gff_gz)) {
    message("Downloading Atlantic cod GFF3 annotation...")
    
    download.file(
      url = atl_gff_url,
      destfile = atl_gff_gz,
      mode = "wb"
    )
  }
  
  message("Decompressing Atlantic cod GFF3 annotation...")
  
  R.utils::gunzip(
    atl_gff_gz,
    destname = atl_gff,
    remove = FALSE
  )
}

###############################################################################
# 3. Helper: parse GFF attribute field
###############################################################################

parse_gff_attributes <- function(attribute_string) {
  
  attrs <- str_split(attribute_string, ";", simplify = FALSE)[[1]]
  attrs <- attrs[attrs != ""]
  
  key_value <- str_split(attrs, "=", simplify = TRUE)
  
  if (ncol(key_value) < 2) {
    return(set_names(list(NA_character_), "unknown"))
  }
  
  values <- key_value[, 2]
  names(values) <- key_value[, 1]
  
  as.list(values)
}

###############################################################################
# 4. Read and process GFF
###############################################################################

message("Reading Atlantic cod GFF3 annotation...")

gff_cols <- c(
  "seqid",
  "source",
  "type",
  "start",
  "end",
  "score",
  "strand",
  "phase",
  "attributes"
)

gff <- read_tsv(
  atl_gff,
  col_names = gff_cols,
  comment = "#",
  show_col_types = FALSE,
  na = c("", "NA")
)

message("GFF rows read: ", nrow(gff))

# Parse attributes into list columns
gff_parsed <- gff %>%
  mutate(
    attributes_parsed = map(attributes, parse_gff_attributes)
  )

# Extract useful attributes safely
get_attr <- function(x, key) {
  out <- map_chr(
    x,
    ~ if (key %in% names(.x)) .x[[key]] else NA_character_
  )
  
  out
}

gff_parsed <- gff_parsed %>%
  mutate(
    attr_id = get_attr(attributes_parsed, "ID"),
    attr_name = get_attr(attributes_parsed, "Name"),
    attr_gene = get_attr(attributes_parsed, "gene"),
    attr_gene_id = get_attr(attributes_parsed, "gene_id"),
    attr_gene_biotype = get_attr(attributes_parsed, "gene_biotype"),
    attr_transcript_id = get_attr(attributes_parsed, "transcript_id"),
    attr_parent = get_attr(attributes_parsed, "Parent"),
    attr_product = get_attr(attributes_parsed, "product"),
    attr_protein_id = get_attr(attributes_parsed, "protein_id")
  )

###############################################################################
# 5. Build gene, transcript, and protein lookup tables
###############################################################################

# Gene-level records
gene_table <- gff_parsed %>%
  filter(type == "gene") %>%
  mutate(
    gene_id_clean = str_remove(attr_id, "^gene:")
  ) %>%
  transmute(
    atl_gene_id = coalesce(attr_gene_id, gene_id_clean),
    atl_gene_symbol = coalesce(attr_name, attr_gene, gene_id_clean),
    atl_gene_biotype = coalesce(attr_gene_biotype, type),
    atl_chromosome = seqid,
    atl_gene_start = start,
    atl_gene_end = end,
    atl_gene_strand = strand,
    atl_is_pseudogene = str_detect(
      tolower(paste(type, attr_gene_biotype)),
      "pseudogene"
    )
  ) %>%
  distinct(atl_gene_id, .keep_all = TRUE)

# Transcript-level records
transcript_table <- gff_parsed %>%
  filter(type %in% c("mRNA", "transcript")) %>%
  mutate(
    transcript_id_clean = str_remove(attr_id, "^rna:"),
    parent_gene_clean = str_remove(attr_parent, "^gene:")
  ) %>%
  transmute(
    atl_transcript_id = coalesce(
      attr_transcript_id,
      transcript_id_clean
    ),
    atl_gene_id = parent_gene_clean,
    atl_product = attr_product
  ) %>%
  distinct(atl_transcript_id, .keep_all = TRUE)

# Protein-level records
protein_table <- gff_parsed %>%
  filter(type == "CDS") %>%
  mutate(
    parent_transcript_clean = str_remove(attr_parent, "^rna:")
  ) %>%
  filter(
    !is.na(attr_protein_id),
    attr_protein_id != ""
  ) %>%
  transmute(
    atl_accession = attr_protein_id,
    atl_transcript_id = parent_transcript_clean,
    atl_product = attr_product
  ) %>%
  distinct(atl_accession, atl_transcript_id, .keep_all = TRUE)

message("Atlantic cod genes parsed: ", nrow(gene_table))
message("Atlantic cod transcripts parsed: ", nrow(transcript_table))
message("Atlantic cod proteins parsed: ", nrow(protein_table))

# Join protein -> transcript -> gene
atl_annotation <- protein_table %>%
  left_join(
    transcript_table,
    by = c("atl_transcript_id", "atl_product")
  ) %>%
  left_join(
    gene_table,
    by = "atl_gene_id"
  ) %>%
  distinct(atl_accession, .keep_all = TRUE)

###############################################################################
# 6. Process each existing BLASTP result file
###############################################################################

clean_accession <- function(x) {
  str_extract(x, "[A-Z]{2}_\\d+\\.\\d+")
}

for (input_file in input_files) {
  
  message("\n=============================================================")
  message("Processing: ", input_file)
  message("=============================================================")
  
  if (!file.exists(input_file)) {
    warning("File not found, skipping: ", input_file)
    next
  }
  
  dmr <- fread(
    input_file,
    na.strings = c("", "NA", "NaN")
  )
  
  required_cols <- c(
    "blast_atl_sseqid",
    "blast_atl_protein_name"
  )
  
  missing_cols <- setdiff(
    required_cols,
    colnames(dmr)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in ",
      input_file,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  dmr <- dmr %>%
    mutate(
      atl_accession = clean_accession(blast_atl_sseqid)
    )
  
  dmr_annotated <- dmr %>%
    left_join(
      atl_annotation,
      by = "atl_accession"
    ) %>%
    mutate(
      atl_gene_symbol = ifelse(
        is.na(atl_gene_symbol) |
          atl_gene_symbol == "" |
          str_detect(atl_gene_symbol, "^LOC"),
        NA_character_,
        atl_gene_symbol
      ),
      
      atl_gene_label_updated = coalesce(
        atl_gene_symbol,
        blast_atl_gene_label,
        blast_atl_protein_name
      ),
      
      atl_annotation_note = case_when(
        is.na(atl_accession) ~
          "No Atlantic cod BLAST hit",
        
        is.na(atl_gene_id) ~
          "Protein accession not found in GFF",
        
        atl_is_pseudogene %in% TRUE ~
          "Atlantic cod hit is pseudogene",
        
        !is.na(atl_gene_symbol) ~
          "Named Atlantic cod gene symbol available",
        
        str_detect(
          coalesce(atl_gene_symbol, ""),
          "^LOC"
        ) |
          str_detect(
            coalesce(blast_atl_protein_name, ""),
            "uncharacterized"
          ) ~
          "Atlantic cod gene is uncharacterized",
        
        TRUE ~
          "Atlantic cod gene annotation available"
      )
    )
  
  # Decide output path
  if (overwrite_inputs) {
    output_file <- input_file
  } else {
    output_file <- str_replace(
      input_file,
      "\\.csv$",
      "_with_atl_gff.csv"
    )
  }
  
  fwrite(
    dmr_annotated,
    output_file
  )
  
  message("Wrote annotated output: ", output_file)
  
  message("\nAnnotation summary:")
  
  print(
    dmr_annotated %>%
      count(atl_annotation_note)
  )
}

message("\nAll files processed.")
