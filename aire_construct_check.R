# AIRE construct check for Md
# Base R only. No extra packages are needed.
#
# Before running this script, set the working directory to this practice folder.
# In RStudio, use Session, then Set Working Directory, then To Source File Location.
# Run one scene at a time while practising. Use Source only for a full dry run.

# Small helper functions -------------------------------------------------------

read_fasta <- function(path) {
  lines <- readLines(path, warn = FALSE)
  sequence_lines <- lines[!grepl("^>", lines)]
  sequence <- paste(sequence_lines, collapse = "")
  toupper(gsub("\\s+", "", sequence))
}

wrap_sequence <- function(sequence, width = 70) {
  starts <- seq(1, nchar(sequence), by = width)
  substring(sequence, starts, pmin(starts + width - 1, nchar(sequence)))
}

reverse_complement <- function(sequence) {
  bases <- strsplit(sequence, "", fixed = TRUE)[[1]]
  complement <- chartr("ACGT", "TGCA", bases)
  paste(rev(complement), collapse = "")
}

gc_percent <- function(sequence) {
  bases <- strsplit(sequence, "", fixed = TRUE)[[1]]
  100 * sum(bases %in% c("G", "C")) / length(bases)
}

approx_tm <- function(sequence) {
  bases <- strsplit(sequence, "", fixed = TRUE)[[1]]
  gc_count <- sum(bases %in% c("G", "C"))
  64.9 + 41 * (gc_count - 16.4) / nchar(sequence)
}

has_long_run <- function(sequence) {
  grepl("AAAA|CCCC|GGGG|TTTT", sequence)
}

codon_table <- c(
  TTT = "F", TTC = "F", TTA = "L", TTG = "L",
  TCT = "S", TCC = "S", TCA = "S", TCG = "S",
  TAT = "Y", TAC = "Y", TAA = "*", TAG = "*",
  TGT = "C", TGC = "C", TGA = "*", TGG = "W",
  CTT = "L", CTC = "L", CTA = "L", CTG = "L",
  CCT = "P", CCC = "P", CCA = "P", CCG = "P",
  CAT = "H", CAC = "H", CAA = "Q", CAG = "Q",
  CGT = "R", CGC = "R", CGA = "R", CGG = "R",
  ATT = "I", ATC = "I", ATA = "I", ATG = "M",
  ACT = "T", ACC = "T", ACA = "T", ACG = "T",
  AAT = "N", AAC = "N", AAA = "K", AAG = "K",
  AGT = "S", AGC = "S", AGA = "R", AGG = "R",
  GTT = "V", GTC = "V", GTA = "V", GTG = "V",
  GCT = "A", GCC = "A", GCA = "A", GCG = "A",
  GAT = "D", GAC = "D", GAA = "E", GAG = "E",
  GGT = "G", GGC = "G", GGA = "G", GGG = "G"
)

translate_sequence <- function(sequence) {
  codon_count <- floor(nchar(sequence) / 3)
  starts <- seq(1, by = 3, length.out = codon_count)
  codons <- substring(sequence, starts, starts + 2)
  paste(unname(codon_table[codons]), collapse = "")
}

first_stop_codon <- function(protein) {
  position <- regexpr("*", protein, fixed = TRUE)[1]
  if (position < 0) NA_integer_ else position
}

# Scene 1: Read the brief and map ---------------------------------------------
# Say in your own words what the construct should contain.
# The intended AIRE coding sequence starts at construct position 91.
# The downstream part after the coding sequence is 60 bp long.

cds_start <- 91
downstream_length <- 60
intended_construct_length <- 1788

cat("Scene 1: The intended construct is", intended_construct_length, "bp.\n")
cat("The AIRE coding sequence should start at position", cds_start, ".\n\n")

# Scene 2: Load and compare the sequences -------------------------------------
# Load the practice construct and the public AIRE reference coding sequence.

construct <- read_fasta("input/practice_construct.fasta")
reference <- read_fasta("input/aire_reference_cds.fasta")

construct_cds_end <- nchar(construct) - downstream_length
construct_cds <- substr(construct, cds_start, construct_cds_end)

reference_protein <- translate_sequence(reference)
construct_protein <- translate_sequence(construct_cds)

cat("Scene 2: Sequence lengths\n")
cat("Practice construct:", nchar(construct), "bp\n")
cat("Reference AIRE coding sequence:", nchar(reference), "bp\n")
cat("Coding sequence taken from construct:", nchar(construct_cds), "bp\n")
cat("Reference start and stop:", substr(reference, 1, 3), substr(reference, nchar(reference) - 2, nchar(reference)), "\n")
cat("Construct start and last three coding bases:", substr(construct_cds, 1, 3), substr(construct_cds, nchar(construct_cds) - 2, nchar(construct_cds)), "\n")
cat("First stop in reference protein: codon", first_stop_codon(reference_protein), "\n")
cat("First stop in construct protein: codon", first_stop_codon(construct_protein), "\n\n")

# Scene 3: Find and explain the fault -----------------------------------------
# Find the matching start and matching end between reference and construct.
# The part left in the middle shows the missing base.

prefix_length <- 0
while (
  prefix_length < nchar(construct_cds) &&
  substr(reference, prefix_length + 1, prefix_length + 1) ==
    substr(construct_cds, prefix_length + 1, prefix_length + 1)
) {
  prefix_length <- prefix_length + 1
}

suffix_length <- 0
while (
  suffix_length < nchar(construct_cds) - prefix_length &&
  substr(reference, nchar(reference) - suffix_length, nchar(reference) - suffix_length) ==
    substr(construct_cds, nchar(construct_cds) - suffix_length, nchar(construct_cds) - suffix_length)
) {
  suffix_length <- suffix_length + 1
}

missing_start <- prefix_length + 1
missing_end <- nchar(reference) - suffix_length
missing_bases <- substr(reference, missing_start, missing_end)
fault_cds_position <- missing_start
fault_construct_position <- cds_start + fault_cds_position - 1

reference_context <- substr(reference, fault_cds_position - 10, fault_cds_position + 10)
construct_context <- substr(construct_cds, fault_cds_position - 10, fault_cds_position + 9)

cat("Scene 3: Fault found\n")
cat("Matching bases at the start:", prefix_length, "\n")
cat("Missing base:", missing_bases, "\n")
cat("Fault in coding sequence position:", fault_cds_position, "\n")
cat("Fault in construct position:", fault_construct_position, "\n")
cat("Reference context:", reference_context, "\n")
cat("Construct context:", construct_context, "\n")
cat("This one missing base shifts the frame and makes an early stop.\n\n")

# Scene 4: Build the repair and design primers --------------------------------
# Insert the missing base back into the construct.
# Then search for one simple 20 bp primer pair around the repaired base.

corrected_construct <- paste0(
  substr(construct, 1, fault_construct_position - 1),
  missing_bases,
  substr(construct, fault_construct_position, nchar(construct))
)

primer_ok <- function(sequence) {
  gc <- gc_percent(sequence)
  tm <- approx_tm(sequence)
  gc >= 40 && gc <= 65 && tm >= 57 && tm <= 66 && !has_long_run(sequence)
}

primer_score <- function(sequence) {
  abs(approx_tm(sequence) - 61) + abs(gc_percent(sequence) - 50) / 10
}

best_score <- Inf
best_forward_start <- NA_integer_
best_forward <- NA_character_
best_reverse_start <- NA_integer_
best_reverse_binding <- NA_character_
best_reverse <- NA_character_
best_amplicon <- NA_integer_

for (forward_start in (fault_construct_position - 140):(fault_construct_position - 50)) {
  forward <- substr(corrected_construct, forward_start, forward_start + 19)
  if (!primer_ok(forward)) next

  for (reverse_start in (fault_construct_position + 70):(fault_construct_position + 170)) {
    reverse_binding <- substr(corrected_construct, reverse_start, reverse_start + 19)
    reverse_primer <- reverse_complement(reverse_binding)
    if (!primer_ok(reverse_primer)) next

    amplicon_size <- reverse_start + 19 - forward_start + 1
    if (amplicon_size < 220 || amplicon_size > 320) next

    score <- primer_score(forward) + primer_score(reverse_primer) +
      2 * abs(approx_tm(forward) - approx_tm(reverse_primer)) +
      abs(amplicon_size - 260) / 100

    if (score < best_score) {
      best_score <- score
      best_forward_start <- forward_start
      best_forward <- forward
      best_reverse_start <- reverse_start
      best_reverse_binding <- reverse_binding
      best_reverse <- reverse_primer
      best_amplicon <- amplicon_size
    }
  }
}

primer_table <- data.frame(
  primer_name = c("AIRE_repair_forward", "AIRE_repair_reverse"),
  sequence_5_to_3 = c(best_forward, best_reverse),
  length_bp = c(nchar(best_forward), nchar(best_reverse)),
  gc_percent = round(c(gc_percent(best_forward), gc_percent(best_reverse)), 1),
  approx_tm_celsius = round(c(approx_tm(best_forward), approx_tm(best_reverse)), 1),
  binding_start_in_corrected_construct = c(best_forward_start, best_reverse_start),
  binding_end_in_corrected_construct = c(best_forward_start + 19, best_reverse_start + 19),
  amplicon_size_bp = c(best_amplicon, best_amplicon),
  stringsAsFactors = FALSE
)

cat("Scene 4: Repair and primers\n")
cat("Corrected construct length:", nchar(corrected_construct), "bp\n")
print(primer_table)
cat("\n")

# Scene 5: Check the corrected sequence and save the final files --------------
# Repeat the main checks on the corrected sequence.
# Then write the FASTA, primer table, validation table, and HTML report.

corrected_cds <- substr(
  corrected_construct,
  cds_start,
  cds_start + nchar(reference) - 1
)
corrected_protein <- translate_sequence(corrected_cds)
upstream_junction <- substr(corrected_construct, 79, 93)
downstream_junction <- substr(corrected_construct, 1726, 1734)

validation_checks <- data.frame(
  check = c(
    "Corrected construct length",
    "AIRE coding sequence length",
    "Start codon",
    "Stop codon",
    "Reading frame length",
    "Internal stop codons",
    "Protein matches reference",
    "Upstream junction",
    "Downstream junction",
    "Primer amplicon"
  ),
  result = c(
    ifelse(nchar(corrected_construct) == 1788, "PASS", "FAIL"),
    ifelse(nchar(corrected_cds) == 1638, "PASS", "FAIL"),
    ifelse(substr(corrected_cds, 1, 3) == "ATG", "PASS", "FAIL"),
    ifelse(substr(corrected_cds, nchar(corrected_cds) - 2, nchar(corrected_cds)) == "TGA", "PASS", "FAIL"),
    ifelse(nchar(corrected_cds) %% 3 == 0, "PASS", "FAIL"),
    ifelse(!grepl("*", substr(corrected_protein, 1, nchar(corrected_protein) - 1), fixed = TRUE), "PASS", "FAIL"),
    ifelse(corrected_protein == reference_protein, "PASS", "FAIL"),
    ifelse(upstream_junction == "GAATTCGCCACCATG", "PASS", "FAIL"),
    ifelse(downstream_junction == "TGACTCGAG", "PASS", "FAIL"),
    ifelse(best_amplicon >= 220 && best_amplicon <= 320, "PASS", "FAIL")
  ),
  detail = c(
    paste(nchar(corrected_construct), "bp"),
    paste(nchar(corrected_cds), "bp"),
    substr(corrected_cds, 1, 3),
    substr(corrected_cds, nchar(corrected_cds) - 2, nchar(corrected_cds)),
    "Length is divisible by 3",
    "None before the final stop",
    paste(nchar(corrected_protein) - 1, "amino acids plus final stop"),
    upstream_junction,
    downstream_junction,
    paste(best_amplicon, "bp")
  ),
  stringsAsFactors = FALSE
)

dir.create("outputs", showWarnings = FALSE)

writeLines(
  c(
    ">AIRE_corrected_construct corrected practice sequence, 1788 bp",
    wrap_sequence(corrected_construct)
  ),
  "outputs/corrected_construct.fasta"
)

write.csv(primer_table, "outputs/primer_table.csv", row.names = FALSE)
write.csv(validation_checks, "outputs/validation_checks.csv", row.names = FALSE)

check_rows <- paste(
  apply(
    validation_checks,
    1,
    function(row) paste0(
      "<tr><td>", row[["check"]], "</td><td>", row[["result"]],
      "</td><td>", row[["detail"]], "</td></tr>"
    )
  ),
  collapse = "\n"
)

report_lines <- c(
  "<!DOCTYPE html>",
  "<html lang=\"en\">",
  "<head><meta charset=\"utf-8\"><title>AIRE construct check report</title>",
  "<style>body{font-family:Arial,sans-serif;max-width:820px;margin:40px auto;line-height:1.55;color:#222}table{border-collapse:collapse}td,th{border:1px solid #bbb;padding:7px 10px;text-align:left}code{background:#f2f2f2;padding:2px 4px}</style></head>",
  "<body>",
  "<h1>AIRE construct check report</h1>",
  "<p>I checked the practice construct against the public human AIRE coding sequence reference NM_000383.4.</p>",
  "<h2>What I found</h2>",
  paste0(
    "<p>The practice coding sequence is one base shorter than the reference. ",
    "The first difference is at coding sequence position ", fault_cds_position,
    ", which is construct position ", fault_construct_position,
    ". The missing base is ", missing_bases,
    ". This shifts the reading frame and creates an early stop at codon ",
    first_stop_codon(construct_protein), ".</p>"
  ),
  paste0("<p>Reference context: <code>", reference_context, "</code></p>"),
  paste0("<p>Construct context: <code>", construct_context, "</code></p>"),
  "<h2>Repair</h2>",
  paste0(
    "<p>I inserted the missing ", missing_bases,
    " at construct position ", fault_construct_position,
    ". The corrected construct is ", nchar(corrected_construct),
    " bp. The corrected coding sequence is ", nchar(corrected_cds),
    " bp, starts with ATG, ends with TGA, has no internal stop codon, ",
    "and translates to the same protein as the reference.</p>"
  ),
  "<h2>Validation primers</h2>",
  "<table><tr><th>Primer</th><th>Sequence 5 prime to 3 prime</th><th>Length</th><th>GC</th><th>Approx. Tm</th></tr>",
  paste0(
    "<tr><td>AIRE repair forward</td><td><code>", best_forward,
    "</code></td><td>20 bp</td><td>", sprintf("%.1f", gc_percent(best_forward)),
    "%</td><td>", sprintf("%.1f", approx_tm(best_forward)), " C</td></tr>"
  ),
  paste0(
    "<tr><td>AIRE repair reverse</td><td><code>", best_reverse,
    "</code></td><td>20 bp</td><td>", sprintf("%.1f", gc_percent(best_reverse)),
    "%</td><td>", sprintf("%.1f", approx_tm(best_reverse)), " C</td></tr></table>"
  ),
  paste0(
    "<p>The primer pair gives a ", best_amplicon,
    " bp product from the corrected construct and places the repaired base inside the product.</p>"
  ),
  "<h2>Final checks</h2>",
  "<table><tr><th>Check</th><th>Result</th><th>Detail</th></tr>",
  check_rows,
  "</table>",
  "<p>This is a practice package. The flanking construct sequence and the one base fault were made for rehearsal. No patient data or confidential sequence was used.</p>",
  "</body></html>"
)

writeLines(report_lines, "outputs/fault_report.html")

# Render the same short report as PDF, which is the approved report format.
pdf("outputs/fault_report.pdf", width = 8.27, height = 11.69)
plot.new()
report_text <- c(
  "AIRE construct check report",
  "",
  "I checked the practice construct against the public human AIRE",
  "coding sequence reference NM_000383.4.",
  "",
  "What I found",
  paste0("The first difference is at coding sequence position ", fault_cds_position, ","),
  paste0("which is construct position ", fault_construct_position, "."),
  paste0("The missing base is ", missing_bases, ". This shifts the reading frame"),
  paste0("and creates an early stop at codon ", first_stop_codon(construct_protein), "."),
  paste0("Reference context: ", reference_context),
  paste0("Construct context: ", construct_context),
  "",
  "Repair",
  paste0("I inserted the missing ", missing_bases, " at construct position ", fault_construct_position, "."),
  paste0("The corrected construct is ", nchar(corrected_construct), " bp."),
  paste0("The corrected coding sequence is ", nchar(corrected_cds), " bp, starts with ATG,"),
  "ends with TGA, has no internal stop codon, and translates to",
  "the same protein as the reference.",
  "",
  "Validation primers",
  paste0("Forward: ", best_forward, "  20 bp  GC ", sprintf("%.1f", gc_percent(best_forward)), "%  Tm ", sprintf("%.1f", approx_tm(best_forward)), " C"),
  paste0("Reverse: ", best_reverse, "  20 bp  GC ", sprintf("%.1f", gc_percent(best_reverse)), "%  Tm ", sprintf("%.1f", approx_tm(best_reverse)), " C"),
  paste0("Product: ", best_amplicon, " bp. The repaired base is inside the product."),
  "",
  "Final checks",
  paste(validation_checks$check, validation_checks$result, validation_checks$detail, sep = " - ")
)
text(0.06, 0.96, paste(report_text, collapse = "\n"), adj = c(0, 1), family = "mono", cex = 0.72)
dev.off()


cat("Scene 5: Final checks\n")
print(validation_checks)
cat("\nFiles written to the outputs folder:\n")
cat("outputs/corrected_construct.fasta\n")
cat("outputs/primer_table.csv\n")
cat("outputs/validation_checks.csv\n")
cat("outputs/fault_report.html\n")
cat("outputs/fault_report.pdf\n")
