# config.R -- locates the input files and sets output folders. Sourced by every R script (SCRIPT_DIR is set by the caller).
# Input search order (first folder that holds mb_full.rds and species_cols.rds):
#   1. environment variable IHAT_DATA   2. <package>/data   3. Desktop/IHAT_Paper2_RDS   4. Desktop (also the OneDrive Desktop)
# The adverse-event file is looked for in the same folders as "Adverse Events.csv" or "Adverse_Events.csv".
# scripts may sit in <repo>/scripts or at the repo root; data/ is searched in the repo folder
PKG_DIR <- normalizePath(if (basename(SCRIPT_DIR) == "scripts") file.path(SCRIPT_DIR, "..") else SCRIPT_DIR, winslash = "/")
OUT_DIR <- Sys.getenv("IHAT_OUT", unset = PKG_DIR)
home <- Sys.getenv("USERPROFILE", unset = Sys.getenv("HOME"))
desk <- c(file.path(home, "Desktop"), file.path(home, "OneDrive", "Desktop"))
cand <- c(Sys.getenv("IHAT_DATA", unset = ""), file.path(PKG_DIR, "data"), file.path(desk, "IHAT_Paper2_RDS"), desk)
cand <- unique(cand[nzchar(cand) & dir.exists(cand)])
has_rds <- Filter(function(d) file.exists(file.path(d, "mb_full.rds")) && file.exists(file.path(d, "species_cols.rds")), cand)
if (!length(has_rds)) stop("mb_full.rds and species_cols.rds not found. Searched: ", paste(cand, collapse = "; "), ". Set IHAT_DATA to their folder.")
DATA_DIR <- has_rds[1]
ae_found <- unlist(lapply(cand, function(d) Filter(file.exists, file.path(d, c("Adverse Events.csv", "Adverse_Events.csv")))))
if (!length(ae_found)) stop("Adverse Events.csv not found. Searched: ", paste(cand, collapse = "; "))
AE_FILE  <- ae_found[1]
MB_FULL  <- file.path(DATA_DIR, "mb_full.rds"); SPECIES <- file.path(DATA_DIR, "species_cols.rds")
DERIVED  <- file.path(OUT_DIR, "derived"); RESULTS <- file.path(OUT_DIR, "results"); WORK <- file.path(OUT_DIR, "work")
for (d in c(DERIVED, RESULTS, WORK)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
SIM_FILE <- file.path(DERIVED, "species_similarity.csv")
# Optional inputs for the independent R1-only ASV replication (step 09). Searched in the same folders.
.find <- function(nm) { f <- unlist(lapply(cand, function(d) Filter(file.exists, file.path(d, nm)))); if (length(f)) f[1] else NA_character_ }
ASV_COUNTS <- .find("r1only_asv_counts.tsv"); ASV_MANIFEST <- .find("r1only_manifest_used.tsv")
message("Input files:\n  ", MB_FULL, "\n  ", SPECIES, "\n  ", AE_FILE, "\nOutput folder: ", OUT_DIR)
