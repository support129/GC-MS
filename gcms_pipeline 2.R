
# GC-MS analysis pipeline (R/Bioconductor)
# Save this file as gcms_pipeline.R and run in an R session.
# Requires: Bioconductor packages xcms, MSnbase, Spectra (optional), CAMERA (optional),
# and helper packages: BiocManager, tidyverse
#
# This script:
# 1. Loads mzML files
# 2. Performs peak-picking (CentWave)
# 3. Retention time correction (obiwarp)
# 4. Peak grouping across samples
# 5. Peak filling (fillChromPeaks)
# 6. Exports feature table (intensities + retention times + mz)
# 7. Provides skeleton code and guidance for annotation (spectral library matching)
#
# NOTE:
# - GC-MS EI spectra are fragmentation-rich; annotation commonly uses spectral library matching (NIST, MassBank, MoNA).
# - NIST is commercial and not directly accessible through Bioconductor; for open libraries use MassBank/MoNA or your local library.
# - For automated annotation consider using MS-DIAL (GUI) or matchms (python) with local spectral libraries.
#
# Adjust parameters (ppm, peakwidth, snthr, bw, minFraction) to match instrument and chromatography.
# If running on large files, run on a machine with sufficient RAM and consider 'onDisk' mode (used here).

# -----------------------------
# Install / load required packages
# -----------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install packages if missing (uncomment to auto-install)
required_pkg <- c("xcms","MSnbase","Spectra","CAMERA","tidyverse")
for (pkg in required_pkg) {
    if (!suppressWarnings(require(pkg, character.only = TRUE))) {
        BiocManager::install(pkg, ask = FALSE, update = FALSE)
        library(pkg, character.only = TRUE)
    } else {
        library(pkg, character.only = TRUE)
    }
}

library(xcms)
library(MSnbase)
library(Spectra)   # useful for spectral matching workflows
library(CAMERA)    # optional; helps with isotopes/adduct annotation (more common for LC-MS)
library(tidyverse)

# -----------------------------
# User-configurable paths & parameters
# -----------------------------
# Point this to the directory with your mzML files
data_dir <- "/mnt/data"
out_dir <- "/mnt/data/gcms_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

mzml_files <- list.files(data_dir, pattern = "\\.mzML$", full.names = TRUE)
if (length(mzml_files) == 0) {
    stop("No mzML files found in ", data_dir, ". Put .mzML files there or change data_dir.")
}
message("Found mzML files:\n", paste(basename(mzml_files), collapse = "\n"))

# Basic sample metadata (if available). For alignment / grouping you can set sampleGroups.
# Example: sampleGroups <- c(1,1,2) where numbers denote biological groups; here we set all to 1.
sampleGroups <- rep(1, length(mzml_files))

# Peak picking parameters (CentWave)
# Tune ppm and peakwidth to your instrument (GC tends to have narrow peaks; peakwidth in seconds)
cwp <- CentWaveParam(ppm = 25,           # mass accuracy (ppm)
                     peakwidth = c(2, 60),# expected chromatographic peak width range in seconds
                     snthr = 10,          # signal-to-noise threshold
                     prefilter = c(3, 100), # minimum scans & intensity for initial filter
                     integrate = 1)       # 1 = area, 2 = gaussian fit

# Retention time correction (obiwarp)
obi_params <- ObiwarpParam(binSize = 0.6, # seconds
                           response = 1,
                           distFun = "cor_opt",
                           gapInit = 0.3,
                           gapExtend = 2.4,
                           factorDiag = 2)

# Grouping parameters across samples
group_peaks_param <- PeakDensityParam(sampleGroups = sampleGroups,
                                     bw = 5,         # bandwidth (seconds) for grouping
                                     minFraction = 0.5, # require feature in at least 50% of samples
                                     minSamples = 1)

# Fill peaks
# fillChromPeaks default is fine, uses chromatographic integration to fill missing peaks.

# -----------------------------
# 1) Read raw data (onDisk) and perform peak picking
# -----------------------------
message("Reading raw data in onDisk mode (memory efficient)...")
raw_data <- readMSData(files = mzml_files, mode = "onDisk")

message("Performing peak detection with CentWave...")
xdata <- findChromPeaks(raw_data, param = cwp)

# Quick QC: number of detected peaks per sample
peaks_per_sample <- sapply(spectra(xdata), function(sp) length(sp@peaks))
# The above access might vary depending on MSnbase internals; alternatively use chromatogram peaks:
# Use feature counts from chromatographic data:
chrom_counts <- chromPeakCount(xdata)
qc_df <- data.frame(sample = basename(mzml_files), chromPeaks = chrom_counts)
write.csv(qc_df, file = file.path(out_dir, "qc_peak_counts_per_sample.csv"), row.names = FALSE)
message("QC: peak counts saved to qc_peak_counts_per_sample.csv")

# -----------------------------
# 2) Retention time correction (alignment)
# -----------------------------
message("Performing retention time correction (obiwarp)...")
xdata <- adjustRtime(xdata, param = obi_params)

# -----------------------------
# 3) Group peaks across samples
# -----------------------------
message("Grouping peaks across samples...")
xdata <- groupChromPeaks(xdata, param = group_peaks_param)

# -----------------------------
# 4) Fill missing peaks (peak filling)
# -----------------------------
message("Filling missing peaks...")
xdata_filled <- fillChromPeaks(xdata)

# -----------------------------
# 5) Extract feature table (m/z, RT, intensities)
# -----------------------------
message("Extracting feature table...")

# The featureDefinitions contain m/z and retention time info per feature (group)
feature_defs <- featureDefinitions(xdata_filled)
# featureDefinitions returns a DataFrame with columns: mzmed (median m/z), rt (retention time), etc.

# featureValues to extract peak area / intensity values
# Methods: "into" (intensity under peak) or "maxo" (max intensity)
intensity_table <- featureValues(xdata_filled, method = "into")
# intensity_table is a matrix features x samples
feature_df <- as.data.frame(feature_defs)
# combine
feature_table <- cbind(feature_df, as.data.frame(intensity_table))
# name sample columns by file basenames
colnames(feature_table)[(ncol(feature_df) + 1):ncol(feature_table)] <- basename(mzml_files)

# Save full feature table (with m/z, rt, and intensities)
write.csv(feature_table, file = file.path(out_dir, "feature_table_raw.csv"), row.names = FALSE)
message("Feature table saved to feature_table_raw.csv")

# -----------------------------
# 6) Basic filtering and normalization (examples)
# -----------------------------
# Filtering: remove features with low detection frequency or low overall intensity
min_frac <- 0.5  # require present in >=50% of samples (non-zero)
present_in_samples <- rowSums(feature_table[, basename(mzml_files)] > 0)
keep_idx <- present_in_samples >= ceiling(min_frac * length(mzml_files))
filtered_features <- feature_table[keep_idx, ]
write.csv(filtered_features, file = file.path(out_dir, "feature_table_filtered.csv"), row.names = FALSE)
message("Filtered feature table saved to feature_table_filtered.csv (min_frac = ", min_frac, ")")

# Normalization: Total Ion Current (TIC) normalization (example)
sample_sums <- colSums(filtered_features[, basename(mzml_files)])
tic_norm <- sweep(filtered_features[, basename(mzml_files)], 2, sample_sums / median(sample_sums), "/")
norm_feature_table <- cbind(filtered_features[, setdiff(colnames(filtered_features), basename(mzml_files))], tic_norm)
write.csv(norm_feature_table, file = file.path(out_dir, "feature_table_normalized_tic.csv"), row.names = FALSE)
message("Normalized feature table saved to feature_table_normalized_tic.csv")

# -----------------------------
# 7) Export chromatograms / spectra per feature for annotation
# -----------------------------
# If you want to match MS/MS/EI spectra, export consensus or representative spectra per feature.
# Spectra are not directly stored in xcms feature table; you can extract MS2 (if present) or EI spectra close to peak apex.
# For GC-EI, full-scan EI spectra are often in MS1 level; some converters encode them as MS2.
#
# Example: extract the spectrum at apex RT for each feature
library(Spectra)
apex_spectra_list <- vector("list", nrow(filtered_features))
for (i in seq_len(nrow(filtered_features))) {
    mz <- filtered_features$mzmed[i]
    rt <- filtered_features$rt[i]
    # find nearest scan to RT & extract spectrum
    # MSnbase uses 'spectra' or 'chromatogram' access — this is a simple heuristic
    # convert rt (seconds) used by xcms to seconds if necessary (xs uses seconds)
    # Attempt to get spectra around rt +/- 2 seconds and build consensus
    scans_near <- which(abs(rtime(raw_data) - rt) < 2)
    if (length(scans_near) == 0) {
        apex_spectra_list[[i]] <- NA
        next
    }
    # take the scan with max TIC in the window
    scan_tics <- sapply(scans_near, function(si) sum(intensity(raw_data[[si]])))
    best_scan_idx <- scans_near[which.max(scan_tics)]
    spec <- raw_data[[best_scan_idx]]
    # spec is a Spectrum1 object; convert to data.frame
    peaks <- as.data.frame(peaksData(spec))
    colnames(peaks) <- c("mz","intensity")
    apex_spectra_list[[i]] <- peaks
    # save as mgf-like text per feature
    out_spec_file <- file.path(out_dir, paste0("feature_", i, "_mz_", round(mz,4), "_rt_", round(rt,1), ".csv"))
    write.csv(peaks, out_spec_file, row.names = FALSE)
}
message("Exported per-feature apex spectra (where available) to ", out_dir)

# -----------------------------
# 8) Annotation guidance (spectral matching)
# -----------------------------
# Because spectral library matching is the most reliable route for GC-EI data, here are options:
#
# A) Use open spectral libraries (MassBank, MoNA, GNPS) and match exported spectra using matchms (python) or Spectra (R).
#
# B) Use local NIST library with vendor tools or NIST MS Search (commercial) for highest coverage.
#
# C) Use MetFrag / CFM-ID / MS-FINDER for in-silico fragmentation matching (requires candidate generation).
#
# Below is a skeleton for annotation using the R 'Spectra' framework and an example MassBank backend
# (you will need to download or access a MassBank data backend or have an MGF library).
#
# Example: if you have a MassBank / MoNA MGF file of reference spectra:
#
#   1. Convert the exported feature_* CSVs into a Spectra object (each as one spectrum).
#   2. Read the reference library (MGF or MassBank) into Spectra.
#   3. Use compareSpectra / compareSpectraScores (cosine similarity) to annotate.
#
# Skeleton code:
# (Uncomment and point 'library_mgf' to your reference library file in MGF or mzML format.)
#
# library_mgf <- "/path/to/reference_library.mgf"
# if (file.exists(library_mgf)) {
#     ref_spectra <- Spectra(library_mgf, backend = "MsBackendMgf")
#     # Build a Spectra object for query spectra
#     query_list <- lapply(seq_along(apex_spectra_list), function(i) {
#         pk <- apex_spectra_list[[i]]
#         if (is.na(pk)) return(NULL)
#         data.frame(mz = pk$mz, intensity = pk$intensity)
#     })
#     # Create Spectra object from query_list - consult Spectra documentation for exact constructor
# }
#
# For practical workflows many users export spectra and then use Python's matchms:
#   - Install matchms and library parsers (pip install matchms pymzml rè)
#   - Load query spectra (exported CSVs -> convert to matchms Spectrum objects)
#   - Load library (MGF, MassBank) and compute similarity (cosine)
#   - Keep top hits above similarity threshold (e.g., 0.6-0.7 for EI)
#
# -----------------------------
# 9) Save environment & session info
# -----------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
message("Session info saved to session_info.txt")

message("Pipeline finished. Results are in: ", out_dir)
message("Files generated (examples): feature_table_raw.csv, feature_table_filtered.csv, feature_table_normalized_tic.csv")
message("Next step: spectral library matching for annotation (see annotation guidance in the script).")
