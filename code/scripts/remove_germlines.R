
#!/usr/bin/Rscript

library(data.table)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
    stop(
        "Usage: Rscript remove_germlines.R ",
        "tumor.vcf.gz normal.vcf.gz output.vcf.gz"
    )
}

tumor_path  <- args[1]
normal_path <- args[2]
output_path <- args[3]

if (!file.exists(tumor_path)) {
    stop("Tumor VCF not found: ", tumor_path)
}

if (!file.exists(normal_path)) {
    stop("Normal VCF not found: ", normal_path)
}


# ============================================================
# Read VCF header
# ============================================================

read_vcf_header <- function(path) {

    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
        gzfile(path, open = "rt")
    } else {
        file(path, open = "rt")
    }

    on.exit(close(con))

    header <- character()

    repeat {

        line <- readLines(con, n = 1L, warn = FALSE)

        if (length(line) == 0L) {
            break
        }

        if (startsWith(line, "#")) {
            header <- c(header, line)
        } else {
            break
        }
    }

    if (!any(startsWith(header, "#CHROM"))) {
        stop("Could not find #CHROM header in ", path)
    }

    header
}


# ============================================================
# Read VCF records
# Supports empty VCFs containing only headers
# ============================================================

read_vcf <- function(path) {

    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) {
        gzfile(path, open = "rt")
    } else {
        file(path, open = "rt")
    }

    on.exit(close(con))

    col_header <- NULL

    repeat {

        line <- readLines(con, n = 1L, warn = FALSE)

        if (length(line) == 0L) {
            break
        }

        if (startsWith(line, "#CHROM\t")) {
            col_header <- line
            break
        }
    }

    if (is.null(col_header)) {
        stop("Could not find the #CHROM header in: ", path)
    }

    col_names <- strsplit(
        col_header,
        "\t",
        fixed = TRUE
    )[[1]]

    # Read all lines after the header.
    data_lines <- readLines(con, warn = FALSE)

    # Remove empty lines.
    data_lines <- data_lines[nzchar(data_lines)]

    # Return an empty table with the correct columns
    # when the VCF contains no variant records.
    if (length(data_lines) == 0L) {

        message("No variant records found in: ", path)

        data <- as.data.table(
            setNames(
                replicate(
                    length(col_names),
                    character(),
                    simplify = FALSE
                ),
                col_names
            )
        )

        return(data)
    }

    # Read variant records.
    data <- fread(
        text = paste(data_lines, collapse = "\n"),
        sep = "\t",
        header = FALSE,
        na.strings = NULL,
        quote = "",
        check.names = FALSE,
        showProgress = FALSE
    )

    if (ncol(data) != length(col_names)) {
        stop(
            "Column count mismatch in ", path,
            ". Header has ", length(col_names),
            " columns, but data has ", ncol(data), " columns."
        )
    }

    setnames(data, col_names)

    data
}


# ============================================================
# Read tumour and normal VCFs
# ============================================================

message("Reading tumour VCF: ", tumor_path)

tumor <- read_vcf(tumor_path)

message("Reading normal VCF: ", normal_path)

normal <- read_vcf(normal_path)

# Use the tumour VCF header for the output.
vcf_header <- read_vcf_header(tumor_path)


# ============================================================
# Check required VCF columns
# ============================================================

key_cols <- c("#CHROM", "POS", "REF", "ALT")

if (!all(key_cols %in% names(tumor))) {

    stop(
        "Tumor VCF is missing required columns: ",
        paste(setdiff(key_cols, names(tumor)), collapse = ", ")
    )
}

if (!all(key_cols %in% names(normal))) {

    stop(
        "Normal VCF is missing required columns: ",
        paste(setdiff(key_cols, names(normal)), collapse = ", ")
    )
}


# ============================================================
# Normalize key-column types
# ============================================================

tumor[, `#CHROM` := as.character(`#CHROM`)]
tumor[, POS := as.integer(POS)]
tumor[, REF := as.character(REF)]
tumor[, ALT := as.character(ALT)]

normal[, `#CHROM` := as.character(`#CHROM`)]
normal[, POS := as.integer(POS)]
normal[, REF := as.character(REF)]
normal[, ALT := as.character(ALT)]


# ============================================================
# Remove tumour variants also present in normal
# Matching is based on exact CHROM/POS/REF/ALT combinations.
# ============================================================

setkeyv(normal, key_cols)

tumor_filtered <- tumor[
    !normal,
    on = key_cols
]


# ============================================================
# Report results
# ============================================================

message("----------------------------------------")
message("Tumor records:    ", nrow(tumor))
message("Normal records:   ", nrow(normal))
message("Remaining records:", nrow(tumor_filtered))
message("----------------------------------------")


# ============================================================
# Prepare output directory
# ============================================================

output_dir <- dirname(output_path)

if (!dir.exists(output_dir)) {
    dir.create(
        output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )
}


# ============================================================
# Write uncompressed VCF
# ============================================================

tmp_vcf <- tempfile(fileext = ".vcf")

writeLines(vcf_header, tmp_vcf)

if (nrow(tumor_filtered) > 0L) {

    fwrite(
        tumor_filtered,
        file = tmp_vcf,
        sep = "\t",
        append = TRUE,
        col.names = FALSE,
        quote = FALSE,
        na = "."
    )
}


# ============================================================
# Compress and index output if required
# ============================================================

if (grepl("\\.vcf\\.gz$", output_path, ignore.case = TRUE)) {

    if (!nzchar(Sys.which("bgzip"))) {
        stop("bgzip is required to create a BGZF-compressed VCF")
    }

    if (!nzchar(Sys.which("tabix"))) {
        stop("tabix is required to index the output VCF")
    }

    status <- system2(
        "bgzip",
        args = c("-c", shQuote(tmp_vcf)),
        stdout = output_path
    )

    if (status != 0L) {
        unlink(tmp_vcf)
        stop("bgzip failed")
    }

    status <- system2(
        "tabix",
        args = c("-f", "-p", "vcf", shQuote(output_path))
    )

    if (status != 0L) {
        unlink(tmp_vcf)
        stop("tabix indexing failed")
    }

} else {

    if (!file.copy(
        tmp_vcf,
        output_path,
        overwrite = TRUE
    )) {
        unlink(tmp_vcf)
        stop("Failed to write output VCF")
    }
}


# ============================================================
# Cleanup
# ============================================================

unlink(tmp_vcf)

message("Wrote filtered VCF: ", output_path)
