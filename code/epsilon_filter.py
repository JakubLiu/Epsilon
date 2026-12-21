#!/usr/bin/python3

import argparse
import math
import pysam
from scipy.stats import binom
from tqdm import tqdm


def get_read_evidence(bam, chrom, pos, ref):
    """
    Count REF and each observed non-reference base separately
    for forward and reverse reads.
    """

    counts = {
        "forward": {"ref": 0, "alt": {}},
        "reverse": {"ref": 0, "alt": {}},
    }

    observed_alts = set()

    for column in bam.pileup(
        chrom,
        pos,
        pos + 1,
        truncate=True,
        stepper="nofilter",
        min_base_quality=0,
        max_depth=1000000
    ):

        if column.reference_pos != pos:
            continue

        for pileup_read in column.pileups:

            if pileup_read.is_del or pileup_read.is_refskip:
                continue

            read = pileup_read.alignment
            qpos = pileup_read.query_position

            if qpos is None:
                continue

            base = read.query_sequence[qpos].upper()

            if base not in {"A", "C", "G", "T"}:
                continue

            strand = "reverse" if read.is_reverse else "forward"

            if base == ref:
                counts[strand]["ref"] += 1

            else:
                observed_alts.add(base)

                counts[strand]["alt"][base] = (
                    counts[strand]["alt"].get(base, 0) + 1
                )

    return counts, observed_alts


def log_binomial_likelihood(k, n, probability):
    """
    Calculate the binomial log likelihood, including
    the combinatorial term.
    """

    if n < 0 or k < 0 or k > n:
        return float("-inf")

    if not 0 <= probability <= 1:
        return float("-inf")

    if probability == 0:
        return 0.0 if k == 0 else float("-inf")

    if probability == 1:
        return 0.0 if k == n else float("-inf")

    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(probability)
        + (n - k) * math.log1p(-probability)
    )


def calculate_posterior(ref_count, alt_count, error_rate, prior):
    """
    Calculate the Bayesian posterior using the same
    Bayes-factor approach as the R implementation.

    H1: observed VAF = ALT / DP
    H0: sequencing error probability = ERR_RATE_PRED

    Special case:
    If ALT count is zero, posterior is exactly zero.
    """

    dp = ref_count + alt_count

    # No ALT observations: posterior is exactly zero.
    if alt_count == 0:
        vaf = 0.0 if dp > 0 else float("nan")
        return dp, vaf, 0.0

    if dp == 0:
        return dp, float("nan"), float("nan")

    if not 0 < prior < 1:
        raise ValueError(
            f"Prior must be between 0 and 1; got {prior}"
        )

    if not 0 <= error_rate <= 1:
        raise ValueError(
            f"Error rate must be between 0 and 1; got {error_rate}"
        )

    vaf = alt_count / dp

    log_likelihood_h1 = log_binomial_likelihood(
        alt_count,
        dp,
        vaf
    )

    log_likelihood_h0 = log_binomial_likelihood(
        alt_count,
        dp,
        error_rate
    )

    # Handle an impossible observation under H0.
    if log_likelihood_h0 == float("-inf"):
        posterior = 1.0

    else:

        log_bf = log_likelihood_h1 - log_likelihood_h0

        log_odds = (
            log_bf
            + math.log(prior)
            - math.log1p(-prior)
        )

        # Numerically stable logistic transformation.
        if log_odds >= 0:
            posterior = 1.0 / (1.0 + math.exp(-log_odds))
        else:
            exp_value = math.exp(log_odds)
            posterior = exp_value / (1.0 + exp_value)

    return dp, vaf, posterior


def calculate_binomial_pvalue(ref_count, alt_count, error_rate):
    """
    One-sided upper-tail binomial test:

    P(X >= observed ALT count | DP, error_rate)

    Equivalent to the R implementation:

    pbinom(AC - 1, size = DP, prob = eps,
           lower.tail = FALSE)
    """

    dp = ref_count + alt_count

    if dp == 0:
        return float("nan")

    return float(
        binom.sf(alt_count - 1, dp, error_rate)
    )


def strand_concordance(
    value_forward,
    value_reverse,
    threshold,
    direction
):
    """
    PASS if both strands make the same decision.
    FAIL if their decisions disagree.
    NA if either value is unavailable.

    Zero-coverage cases are handled separately
    in process_vcf() and are always assigned FAIL.
    """

    if not (
        math.isfinite(value_forward)
        and math.isfinite(value_reverse)
    ):
        return "NA"

    if direction == "above":

        decision_forward = value_forward > threshold
        decision_reverse = value_reverse > threshold

    elif direction == "below":

        decision_forward = value_forward < threshold
        decision_reverse = value_reverse < threshold

    else:
        raise ValueError(
            f"Unknown threshold direction: {direction}"
        )

    return (
        "PASS"
        if decision_forward == decision_reverse
        else "FAIL"
    )


def extends_homopolymer(fasta, chrom, pos, alt, min_length):
    """
    Check whether substituting ALT at the given position
    creates a homopolymer run of at least min_length.
    """

    contig_length = fasta.get_reference_length(chrom)

    left_count = 0
    p = pos - 1

    while p >= 0:

        base = fasta.fetch(chrom, p, p + 1).upper()

        if base != alt:
            break

        left_count += 1
        p -= 1

    right_count = 0
    p = pos + 1

    while p < contig_length:

        base = fasta.fetch(chrom, p, p + 1).upper()

        if base != alt:
            break

        right_count += 1
        p += 1

    total_length = left_count + 1 + right_count

    return total_length >= min_length


def get_info_float(variant, field):
    """Extract a scalar floating-point INFO value."""

    if field not in variant.info:
        raise ValueError(
            f"Missing INFO/{field} at "
            f"{variant.chrom}:{variant.pos}"
        )

    value = variant.info[field]

    if isinstance(value, tuple):

        if len(value) != 1:
            raise ValueError(
                f"INFO/{field} must be scalar at "
                f"{variant.chrom}:{variant.pos}"
            )

        value = value[0]

    value = float(value)

    if not math.isfinite(value):
        raise ValueError(
            f"Non-finite INFO/{field} at "
            f"{variant.chrom}:{variant.pos}"
        )

    return value


def fmt(value):
    """Format numerical output and represent NaN as NA."""

    if isinstance(value, float) and math.isnan(value):
        return "NA"

    if isinstance(value, float):
        return f"{value:.10g}"

    return str(value)


def process_vcf(
    vcf_path,
    bam_path,
    fasta_path,
    output_path,
    min_homopolymer,
    posterior_threshold,
    alpha,
    prior
):

    vcf = pysam.VariantFile(vcf_path)
    bam = pysam.AlignmentFile(bam_path, "rb")
    fasta = pysam.FastaFile(fasta_path)

    try:

        # Check that ERR_RATE_PRED is present in the VCF.
        required_info = {"ERR_RATE_PRED"}

        missing_info = required_info.difference(
            vcf.header.info.keys()
        )

        if missing_info:
            raise ValueError(
                "Input VCF header is missing INFO definitions: "
                + ", ".join(sorted(missing_info))
            )

        # Count VCF records first so tqdm can display percentage progress.
        total_variants = sum(1 for _ in vcf)
        vcf.close()
        vcf = pysam.VariantFile(vcf_path)

        print(f"Total VCF records to process: {total_variants:,}")

        columns = [
            "chrom",
            "start",
            "stop",
            "ref",
            "alt",
            "ERR_RATE_PRED",
            "PRIOR",

            "FWD_REF",
            "FWD_ALT",
            "FWD_DP",
            "FWD_VAF",
            "FWD_POSTERIOR",
            "FWD_PVAL",

            "REV_REF",
            "REV_ALT",
            "REV_DP",
            "REV_VAF",
            "REV_POSTERIOR",
            "REV_PVAL",

            "BAYES_STRAND_CONCORDANCE",
            "BINOMIAL_STRAND_CONCORDANCE",

            "ALT_BASES_OBSERVED",
            "ALT_BASES_STATUS",
            "POLY_STRETCH"
        ]

        with open(output_path, "w") as out:

            out.write("\t".join(columns) + "\n")

            for variant in tqdm(
                vcf,
                total=total_variants,
                desc="Processing VCF",
                unit="variants",
                dynamic_ncols=True
            ):

                chrom = variant.chrom
                pos = variant.start
                ref = variant.ref.upper()

                # SNVs only.
                if len(ref) != 1:
                    continue

                if ref not in {"A", "C", "G", "T"}:
                    raise ValueError(
                        f"Invalid reference base at "
                        f"{chrom}:{variant.pos}: {ref}"
                    )

                if not variant.alts:
                    continue

                # Read predicted error rate from the VCF.
                error_rate = get_info_float(
                    variant,
                    "ERR_RATE_PRED"
                )

                if not 0 <= error_rate <= 1:
                    raise ValueError(
                        f"ERR_RATE_PRED outside [0,1] at "
                        f"{chrom}:{variant.pos}: {error_rate}"
                    )

                # Prior comes from the command line.
                if not 0 < prior < 1:
                    raise ValueError(
                        f"PRIOR outside (0,1): {prior}"
                    )

                # Collect forward/reverse read evidence.
                counts, observed_alts = get_read_evidence(
                    bam,
                    chrom,
                    pos,
                    ref
                )

                observed_string = (
                    ",".join(sorted(observed_alts))
                    if observed_alts
                    else "."
                )

                # Criterion 1:
                # Only one distinct observed ALT base.
                alt_status = (
                    "PASS"
                    if len(observed_alts) == 1
                    else "FAIL"
                )

                # Process each VCF ALT independently.
                for alt in variant.alts:

                    alt = alt.upper()

                    if (
                        len(alt) != 1
                        or alt not in {"A", "C", "G", "T"}
                        or alt == ref
                    ):
                        continue

                    # --------------------------------------
                    # FORWARD AND REVERSE READ COUNTS
                    # --------------------------------------

                    fwd_ref = counts["forward"]["ref"]
                    fwd_alt = counts["forward"]["alt"].get(
                        alt,
                        0
                    )

                    rev_ref = counts["reverse"]["ref"]
                    rev_alt = counts["reverse"]["alt"].get(
                        alt,
                        0
                    )

                    # --------------------------------------
                    # BAYESIAN POSTERIOR: FORWARD
                    # --------------------------------------

                    fwd_dp, fwd_vaf, fwd_post = (
                        calculate_posterior(
                            fwd_ref,
                            fwd_alt,
                            error_rate,
                            prior
                        )
                    )

                    # --------------------------------------
                    # BAYESIAN POSTERIOR: REVERSE
                    # --------------------------------------

                    rev_dp, rev_vaf, rev_post = (
                        calculate_posterior(
                            rev_ref,
                            rev_alt,
                            error_rate,
                            prior
                        )
                    )

                    # --------------------------------------
                    # BINOMIAL P-VALUE: FORWARD
                    # --------------------------------------

                    fwd_pval = calculate_binomial_pvalue(
                        fwd_ref,
                        fwd_alt,
                        error_rate
                    )

                    # --------------------------------------
                    # BINOMIAL P-VALUE: REVERSE
                    # --------------------------------------

                    rev_pval = calculate_binomial_pvalue(
                        rev_ref,
                        rev_alt,
                        error_rate
                    )

                    # --------------------------------------
                    # STRAND COVERAGE REQUIREMENT
                    # --------------------------------------

                    # If either strand has zero total coverage,
                    # BOTH concordance criteria automatically FAIL.

                    if fwd_dp == 0 or rev_dp == 0:

                        bayes_concordance = "FAIL"
                        binomial_concordance = "FAIL"

                    else:

                        # ----------------------------------
                        # BAYESIAN STRAND CONCORDANCE
                        # ----------------------------------

                        bayes_concordance = strand_concordance(
                            fwd_post,
                            rev_post,
                            posterior_threshold,
                            "above"
                        )

                        # ----------------------------------
                        # BINOMIAL STRAND CONCORDANCE
                        # ----------------------------------

                        binomial_concordance = strand_concordance(
                            fwd_pval,
                            rev_pval,
                            alpha,
                            "below"
                        )

                    # --------------------------------------
                    # HOMOPOLYMER FILTER
                    # --------------------------------------

                    is_poly = extends_homopolymer(
                        fasta,
                        chrom,
                        pos,
                        alt,
                        min_homopolymer
                    )

                    poly_status = (
                        "FAIL" if is_poly else "PASS"
                    )

                    # --------------------------------------
                    # WRITE OUTPUT
                    # --------------------------------------

                    row = [
                        chrom,
                        pos,
                        pos + 1,
                        ref,
                        alt,
                        fmt(error_rate),
                        fmt(prior),

                        fwd_ref,
                        fwd_alt,
                        fwd_dp,
                        fmt(fwd_vaf),
                        fmt(fwd_post),
                        fmt(fwd_pval),

                        rev_ref,
                        rev_alt,
                        rev_dp,
                        fmt(rev_vaf),
                        fmt(rev_post),
                        fmt(rev_pval),

                        bayes_concordance,
                        binomial_concordance,

                        observed_string,
                        alt_status,
                        poly_status
                    ]

                    out.write(
                        "\t".join(map(str, row)) + "\n"
                    )

    finally:

        vcf.close()
        bam.close()
        fasta.close()

    print("Finished processing VCF.")
    print(f"Output: {output_path}")


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Calculate strand-specific Bayesian posteriors, "
            "binomial p-values and strand concordance."
        )
    )

    parser.add_argument(
        "--vcf",
        required=True,
        help="Input VCF file"
    )

    parser.add_argument(
        "--bam",
        required=True,
        help="Input BAM file"
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Reference FASTA file"
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output TSV file"
    )

    parser.add_argument(
        "--min-homopolymer",
        type=int,
        default=5,
        help="Minimum homopolymer length (default: 5)"
    )

    parser.add_argument(
        "--posterior-threshold",
        type=float,
        default=0.5,
        help="Bayesian posterior threshold (default: 0.5)"
    )

    parser.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        help="Binomial significance threshold (default: 0.05)"
    )

    parser.add_argument(
        "--prior",
        type=float,
        required=True,
        help="Prior probability of a variant (between 0 and 1)"
    )

    args = parser.parse_args()

    if args.min_homopolymer < 1:
        parser.error("--min-homopolymer must be at least 1")

    if not 0 < args.posterior_threshold < 1:
        parser.error(
            "--posterior-threshold must be between 0 and 1"
        )

    if not 0 < args.alpha < 1:
        parser.error(
            "--alpha must be between 0 and 1"
        )

    if not 0 < args.prior < 1:
        parser.error(
            "--prior must be between 0 and 1"
        )

    process_vcf(
        args.vcf,
        args.bam,
        args.fasta,
        args.output,
        args.min_homopolymer,
        args.posterior_threshold,
        args.alpha,
        args.prior
    )


if __name__ == "__main__":
    main()
