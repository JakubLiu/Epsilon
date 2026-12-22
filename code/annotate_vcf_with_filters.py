#!/usr/bin/env python3

import argparse
import csv
import pysam
from tqdm import tqdm


# TSV column -> VCF INFO annotation
FILTERS = {
    "EPSILON_BAYES_STRAND": "BAYES_STRAND_CONCORDANCE",
    "EPSILON_BINOMIAL_STRAND": "BINOMIAL_STRAND_CONCORDANCE",
    "EPSILON_ALT_BASES": "ALT_BASES_STATUS",
    "EPSILON_HOMOPOLYMER": "POLY_STRETCH",
}


def load_filtration_results(tsv_file):

    results = {}

    duplicate_count = 0
    conflicting_count = 0

    required_columns = {
        "chrom",
        "stop",
        "ref",
        "alt",
        *FILTERS.values()
    }

    print("Loading filtration results...")

    with open(tsv_file, "r") as f:

        reader = csv.DictReader(f, delimiter="\t")

        missing = required_columns.difference(
            reader.fieldnames or []
        )

        if missing:
            raise ValueError(
                f"Missing TSV columns: {sorted(missing)}"
            )

        for row in reader:

            # TSV stop corresponds directly to VCF POS.
            key = (
                row["chrom"],
                int(row["stop"]),
                row["ref"],
                row["alt"]
            )

            # Normalize annotation values.
            annotations = {}

            for column in FILTERS.values():

                value = row[column].strip().upper()

                if value not in {"PASS", "FAIL"}:
                    raise ValueError(
                        f"Unexpected value '{value}' "
                        f"for {column} at {key}"
                    )

                annotations[column] = value

            # First occurrence of the variant.
            if key not in results:

                results[key] = annotations

            else:

                duplicate_count += 1

                existing = results[key]

                # Resolve each annotation independently.
                for column in FILTERS.values():

                    old_value = existing[column]
                    new_value = annotations[column]

                    if old_value != new_value:

                        conflicting_count += 1

                    # Conservative resolution:
                    # FAIL takes precedence over PASS.
                    if old_value == "FAIL" or new_value == "FAIL":

                        existing[column] = "FAIL"

                    else:

                        existing[column] = "PASS"

    print(f"Loaded {len(results):,} unique filtration records.")
    print(f"Duplicate records: {duplicate_count:,}")
    print(f"Conflicting annotation values: {conflicting_count:,}")

    return results


def annotate_vcf(vcf_in, tsv_in, vcf_out):

    # Load filtration results.
    results = load_filtration_results(tsv_in)

    # Open input VCF.
    vcf = pysam.VariantFile(vcf_in)

    # Add INFO definitions.
    for info_id, column in FILTERS.items():

        if info_id not in vcf.header.info:

            vcf.header.add_line(
                f'##INFO=<ID={info_id},Number=A,'
                f'Type=String,'
                f'Description="EPSILON filtration result: {column}">'
            )

    # Select output mode.
    mode = "wz" if vcf_out.endswith(".gz") else "w"

    output = pysam.VariantFile(
        vcf_out,
        mode,
        header=vcf.header
    )

    # Count VCF records for percentage progress.
    total = sum(1 for _ in vcf)

    vcf.close()
    vcf = pysam.VariantFile(vcf_in)

    print(f"Annotating {total:,} VCF records...")

    matched = 0
    unmatched = 0

    # Process VCF.
    for record in tqdm(
        vcf,
        total=total,
        desc="Annotating VCF",
        unit="variants"
    ):

        # Translate record to the updated output header.
        record.translate(output.header)

        if record.alts:

            # One annotation value per ALT allele.
            annotations = {
                info_id: []
                for info_id in FILTERS
            }

            for alt in record.alts:

                key = (
                    record.chrom,
                    record.pos,
                    record.ref,
                    alt
                )

                row = results.get(key)

                if row is None:

                    unmatched += 1

                    # Missing annotation.
                    for info_id in FILTERS:
                        annotations[info_id].append(".")

                else:

                    matched += 1

                    # Retrieve resolved filter results.
                    for info_id, column in FILTERS.items():

                        value = row[column]

                        annotations[info_id].append(value)

            # Write INFO annotations.
            for info_id, values in annotations.items():

                record.info[info_id] = tuple(values)

        output.write(record)

    vcf.close()
    output.close()

    print("\nAnnotation finished.")
    print("-----------------------------")
    print(f"Matched ALT alleles:   {matched:,}")
    print(f"Unmatched ALT alleles: {unmatched:,}")
    print(f"Output VCF: {vcf_out}")
    print("-----------------------------")


def main():

    parser = argparse.ArgumentParser(
        description="Annotate VCF with EPSILON filtration results."
    )

    parser.add_argument(
        "--vcf",
        required=True,
        help="Input VCF"
    )

    parser.add_argument(
        "--tsv",
        required=True,
        help="Filtration results TSV"
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output annotated VCF"
    )

    args = parser.parse_args()

    annotate_vcf(
        args.vcf,
        args.tsv,
        args.output
    )


if __name__ == "__main__":
    main()
