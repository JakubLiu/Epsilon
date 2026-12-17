import argparse
import csv
import pysam

"""
                           How to run:
python3 bed_to_epsilon.py \
    --input input.bed \
    --output epsilon_input.csv \
    --fasta reference.fa
"""

def convert_bed_to_epsilon(input_bed, output_csv, reference_fasta,
                           bed_coordinates=1):
    """
    Convert a BED file into Epsilon CSV format:
    chrom,pos,ref

    Arguments:
        input_bed: Input BED file.
        output_csv: Output CSV file.
        reference_fasta: Reference FASTA file.
        bed_coordinates: Coordinate convention of input BED (0 or 1).

    For single-base intervals:

        1-based BED: start == end
        0-based BED: end == start + 1

    Output positions are always 1-based.
    """

    fasta = pysam.FastaFile(reference_fasta)

    with open(input_bed, "r") as bed_file, \
         open(output_csv, "w", newline="") as out_file:

        writer = csv.writer(out_file)

        writer.writerow(["chrom", "pos", "ref"])

        for line_number, line in enumerate(bed_file, start=1):

            if not line.strip() or line.startswith("#"):
                continue

            fields = line.strip().split()

            if len(fields) < 3:
                raise ValueError(
                    f"Invalid BED record at line {line_number}: {line}"
                )

            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])

            if bed_coordinates == 1:

                if start != end:
                    raise ValueError(
                        f"Line {line_number}: expected a single-base "
                        f"1-based interval (start == end), "
                        f"got {start}-{end}"
                    )

                pos = start

            else:

                if end != start + 1:
                    raise ValueError(
                        f"Line {line_number}: expected a single-base "
                        f"0-based interval (end == start + 1), "
                        f"got {start}-{end}"
                    )

                pos = start + 1

            # FASTA fetch uses 0-based, half-open coordinates
            ref = fasta.fetch(chrom, pos - 1, pos).upper()

            if len(ref) != 1:
                raise ValueError(
                    f"Could not retrieve reference base at {chrom}:{pos}"
                )

            writer.writerow([chrom, pos, ref])

    fasta.close()

    print(f"Conversion completed: {output_csv}")


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Convert BED to Epsilon CSV format"
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Input BED file"
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output CSV file"
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Reference FASTA file"
    )

    parser.add_argument(
        "--bed-coordinates",
        type=int,
        choices=[0, 1],
        default=1,
        help="BED coordinate convention: 0 (0-based) or 1 (1-based). Default: 1"
    )

    args = parser.parse_args()

    convert_bed_to_epsilon(
        input_bed=args.input,
        output_csv=args.output,
        reference_fasta=args.fasta,
        bed_coordinates=args.bed_coordinates
    )
