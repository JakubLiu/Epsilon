
#!/usr/bin/python

import pysam
import pandas as pd
import numpy as np
from mpi4py import MPI
import os


# --------------------------------------------------
# OUTPUT COLUMNS
# --------------------------------------------------

OUTPUT_COLUMNS = [
    "chrom",
    "pos",
    "ref",
    "sampleID",
    "general_alt_counts",
    "ref_counts",
    "alt_A",
    "alt_C",
    "alt_G",
    "alt_T",
    "coverage",
    "mismatches",
    "median_mapQ",
    "median_baseQ",
    "GGC_upstream",
    "CGG_downstream",
    "GGT_upstream",
    "TGG_downstream",
    "GC_content",
    "ref_R1",
    "ref_R2",
    "alt_R1",
    "alt_R2"
]


# --------------------------------------------------
# HELPER FUNCTIONS
# --------------------------------------------------

def gc_fraction(seq):

    if not seq:
        return np.nan

    seq = seq.upper()
    gc = seq.count("G") + seq.count("C")

    return gc / len(seq)


def split_chunks(lst, n):

    return np.array_split(lst, n)


# --------------------------------------------------
# MERGE MPI OUTPUTS
# --------------------------------------------------

def merge_rank_outputs(
    outdir,
    output_prefix,
    n_ranks,
    delete_temp=True
):

    dfs = []

    for r in range(n_ranks):

        infile = os.path.join(
            outdir,
            f"{output_prefix}.rank{r}.txt"
        )

        if not os.path.exists(infile):

            print(
                f"WARNING: {infile} does not exist.",
                flush=True
            )

            continue

        print(f"Reading {infile}", flush=True)

        # Skip genuinely zero-byte files
        if os.path.getsize(infile) == 0:

            print(
                f"WARNING: Empty file, skipping: {infile}",
                flush=True
            )

            continue

        try:

            df = pd.read_csv(infile)

            # Check that the expected columns exist
            if list(df.columns) != OUTPUT_COLUMNS:

                raise ValueError(
                    f"Unexpected columns in {infile}: "
                    f"{list(df.columns)}"
                )

            if df.empty:

                print(
                    f"Rank {r} contains no records.",
                    flush=True
                )

                continue

            dfs.append(df)

        except pd.errors.EmptyDataError:

            print(
                f"WARNING: Empty CSV file: {infile}",
                flush=True
            )

    # Merge all non-empty rank outputs
    if len(dfs) > 0:

        merged_df = pd.concat(
            dfs,
            ignore_index=True
        )

    else:

        print(
            "WARNING: No features extracted from any rank.",
            flush=True
        )

        merged_df = pd.DataFrame(
            columns=OUTPUT_COLUMNS
        )

    print(
        f"Total merged rows: {len(merged_df)}",
        flush=True
    )

    merged_file = os.path.join(
        outdir,
        f"{output_prefix}.txt"
    )

    merged_df.to_csv(
        merged_file,
        index=False
    )

    print(
        f"Merged output written to {merged_file}",
        flush=True
    )

    # Delete temporary files only after successful merge
    if delete_temp:

        for r in range(n_ranks):

            infile = os.path.join(
                outdir,
                f"{output_prefix}.rank{r}.txt"
            )

            if os.path.exists(infile):
                os.remove(infile)

        print(
            "Temporary rank files deleted.",
            flush=True
        )


# --------------------------------------------------
# MAIN FEATURE EXTRACTION
# --------------------------------------------------

def extract_features_alt_generic(
    bamlist,
    reference_genome,
    loci_list,
    output_file_prefix="output",
    outdir="tumor_data",
    window_size=100
):

    comm = MPI.COMM_WORLD

    rank = comm.Get_rank()
    size = comm.Get_size()

    # --------------------------------------------------
    # READ INPUTS ON RANK 0
    # --------------------------------------------------

    if rank == 0:

        loci_df = pd.read_csv(loci_list)

        required_columns = ["chrom", "pos", "ref"]

        if not all(
            col in loci_df.columns
            for col in required_columns
        ):

            raise ValueError(
                f"Loci file must contain columns: {required_columns}"
            )

        loci = loci_df[
            required_columns
        ].values.tolist()

        with open(bamlist) as f:

            bamlist = [
                x.strip()
                for x in f
                if x.strip()
            ]

        chunks = split_chunks(
            loci,
            size
        )

        print(
            f"Total loci: {len(loci)}",
            flush=True
        )

        print(
            f"MPI ranks: {size}",
            flush=True
        )

    else:

        bamlist = None
        chunks = None

    # --------------------------------------------------
    # DISTRIBUTE INPUTS
    # --------------------------------------------------

    bamlist = comm.bcast(
        bamlist,
        root=0
    )

    local_loci = comm.scatter(
        chunks,
        root=0
    )

    print(
        f"[rank {rank}] received {len(local_loci)} loci",
        flush=True
    )

    # --------------------------------------------------
    # OPEN BAM AND FASTA FILES
    # --------------------------------------------------

    bam_handles = [
        pysam.AlignmentFile(bam, "rb")
        for bam in bamlist
    ]

    fasta = pysam.FastaFile(
        reference_genome
    )

    results = []

    # --------------------------------------------------
    # PROCESS LOCAL LOCI
    # --------------------------------------------------

    for idx, (chrom, pos, ref) in enumerate(local_loci):

        chrom = str(chrom)
        pos = int(pos)
        ref = str(ref).upper()

        print(
            f"[rank {rank}] processing {chrom}:{pos}",
            flush=True
        )

        # Context window
        start = max(
            0,
            pos - window_size // 2
        )

        end = pos + window_size // 2

        context = fasta.fetch(
            chrom,
            start,
            end
        ).upper()

        center = len(context) // 2

        GGC_upstream = int(
            "GGC" in context[:center]
        )

        CGG_downstream = int(
            "CGG" in context[center:]
        )

        GGT_upstream = int(
            "GGT" in context[:center]
        )

        TGG_downstream = int(
            "TGG" in context[center:]
        )

        GC_content = gc_fraction(context)

        # --------------------------------------------------
        # PROCESS EACH BAM
        # --------------------------------------------------

        for bam_path, bam in zip(
            bamlist,
            bam_handles
        ):

            sample_id = os.path.basename(
                bam_path
            )

            ref_count = 0
            alt_count_generic = 0

            alt_A = 0
            alt_C = 0
            alt_G = 0
            alt_T = 0

            mapqs = []
            baseqs = []
            mismatch_values = []

            ref_R1 = 0
            ref_R2 = 0
            alt_R1 = 0
            alt_R2 = 0

            # Fetch reads overlapping the position
            for read in bam.fetch(
                chrom,
                pos - 1,
                pos
            ):

                if read.is_unmapped:
                    continue

                if read.is_duplicate:
                    continue

                if read.mapping_quality == 0:
                    continue

                aligned_pairs = read.get_aligned_pairs(
                    matches_only=False
                )

                query_pos = None

                for qpos, rpos in aligned_pairs:

                    if rpos == pos - 1:

                        query_pos = qpos
                        break

                if query_pos is None:
                    continue

                if query_pos >= len(read.query_sequence):
                    continue

                base = read.query_sequence[
                    query_pos
                ].upper()

                if base == "N":
                    continue

                if read.query_qualities is None:
                    continue

                baseq = read.query_qualities[
                    query_pos
                ]

                mapq = read.mapping_quality

                mapqs.append(mapq)
                baseqs.append(baseq)

                try:

                    nm = read.get_tag("NM")

                except KeyError:

                    nm = 0

                mismatch_values.append(nm)

                strand = (
                    "-" if read.is_reverse else "+"
                )

                if base == ref:

                    ref_count += 1

                    if strand == "+":

                        ref_R1 += 1

                    else:

                        ref_R2 += 1

                else:

                    alt_count_generic += 1

                    if base == "A":

                        alt_A += 1

                    elif base == "C":

                        alt_C += 1

                    elif base == "G":

                        alt_G += 1

                    elif base == "T":

                        alt_T += 1

                    if strand == "+":

                        alt_R1 += 1

                    else:

                        alt_R2 += 1

            # --------------------------------------------------
            # SUMMARIZE COVERAGE
            # --------------------------------------------------

            coverage = (
                ref_count +
                alt_count_generic
            )

            if coverage == 0:
                continue

            median_mapQ = (
                np.median(mapqs)
                if mapqs else np.nan
            )

            median_baseQ = (
                np.median(baseqs)
                if baseqs else np.nan
            )

            mismatches = np.mean(
                np.array(mismatch_values) > 0
            ) if mismatch_values else np.nan

            # --------------------------------------------------
            # STORE RESULT
            # --------------------------------------------------

            row = {

                "chrom": chrom,
                "pos": pos,
                "ref": ref,

                "sampleID": sample_id,

                "general_alt_counts": alt_count_generic,
                "ref_counts": ref_count,

                "alt_A": alt_A,
                "alt_C": alt_C,
                "alt_G": alt_G,
                "alt_T": alt_T,

                "coverage": coverage,

                "mismatches": mismatches,

                "median_mapQ": median_mapQ,
                "median_baseQ": median_baseQ,

                "GGC_upstream": GGC_upstream,
                "CGG_downstream": CGG_downstream,
                "GGT_upstream": GGT_upstream,
                "TGG_downstream": TGG_downstream,

                "GC_content": GC_content,

                "ref_R1": ref_R1,
                "ref_R2": ref_R2,
                "alt_R1": alt_R1,
                "alt_R2": alt_R2

            }

            results.append(row)

    # --------------------------------------------------
    # WRITE LOCAL OUTPUT
    # --------------------------------------------------

    os.makedirs(
        outdir,
        exist_ok=True
    )

    local_df = pd.DataFrame(
        results,
        columns=OUTPUT_COLUMNS
    )

    outfile = os.path.join(
        outdir,
        f"{output_file_prefix}.rank{rank}.txt"
    )

    # Always write headers, even when there are zero rows
    local_df.to_csv(
        outfile,
        index=False
    )

    print(
        f"[rank {rank}] wrote {outfile} "
        f"({len(local_df)} rows)",
        flush=True
    )

    # --------------------------------------------------
    # CLOSE FILES
    # --------------------------------------------------

    for bam in bam_handles:
        bam.close()

    fasta.close()

    # --------------------------------------------------
    # SYNCHRONIZE MPI RANKS
    # --------------------------------------------------

    comm.Barrier()

    # --------------------------------------------------
    # MERGE OUTPUTS ON RANK 0
    # --------------------------------------------------

    if rank == 0:

        merge_rank_outputs(
            outdir=outdir,
            output_prefix=output_file_prefix,
            n_ranks=size,
            delete_temp=True
        )

        print(
            "All ranks completed.",
            flush=True
        )

        print("\n", flush=True)
