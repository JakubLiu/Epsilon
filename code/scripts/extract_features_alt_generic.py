#!/usr/bin/python

import pysam
import pandas as pd
import numpy as np
from mpi4py import MPI
import os


# ============================================================
# Output columns
# ============================================================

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


# ============================================================
# Helper functions
# ============================================================

def gc_fraction(seq):

    seq = seq.upper()

    if len(seq) == 0:
        return np.nan

    gc = seq.count("G") + seq.count("C")

    return gc / len(seq)


def split_chunks(lst, n):

    return np.array_split(lst, n)


# ============================================================
# Merge MPI rank outputs
# ============================================================

def merge_rank_outputs(outdir, output_prefix, n_ranks, delete_temp=True):

    dfs = []

    for r in range(n_ranks):

        infile = os.path.join(
            outdir,
            f"{output_prefix}.rank{r}.txt"
        )

        if os.path.exists(infile):

            print(f"Reading {infile}", flush=True)

            try:

                df = pd.read_csv(infile)

                if not df.empty:
                    dfs.append(df)

            except pd.errors.EmptyDataError:

                print(
                    f"WARNING: {infile} is empty. Skipping.",
                    flush=True
                )

        else:

            print(
                f"WARNING: {infile} does not exist.",
                flush=True
            )

    if len(dfs) > 0:

        merged_df = pd.concat(
            dfs,
            ignore_index=True
        )

    else:

        merged_df = pd.DataFrame(
            columns=OUTPUT_COLUMNS
        )

    if merged_df.empty:

        print(
            "WARNING: The merged output contains 0 rows. "
            "No features were extracted from any rank.",
            flush=True
        )

    else:

        print(
            f"Successfully merged {len(merged_df)} rows.",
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


# ============================================================
# Feature extraction
# ============================================================

def extract_features_alt_generic(
    bamlist,
    reference_genome,
    loci_list,
    output_file_prefix="output",
    outdir="negative_control_data",
    window_size=100
):

    comm = MPI.COMM_WORLD

    rank = comm.Get_rank()
    size = comm.Get_size()

    # --------------------------------------------------------
    # Distribute loci across MPI ranks
    # --------------------------------------------------------

    if rank == 0:

        loci_df = pd.read_csv(loci_list)

        # REQUIRED COLUMNS:
        # chrom, pos, ref

        loci = loci_df[
            ["chrom", "pos", "ref"]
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

    else:

        bamlist = None
        chunks = None

    bamlist = comm.bcast(
        bamlist,
        root=0
    )

    local_loci = comm.scatter(
        chunks,
        root=0
    )

    # --------------------------------------------------------
    # Open BAM and reference files
    # --------------------------------------------------------

    bam_handles = [
        pysam.AlignmentFile(bam, "rb")
        for bam in bamlist
    ]

    fasta = pysam.FastaFile(reference_genome)

    results = []

    # --------------------------------------------------------
    # Process local loci
    # --------------------------------------------------------

    for idx, (chrom, pos, ref) in enumerate(local_loci):

        chrom = str(chrom)

        pos = int(pos)

        ref = ref.upper()

        print(
            f"[rank {rank}] processing {chrom}:{pos}",
            flush=True
        )

        # ----------------------------------------------------
        # Extract sequence context
        # ----------------------------------------------------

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

        # ----------------------------------------------------
        # Process all BAM files
        # ----------------------------------------------------

        for bam_path, bam in zip(bamlist, bam_handles):

            sample_id = os.path.basename(bam_path)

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

            # ------------------------------------------------
            # Iterate over reads at the current position
            # ------------------------------------------------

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

                strand = "-" if read.is_reverse else "+"

                # ------------------------------------------------
                # Count reference and alternative bases
                # ------------------------------------------------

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

            # ------------------------------------------------
            # Calculate coverage
            # ------------------------------------------------

            coverage = (
                ref_count
                + alt_count_generic
            )

            if coverage == 0:
                continue

            # ------------------------------------------------
            # Calculate read-level summaries
            # ------------------------------------------------

            median_mapQ = (
                np.median(mapqs)
                if mapqs
                else np.nan
            )

            median_baseQ = (
                np.median(baseqs)
                if baseqs
                else np.nan
            )

            mismatches = (
                np.mean(
                    np.array(mismatch_values) > 0
                )
                if mismatch_values
                else np.nan
            )

            # ------------------------------------------------
            # Store results
            # ------------------------------------------------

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

    # --------------------------------------------------------
    # Write rank-specific output
    # --------------------------------------------------------

    os.makedirs(
        outdir,
        exist_ok=True
    )

    # Explicit columns ensure that empty ranks still write
    # a valid CSV header.

    local_df = pd.DataFrame(
        results,
        columns=OUTPUT_COLUMNS
    )

    outfile = os.path.join(
        outdir,
        f"{output_file_prefix}.rank{rank}.txt"
    )

    local_df.to_csv(
        outfile,
        index=False
    )

    print(
        f"[rank {rank}] wrote {outfile} "
        f"({len(local_df)} rows)",
        flush=True
    )

    # --------------------------------------------------------
    # Close files
    # --------------------------------------------------------

    for bam in bam_handles:
        bam.close()

    fasta.close()

    # --------------------------------------------------------
    # Synchronize MPI ranks
    # --------------------------------------------------------

    comm.Barrier()

    # --------------------------------------------------------
    # Merge outputs on rank 0
    # --------------------------------------------------------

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
