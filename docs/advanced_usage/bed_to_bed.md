The discrepancy between 0 and 1-based intervals in computational genomics often leads to errors (or more dangerously: silent errors). This is especially true for genomic intervals that are 1 base pair long.

Often in a genomic pipeline an interval bed file stemming from commonly used tools like Samtools or BCFtools will need to be processed in order to be a valid input for Epsilon. It is perfectly possible to right a custom script to do this, but for convenience the converter ```bed_to_epsilon.py``` can be used. The script needs to be run as follows:

```bash
python3 bed_to_epsilon.py \
    --input input.bed \
    --output epsilon_input.csv \
    --fasta reference.fa \
    --bed-coordinates 1
```

The ```--bed-coordinates``` parameter defines if the ```--input``` bed file is 0 or 1 based, note that the default value is a 1 based format.