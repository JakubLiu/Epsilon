Each record in the VCF output of Epsilon can be annotated with a precomputed CADD score
(for downloads see: ```https://cadd.gs.washington.edu/download```).

To annotate your VCF, please run:

```bash
epsilon_annotate_cadd --input_vcf [input vcf.gz] \
                      --cadd_db [downloaded cadd resource] \
                      --output_annotated_vcf [output vcf.gz]
```

The CADD score is then written to the ```INFO``` field of the VCF.