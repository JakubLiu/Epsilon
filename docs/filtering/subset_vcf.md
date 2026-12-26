The VCF file that has been annotated with the filtration results, can be subset to any
user defined combination of filtering results. This can be done by using the following command:

```bash
subset_annotated_vcf --input --output --expression
```

For example:

```bash
subset_annotated_vcf --input annotated.vcf.gz \
        --output filtered_annotated.vcf.gz \
        --expression 'INFO/EPSILON_BAYES_STRAND="PASS" && INFO/EPSILON_BINOMIAL_STRAND="PASS" && INFO/EPSILON_ALT_BASES="PASS" && INFO EPSILON_HOMOPOLYMER="PASS"'
```

Note that ```--expression``` follows the ```bcftools``` syntax.