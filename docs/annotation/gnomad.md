To filter out potential germline variants falsely called as somatic SNV's, the user can annotate the called variants with population variant allele fractions from the
gnomAD resource (```https://gnomad.broadinstitute.org/downloads```). The annotation can be achieved by executing the following command:

```bash
epsilon_gnomad_annotate --input_vcf [input vcf.gz] --gnomad [path to the gnomad VCF] --output_vcf [output annotated vcf.gz]
```

The population allele fractions will be written to the ```INFO``` field of the VCF.