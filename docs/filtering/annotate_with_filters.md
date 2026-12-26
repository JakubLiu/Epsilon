The raw VCF file that is the output of Epsilon can be annotated with filters that aim to remove
false positive variant calls. For more information about the meaning of the filters, please refer to the paper.
To annotate, the variant calls, the following config file needs to be populated:

```bash
vcf: # input vcf (raw epsilon output vcf)
bam: 
reference_genome: 
prior: 0.05
output_filtration_file: "output.tsv"
output_filtered_vcf: "output.annotated.vcf.gz"
```

The ```output_filtered_vcf``` defines the path to the VCF files that is annotated. The information about which filters have been passed or failed by the given variant call are written to the ```INFO``` field in the VCF.

To performe the annotation, please run the following command:

```bash
epsilon_filter --config [config file] --jobs [number of parallel jobs]
```