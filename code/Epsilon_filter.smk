vcf_in = config['vcf']
bam = config['bam']
ref = config['reference_genome']
prior = config['prior']
tsv_out = config['output_filtration_file']
vcf_out = config['output_filtered_vcf']



rule all:
    input:
        vcf_out

rule reheader_vcf:
    resources:
        mem_mb = 32000
    input:
        vcf_in
    output:
        f'{vcf_in}.rehead.vcf'
    params:
        reference_index = f'{ref}.fai'
    shell:
        """
        bcftools reheader -f {params.reference_index} {input} -o {output}
        """

rule bgzip:
    resources:
        mem_mb = 32000
    input:
        f'{vcf_in}.rehead.vcf'
    output:
        f'{vcf_in}.rehead.vcf.gz'
    shell:
        """
        bgzip {input} -o {output}
        tabix -p vcf {output}
        """


rule filter:
    resources:
        mem_mb = 32000
    input:
        f'{vcf_in}.rehead.vcf.gz'
    output:
        tsv_out
    params:
        BAM = bam,
        REF = ref,
        PRIOR = prior
    shell:
        """
        python3 epsilon_filter.py \
            --vcf {input} \
            --bam {params.BAM} \
            --fasta {params.REF} \
            --output {output} \
            --prior {params.PRIOR}
        """


rule annotate_vcf:
    resources:
        mem_mb = 32000
    input:
        tsv = tsv_out,
        vcf = f'{vcf_in}.rehead.vcf.gz'
    output:
        vcf_out
    shell:
        """
        python3 annotate_vcf_with_filters.py \
            --vcf {input.vcf} \
            --tsv {input.tsv} \
            --output {output}
        """
