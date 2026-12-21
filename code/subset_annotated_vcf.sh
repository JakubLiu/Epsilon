#!/usr/bin/bash

#_________________________________ usage _________________________________________________________

#./subset_annotated_vcf.sh --input an --output --expression
#
# for example:
#
#./subset_annotated_vcf.sh --input annotated.vcf.gz \
#        --output filtered_annotated.vcf.gz \
#        --expression 'INFO/EPSILON_BAYES_STRAND="PASS" && INFO/EPSILON_BINOMIAL_STRAND="PASS" && INFO/EPSILON_ALT_BASES="PASS" && INFO/EPSILON_HOMOPOLYMER="PASS"'
#__________________________________________________________________________________________________
INPUT=""
OUTPUT=""
EXPRESSION=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            INPUT="$2"
            shift 2
            ;;
        --output)
            OUTPUT="$2"
            shift 2
            ;;
        --expression)
            EXPRESSION="$2"
            shift 2
            ;;
        --help|-h)
            echo "Usage:"
            echo "$0 --input input.vcf.gz --output output.vcf.gz --expression 'BCFTOOLS_EXPRESSION'"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1"
            exit 1
            ;;
    esac
done

# Check arguments
if [[ -z "$INPUT" || -z "$OUTPUT" || -z "$EXPRESSION" ]]; then
    echo "Error: --input, --output and --expression are required."
    exit 1
fi

if [[ ! -f "$INPUT" ]]; then
    echo "Error: Input VCF does not exist: $INPUT"
    exit 1
fi

echo "Input:      $INPUT"
echo "Output:     $OUTPUT"
echo "Expression: $EXPRESSION"

# Apply filtration
bcftools view \
    -i "$EXPRESSION" \
    "$INPUT" \
    -Oz -o "$OUTPUT"

# Index output
tabix -f -p vcf "$OUTPUT"

# Count variants
TOTAL=$(bcftools view -H "$INPUT" | wc -l)
RETAINED=$(bcftools view -H "$OUTPUT" | wc -l)

echo ""
echo "Filtration finished."
echo "Original variants: $TOTAL"
echo "Retained variants: $RETAINED"

if [[ "$TOTAL" -gt 0 ]]; then
    awk -v r="$RETAINED" -v t="$TOTAL" \
        'BEGIN {printf "Retained: %.2f%%\n", 100*r/t}'
fi
