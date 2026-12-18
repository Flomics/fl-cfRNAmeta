#!/usr/bin/env bash
#
# Generates the two NG80 tables read by boxplots_fig2.R and diversity_scatterplots.R:
#   tables/genes_contributing_to_percentage_reads.tsv                protein-coding genes ("_pc")
#   tables/genes_contributing_to_percentage_reads_no_spike_ins.tsv   all genes, spike-ins included
#
# Both reproduce the values in the manuscript. Despite its name, the "_no_spike_ins" table keeps
# the ERCC/SIRV spike-ins: the published NG80 was computed over all genes.
#
# Usage: bash src/make_ng80_tables.sh <gene_raw_counts.tsv> <gene_biotypes.tsv>
#   gene_raw_counts.tsv  unfiltered raw-count matrix (gene_id, gene_name, samples...),
#                        e.g. results/<dataset>/expression_matrix/gene_raw_counts.tsv.
#                        NG80 is defined on raw counts: not TPM, not filterByExpr_*.
#   gene_biotypes.tsv    gene_id and gene_biotype columns, e.g. tables/gencode_v39_gene_biotypes.tsv
#
set -euo pipefail

if [ "$#" -ne 2 ]; then
    echo "Usage: bash src/make_ng80_tables.sh <gene_raw_counts.tsv> <gene_biotypes.tsv>" >&2
    exit 1
fi

MATRIX=$1
GENE_INFO=$2
REPO=$(cd "$(dirname "$0")/.." && pwd)

for f in "$MATRIX" "$GENE_INFO"; do
    [ -r "$f" ] || { echo "Error: cannot read $f" >&2; exit 1; }
done

mkdir -p "$REPO/tables"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

# ng80.R always writes genes_contributing_to_percentage_reads.tsv into the current
# directory, so each run happens in WORK and the result is moved into tables/.
run_ng80() {
    ( cd "$WORK" && Rscript "$REPO/src/ng80.R" "$1" )
    mv "$WORK/genes_contributing_to_percentage_reads.tsv" "$REPO/tables/$2"
    echo "  $2: $(( $(wc -l < "$REPO/tables/$2") - 1 )) samples"
}

# Protein coding as in Ensembl's biotype group: protein_coding plus the IG/TR *_gene biotypes.
# protein_coding alone does not reproduce the published values.
awk -F'\t' '
    NR==1 { for (i=1; i<=NF; i++) { if ($i == "gene_id") id=i; if ($i == "gene_biotype") bt=i }
            if (!id || !bt) { print "Error: need gene_id and gene_biotype columns" > "/dev/stderr"; exit 1 }
            next }
    $bt != "protein_coding" && $bt !~ /^(IG|TR)_[A-Z]+_gene$/ { print $id }' "$GENE_INFO" \
    > "$WORK/drop_not_protein_coding.txt"
python3 "$REPO/src/filter_gene_ids.py" "$MATRIX" "$WORK/drop_not_protein_coding.txt" \
    > "$WORK/matrix_protein_coding.tsv"
run_ng80 "$WORK/matrix_protein_coding.tsv" genes_contributing_to_percentage_reads.tsv

run_ng80 "$MATRIX" genes_contributing_to_percentage_reads_no_spike_ins.tsv
