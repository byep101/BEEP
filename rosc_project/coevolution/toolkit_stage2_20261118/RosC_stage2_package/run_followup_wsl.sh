#!/usr/bin/env bash
# Execute from the extracted package directory. This creates a new directory.
set -euo pipefail
command -v python3 >/dev/null
command -v mafft >/dev/null
command -v iqtree2 >/dev/null
FOLLOWUP_DIR="${1:-followup_alignment_phylogeny}"
test ! -e "$FOLLOWUP_DIR" || { echo 'Output exists; choose a new directory.' >&2; exit 1; }
mkdir "$FOLLOWUP_DIR"
python3 prepare_followup.py inputs --source-root source --out "$FOLLOWUP_DIR/inputs"
mafft --localpair --maxiterate 1000 --thread 4 "$FOLLOWUP_DIR/inputs/same250.faa" \
  > "$FOLLOWUP_DIR/same250_LINSI.faa" 2> "$FOLLOWUP_DIR/same250_LINSI.log"
python3 alignment_review.py \
  --baseline source/rosc_project/coevolution/round1_homolog_neff_20261116/03_msa/RosC_full_MSA.faa \
  --alternative "$FOLLOWUP_DIR/same250_LINSI.faa" --out "$FOLLOWUP_DIR/alignment_review"
mafft --localpair --maxiterate 1000 --thread 4 "$FOLLOWUP_DIR/inputs/with_RosD_251.faa" \
  > "$FOLLOWUP_DIR/with_RosD_LINSI.faa" 2> "$FOLLOWUP_DIR/with_RosD_LINSI.log"
python3 prepare_followup.py tree-mask --msa "$FOLLOWUP_DIR/with_RosD_LINSI.faa" \
  --out "$FOLLOWUP_DIR/tree_input"
iqtree2 -s "$FOLLOWUP_DIR/tree_input/RosC_RosD_tree_only.faa" -m MFP \
  -B 1000 -alrt 1000 -T AUTO -ntmax 4 -seed 20261118 \
  -pre "$FOLLOWUP_DIR/RosC_RosD_IQTREE" \
  > "$FOLLOWUP_DIR/iqtree_console.log" 2>&1
echo 'Alignment sensitivity and RosD comparator tree complete. BGC review is still required.'
