#!/usr/bin/env bash
# Build the SSU globe from a SILVA release: k-mer table -> fastsne spherical maps -> viewer data.
# usage: pipeline/build.sh SILVA_DIR WORK_DIR [RELEASE]
#   SILVA_DIR holds SILVA_<rel>_SSURef_NR99_tax_silva_trunc.fasta.gz and tax_slv_ssu_<rel>.txt.gz
#   (https://ftp.arb-silva.de/current/Exports/ and Exports/taxonomy/), and for the organelle check
#   SILVA_<rel>_SSURef_Nr99.full_metadata.gz (Exports/full_metadata/)
# needs fastsne (GPU build, --sphere) on PATH or in $FASTSNE, python3 with numpy, and blastn for the organelle check
set -euo pipefail
silva=$1; work=$2; rel=${3:-144}
here=$(cd "$(dirname "$0")" && pwd)
fastsne=${FASTSNE:-fastsne}
mkdir -p "$work"
p="$work/nr99"

fasta="$silva/SILVA_${rel}_SSURef_NR99_tax_silva_trunc.fasta.gz"
# SILVA labels every SSU gene of an INSDC record alike, so nuclear 18S in plant genome assemblies can carry Chloroplast
# or Mitochondria: call each organelle-labelled gene's compartment from its sequence and relabel the misplaced ones
meta="$silva/SILVA_${rel}_SSURef_Nr99.full_metadata.gz"
relabel=() notes=()
if [ -s "$meta" ] && command -v blastn >/dev/null; then
    [ -s "$p.relabel.tsv" ] || python3 "$here/organelle_check.py" "$fasta" "$meta" "$p"
    relabel=(--relabel "$p.relabel.tsv") notes=(--notes "$p.notes.tsv")
else
    echo "organelle check skipped (needs $meta and blastn): SILVA's organelle labels are used as they are" >&2
fi
[ -s "$p.fsb" ] || python3 "$here/silva_prep.py" "$fasta" "$silva/tax_slv_ssu_${rel}.txt.gz" "$p" --k 5 "${relabel[@]}"

# 5-mer counts, sqrt transform, 128 PCs; R 35 with h 0.28 keeps the repulsion error near 1% on a 512^3 grid
common=(--transform sqrt --pca 128 --sphere 35 --h 0.28)
"$fastsne" -i "$p.fsb" -o "$p.sphere.tsv" "${common[@]}" --save-model "$p.sphere.model" --write-knn "$p.knn"
# the same, with weak springs toward each domain / group / class / order centroid: continents and countries
"$fastsne" -i "$p.fsb" -o "$p.sculpt.tsv" "${common[@]}" --anchor-file "$p.anchor" --anchor 0.001,0.0005,0.00025,0.000125

# genes of one INSDC record share their taxonomy in SILVA, so they are no evidence for each other
python3 "$here/conflicts.py" "$p.tax.tsv" "$p.knn" 48 "$p.conflicts.tsv" --skip-same-accession
python3 "$here/pack_globe.py" "$p.tax.tsv" "$work/globe" --layout similarity="$p.sphere.tsv" \
    --layout sculpt="$p.sculpt.tsv" --flags "$p.conflicts.tsv" "${notes[@]}" --title "SILVA $rel SSU Ref NR99"
cp "$here/../viewer/globe.html" "$work/globe/index.html"
echo "open: (cd $work/globe && python3 -m http.server 8765) then http://127.0.0.1:8765/"
