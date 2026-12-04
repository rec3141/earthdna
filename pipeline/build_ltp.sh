#!/usr/bin/env bash
# Build the LTPlus globe from a Living Tree Project release: k-mer table -> fastsne spherical maps -> viewer data.
# usage: pipeline/build_ltp.sh TABLE FASTA WORK [TITLE]
#   TABLE and FASTA are the release's csv and unaligned ("compressed") fasta, as ltp_prep.py reads them
# needs fastsne (GPU build that reads FSB2, --sphere) on PATH or in $FASTSNE, and python3 with numpy
# env: ANCHOR (spring weights domain,phylum,class,order; build_gtdb.sh's, since LTP is ~97% Bacteria and SILVA's
#   domain pull squeezes them into one cap)
# The directory WORK/globe holds viewer/globe.html's .b64.txt files and microscape.app's .bin files.
set -euo pipefail
table=$1; fa=$2; work=$3; title=${4:-LTPlus}
here=$(cd "$(dirname "$0")" && pwd)
fastsne=${FASTSNE:-fastsne}
mkdir -p "$work"
p="$work/ltp"

[ -s "$p.fsb" ] || python3 "$here/ltp_prep.py" "$table" "$fa" "$p" --k 5

# 5-mer counts, sqrt transform, 128 PCs; the radius follows the number of sequences (auto = sqrt(N)/12)
common=(--transform sqrt --pca 128 --sphere auto --h 0.28 --seed 1 --dedup 2)
"$fastsne" -i "$p.fsb" -o "$p.sphere.tsv" "${common[@]}" --save-model "$p.sphere.model" --write-knn "$p.knn"
"$fastsne" -i "$p.fsb" -o "$p.sculpt.tsv" "${common[@]}" --anchor-file "$p.anchor" \
    --anchor "${ANCHOR:-0.0001,0.001,0.001,0.000125}"

python3 "$here/conflicts.py" "$p.tax.tsv" "$p.knn" 48 "$p.conflicts.tsv"
python3 "$here/pack_globe.py" "$p.tax.tsv" "$work/globe" --layout similarity="$p.sphere.tsv" \
    --layout sculpt="$p.sculpt.tsv" --flags "$p.conflicts.tsv" --traits "$p.traits.tsv" --title "$title"
for f in "$work/globe"/*.b64.txt; do base64 -d "$f" > "${f%.b64.txt}.bin"; done
cp "$here/../viewer/globe.html" "$work/globe/index.html"
