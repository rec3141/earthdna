#!/bin/bash
#SBATCH --account=def-rec3141
#SBATCH --partition=lgpu
#SBATCH --gres=gpu:l40s:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=320G
#SBATCH --time=6:00:00
#SBATCH --output=/home/rec3141/scratch/earthdna/logs/%x-%j.out
# Sculpted map only, from an existing set's k-mer table and a new anchor file: for when the labels change and the
# sequences do not (silva_prep.py --relabel --tax-only writes the new .anchor). The similarity map and kNN graph do not
# depend on the labels and are kept. Settings as build.sh's sculpt run.
#
# usage: sbatch -J sculpt-ssuref-relabel sculpt.slurm ssuref ssuref-relabel
#   reads $E/SRC/SRC.fsb and $E/DEST/DEST.anchor (same row order); writes $E/DEST/DEST.sculpt.tsv and DEST.sculpt.done
# Sources the Grex job environment ~/scratch/earthdna/jobs/env.sh, which sets E (the work directory) and inside (runs a
# command in the danaSeq mag-analysis GPU image, fastsne v0.3.0). SILVA 144 SSURef: ~5 min on one L40S.
# env: ITERS (fastsne --iters, the steps after the 250 early-exaggeration ones; fastsne's default is 750),
#      MODE=sphere to make the similarity map instead (DEST.sphere.tsv, no anchors), e.g.
#   sbatch -J sphere-ssuref10k --export=ALL,MODE=sphere,ITERS=9750 sculpt.slurm ssuref ssuref10k
set -euo pipefail
. /home/rec3141/scratch/earthdna/jobs/env.sh
src=$E/$1/$1; p=$E/$2/$2
common="--transform sqrt --pca 128 --sphere 35 --h 0.28"
it=${ITERS:+--iters $ITERS}
if [ "${MODE:-sculpt}" = sphere ]; then
    inside fastsne -i $src.fsb -o $p.sphere.tsv $common $it
    touch $p.sphere.done
else
    inside fastsne -i $src.fsb -o $p.sculpt.tsv $common $it --anchor-file $p.anchor --anchor 0.001,0.0005,0.00025,0.000125
    touch $p.sculpt.done
fi
