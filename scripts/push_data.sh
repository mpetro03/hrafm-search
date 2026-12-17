#!/bin/bash
# Run on your Mac. Packs the scan files (.nc only) of the validation and meteorite molecules from the lab share
# into one archive, and with --send copies it to the cluster and unpacks it into <repo>/data/.
# Nothing on the share is changed: files are only read.
#
#   bash scripts/push_data.sh                 # makes hrafm_data.tgz in the current folder
#   bash scripts/push_data.sh --send          # ...and copies it to the cluster (one scp, one ssh)
#
# Settings: SRC (share folder), DEST (user@host), REMOTE_REPO (repo path on the cluster)
set -euo pipefail
SRC=${SRC:-'/Volumes/eng_rsch_nablab01$/Nishant/HRAFM-exp-images'}
DEST=${DEST:-mpetro03@login.pax.tufts.edu}
REMOTE_REPO=${REMOTE_REPO:-hrafm-search}
MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc PTCDA meteorite0 meteorite1 meteorite2)
OUT=${OUT:-hrafm_data.tgz}

[ -d "$SRC" ] || { echo "share not mounted: $SRC"; exit 1; }
LIST=$(mktemp)
for m in "${MOLS[@]}"; do
  if [ -d "$SRC/$m" ]; then ( cd "$SRC" && find "$m" -maxdepth 1 -type f -name '*.nc' ) >> "$LIST"; else echo "  (no folder $m, skipped)"; fi
done
if [ -d "$SRC/result_LAFM_refined/merged_data" ]; then
  ( cd "$SRC" && find result_LAFM_refined/merged_data -maxdepth 1 -type f \( -name '*.npz' -o -name '*.csv' \) ) >> "$LIST"
fi
( cd "$SRC" && [ -f nc-sources.txt ] && echo nc-sources.txt ) >> "$LIST" || true
echo "$(wc -l < "$LIST") files:"; for m in "${MOLS[@]}"; do printf "  %-12s %3d scan files\n" "$m" "$(grep -c "^$m/" "$LIST")"; done
COPYFILE_DISABLE=1 tar -czf "$OUT" -C "$SRC" -T "$LIST"
rm -f "$LIST"
echo "wrote $OUT ($(du -h "$OUT" | cut -f1))"

if [ "${1:-}" = "--send" ]; then
  scp "$OUT" "$DEST:$REMOTE_REPO/"
  ssh "$DEST" "cd $REMOTE_REPO && mkdir -p data && tar -xzf $(basename "$OUT") -C data && mv data/result_LAFM_refined/merged_data data/merged 2>/dev/null; rmdir data/result_LAFM_refined 2>/dev/null; rm $(basename "$OUT"); ls data"
else
  echo "copy it over with:"
  echo "  scp $OUT $DEST:$REMOTE_REPO/"
  echo "then on the cluster:"
  echo "  cd $REMOTE_REPO && mkdir -p data && tar -xzf $OUT -C data && mv data/result_LAFM_refined/merged_data data/merged; rmdir data/result_LAFM_refined; rm $OUT"
fi
