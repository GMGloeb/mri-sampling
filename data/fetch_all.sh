#!/usr/bin/env bash
# Download every file listed in mri_manifest.tsv from Zenodo into data/zenodo_<record>/ and check each MD5.
# Run from the repository root:  bash data/fetch_all.sh            (all 50 files, ~1.9 GB)
#                                bash data/fetch_all.sh --needed   (only the files the analyses use, ~0.5 GB)
# Data licence: CC BY 4.0 (see each Zenodo record). Already-present files with the right MD5 are skipped.
set -euo pipefail
cd "$(dirname "$0")"
needed='data_res_S|zenodo_13207352|zenodo_20347380|3DRPE_Lowres.h5|README.txt|ResPhantom_CV_nav_GRPE|data_bin_raga_ind|data_invivo_raga_ind|_ind\.|\.hdr'
md5of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
fail=0
while IFS=$'\t' read -r rec key bytes md5 url delivered; do
  [ "$rec" = "zenodo_record" ] && continue
  if [ "${1:-}" = "--needed" ] && ! echo "zenodo_$rec/$key" | grep -Eq "$needed"; then continue; fi
  dest="zenodo_$rec/$key"; mkdir -p "zenodo_$rec"
  if [ -f "$dest" ] && [ "$(md5of "$dest")" = "$md5" ]; then echo "have   $dest"; continue; fi
  echo "fetch  $dest ($(( bytes / 1000000 )) MB)"
  curl -fL --retry 3 -o "$dest.part" "$url"
  if [ "$(md5of "$dest.part")" = "$md5" ]; then mv "$dest.part" "$dest"; echo "ok     $dest"
  else echo "BAD MD5 $dest.part (left for inspection)"; fail=1; fi
  sleep 1
done < mri_manifest.tsv
exit $fail
