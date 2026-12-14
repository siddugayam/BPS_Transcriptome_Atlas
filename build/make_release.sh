#!/bin/bash
# Package a citable release: checksums + manifest + tarball.
#   bash BPS_Transcriptome_Atlas/build/make_release.sh
set -e
cd "$(dirname "$0")/.."          # -> BPS_Transcriptome_Atlas/
VER=$(cat VERSION)
echo "Packaging BPS Transcriptome Atlas v$VER"
find database data docs notebooks -type f \( -name '*.csv' -o -name '*.parquet' -o -name '*.db' \
  -o -name '*.md' -o -name '*.ipynb' -o -name '*.json' \) -print0 \
  | sort -z | xargs -0 sha256sum > SHA256SUMS.txt
echo "  wrote SHA256SUMS.txt ($(wc -l < SHA256SUMS.txt) files)"
du -sh database data | sed 's/^/  /'
echo "To create a distributable archive:"
echo "  tar --exclude='data/annotation/ref' -czf bps_atlas_v$VER.tar.gz \\"
echo "      README.md LICENSE CITATION.cff VERSION database data docs notebooks webapp pipeline build SHA256SUMS.txt"
