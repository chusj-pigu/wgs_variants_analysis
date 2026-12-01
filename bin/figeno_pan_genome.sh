#!/bin/bash

# Genome-wide Delly copy-number plot: all chromosomes side by side in a single figeno image.
# Usage: figeno_pan_genome.sh <prefix> <delly.cov.gz> <delly_segs.bed> [reference]

set -euo pipefail

if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 <prefix> <delly.cov.gz> <delly_segs.bed> [reference (default: hg38)]"
    exit 1
fi

prefix="$1"
cov="$2"
bed="$3"
reference="${4:-hg38}"

output="${prefix}_pan_genome"

# --- One region per chromosome, all in the same figure ---
regions=""
for c in $(seq 1 22) X; do
    regions+="{\"chr\": \"chr${c}\"},"
done
regions="[${regions%,}]"

cat > "${output}.conf" <<EOF
{
  "general": {
        "layout": "horizontal",
        "reference": "${reference}"
  },
  "output": {
        "file": "${output}.png",
        "dpi": 400,
        "width": 400
  },
  "regions": ${regions},
  "tracks": [
    {
        "type": "copynumber",
        "height": 60,
        "margin_above": 0,
        "bounding_box": true,
        "fontscale": 1,
        "label": "",
        "label_rotate": false,
        "delly_cn": "${cov}",
        "delly_CNAs": "${bed}",
        "min_cn": "",
        "max_cn": 3.9,
        "grid": true,
        "marker_size": 1,
        "grid_major": false,
        "grid_minor": false,
        "grid_cn": true,
        "color_normal": "#000000",
        "color_loss": "#4a69bd",
        "color_gain": "#e55039",
        "color_cnloh": "#f6b93b",
        "genes": ""
    },
    {
        "type": "chr_axis",
        "height": 4,
        "margin_above": 0,
        "bounding_box": false,
        "fontscale": 0.8,
        "label": "",
        "label_rotate": false,
        "style": "ideogram",
        "lw_scale": 0.4,
        "unit": "Mb",
        "ticklabels_pos": "below",
        "ticks_interval": "auto"
    }
  ]
}
EOF

figeno make "${output}.conf"
