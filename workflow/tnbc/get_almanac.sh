#!/usr/bin/env bash
# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/get_almanac.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p data/raw/almanac
cd data/raw/almanac
base=https://wiki.nci.nih.gov/download/attachments/338237347
fetch_nci_file() {
    local file="$1" stamp="$2" hash="$3"
    if [[ ! -e "$file" ]]; then
        local tmp
        tmp=$(mktemp .nci.XXXXXXXX)
        curl -fLSs --retry 3 "$base/$file?api=v2&modificationDate=$stamp&version=1" -o "$tmp"
        echo "$hash  $tmp" | sha256sum -c -
        mv "$tmp" "$file"
    fi
    echo "$hash  $file" | sha256sum -c -
}
fetch_nci_file ComboCompoundNames_small.txt 1493822467000 a8716065613a37ca8b71d2b9c8a0be2f2cecab0217309f63d9ca086a47b0fb07
fetch_nci_file ComboDrugGrowth_Nov2017.zip 1510057275000 69367a8b654908ebf70a752548c8d240fda2b751336eff0241a5986628696100
