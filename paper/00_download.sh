#!/bin/bash
# Download the public 10x Genomics datasets (CC BY 4.0) used in the paper,
# verify their SHA-256 checksums, and extract the parts of Space Ranger's
# output the scripts compare against.
#
#   paper/00_download.sh [group ...]     groups: table1 (default), tableS1, stress, all
#
#   table1   CRC (8 um bins) and Kidney (cell segmentation): .cloupe files, Space
#            Ranger outputs and source images. Tables 1-2, Figures 1-2. ~48 GB.
#   tableS1  the other public samples in Supplementary Table S1. ~21 GB.
#   stress   Reviewer 1's 11 mm Visium HD file (9.5 GB) and its Space Ranger output
#            (19 GB): large-file stress test and its Table S1 row.
#   annotated  the Mouse Ovary .cloupe annotated in Loupe Browser, with Loupe's
#            CSV exports (Table S3; 0.2 GB). Not deposited publicly yet: the
#            files are only checked against their checksums if present.
#
# Files go to $LOUPE_PAPER_DATA (default paper/data). Every file is listed in
# paper/datasets.tsv with its URL, size and SHA-256. Downloads resume
# (curl -C -), and files already present and verified are skipped (a
# <file>.sha256 stamp records a passed check). Written for bash 3.2 (macOS).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
DATA=${LOUPE_PAPER_DATA:-$HERE/data}
SEL=${*:-table1}
case " $SEL " in *" all "*) SEL="table1 tableS1 stress annotated" ;; esac
mkdir -p "$DATA"
echo "data directory: $DATA"
echo "groups: $SEL"

want() { case " $SEL " in *" $1 "*) return 0 ;; esac; return 1; }

sha256_of() {
  if command -v sha256sum > /dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# ---- 1. download + verify ------------------------------------------------
tail -n +2 "$HERE/datasets.tsv" | while IFS=$'\t' read -r group sample sr url dest bytes sha lic used; do
  want "$group" || continue
  out="$DATA/$dest"
  mkdir -p "$(dirname "$out")"
  if [ -f "$out.sha256" ] && [ "$(cat "$out.sha256")" = "$sha" ] && [ -f "$out" ]; then
    echo "ok       $dest"
    continue
  fi
  have=0
  [ -f "$out" ] && have=$(wc -c < "$out" | tr -d ' ')
  if [ "$have" != "$bytes" ] && [ "$url" = "-" ]; then
    # Files we made (the Loupe Browser-annotated sample) have no public URL yet.
    echo "missing  $dest: not yet deposited publicly; place it there by hand"
    continue
  fi
  if [ "$have" != "$bytes" ]; then
    echo "download $dest ($bytes bytes)"
    curl -fL --retry 5 --retry-all-errors -C - -A curl -o "$out" "$url"
  fi
  got=$(sha256_of "$out")
  if [ -n "$sha" ] && [ "$got" != "$sha" ]; then
    echo "CHECKSUM MISMATCH: $dest"; echo "  expected $sha"; echo "  got      $got"
    exit 1
  fi
  echo "$got" > "$out.sha256"
  echo "verified $dest"
done

# ---- 2. extract the official files the scripts read ----------------------
untar() {  # untar <tarball> <into dir> <member> ...  (skipped if the first member exists)
  tb=$1; into=$2; shift 2
  first=$1
  if [ "$first" = "-T" ]; then first=$(head -1 "$2"); fi
  if [ -e "$into/$first" ]; then return 0; fi
  echo "extract  $(basename "$tb") -> $into"
  mkdir -p "$into"
  tar -xzf "$tb" -C "$into" "$@"
}

if want table1; then
  S=Visium_HD_Human_Colon_Cancer
  D=$DATA/downloads/$S
  # Only the 8 um bins (the tarball also holds 2 and 16 um). Space Ranger
  # hard-links the spatial images across bin sizes and the tar stores them
  # as links to the 002um copies, so those six files come out too.
  S2=binned_outputs/square_002um/spatial
  untar "$D/${S}_binned_outputs.tar.gz" "$DATA/crc_dataset" \
    binned_outputs/square_008um/filtered_feature_bc_matrix.h5 \
    binned_outputs/square_008um/spatial \
    binned_outputs/square_008um/analysis \
    $S2/tissue_hires_image.png $S2/tissue_lowres_image.png $S2/aligned_fiducials.jpg \
    $S2/aligned_tissue_image.jpg $S2/cytassist_image.tiff $S2/detected_tissue_image.jpg
  ln -sfn "../downloads/$S/${S}_feature_slice.h5" "$DATA/crc_dataset/${S}_feature_slice.h5"

  S=Visium_HD_Human_Kidney_FFPE
  D=$DATA/downloads/$S
  untar "$D/${S}_segmented_outputs.tar.gz" "$DATA/kidney_cellseg/official" \
    segmented_outputs/filtered_feature_cell_matrix.h5 \
    segmented_outputs/cell_segmentations.geojson \
    segmented_outputs/spatial \
    segmented_outputs/analysis
  ln -sfn "../../downloads/$S/${S}_feature_slice.h5" "$DATA/kidney_cellseg/official/${S}_feature_slice.h5"
fi

if want tableS1; then
  P=$DATA/phase4
  S=Visium_HD_3prime_Mouse_Ovary
  untar "$P/$S/${S}_binned_outputs.tar.gz" "$P/$S/official" -T "$HERE/data_members/${S}_binned.txt"
  untar "$P/$S/${S}_segmented_outputs.tar.gz" "$P/$S/official" \
    segmented_outputs/filtered_feature_cell_matrix.h5 segmented_outputs/cell_segmentations.geojson \
    segmented_outputs/analysis segmented_outputs/spatial/scalefactors_json.json
  untar "$P/$S/${S}_spatial.tar.gz" "$P/$S/official" spatial
  S=Visium_HD_Human_Breast_Cancer_FFPE
  untar "$P/$S/${S}_binned_outputs.tar.gz" "$P/$S/official" -T "$HERE/data_members/${S}_binned.txt"
  untar "$P/$S/${S}_spatial.tar.gz" "$P/$S/official" spatial
  for S in V1_Adult_Mouse_Brain Visium_FFPE_Mouse_Brain_IF CytAssist_FFPE_Human_Breast_Cancer \
           CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer \
           CytAssist_11mm_FFPE_Human_Kidney CytAssist_11mm_FFPE_Human_Lung_Cancer; do
    untar "$P/$S/${S}_spatial.tar.gz" "$P/$S/official" spatial
    untar "$P/$S/${S}_analysis.tar.gz" "$P/$S/official" analysis
    ln -sfn "../${S}_filtered_feature_bc_matrix.h5" "$P/$S/official/filtered_feature_bc_matrix.h5"
  done
fi
if want stress; then
  # Reviewer 1's 11 mm file: Space Ranger's own output, for its Table S1 row.
  P=$DATA/phase4
  S=Visium_HD_11mm_Human_Colon_Cancer_Fresh_Frozen
  untar "$P/$S/${S}_segmented_outputs.tar.gz" "$P/$S/official" \
    segmented_outputs/filtered_feature_cell_matrix.h5 segmented_outputs/analysis/clustering \
    segmented_outputs/analysis/umap segmented_outputs/spatial/scalefactors_json.json
  untar "$P/$S/${S}_spatial.tar.gz" "$P/$S/official" spatial
fi
echo "done: $DATA"
