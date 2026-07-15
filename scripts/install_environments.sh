#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
INSTALL_ROOT="$ROOT/.runtime"
TARGETDIFF_REPO="$INSTALL_ROOT/targetdiff"
POCKET2MOL_REPO="$INSTALL_ROOT/pocket2mol"
GNINA_DIR="$INSTALL_ROOT/gnina"
TARGETDIFF_ENV="asforge-targetdiff"
MD_ENV="asforge-md"
GNINA_ENV="asforge-gnina"
GMX_BIN=""
DOWNLOAD_MODELS=0
CLONE_POCKET2MOL=0
TARGETDIFF_MODELS_URL="https://drive.google.com/drive/folders/1-ftaIrTXjWFhw3-0Twkrs5m0yX6CNarz"
POCKET2MOL_URL="https://github.com/pengxingang/Pocket2Mol.git"

usage() {
  cat <<EOF
Usage: $0 --gmx /path/to/gmx_or_gmx_mpi [options]
  --gmx PATH                  Existing GROMACS executable (required)
  --install-root PATH         External tools and model checkout location
  --download-models           Download TargetDiff pretrained_models through gdown
  --clone-pocket2mol          Clone Pocket2Mol into install-root/pocket2mol
  --pocket2mol-repo PATH      Use an existing Pocket2Mol checkout
  --pocket2mol-url URL        Pocket2Mol git URL used with --clone-pocket2mol
  --targetdiff-env NAME       Conda environment name
  --md-env NAME               Conda environment name
  --gnina-env NAME            Conda environment name
EOF
}
while [[ $# -gt 0 ]]; do
  case "$1" in
    --gmx) GMX_BIN=$2; shift 2;;
    --install-root) INSTALL_ROOT=$2; TARGETDIFF_REPO="$INSTALL_ROOT/targetdiff"; POCKET2MOL_REPO="$INSTALL_ROOT/pocket2mol"; GNINA_DIR="$INSTALL_ROOT/gnina"; shift 2;;
    --download-models) DOWNLOAD_MODELS=1; shift;;
    --clone-pocket2mol) CLONE_POCKET2MOL=1; shift;;
    --pocket2mol-repo) POCKET2MOL_REPO=$2; shift 2;;
    --pocket2mol-url) POCKET2MOL_URL=$2; shift 2;;
    --targetdiff-env) TARGETDIFF_ENV=$2; shift 2;;
    --md-env) MD_ENV=$2; shift 2;;
    --gnina-env) GNINA_ENV=$2; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2;;
  esac
done
command -v conda >/dev/null || { echo 'conda is required' >&2; exit 1; }
[[ -n "$GMX_BIN" ]] || { echo '--gmx is required' >&2; exit 2; }
GMX_BIN=$(realpath "$GMX_BIN")
[[ -x "$GMX_BIN" ]] || { echo "GROMACS executable not found: $GMX_BIN" >&2; exit 1; }
"$GMX_BIN" --version >/dev/null

mkdir -p "$INSTALL_ROOT" "$GNINA_DIR"
conda env create -f "$ROOT/environments/targetdiff.yaml" -n "$TARGETDIFF_ENV" || conda env update -f "$ROOT/environments/targetdiff.yaml" -n "$TARGETDIFF_ENV"
conda env create -f "$ROOT/environments/md.yaml" -n "$MD_ENV" || conda env update -f "$ROOT/environments/md.yaml" -n "$MD_ENV"
conda env create -f "$ROOT/environments/gnina.yaml" -n "$GNINA_ENV" || conda env update -f "$ROOT/environments/gnina.yaml" -n "$GNINA_ENV"

if [[ ! -d "$TARGETDIFF_REPO/.git" ]]; then git clone https://github.com/guanjq/targetdiff.git "$TARGETDIFF_REPO"; fi
if [[ ! -f "$TARGETDIFF_REPO/sample_for_pocket.py" && -f "$ROOT/stages/sample_for_pocket.py" ]]; then cp "$ROOT/stages/sample_for_pocket.py" "$TARGETDIFF_REPO/"; fi
if [[ "$CLONE_POCKET2MOL" == 1 && ! -d "$POCKET2MOL_REPO/.git" ]]; then git clone "$POCKET2MOL_URL" "$POCKET2MOL_REPO"; fi

GNINA_BIN="$GNINA_DIR/gnina"
if [[ ! -x "$GNINA_BIN" ]]; then
  wget -O "$GNINA_BIN" https://github.com/gnina/gnina/releases/download/v1.3.2/gnina.1.3.2.cuda12.8
  chmod +x "$GNINA_BIN"
fi
if [[ "$DOWNLOAD_MODELS" == 1 && ! -d "$TARGETDIFF_REPO/pretrained_models" ]]; then
  conda run -n "$TARGETDIFF_ENV" gdown --folder "$TARGETDIFF_MODELS_URL" -O "$TARGETDIFF_REPO/pretrained_models"
fi

TD_PREFIX=$(conda run --no-capture-output -n "$TARGETDIFF_ENV" python -c 'import sys; print(sys.prefix)' | tail -1)
MD_PREFIX=$(conda run --no-capture-output -n "$MD_ENV" python -c 'import sys; print(sys.prefix)' | tail -1)
GNINA_PREFIX=$(conda run --no-capture-output -n "$GNINA_ENV" python -c 'import sys; print(sys.prefix)' | tail -1)
VINA_BIN="$MD_PREFIX/bin/vina"
if [[ ! -x "$VINA_BIN" ]]; then VINA_BIN="vina"; fi
cat > "$ROOT/.asforge-runtime.json" <<EOF
{
  "gmx": "$GMX_BIN",
  "targetdiff_env": "$TARGETDIFF_ENV",
  "md_env": "$MD_ENV",
  "gnina_env": "$GNINA_ENV",
  "targetdiff_repo": "$TARGETDIFF_REPO",
  "pocket2mol_repo": "$POCKET2MOL_REPO",
  "gnina_bin": "$GNINA_BIN",
  "vina_bin": "$VINA_BIN",
  "gnina_ld_library_path": "$GNINA_PREFIX/lib:$GNINA_PREFIX/lib64",
  "targetdiff_prefix": "$TD_PREFIX",
  "md_prefix": "$MD_PREFIX"
}
EOF
printf 'Installation complete. Run: %s doctor\n' "$ROOT/bin/asforge"
