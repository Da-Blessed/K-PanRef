#!/bin/bash

set -euo pipefail

VERSION=3.0.0
ARCHIVE=cactus-bin-v${VERSION}.tar.gz
URL=https://github.com/ComparativeGenomicsToolkit/cactus/releases/download/v${VERSION}/${ARCHIVE}
EXPECTED_SHA256=2671bb3de22394c2dbc144c65d739793e9d126bc6cec0ea18b41473b5e311331
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
INSTALL_PREFIX=${1:-$PWD/software}
PYTHON=${PYTHON:-python3}
ARCHIVE_PATH=$INSTALL_PREFIX/$ARCHIVE
CACTUS_DIR=$INSTALL_PREFIX/cactus-bin-v${VERSION}
VENV=$CACTUS_DIR/venv-cactus-v${VERSION}

if [[ $(uname -m) != "x86_64" ]]; then
  echo "ERROR: the minigraph-cactus binary release requires x86_64 Linux" >&2
  exit 1
fi
"$PYTHON" -c 'import sys; assert sys.version_info >= (3, 9), "Python >=3.9 is required"'
command -v curl >/dev/null 2>&1 || { echo "ERROR: curl is required" >&2; exit 1; }
command -v sha256sum >/dev/null 2>&1 || { echo "ERROR: sha256sum is required" >&2; exit 1; }

mkdir -p "$INSTALL_PREFIX"
if [[ ! -s "$ARCHIVE_PATH" ]]; then
  curl -fL "$URL" -o "$ARCHIVE_PATH.part"
  mv "$ARCHIVE_PATH.part" "$ARCHIVE_PATH"
fi
printf '%s  %s\n' "$EXPECTED_SHA256" "$ARCHIVE_PATH" | sha256sum -c -

if [[ -e "$CACTUS_DIR" ]]; then
  echo "ERROR: installation directory already exists: $CACTUS_DIR" >&2
  exit 1
fi
tar -xzf "$ARCHIVE_PATH" -C "$INSTALL_PREFIX"
"$PYTHON" -m venv "$VENV"

{
  printf '\n# K-PanRef Cactus binary-release environment\n'
  printf 'export PATH="%s/bin:$PATH"\n' "$CACTUS_DIR"
  printf 'export PYTHONPATH="%s/lib:${PYTHONPATH:-}"\n' "$CACTUS_DIR"
  printf 'export LD_LIBRARY_PATH="%s/lib:${LD_LIBRARY_PATH:-}"\n' "$CACTUS_DIR"
} >> "$VENV/bin/activate"

# shellcheck disable=SC1091
set +u
source "$VENV/bin/activate"
set -u
python -m pip install --upgrade pip setuptools wheel
python -m pip install -r "$SCRIPT_DIR/requirements.freeze.txt"
python -m pip install --no-deps "$CACTUS_DIR/submodules/sonLib"
python -m pip install --no-deps "$CACTUS_DIR"

python -c 'import importlib.metadata as m; assert m.version("Cactus") == "3.0.0"; assert m.version("toil") == "9.1.0"'
printf 'Installation complete. Activate with:\nsource %s/bin/activate\n' "$VENV"
