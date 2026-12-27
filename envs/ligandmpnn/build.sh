#!/usr/bin/env bash
# Run from an activated CADDForge build environment.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
ENV_NAME=env-ligandmpnn-26ec57a
PYTHON_VERSION=3.11
PIP_EXTRA_ARGS=()

engine_smoke() {
    local root="$1/share/ligandmpnn" revision=26ec57ac976ade5379920dbd43c7f97a91cf82de
    local source="$work/ligandmpnn-$revision"
    git init -q "$source"
    git -C "$source" fetch --depth 1 https://github.com/dauparas/LigandMPNN.git "$revision"
    mkdir -p "$root/model_params"
    git -C "$source" archive "$revision" run.py score.py model_utils.py data_utils.py sc_utils.py openfold LICENSE | tar -x -C "$root"
    printf '%s\n' "$revision" > "$root/REVISION"
    sed -i 's/np\.int\b/int/g' "$root/openfold/np/residue_constants.py"
    echo 'CADDForge changed np.int to int for NumPy 2 in openfold/np/residue_constants.py.' > "$root/CHANGES"
    cp "$here/checksums.sha256" "$root/model_params/"
    (
        cd "$root/model_params"
        while read -r sha file; do
            curl -fsSL "https://files.ipd.uw.edu/pub/ligandmpnn/$file" -o "$file"
        done < checksums.sha256
        sha256sum -c checksums.sha256
    )
    micromamba run -p "$1" python "$root/run.py" --help >/dev/null
    micromamba run -p "$1" python "$root/score.py" --help >/dev/null
}
source "$here/../build_engine_pack.sh"
