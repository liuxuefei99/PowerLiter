#!/usr/bin/env bash
# Install into new project prefixes, never modify a global environment.
set -euo pipefail
umask 077
die() { printf '%s\n' "$*" >&2; exit 2; }
[[ $# == 2 || ( $# == 3 && $3 == --dry-run ) ]] ||
    die 'usage: bash scripts/setup_wes.sh CONFIG install|refs|all|pon|tumor-only-refs|strelka [--dry-run]'
here=$(cd "$(dirname "$0")" && pwd)
source "$here/config_lib.sh"
load_wes_config "$1"
dry=0
if [[ ${3:-} == --dry-run ]]; then dry=1; fi
[[ $DEMO == 0 || $dry == 1 ]] || die 'Demo configurations are for --dry-run only.'
if (( !dry )); then
    [[ $(uname -s) == Linux ]] || die 'Use the authorized Linux server directly.'
fi
prepare_env() {
    local prefix=$1 kind=$2 manager cmd found=1
    local -a packages tools
    if [[ $kind == strelka ]]; then
        packages=(python=2.7 manta=1.6.0 strelka=2.9.10)
        tools=(python2 configManta.py configureStrelkaSomaticWorkflow.py)
    else
        packages=(python=3.10 fastp bwa=0.7.19 samtools gatk4=4.6.2.0 openjdk=17 bcftools htslib)
        tools=(fastp bwa samtools gatk java bcftools bgzip tabix)
    fi
    [[ $prefix == /* && $prefix != / && $prefix != *:* ]] || die 'Use a dedicated absolute environment prefix.'
    for cmd in "${tools[@]}"; do
        if [[ ! -x $prefix/bin/$cmd ]]; then
            if [[ $kind == strelka ]] || ! command -v "$cmd" >/dev/null; then
                printf 'Missing: %s\n' "$cmd"
                found=0
            fi
        fi
    done
    if (( found && !dry )); then
        printf 'Tools found in %s/bin or PATH. Check versions before analysis.\n' "$prefix"
        return
    fi
    if [[ -e $prefix || -L $prefix ]] && (( !dry )); then
        die "Refusing to change existing environment $prefix. Specify a new --env or WES_STRELKA_ENV."
    fi
    for manager in micromamba mamba conda; do
        if command -v "$manager" >/dev/null; then break; fi
    done
    if (( !dry )) && ! command -v "$manager" >/dev/null; then
        die 'Install Miniforge or micromamba first. See references/quickstart.md.'
    fi
    local -a action=("$manager" create -y -p "$prefix" --override-channels -c conda-forge -c bioconda --strict-channel-priority "${packages[@]}")
    printf '%q ' "${action[@]}"; printf '\n'
    if (( !dry )); then
        "${action[@]}"
        for cmd in "${tools[@]}"; do
            [[ -x $prefix/bin/$cmd ]] || die "Missing after installation: $prefix/bin/$cmd"
        done
    fi
}
prepare_refs() {
    local -a args=(--directory "$REFDIR" --stage "$1")
    if (( dry )); then args+=(--dry-run); fi
    local py=${WES_PYTHON:-python3}
    if ! command -v "$py" >/dev/null; then py=python; fi
    MSYS2_ARG_CONV_EXCL="$REFDIR" "$py" -I -B "$here/fetch_refs.py" "${args[@]}"
}
case "$2" in
    install|all|refs)
        if [[ $2 != refs ]]; then prepare_env "$ENV_DIR" core; fi
        if [[ $2 != install ]]; then
            if [[ -n $NORMAL ]]; then prepare_refs call; else prepare_refs map; fi
        fi ;;
    pon) prepare_refs pon ;;
    tumor-only-refs)
        [[ -z $NORMAL ]] || die 'Matched normal already supplied.'
        prepare_refs call
        prepare_refs pon ;;
    strelka) prepare_env "${WES_STRELKA_ENV:-$ROOT/env-strelka}" strelka ;;
    *) die 'Expected install, refs, all, pon, tumor-only-refs or strelka.' ;;
esac
