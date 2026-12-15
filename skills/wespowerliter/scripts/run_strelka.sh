#!/usr/bin/env bash
# Paired human exomes. Keep Python 2 confined to the Manta and Strelka subprocesses.
set -euo pipefail
umask 077
export LC_ALL=C

die() { printf 'Strelka: %s\n' "$*" >&2; exit 2; }
[[ $# == 1 || ( $# == 2 && $2 == --dry-run ) ]] ||
    die "usage: bash scripts/run_strelka.sh CONFIG [--dry-run]"
script_dir=${BASH_SOURCE[0]%/*}
[[ $script_dir != "${BASH_SOURCE[0]}" ]] || script_dir=.
source "$script_dir/config_lib.sh"
load_wes_config "$1"
dry=0
if [[ ${2:-} == --dry-run ]]; then dry=1; fi
[[ -n $NORMAL && $SAMPLE != "$NORMAL" ]] || die 'a tumor and a distinct matched normal are required'
[[ $DEMO == 0 || $dry == 1 ]] || die 'demo permits --dry-run only'

ref=$REFDIR/Homo_sapiens_assembly38.fasta
tumor=$ROOT/2.ReadMap_hg38/$SAMPLE/${SAMPLE}_bqsr.bam
normal=$ROOT/2.ReadMap_hg38/$NORMAL/${NORMAL}_bqsr.bam
out=$ROOT/3.1.Strelka/$SAMPLE
regions=$out/targets.bed.gz
manta=$out/manta
result=$out/result
candidates=$manta/results/variants/candidateSmallIndels.vcf.gz
table=$out/$SAMPLE.Strelka.PASS.tsv
legacy=${WES_STRELKA_ENV:-$ROOT/env-strelka}/bin
export PATH="$ENV_DIR/bin:$PATH"

# Reject mismatched files even when both BAM paths exist.
check_bam() {
    local bam=$1 id=$2
    [[ -s $bam.bai || -s ${bam%.bam}.bai || -s $bam.csi ]] || die "missing index for $bam"
    samtools quickcheck -v "$bam" || die "incomplete BAM: $bam"
    samtools view -H "$bam" | awk -F '\t' -v id="$id" '
        $1=="@RG" {
            n++; matched=0
            for(i=2;i<=NF;i++) if($i=="SM:" id) matched=1
            if(!matched) bad=1
        }
        END {exit (!n || bad)}' || die "read groups do not match $id"
}

if (( !dry )); then
    [[ $(uname -s) == Linux ]] || die 'real analyses require Linux'
    for cmd in samtools bcftools bgzip tabix awk sort; do
        command -v "$cmd" >/dev/null || die "missing $cmd in $ENV_DIR/bin or PATH"
    done
    for cmd in python2 configManta.py configureStrelkaSomaticWorkflow.py; do
        [[ -x $legacy/$cmd ]] || die "missing $legacy/$cmd in the separate Manta/Strelka environment"
    done
    [[ -n $TARGETS && $TARGETS != *.gz ]] || die 'provide an uncompressed capture BED via --targets'
    for file in "$ref" "$ref.fai" "$TARGETS" "$tumor" "$normal"; do
        [[ -f $file && -s $file && -r $file ]] || die "missing, empty or unreadable: $file"
    done
    [[ ! $tumor -ef $normal ]] || die 'the tumor and normal BAM resolve to the same file'
    check_bam "$tumor" "$SAMPLE"
    check_bam "$normal" "$NORMAL"
    mkdir -p "$ROOT/3.1.Strelka"
    mkdir "$out" || die "refusing to overwrite $out"
fi

# Sort and merge intersecting BED intervals. Fail on unknown contigs or invalid bounds.
validate_bed='BEGIN{OFS="\t"} NR==FNR{len[$1]=$2;next}
    /^#/ || /^track[[:space:]]/ || /^browser[[:space:]]/ || NF==0 {next}
    {sub(/\r$/, "")}
    !($1 in len) || $2!~/^[0-9]+$/ || $3!~/^[0-9]+$/ || $3+0<=$2+0 || $3+0>len[$1] {exit 1}
    {print $1,$2,$3;n++} END{if(!n)exit 1}'
merge_bed='BEGIN{OFS="\t"} $1!=c || $2>e {if(NR>1)print c,s,e;c=$1;s=$2;e=$3}
    $3>e{e=$3} END{if(NR)print c,s,e}'
if (( dry )); then
    printf '# Prepare, sort, merge, bgzip and tabix-index %q as %q\n' "${TARGETS:-<capture.bed>}" "$regions"
else
    awk "$validate_bed" "$ref.fai" "$TARGETS" | sort -T "$out" -k1,1 -k2,2n |
        awk "$merge_bed" | bgzip -c > "$regions" || die 'invalid BED or region preparation failed'
    tabix -p bed "$regions"
fi

legacy_run() {
    if (( dry )); then
        printf 'PATH=%q:"$PATH" ' "$legacy"
        printf '%q ' "$legacy/python2" "$@"; printf '\n'
    else
        PATH="$legacy:$PATH" "$legacy/python2" "$@"
    fi
}

common=(--normalBam "$normal" --tumorBam "$tumor" --referenceFasta "$ref" --exome --callRegions "$regions")
legacy_run "$legacy/configManta.py" "${common[@]}" --runDir "$manta"
legacy_run "$manta/runWorkflow.py" -m local -j "$THREADS"
if (( !dry )); then
    [[ -s $candidates && -s $candidates.tbi ]] || die 'missing indexed Manta indel candidates'
fi
legacy_run "$legacy/configureStrelkaSomaticWorkflow.py" "${common[@]}" --indelCandidates "$candidates" --runDir "$result"
legacy_run "$result/runWorkflow.py" -m local -j "$THREADS"
if (( dry )); then
    printf '# Export normalized PASS SNVs and simple indels to %q\n' "$table"
    exit 0
fi

# Compare only simple biallelic records. Keep both full VCFs for review.
printf 'sample_id\tassembly\tCHROM\tPOS\tREF\tALT\tFILTER\n' > "$table.partial"
for type in snvs indels; do
    vcf=$result/results/variants/somatic.$type.vcf.gz
    [[ -s $vcf ]] || die "missing $vcf"
    bcftools view -m2 -M2 -i 'FILTER="PASS"' -Ou "$vcf" |
        bcftools norm -f "$ref" -c e -Ou |
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' |
        awk -v id="$SAMPLE" 'BEGIN {OFS="\t"}
            $1~/^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$/ && $3~/^[ACGT]+$/ && $4~/^[ACGT]+$/ && $3!=$4 {
                r=length($3);a=length($4)
                if(r>1 && a>1) next
                if(r!=a && substr($3,1,1)!=substr($4,1,1) &&
                   !($2==1 && substr($3,r)==substr($4,a))) next
                print id,"GRCh38",$1,$2,$3,$4,"PASS"
            }' >> "$table.partial"
done
awk 'NR>1 && seen[$0]++ {exit 1}' "$table.partial" || die 'duplicate normalized PASS calls, inspect original VCFs'
mv "$table.partial" "$table"
if [[ $(wc -l < "$table") -eq 1 ]]; then
    printf 'No simple PASS records. Inspect both VCFs before comparing callers.\n' >&2
fi
printf '%s\n' "$table"
