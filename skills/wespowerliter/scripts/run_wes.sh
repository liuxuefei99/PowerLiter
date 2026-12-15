#!/usr/bin/env bash
# One paired-end library per sample. The optional second sample is its matched normal.
set -euo pipefail
umask 077
die() { printf 'ERROR: %s\n' "$*" >&2; exit 2; }
[[ $# == 2 || ( $# == 3 && $3 == --dry-run ) ]] ||
    die "Usage: bash run_wes.sh CONFIG qc|map|call|tumor-only|all [--dry-run]"
step=$2
dry=0
if [[ $# == 3 ]]; then dry=1; fi
[[ $step =~ ^(qc|map|call|tumor-only|all)$ ]] || die "Unknown stage: $step"
script_dir=${BASH_SOURCE[0]%/*}
[[ $script_dir != "${BASH_SOURCE[0]}" ]] || script_dir=.
source "$script_dir/config_lib.sh"
load_wes_config "$1"
[[ $step != call || -n $NORMAL ]] || die "call requires a confirmed matched normal"
[[ $step != tumor-only || -z $NORMAL ]] || die "tumor-only cannot use a paired plan"
do_qc=0; do_map=0; do_call=0
if [[ $step == qc || $step == all ]]; then do_qc=1; fi
if [[ $step == map || $step == all ]]; then do_map=1; fi
if [[ $step == call || $step == tumor-only || ( $step == all && -n $NORMAL ) ]]; then do_call=1; fi
ref=$REFDIR/Homo_sapiens_assembly38.fasta
dbsnp=$REFDIR/Homo_sapiens_assembly38.dbsnp138.vcf.gz
mills=$REFDIR/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
gnomad=$REFDIR/af-only-gnomad.hg38.vcf.gz
pon=$REFDIR/1000g_pon.hg38.vcf.gz
pon_args=()
clean=$ROOT/1.clean
maps=$ROOT/2.ReadMap_hg38
calls=$ROOT/3.Mutect38
if [[ $step == tumor-only ]]; then
    calls=$ROOT/3.Mutect38_tumor_only
    pon_args=(--panel-of-normals "$pon")
    printf '# Tumor-only candidates. Germline variants may remain. No matched normal.\n'
fi
samples=("$SAMPLE")
reads=("$R1" "$R2")
if [[ -n $NORMAL ]]; then
    samples+=("$NORMAL")
    reads+=("$NORMAL_R1" "$NORMAL_R2")
fi

require_files() {
    local f
    for f; do
        [[ -f $f && -r $f && -s $f ]] || die "Missing, empty or unreadable: $f"
    done
}

preflight() {
    local tools=() exe i j
    (( DEMO == 0 )) || die "Demo plans support --dry-run only"
    [[ $OSTYPE == linux* ]] || die "Real WES processing requires Linux"
    export PATH="$ENV_DIR/bin:$PATH"
    (( ! do_qc )) || tools+=(fastp)
    (( ! do_map )) || tools+=(bwa gatk)
    [[ $step == qc ]] || tools+=(samtools)
    (( ! do_call )) || tools+=(gatk bcftools)
    for exe in awk stat mkdir "${tools[@]}"; do
        command -v "$exe" >/dev/null || die "Missing executable: $exe"
    done
    require_files "${reads[@]}"
    for (( i=0; i<${#reads[@]}; i++ )); do
        for (( j=0; j<i; j++ )); do
            [[ ! ${reads[i]} -ef ${reads[j]} ]] || die "Input FASTQs must be distinct"
        done
    done
    if [[ $step != qc ]]; then
        require_files "$ref" "$ref".{fai,amb,ann,bwt,pac,sa} "${ref%.fasta}.dict" \
            "$dbsnp" "$dbsnp.tbi" "$mills" "$mills.tbi"
    fi
    if (( do_call )); then
        [[ $TARGETS == *.bed ]] || die "Provide an uncompressed capture .bed with --targets"
        require_files "$TARGETS" "$gnomad" "$gnomad.tbi"
        awk 'NR==FNR {len[$1]=$2; next}
             /^#/ || /^(track|browser)[[:space:]]/ || NF==0 {next}
             {sub(/\r$/, "")}
             !($1 in len) || $2!~/^[0-9]+$/ || $3!~/^[0-9]+$/ || $2+0>=$3+0 || $3+0>len[$1] {exit 1}
             {n++} END {if (!n) exit 1}' "$ref.fai" "$TARGETS" || die "Invalid BED or reference mismatch"
        if [[ $step == tumor-only || -e $pon || -e $pon.tbi ]]; then
            require_files "$pon" "$pon.tbi"
            pon_args=(--panel-of-normals "$pon")
        else
            printf 'No panel of normals found. Mutect2 will run without it.\n' >&2
        fi
    fi
}

# Exclusive mkdir is the stage lock. Do not reuse partial or changed outputs.
record() { stat -Lc '%n %d:%i %s %y' -- "$@"; }
begin_stage() {
    local d=$1 requested=$2
    shift 2
    skip=0
    if (( dry )); then
        if (( ! requested )); then skip=1; fi
        return 0
    fi
    [[ ! -L $d && ! -L ${d%/*} ]] || die "Refusing redirected output: $d"
    if [[ -d $d ]]; then
        require_files "$d/.complete" "$@"
        local current
        current=$(record "$@")
        [[ $current == "$(<"$d/.complete")" ]] || die "Inputs or outputs changed: $d"
        printf 'Reusing checked stage: %s\n' "$d"
        skip=1
        return
    fi
    (( requested )) || die "Missing previous stage: $d"
    mkdir -p -- "${d%/*}"
    mkdir -- "$d"
}
finish_stage() {
    local d=$1
    shift
    (( ! dry )) || return 0
    require_files "$@"
    record "$@" > "$d/.complete"
    printf 'Completed: %s\n' "$d"
}
show() { printf '%q ' "$@"; }
run() {
    if (( dry )); then show "$@"; printf '\n'; else "$@"; fi
}

qc() {
    local s=$1 r1=$2 r2=$3 d=$clean/$1
    local files=("$r1" "$r2" "$d/${s}_clean_R1.fq.gz" "$d/${s}_clean_R2.fq.gz" "$d/fastp.json" "$d/fastp.html")
    begin_stage "$d" "$do_qc" "${files[@]}"
    (( ! skip )) || return 0
    run fastp -i "$r1" -I "$r2" -o "$d/${s}_clean_R1.fq.gz" -O "$d/${s}_clean_R2.fq.gz" \
        -w "$THREADS" -j "$d/fastp.json" -h "$d/fastp.html"
    finish_stage "$d" "${files[@]}"
}

check_bam() {
    local s=$1 bam=$2
    run samtools quickcheck -v "$bam"
    (( ! dry )) || return 0
    samtools view -H "$bam" | awk -F '\t' -v id="$s" '
        $1=="@RG" {n++; ok=0; for (i=2;i<=NF;i++) if ($i=="SM:"id) ok=1; if (!ok) bad=1}
        END {exit (!n || bad)}' || die "Unexpected read-group sample: $bam"
    samtools idxstats "$bam" | awk '{n+=$3} END {exit !n}' || die "No mapped reads: $bam"
}

map_sample() {
    local s=$1 d=$maps/$1 fq=$clean/$1
    local bam=$d/${s}_bqsr.bam
    local files=("$fq/.complete" "$ref" "$dbsnp" "$mills" "$bam" "$bam.bai" "$d/duplicates.txt" "$d/recal.table")
    begin_stage "$d" "$do_map" "${files[@]}"
    if (( skip )); then
        if (( ! dry )); then check_bam "$s" "$bam"; fi
        return 0
    fi
    local threads=$(( THREADS > 1 ? THREADS-1 : 1 ))
    local align=(bwa mem -t "$threads" -R "@RG\\tID:$s\\tSM:$s\\tLB:$s\\tPL:ILLUMINA"
                 "$ref" "$fq/${s}_clean_R1.fq.gz" "$fq/${s}_clean_R2.fq.gz")
    local sort_bam=(samtools sort -o "$d/sorted.bam" -)
    if (( dry )); then
        show "${align[@]}"; printf '| '; show "${sort_bam[@]}"; printf '\n'
    else
        "${align[@]}" | "${sort_bam[@]}"
    fi
    run gatk MarkDuplicates -I "$d/sorted.bam" -O "$d/marked.bam" \
        -M "$d/duplicates.txt" --REMOVE_DUPLICATES false --CREATE_INDEX true
    run gatk BaseRecalibrator -R "$ref" -I "$d/marked.bam" \
        --known-sites "$dbsnp" --known-sites "$mills" -O "$d/recal.table"
    run gatk ApplyBQSR -R "$ref" -I "$d/marked.bam" --bqsr-recal-file "$d/recal.table" \
        --create-output-bam-index false -O "$bam"
    run samtools index "$bam" "$bam.bai"
    check_bam "$s" "$bam"
    finish_stage "$d" "${files[@]}"
}

# Inspect allele filters in the original ALT order. Keep the full filtered VCF.
pass_table() {
    local d=$1 table=$2
    run bcftools view -f PASS -Ov -o "$d/sites.vcf" "$d/filtered.vcf.gz"
    if (( dry )); then
        printf '# Check AS_FilterStatus, GT and AD per ALT before normalization.\n'
    else
        awk -v s="$SAMPLE" -v n="$NORMAL" -v review="$d/review.tsv" '
        BEGIN { FS=OFS="\t"; print "CHROM","POS","REF","ALT","reason" > review }
        /^##(fileformat|contig)=/ {print; next}
        /^#CHROM/ {
            for (i=10;i<=NF;i++) {if ("x"$i=="x"s) t=i; if ("x"$i=="x"n) control=i}
            if (!t || (n!="" && (!control || NF!=11)) || (n=="" && NF!=10)) exit 1
            print $1,$2,$3,$4,$5,$6,$7,$8; next
        }
        /^#/ {next}
        {
            a=split($5,alt,","); nf=split($9,fmt,":"); split($t,val,":")
            ad=gt=""; for(i=1;i<=nf;i++) {if(fmt[i]=="AD") ad=val[i]; if(fmt[i]=="GT") gt=val[i]}
            count=split(ad,depth,","); gsub(/[|]/,"/",gt)
            status=""; nf=split($8,info,";")
            for (i=1;i<=nf;i++) if (info[i]~/^AS_FilterStatus=/) status=substr(info[i],17)
            m=split(status,filt,/[|]/)
            for (i=1;i<=a;i++) {
                why=""
                if ((status!="" || a>1) && (m!=a || filt[i]!~/^(SITE|PASS)$/)) why="allele_filter"
                else if (!index("/"gt"/","/"i"/") || count!=a+1 || depth[i+1]!~/^[0-9]+$/ || depth[i+1]+0<1) why="tumor_GT_AD"
                else if ($1!~/^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y)$/ || $4!~/^[ACGT]+$/ || alt[i]!~/^[ACGT]+$/) why="contig_or_allele"
                if (why) print $1,$2,$4,alt[i],why > review
                else print $1,$2,".",$4,alt[i],".","PASS","."
            }
        }
        END {if (!t || (n!="" && !control)) exit 1}' "$d/sites.vcf" > "$d/alleles.vcf"
    fi
    run bcftools norm -c e -f "$ref" -Ov -o "$d/normalized.vcf" "$d/alleles.vcf"
    if (( dry )); then printf '# Write allele table to %s\n' "$table"; return; fi
    awk -v s="$SAMPLE" -v mode="$step" -v review="$d/review.tsv" '
        BEGIN {
            FS=OFS="\t"
            single=(mode=="tumor-only")
            print "sample_id","assembly","CHROM","POS","REF","ALT","FILTER" (single ? OFS "evidence" : "")
        }
        !/^#/ {
            if (length($4)>1 && length($5)>1) {print $1,$2,$4,$5,"complex" >> review; next}
            if (seen[$1,$2,$4,$5]++) exit 1
            print s,"GRCh38",$1,$2,$4,$5,"PASS" (single ? OFS "tumor_only_candidate" : "")
        }' "$d/normalized.vcf" > "$table"
}

call_variants() {
    local d=$calls/$SAMPLE tumor=$maps/$SAMPLE/${SAMPLE}_bqsr.bam
    local table=$d/$SAMPLE.Mutect2.PASS.tsv normal_args=()
    local files=("$tumor" "$ref" "$TARGETS" "$gnomad" "$d/raw.vcf.gz" "$d/raw.vcf.gz.stats"
                 "$d/f1r2.tar.gz" "$d/orientation.tar.gz" "$d/filtered.vcf.gz" "$d/review.tsv")
    if [[ $step == tumor-only ]]; then
        table=$d/$SAMPLE.Mutect2.tumor-only.candidates.tsv
    else
        local normal=$maps/$NORMAL/${NORMAL}_bqsr.bam
        normal_args=(-I "$normal" -normal "$NORMAL")
        files+=("$normal")
    fi
    files+=("$table")
    if (( ${#pon_args[@]} )); then files+=("$pon"); fi
    begin_stage "$d" 1 "${files[@]}"
    (( ! skip )) || return 0
    run gatk Mutect2 -R "$ref" -I "$tumor" "${normal_args[@]}" -L "$TARGETS" \
        --germline-resource "$gnomad" "${pon_args[@]}" --native-pair-hmm-threads "$THREADS" \
        --f1r2-tar-gz "$d/f1r2.tar.gz" -O "$d/raw.vcf.gz"
    run gatk LearnReadOrientationModel -I "$d/f1r2.tar.gz" -O "$d/orientation.tar.gz"
    run gatk FilterMutectCalls -R "$ref" -V "$d/raw.vcf.gz" --stats "$d/raw.vcf.gz.stats" \
        --orientation-bias-artifact-priors "$d/orientation.tar.gz" -O "$d/filtered.vcf.gz"
    pass_table "$d" "$table"
    finish_stage "$d" "${files[@]}"
}

if (( dry )); then
    printf '# Preview only. Tools and inputs are unchecked. Only mandatory resources are shown.\n'
    if (( do_call )) && [[ -z $TARGETS ]]; then
        printf '# Missing --targets. Replace the placeholder with the actual capture BED.\n'
        TARGETS='<capture.bed>'
    fi
else
    preflight
fi
for i in "${!samples[@]}"; do
    qc "${samples[i]}" "${reads[2*i]}" "${reads[2*i+1]}"
done
if [[ $step != qc ]]; then
    for s in "${samples[@]}"; do map_sample "$s"; done
fi
if (( do_call )); then call_variants; fi
if [[ $step == all && -z $NORMAL ]]; then
    printf '# No matched normal. Stopping after mapping and BQSR.\n'
fi
