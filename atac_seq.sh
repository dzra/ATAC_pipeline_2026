#!/usr/bin/env bash
# One paired-end ATAC-seq library per run.
set -Eeuo pipefail
export LC_ALL=C

usage() {
    cat <<'HELP'
Usage
  bash atac_seq.sh -1 R1.fastq.gz -2 R2.fastq.gz -i SAMPLE -o OUTDIR \
                   -x BOWTIE2_INDEX_PREFIX -f REFERENCE.fa [options]

  bash atac_seq.sh --resume -i SAMPLE -o OUTDIR -f REFERENCE.fa [-b BED] [-t N]
  bash atac_seq.sh --check
  bash atac_seq.sh --setup
  bash atac_seq.sh --repair-deeptools

Required for a new sample
  -1, --r1 FILE            First mate FASTQ or a quoted pattern matching one file
  -2, --r2 FILE            Second mate FASTQ or a quoted pattern matching one file
  -i, --sample NAME        Sample name used for output files
  -o, --outdir DIR         Results directory, shareable across samples
  -x, --index PREFIX       Bowtie2 index prefix, without .1.bt2 or .1.bt2l
  -f, --fasta FILE         Matching uncompressed reference FASTA

Options
      --check              Verify tools and start deepTools, then exit
      --resume             Finish bigWig and HOMER after FRiP using the original FASTA
                           and original blacklist, if used. No FASTQs or index needed.
  -t, --threads N          Worker threads (SLURM_CPUS_PER_TASK or 4)
  -d, --duplicates MODE    remove (default) or allow PCR duplicates
      --allow-duplicates   Same as -d allow. Optical duplicates are removed.
  -q, --mapq 0|1           Minimum MAPQ for both mates (default 0, retains multimappers)
      --unique-only        Require MAPQ >= 1 and exclude tied best paired alignments
  -c, --chromosomes FILE   Nuclear chromosome names, one per line (default 1..N, X, Y,
                           each with or without chr)
  -b, --blacklist BED      Optional regions to omit from peaks, motif windows and bigWig.
                           A temporary copy is sorted and merged automatically.
  -h, --help               Print this help

Environment
  On BioHPC, use the shared Conda installation and /home2/USER/envs/atac-seq.
  Set BIOHPC_CONDA_BASE and ATAC_ENV to override these paths. On other systems,
  leave both unset to use your active tools.
      --setup              Create a new environment from the adjacent environment.yml
      --repair-deeptools   Reinstall deepTools 3.5.6 in the managed environment
HELP
}
die() { echo "Error: $*" >&2; exit 1; }

# BioHPC uses the shared Conda installation. Elsewhere, keep the user's active tools.
prepare_environment() {
    local base=${BIOHPC_CONDA_BASE:-/cm/shared/apps/python/3.12.x-mamba}
    local env_dir=${ATAC_ENV:-/home2/$(id -un)/envs/atac-seq}
    local script_dir

    if [[ ! -d $base && -z ${BIOHPC_CONDA_BASE:-} && -z ${ATAC_ENV:-} && ! -f $env_dir/conda-meta/history ]]; then
        [[ -z $maintenance ]] || die "Set BIOHPC_CONDA_BASE and ATAC_ENV for $maintenance."
        return 0
    fi
    [[ -r $base/etc/profile.d/conda.sh && -x $base/bin/conda ]] ||
        die "Cannot access Conda at $base on $(hostname). Check BIOHPC_CONDA_BASE."
    unset PYTHONHOME PYTHONPATH
    export PYTHONNOUSERSITE=1
    if [[ $maintenance == --setup ]]; then
        [[ ! -e $env_dir ]] || die "Path already exists at $env_dir. Leaving it untouched."
        script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
        [[ -r $script_dir/environment.yml ]] || die "Place environment.yml beside atac_seq.sh and run with bash."
        exec "$base/bin/conda" env create -p "$env_dir" -f "$script_dir/environment.yml"
    fi
    [[ -f $env_dir/conda-meta/history ]] ||
        die "No Conda environment at $env_dir. Set ATAC_ENV or run --setup once."
    if [[ $maintenance == --repair-deeptools ]]; then
        exec "$base/bin/conda" install --yes --prefix "$env_dir" --override-channels \
            -c conda-forge -c bioconda --freeze-installed --force-reinstall 'deeptools=3.5.6'
    fi

    # Some Conda activation hooks read unset variables.
    set +u
    # shellcheck source=/dev/null
    source "$base/etc/profile.d/conda.sh"
    conda activate "$env_dir"
    set -u
    [[ $CONDA_PREFIX -ef $env_dir ]] || die "Conda did not activate $env_dir."
    export ATAC_BIN="$CONDA_PREFIX/bin"
    export PATH="$ATAC_BIN:/usr/bin:/bin"
    hash -r
    echo "Active environment is $CONDA_PREFIX"
}

# Resolve quoted wildcards only for a new sample. Never silently pick one of several lanes.
resolve_fastq() {
    local -a matches
    if [[ -f $1 ]]; then printf '%s\n' "$1"; return; fi
    mapfile -t matches < <(compgen -G "$1")
    ((${#matches[@]} == 1)) || die "$2 needs one FASTQ. Found ${#matches[@]} matching $1"
    printf '%s\n' "${matches[0]}"
}

r1='' r2='' sample='' out='' index='' fasta='' chromosomes='' blacklist=''
threads=${SLURM_CPUS_PER_TASK:-4}
duplicates=remove
mapq=0
unique=0
resume=0
check=0
maintenance=''
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --resume) resume=1; shift; continue ;;
        --check) check=1; shift; continue ;;
        --setup|--repair-deeptools)
            [[ -z $maintenance ]] || die "Choose one maintenance action."
            maintenance=$1; shift; continue ;;
        --allow-duplicates) duplicates=allow; shift; continue ;;
        --unique-only) unique=1; shift; continue ;;
        -1|--r1)          r1=${2:-} ;;
        -2|--r2)          r2=${2:-} ;;
        -i|--sample)      sample=${2:-} ;;
        -o|--outdir)      out=${2:-} ;;
        -x|--index)       index=${2:-} ;;
        -f|--fasta)       fasta=${2:-} ;;
        -t|--threads)     threads=${2:-} ;;
        -d|--duplicates)  duplicates=${2:-} ;;
        -q|--mapq)        mapq=${2:-} ;;
        -c|--chromosomes) chromosomes=${2:-} ;;
        -b|--blacklist)   blacklist=${2:-} ;;
        *) die "Unknown option $1. See --help." ;;
    esac
    [[ -n ${2:-} && $2 != -* ]] || die "Missing value for $1"
    shift 2
done
if [[ $maintenance ]]; then
    (( !check && !resume )) || die "Run $maintenance separately from --check or --resume."
elif ((!check)); then
    [[ $sample && $out && $fasta ]] || { usage >&2; exit 1; }
    if ((!resume)); then
        [[ $r1 && $r2 && $index ]] || { usage >&2; exit 1; }
    fi
fi

prepare_environment

# A file in PATH can exist even if its interpreter has been removed.
# In a pipeline environment, call the deepTools entry point with that environment's Python.
coverage=(bamCoverage)
bin=${ATAC_BIN:-}
if [[ $bin ]]; then
    if [[ $PATH != "$bin:"* ]]; then export PATH="$bin:$PATH"; hash -r; fi
elif [[ -n ${CONDA_PREFIX:-} && -x $CONDA_PREFIX/bin/python ]] &&
     "$CONDA_PREFIX/bin/python" -I -c 'from importlib.util import find_spec; import sys; sys.exit(find_spec("deeptools") is None)'; then
    bin=$CONDA_PREFIX/bin
fi
if [[ $bin ]]; then
    echo "Running deepTools through $bin/python"
    coverage=("$bin/python" -I -c 'import sys; from deeptools.bamCoverage import main; sys.argv[0]="bamCoverage"; sys.exit(main())')
fi
tools=(samtools findMotifsGenome.pl bedtools)
if ((!resume || check)); then
    tools+=(trim_galore cutadapt fastqc bowtie2 bowtie2-inspect picard macs3)
fi
for tool in "${tools[@]}"; do
    path=$(command -v "$tool") || die "Missing $tool. Check the ATAC environment."
    if [[ -n ${ATAC_BIN:-} && $path != "$ATAC_BIN/$tool" ]]; then
        die "Expected $ATAC_BIN/$tool, found $path"
    fi
    if ((check)); then echo "$path"; fi
done
if ! "${coverage[@]}" --version; then
    if [[ ${ATAC_BIN:-} ]]; then
        echo "If the deepTools package is missing, run atac_seq.sh --repair-deeptools." >&2
    fi
    die "Could not start bamCoverage with ${coverage[0]}. Check deeptools=3.5.6 in this environment."
fi
if ((check)); then echo "Tool check passed."; exit 0; fi

[[ $sample =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ ]] || die "Use letters, numbers, dots, _ or - in the sample name."
[[ $threads =~ ^[1-9][0-9]*$ ]] || die "Threads must be a positive integer."
[[ $duplicates == remove || $duplicates == allow ]] || die "Choose -d remove or -d allow."
[[ $mapq == 0 || $mapq == 1 ]] || die "Choose --mapq 0 or --mapq 1."
if ((unique)); then mapq=1; fi
files=("$fasta" "$blacklist")
if ((!resume)); then
    r1=$(resolve_fastq "$r1" --r1)
    r2=$(resolve_fastq "$r2" --r2)
    files+=("$r1" "$r2" "$chromosomes")
    [[ ! $r1 -ef $r2 ]] || die "R1 and R2 must be different files."
fi
for file in "${files[@]}"; do
    [[ -z $file || ( -f $file && -r $file && -s $file ) ]] || die "Missing, empty or unreadable file: $file"
done
[[ $(head -c 1 "$fasta") == '>' ]] || die "Use an uncompressed FASTA starting with >."

trim="$out/trimmed_fastq/$sample"
bam="$out/bam/$sample.bam"
prefix="$out/macs3_out/$sample"
peaks="${prefix}_peaks_FDR.bed"
windows="${prefix}_summits_pm75.bed"
bw="$out/bw/${sample}_CPM.bw"
motifs="$out/homer/$sample"
log="$out/logs/$sample"
qc="$out/qc/$sample"
sizes="$qc.chrom.sizes"
stats="$qc.tsv"
if ((resume)); then
    # The previous release cleaned its temporary FASTA even on failure.
    for file in "$bam" "$bam.bai" "$sizes" "$stats"; do
        [[ -s $file ]] || die "Cannot resume. Missing or empty file $file"
    done
    [[ -f $windows && -f $peaks ]] || die "Cannot resume without the peak and summit-window BED files."
    [[ ! -e $motifs ]] || die "HOMER directory already exists at $motifs. Leaving it untouched."
    [[ ! -e $bw || -s $bw ]] || die "Check the empty bigWig at $bw before resuming."
    value() { awk -F '\t' -v key="$1" '$1==key {print $2}' "$stats"; }
    [[ $(value sample) == "$sample" && -n $(value FRiP) ]] || die "Sample mismatch or missing FRiP in $stats"
    [[ $(value motif_windows) == "$(wc -l < "$windows")" && $(value peak_rows) == "$(wc -l < "$peaks")" ]] ||
        die "BED counts disagree with $stats."
    if grep -q '^blacklist[[:space:]]' "$stats"; then
        saved=$(value blacklist)
        [[ $blacklist || $saved == none ]] || blacklist=$saved
        [[ ${blacklist:-none} == "$saved" || $blacklist -ef $saved ]] || die "Use the original blacklist from $stats."
        [[ ! $blacklist || -s $blacklist ]] || die "Missing original blacklist $blacklist."
    elif [[ ! $blacklist ]]; then
        echo "Earlier run did not record the blacklist. Assuming none. Use -b if one was used." >&2
    fi
    samtools quickcheck "$bam"
    mkdir -p "$log" "$out"/{bw,homer}
else
    mkdir -p "$out"/{bam,bw,macs3_out,homer,qc,logs,trimmed_fastq}
    [[ ! -e $bam && ! -e $motifs && ! -e $bw && ! -e $trim && ! -e $peaks ]] ||
        die "Existing results for $sample. Use --resume only after FRiP or choose a new output location."
fi
tmp=$(mktemp -d "$out/.${sample}.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
trap 'echo "Failed at line $LINENO. Check $log." >&2' ERR

# deepTools requires disjoint intervals for CPM. Keep the original path in QC for --resume.
merged_blacklist=''
if [[ $blacklist ]]; then
    echo "[$sample] Sorting and merging blacklist intervals for peak filtering and coverage"
    merged_blacklist="$tmp/blacklist.bed"
    bedtools sort -i "$blacklist" | bedtools merge -i - > "$merged_blacklist" ||
        die "Could not sort and merge $blacklist. Check the BED coordinates."
    [[ -s $merged_blacklist ]] || die "No BED intervals found in $blacklist."
fi

echo "[$sample] Checking the reference and selecting nuclear chromosomes"
samtools faidx --fai-idx "$tmp/all.fai" "$fasta"
if ((resume)); then
    echo "[$sample] Reusing the saved BAM, peak calls, FRiP and summit windows"
    samtools idxstats "$bam" > "$tmp/idxstats"
    awk '$1!="*" {print $1 "\t" $2}' "$tmp/idxstats" > "$tmp/bam.sizes"
    cmp -s "$sizes" "$tmp/bam.sizes" || die "BAM chromosomes differ from $sizes"
    pairs=$(awk '{n+=$3} END {printf "%.0f",n/2}' "$tmp/idxstats")
    [[ $pairs == "$(value final_pairs)" ]] || die "BAM pair count differs from $stats"
    awk 'NR==FNR {len[$1]=$2; next} !($1 in len) || len[$1]!=$2 {exit 1}' "$tmp/all.fai" "$sizes" ||
        die "FASTA chromosomes differ from $sizes"
    cut -f1 "$sizes" > "$tmp/keep"
else
    cut -f1,2 "$tmp/all.fai" | sort > "$tmp/fasta.sizes"
    bowtie2-inspect -s "$index" | awk -F '\t' '/^Sequence-/ {split($2,a," "); print a[1] "\t" $NF}' |
        sort > "$tmp/index.sizes"
    cmp -s "$tmp/fasta.sizes" "$tmp/index.sizes" || die "FASTA and Bowtie2 index differ in sequence names or lengths."

    if [[ $chromosomes ]]; then
        awk '{sub(/\r$/,"")} NF && $1 !~ /^#/ {print $1}' "$chromosomes" | sort -u > "$tmp/keep"
    else
        awk '$1 ~ /^(chr)?([1-9][0-9]*|X|Y)$/ {print $1}' "$tmp/all.fai" > "$tmp/keep"
    fi
    [[ -s $tmp/keep ]] || die "No nuclear chromosomes selected. Supply --chromosomes with exact FASTA names."
    awk 'NR==FNR {keep[$1]=1; next}
         ($1 in keep) && toupper($1) !~ /^(CHR)?(M|MT|MITO|MITOCHONDRION)$/ {
             print $1 "\t" $2; delete keep[$1]
         }
         END {for (c in keep) {print "Unknown or mitochondrial chromosome: " c > "/dev/stderr"; exit 1}}' \
        "$tmp/keep" "$tmp/all.fai" > "$sizes"
fi

# Use the same sequence set for MACS3 and the HOMER background. No writes beside the input FASTA.
samtools faidx --fai-idx "$tmp/all.fai" -n 5000 -r "$tmp/keep" "$fasta" > "$tmp/nuclear.fa"
retained=$(awk '{n+=$2} END {printf "%.0f",n}' "$sizes")
effective=$(awk '!/^>/ {gsub(/[Nn]/,""); n+=length($0)} END {printf "%.0f",n}' "$tmp/nuclear.fa")
((effective > 0)) || die "The selected chromosomes have no non-N bases."
if ((resume)); then
    [[ $effective == "$(value non_N_bp)" ]] || die "FASTA non-N base count differs from $stats"
else
    printf 'metric\tvalue\nsample\t%s\nretained_bp\t%s\nnon_N_bp\t%s\n' "$sample" "$retained" "$effective" > "$stats"
    printf 'min_mapq\t%s\nunique_only\t%s\nduplicates\t%s\n' "$mapq" "$unique" "$duplicates" >> "$stats"

    blacklist_path=none
    if [[ $blacklist ]]; then blacklist_path=$(realpath "$blacklist"); fi
    printf 'blacklist\t%s\n' "$blacklist_path" >> "$stats"

    echo "[$sample] Trimming paired reads and running FastQC"
    mkdir -p "$log"
    # Local links let Trim Galore handle paths with spaces and mates with identical basenames.
    reads=("$r1" "$r2")
    for i in 0 1; do
        file=${reads[i]}
        reads[i]="R$((i+1)).fastq"
        if [[ $file == *.gz ]]; then reads[i]+=.gz; fi
        ln -s "$(realpath "$file")" "$tmp/${reads[i]}"
    done
    mkdir "$tmp/trimmed"
    (cd "$tmp/trimmed" && trim_galore --paired --gzip --fastqc --basename "$sample" "../${reads[0]}" "../${reads[1]}") \
        > "$log/trim.log" 2>&1
    mv "$tmp/trimmed" "$trim"
    for mate in 1 2; do
        [[ -s $trim/${sample}_val_$mate.fq.gz && -s $trim/${sample}_val_${mate}_fastqc.html ]] ||
            die "Missing trimmed reads or FastQC for mate $mate. See $log/trim.log"
    done

    echo "[$sample] Aligning to the full reference and filtering complete pairs"
    # Default Bowtie2 reporting with --reorder gives adjacent mates. ZP and Zp are pair scores.
    scores=()
    if ((unique)); then scores=(--sam-opt-config ZP); fi
    bowtie2 -q -R 3 -N 1 -L 20 -i S,1,0.50 --end-to-end --dovetail -X 2000 \
        --no-mixed --no-discordant --reorder "${scores[@]}" --rg-id "$sample" --rg "SM:$sample" \
        -p "$threads" -x "$index" -1 "$trim/${sample}_val_1.fq.gz" -2 "$trim/${sample}_val_2.fq.gz" \
        2> "$log/bowtie2.log" |
    awk -v q="$mapq" -v unique="$unique" -v stats="$stats" '
        NR==FNR {keep[$1]=1; next}
        /^@SQ\t/ {if (substr($2,4) in keep) print; next}
        /^@/ {print; next}
        {
            first=$0; id=$1; chr=$3; mq=$5
            if ((getline)!=1 || id!=$1 || chr!=$3) {print "Unexpected mate order" > "/dev/stderr"; exit 1}
            total++
            if (chr=="*") {unmapped++; next}
            if (toupper(chr) ~ /^(CHR)?(M|MT|MITO|MITOCHONDRION)$/) {mt++; next}
            if (!(chr in keep)) {other++; next}
            if (mq<q || $5<q) {low++; next}
            if (unique) {
                best=second=""
                for (i=12;i<=NF;i++) {
                    if ($i ~ /^ZP:i:/) best=substr($i,6)
                    if ($i ~ /^Zp:i:/) second=substr($i,6)
                }
                if (best=="") {print "Missing Bowtie2 ZP pair score" > "/dev/stderr"; exit 1}
                if (second!="" && best+0<=second+0) {ties++; next}
            }
            print first; print; kept++
        }
        END {
            printf "trimmed_pairs\t%d\nunaligned_pairs\t%d\nmitochondrial_pairs\t%d\nother_contig_pairs\t%d\n",total,unmapped,mt,other >> stats
            printf "low_mapq_pairs\t%d\nties_removed\t%d\nbefore_duplicates\t%d\n",low,ties,kept >> stats
        }' "$sizes" - |
    samtools sort -T "$tmp/sort" -o "$tmp/sorted.bam" -
    before=$(awk '$1=="before_duplicates" {print $2}' "$stats")
    ((before > 0)) || die "No pairs passed filtering. See $stats and $log/bowtie2.log"

    echo "[$sample] Processing PCR duplicates ($duplicates)"
    dup_option=REMOVE_DUPLICATES=true
    if [[ $duplicates == allow ]]; then dup_option=REMOVE_SEQUENCING_DUPLICATES=true; fi
    picard MarkDuplicates I="$tmp/sorted.bam" O="$bam" M="$qc.duplicates.txt" TMP_DIR="$tmp" \
        "$dup_option" > "$log/picard.log" 2>&1
    samtools quickcheck "$bam"
    samtools index "$bam"
    total=$(samtools idxstats "$bam" | awk '{n+=$3} END {printf "%.0f",n/2}')
    ((total > 0)) || die "No pairs after duplicate filtering."
    printf 'duplicates_removed\t%d\nfinal_pairs\t%d\n' "$((before-total))" "$total" >> "$stats"

    echo "[$sample] Calling MACS3 narrow peaks and centering windows on summits"
    macs3 callpeak -t "$bam" -f BAMPE -g "$effective" -q 0.05 --keep-dup all --call-summits \
        -n "$sample" --outdir "$out/macs3_out" > "$log/macs3.log" 2>&1
    exclude_blacklist() {
        if [[ $merged_blacklist ]]; then bedtools intersect -v -a stdin -b "$merged_blacklist"; else cat; fi
    }
    exclude_blacklist < "${prefix}_peaks.narrowPeak" > "$tmp/peaks"
    awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$9}' "$tmp/peaks" > "$peaks"
    # Column 10 is a zero-based offset. Keep complete 150 bp BED intervals only.
    awk 'BEGIN {OFS="\t"} NR==FNR {len[$1]=$2; next}
         $10>=0 && $10<$3-$2 {
             s=$2+$10
             if (s>=75 && s+75<=len[$1]) print $1,s-75,s+75,$4,0,"+"
         }' "$sizes" "$tmp/peaks" | exclude_blacklist > "$windows"

    echo "[$sample] Computing fragment FRiP"
    in_peaks=0
    if [[ -s $peaks ]]; then
        # A positive template length selects one record per fragment. -u counts each fragment once.
        in_peaks=$(samtools view "$bam" | awk 'BEGIN{OFS="\t"} $9>0 {print $3,$4-1,$4-1+$9}' |
            bedtools intersect -u -a stdin -b "$peaks" | wc -l)
    fi
    printf 'fragments_in_peaks\t%d\npeak_rows\t%d\nmotif_windows\t%d\n' \
        "$in_peaks" "$(wc -l < "$peaks")" "$(wc -l < "$windows")" >> "$stats"
    awk -v n="$in_peaks" -v total="$total" 'BEGIN {printf "FRiP\t%.6f\n",n/total}' >> "$stats"
fi

# Publish only completed files and preserve the logs of a failed attempt.
if ((resume)); then log="$log/resume.${tmp##*.}"; mkdir "$log"; fi
if [[ ! -s $bw ]]; then
    echo "[$sample] Computing the CPM bigWig"
    mask=()
    if [[ $merged_blacklist ]]; then mask=(--blackListFileName "$merged_blacklist"); fi
    "${coverage[@]}" --bam "$bam" -o "$tmp/coverage.bw" --normalizeUsing CPM --binSize 5 --smoothLength 50 \
        --numberOfProcessors "$threads" "${mask[@]}" > "$log/bamCoverage.log" 2>&1 || {
        status=$?
        printf '[%s] bamCoverage failed (exit %d). Full log at %s\n' "$sample" "$status" "$log/bamCoverage.log" >&2
        if [[ -s $log/bamCoverage.log ]]; then
            tail -n 60 -- "$log/bamCoverage.log" >&2 || true
        else
            echo "No output from bamCoverage. Check the job status and resource usage in SLURM." >&2
        fi
        exit "$status"
    }
    [[ -s $tmp/coverage.bw ]] || die "No bigWig. See $log/bamCoverage.log"
    mv "$tmp/coverage.bw" "$bw"
else
    if [[ $bin ]]; then
        "$bin/python" -I -c 'import pyBigWig,sys
with pyBigWig.open(sys.argv[1]) as track, open(sys.argv[2]) as sizes:
    expected = {c: int(n) for c,n in map(str.split, sizes)}
    sys.exit(not track.isBigWig() or track.chroms() != expected)' "$bw" "$sizes" ||
            die "Existing bigWig failed validation. Inspect $bw before resuming."
    fi
    echo "[$sample] Reusing existing $bw"
fi

echo "[$sample] Finding known and de novo motifs with HOMER"
mkdir "$tmp/motifs"
if [[ -s $windows ]]; then
    cp "$windows" "$tmp/summits.bed"
    (cd "$tmp" && findMotifsGenome.pl summits.bed nuclear.fa motifs -size given -p "$threads" \
        -useNewBg -NN 1000000 -nsubBins 3 -dumpFasta) \
        > "$log/homer.log" 2>&1
    [[ -s $tmp/motifs/knownResults.txt && -s $tmp/motifs/knownResults.html && -s $tmp/motifs/homerResults.html ]] ||
        die "Incomplete HOMER output. See $log/homer.log"
else
    echo "No eligible summit windows. HOMER skipped." | tee "$tmp/motifs/SKIPPED.txt" >&2
fi
mv "$tmp/motifs" "$motifs"
echo "[$sample] Done. Summary in $stats"
