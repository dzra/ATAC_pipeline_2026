# Paired-end ATAC-seq

Run one paired FASTQ library through Trim Galore and FastQC, Bowtie2, Picard, MACS3, deepTools and HOMER. Each run produces a filtered, indexed BAM, narrow peaks, a CPM bigWig, fragment FRiP, and known and de novo motif reports. Raw reads and reference files stay untouched.

## Quick start

Use Linux and Bash with Conda or Mamba. Run these commands from the directory containing the script. On BioHPC, follow [BioHPC setup](#biohpc-setup) instead.

```bash
conda env create -f environment.yml
conda activate atac-seq
bash atac_seq.sh --check
bash atac_seq.sh --help
```

If you need a Bowtie2 index, build it once from the same uncompressed FASTA you will supply to the pipeline. Include mitochondrial DNA and other assembly sequences in the reference so reads can align to them before filtering.

```bash
mkdir -p index
bowtie2-build --threads 8 reference.fa index/reference
```

Run one sample from plain or gzipped FASTQs. Use the prefix of the Bowtie2 index files for `-x`. For example, if the files start with `index/reference.1.bt2` or `index/reference.1.bt2l`, use `index/reference`.

```bash
bash atac_seq.sh \
  -1 reads/ATAC_rep1_R1.fastq.gz \
  -2 reads/ATAC_rep1_R2.fastq.gz \
  -i ATAC_rep1 -o results \
  -x index/reference -f reference.fa \
  -t 8
```

Run the same command for each library, changing the two FASTQs and the sample name. Different samples can share an output directory. For a repeat run, use a new sample name or output directory so earlier results remain intact. Input accessions should first be downloaded as paired FASTQs.

One run accepts one FASTQ per mate. You can give exact filenames or quote a wildcard pattern, for example `--r1 "reads/ATAC_rep1_*_R1_*.fastq.gz"`. The pipeline checks that each pattern matches exactly one file.

## SLURM

The launcher sets the resources and calls the pipeline. Submit from this directory or set `ATAC_DIR` to its absolute path. The bundled launcher is a generic template. Add your partition and adjust the resources for your cluster. Outside BioHPC, activate the environment before submission and ensure your cluster exports it to jobs.

```bash
sbatch launch_atac_biohpc.sh --check
sbatch launch_atac_biohpc.sh \
  --r1 reads/ATAC_rep1_R1.fastq.gz \
  --r2 reads/ATAC_rep1_R2.fastq.gz \
  --sample ATAC_rep1 --outdir results \
  --index index/reference --fasta reference.fa
```

To keep sample settings in a launcher, replace its last line with the following command. Keep the final `"$@"` so that `sbatch launch_atac_biohpc.sh --resume` and `sbatch launch_atac_biohpc.sh --check` work without retyping the inputs.

```bash
sample=ATAC_rep1
bash "$pipeline/atac_seq.sh" \
  --r1 "reads/${sample}_*_R1_*.fastq.gz" \
  --r2 "reads/${sample}_*_R2_*.fastq.gz" \
  --sample "$sample" --outdir results \
  --index index/reference --fasta reference.fa \
  "$@"
```

The default thread count is `SLURM_CPUS_PER_TASK` when set and 4 otherwise. Use `--threads N` to request fewer workers. The launcher calls the main script directly so it can locate its environment file even when SLURM runs the launcher from a spool directory.

## Recover after FRiP

Use `--resume` if a job stopped at bigWig generation or during a new HOMER run. Supply the original sample name, output directory and FASTA. Include the original `-b regions.bed` if you used a blacklist. Earlier versions did not record that path. New runs save it in the QC table.

```bash
bash atac_seq.sh --resume -i ATAC_rep1 -o results -f reference.fa -t 8
```

Recovery checks the indexed BAM, saved chromosome lengths, pair count, peak and summit counts, FRiP entry, and the reference's non-N base count. It rebuilds the temporary nuclear FASTA and uses the saved summit windows. It leaves the earlier BAM, QC table, peaks, trimmed reads and logs untouched. New logs go under `logs/SAMPLE/resume.*/`.

If deepTools reported overlapping blacklist regions, resume with the original BED path. The script rebuilds a sorted, merged BED in the temporary directory. The saved peak calls and FRiP remain valid because merging overlapping or adjacent intervals preserves the set of excluded bases. For new coverage failures, the last 60 lines of `bamCoverage.log` also appear in the job's standard error output.

The script creates the bigWig if missing and reuses it if a subsequent HOMER run failed. New runs publish the track and the HOMER directory only after each step succeeds. An existing HOMER directory stops recovery to protect its contents. Recovery cannot change filtering or peak calling settings.

## BioHPC setup

The main script handles activation, setup and repairs. It detects the shared Conda installation at `/cm/shared/apps/python/3.12.x-mamba` and uses `/home2/$(id -un)/envs/atac-seq`. You can override these locations by exporting `BIOHPC_CONDA_BASE` and `ATAC_ENV`. If neither the BioHPC paths nor overrides are present, the script uses the tools in your current environment.

The following commands use the generic launcher. If your account needs a partition, add `--partition=super` or the appropriate partition before the script name.

- If the environment already exists, submit `sbatch launch_atac_biohpc.sh --check`. Check the log for `bamCoverage 3.5.6` and `Tool check passed.`
- For an initial installation, keep `environment.yml` beside `atac_seq.sh`. Submit `sbatch launch_atac_biohpc.sh --setup` once, wait for completion and run the check.
- If the check reports `No module named 'deeptools'`, submit `sbatch launch_atac_biohpc.sh --repair-deeptools` when no other jobs are using that environment. This explicitly reinstalls deepTools 3.5.6 and asks Conda to freeze installed dependencies. Wait for completion and repeat the check.

Normal runs leave the installed packages unchanged. Before processing reads, the main script verifies the required tools and starts deepTools with the environment's Python. This avoids stale user executables in `~/.local/bin`. Use `bash atac_seq.sh --help` to see the options without loading Conda.

## Choosing alignments

| Setting | Paired reads retained |
| --- | --- |
| Default or `--mapq 0` | All concordant pairs on retained chromosomes. Bowtie2 reports one placement per pair, including multimappers. |
| `--mapq 1` | Both mates must have MAPQ â‰¥ 1. Some tied alignments can still pass. |
| `--unique-only` | Both mates must have MAPQ â‰¥ 1. The best paired score must exceed the runner-up if Bowtie2 found one. |

Use `--unique-only` for a single best placement among those found by Bowtie2. It compares Bowtie2's `ZP` and `Zp` pair scores. An inferior second hit can pass. Bowtie2's search is heuristic, so additional placements may go undetected. The default keeps a reported placement on a retained chromosome even when an alternative exists. If the reported placement is on an excluded contig, the pair is discarded without reassignment.

Picard removes duplicates by default. Add `--allow-duplicates` or `-d allow` to retain marked PCR duplicates. Picard still removes optical duplicates it can identify from the read names. MACS3 uses `--keep-dup all` to honor the BAM-level choice.

## Reference and chromosome selection

The script checks that the Bowtie2 index and FASTA have the same sequence names and lengths. Build them from the same assembly, since this check cannot detect base substitutions that preserve lengths.

- By default, keep positive integer chromosome names, X and Y, optionally prefixed by `chr`. This covers standard mouse and human names such as `chr1`, `chrX`, `1` and `X`. It excludes `chrM`, `MT`, unplaced scaffolds, random contigs, alternate haplotypes and patch sequences.
- For other naming schemes or a narrower selection, supply `--chromosomes nuclear.txt` with the exact FASTA names of complete nuclear chromosomes, one per line. This list replaces the default. Check assembly annotations when accessions or numeric contig names obscure which sequences are nuclear chromosomes.
- The script records full retained chromosome lengths and counts non-N bases on those chromosomes for MACS3 `-g`. This is an effective-size estimate. A read-length-specific estimate of uniquely mappable sequence requires additional mappability information.
- Optionally supply `--blacklist regions.bed` from the same assembly with matching names. The pipeline sorts the intervals and uses `bedtools merge` to combine overlaps and directly adjacent intervals. It preserves positive gaps and leaves the original file untouched. Peak and summit filtering and deepTools use this same temporary three-column BED. The BAM and original MACS3 calls stay intact.

## Analysis details

- Bowtie2 aligns end to end with dovetailing enabled, a 2,000 bp maximum fragment length, and no mixed or discordant pairs. Both mates pass or fail together. Filtering occurs before Picard.
- MACS3 uses paired fragments (`BAMPE`), `-q 0.05` and `--call-summits`. The summit coordinate is the narrowPeak start plus column 10. A peak may contain multiple summits.
- FRiP is the fraction of final fragments overlapping at least one retained peak. A fragment spanning several peaks counts once. The calculation uses the full insert, including the gap between the sequenced ends.
- The bigWig uses read coverage, CPM normalization, 5 bp bins and 50 bp smoothing.
- HOMER takes the 150 bp BED interval `[summit - 75, summit + 75)` for each eligible summit. Windows extending past a chromosome end are skipped. HOMER 5.1 uses `-size given` and selects its background from the retained nuclear FASTA with `-useNewBg -NN 1000000 -nsubBins 3`. The target and background FASTAs are saved for inspection. No HOMER genome installation is needed.
- If there are no eligible summit windows, the script writes `SKIPPED.txt` in the sample's HOMER directory. With no retained peaks, FRiP is zero. If no pairs survive filtering, the pipeline stops before peak calling.

## Where to find the results

Paths are relative to `-o`. Replace `SAMPLE` with the name given to `-i`.

| Path | Contents |
| --- | --- |
| `qc/SAMPLE.tsv` | Per-sample settings, reference sizes, counts in pairs, peak rows, motif windows and FRiP |
| `qc/SAMPLE.chrom.sizes` | Retained chromosome names and lengths |
| `qc/SAMPLE.duplicates.txt` | Picard duplicate metrics |
| `trimmed_fastq/SAMPLE/` | Trimmed paired reads, trimming reports and FastQC HTML |
| `bam/SAMPLE.bam`, `bam/SAMPLE.bam.bai` | Coordinate-sorted filtered pairs and index |
| `macs3_out/SAMPLE_peaks.narrowPeak`, `macs3_out/SAMPLE_summits.bed` | Original MACS3 calls and one-base summits |
| `macs3_out/SAMPLE_peaks_FDR.bed` | Retained calls with chromosome, start, end and âˆ’log10(q). Multiple summits can share a span. |
| `macs3_out/SAMPLE_summits_pm75.bed` | Summit windows passed to HOMER |
| `bw/SAMPLE_CPM.bw` | Normalized coverage |
| `homer/SAMPLE/knownResults.html`, `homer/SAMPLE/homerResults.html` | Known and de novo motif reports. Keep the supporting subdirectories alongside these HTML files. |
| `logs/SAMPLE/` | Tool logs, including Bowtie2 alignment rates |

Temporary files, including a copy of the retained reference and the pre-duplicate BAM, use space under the output directory. The script removes these temporary files on exit. Check the sample logs if a run stops.

## Test the installation

```bash
python tests/smoke_test.py
```

The test builds a small artificial reference, paired reads and an unsorted BED with overlapping and duplicate entries. It checks peak exclusion, the original blacklist, the BAM, bigWig, QC, motif reports and extracted summit sequences. It takes several minutes. It needs no biological data. The supplied Linux environment pins Perl 5.32.1 because HOMER 5.1 report generation failed with Perl 5.44 during testing.

## Method references

[Required Bowtie2 inputs and alignment reporting](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml) Â· [MACS3 peak calling](https://macs3-project.github.io/MACS/docs/callpeak) Â· [Effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html) Â· [HOMER motif analysis](https://homer.ucsd.edu/homer/ngs/peakMotifs.html)

Example results:

<img width="2535" height="829" alt="image" src="https://github.com/user-attachments/assets/453c4b5a-ddea-4ecf-a006-ab7585c8d5b7" />

<img width="2539" height="832" alt="image" src="https://github.com/user-attachments/assets/e154c541-afdb-4419-8a25-74be11209c94" />

<img width="2158" height="1215" alt="image" src="https://github.com/user-attachments/assets/2a713070-099f-4556-8ac5-f6d1aa3f9a12" />

<img width="2158" height="1210" alt="image" src="https://github.com/user-attachments/assets/b2a1cabb-4ba8-40c5-b2ce-7d8b7c1524b9" />
