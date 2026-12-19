# xTea2

**Transposable element insertion calling from short-read WGS, in a single process.**

xTea2 identifies mobile element insertions (**L1**, **Alu**, **SVA**) from paired-end Illumina
BAM/CRAM. It is a reimplementation of [xTea](https://github.com/parklab/xTea): where the original
generates a shell script that you then submit, xTea2 runs start to finish in one invocation, and a
**C++ scan engine** collects clipped and discordant reads in a single BAM pass instead of one pass
per element type.

Against the original on the same HG002 30× WGS BAM, same 24 cores and 64 GB:

| | xTea | **xTea2 v2.0.1** |
|---|---|---|
| wall clock | 1:03 | **0:41** (**~1.5×** faster) |
| peak memory | 38.1 GB | **22.5 GB** (**59%**) |
| run-to-run call sets | vary | **byte-identical**\* |
| sensitivity / precision | 80.7% / 87.6% | 80.6% / **88.6%** |

\*Measured over three replicates of an earlier xTea2 build. See [Performance](#performance) for
details.

---

## Requirements

- **bwa** ≥ 0.7.17 and **samtools** ≥ 1.0, on `PATH`
- **htslib** ≥ 1.22 and **pkg-config**, to build the C++ scan engine
- **Python** ≥ 3.10, with `numpy`, `pysam`, `pyyaml` and `scipy` (installed for you by either
  route below)

## Install

### 1. Get the code and the repeat library

```bash
git clone https://github.com/corinsexton/xTea.git
cd xTea
git checkout v2.0.3        # latest release; or `git checkout xTea2` for the development branch

wget https://github.com/parklab/xTea/raw/master/rep_lib_annotation.tar.gz
tar -xzf rep_lib_annotation.tar.gz
```

You also need a decompressed gene annotation GFF3 from
[GENCODE](https://www.gencodegenes.org/human/): the GRCh38 release for `--genome hg38`, the
GRCh37-lift release for `hg19`.

### 2. Install the Python package

Conda (recommended; it pins a verified combination):

```bash
mamba env create -f envs/xtea2.yml
conda activate xtea2
pip install -e .
```

Or plain pip into any Python ≥ 3.10:

```bash
pip install .
```

Either way you get an **`xtea2`** command on `PATH`.

### 3. Build the C++ scan engine

The binary is not tracked in git, so every fresh clone must build it:

```bash
make -C src/csrc
# if htslib is not on the default pkg-config path:
PKG_CONFIG_PATH=/path/to/htslib/lib/pkgconfig make -C src/csrc
```

Optional, faster BAM/CRAM decoding: an htslib built with
[libdeflate](https://github.com/ebiggers/libdeflate) inflates BGZF blocks several times faster
than zlib, which shortens the scan pass. The calls are the same either way. Build libdeflate and
an htslib against it, then point the build at that htslib with `HTS_PREFIX`:

```bash
# libdeflate (CMake)
cmake -S libdeflate-1.24 -B build-ld -DCMAKE_INSTALL_PREFIX=/opt/libdeflate
cmake --build build-ld && cmake --install build-ld

# htslib with libdeflate
cd htslib-1.22
./configure --prefix=/opt/htslib-deflate --with-libdeflate \
    CPPFLAGS=-I/opt/libdeflate/include \
    LDFLAGS="-L/opt/libdeflate/lib -Wl,-rpath,/opt/libdeflate/lib"
make && make install
cd -

make -C src/csrc HTS_PREFIX=/opt/htslib-deflate
```

`HTS_PREFIX` is empty by default, which builds against the htslib pkg-config finds. Changing it
rebuilds `xtea_scan`.

If you installed the package outside the repo, export `XTEA2_SCAN_BIN=/path/to/xtea_scan` or put
`xtea_scan` on `PATH`.

### 4. Verify the install

```bash
python3 -m pytest -m "not slow"
```

Build `xtea_scan` first, or the scan-engine tests are skipped. See
[tests/README.md](tests/README.md) to point the suite at your own data.

## Quick start

```bash
xtea2 \
  -i sample.cram \
  -s my_sample \
  -o /path/to/output \
  --reference /path/to/reference.fa \
  --rep-lib-dir /path/to/rep_lib_annotation \
  --gene-gff3 /path/to/genes.gff3 \
  --types L1,Alu,SVA \
  --genome hg38 \
  --parallel-downstream \
  -n 24
```

This writes a merged VCF to `<output>/my_sample/my_sample.vcf`. Add `--dry-run` to print the
per-step plan and exit without running anything.

### Genotypes

Germline calls are genotyped 0/1 or 1/1 by a beta-binomial likelihood on the split-read
(`AF_CLIP` vs `AF_FMAP`) and read-pair (`AF_DISC` vs `AF_CONCORDNT`) counts. The expected alt
fraction of each read type for each genotype is fitted per sample by EM over all of the sample's
calls, and written to the VCF header as `##xtea2_genotype_params`. Samples with fewer than 50
informative calls use HG002 defaults. FORMAT carries `GT:GQ:GTL:AF_SR:AF_PE:VAF:VAF_CI`. `GTL` holds the
log10 likelihoods of 0/1 and 1/1, in that order.
`GQ` carries a per-call error floor of 0.001, so it is at most 30, and is conditional on the site carrying the insertion: it weighs 0/1
against 1/1 only, because 0/0 is not modeled.

`VAF` is a per-site maximum-likelihood allele fraction, with a 95% interval in `VAF_CI`. It
corrects each read type for the reads an insertion of that length is expected to give, from the
read length, the insert-size distribution, the insertion length (`SVLEN`) and the TSD length, so a
short Alu and a full-length L1 are put on the same scale. The model and its calibration are
recorded as `##xtea2_vaf_params`. At the truth sites of 7 genomes (HG002 at 10x and 30x, 2x150 and
2x250; three 1000 Genomes samples), het calls have a median VAF of 0.50-0.51 and hom calls
0.99-1.0, and 90-98% of 95% intervals cover the truth.
Case-control runs are not genotyped (`GT=./.`). Mosaic runs get `VAF` and `VAF_CI` but no
genotype; see [Mosaic](#mosaic-experimental). The model is described in
[README_NOTES](docs/supplemental/README_NOTES.md#per-site-vaf-model).

To re-genotype an existing xTea2 VCF from its INFO counts, pass the merged (all-family) VCF so
the fit sees every call of the sample:

```bash
xtea2-genotype my_sample.vcf -o my_sample.regenotyped.vcf
# or, without installing: python -m xtea.x_genotype_lik my_sample.vcf -o out.vcf
```

VAF needs the read length and insert size. They are taken from the input's `##xtea2_vaf_params`
line; for a VCF without one, pass `--basic-info <output>/<sample>/tmp_basic/basic_cov_is_rlth_info.txt`
or `--read-length`, `--insert-mean` and `--insert-sd`. Add `--mosaic` for VAF without a genotype.

## Options

### Required

```
  -i, --input                Input BAM or CRAM (sorted and indexed). Pass several
                             space-delimited paths in ONE argument to pool libraries
                             of one sample: -i "a.cram b.cram c.cram"
  -s, --sample               Sample identifier (used in output file names)
  -o, --output-dir           Output directory
  --reference                Reference genome FASTA (also used to decode CRAM)
  --rep-lib-dir              Path to the decompressed rep_lib_annotation/ directory
  --gene-gff3                Gene annotation in GFF3 format
```

### Common

```
  --types                    Comma-separated MEI types. Default: L1,Alu,SVA
  --genome                   Genome build subdirectory under --rep-lib-dir. Default: hg38
  -n, --cores                Worker cores. Default: 8
  --parallel-downstream      Run the per-type steps concurrently. Faster; results unchanged.
  --nfclip                   Min clipped reads at the final filter. Default: 4
  --nfdisc                   Min discordant reads at the final filter. Default: 5
  --flklen                   Flank length for realignment and transduction (bp). Default: 3000
  --blacklist                Blacklist BED (centromeres, segmental dups). Default: none
  --region-mask SPEC         Drop candidates in these regions: BED/BED.gz paths, built-in
                             names (simple_repeats, segdup, centromeres), 'default' or
                             'none'. Unset: 'default' under --mosaic, 'none' otherwise.
  --ignore-rg                Allow multi-file input whose @RG SM tags differ (otherwise
                             a hard error, to prevent accidental sample mixing)
  --keep-intermediates       Keep per-type VCFs, logs and intermediates on success
  --resume                   Reuse completed scan output from a previous run when its inputs
                             and the scan binary are unchanged
  --dry-run                  Print the per-step plan and exit
```

Clip and discordant read cutoffs used to seed candidates are derived from each BAM's own coverage;
there is no `--nclip`, `--cr` or `--nd`.

### Tumor and case-control (somatic)

```
  --tumor                    Tumor sample: scale the coverage-derived cutoffs by --purity
  --purity                   Tumor purity, 0..1. Default: 0.45
  --case-control             Somatic calls against a matched normal. Requires --normal-bam.
                             Output is SOMATIC CALLS ONLY; no germline VCF is written.
  --normal-bam               Matched normal BAM/CRAM (same multi-file convention as -i)
```

```bash
xtea2 \
  -i tumor.cram -s patient_01 -o /path/to/output \
  --reference /path/to/reference.fa \
  --rep-lib-dir /path/to/rep_lib_annotation \
  --gene-gff3 /path/to/genes.gff3 \
  --case-control --normal-bam normal.cram \
  --tumor --purity 0.72 \
  -n 24
```

### Mosaic (experimental)

`--mosaic` calls low-allele-fraction insertions from high-coverage (200×+) bulk data from one
sample. **It is implemented but not yet validated; treat its output as experimental.**

```
  --mosaic                   Low clip/disc cutoffs, polyA tally, mosaic post-filter and
                             --region-mask default
  --mosaic-min-clip N        Clip-support cutoff. Default: 2
  --mosaic-min-disc N        Discordant-support cutoff. Default: 2
```

```bash
xtea2 \
  -i "rep1.cram rep2.cram" -s tissue_01 -o /path/to/output \
  --reference /path/to/reference.fa \
  --rep-lib-dir /path/to/rep_lib_annotation \
  --gene-gff3 /path/to/genes.gff3 \
  --mosaic --region-mask simple_repeats.bed,segdup.bed.gz,centromeres.bed.gz \
  -n 24
```

Mosaic calls get `VAF` and `VAF_CI` (`GT=./.`). The model is calibrated on the sample's germline
calls, and its background (alt reads found at sites without an insertion) is measured at 1000
random positions of the sample's BAM, which adds about 2 minutes. On the SMaHT HapMap mixture
(BCM 300x; WashU, UW and NYGC 100x), the median estimate at 5-6% VAF is 0.71-1.10x the truth and
92-95% of intervals cover it. At 1% and below, a third to a half of estimates are 0, with an
upper bound of about 5-10%: read such calls as "present, below about 5-10%".

> The built-in region masks currently point to files on the Park lab's O2 cluster and are
> GRCh38-only. Elsewhere, pass `--region-mask` with your own GRCh38 BEDs (simple repeats,
> segmental duplications, centromeres) or `--region-mask none`, or `--mosaic` will stop with
> `region mask file(s) not found`.

Transduction, scan-engine and diagnostic options are documented in
[docs/supplemental/README_NOTES.md](docs/supplemental/README_NOTES.md). Run `xtea2 --help` for the
full list.

## Output

- **Merged VCF** at `<output>/<sample>/<sample>.vcf`, unified across types and deduplicated. By
  default this is the only file kept.
- Failed or incomplete runs are never cleaned up.
- Reserve several GB of scratch per run: a whole-genome run reached about 7 GB before cleanup.

## Performance

On HG002 30× WGS (24 cores, 64 GB), xTea2 v2.0.1 runs **about 1.5× faster than xTea on 59% of the
memory**, with essentially the same pooled sensitivity (80.6% vs 80.7%) and higher precision (88.6%
vs 87.6%). Its call set on this BAM is identical to v2.0.0's; the v2.0.1 fixes change calls only on
`bwa mem -Y` alignments and CRAM input (see [docs/BUG_LOG.md](docs/BUG_LOG.md)). In three-replicate runs of an earlier build, xTea2 produced **byte-identical call sets**
while xTea's varied from run to run. Methodology, per-family results and caveats are in
[docs/supplemental/README_NOTES.md](docs/supplemental/README_NOTES.md#benchmark-methodology-hg002).

## Scope and limitations

- **Validated:** hg38, short-read Illumina WGS, germline, L1/Alu/SVA.
- **Implemented but not validated:** other genome builds, case-control/somatic mode, mosaic mode.
- **Aligner:** validated on bwa-mem (and bwa-compatible, e.g. Sentieon/DRAGEN) alignments. Aligners
  that leave repeat-derived mates unmapped instead of placing them on a reference copy (e.g.
  Novoalign) lose almost all discordant-pair support, and sensitivity collapses (HG002 GIAB 2x250
  Novoalign: 25 calls). Realign such data with `bwa mem` first (see the
  [notes](docs/supplemental/README_NOTES.md#aligner)).
- **A default run does not reproduce legacy xTea's output exactly:** transduction detection was
  fixed so that SVA transductions from reference copies can be found on hg38 (see the
  [notes](docs/supplemental/README_NOTES.md#transduction-detection-options)).
- **Not carried over from xTea:** long reads, 10X linked reads, de-novo trio calling, reference TE
  deletion and population allele frequency. Use [upstream xTea](https://github.com/parklab/xTea) for
  those.

## Citation

If you use xTea, please cite:

> Chu, Chong, Rebeca Borges-Monroy, Vinayak V. Viswanadham, Soohyun Lee, Heng Li, Eunjung Alice Lee,
> and Peter J. Park. "Comprehensive identification of transposable element insertions using multiple
> sequencing technologies." *Nature Communications* 12, no. 1 (2021): 3836.
