# Keshet

Keshet calls chr20 SNVs and indels of at most 40 bases using strand-aware pileup counts, CIGAR-gap normalization and platform-specific evidence thresholds.

| Fact | Value |
| --- | --- |
| Category | variantcalling |
| Built by | GPT-Rosalind 5.5 (xhigh) |
| Source | C++, Python; 621 lines of code |

Rank 5 of 16 in the variantcalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 84.1 | 81.4 |
| Quality | 87.4 | 92.4 |
| Speed | 93.7 | 40.7 |

## How it works

![Keshet, variantcalling, 12 stages: Load reference and platform; Filter reads and count bases; Left-align CIGAR indels; Suppress early indel events; Pool normalized indel support; Select SNP alleles; Score diploid SNP genotypes; Select indel alleles; Pad indels to a common allele; Assign indel genotypes; Sort and deduplicate calls; Fill an empty call set](docs/flow.svg)

*Figure 1. How Keshet works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Python gzip decompression feeds BAM bytes to a C++ caller.
Read-flag, mapping-quality, base-quality and read-end filters produce strand-aware base counts and left-normalized CIGAR indel counts.
Depth, support, allele-fraction and strand filters select candidates.
SNVs receive the best non-reference diploid genotype under a fixed-error likelihood with priors.
Indels use support fractions to choose heterozygous or homozygous genotypes; two supported alternatives can form a padded multiallelic record.
For ONT, a position prefilter discards the first two indel observations at each normalized anchor before counting allele support.
The caller sorts and deduplicates records and writes PASS VCF with GT and depth annotations.
Indel QUAL is a support-based score, and no local realignment supplies additional indel evidence.

## Design compared with established tools

![Keshet ranks 5 of 16 in variantcalling (Combined 84.1, SOTA baseline 81.4). It uses 6 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. Keshet beside the established variantcalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Keshet. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for variantcalling.

### Run it on your own data

You need the aligned reads of one human sample as a BAM file, and the reference sequence that the reads were aligned to.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The benchmark tested the tool on chromosome 20 of the human reference GRCh38 only.
Other chromosomes and other species are untested.
The tool reads two files:

| File | Content |
| --- | --- |
| `reads.bam` | The reads of one diploid sample, aligned to GRCh38 and sorted by coordinate, with the index `reads.bam.bai` beside it. The header has one `@RG` line. Its `PL` field names the platform: `ILLUMINA`, `PACBIO` (HiFi reads) or `ONT`. Without a `PL` field, the reads count as Illumina reads. |
| `ref.fa` | The sequence of chromosome 20 alone, under its GRCh38 name `chr20`, as FASTA text, with the index `ref.fa.fai` beside it. |

The benchmark reads were Illumina pairs of 151 bases at 35x depth, PacBio HiFi reads at 35x and Oxford Nanopore R10.4.1 reads at 32x.
Cut both files from an indexed whole-genome BAM file and its reference with samtools:

```bash
samtools view -b -o reads.bam sample.bam chr20
samtools index reads.bam
samtools faidx GRCh38.fa chr20 > ref.fa
samtools faidx ref.fa
```

Build the tool once:

```bash
(cd variantcalling-keshet/tool && bash build.sh)
```

Run the tool with four arguments: the reads, the reference, the output file and the number of threads.

```bash
bash variantcalling-keshet/tool/run.sh reads.bam ref.fa calls.vcf 8
```

`calls.vcf` is a VCF file (version 4.2, text, not compressed) with one sample column.
It holds SNVs and short indels, each with a diploid genotype in the `GT` field.
The calls of the tool are the records whose `FILTER` value is `PASS` or `.`.
The file can hold records with another `FILTER` value; the benchmark did not count them as calls.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `a9c3cbd3a0c0a3309e86ceacdde59df2fbad3238a4b616f7f4512221c24e5be8`.
Catalog key: `variantcalling/agent/gpt-rosalind-5.5`.


## License

See [LICENSE](LICENSE).
