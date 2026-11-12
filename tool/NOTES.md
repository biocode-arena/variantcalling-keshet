# Keshet 0.1.0

Keshet is a self-contained germline caller for a single diploid `chr20` sample.

## Algorithm

`run.sh` streams BGZF/BAM through Python's standard `gzip` module and pipes the
uncompressed BAM bytes into a C++17 caller. The C++ program parses the BAM
header directly, picks the first `@RG` `PL` value, defaults to Illumina when no
platform is named, and reads the `chr20` FASTA record without external
bioinformatics libraries.

Secondary, supplementary, duplicate, QC-failed, unmapped and very low mapping
quality records are ignored. Primary alignments are walked through the CIGAR.
Matched `M`, `=`, and `X` columns add strand-aware A/C/G/T counts after
per-platform base-quality and read-end filters. Short CIGAR insertions and
deletions add candidate alleles when the inserted bases pass a small
base-quality check and the allele length is at most 40 bp.

Insertions and deletions are normalized before counting. Insertions are rotated
left through a repeat when the previous reference base matches the final
inserted base; deletions are shifted left while the base before the deleted
tract matches the last deleted base. This merges the common one-repeat-unit
placement differences that arise in homopolymers and short tandem repeats.

SNVs are genotyped from the A/C/G/T pileup with a simple diploid
genotype-likelihood model over 0/1, 1/1 and, for two well-supported alternate
bases, 1/2. The error rate and minimum allele fraction are platform-specific:
Illumina is the tightest, HiFi permits lower base qualities, and ONT uses a
higher SNP and indel error model. Indels are genotyped from the normalized
allele support divided by anchor-base depth; sites with two high-support indel
alleles are emitted as `1/2`, otherwise the allele fraction separates `0/1`
from `1/1`.

Filters are deliberately conservative and local: the emitted VCF contains only
`PASS` records, but low-support alleles, very high pileup depths, strand-only
alleles and ONT low-fraction indels are not emitted. ONT CIGAR indels pass
through a two-observation position prefilter before their full REF/ALT strings
are inserted into the candidate hash, which avoids retaining millions of
singleton nanopore error alleles on the whole chromosome. The session had no
GPU allocated, so no work runs on a GPU.

## Commands run

```bash
pwd
ls -la
ls -la ..
find ../dev/mini -maxdepth 1 -type f -printf '%f %s\n' | sort
sed -n '1,240p' ../TASK.md
sed -n '1,260p' ../score.py
sed -n '260,520p' ../score.py
rg --files .. | sort | sed -n '1,160p'
head -5 ../dev/mini/ref.fa.fai
cat ../dev/mini/confident.bed
python3 - <<'PY'
import gzip
from pathlib import Path
with gzip.open(Path('../dev/mini/truth.vcf.gz'), 'rt') as f:
    for i,line in enumerate(f):
        print(line.rstrip())
        if i > 30:
            break
PY
chmod +x variantcaller/run.sh variantcaller/build.sh variantcaller/bam_stream.py
variantcaller/build.sh
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev-mini.vcf 8
python3 - <<'PY'
from pathlib import Path
import importlib.util
spec = importlib.util.spec_from_file_location('score', '../score.py')
score = importlib.util.module_from_spec(spec)
spec.loader.exec_module(score)
ref = score.read_contig(Path('../dev/mini/ref.fa'), 'chr20')
score.validate_vcf(Path('dev-mini.vcf'), ref)
print('valid')
PY
awk '!/^#/ {n++; if(length($4)==1 && $5 !~ /,/ && length($5)==1) s++; else i++} END {print "calls", n, "snp", s+0, "indel", i+0}' dev-mini.vcf
python3 eval_dev.py ../dev/mini/truth.vcf.gz dev-mini.vcf ../dev/mini/confident.bed
python3 -m py_compile variantcaller/bam_stream.py eval_dev.py
ldd variantcaller/keshet
find variantcaller -maxdepth 1 -type f -printf '%m %f %s\n' | sort
rg -n "indel_prefilter|passes_indel_prefilter" variantcaller/keshet.cpp
unlink variantcaller/__pycache__/bam_stream.cpython-312.pyc
rmdir variantcaller/__pycache__
tmp=$(mktemp -d -p . fresh-vc.XXXXXX)
printf '%s\n' "$tmp" > fresh-check-dir.txt
cp variantcaller/run.sh variantcaller/build.sh variantcaller/bam_stream.py variantcaller/keshet.cpp variantcaller/tool.json variantcaller/NOTES.md "$tmp"/
"$tmp/build.sh"
"$tmp/run.sh" ../dev/mini/reads.bam ../dev/mini/ref.fa fresh-check.vcf 8
python3 - <<'PY'
from pathlib import Path
import importlib.util
spec = importlib.util.spec_from_file_location('score', '../score.py')
score = importlib.util.module_from_spec(spec)
spec.loader.exec_module(score)
score.validate_vcf(Path('fresh-check.vcf'), score.read_contig(Path('../dev/mini/ref.fa'), 'chr20'))
print('fresh valid')
PY
cmp -s dev-mini.vcf fresh-check.vcf; echo cmp=$?
```
