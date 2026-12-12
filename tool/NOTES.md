# StrandQuarry 0.1.0

## Algorithm

### Candidate generation

StrandQuarry reads the first BAM read-group line carrying a `PL` field. `PACBIO` selects the HiFi model, `ONT` selects the nanopore model, and `ILLUMINA` or a missing platform selects the short-read model. It streams coordinate-sorted alignments into overlapping chr20 windows of 32,768 positions. Reads crossing window boundaries are shared with the workers that need them. The window owning a VCF anchor emits the call.

The pileup accumulates allele support by strand with mapping- and base-quality weights. Unmapped, secondary, supplementary, QC-failed and duplicate-flagged alignments, MAPQ-zero reads, and bases near aligned ends are excluded from the evidence. Gap candidates come from CIGAR insertions and deletions up to 64 bp. The caller shifts equivalent gaps left through repeats, rotating inserted bases as needed. It merges nearby candidates for local analysis and allows a single well-mapped multi-base gap to seed a region at low Illumina depth. Emission still requires support from multiple templates.

### SNP genotype model

The caller revisits candidate SNPs to count overlapping Illumina mates as one template and downweight low-quality observations near soft clips. It compares beta-binomial likelihoods for zero, one and two alternate copies using effective read counts. The model uses platform-specific error rates, depth-dependent concentration for Illumina and HiFi, and penalties for strand imbalance and weak mapping evidence. At sites with two strong alternate bases, it also evaluates an alternate–alternate genotype.

### Indel and repeat genotype model

The caller collects read sequences between reference flanks around the local candidate region. It proposes haplotypes from recurring read sequences and normalized CIGAR events. For long reads it also proposes haplotypes combining strong nearby substitutions with gaps. Sparse Illumina regions can use fragments anchored on one side. Partial fragments in longer regions must cross the candidate region to contribute.

The caller compares read fragments with each candidate haplotype using bit-parallel edit distance, switching to a dynamic-programming row for long sequences. It uses global distance for fragments with two anchors and a free distal end for one-anchor fragments. Edit distances become relative likelihoods with platform-specific error costs and limits on the evidence contributed by individual fragments. The ONT model provides separate expansion and contraction probabilities for homopolymer length errors and scores differences in the flanks independently. The diploid model compares each plausible pair of haplotypes using the weighted probability of observing each fragment from either chromosome. Strong nearby heterozygous SNPs can assign long-read fragments to local haplotypes and inform the pair score.

Affine-gap alignment of the selected haplotypes back to the reference produces the SNVs and gaps for output. Overlapping edits from the two haplotypes are combined into a jointly padded VCF record. Regions that cannot be resolved with enough anchored fragments use normalized-gap support and a platform- and repeat-dependent count model. The VCF uses the supplied reference sequence for REF, with unphased diploid GT. QUAL expresses evidence against the homozygous-reference model on a phred scale. DP and AD summarize the reads or fragments used for a call, and AD can omit ambiguous fragments.

## Workflow

1. `build.sh` compiles `call.cpp` and its included `haplotype.hpp` as a C++17 shared library named `caller.so`. The build uses g++ and pthreads.
2. `run.sh` calls `stream.py` with `reads.bam`, `ref.fa`, the output VCF path and the CPU thread count. `stream.py` finds BGZF member boundaries, inflates members with Python's standard-library zlib and supplies the decompressed BAM bytes in order through a C ABI.
3. `call.cpp` parses the BAM header and records, including the extended `CG` CIGAR encoding. It loads and uppercases chr20 from the FASTA and uses the optional FAI for capacity reservation. Reading the BAM sequentially provides all alignments without BAI seeks. It builds the pileup, calls SNPs and sends candidate regions to `haplotype.hpp` for local inference.
4. `call.cpp` writes one sample column in coordinate-sorted VCF 4.2 text. The run shares the supplied CPU thread budget among BGZF inflation, window workers and the main thread. All stages run on CPU.
5. `tool.json` declares separate CPU DNA profiles for Illumina, HiFi and ONT. `subset_dev.py` and `check_dev.py` are development-only helpers. They create template subsamples or header-relabeled BAM copies, and validate or compare development VCFs.

## References

- SAM/BAM Format Specification Working Group, SAM/BAM v1.6. Used for the binary record, BGZF and extended-CIGAR layouts. [Specification](https://samtools.github.io/hts-specs/SAMv1.pdf)
- VCF Specification Working Group, VCF v4.2. Used for genotype, padding and allele encoding. [Specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf)
- G. Myers, 1999, *A Fast Bit-Vector Algorithm for Approximate String Matching Based on Dynamic Programming*. The bit-vector recurrence underlies the unit-cost edit distance. [Bibliographic record and DOI](https://dblp.dagstuhl.de/rec/journals/jacm/Myers99.html)
- O. Gotoh, 1982, *An Improved Algorithm for Matching Biological Sequences*. Affine-gap dynamic programming informs the haplotype-to-reference traceback. [PubMed](https://pubmed.ncbi.nlm.nih.gov/7166760/)
- C. Delahaye and J. Nicolas, 2021, *Sequencing DNA with Nanopores: Troubles and Biases*. The direction and length dependence of homopolymer errors informed the ONT model. Its numerical parameters are heuristics. [PLOS ONE](https://doi.org/10.1371/journal.pone.0257521)

## Development results

### Accuracy and runtime

The measurements use only the supplied 1 Mb Illumina development slice. The three roughly 10× runs retain 28.6% of templates by seeded read-name hash, keeping mates together. These subsamples contain about 66,400 eligible alignments each. They sample the same region and truth.

The proxy left-normalizes pure gaps and compares exact alleles and diploid allele dosage within the confident BED. It contains 1,356 SNP alleles and 250 indel alleles. It can miss equivalence between sets of neighboring edits. GNU `time` measured wall time and peak RSS from the entry point through finished VCF output. The full-depth 8-thread row shows the median wall time and largest RSS from three runs.

| Input | Threads | SNP precision / recall | SNP F1 | Indel precision / recall | Indel F1 | Wall time (s) | Peak RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Supplied slice | 8 | 0.9963 / 1.0000 | 0.9982 | 1.0000 / 0.9920 | 0.9960 | 0.50 | 143400 |
| Subsample a | 8 | 0.9787 / 0.9499 | 0.9641 | 0.9513 / 0.8600 | 0.9034 | 0.42 | 112112 |
| Subsample b | 8 | 0.9734 / 0.9432 | 0.9581 | 0.9455 / 0.8320 | 0.8851 | 0.41 | 111736 |
| Subsample c | 8 | 0.9743 / 0.9491 | 0.9615 | 0.9526 / 0.8040 | 0.8720 | 0.41 | 112364 |

The full-depth run matched 1,356 of 1,361 queried SNP alleles and 248 of 248 queried indel alleles. No shared allele had a dosage error. Its 1-thread run took 1.00 s and 96924 KiB. All four full-depth VCFs were byte-identical.

The initial pileup-only prototype took 0.65 s at eight threads and measured 0.9934 SNP F1 and 0.8430 indel F1. The local haplotype model corrected 30 previously incorrect indel genotypes at full depth. Read-name deduplication and per-observation SNP weighting improved accuracy on the three subsamples. Partial-fragment evidence and more permissive sparse gap discovery raised indel F1 on two subsamples and lowered it slightly on the third in the final configuration.

The supplied integrity validator passed every final VCF and the three platform dispatch smoke tests. The `PACBIO` and `ONT` smoke inputs are Illumina BAMs with only the read-group platform field changed. Removing `PL` produced the same VCF as the original metadata. Real HiFi and ONT accuracy and resource use, whole-chromosome scaling, and comparison with the reference callers are unmeasured because only the Illumina development slice and the integrity module were available. Official hap.py/vcfeval F1 is unmeasured because that engine was absent.

### Commands

The early timing used `/usr/bin/time -f 'seconds=%e max_rss_KiB=%M' variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa baseline.vcf 8` with the pileup-only source. The final source was tested from a fresh build with these commands in the writable working directory.

```bash
python3 variantcaller/subset_dev.py ../dev/mini/reads.bam dev10-a.bam 0.286 4
python3 variantcaller/subset_dev.py ../dev/mini/reads.bam dev10-b.bam 0.286 770126
python3 variantcaller/subset_dev.py ../dev/mini/reads.bam dev10-c.bam 0.286 98153271

preflight=$(mktemp -d "$PWD/preflight.XXXXXX")
cp variantcaller/{build.sh,run.sh,stream.py,call.cpp,haplotype.hpp,tool.json} "$preflight/"
"$preflight/build.sh"
for trial in 1 2 3; do
    /usr/bin/time -f '%e %M' -o "final8-${trial}.time" "$preflight/run.sh" ../dev/mini/reads.bam ../dev/mini/ref.fa "final8-${trial}.vcf" 8
done
/usr/bin/time -f '%e %M' -o final1.time "$preflight/run.sh" ../dev/mini/reads.bam ../dev/mini/ref.fa final1.vcf 1
cmp final8-1.vcf final8-2.vcf
cmp final8-1.vcf final8-3.vcf
cmp final8-1.vcf final1.vcf
python3 variantcaller/check_dev.py ../dev/mini ../score.py final8-1.vcf --errors final8.errors

for tag in a b c; do
    /usr/bin/time -f '%e %M' -o "final10-$tag.time" "$preflight/run.sh" "dev10-$tag.bam" ../dev/mini/ref.fa "final10-$tag.vcf" 8
    python3 variantcaller/check_dev.py ../dev/mini ../score.py "final10-$tag.vcf" --errors "final10-$tag.errors"
done
for platform in PACBIO ONT -; do
    python3 variantcaller/subset_dev.py ../dev/mini/reads.bam "dispatch-$platform.bam" 1 0 "$platform"
    "$preflight/run.sh" "dispatch-$platform.bam" ../dev/mini/ref.fa "dispatch-$platform.vcf" 8
    python3 variantcaller/check_dev.py ../dev/mini ../score.py "dispatch-$platform.vcf" --validate-only
done
cmp final8-1.vcf dispatch--.vcf
```

## Limits

StrandQuarry assumes one coordinate-sorted, single-platform diploid DNA library aligned to GRCh38 chr20. The scope is SNVs and short indels in primary alignments. Structural variation, joint calling, mixed libraries and chromosome-wide phasing are outside that scope. Dense candidate regions and haplotype enumeration are bounded, so repeats longer than the reads, draws with very few informative templates, and complex rearrangements can produce missed calls or incorrect dosages. Filtering split alignments reduces usable coverage at some breakpoints. Quality scores are model scores, and the long-read error parameters remain heuristics pending data from those platforms.
