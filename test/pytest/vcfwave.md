% VCFWAVE(1) vcfwave (vcflib) | vcfwave (VCF transformation)
% Erik Garrison, Pjotr Prins and other vcflib contributors

# NAME

vcfwave - reduces complex alleles by pairwise alignment with BiWFA

# SYNOPSIS

**vcfwave**

# DESCRIPTION

**vcfwave** reduces complex alleles into simpler primitive representation using pairwise
alignment with BiWFA.

Often variant callers are not perfect. **vcfwave** with its companion tool **vcfcreatemulti** can take an existing VCF file that contains multiple complex overlapping and even nested alleles and, like Humpty Dumpty, can take them apart and put them together again in a more sane VCF output.
Thereby getting rid of false positives and often greatly simplifying the output.
We created these tools for the output from long-read pangenome genotypers - with 10K base pair realignments - and is used in the Human Pangenome Reference Consortium analyses (HPRC).

**vcfwave** realigns reference and alternate alleles with the recently introduced super fast bi-wavefront aligner (WFA).
**vcfwave** parses out the original `primitive' alleles into multiple VCF records and **vcfcreatemulti** puts them together again.
These tools can handle insertions, deletions, inversions and nested sequences.
In both tools information is tracked on original positions and genotypes are handled.
New records have IDs that reference the source record ID.
Deletion alleles will result in haploid (missing allele) genotypes overlapping the deleted region.

A typical workflow will call **vcfwave** to realign all ALT alleles against the reference and spit out simplified VCF records.
Next use a tool such as `bcftools norm -m-` to normalise the VCF records and split out multiple ALT alleles into separate VCF records.
Finally use **vcfcreatemulti** to create multi-allele VCF records again.

PERFORMANCE:

Unlike traditional aligners that run in quadratic time, the recently introduced wavefront aligner WFA runs in time O(ns+s^2), proportional to the sequence length n and the alignment score s, using O(s^2) memory (or O(s) using the ultralow/BiWFA mode). Therefore WFA does not choke on longer alignments.

Speed-wise vcfwave can still be faster. See also the [performance docs](../test/doc/performance.md) for some metrics and discussion.

READING:

See also the *humpty dumpty* companion tool [vcfcreatemulti](./vcfcreatemulti.md).

## Options

-h, --help

: shows help message and exits.

See more below.

# EXIT VALUES

**0**
: Success

**not 0**
: Failure

# EXAMPLES


<!--

    >>> from rtest import run_stdout, head, cat, sh

-->

Current command line options:

```

>>> head("vcfwave -h",28)
>
usage: vcfwave [options] [file]
>
Realign reference and alternate alleles with WFA, parsing out the
'primitive' alleles into multiple VCF records. New records have IDs that
reference the source record ID.  Genotypes/samples are handled
correctly. Deletions generate haploid/missing genotypes at overlapping
sites.
>
options:
    -p, --wf-params PARAMS  use the given BiWFA params (default: 0,19,39,3,81,1)
                            format=match,mismatch,gap1-open,gap1-ext,gap2-open,gap2-ext
    -f, --tag-parsed FLAG   Annotate decomposed records with the source record position
                            (default: ORIGIN).
    -L, --max-length LEN    Do not manipulate records in which either the ALT or
                            REF is longer than LEN (default: unlimited).
    -K, --inv-kmer K        Length of k-mer to use for inversion detection sketching (default: 17).
    -I, --inv-min LEN       Minimum allele length to consider for inverted alignment (default: 64).
    -t, --threads N         Decompose up to N records in parallel (default 1); output order
                            is preserved. Peak memory grows ~0.7GB per concurrent big site.
    -w, --wfa-threads M     Legacy: M cores inside each WFA alignment, one record at a time
                            (default 1). Mutually exclusive with -t.
    --quiet                 Do not display progress bar.
    -d, --debug             Debug mode.
>
Note the -k,--keep-info switch is no longer in use and ignored.
>
Type: transformation


```

vcfwave picks complex regions and simplifies nested alignments. For example:

```python

>>> sh("grep 10158243 ../samples/10158243.vcf")
grch38#chr4	10158243	>3655>3662	ACCCCCACCCCCACC	ACC,AC,ACCCCCACCCCCAC,ACCCCCACC,ACA	60	.	AC=64,3,2,3,1;AF=0.719101,0.0337079,0.0224719,0.0337079,0.011236;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3660>3662,>3655>3660>3662,>3655>3656>3657>3658>3660>3662,>3655>3656>3657>3660>3662,>3655>3656>3661>3662;NS=45;LV=0	GT	0|0	1|1	1|1	1|0	5|1	0|4	0|1	0|1	1|1	1|1	1|1	1|1	1|1	1|1	1|1	4|3	1|1	1|1	1|1	1|0	1|0	1|0	1|0	1|1	1|1	1|4	1|1	1|1	3|0	1|0	1|1	0|1	1|1	1|1	2|1	1|2	1|1	1|1	0|1	1|1	1|1	1|0	1|2	1|1	0

```

This aligns and adjusts the genotypes accordingly splitting into multiple records, one for each unique allele found in the alignments:

```python

>>> sh("vcfwave -L 1000 ../samples/10158243.vcf|grep -v ^\#")
grch38#chr4	10158244	>3655>3662_1	CCCCCACCCCCAC	C	60	.	AC=1;AF=0.011236;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3661>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=12;TYPE=del	GT	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0
grch38#chr4	10158244	>3655>3662_2	CCCCCACCCCCACC	C	60	.	AC=3;AF=0.033708;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=13;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0
grch38#chr4	10158245	>3655>3662_3	CCCCACCCCCACC	C	60	.	AC=64;AF=0.719101;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=12;TYPE=del	GT	0|0	1|1	1|1	1|0	0|1	0|0	0|1	0|1	1|1	1|1	1|1	1|1	1|1	1|1	1|1	0|0	1|1	1|1	1|1	1|0	1|0	1|0	1|0	1|1	1|1	1|0	1|1	1|1	0|0	1|0	1|1	0|1	1|1	1|1	0|1	1|0	1|1	1|1	0|1	1|1	1|1	1|0	1|0	1|1	0
grch38#chr4	10158251	>3655>3662_4	CCCCACC	C	60	.	AC=3;AF=0.033708;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=6;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0
grch38#chr4	10158256	>3655>3662_5	CC	C	60	.	AC=2;AF=0.022472;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3658>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=1;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0
grch38#chr4	10158257	>3655>3662_6	C	A	60	.	AC=1;AF=0.011236;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3661>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=1;TYPE=snp	GT	0|0	.|.	.|.	.|0	1|.	0|.	0|.	0|.	.|.	.|.	.|.	.|.	.|.	.|.	.|.	.|.	.|.	.|.	.|.	.|0	.|0	.|0	.|0	.|.	.|.	.|.	.|.	.|.	.|0	.|0	.|.	0|.	.|.	.|.	.|.	.|.	.|.	.|.	0|.	.|.	.|.	.|0	.|.	.|.	0


```

A haplotype whose deletion covers a SNP or MNP has a missing genotype (`.`) in that record, because the record does not apply to it.  Only that haplotype is set missing: the last record is the C>A of the `ACA` allele, carried by the first haplotype of the fifth sample, whose second haplotype carries the deletion `_3`.

## Source code

[vcfwave.cpp](../../src/vcfwave.cpp)

## Regression tests

The bidirectional wavefront (BiWFA) version has no problem with longer sequences (10_000bps is almost instant):

```python
# ./vcfwave -L 10000 ../samples/grch38#chr8_36353854-36453166.vcf > ../test/data/regression/vcfwave_4.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/grch38#chr8_36353854-36453166.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_4.vcf">vcfwave_4.vcf</a>

# ./vcfwave -L 10000 ../samples/grch38#chr4_10083863-10181258.vcf > ../test/data/regression/vcfwave_5.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/grch38#chr4_10083863-10181258.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_5.vcf">vcfwave_5.vcf</a>

# ./vcfwave -L 10000 ../samples/test_variant_drop.vcf > ../test/data/regression/vcfwave_6.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/test_variant_drop.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_6.vcf">vcfwave_6.vcf</a>

```

## Indels next to a mismatch

An indel is given an anchor base from the allele next to it.  When that allele is a mismatch, the indel takes the mismatched base, and the mismatch is not reported again on its own.  Both haplotypes below change the first G and insert a repeat after it.  vcfwave used to also report the mismatch as a separate SNP: a second G>A for the first one, and a G>C that is not in the second one, where WFA had aligned the mismatch at the far end of the insertion:

```python
>>> sh("printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\nchr1\\t10\\tsnp_ins\\tGTTGCAGTACGATCGATGCATG\\tAGAGAGAGAGAGATTGCAGTACGATCGATGCATG\\t60\\tPASS\\t.\\tGT\\t0|1\\nchr1\\t10\\tsnp_ins2\\tGTTGCAGTACGATCGATGCATG\\tAACACACACACACTTGCAGTACGATCGATGCATG\\t60\\tPASS\\t.\\tGT\\t1|0\\n' | vcfwave | grep -v '^#' | cut -f1-5,10 | tr '\\t' ' '")
chr1 10 snp_ins_1 G AGAGAGAGAGAGA 0|1
chr1 10 snp_ins2_1 G AACACACACACAC 1|0

```

## Calls next to a deletion

The deletion's anchor base is not deleted, so calls there are kept. Here `site1_2` deletes 109-113 on the second haplotype of each sample: the SNV on its anchor base at 108 keeps every call, and the SNV at 110 loses only the deleted haplotypes:

```python

>>> sh("vcfwave ../samples/vcfwave-deletion-overlap.vcf 2>/dev/null | grep -v '^##' | cut -f 2-5,10-")
POS     ID      REF     ALT     S1      S2      S3
108     site1_1 C       A       0|0     0|0     1|0
108     site1_2 CGTAGC  C       0|1     0|1     0|1
110     site1_3 T       A       1|.     0|.     0|.

```

## A deletion next to a mismatch

A deletion can take a mismatched base as its anchor. The mismatch is then part of the deletion record and is not reported as a separate SNV, which would apply it twice to the same haplotype. This record has a single ALT:

```python

>>> sh("vcfwave ../samples/vcfwave-deletion-mismatch.vcf 2>/dev/null | grep -v '^#' | awk '{print $2, $3, length($4), $5, $10, $11}'")
102 site1_1 1000 G 0|1 1|0

```

## Inversions

We can also handle inversions.
This test case includes one that was introduced by building a variation graph with an inversion and then decomposing it into a VCF with `vg deconstruct` and finally "popping" the inversion variant with [`vcfbub`](https://github.com/pangenome/vcfbub).

From

```
a       281     >1>9    AGCCGGGGCAGAAAGTTCTTCCTTGAATGTGGTCATCTGCATTTCAGCTCAGGAATCCTGCAAAAGACAG  CTGTCTTTTGCAGGATTCCTGTGCTGAAATGCAGATGACCGCATTCAAGGAAGAACTATCTGCCCCGGCT     60      .       AC=1;AF=1;AN=1;AT=>1>2>3>4>5>6>7>8>9,>1<8>10<6>11<4>12<2>9;NS=1;LV=0       GT      1

```

To

```python
>>> sh("vcfwave ../samples/inversion.vcf|grep INV")
##INFO=<ID=INV,Number=0,Type=Flag,Description="Inversion detected">
a	281	>1>9	AGCCGGGGCAGAAAGTTCTTCCTTGAATGTGGTCATCTGCATTTCAGCTCAGGAATCCTGCAAAAGACAG	CTGTCTTTTGCAGGATTCCTGTGCTGAAATGCAGATGACCGCATTCAAGGAAGAACTATCTGCCCCGGCT	60	.	AC=1;AF=1.000000;AN=1;AT=>1>2>3>4>5>6>7>8>9,>1<8>10<6>11<4>12<2>9;NS=1;LV=0;LEN=70;INV=YES;TYPE=mnp	GT	1

```

Note the `INV=YES' info.

# VALIDATING GENERATED OUTPUT

The VCF output of every regression run above is validated with
[vcfvalidate](./vcfvalidate.md):

```

>>> sh("for f in ../test/tmp/vcfwave_*.vcf; do vcfvalidate -q $f || echo FAILED $f; done; echo ALL_VALID")
ALL_VALID

```

# LICENSE

Copyright 2022-2025 (C) Erik Garrison, Pjotr Prins and vcflib contributors. MIT licensed.
