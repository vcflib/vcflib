% WCFST(1) wcFst (vcflib) | wcFst (VCF statistics)
% Zev Kronenberg and vcflib contributors

# NAME

**wcFst**

# SYNOPSIS

**wcFst** --target 0,1,2 --background 3,4,5 --file my.vcf --type GT

# DESCRIPTION

Weir & Cockerham's Fst for two populations (Evolution 38(6), 1984, equations 1 to 4)

# EXIT VALUES

**0**
: Success

**not 0**
: Failure

# EXAMPLES

<!--

    >>> from rtest import run_stdout, head, cat, sh

-->

The average allele frequency and heterozygosity are weighted by the number of
genotyped samples in each population. Here the target has 6 samples and the
background 9, with one target genotype missing at position 400. The last column
matches vcftools --weir-fst-pop for the same samples:

```python

>>> sh("wcFst -t 0,1,2,3,4,5 -b 6,7,8,9,10,11,12,13,14 -y GT -f data/inputs/wcfst-unequal-samples.vcf 2>/dev/null")
chr1    100     0.583333        0.111111        0.372975
chr1    200     0.25    0.388889        -0.0170184
chr1    300     1       0       1
chr1    400     0.5     0.0555556       0.404509

```

## Source code

[wcFst.cpp](https://github.com/vcflib/vcflib/blob/master/src/wcFst.cpp)

# LICENSE

Copyright 2020-2026 (C) Erik Garrison, Pjotr Prins and vcflib contributors. MIT licensed.
