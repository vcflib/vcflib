% -*- coding: utf-8 -*-

# Variant parser

Every vcflib tool reads records with `VariantCallFile::getNextVariant`, so a
field lost here is lost by every tool. `vcfcat` reads and writes records
without changing them.

<!--

    >>> from rtest import run_stdout, head, cat, sh
    >>> import os
    >>> os.makedirs("tmp", exist_ok=True)
    >>> with open("tmp/none.vcf", "w") as f:
    ...     _ = f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n")

-->

An INFO value can contain `=`, as in the HGVS name of a synonymous change or
base64 padding. The entry is split at its first `=`:

```python
>>> sh("vcfcat data/inputs/variant-parser.vcf tmp/none.vcf | grep -v '^#' | cut -f 3,8")
equals  AC=1;HGVS=p.(Leu54=);F;B64=YWJj=
plain   AC=1;E=;F
emptyqual       AC=1

```

An empty QUAL is read as 0, as `.` is, and not as the QUAL of the record
before it (40 here):

```python
>>> sh("vcfcat data/inputs/variant-parser.vcf tmp/none.vcf | grep -v '^#' | cut -f 3,6")
equals  50
plain   40
emptyqual       0

```

A bgzipped, indexed file with a header and no records is done after the first
read, so tools that loop until `done()`, such as vcfaddinfo, stop:

```python
>>> sh("timeout 20 vcfaddinfo data/inputs/variant-parser.vcf data/inputs/header-only.vcf.gz | grep -vc '^#'; echo exit ${PIPESTATUS[0]}")
3
exit 0

```

## Source code

[Variant.cpp](../../src/Variant.cpp)
