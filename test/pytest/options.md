# Command line options

<!--

    >>> from rtest import sh

-->

Options whose short and long forms once disagreed about taking an argument.

`vcfinfosummarize -f` takes the name of a field

```python
>>> sh("vcfinfosummarize -f AC -i MEAN_AC data/inputs/options.vcf | grep -v '^#' | cut -f 8")
AC=2,4;DP=5;MEAN_AC=3
AC=1;DP=5;MEAN_AC=1

```

`vcfstreamsort --all` and `vcfrandomsample --pseudorandom-seed` do not take one, so
the file name after them is the input

```python
>>> sh("vcfstreamsort --all data/inputs/options.vcf | grep -v '^#' | cut -f 1-2")
chr1  10
chr1  30

>>> sh("vcfrandomsample -r 1 -p 7 --pseudorandom-seed data/inputs/options.vcf | grep -v '^#' | cut -f 1-2")
chr1  30
chr1  10

```

`vcfroc --complex` leaves the option after it alone

```python
>>> sh("vcfroc --complex -t data/inputs/options.vcf data/inputs/options.vcf 2>&1 | head -1")
a reference is required for the haplotype-based intersection used by vcfroc

```

`vcfremap --repeat-gap-extend` needs a number

```python
>>> sh("vcfremap --repeat-gap-extend 2>&1 | head -1")
vcfremap: option '--repeat-gap-extend' requires an argument

```
