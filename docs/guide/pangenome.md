---
title: Pangenome
layout: default
parent: User guide
nav_order: 7
description: Compare a sample's haplotypes with the human pangenome
---

# Pangenome
{: .no_toc }

The Pangenome window compares the two haplotypes in your reads with the assemblies of the human pangenome. It shows
which variants are common, which are rare, and which have not been seen before.

![HLA-B in HG002, with a row for each haplotype under the reads]({{ site.baseurl }}/assets/images/v2/pangenome.png)

*HG002 at HLA-B. Haplotype 2 has a 1.8 kb deletion that is also in the pangenome. Variants drawn below the line, in
orange, are not.*

## Open it

1. Open a BAM or CRAM on **hg38** or **T2T-CHM13**. Long and short reads both work.
2. Go to a region. Up to about 50 kb shows the most detail, and 2 Mb is the limit.
3. Tick **Pangenome** in the display options (the second button at the top left), or type `pangenome`.

GW streams the published pangenome from the [HPRC](https://humanpangenome.org), so you need an internet connection, but
nothing to download. It also works in the [web version]({{ site.baseurl }}/app/).

## Read the rows

Each row is one haplotype of your sample. GW uses the `HP` tags of the reads, or works the haplotypes out from the reads
and the pangenome if there are none.

| You see | It means |
| --- | --- |
| A name, such as `HG00733#1`, and a percentage | The assembly most like this haplotype, and how many of their variants are the same |
| A thin bar above the line | An SNV. Taller means more of the pangenome has it |
| An arc | A deletion, with its length |
| Blue | Rare: in under 5% of the pangenome |
| Orange, below the line | Not in the pangenome |

**Click a variant** to see its reads and the assemblies that have it. Double-click to zoom to it. The `?` button in the
title bar explains the other symbols.

A variant "not in the pangenome" can also be a sequencing or alignment error, so look at its reads first.

## Options

The button with three lines shows the options. **Compare with** compares your haplotypes with one assembly that you choose.
**Graph** draws the paths the assemblies take through the region, and can count your reads on each path.

While the window is open, clicking an insertion in a read, or a variant on a VCF track, also tells you how many assemblies
have it.

## Another pangenome

Use any VCF with genotypes, such as one from `vg deconstruct` or a phased panel. Compress it with `bgzip` and index it with
`tabix -p vcf`:

```shell
pangenome graph.vcf.gz       # use this file or web address
pangenome default            # back to the HPRC
```

See [the command]({{ site.baseurl }}/guide/commands.html#pangenome) for the rest.
