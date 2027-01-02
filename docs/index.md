---
layout: default
title: Home
nav_order: 1
description: "GW: A fast genome browser for genomic sequencing data — version 2"
---

# GW version 2
{: .fs-9 }

A fast browser for genomic sequencing data
{: .fs-6 .fw-300 }

[Open GW]({{ site.baseurl }}/app/){: .btn .btn-primary .fs-5 .mb-4 .mb-md-0 .mr-2 }
[GW demo]({{ site.baseurl }}/app/demo.html){: .btn .fs-5 .mb-4 .mb-md-0 .mr-2 }
[Install local GW]({{ site.baseurl }}/install.html){: .btn .fs-5 .mb-4 .mb-md-0 }

![GW showing a deletion, with the variant list and a Circos plot on the right]({{ site.baseurl }}/assets/images/v2/main_window.png)

**Open GW** starts GW in this browser with nothing loaded, and **GW demo** starts it with example data. Your files are read on your
own computer and are not uploaded. For large files, [install GW]({{ site.baseurl }}/install.html).

New to GW? Start with the [Quickstart]({{ site.baseurl }}/quickstart.html).

## What you can do

- **Look at alignments** quickly, from single bases to whole chromosomes, [with the reads sorted, filtered and linked]({{ site.baseurl }}/guide/alignments.html)
- **Review variants** one at a time or as image tiles, and [save your labels]({{ site.baseurl }}/guide/labelling.html)
- **See a whole variant file at once** in a [Circos plot]({{ site.baseurl }}/guide/circos.html)
- **Compare a sample with the human pangenome**, [haplotype by haplotype]({{ site.baseurl }}/guide/pangenome.html)
- **Share your data with a link** that [opens in a web browser]({{ site.baseurl }}/guide/sharing.html)
- **Add public tracks** such as genes, ClinVar and repeats [from UCSC]({{ site.baseurl }}/guide/remote.html#browsing-tracks)
- **Make images** [from the command line]({{ site.baseurl }}/guide/images.html#from-the-command-line), without a window

## Install

```shell
conda install -c bioconda -c conda-forge gw     # conda
brew install kcleal/homebrew-gw/gw              # Homebrew
```

Or download GW for macOS, Linux or Windows: see [Install]({{ site.baseurl }}/install.html).
