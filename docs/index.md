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

![GW main window with the Variants panel]({{ site.baseurl }}/assets/images/v2/main_window.png)


GW v2 can run within the browser (your data stays in the browser) ☝️
**Open GW** button starts an empty browser; **GW demo** loads a small bundled example BAM. Open your own
data from the main menu or by drag-and-drop — remote references stream over HTTP range reads.


For large files, [install GW locally]({{ site.baseurl }}/install.html). New to GW? Start with the
[Quickstart]({{ site.baseurl }}/quickstart.html).


{: .note }
**GW v2 is released.** Download it for macOS (Apple silicon), Linux (.deb) or Windows from the
[Releases page](https://github.com/kcleal/gw/releases/latest), install it with conda
(`conda install -c bioconda -c conda-forge gw`) or Homebrew (`brew install kcleal/homebrew-gw/gw`),
or [build it from source]({{ site.baseurl }}/install.html).
