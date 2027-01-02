---
title: Circos plot
layout: default
parent: User guide
nav_order: 6
description: See every variant of a file around a circle of the genome
---

# Circos plot
{: .no_toc }

See a whole variant file at once: the genome as a circle, with every variant in its place.

![The Circos plot of a variant file]({{ site.baseurl }}/assets/images/v2/circos.png){: width="576" }

Open a variant file, then click the ring icon in the **Variant List** header, or type `circos`. The plot opens docked
below the Variants panel. Press `D` in its title bar to float it, and make it as large as you like.

## Using the plot

| To | Do this |
|----|---------|
| See a variant's ID, type, position and length | Point at it |
| Open a variant in the alignment view | Click it |
| Zoom | Click the magnifiers, or scroll over the plot |
| Zoom to the region you are looking at | Click the target button. It is greyed out when that region is not in the plot |
| Move around | Drag the plot |
| See the whole circle again | **Reset view** |
| Choose the chromosomes | **Chromosomes** |
| Show read depth | Tick **Coverage** |
| Show only the regions with variants | Tick **Clusters** |

The variant you have open is marked with a dot, or a circle at each end of its arc. The plot follows the filters of the
Variants panel, and the count at the top right says how many variants are drawn.

## What it shows

From the outside in:

- **Chromosomes,** with bands when an [ideogram]({{ site.baseurl }}/guide/tracks.html#ideograms) is loaded
- **Coverage,** if ticked. GW samples the open alignment files, so it is quick even for a whole genome, and adds detail as
  you zoom in
- **Three rings of blocks:** insertions, small indels and SNVs
- **Arcs** for structural variants with two ends: deletions, duplications, inversions and translocations

The legend gives the colour and number of each kind.

## Clusters

Tick **Clusters** to cut the chromosomes down to the parts that have variants, so hotspots fill the ring.

![Chromosomes 8 and 17 cut down to their clusters of variants]({{ site.baseurl }}/assets/images/v2/circos_clusters.png){: width="576" }

Variants closer together than the cluster size (1000 kb unless you change it) are kept as one piece. A `//` marks each
place where a chromosome was cut. Positions on the ticks are still the real ones.

## Large files

GW reads the file a little at a time and stays responsive. Before drawing more than 100,000 variants it asks whether to go
on. Use [`--vcf-filter`]({{ site.baseurl }}/guide/labelling.html#choosing-which-variants-to-review) to draw fewer.

## Commands

```shell
circos                    # open or close it
circos chroms chr1,chr2   # or main, all, autosomes, variants
circos clusters 500kb
circos coverage on
```

They work at the start too: `gw hg38 -v svs.vcf -c "circos chroms chr1,chr2"`.
