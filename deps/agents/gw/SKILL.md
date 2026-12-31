---
name: gw
description: Look at genome sequencing data (BAM/CRAM reads, VCF/BED/GFF/bigWig tracks, coverage, structural variants, base modifications) with the GW genome browser, as PNG images from the command line or live in a web browser. Use when asked to view, check, screenshot or compare genomic regions, variants or reads.
---

# GW genome browser

GW draws reads. Use it to see patterns: mismatches, soft-clips, discordant pairs, coverage changes, methylation.
Use `samtools` and `bcftools` for counts, genotypes, sequences and exact positions. Never count from pixels.

Full guide: https://kcleal.github.io/gw/guide/agents.html

## Before you start

Images and read data you view are sent to your provider. If the data may be from patients and the user has not
said this is fine, ask first. Do not upload data anywhere, or share it beyond this computer, unless asked.

## Choose a route

- One or a few known places: **images** (below). This is the default.
- Exploring, or many changes to one view, and you have a browser tool: **browser**.

## Images

```bash
gw ref.fa -b a.bam -r chr1:19500-19700 -n -d 700x450 --ylim 60 --theme igv -f /tmp/gw.png
```

- Always give the reference (a FASTA with `.fai`, or a name such as `hg38` from the user's GW settings), `-n`, `-d` and `-f`.
- Always give `--theme igv` and `--ylim` too, or the user's own settings apply. The colours named here are those of `igv`.
- Keep images small: 600x400 to 1000x600. Use `--font-size 10` below 700 wide. PNG only.
- Repeat `-b` for rows of files, `-r` for regions side by side, `--track` for genes, `-c` for commands.
- `-v calls.vcf --outdir DIR` in place of `-r` and `-f` draws one image for each variant.
- Files can be http(s) addresses with an index beside them. Do not download them first.
- Write images to a temporary folder, not the user's project.

Check the result: a non-zero exit code means a file or a `-c` command failed, even if an image was
written. An unknown chromosome gives an **empty image with exit code 0** and a warning on stderr.
A missing index is an error: `--build-index` makes it beside the file, so ask the user first.
`count`, `sam` and `tags` print nothing with `-n`. `gw ref.fa -r chr1:1-100 -n -c 'help sort' -f /tmp/x.png` prints a manual.

## Browser

```bash
gw ref.fa -b a.bam -r chr1:19000-23000 --serve-local     # run in the background; prints a link; stop it when finished
```

Open the link. For files on the web:
`https://kcleal.github.io/gw/app/?genome=hg38&bam=URL&name=Tumour&region=chr1:10000-12000`

The page is a canvas, so do not look for buttons. Run JavaScript in the page:

```js
await gw.ready                               // {ok, output, error, state} once the files are open
await gw.run('theme igv')
await gw.run('chr1:19500-19700')             // go to a place
await gw.run('filter mapq >= 20')            // any GW command
gw.commands()                                // all commands; gw.run('help NAME') gives a manual
gw.state()                                   // regions, alignments, tracks, theme
```

`gw.run` never throws: check `ok`, then read `output` or `error`. It answers when the result is drawn, so take the
screenshot straight after. `gw.run('count')` counts the reads in view.

## Commands to know

| Command | Effect |
|---|---|
| `chr1:100-200`, `add chr2:100-200` | go to a place, add one beside it |
| `sort 19599`, `sort strand`, `sort hap` | group reads by the base there, strand or haplotype. Do this last |
| `sort tag RG` | group reads by read group, or by the value of any other tag |
| `TP53` | go to a gene (hg38, hg19 and T2T-CHM13; no track needed) |
| `track-scale all shared` | the same scale for all signal tracks, so heights can be compared |
| `export-bundle view.gw.zip` | save the view and its data as one file, to open with `gw view.gw.zip`. Only when asked: it holds their data |
| `next-unlabelled` | with a VCF open, the next variant that has no label |
| `filter mapq >= 20`, `filter ~dup`, `filter pattern == del` | show only matching reads. `refresh` removes filters |
| `link sv` | join split reads and discordant pairs |
| `find READNAME` | outline one read and its mate |
| `ylim 60` | depth of reads drawn |
| `mods on` | base modifications (`--mods` on the command line) |
| `help key` | what the colours and shapes mean |

## Recipes

- **SNV**: 200 bp around it, `-c 'sort POS'`. Check both strands, read ends, faint reads (mapping quality 0). Count with
  `samtools mpileup -f ref.fa -r chr1:POS-POS a.bam`.
- **Deletion**: include both ends plus 500 bp, `-c 'link sv'`. Expect lower coverage, red pairs, lined-up soft-clips.
- **Translocation**: two `-r`, one for each breakpoint, `-c 'link sv'`. Expect reads coloured by the mate's chromosome.
- **Two samples**: `-b tumour.bam -b normal.bam` with the same `--ylim`. Each row's coverage has its own scale.
- **Methylation**: `--mods`, 200 to 2000 bp. 5mC is in the top third of the read, 5hmC in the bottom third.

## Reporting

Say what the picture shows, give counts from `samtools`, and state what is uncertain. A picture is not proof that
a variant is real, and GW does not call genotypes. If an image is empty, find out why before you say there are no reads.
