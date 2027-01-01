---
title: AI agents
layout: default
parent: User guide
nav_order: 11
description: Let an AI agent look at sequencing data with GW, as images or in its web browser
---

# Using GW with AI agents
{: .no_toc }

An agent that can run commands, or has a web browser, can use GW to look at the evidence in your data and
describe it. There are two ways:

| | Images from the command line | GW in the agent's browser |
| --- | --- | --- |
| **Best for** | A known place, many places, scripts | Exploring: move, filter, look again |
| **Needs** | GW installed | A browser that can take screenshots and run JavaScript on the page |
| **The agent gets** | A PNG for each run | Screenshots, the text output of commands, and what is open |

Pictures show patterns. **For numbers, use `samtools` and `bcftools`**: an agent that counts reads
in a picture will get it wrong.

<details open markdown="block">
<summary>On this page</summary>
{: .text-delta }
- TOC
{:toc}
</details>

## Install the skill

[SKILL.md](https://github.com/kcleal/gw/blob/master/deps/agents/gw/SKILL.md) is a short version of this page
for the agent itself. For Claude Code, put it in your skills folder:

```shell
mkdir -p ~/.claude/skills/gw
curl -L -o ~/.claude/skills/gw/SKILL.md \
  https://raw.githubusercontent.com/kcleal/gw/master/deps/agents/gw/SKILL.md
```

For other agents, put the file where they look for skills, or paste it into their instructions.

## Images from the command line

`-n` draws without a window:

```shell
gw ref.fa -b your.bam -r chr1:19500-19700 -n -d 700x450 --ylim 60 --theme igv -f snv.png
```

| Option | Use |
| --- | --- |
| `-d 700x450` | Size in pixels. The default, 1366x768, costs an agent more to read. 600x400 to 1000x600 is enough for most views |
| `-r` | Repeat for regions side by side |
| `-b` | Repeat for files stacked in rows |
| `--track genes.gff3.gz` | Genes or other features below the reads |
| `-c 'sort strand'` | Run any [command]({{ site.baseurl }}/guide/commands.html) first. Repeat for several |
| `--ylim 60`, `--theme igv` | Set these each time. Otherwise they come from your own GW settings |
| `-v calls.vcf --outdir tiles` | An image for each variant, instead of `-r` and `-f` |

`-f` names the image. Without it, the image goes to standard output: `gw … -n > out.png`. PNG is the format
agents can view; `--fmt pdf` and `svg` are for people.

### Did it work?

- **The exit code is not 0** if a file cannot be opened, or a command given with `-c` fails. A failed command
  still leaves an image, drawn without it.
- **A chromosome that is not in the reference gives an empty image and exit code 0**, with a
  warning on standard error. Read the messages as well as the code. `chr1` and `1` are both understood.
- **A file with no index gives an error**, never a question. Add `--build-index` to make the missing indexes first. They
  are written beside the files, so an agent should ask before using it.
- Always name the reference. Without it GW tries to recognise it from the BAM, which can be slow.

Commands that report on reads, such as `count`, print nothing this way. `header names` and
`help` do work: `gw ref.fa -r chr1:1-100 -n -c 'help filter' -f any.png` prints the manual of `filter`.

## GW in the agent's browser

The [web version]({{ site.baseurl }}/app/) is the whole of GW running inside a web page.

**Files on your computer or server.** Share them, and give the agent the link GW prints:

```shell
gw ref.fa -b your.bam -r chr1:19000-23000 --serve-local
```

`--serve-local` is for an agent on the same computer. If its browser is on another computer on your network,
use `--serve-network`. GW keeps running until it is stopped, so an agent should start it in the background. See
[Sharing]({{ site.baseurl }}/guide/sharing.html).

If someone lets people follow their view, a Share link opens on pictures of it. Add `gw.html` to the end of the
link to open GW itself. If the link asks for a password, enter it in the page yourself, so it stays out of the
agent's conversation.

**Files on the web.** Put their addresses in a link to the online app. Use your own file addresses here:

```
https://kcleal.github.io/gw/app/?genome=hg38&bam=https://example.org/a.bam&name=Tumour&region=chr1:10000-12000
```

| In the link | Meaning |
| --- | --- |
| `genome` | `hg38`, `hg19`, `hs1`, or the address of a FASTA |
| `bam`, `name` | An alignment file, and the name to show. Repeat both for more files |
| `track`, `tiled` | A track, or a VCF or BED to review as image tiles. Repeat for more |
| `region`, `theme`, `font-size`, `grid` | The view |
| `cmd` | Any GW command. Repeat for more |

Every file needs its index beside it, on a server that allows range requests and other web sites (CORS).

### Running commands

GW draws on a canvas, so its page has no buttons or text for an agent to find. Instead, the page has an object
called `gw`:

```js
await gw.ready                                 // GW has started, and opened the files in the link
const r = await gw.run('filter mapq >= 20')    // any GW command, or a place such as 'chr1:19500-19700'
```

`run` answers when the command has finished **and its result is on the screen**, so a screenshot taken next is up to
date. Calls made together run one after the other. The answer is always an object, and never an exception:

```js
{ ok: false,
  output: '',                 // what the command printed
  error: "'nonsense' is not a command, place or feature; 'help' lists the commands",   // or null
  state: { theme: 'igv', regions: ['chr1:19501-19700'], alignments: ['/online/2/test.bam'],
           alignment_names: ['test.bam'], tracks: [], tiled: [], mode: 'single' } }
```

| | |
| --- | --- |
| `gw.ready` | A promise of the same kind of object. `ok` is false if something in the link could not be opened |
| `gw.run(text)` | One command. `quit` is not available |
| `gw.state()` | What is open now, as in `state` above |
| `gw.commands()` | Every command, with its `name`, `aliases`, `args`, `summary` and `category` |

Useful commands to start with:

```js
(await gw.run('help filter')).output     // the manual of a command
(await gw.run('help key')).output        // what the colours and shapes mean
(await gw.run('count')).output           // counts of the reads in view, after filters
await gw.run('add chr5:7600-8400')       // a second region beside the first
await gw.run('load https://example.org/b.bam')
await gw.run('TP53')                     // a gene, in hg38, hg19 and T2T-CHM13. No track is needed
await gw.run('sort tag RG')              // group the reads by read group, or by any other tag
await gw.run('track-scale all shared')   // one scale for all the signal tracks
await gw.run('next-unlabelled')          // the next variant with no label yet
(await gw.run('web-link')).output        // a link to this view, for files that are on the web
await gw.run('export-bundle')            // opens the window that saves the view and its data as one file
```

If you [embed GW]({{ site.baseurl }}/api/) in your own page with `createViewer`, `viewer.command(text)` gives the same
output text, and rejects with the error.

## Recipes

Each one is a command line. In the browser, use the place and the part in quotes with `gw.run`, one at a time.
The colours described are those of `--theme igv` (`theme igv` in the browser). Other themes use different ones.

### Check an SNV

```shell
gw ref.fa -b your.bam -r chr1:19500-19700 \
  -n --theme igv -d 700x450 --ylim 60 -c 'sort 19599' -f snv.png
samtools mpileup -f ref.fa -r chr1:19599-19599 your.bam      # the bases, to count
```

`sort` with a position puts the reads with the variant together. Look for the variant on both strands, and
not only at the ends of reads or in faint reads (mapping quality 0).

### Check a deletion

```shell
gw ref.fa -b your.bam -r chr1:21500-24000 \
  -n --theme igv -d 900x450 --ylim 60 -c 'link sv' -f del.png
gw ref.fa -b your.bam -r chr1:21500-24000 \
  -n --theme igv -d 900x300 -c 'filter pattern == del' -f del_reads.png
```

Look for lower coverage between the breakpoints, red pairs on each side, and soft-clipped ends lined up at the same
base. For a large deletion, show the two ends as two regions.

### Check a translocation

```shell
gw ref.fa -b your.bam -r chr2:9600-10400 -r chr5:7600-8400 \
  -n --theme igv -d 1000x600 --ylim 60 -c 'link sv' -f tra.png
```

Look for reads coloured by the chromosome of their mate, and soft-clips lined up at both breakpoints.

### Compare two samples

```shell
gw ref.fa -b tumour.bam -b normal.bam -r chr2:9600-10400 \
  -n --theme igv -d 1000x600 --ylim 60 -f compare.png
```

Rows are in the order given, each with its file name. Compare the coverage numbers at the left before you
compare heights: the coverage of each row has its own scale. For signal tracks, such as bigWig files,
`-c 'track-scale all shared'` gives them the same one.

### See methylation

```shell
gw ref.fa -b your.mod.bam -r chr1:10500-10700 \
  --mods -n --theme igv -d 900x400 -f mods.png
```

The BAM needs `MM` and `ML` tags. 5mC is drawn in the top third of a read and 5hmC in the bottom third, fainter where
less certain. In the browser, use `mods on`. For the fraction methylated, use a tool that counts, such as `modkit`.

## Common mistakes

| Mistake | Instead |
| --- | --- |
| Counting reads or reading exact positions from a picture | `samtools view -c`, `samtools mpileup`, `bcftools query` |
| Taking an empty picture to mean no reads | Check the messages, the chromosome name, and any filters |
| Very wide regions | Up to about 500 bases to see single mismatches well, and 10 kb to see single reads |
| Sorting, then changing `ylim` | Sort last: `ylim` puts the reads back in the usual order |
| Reading only part of a deep pile | Raise `--ylim`. Reads beyond it are not drawn |
| Using pictures as proof | Say what is seen, and what is not certain |

## Privacy

{: .warning }
**A picture of patient data is patient data.** Pictures, read names and command output that an agent looks at are
sent to the company that runs it, which may keep them. Check that you are allowed to do this before you start.

- A sharing link lets anyone who has it read the shared files, and it will be in the agent's conversation. Share
  only the files needed, prefer `--serve-local`, and stop GW when finished.
- Viewers of a shared link cannot change your files or see others. `gw.run` can do only what a person at that page can.
- With the online app, your files are read by the browser, not by a GW server. The link itself, with
  the file addresses in it, does reach the web site's host, so do not put passwords or signed addresses in one.
- File names can identify people. `name bam0 Sample1` changes the name shown, not the address.

## Limits

- `window.gw` is in the web version only. The GW desktop window cannot be driven by an agent this way.
- The agent cannot open a file from your disk in the online app: use `--serve-local`, or choose the file yourself.
- Files saved in the browser (`snapshot`, `save`) stay inside that page. Take a screenshot instead.
- The web version uses one processor core and the browser's memory, so very deep or wide regions are slower than in the
  desktop version. In a tab in the background, commands still run, but slowly.
- `regions` in `state` start one base after the number typed.
- GW shows evidence. It does not call variants, give genotypes or decide whether a variant is real.
