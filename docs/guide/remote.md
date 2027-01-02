---
title: Remote access
layout: default
parent: User guide
nav_order: 9
description: Online genomes, tracks and files, and data on a server
---

# Remote access and online data
{: .no_toc }

This page is about opening data that is somewhere else. To show your data to other people, see
[Sharing]({{ site.baseurl }}/guide/sharing.html).

| Your data is | Go to |
| --- | --- |
| A public genome, or tracks such as genes and ClinVar | [Online genomes](#online-genomes-and-files), [Browsing tracks](#browsing-tracks) |
| At a web address, or in S3 or Google Cloud | [Direct remote data access](#direct-remote-data-access) |
| On a server you reach by SSH | [Data on a server](#data-on-a-server) |

## Online genomes and files

GW loads online reference genomes directly — when GW starts without a reference, the Reference
genome chooser lists them, and the genome can be changed later from the chromosome list or the
top of the Tracks window. **Main menu → Open file → Online file** opens any other file from its web
address, and can download it (with its index) instead.

The `online` command prints links for the current region in online genome browsers:

```shell
online        # using the loaded genome tag
online hg19
```

## Browsing tracks

**Main menu → Tracks** shows the genome at the top, then **Visible tracks** (the files and tracks
that are open), then the annotation tracks GW knows for that genome, grouped under the UCSC
Genome Browser's headings:

- **Mapping and Sequencing** — GC percent, gaps, mappability, problematic regions
- **Genes and Gene Predictions** — GENCODE, MANE, NCBI RefSeq, CCDS
- **Phenotype and Literature** — ClinVar, GenCC, GeneReviews, Orphanet, GWAS Catalog
- **Variation** — dbSNP, gnomAD structural variants and constraint, long-read SVs
- **Regulation**, **Comparative Genomics** (PhyloP, PhastCons) and **Repeats** (RepeatMasker,
  simple repeats, segmental duplications)

Tick a track to open it; untick it to close it. Lists are provided for hg38, hg19 and T2T (hs1).
Indexed files (bigBed, bigWig, indexed VCF) are streamed, reading only the region in view. Tracks
that UCSC keeps as database tables show their download size: the first time one is ticked, GW
downloads it into the `gw_downloads` folder next to `.gw.ini` and converts it to BED, and later it
opens the local copy. Hover over a track for its description, source and address. **Filter
tracks** at the top narrows every group at once.

**More UCSC tracks** searches all of UCSC's tracks for the open genome (for example *GTEx* or
*methylation*); results are ticked the same way. Container tracks and table schemas that cannot be
drawn report why when ticked.

## UCSC tables

UCSC database tables, ticked in the Tracks window or opened from a search, are fetched from UCSC's
bulk-download server and converted to BED, keeping exon blocks and coding intervals for gene tables
and the repeat name for RepeatMasker.

## Direct remote data access

GW reads remote data over HTTP/HTTPS, FTP, SFTP/SCP, Amazon S3 and Google Cloud Storage. Provide
full URLs, on the command line or to `load`:

```shell
gw https://example.org/ref.fa -b https://example.org/your.bam -r chr1
gw hg38 -b s3://bucket/your.bam --track gs://bucket/genes.bed.gz
gw hg38 -b sftp://user@server/data/your.bam
```

How GW signs in is set in **Settings → Remote access** (the `[remote]` section of `.gw.ini`).
Nothing secret is stored there:

| Setting | Used for |
| --- | --- |
| SSH private key | `sftp://` and `scp://`; by default `~/.ssh/id_ed25519`, `id_ecdsa` or `id_rsa`, and ssh-agent |
| SSH known hosts | host keys checked for `sftp://` and `scp://`; default `~/.ssh/known_hosts` |
| AWS profile, region | `s3://`; keys come from `~/.aws/credentials` or `AWS_ACCESS_KEY_ID` |
| GCS requester-pays project | `gs://` buckets that bill the reader |
| GCS token command | `gs://`; a command printing an access token, e.g. `gcloud auth print-access-token`, run when needed and again after 50 minutes |

Environment variables already set in your shell (`GW_SSH_KEY`, `AWS_PROFILE`, `GCS_OAUTH_TOKEN`
...) take precedence when GW starts. Public buckets need no settings.

## Data on a server

| Way | Speed | Setup | Best for |
|--------|-------------|-------|----------|
| [In your browser](#in-your-browser) | Good | Low | Most people |
| [SSHFS](#sshfs-mount) | Good | Low | Using GW on your own computer |
| [X11](#x11-forwarding) | Fair | Low | Linux to Linux, on a fast network |
| [Xpra](#xpra) | Excellent | Medium | Regular use |
| [VNC](#vnc) | Good | High | A full remote desktop |

### In your browser

GW runs on the server without a window, and the browser on your own computer does the drawing. Run this on your computer, and
open the link it prints:

```shell
ssh -t -L 8090:localhost:8090 username@server 'gw /path/to/ref.fa -b /path/to/your.bam --serve-local --port 8090'
```

See [Sharing from a server]({{ site.baseurl }}/guide/sharing-servers.html) for clusters, and for showing the data to other people.

### SSHFS mount

Mount the remote directory locally so GW sees remote files as local.
macOS: install [macFuse](https://macfuse.github.io). Linux/Windows: [SSHFS guide](https://phoenixnap.com/kb/sshfs).

### X11 forwarding

```shell
ssh -X -C username@remote-server   # from a Mac with XQuartz: ssh -Y -C
gw ref.fa -b your.bam
```

GW sends its whole window across the network for every frame it draws, about 4 MB for a typical
window. `-C` turns on ssh's compression, which shrinks a GW frame around 80 times. On a home or
other slow connection this is the difference between a usable GW and one that seems to freeze, so
use it unless the server is on your local network.

From a Mac, use XQuartz and `ssh -Y`. XQuartz offers no OpenGL to remote programs, so GW draws
with the server's software renderer (Mesa llvmpipe, through EGL) and sends the window as images.
This needs no setup, but it uses the server's CPU and the network, so it is slower than a local GW.

If GW still lags, `--delay` sets the minimum time between frames in milliseconds, e.g.
`gw --delay 200`, so a slow link isn't sent frames faster than it can carry them.

If the menus and buttons look too small (common over X11, where your screen's scaling isn't passed
on), enlarge the whole interface with `--scale`, from 0.5 to 4 (or keep it with the `ui_scale` setting):

```shell
gw ref.fa -b your.bam --scale 1.5
```

### Xpra

Better performance than X11, supports multiple users:

```shell
xpra start :100 --start="gw ref.fa -b your.bam -r chr1:50000-60000" --sharing=yes --daemon=no
xpra attach ssh:username@remote-server:100
```

Custom SSH: `xpra attach ssh:username@remote-server:100 --ssh "ssh -o IdentitiesOnly=yes -i /path/to/key.pem"`.

### VNC

Full remote desktop (e.g. TigerVNC). Requires administrator setup on the server.

## Embedding GW in web apps (v2)

GW v2 adds a versioned remote [viewer protocol]({{ site.baseurl }}/api/protocol.html) (JSON over
HTTP/WebSocket) with a WASM build of the renderer — embed GW views in web apps and drive them
remotely, no X11 or VNC needed. See [API & integrations]({{ site.baseurl }}/api/).

For a script or an AI agent working in the web version itself, see [AI agents]({{ site.baseurl }}/guide/agents.html).

## Graphics troubleshooting

Check OpenGL with `glxinfo | grep "direct rendering"` (install `mesa-utils` if missing). Expect
`direct rendering: Yes` and OpenGL 2.0+. Test rendering with `glxgears`.

- **Blank/black window**: `export LIBGL_ALWAYS_SOFTWARE=1`
- **`GLXBadFBConfig` or "No matching fbConfigs" over `ssh -X/-Y`**: the X server on your
  computer has no GLX. GW then retries with EGL. If that also fails, install Mesa's EGL on the
  server (`sudo apt install libegl-mesa0`)
- **Slow or frozen over X11**: connect with compression (`ssh -X -C`, or `ssh -Y -C` from a Mac).
  If it still lags, limit the frame rate with `--delay`, e.g. `gw --delay 200`
- **Menus and text too small**: start GW with `--scale`, e.g. `gw --scale 1.5`
- **Connection refused**: check `ssh -v username@remote-server` and `X11Forwarding yes` in
  `/etc/ssh/sshd_config`
- **Display export errors**: check `echo $DISPLAY`; set `export DISPLAY=:0` if missing
