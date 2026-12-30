---
title: Sharing
layout: default
parent: User guide
nav_order: 7
description: Share the data open in GW with a link that opens in a web browser
---

# Sharing with web browsers
{: .no_toc }

GW can share the files it has open through a private link. The people you send it to need only a web
browser. There is nothing to install and no files to download first.

![Two people viewing the same shared files, each in their own web browser]({{ site.baseurl }}/assets/images/v2/share_viewers.png)

Everyone gets a GW of their own. They start at the view you have open, then move around, sort, filter
and change the theme without affecting you or each other.

An [AI agent]({{ site.baseurl }}/guide/agents.html) with a web browser can use the same link.

<details open markdown="block">
<summary>On this page</summary>
{: .text-delta }
- TOC
{:toc}
</details>

## From the GW window

1. Open your files as usual, and go to the place people should start at.
2. Choose **Main menu → Share**.
3. Untick any files you do not want to share, and choose who can connect.
4. Press **Start sharing**, then **Copy**, and send the link.

![The Share window while sharing]({{ site.baseurl }}/assets/images/v2/share_window.png){: width="456" }

While you are sharing, an icon in the top bar opens this window again, to see how many people are viewing,
tick or untick files, or stop. Closing GW stops sharing too.

The same from the command bar:

```shell
share            # open the Share window
share network    # share every open file with computers on your network
share local      # share only with this computer
share stop
```

## A link to data on the web

When the files you have open came from `https://` addresses, there is nothing to share from your
computer. **Main menu → Copy web link**, or the `web-link` command, copies a link that opens the same
view in the [online GW]({{ site.baseurl }}/app/). It keeps working after you close GW.

The link has the genome, files, regions, theme, filters, sorting and track scales. A reference on your
computer that GW recognises as hg38, hg19 or T2T (hs1) is replaced by the online copy, so a genome and a
region are enough for a link.

Some files are left out, and GW lists them:

- files on your computer: share those as above
- addresses with a password, a signed key or token, or a private Share link, which anyone with the link could use
- addresses that do not start with `https://`, such as `http://`, `s3://` and `gs://`, which the online GW cannot open

{: .note }
The website a file is on must allow web pages to read it (CORS). GW cannot check this for you, so try the
link before you send it.

## Without a window

On a server, or in a script, `--serve-network` shares the files without opening a window:

```shell
gw hg38 -b your.bam -v calls.vcf --track genes.gff3.gz -r chr1:15000-17000 --serve-network
```

GW prints the link, then the number of people viewing as it changes, and waits until you press
Ctrl+C. Regions, tracks, filters, `--theme` and commands given with `-c` set the view people start
with. With no region or variant file, they start on the first chromosome.

| Option | Who can open the link |
| --- | --- |
| `--serve-network` | Any computer on your network or VPN |
| `--serve-local` | Only the computer running GW, or yours through an [SSH tunnel](#data-on-a-server-or-cluster) |
| `--port 8090` | Used with either, to choose the port. Otherwise it is the first free one from 8080 |

## Data on a server or cluster

If you reach the data by SSH, you can view it in the browser on your own computer. The connection is
encrypted, and nobody else on the network can open the link.

On the server:

```shell
gw hg38 -b your.bam --serve-local
```

GW prints the command to run next, on your own computer. It looks like this:

```shell
ssh -N -L 8080:localhost:8080 username@server
```

Leave it running, and open the link GW printed.

On a cluster, GW usually runs on a compute node, which is reached through the login node:

```shell
ssh -N -L 8080:localhost:8080 -J username@login-node username@compute-node
```

{: .note }
If port 8080 is already used on your own computer, change the first number, for example
`-L 9000:localhost:8080`, and use 9000 in the link.

## From a Docker container

The repository has a [Dockerfile](https://github.com/kcleal/gw/blob/master/deps/Dockerfile) for an image
with only GW, samtools and tabix. Build it from the top folder of the repository:

```shell
docker build -f deps/Dockerfile -t gw .
```

Then share the files in a folder:

```shell
docker run --rm -it -p 8080:8080 -v /path/to/data:/data:ro gw ref.fa -b your.bam --serve-network
```

- `-v /path/to/data:/data:ro` lets the container read your folder, and not change it.
- `-p 8080:8080` lets connections in. For a different port on your computer, change the first number.
- Use `--serve-network` here: with `--serve-local` the link works only inside the container.

A container does not know the address of the computer it runs on, so the link has the container's own
address, such as `172.17.0.2`. Replace that part with `localhost` on the same computer, or with the
computer's address for other people. Leave the rest of the link as it is.

To let only your own computer connect, publish the port as `-p 127.0.0.1:8080:8080`.

If the container is not allowed to read your files on Linux, add `--user $(id -u):$(id -g)`.

The same image draws pictures too:

```shell
docker run --rm -v /path/to/data:/data:ro gw ref.fa -b your.bam -r chr1:1-20000 -n > out.png
```

## What can be shared

| Files | Needs |
| --- | --- |
| Reference (FASTA) | A `.fai` index beside it, and `.gzi` if it is compressed |
| BAM, CRAM | An index beside them |
| bgzipped VCF, BED, GFF3 and GTF, and BCF | A `.tbi` or `.csi` index beside them |
| Uncompressed VCF, BED, GFF3 and GTF | Up to 16 MB. Compress and index larger ones with `bgzip` and `tabix` |
| bigWig, bigBed | Nothing |

A file that cannot be shared is greyed out in the Share window with the reason, or listed as a warning
without a window. Files you opened from a web address are read from there by each viewer.

Only the parts of a file that are being looked at are sent, so large files are fine. Each viewer's own
computer does the drawing.

## Privacy

{: .warning }
**Anyone with the link can see and copy the shared files.** Send it only to people who may have the data.

- Viewers can read only the ticked files and their indexes. They cannot change them, or see your other files.
- Each link has a long random part that cannot be guessed. It stops working when you stop sharing, and the
  next one is different.
- The connection is not encrypted, so use `--serve-network` only on a network you trust, such as at work or
  over a VPN. Through an SSH tunnel it is encrypted.
- Labels and other changes that viewers make stay in their own browser.

## If the link does not open

| Problem | Try |
| --- | --- |
| It opens for you, but not for others | It must not start with `http://localhost`: share with your network, and check they are on the same network or VPN |
| It still does not open for others | A firewall may be blocking GW. Allow it when your computer asks, or use an SSH tunnel |
| "port 8080 is in use or not allowed" | Leave out `--port`, or choose another number above 1024 |
| "Sharing has stopped" | GW was closed or stopped sharing. Ask for a new link |
| "built without the web version" | When building GW yourself, run `make prep` (or `make viewer`) and then `make` |
