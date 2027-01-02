---
title: Sharing from a server
layout: default
parent: Sharing
grand_parent: User guide
nav_order: 1
description: See or share data on a server or cluster through a web browser
---

# Sharing from a server
{: .no_toc }

GW can run on a server without a window, while you look at the data in the browser on your own computer. You need
no X11, and nothing is installed on your computer.

<details open markdown="block">
<summary>On this page</summary>
{: .text-delta }
- TOC
{:toc}
</details>

## For yourself: one SSH command

Run this on your own computer, then open the `http://localhost:8090` link it prints:

```shell
ssh -t -L 8090:localhost:8090 username@server 'gw hg38 -b /path/to/your.bam --serve-local --port 8090'
```

This is the simplest way if you have an account on the server. SSH encrypts everything, there is no browser warning,
and it works through a firewall that allows SSH. Press `Ctrl`+`C` to stop.

The part in quotes runs on the server, so give the full paths of the files there. GW also prints an `ssh` command of
its own, which you do not need here.

| If it says | Do this |
| --- | --- |
| "Address already in use", or "port 8090 is in use or not allowed" | Choose another number, and change it in all three places |
| "command not found" | Give the full path of `gw`. `which gw` on the server shows it |

Already signed in to the server? Start GW there with `--serve-local`, and run the `ssh` command it prints on your
own computer.

### On a compute node

Go through the login node, if you are allowed to use SSH to reach the compute node:

```shell
ssh -t -J username@login-node -L 8090:localhost:8090 username@compute-node 'gw hg38 -b /path/to/your.bam --serve-local --port 8090'
```

{: .warning }
Other people signed in to the same server could open the link too, if they had it. Keep it private, or
[set a password]({{ site.baseurl }}/guide/sharing-security.html#set-a-password).

## For other people: `--serve-network`

On the server, run this and send the link it prints:

```shell
gw hg38 -b your.bam --serve-network
```

People need no account on the server, but their computers must be able to
[reach it]({{ site.baseurl }}/guide/sharing-problems.html#who-can-open-a-link). Their browsers show
[a warning]({{ site.baseurl }}/guide/sharing-security.html#the-browser-warning) the first time.

If the link does not open, a firewall probably allows only SSH. GW prints an `ssh` command for that case too. Each
person with an account runs it on their own computer, and opens the `localhost` link GW gives with it.

## Options

Add regions, tracks, filters and variant files as usual. They set the view people start with:

```shell
gw hg38 -b your.bam -v calls.vcf --track genes.gff3.gz -r chr1:15000-17000 --serve-network
```

| Option | What it does |
| --- | --- |
| `--serve-local` | Only the computer running GW can connect, or yours through SSH |
| `--serve-network` | Any computer on the network or VPN can connect |
| `--port 8090` | Chooses the port. Otherwise it is the first free one from 8080 |

GW prints how many people are viewing, and runs until you press `Ctrl`+`C`. You do not need `-n`.

## Before you rely on it

- **Keep GW running.** It stops when your SSH session ends. Start it in `tmux` or `screen` to keep it going.
- **On a cluster, run it in a job,** not on the login node.
- **The link is new each time GW starts.** Old ones stop working.
- **Choose the files at the start.** To add one, stop GW and start it again.
- **Labels stay in each person's browser.** They are not saved on the server.
- **Check the rules.** Some institutions do not allow programs on their servers to accept connections, or limit who may
  see the data. `--serve-local` opens nothing to the network.

## Docker

Build the image from the top folder of the [GW repository](https://github.com/kcleal/gw):

```shell
docker build -f deps/Dockerfile -t gw .
```

Then share the files in a folder:

```shell
docker run --rm -it -p 8080:8080 -v /path/to/data:/data:ro gw ref.fa -b your.bam --serve-network
```

The link GW prints has the container's own address, such as `172.17.0.2`. Replace that part with `localhost` on the
same computer, or with the computer's address for other people.

- Use `--serve-network` here. With `--serve-local` the link works only inside the container.
- To let only your own computer connect, use `-p 127.0.0.1:8080:8080`.
- If the container cannot read your files on Linux, add `--user $(id -u):$(id -g)`.

The same image draws pictures:

```shell
docker run --rm -v /path/to/data:/data:ro gw ref.fa -b your.bam -r chr1:1-20000 -n > out.png
```
