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
and change the theme without affecting you or each other. You can also let them
[follow your view](#let-people-follow-your-view), to show them something yourself.

An [AI agent]({{ site.baseurl }}/guide/agents.html) with a web browser can use the same link.

<details open markdown="block">
<summary>On this page</summary>
{: .text-delta }
- TOC
{:toc}
</details>

## Which way to share

| You want to | Use |
| --- | --- |
| See data on a server or cluster in your own browser | [One SSH command](#for-yourself-one-ssh-command) |
| Show other people data on a server | [`--serve-network`](#to-show-other-people-too) on the server |
| Show someone on the same network or VPN | [The Share window](#from-the-gw-window), with **Main menu → Share** |
| Show people something while you talk | [Let them follow your view](#let-people-follow-your-view), in the Share window |
| Send a view to someone anywhere, or keep a copy | [A bundle](#send-a-view-as-a-file), with **Main menu → Export bundle** |
| Link to files that are already on the web | [`web-link`](#a-link-to-data-on-the-web) |

A Share link works only while GW is running, and only for people whose computers can
[reach yours](#who-can-reach-the-link). A bundle has neither limit, but holds only the places you choose.

## Data on a server or cluster

If you reach the data by SSH, you can see it in the browser on your own computer. GW runs on the server without
a window, so you need no X11, and nothing is installed on your computer.

### For yourself: one SSH command

Run this on your own computer, and open the `http://localhost:8090` link it prints:

```shell
ssh -t -L 8090:localhost:8090 username@server 'gw hg38 -b /path/to/your.bam --serve-local --port 8090'
```

This is the simplest way when you have an account on the server. SSH encrypts everything, there is no
[browser warning](#the-browser-warning), and it works through a firewall that lets you use SSH. Nobody else on the
network can connect. Press Ctrl+C to stop.

- The part in quotes runs on the server, so its files are the ones there. Give their full paths.
- GW also prints an `ssh` command of its own. You do not need it here.
- If it says "Address already in use" (your computer) or "port 8090 is in use or not allowed" (the server), stop it,
  choose another number, and change it in all three places.
- If it says "command not found", give the full path of `gw`. Run `which gw` on the server to see it.

Already signed in to the server? Start GW there with `--serve-local`, and run the `ssh` command it prints on your
own computer.

On a compute node of a cluster, go through the login node, if you are allowed to use SSH to reach the node:

```shell
ssh -t -J username@login-node -L 8090:localhost:8090 username@compute-node 'gw hg38 -b /path/to/your.bam --serve-local --port 8090'
```

{: .warning }
Other people who are signed in to the same server could open the link too, if they had it. Keep it private.

### To show other people too

On the server, start GW with `--serve-network`, and send the link it prints:

```shell
gw hg38 -b your.bam --serve-network
```

They need no account on the server, but their computers must be able to [reach it](#who-can-reach-the-link), and their
browsers show [a warning](#the-browser-warning) the first time. The link has the address you used to reach the server.

If it does not open, a firewall probably allows only SSH. GW also prints a command for that case, to run on
your own computer, and the link to open once it is running:

```shell
ssh -N -L 8080:localhost:8080 username@server
```

On a compute node it goes through the login node, and needs no SSH access to the node itself:

```shell
ssh -N -L 8080:compute-node:8080 username@login-node
```

### Before you rely on it

- **Keep GW running.** It stops when your SSH session ends or drops. Start it in `tmux` or `screen` to keep it going.
- **Links do not last.** Each time GW starts, the link is different, and old ones stop working.
- **On a cluster, run it in a job**, not on the login node. The link ends with the job.
- **Copy the whole link.** The long part after `/s/` is what lets you in.
- **Choose the files at the start.** To add one, stop GW and start it again with the new file.
- **Labels are not saved on the server.** They stay in the browser of the person who made them.
- **Check the rules.** Some institutions do not allow programs on their servers to accept connections, or limit
  who may see the data. With `--serve-local`, nothing is opened to the network.

## From the GW window

1. Open your files as usual, and go to the place people should start at.
2. Choose **Main menu → Share**.
3. Untick any files you do not want to share. Tick **Local** if only a browser on this computer should open the link.
4. Press **Start sharing**, then **Copy**, and send the link.

![The Share window while sharing]({{ site.baseurl }}/assets/images/v2/share_window.png){: width="456" }

The first time someone opens a link for the network, [their browser shows a warning](#the-browser-warning).
Tell them to expect it.

While you are sharing, an icon in the top bar opens this window again, to see how many people are viewing,
tick or untick files, or stop. Closing GW stops sharing too. Ticking or unticking **Local** while you share changes the
first part of the link, and who can connect. The rest of the link stays the same.

The same from the command bar:

```shell
share            # open the Share window
share network    # share every open file with computers on your network
share network no-encryption    # the same, with a plain http link
share local      # share only with this computer
share follow     # let people follow your view
share follow off
share stop
```

## Let people follow your view

Tick **Let people follow my view** in the Share window to show people what you are doing, in a meeting or a
lesson. You can turn it on and off at any time while you share. The link stays the same.

People who open the link then see your window as you use it. While you move, they get small, quick pictures, and a
sharp one when you stop. **Look around** opens a GW of their own at the same place, and **Follow again** brings
them back to you. Anyone who had the link open already gets a button to follow you.

- The icon in the top bar is filled in while people can follow you.
- They see everything GW draws in its window: the plot, menus, pop-ups, read information, settings and help. That
  includes file names and folders while you have them on show.
- They see your mouse pointer while it is in the window, as an arrow in the theme's accent colour.
- They do not see what is outside the GW window, such as your computer's own window for choosing a file.
- When you turn it off, they keep the last picture, and can still look around.
- It needs the GW window: it does not work with `--serve-network` or `--serve-local`.

Following takes little from the network, as GW makes each picture once for everyone, sends only what changed when
you open a menu or a window, and nobody downloads the data or GW itself until they choose **Look around**. Your computer still sends the picture to each person. For
a large audience, sharing your screen in a video call is a better choice.

## Ask for a password

Anyone who gets hold of a link can open it, so for data that matters you can ask for a password as well. Type one in
**Share → Advanced** and press **Set password**. Send it separately from the link, for example by phone.

- People enter it once in each browser, before they see any of your data, names or pictures. They are asked again after
  closing the browser.
- You can set, change or remove it while sharing. The link stays the same. Setting one asks everyone again, also
  those viewing now.
- After 10 wrong passwords, GW refuses more from that computer for 5 minutes.
- GW keeps the password only until it closes, and never saves it. **Copy password** gives it to you again.

Without a window, put it in the environment:

```shell
read -rs GW_SHARE_PASSWORD && export GW_SHARE_PASSWORD    # type it, then press Enter
gw hg38 -b your.bam --serve-network
```

Keep encryption on with a password. Without it, others on the network could read the password too.

## Who can reach the link

A link for your network leads straight to the computer running GW, and nothing is uploaded to a website. The other
computer must therefore be able to connect to it:

| GW is running on | The link opens for |
| --- | --- |
| A computer on your home wifi | Computers on the same wifi |
| A computer at a university or company | Computers on that network, or connected to its VPN |
| A server that allows only SSH | People with an account there, through an [SSH tunnel](#data-on-a-server-or-cluster) |

It is the computer opening the link that needs the VPN. If you are at home and connected to your university's
VPN, a link from a university server opens for you, but not for another computer on your wifi that is not connected.

Guest and public wifi often stops computers from reaching each other. For anyone who cannot reach your
computer, send [a bundle](#send-a-view-as-a-file) instead.

## The browser warning

Links for your network start with `https://`, so the data is encrypted on its way. Browsers trust such links
when an authority vouches for the address, and none can do that for a computer on a private network. The
first time, each browser therefore says that the connection is not private, or that it cannot check who runs
the link:

| Browser | To continue |
| --- | --- |
| Safari | **Show Details**, then **visit this website** |
| Chrome, Edge | **Advanced**, then **Proceed** or **Continue** |
| Firefox | **Advanced**, then **Accept the Risk and Continue** |

To open GW in a browser on the same computer, tick **Local** in the Share window, or use `share local`. That link
starts with `http://localhost`, and there is no warning, as nothing leaves the computer. To avoid the warning for
everyone, [use your own certificate](#use-your-own-certificate).

Browsers usually remember the answer for that address and port. GW keeps its certificate for about a year,
in `.gw_share.pem` beside your settings file. Delete it and GW makes a new one.

If a browser managed by your workplace does not let people continue, untick **Encrypt links for the network** in the **Advanced** tab of the
Share window, or set
`GW_NO_ENCRYPTION=1` in the environment before starting GW:

```shell
GW_NO_ENCRYPTION=1 gw hg38 -b your.bam --serve-network
```

Others on the network could then read the data. GW is also many times slower in Safari through such a link, as
Safari turns off fast code on pages that are not encrypted. An SSH tunnel with
[`--serve-local`](#for-yourself-one-ssh-command) has neither problem, and no warning.

### Use your own certificate

With a certificate from an authority that browsers recognise, nobody sees the warning. This suits a server that
people use often. You need:

- **A name for the computer**, such as `server.example.ac.uk`, that leads to it on your network. Certificates like
  this are not given for private addresses such as `192.168.0.10`.
- **A certificate for that name, and its private key**, as PEM files. At a university or company, ask the IT team.
  Ask for the full chain, which has the authority's own certificates in the same file. The key must not have a
  password.

Choose both in **Share → Advanced**. If the key is in the same file as the certificate, choose only that. GW
shows the name and the last day of the certificate, or why it cannot use it. Links then start with that name.

On a server without a window, put them in `.gw.ini`, and `--serve-network` uses them:

```ini
[sharing]
certificate = /path/to/fullchain.pem
certificate_key = /path/to/privkey.pem
```

GW reads the files each time sharing starts, so a renewed certificate in the same place is picked up then. Keep the
key readable only by you. If you take out `certificate`, GW goes back to making its own.

## Send a view as a file

A bundle is one file with the view you have open and the data in it. The person you send it to needs none of
your files, and you do not have to keep GW open.

1. Go to the place you want to show, and set it up as you like.
2. Choose **Main menu → Export bundle**.
3. Untick any files to leave out, and press **Export**.
4. Send the `.gw.zip` file.

To see it, drop the file on a GW window, or on the [web version of GW]({{ site.baseurl }}/app/). In a web
browser the file is read on that computer and not uploaded. Keep it zipped. Safari unpacks zip files as it
downloads them: if you have a folder instead, choose **Compress** in Finder and use the zip that makes.

From a terminal:

```shell
gw view.gw.zip                    # open it
gw view.gw.zip -n -f view.png     # or draw it, without a window
```

A bundle has the reads, variants, tracks, reference sequence and labels of the places in view, and 1000 bases
more on each side, along with the theme, filters, sorting and other settings. It also has the mates and split
parts of those reads, wherever they are, so split alignments can be followed. Other places are empty,
and their reference is N.

Choose **Every variant in the open variant files** to send a list of calls for someone to look through
and label.

From the command bar, or in a script:

```shell
export-bundle view.gw.zip
export-bundle calls.gw.zip all pad=500
gw hg38 -b your.bam -r chr1:15000-17000 -n -f view.png -c 'export-bundle view.gw.zip'
```

A bundle can cover up to 50 Mb in all, 20,000 variants and 4 GB. It is a zip file of ordinary BAM, VCF, BED and FASTA
files, so other programs can read them too. A session you save from a bundle needs the `.gw.zip` file to stay where it is.

{: .warning }
**Anyone with the file can read the data in it**, with the names of the samples. Command lines and comments are
taken out of BAM headers, as they often hold names and folders. VCF headers are kept as they are.

## A link to data on the web

When the files you have open came from `https://` addresses, there is nothing to share from your
computer. The `web-link` command copies a link that opens the same view in the
[online GW]({{ site.baseurl }}/app/). It keeps working after you close GW.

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

No `-n` is needed, though adding it does no harm. On its own, `-n` saves an image and does not share anything.

| Option | Who can open the link |
| --- | --- |
| `--serve-network` | Any computer on your network or VPN |
| `--serve-local` | Only the computer running GW, or yours through an [SSH tunnel](#data-on-a-server-or-cluster) |
| `--port 8090` | Used with either, to choose the port. Otherwise it is the first free one from 8080 |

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

Only the parts of a file that are being looked at are sent, so large files are fine. That goes for the index of
a BAM too, one chromosome at a time. Each viewer's own
computer does the drawing.

## Privacy

{: .warning }
**Anyone with the link can see and copy the shared files.** Send it only to people who may have the data, and
[ask for a password](#ask-for-a-password) if it could reach others.

- Viewers can read only the ticked files and their indexes. They cannot change them, or see your other files.
- Each link has a long random part that cannot be guessed. It stops working when you stop sharing, and the
  next one is different.
- Links for your network are encrypted, unless you turn that off. Links for this computer only are not, as
  nothing is sent over the network.
- Labels and other changes that viewers make stay in their own browser.

## If the link does not open

| Problem | Try |
| --- | --- |
| It opens for you, but not for others | It must not start with `http://localhost`: share with your network, and check they are on the same network or VPN |
| It still does not open for others | A firewall may be blocking GW. Allow it when your computer asks, use an SSH tunnel, or send [a bundle](#send-a-view-as-a-file) |
| It stopped opening, and used to work | Check that GW is still running, and that the computer opening the link is still on the VPN. A restarted GW has a new link |
| The tunnel is running, but the link does not open | Use the link that starts with `localhost`, with the same port as the first number in the `ssh` command |
| The `ssh` command GW printed says "Address already in use" | Another program on your computer has that port: change the first number in the command, and the one in the link |
| The browser says the connection is not private | This is expected the first time: see [the browser warning](#the-browser-warning). On the computer running GW, tick **Local** instead |
| GW is slow in Safari | The link starts with `http://` and an address. Tick **Encrypt links for the network** in the **Advanced** tab |
| "The certificate does not have a name or address of this computer" | The certificate must list this computer's name as a DNS name. See [use your own certificate](#use-your-own-certificate) |
| "port 8080 is in use or not allowed" | Leave out `--port`, or choose another number above 1024 |
| "Too many wrong passwords" | Wait 5 minutes, or ask the person sharing to set the password again |
| "The presenter has paused" | The person sharing turned following off. It carries on by itself if they turn it on again |
| "Sharing has stopped" | GW was closed or stopped sharing. Ask for a new link |
| "built without the web version" | When building GW yourself, run `make prep` (or `make viewer`) and then `make` |
