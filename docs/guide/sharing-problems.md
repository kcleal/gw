---
title: Solving problems
layout: default
parent: Sharing
grand_parent: User guide
nav_order: 3
description: What to do when a shared link does not open, or a file cannot be shared
---

# Solving problems with sharing
{: .no_toc }

## Who can open a link

The link leads straight to the computer running GW, so the other computer must be able to connect to it:

| GW is running on | The link opens for |
| --- | --- |
| A computer on your home wifi | Computers on the same wifi |
| A computer at a university or company | Computers on that network, or connected to its VPN |
| A server that allows only SSH | People with an account there, [through SSH]({{ site.baseurl }}/guide/sharing-servers.html) |

It is the computer opening the link that needs the VPN. Guest and public wifi often stops computers from reaching each
other. For anyone who cannot reach you, [export a bundle]({{ site.baseurl }}/guide/sharing.html#export-a-bundle).

## The link does not open

| Problem | Try |
| --- | --- |
| It opens for you, but not for others | If it starts with `http://localhost`, untick **Local**. Then check they are on the same network or VPN |
| It still does not open for others | A firewall may be blocking GW. Allow it when your computer asks, or send a bundle |
| It used to work | Check that GW is still running and the VPN is still connected. GW has a new link each time it starts |
| The `ssh` command is running, but the link does not open | Use the link that starts with `localhost`, with the first number in the `ssh` command as its port |
| The `ssh` command says "Address already in use" | Change the first number in the command, and the one in the link |
| The browser says the connection is not private | This is normal the first time. See [the browser warning]({{ site.baseurl }}/guide/sharing-security.html#the-browser-warning) |
| GW is slow in Safari | The link is not encrypted. Tick **Encrypt links for the network** in **Share → Advanced** |

## What messages mean

| Message | Meaning |
| --- | --- |
| "Sharing has stopped" | GW was closed or stopped sharing. Ask for a new link |
| "The presenter has paused" | The person sharing turned following off. It carries on by itself if they turn it on again |
| "Too many wrong passwords" | Wait 5 minutes, or ask the person sharing to set the password again |
| "port 8080 is in use or not allowed" | Leave out `--port`, or choose another number above 1024 |
| "The certificate does not have a name or address of this computer" | See [use your own certificate]({{ site.baseurl }}/guide/sharing-security.html#use-your-own-certificate) |
| "built without the web version" | When building GW yourself, run `make prep` and then `make` |

## A file cannot be shared

It is greyed out in the Share window, with the reason. Most files need an index beside them:

| Files | Need |
| --- | --- |
| Reference (FASTA) | A `.fai` index, and `.gzi` if it is compressed |
| BAM, CRAM | An index |
| BCF, and VCF, BED, GFF3 or GTF compressed with `bgzip` | A `.tbi` or `.csi` index |
| VCF, BED, GFF3 or GTF, not compressed | Nothing, up to 16 MB. Compress and index larger ones with `bgzip` and `tabix` |
| bigWig, bigBed | Nothing |

Large files are fine, as only the parts people look at are sent. Files you opened from a web address are read from there
by each person's browser.
