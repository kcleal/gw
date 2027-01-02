---
title: Security
layout: default
parent: Sharing
grand_parent: User guide
nav_order: 2
description: Passwords, encryption, the browser warning and certificates for shared links
---

# Security of shared links
{: .no_toc }

## What people can see and do

- They can read **only the ticked files and their indexes**. They cannot change them, or see your other files.
- They can **copy the data** they can see, so send the link only to people who may have it.
- The link has a long random part that cannot be guessed. It stops working when you stop sharing.
- Nothing is uploaded to a website. Browsers read the files straight from your computer.
- Links for your network are encrypted. **Local** links are not, as nothing leaves the computer.
- Labels and other changes people make stay in their own browser.

## Set a password

Anyone who gets hold of a link can open it. To ask for a password as well, type one in **Share → Advanced** and press
**Set password**. Send it separately from the link, for example by phone.

![The Advanced tab of the Share window]({{ site.baseurl }}/assets/images/v2/share_advanced.png){: width="453" }

- People enter it before they see anything, and again after closing their browser.
- You can change or remove it while sharing. The link stays the same. Setting one asks everyone again.
- After 10 wrong passwords, GW refuses that computer for 5 minutes.
- GW forgets the password when it closes, and never saves it.

Without a window, put it in the environment:

```shell
read -rs GW_SHARE_PASSWORD && export GW_SHARE_PASSWORD    # type it, then press Enter
gw hg38 -b your.bam --serve-network
```

## The browser warning

The first time someone opens a link for your network, their browser says that the connection is not private, or that it
cannot check who runs the site. The data is still encrypted. Browsers show this because no authority can vouch for a
computer on a private network.

| Browser | To continue |
| --- | --- |
| Safari | **Show Details**, then **visit this website** |
| Chrome, Edge | **Advanced**, then **Proceed** or **Continue** |
| Firefox | **Advanced**, then **Accept the Risk and Continue** |

Browsers usually remember the answer. There is no warning:

- with a **Local** link, on your own computer
- through [an SSH command]({{ site.baseurl }}/guide/sharing-servers.html#for-yourself-one-ssh-command) to a server
- with [your own certificate](#use-your-own-certificate)

## Use your own certificate

This suits a server that people use often. You need:

- **A name for the computer,** such as `server.example.ac.uk`, that leads to it on your network.
- **A certificate for that name and its private key,** as PEM files. Ask your IT team for the full chain, and for a key
  without a password.

Choose both files in **Share → Advanced**. GW shows the name and the last day of the certificate, or why it cannot use
it. Links then start with that name.

On a server without a window, put them in `.gw.ini`:

```ini
[sharing]
certificate = /path/to/fullchain.pem
certificate_key = /path/to/privkey.pem
```

GW reads the files each time sharing starts, so a renewed certificate is picked up then. Keep the key readable only by
you.

Without one, GW makes its own certificate. It lasts about a year, in `.gw_share.pem` beside your settings file. Delete
that file and GW makes a new one.

## Turn encryption off

Do this only if a managed browser will not let people past the warning, and only on a network you trust: others on it
could read the data, and any password. GW is also many times slower in Safari this way.

Untick **Encrypt links for the network** in **Share → Advanced**, or set this before starting GW:

```shell
GW_NO_ENCRYPTION=1 gw hg38 -b your.bam --serve-network
```

## What is in a bundle

A [bundle]({{ site.baseurl }}/guide/sharing.html#export-a-bundle) is a zip of ordinary BAM, VCF, BED and FASTA files,
so other programs can read it too. It has the names of the samples. GW takes command lines and comments out of BAM
headers, as they often hold names and folders, but keeps VCF headers as they are.
