---
title: Sharing
layout: default
parent: User guide
nav_order: 8
has_children: true
has_toc: false
description: Show other people the data open in GW, in their own web browser
---

# Sharing
{: .no_toc }

Send someone a link, and they can look at your data in their web browser. They install nothing and
download no files.

![Two people viewing the same shared files, each in their own web browser]({{ site.baseurl }}/assets/images/v2/share_viewers.png)

| You want to | Do this |
| --- | --- |
| Show someone on the same network or VPN | [Share a link](#share-a-link) |
| Show people something while you talk | [Let them follow your view](#let-people-follow-your-view) |
| Send a view to anyone, anywhere | [Export a bundle](#export-a-bundle) |
| See data on a server or cluster | [One SSH command]({{ site.baseurl }}/guide/sharing-servers.html) |

## Share a link

1. Open your files, and go to the place people should start at.
2. Choose **Main menu → Share** and untick any files you want to leave out.
3. Press **Start sharing**, then **Copy**, and send the link.

![The Share window while sharing]({{ site.baseurl }}/assets/images/v2/share_window.png){: width="453" }

Everyone who opens the link gets a GW of their own. They can move around, sort and filter without
changing anything for you or each other.

Three things to know:

- **They must be able to reach your computer.** That means the same wifi, office network or VPN. If they
  cannot, [export a bundle](#export-a-bundle) instead.
- **Their browser shows a warning the first time.** This is normal for a link to a private computer. They choose
  **Advanced** or **Show Details**, then continue. [Why, and how to avoid it]({{ site.baseurl }}/guide/sharing-security.html#the-browser-warning).
- **GW must stay open.** The link stops working when you press **Stop sharing** or close GW.

An icon in the top bar shows that you are sharing. Click it to see how many people are viewing, or to stop.

{: .warning }
**Anyone with the link can see and copy the ticked files.** Send it only to people who may have the data. For
anything sensitive, [set a password]({{ site.baseurl }}/guide/sharing-security.html#set-a-password) too.

To open GW in a browser on your own computer, tick **Local**. That link has no warning, and works only there.

## Let people follow your view

In a meeting or a lesson, tick **Let people follow my view** in the Share window. People with the link then see
your GW window as you use it, with its menus and your mouse pointer.

They can press **Look around** to explore on their own, and **Follow again** to come back to you. You can turn
following on and off at any time, and the link stays the same.

People see everything inside the GW window, including file names and folders while you have them open. They see
nothing else on your screen.

## Export a bundle

A bundle is one file with your view and the data in it. Anyone can open it, and you do not need to keep GW open.

1. Go to the place you want to show.
2. Choose **Main menu → Export bundle**, and press **Export**.
3. Send the `.gw.zip` file.

![The Export bundle window]({{ site.baseurl }}/assets/images/v2/export_bundle.png){: width="453" }

To see it, drop the file on a GW window or on the [web version of GW]({{ site.baseurl }}/app/), where it is read on
that computer and not uploaded. Keep it zipped.

- **It holds only what you choose:** the places in view and a little on each side, with the mates and split parts of
  those reads. Everywhere else is empty.
- **To send a list of calls for review,** choose **Every variant in the open variant files**.
- **It keeps your setup:** the theme, filters, sorting, tracks and labels.
- **Limits:** 50 Mb of sequence, 20,000 variants and 4 GB.

{: .warning }
**Anyone with the file can read the data in it,** with the names of the samples.

Safari unpacks zip files as it downloads them. If you end up with a folder, choose **Compress** in Finder and use the
zip that makes.

## A link to data on the web

If every file you have open came from an `https://` address, use the `web-link` command instead. It copies a link that
opens the same view in the [web version of GW]({{ site.baseurl }}/app/), and keeps working after you close GW.

Files on your own computer are left out, and so are addresses with a password or key in them. GW lists what it
left out. Try the link before you send it, as some websites do not let other pages read their files.

## Commands

```shell
share                        # open the Share window
share network                # share every open file with your network
share local                  # share with this computer only
share follow                 # let people follow your view; 'share follow off' to end it
share stop
export-bundle view.gw.zip    # save a bundle
gw view.gw.zip               # open one, from a terminal
```

## More

- [Sharing from a server]({{ site.baseurl }}/guide/sharing-servers.html): servers, clusters, scripts and Docker
- [Security]({{ site.baseurl }}/guide/sharing-security.html): passwords, the browser warning, certificates, and what people can see
- [Solving problems]({{ site.baseurl }}/guide/sharing-problems.html): when a link does not open, or a file cannot be shared
