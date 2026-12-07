---
title: Remote access
layout: default
parent: User guide
nav_order: 7
description: Remote data access, online genomes and embedding GW
---

# Remote access and online data
{: .no_toc }

## Online genomes and files

GW loads online reference genomes directly — when GW starts without a reference, the Reference
genome chooser lists them. **Main menu → Open file → Online file** browses the same catalogue
along with online data, and can download files into a session.

The `online` command prints links for the current region in online genome browsers:

```shell
online        # using the loaded genome tag
online hg19
```

## UCSC tables

The online files dialog (**Main menu → Open file → Online file**) includes a **Search UCSC** interface. Enter an
assembly (e.g. `hg38`) and a search term to query UCSC table tracks directly:

- Matching tracks are listed with their name, assembly and description
- Select a track and click **Download** to fetch it as a local BED file, which GW then draws as a
  track
- Some results are only available as a raw table dump — these download but cannot be drawn

This is the quickest way to pull annotation tracks (genes, repeats, regulatory features and more)
from UCSC into a GW session without leaving the app.

## Direct remote data access

GW reads remote data over HTTP/HTTPS or FTP. Provide full URLs:

```shell
gw https://example.org/ref.fa -b https://example.org/your.bam -r chr1
```

## Secure access

For data behind SSH authentication:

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
on), enlarge the whole interface with `--scale`, from 0.5 to 4:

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

## Comparison

| Method | Performance | Setup | Best for |
|--------|-------------|-------|----------|
| SSHFS | Good | Low | Direct file access |
| X11 | Fair | Low | Quick access, Linux-to-Linux |
| Xpra | Excellent | Medium | Regular remote usage |
| VNC | Good | High | Full desktop |

## Embedding GW in web apps (v2)

GW v2 adds a versioned remote [viewer protocol]({{ site.baseurl }}/api/protocol.html) (JSON over
HTTP/WebSocket) with a WASM build of the renderer — embed GW views in web apps and drive them
remotely, no X11 or VNC needed. See [API & integrations]({{ site.baseurl }}/api/).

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
