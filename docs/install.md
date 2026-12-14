---
title: Install
layout: default
nav_order: 3
description: Install GW version 2, or build it from source
---

# Installing GW version 2
{: .no_toc }

## Downloads

Pre-built GW v2 packages are on the [Releases page](https://github.com/kcleal/gw/releases/latest):

| Platform | File | Install |
| -------- | ---- | ------- |
| macOS, Apple silicon | `gw_macos_m1.dmg` | Drag GW into Applications, then see [Opening the macOS app](#opening-the-macos-app) |
| Linux, Debian/Ubuntu x86-64 | `gw_*.deb` | `sudo apt install ./gw_*.deb` |
| Windows | `.exe` | Built with MSYS2 UCRT64 |

GW v2 is also packaged for conda and Homebrew:

```shell
conda install -c bioconda -c conda-forge gw
brew install kcleal/homebrew-gw/gw
```

Other platforms can [build from source](#build).

## Requirements

- C++17 compiler (clang or gcc)
- [htslib](https://github.com/samtools/htslib) and [GLFW3](http://www.glfw.org)
- `ncurses` (`ncursesw` on Windows/MSYS2), for the startup genome picker
- `pkg-config`
- ~4 GB disk for the Skia dependency (downloaded by `make prep`)

Easiest route — conda:

```shell
conda create -y -n gw_env -c conda-forge glfw htslib ncurses
conda activate gw_env
```

## Build

```shell
git clone https://github.com/kcleal/gw.git
cd gw
make prep   # downloads pre-built Skia (m143)
CONDA_PREFIX=$(conda info --base) LDLIBS+="-lcrypto -lssl" make -j4
```

Produces a single `gw` binary.

### macOS

Or with Homebrew:

```shell
brew install glfw htslib ncurses pkg-config
make prep && make -j4
```

On Apple Silicon you may need:

```shell
make -j4 LDFLAGS="-L/opt/homebrew/lib" CPPFLAGS="-I/opt/homebrew/include"
```

#### Opening the macOS app

If you have the `gw.app` desktop app (from a `.dmg`), drag it into Applications. GW is not notarized by Apple, so the
first time you open it macOS says *"Apple could not verify “gw.app” is free of malware"* and refuses to open it.
Allow it once, in either of these ways:

- **System Settings:** double-click GW and dismiss the warning (click Done, not Move to Bin). Open
  **System Settings → Privacy & Security**, scroll down to **Security**, and click **Open Anyway** next to the message
  about gw.app. Confirm with **Open Anyway** again (and your password or Touch ID). On macOS 15 (Sequoia) and later,
  Control-click → Open no longer skips this step.
- **Terminal:** remove the quarantine flag that macOS adds to downloads, then open GW normally:

```shell
xattr -dr com.apple.quarantine /Applications/gw.app
```

A `gw` binary you build yourself is not quarantined, so this only applies to the downloaded app.

### Linux

```shell
sudo apt-get install libglfw3-dev libhts-dev libncurses-dev pkg-config
make prep && make -j4
```

### Windows

Build under MSYS2 (UCRT64):

```shell
pacman -S mingw-w64-ucrt-x86_64-glfw mingw-w64-ucrt-x86_64-ncurses mingw-w64-ucrt-x86_64-htslib pkg-config
make prep && make -j4
```

## Make targets

| Target | Purpose |
| ------ | ------- |
| `make` | Build the `gw` binary |
| `make debug` | Debug build |
| `make shared` | Build `libgw` shared library |
| `make server` | Build `gw-server` (see the [viewer protocol]({{ site.baseurl }}/api/protocol.html)) |
| `make clean` | Remove objects |

## Verify

```shell
gw --version    # e.g. 2.0.1
gw hg38         # launch with the hg38 online genome
```

## Upgrading from v1

GW v2 reads the same `.gw.ini` config, sessions and file formats as v1. Note:

- The overlay UI has moved to ImGui — see [The interface]({{ site.baseurl }}/guide/interface.html)
- New commands are available — see [Commands]({{ site.baseurl }}/guide/commands.html)
- The v1 command-line options remain supported
