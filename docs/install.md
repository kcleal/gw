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
| Linux, Debian/Ubuntu x86-64 | [`gw_amd64.deb`](https://github.com/kcleal/gw/releases/latest/download/gw_amd64.deb) | `sudo apt install ./gw_amd64.deb` |
| Windows 10 or 11, x86-64 | `gw.exe` | Needs MSYS2 first: follow [Installing on Windows](#installing-on-windows) |

GW v2 is also packaged for conda and Homebrew:

```shell
conda install -c bioconda -c conda-forge gw
brew install kcleal/homebrew-gw/gw
```

Other platforms can [build from source](#build), or run GW in a
[Docker container]({{ site.baseurl }}/guide/sharing-servers.html#docker) and view it in a web browser.

To try GW without installing anything, use the [web version](https://kcleal.github.io/gw/app/), or
the same [with a demo BAM file loaded](https://kcleal.github.io/gw/app/demo.html).

## Opening the macOS app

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

## Installing on Windows

On Windows, GW runs inside **MSYS2**, a free collection of open-source tools and libraries for
Windows. `gw.exe` on its own will **not** start: it needs libraries (`.dll` files) that MSYS2
provides. Double-clicking it straight from your Downloads folder gives an error that a `.dll` file
was not found. Installing takes about ten minutes and is done once.

### 1. Install MSYS2

1. Go to [www.msys2.org](https://www.msys2.org) and download the installer, under
   **Installation** (a file named like `msys2-x86_64-20250221.exe`).
2. Run it and keep the suggested install folder, `C:\msys64`. The steps below assume it.
3. At the end, untick **Run MSYS2 now** and click **Finish**.

### 2. Open the MSYS2 UCRT64 window

Open the Start menu, type **UCRT64**, and click **MSYS2 UCRT64**. A black terminal window opens.
Use this one for GW: the Start menu also has **MSYS2 MSYS**, **MSYS2 MINGW64** and others, which
won't work. The window's title and the prompt both say `UCRT64`.

To paste a command into this window, press **Shift+Insert** or right-click and choose **Paste**
(Ctrl+V does not paste here). Press **Enter** to run it, and type `Y` then Enter when it asks
`Proceed with installation? [Y/n]`.

### 3. Install the libraries GW uses

First bring MSYS2 up to date:

```shell
pacman -Syu
```

If it says the window must be closed, close it, open **MSYS2 UCRT64** again from the Start menu,
and run `pacman -Syu` once more. Then install GW's libraries:

```shell
pacman -S --needed mingw-w64-ucrt-x86_64-skia mingw-w64-ucrt-x86_64-glfw mingw-w64-ucrt-x86_64-htslib mingw-w64-ucrt-x86_64-curl mingw-w64-ucrt-x86_64-ncurses
```

### 4. Put gw.exe next to those libraries

Download `gw.exe` from the [Releases page](https://github.com/kcleal/gw/releases/latest) into your
**Downloads** folder. Then, in the MSYS2 UCRT64 window, move it into MSYS2's program folder,
`C:\msys64\ucrt64\bin`, where the libraries are:

```shell
mv "/c/Users/$USERNAME/Downloads/gw.exe" /ucrt64/bin/
```

You can instead drag `gw.exe` into `C:\msys64\ucrt64\bin` with File Explorer. Either way, check it
is in place:

```shell
gw --version
```

which prints the version, for example `2.1.0`.

### 5. Start GW

In the MSYS2 UCRT64 window, type

```shell
gw
```

GW's window opens and asks which genome to use. Pick one from the list, or type `gw hg38` instead to go
straight to the hg38 human genome (it is read over the internet, so nothing large is downloaded). To look at your own data, use **Open** in the menu at the top left, or drag
BAM, CRAM, VCF or BED files from File Explorer onto GW's window.

You can also name files when starting GW. In the MSYS2 window, a Windows path such as
`C:\Users\Sam\Desktop\sample.bam` is written `/c/Users/Sam/Desktop/sample.bam`, or type the start of
the command and drag the file from File Explorer into the MSYS2 window to fill in its path:

```shell
gw hg38 -b /c/Users/Sam/Desktop/sample.bam
```

Each time you want GW, open **MSYS2 UCRT64** from the Start menu and type `gw`. Your settings are kept
in `C:\Users\<your name>\.config\.gw.ini`.

### Updating GW on Windows

Run `pacman -Syu` in the MSYS2 UCRT64 window, download the new `gw.exe`, and move it into
`C:\msys64\ucrt64\bin` as in step 4, replacing the old one. If GW stops starting after an MSYS2
update, with an error about a missing `.dll` file, update both: the newest `gw.exe` is built
against the newest MSYS2 libraries.

### If something goes wrong

| What you see | What to do |
| ------------ | ---------- |
| `gw: command not found` | Check you are in the **MSYS2 UCRT64** window, not another MSYS2 window, and that `gw.exe` is in `C:\msys64\ucrt64\bin` (step 4) |
| An error that a `.dll` file was not found | Run the `pacman -S` command in step 3 again, then `pacman -Syu`. If it still happens, download the newest `gw.exe` |
| `gw --version` prints 1.2.6 | That is the older GW v1, from MSYS2's own `gw` package or the `gw-windows-installer.vbs` script on the Releases page. Remove it with `pacman -R mingw-w64-ucrt-x86_64-gw`, then repeat step 4 |
| Windows says it protected your PC, or blocks `gw.exe` | `gw.exe` is not signed. Right-click it in File Explorer, choose **Properties**, tick **Unblock** if shown, and click OK |

### Windows Subsystem for Linux

If you already use the Windows Subsystem for Linux (WSL) with Ubuntu, you can instead install the
Linux `.deb` package inside it (`sudo apt install ./gw_amd64.deb`). Windows 11 shows GW's window
directly; Windows 10 needs an X server.

## Building from source

You need:

- C++17 compiler (clang or gcc)
- [htslib](https://github.com/samtools/htslib) and [GLFW3](http://www.glfw.org)
- `ncurses` (`ncursesw` on Windows/MSYS2)
- OpenSSL 3 or later, to encrypt [shared links]({{ site.baseurl }}/guide/sharing.html). GW builds without it, and then shares without encryption
- `pkg-config`
- ~4 GB disk for the Skia dependency (downloaded by `make prep`)

Easiest route — conda:

```shell
conda create -y -n gw_env -c conda-forge glfw htslib ncurses openssl
conda activate gw_env
```

### Get the code and build
{: #build }

```shell
git clone https://github.com/kcleal/gw.git
cd gw
make prep   # downloads pre-built Skia (m143)
CONDA_PREFIX=$(conda info --base) LDLIBS+="-lcrypto -lssl" make -j4
```

Produces a single `gw` binary.

### On macOS

With Homebrew:

```shell
brew install glfw htslib ncurses openssl@3 pkg-config
make prep && make -j4
```

On Apple Silicon you may need:

```shell
make -j4 LDFLAGS="-L/opt/homebrew/lib" CPPFLAGS="-I/opt/homebrew/include"
```

### On Linux

```shell
sudo apt-get install libglfw3-dev libhts-dev libncurses-dev libssl-dev pkg-config
make prep && make -j4
```

### On Windows

Build in the **MSYS2 UCRT64** window (see [Installing on Windows](#installing-on-windows) for setting
up MSYS2). On Windows, GW uses MSYS2's own Skia, so `make prep` is not needed. `make viewer-prep` downloads
the web version of GW that `gw --serve-network` and the Share window use:

```shell
pacman -S --needed git make mingw-w64-ucrt-x86_64-toolchain mingw-w64-ucrt-x86_64-pkg-config mingw-w64-ucrt-x86_64-skia mingw-w64-ucrt-x86_64-glfw mingw-w64-ucrt-x86_64-htslib mingw-w64-ucrt-x86_64-curl mingw-w64-ucrt-x86_64-ncurses
git clone https://github.com/kcleal/gw.git
cd gw
make viewer-prep
make -j4
```

This makes `gw.exe` in the `gw` folder; run it from the same window with `./gw.exe`.

### Make targets

| Target | Purpose |
| ------ | ------- |
| `make` | Build the `gw` binary |
| `make debug` | Debug build |
| `make shared` | Build `libgw` shared library |
| `make server` | Build `gw-server` (see the [viewer protocol]({{ site.baseurl }}/api/protocol.html)) |
| `make clean` | Remove objects |

## Verify

```shell
gw --version    # e.g. 2.1.0
gw hg38         # launch with the hg38 online genome
```

## Upgrading from v1

GW v2 reads the same `.gw.ini` config, sessions and file formats as v1. Note:

- GW now has menus and panels for everything — see [The interface]({{ site.baseurl }}/guide/interface.html)
- New commands are available — see [Commands]({{ site.baseurl }}/guide/commands.html)
- The v1 command-line options remain supported
