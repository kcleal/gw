---
title: Settings
layout: default
parent: User guide
nav_order: 10
description: Settings, configuration and themes in GW
---

# Settings and config
{: .no_toc }

Open **Main menu → Settings**. Changes apply as you make them and save by themselves. Settings marked *next start* need
GW to be restarted. Point at a setting for what it does.

![The Settings window]({{ site.baseurl }}/assets/images/v2/settings.png)

Three ways to change the same settings:

- **The Settings window**
- **The command bar:** `set NAME VALUE`, e.g. `set ylim 100`. `set` alone lists them all
- **The config file:** `.gw.ini`, in your home folder or in `.config` there. The path is at the top of the Settings window. Delete
  the file and GW makes a new one

## Settings worth knowing

| Setting | Name | What it does |
|---------|------|--------------|
| Theme | `theme` | `dark`, `igv`, `slate`, `tide`, `frost`, `okabe`, `okabe-light`, or [your own](#custom-themes-and-color-palettes). The two `okabe` themes are safe for colour blindness |
| Interface scale | `ui_scale` | `auto` grows the interface in a large window. A number from 0.5 to 4 fixes it |
| Text size | `font_size` | Follows your desktop's text size until you choose one |
| File and track names | `data_labels` | Shows the name of each file on the plot |
| Dock side panels | `dock_windows` | Starts with Tools and the popups docked on the right, rather than floating |
| Hide buttons until near | `hide_icons` | Gives a cleaner plot, without the small arrows that mark hidden buttons |
| Rows of reads | `ylim` | The most rows drawn for each file |
| Mouse wheel | `mouse_wheel` | `zoom`, or `scroll` to scroll the reads. With `scroll`, `CTRL` and the wheel zooms |
| Reads needed, Merge ends within | `min_junction_reads`, `splice_cluster_eps` | How [splice junctions]({{ site.baseurl }}/guide/tracks.html#splice-junctions) are counted and merged |

## Reference genomes

A reference genome is a unique genome-tag (e.g. `hg19`, `t2t`) plus a local or online FASTA path.
Always use a local file for best performance. Genomes can be selected in three ways:

- **Startup chooser** — when GW starts without a reference, a Reference genome chooser opens in
  the window.
- **Menus** — Settings → Genomes (`+`, tag, path), or Main menu → Open file → Online file.
- **Config file** — the `[genomes]` section of `.gw.ini`, or `load genome hg38` in the command box.

## Custom themes and color palettes

Open the custom theme settings and enable **Use custom colors**. Create your own color palettes:
select a saved theme, or enter a **Name** and click **New**/**Duplicate**. Each theme has an `igv`,
`dark`, `slate`, `tide`, `frost`, `okabe` or `okabe-light` base. Saved themes appear in Settings → General and via the `theme <name>`
command (names can contain spaces).

Click a swatch to open the colour picker and build a palette — backgrounds, reads, nucleotides,
coverage, tracks, text, highlights, base modifications and translation colors are all adjustable.
A live preview updates as you edit.

Themes live in `.gw.theme.json` beside `.gw.ini`, using gwplot palette names and
`[alpha, red, green, blue]` arrays (0–255); only overridden colours are saved:

```json
{
  "version": 1,
  "themes": [
    {"name": "Ocean", "base": "dark", "colors": {"BACKGROUND": [255, 20, 30, 45]}}
  ]
}
```

Copy the JSON to share themes; **Reload JSON** reads external changes. Legacy gwplot colour maps
load as a theme called **Custom**.

## Default tracks

Default tracks (loaded automatically at startup) are set in Settings → Tracks.
