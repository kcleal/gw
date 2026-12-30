---
title: Settings
layout: default
parent: User guide
nav_order: 8
description: Settings, configuration and themes in GW
---

# Settings and config
{: .no_toc }

Open **Main menu → Settings**. The sections — General, Genomes, Interaction, Labelling,
Navigation, Tracks, Thresholds and Keymap — apply changes immediately and save automatically; a
status message at the bottom reports any save failure. The one exception is `dimensions`, the
starting window size, which is used the next time GW starts.

You don't need to press `Enter`. Numbers and most text apply as you type. Paths, keys, label
choices, the label field and track label rules apply when you leave the field: tap or click
elsewhere, press `Tab`, switch tab, or close Settings. Clearing a number field leaves its
setting unchanged.

General groups its settings under headings such as Appearance, Reads and Tracks, by readable names. Point at
one for what it does and its key in the config file, which is also its name for the `set` command.

![The Settings dialog]({{ site.baseurl }}/assets/images/v2/settings.png)

The config file is `.gw.ini`, usually in your home directory or under `~/.config`. You can edit
it by hand — delete it and GW creates a fresh one on restart.

`dock_windows` (General) docks the Tools panel, the Variants table, the Circos plot and the
read, coverage, track and sequence popups on the right of the window when `true`, or opens them all as
floating windows when `false` (the default)
([Docked popups]({{ site.baseurl }}/guide/interface.html#docked-popups)). When GW starts with `-v`,
the Variants table and Circos plot are docked either way.

`hide_icons` (General) is `false` by default: a small faint arrow marks each place on the plot where
buttons open when you point at it (beside the names of files and tracks, at the top right of the reads,
and at the foot of the view, for the tab that makes it taller), and the variant step arrows stay on screen. Set it to
`true` for a cleaner plot, where these show only while the pointer is near them, or for the arrows,
moving.

`ui_scale` (General) is `auto` by default: the interface keeps its usual size in a window up to about
1600 x 950, and grows gently in a larger one, with more space in the bars and between tracks. Set a
number from 0.5 to 4 to fix the scale. `--scale` on the command line overrides it.

`system_font_size` (General) is `true` by default: text follows the size set in your desktop's
preferences (GNOME, KDE and GTK desktops on Linux, 'Text size' on Windows) or your browser's. Choosing
a `font_size`, or using the [font-size]({{ site.baseurl }}/guide/commands.html#font-size) command, turns it off.

`mouse_wheel` (Navigation) sets what the mouse wheel does. `zoom`, the default, zooms in and out.
`scroll` scrolls the reads of the alignment pane under the pointer, three rows a notch, or the rows
of a track that scrolls; at the top or foot of the reads, or away from the panes, it scrolls the
page. With `scroll`, hold `CTRL` and use the wheel to zoom.

Each section can also be opened from the command bar: `settings`, `general`, `genomes`,
`interaction`, `labelling`, `navigation`, `tracks`, `thresholds`, `keymap`.

`set NAME VALUE` changes one setting from the command bar and saves it, e.g. `set ylim 100`. Main
menu → Help → Settings lists them all: click a name to fill in its command with the present value.

`splice_cluster_eps` and `min_junction_reads` (General) set how [splice junctions]({{ site.baseurl }}/guide/tracks.html#splice-junctions)
are merged and how many reads one needs.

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
