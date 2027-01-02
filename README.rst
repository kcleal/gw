GW
==

|Build badge| |Generic badge| |Li badge| |Dl badge|

.. |Build badge| image:: https://github.com/kcleal/gw/actions/workflows/main.yml/badge.svg
   :target: https://github.com/kcleal/gw/actions/workflows/main.yml

.. |Generic badge| image:: https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg
   :target: http://bioconda.github.io/recipes/gw/README.html

.. |Li badge| image:: https://anaconda.org/bioconda/gw/badges/license.svg
   :target: https://github.com/kcleal/gw/blob/master/LICENSE.md

.. |Dl badge| image:: https://img.shields.io/conda/dn/bioconda/gw.svg
   :target: http://bioconda.github.io/recipes/gw/README.html

.. image:: docs/assets/images/v2/main_window.png
    :align: center
    :alt: GW showing a deletion, with the variant list and a Circos plot on the right

GW is a fast genome browser for sequencing data. It opens BAM/CRAM alignments, VCF/BCF variants
and annotation tracks (BED, GFF3/GTF, bigWig/bigBed, bedGraph and more), and lets you review and
label variants quickly. Use it through its point-and-click interface, through typed commands, or
from the command line to draw images without opening a window. GW runs on macOS, Linux and
Windows, and in the web browser.

🌐 Run GW in your browser (WASM, no install): `<https://kcleal.github.io/gw/app/>`_

▶️ Same, with a demo BAM preloaded: `<https://kcleal.github.io/gw/app/demo.html>`_

📖 Documentation: `<https://kcleal.github.io/gw/>`_ (v1 docs are `here <https://kcleal.github.io/gw/v1/>`_)

🐍 Python interface: `<https://github.com/kcleal/gwplot>`_

📄 Paper: `<https://www.nature.com/articles/s41592-025-02749-5>`_

What you can do
---------------

- Look at reads quickly, from single bases to whole chromosomes
- Review and label variants, one at a time or as image tiles
- See a whole variant file at once in a Circos plot
- Compare a sample's haplotypes with the human pangenome
- Share your data with a link that opens in a web browser
- Browse public genomes and UCSC tracks
- Make images from the command line, without a window

See the `release notes <https://github.com/kcleal/gw/releases>`_ for what is new.


⚙️ Install
----------

With conda (bioconda)::

    conda install -c bioconda -c conda-forge gw

With Homebrew::

    brew install kcleal/homebrew-gw/gw

Or download GW from the `Releases page <https://github.com/kcleal/gw/releases/latest>`_:

- **macOS (Apple silicon):** ``gw_macos_m1.dmg``. Drag GW into Applications. GW is not notarized
  by Apple, so the first time you open it, allow it in **System Settings → Privacy & Security →
  Open Anyway**, or run ``xattr -dr com.apple.quarantine /Applications/gw.app``.
- **Linux (Debian/Ubuntu, x86-64):** the ``.deb`` package, installed with
  ``sudo apt install ./gw_*.deb``.
- **Windows:** ``gw.exe``, which runs inside MSYS2. Install MSYS2 and GW's libraries first:
  see the step-by-step `Windows install guide <https://kcleal.github.io/gw/install.html#installing-on-windows>`_.

To build from source:

.. code-block:: shell

    conda create -y -n gw_env -c conda-forge glfw htslib ncurses openssl
    conda activate gw_env
    git clone https://github.com/kcleal/gw.git
    cd gw && make prep
    CONDA_PREFIX=$(conda info --base) LDLIBS+="-lcrypto -lssl" make -j4

See the `install section of the documentation <https://kcleal.github.io/gw/install.html>`_ for
platform-specific details.



🚀 Quick Start
==============
Run ``gw`` and pick a reference genome from the list, or give one on the command line. Then
drag-and-drop BAM, VCF or track files onto the window, or use **Main menu → Open file**. Drag to
pan, scroll to zoom, and click a read, the coverage or a feature to see its details. The
`Quickstart <https://kcleal.github.io/gw/quickstart.html>`_ walks through the interface.

Command line::

    # Start gw with the hg38 genome (drag and drop bams into the window)
    gw hg38

    # View start of chr1
    gw hg38 -b your.bam -r chr1

    # Two regions, side-by-side
    gw hg38 -b your.bam -r chr1:1-20000 -r chr2:50000-60000

    # Multiple bams
    gw hg38 -b '*.bam' -r chr1
    gw hg38 -b b1.bam -b b2.bam -r chr1

    # Add a track BED/GFF3/GTF/VCF/bigWig
    gw hg38 -b your.bam -r chr1 --track a.bed

    # png image to stdout
    gw hg38 -b your.bam -r chr1:1-20000 -n > out.png

    # Save pdf
    gw hg38 -b your.bam -r chr1:1-20000 -n --fmt pdf -f out.pdf

    # plot every chromosome in parallel
    gw t2t -t 24 -b your.bam -n --outdir chrom_plots

    # View VCF/BCF
    gw hg38 -b your.bam -v var.vcf

    # View VCF/BCF from stdin
    gw hg38 -b your.bam -v -

    # Share with a link that opens in a web browser
    gw hg38 -b your.bam --serve-network

    # View some png images
    gw -i "images/*.png"

    # Save some annotations
    gw hg38 -b your.bam -v var.vcf --labels Yes,No --out-labels labels.tsv

All options: ``gw --help``.

AI agents can use GW too, from the command line or in a web browser. See
`AI agents <https://kcleal.github.io/gw/guide/agents.html>`_.

Every action in the menus also has a command. Press ``/`` to open the command bar; the list of
commands narrows as you type. A few of them::

    help              # help menu
    chr1:1-20000      # Navigate to region
    add chr2:1-50000  # Append new region
    remove 1          # Region at column index 1 removed
    remove bam1       # Bam file at row index 1 removed
    mate              # Move view to mate of read
    mate add          # mate added in new view
    line              # Toggle vertical line
    ylim 100          # View depth increased to 100
    find QNAME        # Highlight all reads with qname==QNAME
    filter mapq >= 10 # Filter reads for mapq >= 10
    sort strand       # Sort reads by strand
    count             # Counts of all reads for each view point
    snapshot          # Save screenshot to .png
    settings          # Open the settings window
    man COMMAND       # manual for command

See `Commands <https://kcleal.github.io/gw/guide/commands.html>`_ for the full list.


Sequencing data
---------------
To view a genomic region e.g. chr1:1-20000, supply an indexed reference genome and an alignment file (using -b option)::

    gw hg38 -b your.bam -r chr1:1-20000

.. image:: docs/assets/images/v2/alignments.png
    :align: center
    :alt: Reads at a deletion, with discordant pairs joined by lines


Annotation tracks
-----------------
Tracks appear below the alignments. Open them with ``--track``, by drag-and-drop, or browse
online tracks for your genome from **Main menu → Tracks**::

    gw hg38 -b your.bam -r chr1:1-20000 --track repeats.bed

.. image:: docs/assets/images/v2/tracks.png
    :align: center
    :alt: Reads above gene and repeat tracks


Variant data
-------------
A variant file in .vcf/.bcf format can be opened in a GW window by either dragging-and-dropping or via the -v option.
The Variants panel lists every record, and the tile view shows many variants at once for quick review and labelling::

    gw hg38.fa -b your.bam -v variants.vcf

.. image:: docs/assets/images/v2/tiles.png
    :align: center
    :alt: Six variants shown as tiles, with the Variants panel on the right


Sharing
-------
**Main menu → Share** gives a link that opens your data in other people's web browsers. Each person gets a GW of their own,
and nothing is uploaded. On a server, use ``--serve-network``::

    gw hg38 -b your.bam --serve-network

To send a view as one file, use **Main menu → Export bundle**.
See `Sharing <https://kcleal.github.io/gw/guide/sharing.html>`_.

.. image:: docs/assets/images/v2/share_viewers.png
    :align: center
    :alt: Two people viewing the same shared files, each in their own web browser


Benchmark
=========

See test directory.


Issues and contributing
=======================
If you find bugs, or have feature requests please open an issue, or drop me an email clealk@cardiff.ac.uk.
GW is under active development, and we would welcome any contributions!
