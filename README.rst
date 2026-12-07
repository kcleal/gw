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

.. image:: include/resources/images/banner.png
    :align: center

🌐 Run GW in your browser (WASM, no install): `<https://kcleal.github.io/gw/app/>`_

▶️ Same, with a demo BAM preloaded: `<https://kcleal.github.io/gw/app/demo.html>`_


GW is a fast browser for genomic sequencing data (.bam/.cram format) used directly from the terminal. GW also
allows you to view and annotate variants from vcf/bcf files.

📖 Documentation: `<https://kcleal.github.io/gw/>`_ (v2 docs — v1 docs are archived `here <https://kcleal.github.io/gw/v1/>`_)

🐍 Python interface: `<https://github.com/kcleal/gwplot>`_

📄 Paper: `<https://www.nature.com/articles/s41592-025-02749-5>`_

.. note::
   **GW v2 is here.** New in v2: a point-and-click ImGui interface, GW in the web browser,
   undo/redo, resizable regions and panes, online genomes and data, an expanded command set, and a
   stable API with a remote viewer protocol. See the `release notes
   <https://github.com/kcleal/gw/releases>`_.



⚙️ Install
----------

Download GW from the `Releases page <https://github.com/kcleal/gw/releases/latest>`_:

- **macOS (Apple silicon):** ``gw_macos_m1.dmg``. Drag GW into Applications. GW is not notarized
  by Apple, so the first time you open it, allow it in **System Settings → Privacy & Security →
  Open Anyway**, or run ``xattr -dr com.apple.quarantine /Applications/gw.app``.
- **Linux (Debian/Ubuntu, x86-64):** the ``.deb`` package, installed with
  ``sudo apt install ./gw_*.deb``.
- **Windows:** the ``.exe`` (built with MSYS2 UCRT64).

Intel Macs and other platforms: build from source.

.. code-block:: shell

    conda create -y -n gw_env -c conda-forge glfw htslib ncurses
    conda activate gw_env
    git clone https://github.com/kcleal/gw.git
    cd gw && make prep
    CONDA_PREFIX=$(conda info --base) LDLIBS+="-lcrypto -lssl" make -j4

See the `install section of the documentation <https://kcleal.github.io/gw/install.html>`_ for
platform-specific details.

The conda and Homebrew packages still install GW v1.2.6 (see the `v1 install docs
<https://kcleal.github.io/gw/v1/install/Install.html>`_):

``conda install -c bioconda -c conda-forge gw``

``brew install kcleal/homebrew-gw/gw``



🚀 Quick Start
==============
Command line::

    # Start gw (drag and drop bams into window)
    gw hg38

    # View start of chr1
    gw hg38 -b your.bam -r chr1

    # Two regions, side-by-side
    gw hg38 -b your.bam -r chr1:1-20000 -r chr2:50000-60000

    # Multiple bams
    gw hg38 -b '*.bam' -r chr1
    gw hg38 -b b1.bam -b b2.bam -r chr1

    # Add a track BED/VCF/BCF/LABEL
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

    # View some png images
    gw -i "images/*.png"

    # Save some annotations
    gw hg38 -b your.bam -v var.vcf --labels Yes,No --out-labels labels.tsv


Here are a few GW commands (others are available). Access command box with ``:`` or ``/``::

    help              # help menu
    config            # open config file for editing
    chr1:1-20000      # Navigate to region
    add chr2:1-50000  # Append new region
    rm 1              # Region at column index 1 removed
    rm bam1           # Bam file at row index 1 removed
    mate              # Move view to mate of read
    mate add          # mate added in new view
    line              # Toggle vertical line
    ylim 100          # View depth increased to 100
    find QNAME        # Highlight all reads with qname==QNAME
    filter mapq >= 10 # Filer reads for mapq >= 10
    count             # Counts of all reads for each view point
    snapshot          # Save screenshot to .png
    man COMMAND       # manual for command


Sequencing data
---------------
To view a genomic region e.g. chr1:1-20000, supply an indexed reference genome and an alignment file (using -b option)::

    gw hg38 -b your.bam -r chr1:1-20000

.. image:: include/resources/images/chr1.png
    :align: center


Variant data
-------------
A variant file in .vcf/.bcf format can be opened in a GW window by either dragging-and-dropping or via the -v option::

    gw hg38.fa -b your.bam -v variants.vcf

.. image:: include/resources/images/tiles.png
    :align: center


Benchmark
=========

See test directory.


Issues and contributing
=======================
If you find bugs, or have feature requests please open an issue, or drop me an email clealk@cardiff.ac.uk.
GW is under active development, and we would welcome any contributions!
