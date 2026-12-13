# Online files

Native GW and the full client-side WASM build share **Open → Local file / Online
file**. Local file retains each platform's existing picker. Online file opens a
file at a web address: its kind (reference, alignment, track, variant) follows
from the file name, recent addresses are kept in `.gw.ini`, index paths are
discovered automatically and overrides sit under **Configure paths**. Variant
browser and Annotation track are independent checkboxes, so a VCF can be opened
in both modes. The remote-rendered WASM UI leaves online opening to its hosting
application.

Annotation tracks are browsed in **Main menu → Tracks**, under UCSC's track
groups, for the open genome. Catalogue entries with a `group` are listed there;
other non-reference entries appear under *Example data*.

The bundled catalogue is compiled into GW, so native installations do not need
an extra resource directory. Edit `catalogue.json`, then run
`python3 include/resources/online/update_catalogue.py`; commit both JSON and `.inc`.

## Curated UCSC tracks

`ucsc_tracks.py` lists, per genome (hg38, hg19, hs1), the UCSC tracks offered in
the Tracks window and the group each sits under. It asks UCSC's `/list/schema`
endpoint for each track's file (bigBed, bigWig, indexed VCF) or, for database
tables, the columns; sends a HEAD request for the size; and rewrites the
`provider: "ucsc"` entries of `catalogue.json`, leaving others alone. A track
UCSC no longer serves is reported and skipped. Re-run it, then
`update_catalogue.py`, to refresh the list:

```sh
python3 include/resources/online/ucsc_tracks.py
python3 include/resources/online/update_catalogue.py
```

Database tables (`format: "ucsc-table"`) are fetched from UCSC's bulk-download
server the first time they are ticked and converted to BED in `gw_downloads`
beside `.gw.ini` (`<assembly>.<track>.bed`); later they open from there.
Gene tables keep exon blocks and coding intervals; RepeatMasker keeps the repeat
name.

## Searching UCSC

**More UCSC tracks** in the Tracks window searches UCSC's targeted `/search`
endpoint restricted to `trackDb` for the open genome; it does not download the
enormous whole-assembly `/list/tracks` response. Up to 300 matches are listed.
Ticking a result resolves its `/list/schema` metadata to an indexed file or a
table, then opens it as above. Track groups and tables without intervals report
why they cannot be drawn. One search request is sent at a time, at most one per
second. UCSC metadata can contain duplicate settings; the provider adapter
accepts those while GW's catalogue parser still rejects duplicate keys.

Selecting an unknown-sized non-indexed file in Online file triggers a cached
background HEAD request; no body is downloaded to measure its size. The optional
catalogue `sizeBytes` field can provide a known size directly.

## Lab catalogues

The internal catalogue format follows [schema.json](schema.json). Provider
adapters and future deployment configuration can supply entries in this format;
custom catalogue management is intentionally absent from the everyday picker:

```json
{
  "version": 1,
  "entries": [{
    "id": "lab:hg002-bam",
    "name": "HG002 PacBio",
    "category": "alignment",
    "assembly": "GRCh38",
    "sample": "HG002",
    "technology": "PacBio CCS",
    "format": "bam",
    "url": "https://example.org/HG002.bam",
    "indexURL": "https://example.org/HG002.bam.bai",
    "source": "Example lab",
    "release": "2026-01",
    "attribution": "Dataset citation / terms"
  }]
}
```

Categories are `reference`, `alignment`, `track`, `variant`. IDs must be unique.
Other optional fields: `compressedIndexURL` (BGZF FASTA GZI), `regionsURL`
(confident-region BED), `locus` (initial GW region), and `bundle` (an array of
resource IDs from the catalogue). Bundle members open reference first. The
bundled HG002 alignment offers a complete GRCh38 reference/alignment/benchmark
VCF/confident-region bundle. All headers and indexes are checked before opening
any member. Assembly checks accept `chr1`/`1` and `chrM`/`MT` aliases and compare
available contig lengths; they are not a liftover or sequence-identity test.
Changing the online reference is always allowed, including when existing
alignments have different contig lengths. The view is clamped to a valid
reference chromosome (using an alias or first chromosome if needed). Local
BAM/CRAM files without the resulting exact chromosome names are closed; their
associated intron tracks are removed as well.

IGV genome JSON arrays are also accepted, including `fastaURL`, `indexURL`, and
`compressedIndexURL`. The current IGV/Broad list loads automatically in the
background and appears directly in Reference genome → Catalogue.
Known retired hg19/hg38 GenePattern URLs are mapped to their public IGV mirrors.

Without an explicit index, GW tries conventional `.fai`, `.bai` (including
`reads.bai`), `.csi`, `.crai`, and `.tbi` names. It never builds online indexes.
An explicit index is preserved separately from the data URL; existing GW API
signatures remain unchanged.

## Browser transport

`deps/wasm/online-files.mjs` mounts remote files in the same read-only filesystem
adapter as browser-local Files. Data enters WASM only as requested. Each source
uses 256 KiB pages with an 8 MiB LRU cache. Range requests must return HTTP 206
with a valid, exposed `Content-Range`; a 200 response is cancelled, not downloaded.
CORS must permit GET plus Range and preferably expose Content-Range (and ETag).
For hosts such as UCSC that hide Content-Range, a successful HEAD with the total
Content-Length plus an exact partial Content-Length is also accepted.
A missing index, blocked CORS, truncated range, changed file or timeout produces
an error. Unindexed text annotations are limited to 16 MiB in the browser;
FASTA/BAM/BGZF/bigBed/bigWig remain regional. Indexes up to 64 MiB are prepared once, using up to four parallel 1 MiB range
requests, before GW starts reading. Preparing them outside Asyncify keeps the
UI responsive and avoids repeatedly fetching an index during header validation
and reopening. Small unindexed text annotations (up to 16 MiB) are likewise prepared before
GW scans them. Large indexed genomic data remains lazy.

Native discovery and preflight run in a worker; native HTSlib/libBigWig readers
handle data access. Browser fetching is asynchronous; the existing main-loop
command queue runs HTSlib validation and loading, so DOM callbacks cannot reenter
an active Asyncify read. Cancel/ESC cancels file preparation and browser range requests
before committing a load; the final installation of validated resources is not
interruptible. Native preflight cancellation discards its result when the
current reader finishes.

Catalogue metadata is descriptive, not a licence grant. Provider terms and
availability still apply. UCSC hub discovery and repository-wide searches are
future extensions; this version uses curated, directly addressable files.

## Checks

- `make test-ui`: catalogue round trips, explicit indexes and contig checks,
  alongside existing rendering/interaction regressions.
- `node test/test_wasm_online_files.mjs`: bounded range/cache/error/cancel and
  HEAD-only size checks.
- Add the compiled `test_wasm_local_io.c` HTSlib fixture path as an argument to
  that Node test to exercise real WASM HTSlib reads through the HTTP adapter.

Catalogue-only WASM exception regression:

```sh
em++ -std=c++17 -O2 -fexceptions -Isrc test/test_wasm_online_catalogue.cpp \
  src/online/online_catalogue.cpp -sMODULARIZE=1 -sEXPORT_ES6=1 -sENVIRONMENT=node \
  -sEXPORTED_FUNCTIONS=_catalogue_count,_bundle_count \
  -sEXPORTED_RUNTIME_METHODS=ccall -o /tmp/gw-online-catalogue.mjs
node test/test_wasm_online_catalogue.mjs /tmp/gw-online-catalogue.mjs
```

Provider tests (no renderer or network required):

```sh
c++ -std=c++17 -Isrc test/test_online_providers.cpp src/online/online_catalogue.cpp \
  -o /tmp/gw-test-online-providers
/tmp/gw-test-online-providers
```

Optional arguments are saved UCSC hg38 search and `ncbiRefSeqOther` schema JSON
responses, to validate against real provider metadata.

UCSC database tables remain visible and downloadable. Tables with chromosome,
start/end coordinates are converted to BED; genePred exon blocks become BED12.
Other schemas download as raw compressed TSV without automatic opening. Composite
track groups have no individual data file. Full downloads use UCSC's database dump
server, avoiding REST record limits. Files are saved at the top of `gw_downloads`;
name collisions receive numeric suffixes.
