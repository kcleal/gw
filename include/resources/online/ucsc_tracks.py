"""Rebuild the curated UCSC tracks in catalogue.json (Tracks window → Browse).

Each genome lists tracks under UCSC's own group headings. For every track this
asks UCSC's /list/schema endpoint for its data file (bigBed/bigWig/VCF) or, for a
database table, its columns; then sends a HEAD request to the file for its size.
Tracks that UCSC no longer serves are reported and left out. Existing non-UCSC
entries in catalogue.json are kept. Run, then update_catalogue.py:

    python3 include/resources/online/ucsc_tracks.py
    python3 include/resources/online/update_catalogue.py
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://api.genome.ucsc.edu/list/schema?genome={g};track={t}"
DOWNLOAD = "https://hgdownload.soe.ucsc.edu"

# (group, track, name, url) — name/url only where UCSC's own label or file is unsuitable
TRACKS = {
    "hg38": [
        ("Mapping and Sequencing", "gc5BaseBw", "GC percent", "/gbdb/hg38/bbi/gc5BaseBw/gc5Base.bw"),
        ("Mapping and Sequencing", "gap", "Gaps", None),
        ("Mapping and Sequencing", "centromeres", "Centromeres", None),
        ("Mapping and Sequencing", "umap24", "Umap unique k24", None),
        ("Mapping and Sequencing", "umap100", "Umap unique k100", None),
        ("Mapping and Sequencing", "umap100Quantitative", "Umap multi-read k100", None),
        ("Mapping and Sequencing", "encBlacklist", "ENCODE blacklist v2", None),
        ("Mapping and Sequencing", "grcExclusions", "GRC exclusions", None),
        ("Mapping and Sequencing", "panmask151b", "Panmask easy regions (151 bp)", None),
        ("Mapping and Sequencing", "recomb1000GAvg", "Recombination rate (1000 Genomes)", None),
        ("Genes and Gene Predictions", "knownGene", None, None),
        ("Genes and Gene Predictions", "mane", "MANE Select", None),
        ("Genes and Gene Predictions", "ncbiRefSeqCurated", "NCBI RefSeq curated", None),
        ("Genes and Gene Predictions", "ncbiRefSeqSelect", "NCBI RefSeq Select", None),
        ("Genes and Gene Predictions", "hgnc", "HGNC genes", None),
        ("Genes and Gene Predictions", "ccdsGene", "CCDS", None),
        ("Genes and Gene Predictions", "tRNAs", "tRNA genes", None),
        ("Phenotype and Literature", "clinvarMain", "ClinVar SNVs and short variants", None),
        ("Phenotype and Literature", "clinvarCnv", "ClinVar CNVs", None),
        ("Phenotype and Literature", "genCC", "GenCC gene-disease", None),
        ("Phenotype and Literature", "geneReviews", "GeneReviews", None),
        ("Phenotype and Literature", "orphadata", "Orphanet", None),
        ("Phenotype and Literature", "gwasCatalog", "GWAS Catalog", None),
        ("Variation", "dbSnp155Common", "dbSNP 155 common", None),
        ("Variation", "gnomadStructuralVariants", "gnomAD v4.1 structural variants", None),
        ("Variation", "gnomadCopyNumberVariants", "gnomAD rare CNVs", None),
        ("Variation", "gnomadStr", "gnomAD STRs", None),
        ("Variation", "gnomadConstraint", "gnomAD mutational constraint", None),
        ("Variation", "lrSvAll", "Long-read SVs (all studies merged)", None),
        ("Regulation", "cCREregistry", "ENCODE4 cCREs", None),
        ("Regulation", "encodeCcreCombined", "ENCODE3 cCREs", None),
        ("Regulation", "cpgIslandExt", "CpG islands", None),
        ("Regulation", "vistaEnhancersBb", "VISTA enhancers", None),
        ("Regulation", "refSeqFuncElems", "RefSeq functional elements", None),
        ("Regulation", "TFrPeakClusters", "ENCODE TF peak clusters", None),
        ("mRNA and Expression", "encode4LongRnaTranscripts", "ENCODE4 long-read transcripts", None),
        ("Comparative Genomics", "phyloP100way", "PhyloP 100 vertebrates", "/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw"),
        ("Comparative Genomics", "phastCons100way", "PhastCons 100 vertebrates", "/goldenPath/hg38/phastCons100way/hg38.phastCons100way.bw"),
        ("Repeats", "rmsk", "RepeatMasker", None),
        ("Repeats", "simpleRepeat", "Simple repeats", None),
        ("Repeats", "microsat", "Microsatellites", None),
        ("Repeats", "genomicSuperDups", "Segmental duplications", None),
        ("Repeats", "nuMtSeq", "NuMTs", None),
    ],
    "hg19": [
        ("Mapping and Sequencing", "gap", "Gaps", None),
        ("Mapping and Sequencing", "encBlacklist", "ENCODE blacklist v2", None),
        ("Mapping and Sequencing", "wgEncodeDacMapabilityConsensusExcludable", "DAC excludable regions", None),
        ("Genes and Gene Predictions", "knownGene", None, None),
        ("Genes and Gene Predictions", "ncbiRefSeqCurated", "NCBI RefSeq curated", None),
        ("Genes and Gene Predictions", "ncbiRefSeqSelect", "NCBI RefSeq Select", None),
        ("Genes and Gene Predictions", "hgnc", "HGNC genes", None),
        ("Genes and Gene Predictions", "ccdsGene", "CCDS", None),
        ("Genes and Gene Predictions", "tRNAs", "tRNA genes", None),
        ("Phenotype and Literature", "clinvarMain", "ClinVar SNVs and short variants", None),
        ("Phenotype and Literature", "clinvarCnv", "ClinVar CNVs", None),
        ("Phenotype and Literature", "genCC", "GenCC gene-disease", None),
        ("Phenotype and Literature", "geneReviews", "GeneReviews", None),
        ("Phenotype and Literature", "orphadata", "Orphanet", None),
        ("Phenotype and Literature", "gwasCatalog", "GWAS Catalog", None),
        ("Variation", "dbSnp155Common", "dbSNP 155 common", None),
        ("Regulation", "cpgIslandExt", "CpG islands", None),
        ("Regulation", "vistaEnhancersBb", "VISTA enhancers", None),
        ("Comparative Genomics", "phyloP100way", "PhyloP 100 vertebrates", "/goldenPath/hg19/phyloP100way/hg19.100way.phyloP100way.bw"),
        ("Comparative Genomics", "phastCons100way", "PhastCons 100 vertebrates", "/goldenPath/hg19/phastCons100way/hg19.100way.phastCons.bw"),
        ("Repeats", "rmsk", "RepeatMasker", None),
        ("Repeats", "simpleRepeat", "Simple repeats", None),
        ("Repeats", "microsat", "Microsatellites", None),
        ("Repeats", "genomicSuperDups", "Segmental duplications", None),
    ],
    "hs1": [
        ("Mapping and Sequencing", "assembly", "Assembly", None),
        ("Mapping and Sequencing", "gc5Base", "GC percent", "/gbdb/hs1/bbi/gc5Base.bw"),
        ("Mapping and Sequencing", "censat", "Centromeric satellites", None),
        ("Mapping and Sequencing", "rdnaModel", "rDNA models", None),
        ("Mapping and Sequencing", "umap24", "Umap unique k24", None),
        ("Mapping and Sequencing", "umap100", "Umap unique k100", None),
        ("Mapping and Sequencing", "alldifficultregions", "GIAB difficult regions", None),
        ("Mapping and Sequencing", "alllowmapandsegdupregions", "GIAB low mappability + segdups", None),
        ("Genes and Gene Predictions", "catLiftOffGenesV1", "CAT/Liftoff genes", None),
        ("Genes and Gene Predictions", "ncbiRefSeqCurated", "NCBI RefSeq curated", None),
        ("Genes and Gene Predictions", "ncbiRefSeq", "NCBI RefSeq all", None),
        ("Phenotype and Literature", "clinVar20220313", "ClinVar (2022-03-13)", "/gbdb/hs1/clinVar20220313/chm13v2.0_ClinVar20220313.vcf.gz"),
        ("Variation", "dbSNP155", "dbSNP 155", "/gbdb/hs1/dbSNP155/chm13v2.0_dbSNPv155.vcf.gz"),
        ("Variation", "hprc2v21Sv", "HPRC v2.1 SVs", None),
        ("Regulation", "cpgIslandExt", "CpG islands", None),
        ("Comparative Genomics", "hgUniqueHg38", "CHM13 sequence absent from hg38", None),
        ("Comparative Genomics", "hgUniquehg19", "CHM13 sequence absent from hg19", None),
        ("Repeats", "t2tRepeatMasker", "RepeatMasker", None),
        ("Repeats", "simpleRepeat", "Simple repeats", None),
        ("Repeats", "sedefSegDups", "Segmental duplications (SEDEF)", None),
    ],
}

BIG_FORMATS = {"bigWig": "bigwig", "vcfTabix": "vcf.gz"}
AGENT = {"User-Agent": "gw-catalogue-builder"}


def get_json(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=60) as r:
        return json.loads(r.read())


def size_of(url):
    request = urllib.request.Request(url, method="HEAD", headers=AGENT)
    with urllib.request.urlopen(request, timeout=60) as r:
        return int(r.headers.get("Content-Length", -1))


def plain(text):
    out, tag = [], False
    for c in text or "":
        if c == "<":
            tag = True
        elif c == ">":
            tag = False
        elif not tag:
            out.append(c)
    return "".join(out).strip()


def resolve(genome, group, track, name, url):
    try:
        meta = get_json(API.format(g=genome, t=urllib.parse.quote(track)))
    except Exception:
        if not url:  # without metadata only a given file path will do
            raise
        meta = {}
    kind = (meta.get("type") or "").split(" ")[0]
    if not kind and url and url.endswith(".vcf.gz"):
        kind = "vcfTabix"
    label = name or meta.get("shortLabel") or track
    entry = {"id": f"ucsc:{genome}:{track}", "name": label, "assembly": genome, "group": group,
             "source": "UCSC", "provider": "ucsc", "providerId": track,
             "description": plain(meta.get("longLabel", "")), "category": "track"}
    big = url or meta.get("bigDataUrl", "")
    if big:
        if big.startswith("/"):
            big = DOWNLOAD + big
        entry["url"] = big
        entry["format"] = "bigwig" if big.endswith((".bw", ".bigWig")) else BIG_FORMATS.get(kind, "bigbed")
        if entry["format"] == "vcf.gz":
            entry["category"] = "variant"
    else:
        columns = [c["name"] for c in meta.get("columnTypes", [])]
        have = set(columns)
        ok = "chrom" in have or "genoName" in have
        ok = ok and ({"chromStart", "chromEnd"} <= have or {"txStart", "txEnd"} <= have or {"genoStart", "genoEnd"} <= have)
        if not ok:
            raise RuntimeError(f"table has no intervals ({kind})")
        entry["format"] = "ucsc-table"
        entry["tableColumns"] = ",".join(columns)
        entry["url"] = f"{DOWNLOAD}/goldenPath/{genome}/database/{track}.txt.gz"
    entry["sizeBytes"] = size_of(entry["url"])
    if entry["sizeBytes"] < 0 and entry["format"] == "ucsc-table":
        raise RuntimeError("table dump has no size")
    return entry


def main():
    path = Path(__file__).resolve().parent / "catalogue.json"
    catalogue = json.loads(path.read_text())
    kept = [e for e in catalogue["entries"] if e.get("provider") != "ucsc"]
    built, failed = [], []
    for genome, tracks in TRACKS.items():
        for group, track, name, url in tracks:
            try:
                built.append(resolve(genome, group, track, name, url))
                e = built[-1]
                print(f"ok   {genome:<5} {track:<36} {e['format']:<10} {e['sizeBytes']:>12}", flush=True)
            except Exception as error:  # report, skip
                failed.append((genome, track, str(error)))
                print(f"FAIL {genome:<5} {track:<36} {error}", flush=True)
            time.sleep(1.0)  # UCSC asks for at most one API request per second
    catalogue["entries"] = kept + built
    path.write_text(json.dumps(catalogue, indent=2) + "\n")
    print(f"{len(built)} tracks written, {len(failed)} skipped")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
