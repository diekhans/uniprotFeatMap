"""
Configuration for the hg38 UniProt annotation build.

This directory is the whole application: this file and the Snakefile.  Products
go to the build directory the pipeline is run from, which is adjacent to
uniprotFeatMap, not into the source tree.

Apes are added by appending to ASSEMBLIES and adding their (asm, gs, annots,
src) entries to PRODUCTS.
"""
from annotpipe import compressed_or_plain
from annotpipe.assemblies import Assembly, AssemblyCatalog
from annotpipe.genesets import GenesetDef, GenesetKind, GenesetRegistry
from annotpipe.paths import PathSpec

##
# upstream data, copied into data/ by the refresh rules.  Nothing in the build
# DAG reads these paths, so a new otto drop does not invalidate the build.
##
uniprot_tab_dir = "/hive/data/outside/otto/uniprot/tab"
gencode_import_dir = "/hive/data/genomes/hg38/bed/gencodeV47/hgcImport/data"

##
# processes the decorator stage forks; it is the /hive-heavy one
##
deco_threads = 16

##
# batch system options for the protein alignment stage, passed through to
# uniprotProteinTranscriptAlign.  Empty selects the tool's default, parasol.
##
align_batch_opts = ""

##
# assemblies.  native means a per-taxid UniProt drop exists, which otto produces
# only for human and mouse.
##
hg38 = Assembly("hg38", "hg38", "hg38", "human", "Homo sapiens", "9606", 0,
                native=True,
                twobit="/hive/data/genomes/hg38/hg38.2bit",
                chrom_sizes="/hive/data/genomes/hg38/chrom.sizes")

ASSEMBLIES = AssemblyCatalog([hg38])

P = PathSpec()

GENESETS = GenesetRegistry([
    GenesetDef("gencodeV47", GenesetKind.gencode, hg38, gencode_import_dir),
])

##
# what to build: (asm, gs, annots, src).  src == asm is native mapping.
#
# SwissProt only.  TrEMBL is computational rather than curated, and for human it
# adds more noise than value.  It stays in the annotation source registry, so a
# project that wants it adds "trembl" here and nothing else changes.
##
PRODUCTS = [(hg38.name, "gencodeV47", annots, hg38.name)
            for annots in ("swissprot",)]

def taxid_of(asm):
    "taxon id of the UniProt division files an assembly's annotations come from"
    return ASSEMBLIES.get(asm).taxid

def geneset_of(asm):
    "the geneset built for an assembly; one each for now"
    genesets = GENESETS.for_assembly(ASSEMBLIES.get(asm))
    if len(genesets) != 1:
        raise Exception(f"expected exactly one geneset for '{asm}', found {len(genesets)}")
    return genesets[0]

def src_geneset(src):
    "geneset whose protein alignments a source assembly's annotations were mapped through"
    return geneset_of(src).name

##
# product lists.  rule all must request every leaf, since snakemake prunes a job
# whose outputs exist and a missing input of a pruned job does not un-prune it.
##
def _geneset_pairs():
    return sorted({(asm, gs) for asm, gs, _, _ in PRODUCTS} |
                  {(src, src_geneset(src)) for _, _, _, src in PRODUCTS})

def all_geneset_products():
    "every geneset product, for the target genesets and the source genesets"
    products = (P.rna_gp, P.rna_psl, P.rna_fa)
    return [product(asm=asm, gs=gs)
            for asm, gs in _geneset_pairs() for product in products]

def all_paired_psls():
    return sorted({P.paired_psl(asm=src, gs=src_geneset(src), annots=annots)
                   for _, _, annots, src in PRODUCTS})

def all_mapped_psls():
    return [P.mapped_psl(asm=asm, gs=gs, annots=annots, src=src)
            for asm, gs, annots, src in PRODUCTS]

def deco_beds_of(asm, gs):
    "decorator BEDs for one assembly and geneset, over all sources"
    return [P.deco_bed(asm=a, gs=g, annots=annots, src=src)
            for a, g, annots, src in PRODUCTS if (a == asm) and (g == gs)]

def all_deco_beds():
    return [P.deco_bed(asm=asm, gs=gs, annots=annots, src=src)
            for asm, gs, annots, src in PRODUCTS]

def all_merged_beds():
    """merged BEDs, only where there is more than one source to merge: with a
    single source the merge would be a byte-identical copy of it"""
    pairs = sorted({(asm, gs) for asm, gs, _, _ in PRODUCTS})
    return [P.deco_merged_bed(asm=asm, gs=gs) for asm, gs in pairs
            if len(deco_beds_of(asm, gs)) > 1]

def snapshot_specs():
    "(upstream, snapshot) pairs the refresh_inputs target recopies"
    specs = []
    for annots, taxid in sorted({(a, taxid_of(src)) for _, _, a, src in PRODUCTS}):
        for ext, product in (("tab", P.uniprot_meta), ("annots.tab", P.uniprot_annots)):
            specs.append((compressed_or_plain(f"{uniprot_tab_dir}/{annots}.{taxid}.{ext}"),
                          product(annots=annots, taxid=taxid)))
        specs.append((f"{uniprot_tab_dir}/{annots}.{taxid}.fa.gz",
                      P.uniprot_fa(annots=annots, taxid=taxid)))
    specs.append((compressed_or_plain(f"{gencode_import_dir}/gencode.gp"),
                  P.gencode_gp(asm=hg38.name, gs="gencodeV47")))
    specs.append((compressed_or_plain(f"{gencode_import_dir}/gencode.tsv"),
                  P.gencode_meta(asm=hg38.name, gs="gencodeV47")))
    return specs
