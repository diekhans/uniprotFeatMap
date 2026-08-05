"""
Configuration for the T2T ape build: human SwissProt annotations projected onto
the six T2T ape assemblies, plus the native hg38 products they are projected
from.

Products go to the build directory the pipeline is run from, which is adjacent to
uniprotFeatMap, not into the source tree.
"""
from annotpipe.assemblies import Assembly, AssemblyCatalog
from annotpipe.genesets import GenesetDef, GenesetKind, GenesetRegistry
from annotpipe.paths import PathSpec

##
# upstream data, copied into data/ by the refresh rules.  Nothing in the build
# DAG reads these paths, so a new drop does not invalidate the build.
##
uniprot_tab_dir = "/hive/data/outside/otto/uniprot/tab"
gencode_import_dir = "/hive/data/genomes/hg38/bed/gencodeV47/hgcImport/data"

# the T2T assemblies: 2bit, chrom sizes and hg38 chains, from the CLS project
asm_dir = "/hive/users/markd/gencode/projs/cls/cls-t2t-primate/hg38/data/assemblies"
# CAT annotations for those assemblies
cat_hub_url = "https://public.gi.ucsc.edu/~pnhebbar/t2t_autosomes/assemblyHub"

##
# processes the decorator stage forks; it is the /hive-heavy one.  Lower than the
# hg38 project uses, since several assemblies build at once.
##
deco_threads = 8

##
# assemblies.  native means a per-taxid UniProt drop exists, which otto produces
# only for human and mouse, so an ape is a projection target only.
##
hg38 = Assembly("hg38", "hg38", "hg38", "human", "Homo sapiens", "9606", 0,
                native=True,
                twobit="/hive/data/genomes/hg38/hg38.2bit",
                chrom_sizes="/hive/data/genomes/hg38/chrom.sizes")

def _ape(abbrv, acc, common, scientific, taxid, hs_dist):
    "an assembly from the CLS tree annotated by the CAT hub; all paths follow its name"
    name = f"{abbrv}-{acc}"
    return Assembly(name, acc, abbrv, common, scientific, taxid, hs_dist,
                    twobit=f"{asm_dir}/{name}/{name}.2bit",
                    chrom_sizes=f"{asm_dir}/{name}/{name}.sizes",
                    cat_bb_url=f"{cat_hub_url}/{acc}/tm.bb",
                    hg38_chain=f"{asm_dir}/{name}/hg38-{name}.chain.gz")

APES = [
    _ape("panPan", "GCA_029289425.2", "bonobo", "Pan paniscus", "9597", 1),
    _ape("panTro", "GCA_028858775.2", "chimpanzee", "Pan troglodytes", "9598", 2),
    _ape("gorGor", "GCA_029281585.2", "lowland gorilla", "Gorilla gorilla gorilla", "9595", 3),
    _ape("ponAbe", "GCA_028885655.2", "Sumatran orangutan", "Pongo abelii", "9601", 4),
    _ape("ponPyg", "GCA_028885625.2", "Bornean orangutan", "Pongo pygmaeus", "9600", 5),
    _ape("symSyn", "GCA_028878055.2", "siamang", "Symphalangus syndactylus", "9590", 6),
]

ASSEMBLIES = AssemblyCatalog([hg38] + APES)

P = PathSpec()

##
# genesets: GENCODE on human, the hub's CAT transcript models on each ape
##
GENESETS = GenesetRegistry([GenesetDef("gencodeV47", GenesetKind.gencode, hg38, gencode_import_dir)] +
                           [GenesetDef("catTm", GenesetKind.cat, ape, ape.cat_bb_url) for ape in APES])

##
# what to build: (asm, gs, annots, src).  src == asm is native mapping.
#
# SwissProt only: TrEMBL is computational rather than curated and adds more noise
# than value.  See projs/hg38/config.py.
##
ANNOTS = ("swissprot",)

PRODUCTS = ([(hg38.name, "gencodeV47", annots, hg38.name) for annots in ANNOTS] +
            [(ape.name, "catTm", annots, hg38.name) for ape in APES for annots in ANNOTS])

def taxid_of(asm):
    "taxon id of the UniProt division files an assembly's annotations come from"
    return ASSEMBLIES.get(asm).taxid

def geneset_of(asm):
    "the geneset built for an assembly; one each"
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
    return [P.rna_psl(asm=asm, gs=gs) for asm, gs in _geneset_pairs()] + \
           [P.rna_fa(asm=asm, gs=gs) for asm, gs in _geneset_pairs()]

def all_paired_psls():
    return sorted({P.paired_psl(asm=src, gs=src_geneset(src), annots=annots)
                   for _, _, annots, src in PRODUCTS})

def all_xspecies_psls():
    "the projection products, one pair per (target, source) rather than per annots"
    return sorted({P.xspecies_rna_psl(asm=asm, gs=gs, src=src)
                   for asm, gs, _, src in PRODUCTS if src != asm})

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
        for ext, product in (("tab", P.uniprot_meta), ("annots.tab", P.uniprot_annots),
                             ("fa.gz", P.uniprot_fa)):
            specs.append((f"{uniprot_tab_dir}/{annots}.{taxid}.{ext}",
                          product(annots=annots, taxid=taxid)))
    specs.append((f"{gencode_import_dir}/gencode.gp",
                  P.gencode_gp(asm=hg38.name, gs="gencodeV47")))
    specs.append((f"{gencode_import_dir}/gencode.tsv",
                  P.gencode_meta(asm=hg38.name, gs="gencodeV47")))
    return specs
