"""
Geneset definitions.  A geneset is a named set of protein coding transcripts on
one assembly, obtained one of two ways, and reduced to the same products either
way: meta.tsv, rna.gp, rna.psl, rna.fa, prot.fa, chrom.sizes.
"""
from collections import namedtuple
from pycbio.sys.symEnum import SymEnum, auto
from annotpipe import AnnotPipeError

class GenesetKind(SymEnum):
    """How the geneset is obtained.  The source field of GenesetDef is
    interpreted per kind."""
    gencode = auto()   # source is a UCSC GENCODE hgcImport data directory
    cat = auto()       # source is a CAT bigBed url

class GenesetDef(namedtuple("GenesetDef",
                            ("name", "kind", "assembly", "source", "gene_filter"))):
    """One geneset.

    name        geneset name used in paths, gencodeV47 or catTm
    kind        GenesetKind, selects the provider
    assembly    Assembly the geneset annotates
    source      kind-specific locator, see GenesetKind
    gene_filter regex of gene symbols to keep, or None for all.  This exists to
                hold interproscan runtime down; no UniProt build uses it.  A
                filtered set is a separate geneset name, so its products sit
                beside the unfiltered ones.
    """
    __slots__ = ()

    def __new__(cls, name, kind, assembly, source, *, gene_filter=None):
        if not isinstance(kind, GenesetKind):
            kind = GenesetKind(kind)
        return super().__new__(cls, name, kind, assembly, source, gene_filter)

    @property
    def tool_geneset_name(self):
        "the GeneSetName the bin/ tools take, from uniprotmap.geneset"
        if self.kind is GenesetKind.gencode:
            return "GENCODE"
        elif self.kind is GenesetKind.cat:
            return "CAT1"
        else:
            raise AnnotPipeError(f"no tool GeneSetName for geneset kind {self.kind}")

    def __str__(self):
        return self.name

class GenesetRegistry(dict):
    "genesets by name"
    def __init__(self, genesets):
        super().__init__({gs.name: gs for gs in genesets})

    def get_def(self, name):
        try:
            return self[name]
        except KeyError as ex:
            raise AnnotPipeError(f"unknown geneset: '{name}'") from ex

    def for_assembly(self, assembly):
        return [gs for gs in self.values() if gs.assembly.name == assembly.name]
