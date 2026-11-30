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
    cat_gp_info = auto()  # source is the prefix of a CAT .gp/.gp_info pair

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
        elif self.kind is GenesetKind.cat_gp_info:
            return "CAT2"
        else:
            raise AnnotPipeError(f"no tool GeneSetName for geneset kind {self.kind}")

    @property
    def cat_gp_path(self):
        "the upstream CAT genePred; the source of this kind is the file prefix"
        return self._cat_file("gp")

    @property
    def cat_gp_info_path(self):
        "the upstream CAT gp_info metadata"
        return self._cat_file("gp_info")

    def _cat_file(self, ext):
        if self.kind is not GenesetKind.cat_gp_info:
            raise AnnotPipeError(f"geneset '{self.name}' is kind {self.kind}, so it has no"
                                 f" .{ext}; only the cat_gp_info kind names a CAT file prefix")
        return f"{self.source}.{ext}"

    def __str__(self):
        return self.name

class GenesetRegistry(dict):
    """Genesets by (assembly name, geneset name).  A geneset name is not unique
    on its own: every CAT assembly has a catTm, and they differ in every path and
    every chrom.sizes.  Iterating yields the geneset names, since that is what a
    wildcard constraint needs."""

    def __init__(self, genesets):
        super().__init__({(gs.assembly.name, gs.name): gs for gs in genesets})
        if len(self) != len(genesets):
            raise AnnotPipeError("duplicate (assembly, geneset) in the geneset registry")

    def __iter__(self):
        return iter(sorted({name for _, name in self.keys()}))

    def get_def(self, asm, name):
        try:
            return self[(str(asm), name)]
        except KeyError as ex:
            raise AnnotPipeError(f"unknown geneset '{name}' for assembly '{asm}'") from ex

    def for_assembly(self, assembly):
        return [gs for (asm, _), gs in self.items() if asm == assembly.name]
