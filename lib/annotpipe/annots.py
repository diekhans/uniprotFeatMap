"""
Annotation source registry.

The only thing that differs between annotation sources is which program each
stage runs and where the proteins and the annotation table come from.  That is
data, not duplicated rules.

protein_stage and annot_stage are the seam an InterProScan source would use:
proteins from the geneset rather than a UniProt division drop, and the table
from an interproscan run over them.  Both current sources set them the same way.
"""
from collections import namedtuple
from annotpipe import AnnotPipeError, etc_path, prog_path

class AnnotSource(namedtuple("AnnotSource",
                             ("name", "dataset", "align_prog", "map_prog", "deco_prog",
                              "deco_as", "protein_stage", "annot_stage"))):
    """One annotation source.

    name           value of the annots wildcard, swissprot or trembl
    dataset        label the decorator program takes for --dataset
    align_prog     protein to transcript alignment program
    map_prog       annotation mapping program
    deco_prog      decorator building program
    deco_as        autoSql file in the pipeline's etc/
    protein_stage  where the protein fasta comes from: uniprot_division or geneset
    annot_stage    where the annotation table comes from: uniprot_division or interproscan
    """
    __slots__ = ()

    @property
    def align_path(self):
        return prog_path(self.align_prog)

    @property
    def map_path(self):
        return prog_path(self.map_prog)

    @property
    def deco_path(self):
        return prog_path(self.deco_prog)

    @property
    def deco_as_path(self):
        return etc_path(self.deco_as)

    def __str__(self):
        return self.name

def _uniprot_source(name, dataset):
    return AnnotSource(name, dataset,
                       align_prog="uniprotProteinTranscriptAlign",
                       map_prog="uniprotAnnotsMap",
                       deco_prog="uniprotAnnotsToDecorators",
                       deco_as="uniprotDecoration.as",
                       protein_stage="uniprot_division",
                       annot_stage="uniprot_division")

ANNOT_SOURCES = {
    "swissprot": _uniprot_source("swissprot", "SwissProt"),
    "trembl": _uniprot_source("trembl", "TrEMBL"),
}

def get_annot_source(name):
    try:
        return ANNOT_SOURCES[name]
    except KeyError as ex:
        raise AnnotPipeError(f"unknown annotation source: '{name}'") from ex
