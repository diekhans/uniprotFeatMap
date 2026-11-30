"""
Assemblies an application tree builds on.  The catalog itself is python in the
application's config; this is only the record type and the lookups.

Fields:
  name         build name, hg38 or gorGor-GCA_029281585.2
  acc          assembly accession, or the same as name for a UCSC database
  abbrv        short name, used where a long one is unwieldy
  common       common name
  scientific   scientific name
  taxid        NCBI taxon id, selects the UniProt division files
  hs_dist      ordering distance from human, 0 for human itself
  native       True when a per-taxid UniProt drop exists, so the assembly can be
               annotated from its own UniProt entries; otto produces those only
               for human and mouse
  twobit       genome 2bit
  chrom_sizes  chrom sizes, None when only the 2bit is available
  cat_bb_url   CAT bigBed for the assembly's own geneset, None for GENCODE
  hg38_chain   hg38-to-this-assembly chains, None for hg38 itself
"""
from collections import namedtuple
from annotpipe import AnnotPipeError

class Assembly(namedtuple("Assembly",
                          ("name", "acc", "abbrv", "common", "scientific", "taxid",
                           "hs_dist", "native", "twobit", "chrom_sizes", "cat_bb_url",
                           "hg38_chain"))):
    "one assembly; anything derivable from the fields is a property here"
    __slots__ = ()

    def __new__(cls, name, acc, abbrv, common, scientific, taxid, hs_dist, *,
                native=False, twobit=None, chrom_sizes=None, cat_bb_url=None,
                hg38_chain=None):
        return super().__new__(cls, name, acc, abbrv, common, scientific, taxid,
                               hs_dist, native, twobit, chrom_sizes, cat_bb_url,
                               hg38_chain)

    @property
    def hub_genome(self):
        """the genome name a hub's genomes.txt uses.  That is the accession for
        a GenArk assembly, while the directory holding its trackDb is the build
        name; for a UCSC database the two are the same, since acc is the db."""
        return self.acc

    @property
    def sizes_spec(self):
        """(option, path) for tools taking either a chrom.sizes or a 2bit;
        bedToBigBed needs -sizesIs2Bit for assemblies with no chrom.sizes"""
        if self.chrom_sizes is not None:
            return (None, self.chrom_sizes)
        elif self.twobit is not None:
            return ("-sizesIs2Bit", self.twobit)
        else:
            raise AnnotPipeError(f"assembly '{self.name}' has neither chrom_sizes nor twobit")

    def __str__(self):
        return self.name

class AssemblyCatalog(list):
    "the assemblies an application builds, indexed by the three ways one is named"
    def __init__(self, assemblies):
        super().__init__(assemblies)
        self.by_name = {a.name: a for a in self}
        self.by_acc = {a.acc: a for a in self}
        self.by_abbrv = {a.abbrv: a for a in self}

    def get(self, spec):
        "look up by name, accession, or abbreviation"
        for index in (self.by_name, self.by_acc, self.by_abbrv):
            if spec in index:
                return index[spec]
        raise AnnotPipeError(f"unknown assembly name, accession, or abbreviation: '{spec}'")

    def natives(self):
        "assemblies that can be annotated from their own UniProt drop"
        return [a for a in self if a.native]
