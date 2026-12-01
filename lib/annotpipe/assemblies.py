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
  twobit       where the genome 2bit comes from: a local path or an http URL.
               rules/inputs.smk materializes it as P.asm_2bit, which is what
               every rule reads; nothing passes these two to a tool directly.
  chrom_sizes  where the sequence sizes come from, the same two ways
  cat_bb_url   CAT bigBed for the assembly's own geneset, None for GENCODE
  hg38_chain   hg38-to-this-assembly chains, None for hg38 itself

genarkFileUrl builds the URLs for an assembly UCSC serves from GenArk.
"""
from collections import namedtuple
from annotpipe import AnnotPipeError

GENARK_URL = "https://hgdownload.soe.ucsc.edu/hubs"

def genark_file_url(acc, ext):
    """URL of one file of a GenArk assembly hub, such as ext '2bit' or
    'chrom.sizes.txt'.  GenArk splits the accession digits three at a time:
    GCA_029289425.2 is served from hubs/GCA/029/289/425/GCA_029289425.2/.
    The accession selects the naming: a GCF assembly has RefSeq sequence names
    and a GCA one has INSDC names, and these must match the annotations."""
    parts = acc.split("_")
    if (len(parts) != 2) or (parts[0] not in ("GCA", "GCF")):
        raise AnnotPipeError(f"not a GenArk accession: '{acc}'; expected GCA_<digits>.<ver>"
                             " or GCF_<digits>.<ver>")
    digits = parts[1].split(".")[0]
    return f"{GENARK_URL}/{parts[0]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/{acc}/{acc}.{ext}"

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

    def seq_source(self, what):
        "where the 2bit or the sizes come from, by product name, for inputs.smk"
        source = self.twobit if what == "2bit" else self.chrom_sizes
        if source is None:
            raise AnnotPipeError(f"assembly '{self.name}' names no {what}: set it in the"
                                 " Assembly record, as a local path or a download URL")
        return source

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
