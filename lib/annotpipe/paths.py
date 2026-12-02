"""
The path grammar.  One product per attribute, and the only place a path is
spelled out: no path literal belongs in a Snakefile or a bin/ tool.

Paths are relative to the build directory, which is where the pipeline is run
from.  Everything the build reads or writes is under it, including the input
snapshots and the alignment work directories.

A product is both a snakemake pattern and a function of the wildcards:

    rule geneset_psl:
        output: P.rna_psl.template          # geneset/{asm}/{gs}.rna.psl
    P.rna_psl(asm="hg38", gs="gencodeV47")  # a concrete path

Wildcard values may be Assembly, GenesetDef, or AnnotSource objects as well as
strings, since each of those formats as its name.

Wildcards:
  asm     target assembly name
  gs      target geneset name
  annots  annotation source name
  src     source assembly name of the annotations; src == asm is native mapping
  taxid   NCBI taxon id, selects the UniProt division files
"""
from annotpipe import AnnotPipeError

class Product:
    "one product path: a snakemake pattern, and a function of the wildcards"
    def __init__(self, template):
        self.template = template

    def __call__(self, **wildcards):
        try:
            return self.template.format(**wildcards)
        except KeyError as ex:
            raise AnnotPipeError(f"missing wildcard {ex} for product '{self.template}'") from ex

    def __str__(self):
        return self.template

class PathSpec:
    """The path grammar, relative to the build directory.  Stage directories at
    the top, so one stage's products are together the way they were in the make
    build."""

    def __init__(self):
        # per-rule elapsed and CPU, appended as the build runs
        self.times_tsv = "times.tsv"
        self._define_inputs()
        self._define_geneset()
        self._define_protaln()
        self._define_xspecies()
        self._define_annotmap()
        self._define_decorators()
        self._define_hub()

    def _define_inputs(self):
        "snapshots of upstream data, refreshed explicitly rather than by the DAG"
        # genome sequence and sequence sizes, downloaded or linked from wherever
        # the assembly record names
        self.asm_2bit = Product("data/asm/{asm}.2bit")
        self.asm_sizes = Product("data/asm/{asm}.sizes")
        self.uniprot_meta = Product("data/uniprot/{annots}.{taxid}.tab")
        self.uniprot_annots = Product("data/uniprot/{annots}.{taxid}.annots.tab")
        self.uniprot_fa = Product("data/uniprot/{annots}.{taxid}.fa.gz")
        self.gencode_gp = Product("data/gencode/{asm}.{gs}.gp")
        self.gencode_meta = Product("data/gencode/{asm}.{gs}.tsv")
        # CAT bigBed from an assembly hub, with the name column made unique
        self.cat_bb = Product("data/cat/{asm}.{gs}.bb")
        # CAT's own output pair, for the cat_gp_info kind
        self.cat_gp = Product("data/cat/{asm}.{gs}.gp")
        self.cat_gp_info = Product("data/cat/{asm}.{gs}.gp_info")

    def _define_geneset(self):
        "the products every geneset provider yields, whatever the kind"
        # chrom.sizes joins these when the cat provider lands: for a GENCODE
        # geneset the assembly's own chrom.sizes is what everything uses.
        self.rna_gp = Product("geneset/{asm}/{gs}.rna.gp")
        self.rna_psl = Product("geneset/{asm}/{gs}.rna.psl")
        self.rna_fa = Product("geneset/{asm}/{gs}.rna.fa")
        self.prot_fa = Product("geneset/{asm}/{gs}.prot.fa")
        # cat kind only: the step from alignments to sequence goes through BED
        self.rna_bed = Product("geneset/{asm}/{gs}.rna.bed")
        # the metadata table the tools read, for a kind whose snapshot is not
        # already in that form.  A gencode geneset uses its import snapshot.
        self.geneset_meta = Product("geneset/{asm}/{gs}.meta.tsv")

    def _define_protaln(self):
        "protein to transcript alignments, belonging to the source assembly"
        self.protaln_raw_psl = Product("protaln/{asm}/{gs}.{annots}.raw.psl")
        self.paired_psl = Product("protaln/{asm}/{gs}.{annots}.paired.psl")
        self.paired_problems = Product("protaln/{asm}/{gs}.{annots}.paired.problems.tsv")
        # the alignment tool's own restartable work directory.  Work goes under
        # one top-level tmp/, so a finished build is cleaned with one rm -rf.
        self.protaln_work = Product("tmp/protaln/{asm}/{gs}.{annots}")

    def _define_xspecies(self):
        """source to target transcript alignments.  Annotation-source
        independent, so one pair of products serves every annots value."""
        pre = "xspecies/{asm}/{gs}.from-{src}"
        self.xspecies_genome_psl = Product(pre + ".genome.psl")
        self.xspecies_rna_psl = Product(pre + ".rna.psl")

    def _define_annotmap(self):
        self.mapped_psl = Product("annots/{asm}/{gs}.{annots}.from-{src}.psl")
        self.mapped_ref = Product("annots/{asm}/{gs}.{annots}.from-{src}.ref.tsv")
        self.mapped_problems = Product("annots/{asm}/{gs}.{annots}.from-{src}.problems.tsv")

    def _define_decorators(self):
        self.deco_bed = Product("deco/{asm}/{gs}.{annots}.from-{src}.bed")
        self.deco_types = Product("deco/{asm}/{gs}.{annots}.from-{src}.types.tsv")
        self.deco_merged_bed = Product("deco/{asm}/{gs}.merged.bed")

    def _define_hub(self):
        """the assembly hub.  A decorator bigBed keeps the annots and src
        wildcards rather than being merged: a decorator set attaches to one
        named decorator in trackDb, and the annotation sources use different
        autoSql schemas, so they cannot be combined into one file."""
        self.hub_txt = Product("hub/hub.txt")
        self.hub_genomes = Product("hub/genomes.txt")
        self.hub_desc = Product("hub/{name}.html")
        self.hub_trackdb = Product("hub/{asm}/trackDb.txt")
        self.hub_gene_bb = Product("hub/{asm}/{gs}.bb")
        # gene symbol and transcript type tables genePredToBigGenePred takes
        self.hub_gene_names = Product("hub/{asm}/{gs}.names.tsv")
        # the bigGenePred BED bedToBigBed reads, intermediate rather than a hub
        # file, so it goes under the build's one tmp/
        self.hub_gene_bed = Product("tmp/hub/{asm}/{gs}.bigGenePred.bed")
        self.hub_gene_types = Product("hub/{asm}/{gs}.types.tsv")
        self.hub_deco_bb = Product("hub/{asm}/{gs}.{annots}.from-{src}.bb")
        # hubCheck runs against the published hub, so it is requested by name
        # rather than being a leaf of rule all
        self.hub_checked = Product("hub/checked.done")
