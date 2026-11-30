##
# The assembly hub: bigBeds, a trackDb per assembly, and the hub metadata.
#
# Requires globals: P, ASSEMBLIES, GENESETS, geneset_of, geneset_meta_input,
#                   deco_bbs_of, hub_url, hub_name, hub_short_label,
#                   hub_long_label, hub_email, hub_desc_name, hub_desc_src,
#                   trackdb_template_of, trackdb_subs_of
#
# geneset_of and geneset_meta_input come from the project and rules/geneset.smk,
# so this module is included after that one.
#
# The gene track is built from the build's own rna.gp rather than from a bigBed
# the geneset came with: a decorator attaches to a gene track item by name, so
# the track has to hold exactly the transcripts the decorators were mapped
# through, which is the coding subset.
#
# A decorator bigBed stays per (annots, src).  A decorator set attaches to one
# named decorator in trackDb, and the annotation sources use different autoSql
# schemas, so they are not combined into one file.
#
# hubCheck reads the hub over http, so it is requested by name (rule hub) rather
# than being a leaf of rule all: the build directory has to be published first.
##
import os.path as osp
import re
import shutil
from pycbio.sys import fileOps
from pycbio.snakemake import timed
from annotpipe import etc_path, prog_path
from annotpipe.annots import get_annot_source

BIG_GENE_PRED_AS = etc_path("bigGenePred.as")

def hub_assembly(wildcards):
    return ASSEMBLIES.get(wildcards.asm)

def hub_sizes_args(assembly):
    "the bedToBigBed sizes argument, with -sizesIs2Bit where there is no chrom.sizes"
    opt, path = assembly.sizes_spec
    return path if opt is None else f"{opt} {path}"

##
# hub file writers, kept out of the rule bodies
##
def write_hub_txt(hub_txt):
    with fileOps.AtomicFileCreate(hub_txt) as tmp:
        with open(tmp, 'w') as fh:
            print("hub", hub_name, file=fh)
            print("shortLabel", hub_short_label, file=fh)
            print("longLabel", hub_long_label, file=fh)
            print("genomesFile genomes.txt", file=fh)
            print("email", hub_email, file=fh)
            print("descriptionUrl", hub_desc_name + ".html", file=fh)

def write_genomes_txt(genomes_txt):
    """one stanza per assembly: a genome is named by accession, while its
    trackDb is under the build name"""
    with fileOps.AtomicFileCreate(genomes_txt) as tmp:
        with open(tmp, 'w') as fh:
            for assembly in ASSEMBLIES:
                print("genome", assembly.hub_genome, file=fh)
                print("trackDb", f"{assembly.name}/trackDb.txt", file=fh)
                print(file=fh)

DECO_PLACEHOLDER_RE = re.compile(r"@(\w+)_decobb@")
PLACEHOLDER_RE = re.compile(r"@\w+@")

def _logical_lines(text):
    "trackDb lines, with backslash continuations joined into one"
    lines = []
    pending = ""
    for line in text.splitlines(keepends=True):
        pending += line
        if not line.rstrip('\n').endswith('\\'):
            lines.append(pending)
            pending = ""
    if pending != "":
        lines.append(pending)
    return lines

def _drop_decorator(lines, name):
    "every setting of one decorator, so none is left without a bigDataUrl"
    prefix = f"decorator.{name}."
    return [line for line in lines if not line.lstrip().startswith(prefix)]

def _checkFilled(text, template):
    left = sorted(set(PLACEHOLDER_RE.findall(text)))
    if left:
        raise Exception(f"trackDb template '{template}' has placeholder(s) {' '.join(left)}"
                        " that no product fills; a decorator placeholder is dropped with its"
                        " stanza, so this names something else the build does not produce")

def _substitute(text, subs):
    for placeholder, path in subs.items():
        text = text.replace(placeholder, osp.basename(str(path)))
    return text

def _trackdb_text(asm, gene_bb):
    """the project's template with its placeholders replaced by bigBed
    basenames, and any decorator with no bigBed dropped"""
    template = trackdb_template_of(asm)
    with open(template) as fh:
        text = _substitute(fh.read(), trackdb_subs_of(asm, gene_bb))
    lines = _logical_lines(text)
    for name in sorted(set(DECO_PLACEHOLDER_RE.findall(text))):
        lines = _drop_decorator(lines, name)
    text = "".join(lines)
    _checkFilled(text, template)
    return text

def write_trackdb(asm, gene_bb, trackdb):
    with fileOps.AtomicFileCreate(trackdb) as tmp:
        with open(tmp, 'w') as fh:
            fh.write(_trackdb_text(asm, gene_bb))

##
# rules
##
rule hub_deco_bigbed:
    """a decorator BED as a bigBed, in the autoSql of its annotation source"""
    input:
        bed=P.deco_bed.template,
    output:
        bb=P.hub_deco_bb.template,
    params:
        deco_as=lambda w: get_annot_source(w.annots).deco_as_path,
        sizes=lambda w: hub_sizes_args(hub_assembly(w)),
    run:
        with timed("hub_deco_bigbed"):
            shell("bedToBigBed -type=bed12+ -as={params.deco_as} -tab {params.sizes}"
                  " {input.bed} {output.bb}")

rule hub_gene_names:
    """the gene symbol and transcript type tables genePredToBigGenePred takes"""
    input:
        meta=geneset_meta_input,
    output:
        names=P.hub_gene_names.template,
        types=P.hub_gene_types.template,
    params:
        prog=prog_path("genesetGeneNames"),
        geneset_name=lambda w: GENESETS.get_def(w.asm, w.gs).tool_geneset_name,
    run:
        with timed("hub_gene_names"):
            shell("{params.prog} {params.geneset_name} {input.meta}"
                  " {output.names} {output.types}")

rule hub_gene_bigbed:
    """the gene track the decorators attach to, from the geneset's own coding
    transcripts.  The extra indexes are what the trackDb searchIndex line
    names."""
    input:
        gp=P.rna_gp.template,
        names=P.hub_gene_names.template,
        types=P.hub_gene_types.template,
    output:
        bb=P.hub_gene_bb.template,
    params:
        sizes=lambda w: hub_sizes_args(hub_assembly(w)),
        bed=lambda w, output: str(output.bb) + ".bed.tmp",
        big_gp_as=BIG_GENE_PRED_AS,
    run:
        with timed("hub_gene_bigbed"):
            shell("genePredToBigGenePred -geneNames={input.names} -geneType={input.types}"
                  " {input.gp} /dev/stdout | sort -k1,1 -k2,2n > {params.bed}")
            shell("bedToBigBed -type=bed12+8 -tab -as={params.big_gp_as}"
                  " -extraIndex=name,name2,geneName,geneName2 {params.sizes}"
                  " {params.bed} {output.bb}")
            shell("rm -f {params.bed}")

rule hub_trackdb:
    """render the project's trackDb template for one assembly, substituting the
    basenames of the bigBeds built for it"""
    input:
        gene_bb=lambda w: P.hub_gene_bb(asm=w.asm, gs=geneset_of(w.asm).name),
        deco_bbs=lambda w: deco_bbs_of(w.asm, geneset_of(w.asm).name),
    output:
        trackdb=P.hub_trackdb.template,
    run:
        with timed("hub_trackdb"):
            write_trackdb(wildcards.asm, input.gene_bb, output.trackdb)

rule hub_metadata:
    """hub.txt, genomes.txt and the track description, generated from the
    assembly catalog so they stay correct as assemblies are added"""
    output:
        hub_txt=P.hub_txt.template,
        genomes=P.hub_genomes.template,
        desc=P.hub_desc(name=hub_desc_name),
    run:
        with timed("hub_metadata"):
            write_hub_txt(output.hub_txt)
            write_genomes_txt(output.genomes)
            fileOps.ensureFileDir(str(output.desc))
            shutil.copyfile(hub_desc_src, str(output.desc))

rule hub_check:
    """hubCheck against the published hub"""
    input:
        hub_txt=P.hub_txt.template,
        genomes=P.hub_genomes.template,
    output:
        done=P.hub_checked.template,
    run:
        with timed("hub_check"):
            shell("hubCheck " + hub_url)
            shell("touch {output.done}")
