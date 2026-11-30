##
# data/ snapshots of upstream drops.
#
# Requires globals: P, ASSEMBLIES, GENESETS, uniprot_tab_dir, snapshot_specs
#
# These rules declare no input on purpose.  An upstream drop changes on its own
# schedule, and a build must not be invalidated by it: the rules materialize a
# snapshot when one is missing and never look at the source again.  Replacing a
# snapshot deliberately is the refresh_inputs target, which recopies whatever
# snapshot_specs lists.
##
import sys
import shutil
from pycbio.sys import fileOps
from pycbio.snakemake import timed

def snapshot(src, dest):
    "copy one upstream file into data/, atomically"
    fileOps.ensureFileDir(dest)
    with fileOps.AtomicFileCreate(dest) as tmp:
        shutil.copyfile(src, tmp)

def uniprot_drop(annots, taxid, ext):
    return f"{uniprot_tab_dir}/{annots}.{taxid}.{ext}"

rule inputs_uniprot:
    """snapshot one UniProt division drop: metadata, annotations, and proteins"""
    output:
        meta=P.uniprot_meta.template,
        annots=P.uniprot_annots.template,
        fa=P.uniprot_fa.template,
    run:
        with timed("inputs_uniprot"):
            snapshot(uniprot_drop(wildcards.annots, wildcards.taxid, "tab"), output.meta)
            snapshot(uniprot_drop(wildcards.annots, wildcards.taxid, "annots.tab"), output.annots)
            snapshot(uniprot_drop(wildcards.annots, wildcards.taxid, "fa.gz"), output.fa)

rule inputs_gencode:
    """snapshot a UCSC GENCODE import: the full genePred and its metadata.  Our
    own sequences are derived from these, since the GENCODE transcript fasta
    does not include alts."""
    output:
        gp=P.gencode_gp.template,
        meta=P.gencode_meta.template,
    run:
        with timed("inputs_gencode"):
            import_dir = GENESETS.get_def(wildcards.asm, wildcards.gs).source
            snapshot(f"{import_dir}/gencode.gp", output.gp)
            snapshot(f"{import_dir}/gencode.tsv", output.meta)

rule inputs_cat:
    """snapshot a CAT geneset from an assembly hub, coding transcripts only and
    the name column set to the transcript id so it is unique.  Unlike the other
    snapshots this one transforms as it fetches, since what the hub serves is not
    usable as-is."""
    output:
        bb=P.cat_bb.template,
    params:
        prog=prog_path("catBbFetch"),
        url=lambda w: GENESETS.get_def(w.asm, w.gs).source,
        twobit=lambda w: ASSEMBLIES.get(w.asm).twobit,
    run:
        with timed("inputs_cat"):
            shell("{params.prog} {params.url} {params.twobit} {output.bb}")

rule inputs_cat_gp_info:
    """snapshot a CAT genePred and its gp_info metadata.  Unlike inputs_cat,
    these are taken as they are: the coding selection and the metadata subset
    are geneset products, derived from this pair by rules/geneset.smk."""
    output:
        gp=P.cat_gp.template,
        gp_info=P.cat_gp_info.template,
    run:
        with timed("inputs_cat_gp_info"):
            gs_def = GENESETS.get_def(wildcards.asm, wildcards.gs)
            snapshot(gs_def.cat_gp_path, output.gp)
            snapshot(gs_def.cat_gp_info_path, output.gp_info)

rule refresh_inputs:
    """recopy every snapshot from upstream, discarding what is in data/.  Not
    part of any build: run it when a new drop is wanted."""
    run:
        for src, dest in snapshot_specs():
            print(f"refresh {dest}", file=sys.stderr)
            snapshot(src, dest)
