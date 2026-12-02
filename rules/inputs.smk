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
import os
import os.path as osp
import sys
import shutil
import pipettor
from pycbio.sys import fileOps
from pycbio.snakemake import timed
from annotpipe import compressed_or_plain

def _decompress(src, dest):
    with fileOps.opengz(src, "rb") as src_fh, open(dest, "wb") as dest_fh:
        shutil.copyfileobj(src_fh, dest_fh)

def snapshot(src, dest):
    """copy one upstream file into data/, atomically, decompressing when the
    upstream file is compressed and the product is not"""
    fileOps.ensureFileDir(dest)
    with fileOps.AtomicFileCreate(dest) as tmp:
        if src.endswith(".gz") and not dest.endswith(".gz"):
            _decompress(src, tmp)
        else:
            shutil.copyfile(src, tmp)

def _download(url, dest):
    with fileOps.AtomicFileCreate(dest) as tmp:
        pipettor.run(["curl", "--silent", "--show-error", "--fail", "--location",
                      "--retry", "3", "--retry-delay", "5", "--output", tmp, url])

def _link(src, dest):
    "point at a local upstream file rather than copying a multi-gigabyte genome"
    if not osp.exists(src):
        raise Exception(f"no such upstream file: '{src}'")
    if osp.lexists(dest):
        os.unlink(dest)
    os.symlink(osp.abspath(src), dest)

def materialize(src, dest):
    """put one upstream genome file in data/: downloaded when src is a URL,
    symlinked when it is a local path"""
    fileOps.ensureFileDir(dest)
    if src.startswith(("http://", "https://", "ftp://")):
        _download(src, dest)
    else:
        _link(src, dest)

def uniprot_drop(annots, taxid, ext):
    """one file of a UniProt division drop.  Some drops compress the tab files
    and some do not, so take whichever is there"""
    return compressed_or_plain(f"{uniprot_tab_dir}/{annots}.{taxid}.{ext}")

rule inputs_asm_seq:
    """the assembly's sequence and its sequence sizes, from wherever the
    assembly record names: GenArk and goldenPath for a download, a local
    directory otherwise.  Every rule that needs either reads these products, so
    which of the two it is changes nothing downstream."""
    output:
        twobit=P.asm_2bit.template,
        sizes=P.asm_sizes.template,
    run:
        with timed("inputs_asm_seq"):
            assembly = ASSEMBLIES.get(wildcards.asm)
            materialize(assembly.seq_source("2bit"), output.twobit)
            materialize(assembly.seq_source("sizes"), output.sizes)

rule inputs_uniprot:
    """snapshot one UniProt division drop: metadata, annotations, and proteins.
    The protein fasta is compressed in every drop and is kept compressed; the
    tab files are stored uncompressed whatever the drop supplies."""
    output:
        meta=P.uniprot_meta.template,
        annots=P.uniprot_annots.template,
        fa=P.uniprot_fa.template,
    run:
        with timed("inputs_uniprot"):
            snapshot(uniprot_drop(wildcards.annots, wildcards.taxid, "tab"), output.meta)
            snapshot(uniprot_drop(wildcards.annots, wildcards.taxid, "annots.tab"), output.annots)
            snapshot(f"{uniprot_tab_dir}/{wildcards.annots}.{wildcards.taxid}.fa.gz", output.fa)

rule inputs_gencode:
    """snapshot a UCSC GENCODE import: the full genePred and its metadata.  Our
    own sequences are derived from these, since the GENCODE transcript fasta
    does not include alts.  Either file may be compressed."""
    output:
        gp=P.gencode_gp.template,
        meta=P.gencode_meta.template,
    run:
        with timed("inputs_gencode"):
            import_dir = GENESETS.get_def(wildcards.asm, wildcards.gs).source
            snapshot(compressed_or_plain(f"{import_dir}/gencode.gp"), output.gp)
            snapshot(compressed_or_plain(f"{import_dir}/gencode.tsv"), output.meta)

rule inputs_cat:
    """snapshot a CAT geneset from an assembly hub, coding transcripts only and
    the name column set to the transcript id so it is unique.  Unlike the other
    snapshots this one transforms as it fetches, since what the hub serves is not
    usable as-is."""
    input:
        twobit=lambda w: P.asm_2bit(asm=w.asm),
    output:
        bb=P.cat_bb.template,
    params:
        prog=prog_path("catBbFetch"),
        url=lambda w: GENESETS.get_def(w.asm, w.gs).source,
    run:
        with timed("inputs_cat"):
            shell("{params.prog} {params.url} {input.twobit} {output.bb}")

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
