##
# Decorator BEDs, and the per-assembly merge of everything mapped onto it.
#
# Requires globals: P, taxid_of, deco_beds_of, deco_threads
#
# The merge takes the decorator BEDs of one (assembly, geneset) across every
# annotation source and every source assembly, so it generalizes off human: an
# ape merges its projected human annotations the same way hg38 merges its
# native SwissProt and TrEMBL.
##
from pycbio.snakemake import timed
from annotpipe import prog_path
from annotpipe.annots import get_annot_source

rule deco_build:
    """convert mapped annotations to decorator BED, classifying disruptions and
    deletions against the target transcripts"""
    input:
        rna_psl=P.rna_psl.template,
        meta=lambda w: P.uniprot_meta(annots=w.annots, taxid=taxid_of(w.src)),
        annots=lambda w: P.uniprot_annots(annots=w.annots, taxid=taxid_of(w.src)),
        mapped_psl=P.mapped_psl.template,
        mapped_ref=P.mapped_ref.template,
    output:
        bed=P.deco_bed.template,
        types=P.deco_types.template,
    params:
        prog=lambda w: get_annot_source(w.annots).deco_path,
        dataset=lambda w: get_annot_source(w.annots).dataset,
    threads: deco_threads
    resources:
        hive_io=1,
    run:
        with timed("deco_build"):
            shell("{params.prog} --nprocs={threads} --dataset={params.dataset}"
                  " --featTypesTsv={output.types} {input.rna_psl} {input.meta} {input.annots}"
                  " {input.mapped_psl} {input.mapped_ref} {output.bed}")

rule deco_merge:
    """merge every decorator BED built for one assembly and geneset"""
    input:
        beds=lambda w: deco_beds_of(w.asm, w.gs),
    output:
        bed=P.deco_merged_bed.template,
    params:
        prog=prog_path("uniprotDecoratorsMerge"),
    run:
        with timed("deco_merge"):
            shell("{params.prog} --outBed={output.bed} {input.beds}")
