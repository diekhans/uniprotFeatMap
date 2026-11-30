##
# Protein to transcript alignment, and the projection of the canonical
# alignments onto the other isoforms.  Both products belong to the assembly the
# proteins came from, so a projected build reuses the source assembly's.
#
# Requires globals: P, GENESETS, taxid_of, geneset_meta_input, align_batch_opts
#
# protaln_align runs its own batch inside the tool, with its own work directory
# and done-file restart, so snakemake sees one long job.  The work directory is
# retained after a failure on purpose: after correcting whatever broke, rerun
# and the finished pieces are skipped.  Which batch system the tool submits to
# comes from align_batch_opts, the project's --batchSys settings.
#
# The align_batch resource keeps two batches of short jobs from overlapping,
# which parasol does badly; slurm has no such constraint.  It applies only when
# the run caps it (--resources align_batch=1).
##
from pycbio.snakemake import timed
from annotpipe import prog_path
from annotpipe.annots import get_annot_source

rule protaln_align:
    """align UniProt canonical proteins to the transcripts of the geneset"""
    input:
        meta=lambda w: P.uniprot_meta(annots=w.annots, taxid=taxid_of(w.asm)),
        prot_fa=lambda w: P.uniprot_fa(annots=w.annots, taxid=taxid_of(w.asm)),
        rna_fa=P.rna_fa.template,
    output:
        psl=P.protaln_raw_psl.template,
    params:
        prog=lambda w: get_annot_source(w.annots).align_path,
        work=lambda w: P.protaln_work(asm=w.asm, gs=w.gs, annots=w.annots),
        batch_opts=align_batch_opts,
    resources:
        align_batch=1,
    run:
        with timed("protaln_align"):
            shell("{params.prog} --algo=blat {params.batch_opts} {input.meta} {input.prot_fa}"
                  " {input.rna_fa} {output.psl} {params.work}")

rule protaln_map:
    """pair the canonical alignments and project them onto the other isoforms,
    output in CDS codon coordinates"""
    input:
        geneset_meta=geneset_meta_input,
        rna_psl=P.rna_psl.template,
        rna_gp=P.rna_gp.template,
        uniprot_meta=lambda w: P.uniprot_meta(annots=w.annots, taxid=taxid_of(w.asm)),
        raw_psl=P.protaln_raw_psl.template,
    output:
        psl=P.paired_psl.template,
        problems=P.paired_problems.template,
    params:
        prog=prog_path("uniprotProteinTranscriptMap"),
        geneset_name=lambda w: GENESETS.get_def(w.asm, w.gs).tool_geneset_name,
    run:
        with timed("protaln_map"):
            shell("{params.prog} {params.geneset_name} {input.geneset_meta} {input.rna_psl}"
                  " {input.rna_gp} {input.uniprot_meta} {input.raw_psl}"
                  " {output.psl} {output.problems}")
            shell("pslCheck -verbose=0 {output.psl}")
