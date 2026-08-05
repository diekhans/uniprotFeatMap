##
# Map annotations through the protein/transcript alignment to a genome.
#
# Requires globals: P, taxid_of, src_geneset, trans2trans_input
#
# One rule serves both mapping modes.  Native is src == asm, where the
# transcript-to-transcript alignment is absent; projected supplies one and is
# otherwise identical.
##
from pycbio.snakemake import timed
from annotpipe.annots import get_annot_source

rule annotmap_map:
    """annotations of the source assembly's proteins, mapped onto the target
    assembly's genome through the target geneset"""
    input:
        rna_psl=P.rna_psl.template,
        annots=lambda w: P.uniprot_annots(annots=w.annots, taxid=taxid_of(w.src)),
        paired_psl=lambda w: P.paired_psl(asm=w.src, gs=src_geneset(w.src), annots=w.annots),
        trans2trans=trans2trans_input,
    output:
        psl=P.mapped_psl.template,
        ref=P.mapped_ref.template,
        problems=P.mapped_problems.template,
    params:
        prog=lambda w: get_annot_source(w.annots).map_path,
        xspecies=lambda w, input: ("--xspeciesTrans2TransPsl=" + str(input.trans2trans)
                                   if input.trans2trans else ""),
    run:
        with timed("annotmap_map"):
            shell("{params.prog} {params.xspecies} {input.rna_psl} {input.annots}"
                  " {input.paired_psl} {output.psl} {output.ref} {output.problems}")
            shell("pslCheck -verbose=0 {output.psl}")
