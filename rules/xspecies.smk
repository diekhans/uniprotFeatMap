##
# Source to target transcript alignments, the one product cross-species mapping
# adds.  Independent of the annotation source, so it is built once per assembly
# pair and shared by every annots value.
#
# Requires globals: P, ASSEMBLIES, GENESETS, src_geneset
#
#   src transcripts -> target genome     via the hg38-to-target chains
#   that -> target transcripts           via the target geneset alignments
#   then filtered to the best ortholog   by transcript accession, GENCODE to CAT
##
from pycbio.snakemake import timed
from annotpipe import prog_path
from annotpipe.genesets import GenesetKind

def xspecies_target_meta_input(wildcards):
    """the target CAT metadata the ortholog filter reads, which names each
    target transcript's source transcript"""
    kind = GENESETS.get_def(wildcards.asm, wildcards.gs).kind
    if kind is GenesetKind.cat_gp_info:
        return P.geneset_meta(asm=wildcards.asm, gs=wildcards.gs)
    else:
        return P.cat_bb(asm=wildcards.asm, gs=wildcards.gs)

def xspecies_target_meta_format(wildcards):
    "the --targetMetaFormat matching xspecies_target_meta_input"
    kind = GENESETS.get_def(wildcards.asm, wildcards.gs).kind
    return "gpinfo" if kind is GenesetKind.cat_gp_info else "bigbed"

rule xspecies_genome_map:
    """source transcripts mapped onto the target genome through the chains"""
    input:
        src_psl=lambda w: P.rna_psl(asm=w.src, gs=src_geneset(w.src)),
        src_fa=lambda w: P.rna_fa(asm=w.src, gs=src_geneset(w.src)),
    output:
        psl=P.xspecies_genome_psl.template,
    params:
        prog=prog_path("xspeciesTrans2GenomeMap"),
        chains=lambda w: ASSEMBLIES.get(w.asm).hg38_chain,
        twobit=lambda w: ASSEMBLIES.get(w.asm).twobit,
    run:
        with timed("xspecies_genome_map"):
            shell("{params.prog} {input.src_psl} {input.src_fa} {params.chains}"
                  " {params.twobit} {output.psl}")
            shell("pslCheck -verbose=0 {output.psl}")

rule xspecies_rna_map:
    """source transcripts to target transcripts, filtered to the best ortholog.
    GENCODE-derived CAT keeps the transcript accession, which is what the filter
    matches on; another geneset pairing would need its own criteria."""
    input:
        genome_psl=P.xspecies_genome_psl.template,
        src_fa=lambda w: P.rna_fa(asm=w.src, gs=src_geneset(w.src)),
        target_psl=P.rna_psl.template,
        target_fa=P.rna_fa.template,
        target_meta=xspecies_target_meta_input,
    output:
        psl=P.xspecies_rna_psl.template,
    params:
        prog=prog_path("xspeciesTrans2TransMap"),
        filter_prog=prog_path("xspeciesGencode2CatFilter"),
        meta_format=lambda w: xspecies_target_meta_format(w),
    run:
        with timed("xspecies_rna_map"):
            shell("{params.prog} {input.genome_psl} {input.src_fa} {input.target_psl}"
                  " {input.target_fa} /dev/stdout"
                  " | {params.filter_prog} --targetMetaFormat={params.meta_format}"
                  " /dev/stdin {input.target_meta} {output.psl}")
            shell("pslCheck -verbose=0 {output.psl}")
