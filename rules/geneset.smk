##
# The geneset provider: the products every downstream stage takes, whatever the
# geneset came from.
#
# Requires globals: P, GENESETS
#
# Two kinds, and the products they share.  A gencode geneset starts from a UCSC
# import; a cat geneset starts from an assembly hub's CAT bigBed.  rna.psl is
# derived the same way for both, so the kinds only differ in how rna.gp and
# rna.fa are made:
#
#   gencode  gp: CDS filter of the import      fa: getRnaPred -cdsUpper
#   cat      gp: bigGenePredToGenePred         fa: pslToBed then twoBitToFa
#
# The metadata table and prot.fa are gencode only.  A cat geneset needs neither
# for projection; they land if interproscan or xspeciesAnalyze is wired up, which
# need a CAT metadata table.
##
from pycbio.snakemake import timed
from annotpipe.genesets import GenesetKind

def geneset_assembly(wildcards):
    return GENESETS.get_def(wildcards.asm, wildcards.gs).assembly

def geneset_kind(wildcards):
    return GENESETS.get_def(wildcards.asm, wildcards.gs).kind

def geneset_gp_input(wildcards):
    "the snapshot rna.gp is derived from, per kind"
    if geneset_kind(wildcards) is GenesetKind.gencode:
        return P.gencode_gp(asm=wildcards.asm, gs=wildcards.gs)
    else:
        return P.cat_bb(asm=wildcards.asm, gs=wildcards.gs)

def geneset_meta_input(wildcards):
    """The metadata table the tools read.  For a gencode geneset that is the
    import snapshot as-is, so there is no geneset-level copy of it: the tools
    select coding transcript types themselves.  A cat geneset has none yet."""
    if geneset_kind(wildcards) is GenesetKind.gencode:
        return P.gencode_meta(asm=wildcards.asm, gs=wildcards.gs)
    else:
        raise Exception(f"geneset '{wildcards.gs}' on '{wildcards.asm}' has no metadata table:"
                        " the cat provider grows one when interproscan or xspeciesAnalyze needs it")

rule geneset_rna_gp:
    """coding transcripts of the geneset.  The GENCODE import carries every
    transcript, so it is filtered to those with a CDS; a CAT bigBed was filtered
    when it was snapshotted."""
    input:
        src=geneset_gp_input,
    output:
        gp=P.rna_gp.template,
    params:
        kind=lambda w: geneset_kind(w),
    run:
        with timed("geneset_rna_gp"):
            if params.kind is GenesetKind.gencode:
                shell("tawk '$6 < $7' {input.src} > {output.gp}")
            else:
                shell("bigGenePredToGenePred {input.src} {output.gp}")

rule geneset_rna_psl:
    """transcript to genome alignments, exactly matching the genePred"""
    input:
        gp=P.rna_gp.template,
    output:
        psl=P.rna_psl.template,
    params:
        chrom_sizes=lambda w: geneset_assembly(w).chrom_sizes,
    run:
        with timed("geneset_rna_psl"):
            shell("genePredToPsl {params.chrom_sizes} {input.gp} {output.psl}")

rule geneset_rna_bed:
    """cat kind only: the BED the transcript sequences are extracted with"""
    input:
        psl=P.rna_psl.template,
    output:
        bed=P.rna_bed.template,
    run:
        with timed("geneset_rna_bed"):
            shell("pslToBed {input.psl} {output.bed}")

def geneset_fa_input(wildcards):
    if geneset_kind(wildcards) is GenesetKind.gencode:
        return P.rna_gp(asm=wildcards.asm, gs=wildcards.gs)
    else:
        return P.rna_bed(asm=wildcards.asm, gs=wildcards.gs)

rule geneset_rna_fa:
    """transcript sequences.  For GENCODE the CDS is upper case and the UTR lower
    case, which is what the protein alignment stage masks on.  A CAT geneset is
    only ever a mapping target, where case does not matter."""
    input:
        src=geneset_fa_input,
    output:
        fa=P.rna_fa.template,
    params:
        kind=lambda w: geneset_kind(w),
        twobit=lambda w: geneset_assembly(w).twobit,
    run:
        with timed("geneset_rna_fa"):
            if params.kind is GenesetKind.gencode:
                shell("getRnaPred -cdsUpper -genomeSeqs={params.twobit} no {input.src} all {output.fa}")
            else:
                shell("twoBitToFa -bed={input.src} {params.twobit} {output.fa}")

rule geneset_prot_fa:
    """translated CDS.  Nothing in the UniProt build reads this: it is what an
    interproscan source would take as its proteins."""
    input:
        gp=P.rna_gp.template,
    output:
        fa=P.prot_fa.template,
    params:
        twobit=lambda w: geneset_assembly(w).twobit,
    run:
        with timed("geneset_prot_fa"):
            shell("genePredToProt {input.gp} {params.twobit} {output.fa}")
