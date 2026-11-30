##
# The geneset provider: the products every downstream stage takes, whatever the
# geneset came from.
#
# Requires globals: P, GENESETS
#
# Three kinds, and the products they share.  A gencode geneset starts from a UCSC
# import, a cat geneset from an assembly hub's CAT bigBed, and a cat_gp_info
# geneset from CAT's own .gp and .gp_info pair.  rna.psl is derived the same way
# for all three, so the kinds differ only in how rna.gp, rna.fa and the metadata
# table are made:
#
#   gencode      gp: CDS filter of the import   fa: getRnaPred -cdsUpper
#   cat          gp: bigGenePredToGenePred      fa: pslToBed then twoBitToFa
#   cat_gp_info  gp: CDS filter of the CAT gp   fa: getRnaPred -cdsUpper
#
# Coding selection for cat_gp_info is by CDS rather than by biotype: CAT assigns
# transcript_biotype values such as unknown_likely_coding that are absent from
# the GENCODE vocabulary, and filtering on that vocabulary discards about a fifth
# of the coding transcripts.
#
# The metadata table is the gencode import as-is, or a geneset product selected
# from the CAT gp_info.  The cat kind has neither, which it needs only once
# interproscan or xspeciesAnalyze is wired up.
##
from pycbio.snakemake import timed
from annotpipe import prog_path
from annotpipe.genesets import GenesetKind

# kinds whose rna.gp is the CDS-coding subset of an upstream genePred, and whose
# transcript sequences therefore come from that genePred
GP_CDS_FILTER_KINDS = (GenesetKind.gencode, GenesetKind.cat_gp_info)

def geneset_assembly(wildcards):
    return GENESETS.get_def(wildcards.asm, wildcards.gs).assembly

def geneset_kind(wildcards):
    return GENESETS.get_def(wildcards.asm, wildcards.gs).kind

def geneset_gp_input(wildcards):
    "the snapshot rna.gp is derived from, per kind"
    kind = geneset_kind(wildcards)
    if kind is GenesetKind.gencode:
        return P.gencode_gp(asm=wildcards.asm, gs=wildcards.gs)
    elif kind is GenesetKind.cat_gp_info:
        return P.cat_gp(asm=wildcards.asm, gs=wildcards.gs)
    else:
        return P.cat_bb(asm=wildcards.asm, gs=wildcards.gs)

def geneset_meta_input(wildcards):
    """The metadata table the tools read.  For a gencode geneset that is the
    import snapshot as-is, since the tools select coding transcript types
    themselves.  A cat_gp_info geneset has its own selected copy."""
    kind = geneset_kind(wildcards)
    if kind is GenesetKind.gencode:
        return P.gencode_meta(asm=wildcards.asm, gs=wildcards.gs)
    elif kind is GenesetKind.cat_gp_info:
        return P.geneset_meta(asm=wildcards.asm, gs=wildcards.gs)
    else:
        raise Exception(f"geneset '{wildcards.gs}' on '{wildcards.asm}' has no metadata table:"
                        " the cat provider grows one when interproscan or xspeciesAnalyze needs it")

rule geneset_rna_gp:
    """coding transcripts of the geneset.  A GENCODE import and a CAT genePred
    both hold every transcript, so they are filtered to those with a CDS; a CAT
    bigBed was filtered when it was snapshotted."""
    input:
        src=geneset_gp_input,
    output:
        gp=P.rna_gp.template,
    params:
        kind=lambda w: geneset_kind(w),
    run:
        with timed("geneset_rna_gp"):
            if params.kind in GP_CDS_FILTER_KINDS:
                shell("tawk '$6 < $7' {input.src} > {output.gp}")
            else:
                shell("bigGenePredToGenePred {input.src} {output.gp}")

rule geneset_meta:
    """cat_gp_info kind only: the gp_info rows for the coding transcripts, which
    is the metadata table the tools read for a CAT2 gene set"""
    input:
        gp_info=P.cat_gp_info.template,
        gp=P.rna_gp.template,
    output:
        meta=P.geneset_meta.template,
    params:
        prog=prog_path("catGpInfoSelect"),
    run:
        with timed("geneset_meta"):
            shell("{params.prog} {input.gp_info} {input.gp} {output.meta}")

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
    if geneset_kind(wildcards) in GP_CDS_FILTER_KINDS:
        return P.rna_gp(asm=wildcards.asm, gs=wildcards.gs)
    else:
        return P.rna_bed(asm=wildcards.asm, gs=wildcards.gs)

rule geneset_rna_fa:
    """transcript sequences.  Where they come from a genePred the CDS is upper
    case and the UTR lower case, which is what the protein alignment stage masks
    on.  The cat kind is only ever a mapping target, where case does not
    matter."""
    input:
        src=geneset_fa_input,
    output:
        fa=P.rna_fa.template,
    params:
        kind=lambda w: geneset_kind(w),
        twobit=lambda w: geneset_assembly(w).twobit,
    run:
        with timed("geneset_rna_fa"):
            if params.kind in GP_CDS_FILTER_KINDS:
                shell("getRnaPred -cdsUpper -genomeSeqs={params.twobit} no {input.src} all {output.fa}")
            else:
                shell("twoBitToFa -bed={input.src} {params.twobit} {output.fa}")

def geneset_prot_id_suffix(wildcards):
    """CAT gene sets have no protein ids of their own, so catgenes2 derives them
    from the transcript id; the suffix here must match what it appends.  GENCODE
    metadata names real protein accessions, so its proteins keep their own ids."""
    if geneset_kind(wildcards) is GenesetKind.cat_gp_info:
        return "-protIdSuffix=_prot"
    else:
        return ""

rule geneset_prot_fa:
    """translated CDS.  Nothing in the UniProt build reads this: it is what an
    interproscan source would take as its proteins."""
    input:
        gp=P.rna_gp.template,
    output:
        fa=P.prot_fa.template,
    params:
        twobit=lambda w: geneset_assembly(w).twobit,
        id_suffix=geneset_prot_id_suffix,
    run:
        with timed("geneset_prot_fa"):
            shell("genePredToProt {params.id_suffix} {input.gp} {params.twobit} {output.fa}")
