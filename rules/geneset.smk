##
# The geneset provider: the products every downstream stage takes, whatever the
# geneset came from.
#
# Requires globals: P, GENESETS
#
# Only the gencode kind is implemented.  The cat kind (bigBedToBed for the
# metadata, bigGenePredToGenePred for the transcripts, then the same three
# derivations) lands with cross-species projection, along with the per-geneset
# chrom.sizes that only CAT genesets need.
##
from pycbio.snakemake import timed

def geneset_assembly(wildcards):
    return GENESETS.get_def(wildcards.gs).assembly

rule geneset_meta:
    """geneset metadata.  For GENCODE this is the import metadata as-is; the
    tools select coding transcript types themselves."""
    input:
        meta=P.gencode_meta.template,
    output:
        meta=P.geneset_meta.template,
    shell:
        "mkdir -p $(dirname {output.meta}) && ln -sf $(realpath {input.meta}) {output.meta}"

rule geneset_rna_gp:
    """coding transcripts only: those with a CDS"""
    input:
        gp=P.gencode_gp.template,
    output:
        gp=P.rna_gp.template,
    run:
        with timed("geneset_rna_gp"):
            shell("tawk '$6 < $7' {input.gp} > {output.gp}")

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

rule geneset_rna_fa:
    """transcript sequences with the CDS upper case and UTR lower case, which is
    what the protein alignment stage masks on"""
    input:
        gp=P.rna_gp.template,
    output:
        fa=P.rna_fa.template,
    params:
        twobit=lambda w: geneset_assembly(w).twobit,
    run:
        with timed("geneset_rna_fa"):
            shell("getRnaPred -cdsUpper -genomeSeqs={params.twobit} no {input.gp} all {output.fa}")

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
