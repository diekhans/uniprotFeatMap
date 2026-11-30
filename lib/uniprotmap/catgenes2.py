"""
GeneSet implementation for CAT output described by a .gp_info table.

This is CAT's own metadata format, as distinct from CAT1, where the metadata is
the column set of a bigGenePred.  Column order and the full column set vary
between CAT runs, so rows are read by name.  Only these columns are required:

    gene_id transcript_id gene_biotype transcript_biotype source_gene_common_name

The input is the geneset's coding-transcript metadata, selected from the CAT
.gp_info by rules/geneset.smk.  Coding transcripts are selected by the CDS of
the genePred rather than by biotype: CAT assigns transcript_biotype values such
as unknown_likely_coding that are absent from the GENCODE vocabulary, and
filtering on that vocabulary discards about a fifth of the coding transcripts.

Protein ids are the transcript id with _prot appended, which is what
genePredToProt -protIdSuffix=_prot produces.
"""
from pycbio.tsv import TsvReader
from uniprotmap.geneset import GeneSet, GeneSetError, geneSetLoadAnnotPsl, geneSetLoadAnnotGp

PROTEIN_ID_SUFFIX = "_prot"

# what CAT writes in a column that does not apply to a row
NOT_AVAILABLE = "N/A"

REQUIRED_COLUMNS = ("gene_id", "transcript_id", "gene_biotype",
                    "transcript_biotype", "source_gene_common_name")

def proteinIdForTranscript(transId):
    "protein id that genePredToProt -protIdSuffix=_prot assigns to a transcript"
    return transId + PROTEIN_ID_SUFFIX

def valueOrNone(val):
    "None for a column CAT marked as not applying to the row"
    return None if val == NOT_AVAILABLE else val

def _checkColumns(reader):
    missing = sorted(set(REQUIRED_COLUMNS) - set(reader.columns))
    if missing:
        raise GeneSetError(f"CAT gp_info metadata '{reader.fileName}' is missing column(s) "
                           f"{', '.join(missing)}; the geneset metadata is selected from the "
                           "CAT .gp_info, which must retain all of " + ' '.join(REQUIRED_COLUMNS))

def _addTranscript(geneSet, row):
    geneSet.meta.addTranscript(row.gene_id, valueOrNone(row.source_gene_common_name),
                               row.gene_biotype, row.transcript_id, row.transcript_biotype,
                               proteinIdForTranscript(row.transcript_id))

def _loadMetadata(geneSet, geneSetMetadata):
    """read CAT gp_info metadata.  Every row is used; the coding transcripts
    were selected when this file was built."""
    with TsvReader(geneSetMetadata) as reader:
        _checkColumns(reader)
        for row in reader:
            _addTranscript(geneSet, row)

def cat2GeneSetFactory(geneSetName, *, geneSetMetadata=None, trans2GenomePslFile=None,
                       transGenomeGpFile=None, transFa=None):
    """load CAT gp_info data as requested"""

    geneSet = GeneSet(geneSetName)
    if geneSetMetadata is not None:
        _loadMetadata(geneSet, geneSetMetadata)
    if trans2GenomePslFile is not None:
        geneSetLoadAnnotPsl(geneSet.data, trans2GenomePslFile)
    if transGenomeGpFile is not None:
        geneSetLoadAnnotGp(geneSet.data, transGenomeGpFile)
    geneSet.transFa = transFa
    geneSet.finish()
    return geneSet
