"""
Common CLI parsing functions.
"""
from pycbio.snakemake import ParasolBatch, SlurmBatch
from uniprotmap.geneset import GeneSetName

PARASOL_BATCH_SYS = "parasol"
SLURM_BATCH_SYS = "slurm"
BATCH_SYSTEMS = (PARASOL_BATCH_SYS, SLURM_BATCH_SYS)

def cliAddBatchParameters(parser):
    """add the options selecting and configuring the batch system the alignment
    jobs run on.  Which settings apply depends on the system: parasol takes a
    hub, CPUs, memory and a job cap, while slurm also takes a time limit, a
    partition and an account."""
    parser.add_argument("--batchSys", choices=BATCH_SYSTEMS, default=PARASOL_BATCH_SYS,
                        help="""batch system to run the alignment jobs on""")
    parser.add_argument("--paraHost", default=None,
                        help="""parasol hub to run para on, when it is not this host""")
    parser.add_argument("--batchCpus", type=int, default=None,
                        help="""CPUs per job""")
    parser.add_argument("--batchMem", default=None,
                        help="""memory per job, as the batch system spells it""")
    parser.add_argument("--batchTime", default=None,
                        help="""slurm time limit per job""")
    parser.add_argument("--batchPartition", default=None,
                        help="""slurm partition""")
    parser.add_argument("--batchAccount", default=None,
                        help="""slurm account""")
    parser.add_argument("--batchMaxJobs", type=int, default=None,
                        help="""maximum jobs running at once""")

def batchSystemFromOpts(opts, logDir):
    """the pycbio batch system the options select.  logDir collects per-task
    output, which is where the output of a failed slurm task is; parasol keeps
    its own output in the batch directory and does not use it."""
    if opts.batchSys == SLURM_BATCH_SYS:
        return SlurmBatch(logDir, cpus=opts.batchCpus, mem=opts.batchMem,
                          time=opts.batchTime, partition=opts.batchPartition,
                          account=opts.batchAccount, max_concurrent=opts.batchMaxJobs)
    else:
        return ParasolBatch(para_host=opts.paraHost, cpu=opts.batchCpus,
                            mem=opts.batchMem, max_jobs=opts.batchMaxJobs)

def cliAddGeneSetParameters(parser, *, inclMetadata=False, inclTransGenomePsl=False,
                            inclTransGenomeGp=False, inclTransFa=False):
    """add the requested position parameters to a parser. A geneSet name is
    always required."""
    parser.add_argument("geneSetName", type=GeneSetName, choices=GeneSetName,
                        help="""name of gene set""")
    if inclMetadata:
        parser.add_argument("geneSetMetadata",
                            help="""Metadata file for the GeneSet, format depends on which set (input)""")
    if inclTransGenomePsl:
        parser.add_argument("trans2GenomePsl",
                            help="""Transcript genome alignment; often from genePredToPsl. For cross-species mapping, this should be the target species transcript alignments. (input)""")
    if inclTransGenomeGp:
        parser.add_argument("transGenomeGp",
                            help="""Transcript genome alignment; often from genePredToPsl. For cross-species mapping, this should be the target species transcript alignments. (input)""")
    if inclTransFa:
        parser.add_argument("transFa",
                            help="""Transcript FASTA file. (input)""")
