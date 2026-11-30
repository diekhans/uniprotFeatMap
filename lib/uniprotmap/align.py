"""
common routing to support alignments on a batch system
"""
from os import path as osp
from collections import namedtuple
import re
import glob
import shlex
import pipettor
import pyfastx
from pycbio.snakemake import BatchRunner
from pycbio.sys import fileOps
from pycbio.hgdata.psl import PslReader
from uniprotmap import conf, prMsg
from uniprotmap.depends import runIfNotDone, runIfOutOfDate, getDoneFile

DEFAULT_QUERY_SPLIT_APPROX_SIZE = 25000

proteinTranscriptAlignJob = osp.normpath(osp.join(osp.dirname(__file__), "../../bin/proteinTranscriptAlignJob"))

class AlignError(Exception):
    pass

class FastaRec(namedtuple("FastaRec", ("name", "comment", "seq"))):
    """One FASTA record.  The comment is the header past the name, empty when
    there is none, so header is the whole header line without the '>'."""
    __slots__ = ()

    @property
    def header(self):
        return self.name if self.comment == "" else self.name + ' ' + self.comment

    def write(self, faFh):
        print('>' + self.header, file=faFh)
        print(self.seq, file=faFh)

def fastaReader(faFile):
    "read a FASTA, compressed or not, as FastaRec objects"
    for name, seq, comment in pyfastx.Fastx(faFile, comment=True):
        yield FastaRec(name, "" if comment is None else comment, seq)

def splitCompoundFastaHeader(faRec):
    "convert >idA|idB|idC to >idA idB idC, returning the edited record"
    if faRec.name.find('|') < 0:
        return faRec
    idParts = faRec.name.split('|')
    comment = idParts[1:] + ([faRec.comment] if faRec.comment != "" else [])
    return FastaRec(idParts[0], ' '.join(comment), faRec.seq)

##
# BLAST alignments
##
def _buildBlastTransIndex(transFa, workDir):
    logFile = osp.join(workDir, "formatdb.log")
    pipettor.run([osp.join(conf.blastDir, "formatdb"),
                  "-l", logFile, "-i", transFa, "-p", "F"])

##
# batch alignments
#
# A job line is a plain argv with no shell metacharacters, which both batch
# systems run as-is: parasol execs the whitespace-split line, and slurm evals it
# through --wrap.  That is why the parasol-only `{check out exists}` wrapper is
# not used; a job that fails still fails the batch through its exit status.
##
ALIGN_BATCH_NAME = "aligns"

def _makeJobCmd(alignCmd, targetDbFa, queryFa, alignDir):
    outPsl = osp.join(alignDir, osp.basename(queryFa) + ".psl")
    return " ".join(shlex.quote(str(arg))
                    for arg in (*alignCmd, targetDbFa, queryFa, outPsl))

def _makeJobCmds(alignCmd, queriesDir, targetDbFa, alignDir):
    "one command line per split query FASTA"
    cmds = [_makeJobCmd(alignCmd, targetDbFa, queryFa, alignDir)
            for queryFa in _queryListSplitFas(queriesDir)]
    if len(cmds) == 0:
        raise AlignError(f"no split query FASTAs in {queriesDir}, so there are no alignment jobs")
    return cmds

def _runBatch(alignCmdPre, queriesDir, targetDbFa, alignDir, alignBatchDir, batchSystem):
    "alignCmdPre is list of program and initial arguments"
    fileOps.ensureDir(alignBatchDir)
    cmds = _makeJobCmds(alignCmdPre, queriesDir, targetDbFa, alignDir)
    runner = BatchRunner(alignBatchDir, batchSystem)
    try:
        runner.run(ALIGN_BATCH_NAME, cmds)
    except Exception as ex:
        raise AlignError("alignment batch failed; correct the problem and rerun, as reported above,\n"
                         "then touch " + getDoneFile(alignDir)) from ex

##
# Alignment query setup
##
def _queryGetSplitPrefix(queriesDir):
    return osp.join(queriesDir, "query")

def _queryListSplitFas(queriesDir):
    return sorted(glob.glob(_queryGetSplitPrefix(queriesDir) + "*"))

def _filterEditRec(faRec, filterEditFunc):
    return faRec if filterEditFunc is None else filterEditFunc(faRec)

def _queryFilterEditFasta(queryFa, outFaFh, filterEditFunc):
    for faRec in fastaReader(queryFa):
        faRec = _filterEditRec(faRec, filterEditFunc)
        if faRec is not None:
            faRec.write(outFaFh)

def _queryBuildDb(queryFa, queriesDir, filterEditFunc, approxSize):
    """Split a query FASTA.  If filterEditFunc is not None, it is passed each
    FASTA record and returns the record to include, possibly edited, or None to
    drop it.
    """
    fileOps.ensureDir(queriesDir)
    # make sure there are no old files that could cause problems
    fileOps.rmFiles(*_queryListSplitFas(queriesDir))
    with pipettor.Popen(["faSplit", "about", "/dev/stdin", approxSize, _queryGetSplitPrefix(queriesDir)], 'w') as outFaFh:
        _queryFilterEditFasta(queryFa, outFaFh, filterEditFunc)

##
# Alignment target setup
##
def _targetMaskUtrRec(faRec):
    """target record with the lower-case UTR hard-masked, leaving the upper-case
    CDS alignable.  Target db records carry the name alone."""
    return FastaRec(faRec.name, "", re.sub('[a-z]', 'N', faRec.seq))

def _targetMakeUtrMaskedFasta(inFa, outFa, filterEditFunc):
    """
    Create FASTA with lower-case UTR hard-masked
    """
    with fileOps.opengz(outFa, 'w') as outFh:
        for faRec in fastaReader(inFa):
            faRec = _filterEditRec(faRec, filterEditFunc)
            if faRec is not None:
                _targetMaskUtrRec(faRec).write(outFh)

def _targetBuildDb(transFa, transDbFa, algo, filterEditFunc, targetDir):
    """build alignment target database for all transcripts were filterFunc(id) returns True"""
    fileOps.ensureDir(targetDir)
    fileOps.ensureFileDir(transDbFa)
    _targetMakeUtrMaskedFasta(transFa, transDbFa, filterEditFunc)
    if algo == "blast":
        _buildBlastTransIndex(transDbFa, targetDir)

##
# alignment results collection
##
def _queryTargetPairPslReader(inPslFh):
    """read batches with same set of name query and target names Input mushed
    be sorted by (target, query)."""
    # Batch program has already discards PSLs that are not ++ alignments,
    pairedPsls = []
    for psl in PslReader(inPslFh):
        if len(pairedPsls) == 0:
            pairedPsls.append(psl)
        elif ((psl.qName == pairedPsls[0].qName) and
              (psl.tName == pairedPsls[0].tName)):
            pairedPsls.append(psl)
        else:
            yield pairedPsls
            pairedPsls = [psl]
    if len(pairedPsls) > 0:
        yield pairedPsls

def _selectPairedPsls(pairedPsls, filterFunc):
    # all have same query/target
    if not filterFunc(pairedPsls[0]):
        return None
    if len(pairedPsls) > 1:
        # most query aligned wins
        pairedPsls.sort(key=lambda p: p.qCover, reverse=True)
    return pairedPsls[0]

def _processAlignedPsls(inPslFh, outPslFh, filterFunc):
    for pairedPsls in _queryTargetPairPslReader(inPslFh):
        psl = _selectPairedPsls(pairedPsls, filterFunc)
        if psl is not None:
            psl.write(outPslFh)

def _combinePairAligns(alignDir, prot2TransPslFile, filterFunc):
    "concatenate, filter, and sort by tName (transcript))"

    findSortCmd = (["find", alignDir, "-name", "*.fa.psl", "-print0"],
                   ["sort", "-k14,14", "-k10,10", "--files0-from=-"])
    with pipettor.Popen(findSortCmd, 'r') as inPslFh:
        with fileOps.opengz(prot2TransPslFile, 'w') as outPslFh:
            _processAlignedPsls(inPslFh, outPslFh, filterFunc)

##
# overall pipeline, parameterized with files and functions.
##
def proteinTranscriptAlign(protFa, transFa, prot2TransPslFile, algo, workDir, batchSystem, *,
                           queryFaEditFilterFunc=None, targetFaEditFilterFunc=None, alignFilterFunc=None,
                           querySplitSize=DEFAULT_QUERY_SPLIT_APPROX_SIZE):
    """The two FASTA filter functions are passed a FastaRec and return the record
    to include, possibly edited, or None to drop it.  alignFilterFunc is passed a
    PSL and returns True to keep it.  batchSystem is a pycbio.snakemake batch
    system, from clisupport.batchSystemFromOpts."""
    targetDir = osp.join(workDir, "transDb")
    transDbFa = osp.join(targetDir, "transDb.fa")
    with runIfNotDone(targetDir, depends=transFa) as do:
        if do:
            prMsg("building target transcript database")
            _targetBuildDb(transFa, transDbFa, algo, targetFaEditFilterFunc, targetDir)

    queryDir = osp.join(workDir, "queryDir")
    with runIfNotDone(queryDir, depends=protFa) as do:
        if do:
            prMsg("split proteins")
            _queryBuildDb(protFa, queryDir, queryFaEditFilterFunc, querySplitSize)

    alignDir = osp.join(workDir, "aligns")
    with runIfNotDone(alignDir, doneDepends=[targetDir, queryDir]) as do:
        if do:
            prMsg("running alignment batch")
            _runBatch([proteinTranscriptAlignJob, algo], queryDir, transDbFa, alignDir,
                      osp.join(workDir, "batch"), batchSystem)

    with runIfOutOfDate(prot2TransPslFile, doneDepends=alignDir) as do:
        if do:
            prMsg("combining alignments")
            with fileOps.AtomicFileCreate(prot2TransPslFile) as tmpPslFile:
                _combinePairAligns(alignDir, tmpPslFile, alignFilterFunc)
    prMsg("finished")
