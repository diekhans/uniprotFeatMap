# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Maps UniProt and InterProScan protein annotations onto transcripts and then onto the genome,
emitting UCSC decorator BEDs. Also projects human annotations to other primate assemblies.
See README.md for terminology (canonical/non-canonical transcript, disruption, deletion,
`annotMapId`) and the per-program input/output lists.

## Commands

- `make lint` runs flake8 over the Python programs in `bin/` and `docs/bin/` plus `lib/uniprotmap`.
  Config is in setup.cfg (max-line-length 500, several E/W codes ignored). Default target is lint.
- `make test` runs everything except alignments: `cd tests && make test`.
- `make fulltest` adds `aligntest`, which needs a parasol cluster. Alignment tests run serially
  by design (parasol loses small jobs across concurrent short batches).
- Single test: `cd tests && make testUniprotAnnotsMapSP`. Every stage test takes its inputs from
  `tests/expected/`, not from the previous stage's output, so any test can run alone.
- `cd tests && make test nproc=1` forces single-process decorator building, which is the way to
  debug or profile `*AnnotsToDecorators`. `debug=yes` adds `--log-debug` to every program.
- Tests are output-vs-expected diffs. Regenerating `expected/` takes several passes; the procedure
  and the test-data fetch scripts are in tests/README.org and `tests/bin/`.
- `make -C docs` builds the flow diagrams (`docs/output/flow.pdf`) from `docs/bin/mkFlowGraph`.
- The snakemake pipeline is `rules/*.smk` plus the `lib/annotpipe/` config layer. A project
  supplies a Snakefile and a config.py and resides in its own repo; the build runs from a build
  directory that contains every product. `projs/hg38/` is the one project still in this tree.
  kznf-primate-domains is a sibling checkout that is its own project: hg38 plus nine primates
  and a hub. docs/pipeline.org is the design and the migration record.
- `bigtest/` and `hub/` are the superseded recursive-make build, driven by defs.mk and
  xspecies.defs.mk. `rules/hub.smk` replaces `hub/Makefile`.

## Architecture

Everything is a PSL alignment composed with kent's `pslMap`. Each stage produces PSL, and the
final stage turns PSL plus metadata into decorator BED.

Same-species chain:

    annot -> protCDS -> transcript -> genome

Cross-species chain (adds one `pslMap` step in the middle):

    annot -> protCDS -> srcTranscript -> targetTranscript -> targetGenome

`lib/uniprotmap/mapping.py` builds these as pipettor command pipelines (`pslMapMkCmd`,
`pslMapAnnots`). Protein coordinates are multiplied by 3 into CDS coordinates so spliced codons
survive the mapping. UniProt annotation coordinates are 1-based open-ended.

### Programs (bin/)

Each is standalone: argparse, `sys.path.insert` of `../lib`, `cli.parseOptsArgsWithLogging`,
`cli.ErrorHandler`. `defs.mk` exports a make variable per program.

- `uniprot|interproProteinTranscriptAlign` run the alignment batch, on parasol or slurm as
  `--batchSys` and the other `--batch*` options select.
- `uniprotProteinTranscriptMap` pairs protein/canonical-transcript alignments from UniProt
  metadata, then projects them to other isoforms through genomic coordinates (UTR masked so only
  CDS receives mappings). Protein alignment to non-canonical isoforms proved less accurate.
- `uniprotAnnotsMap` / `interproAnnotsMap` run the pslMap chain, with
  `--xspeciesTrans2TransPsl` selecting the cross-species chain.
- `uniprotAnnotsToDecorators` / `interproAnnotsToDecorators` produce the BED.
- `xspeciesTrans2GenomeMap` then `xspeciesTrans2TransMap` build the transcript-to-transcript
  alignment (chain map, `pslMapPostChain`, `pslRecalcMatch`); `xspeciesGencode2CatFilter` picks
  the best transcript ortholog. GENCODE-derived CAT matches on transcript accession; other gene
  sets need different criteria.
- `xspeciesAnalyze` compares mapped UniProt features against InterProScan features on the target.

### Library (lib/uniprotmap/)

- `geneset.py` is the gene set abstraction: `GeneSetMetadata` (genes/transcripts, indexed by id
  and by accession) plus `GeneSetData` (PSL and optional genePred, keyed by transcript id and
  chrom because PARs repeat ids). `geneSetFactory` dispatches on `GeneSetName` to `gencode.py`,
  `catgenes.py` (CAT1, metadata from a bigGenePred's columns) or `catgenes2.py` (CAT2, metadata
  from CAT's own `.gp_info`). Adding a gene set means a new module, an enum member, and a
  factory branch; each set has its own metadata format. CAT coding transcripts are selected by
  the genePred CDS rather than by biotype: CAT assigns biotypes such as `unknown_likely_coding`
  that the GENCODE vocabulary lacks, and filtering on it discards about a fifth of them.
- `metadata.py` defines the `*.ref.tsv` contract, which is the load-bearing invariant of the
  codebase. It parallels the annotation PSL file: `alignIdx` is the zero-based PSL line number,
  and rows also exist for annotations that failed to map (`alignIdx` None). Rows must stay in the
  same order as the UniProt annots.tab rows for that accession; `uniprotAnnotsMap` raises
  `OutOfSyncError` with a dump of both sides when they diverge.
- `annotMappings.py` rejoins PSL plus ref TSV into `TransAnnotMappings`, one per transcript, via
  `transAnnotMappingReader`. `annotLookupFunc` doubles as the annotation filter.
- `decoratorsBuilder.py` fans `TransAnnotMappings` over an `mp.Pool`. The processor is a
  forked-process global; workers return Exception objects instead of raising so the parent can
  chain them. Output goes through `sort` with a fixed key order. `nprocs=1` skips multiprocessing.
- `uniprotDecorators.py` and `interproDecorators.py` hold the `Decoration` subclasses whose
  `__slots__` order must match `etc/*Decoration.as`, plus the color assignment. UniProt colors
  are derived from kent `hg/utils/otto/uniprot/doUniprot`, adjusted so overlays stay visible.
- `mappingAnalysis.py` classifies partial mappings into `FeatureIndel`s (5'/3'/internal/full
  deletion, insertion), which is what makes disruption and deletion decorators.
- `align.py` drives the batch through `pycbio.snakemake.BatchRunner`, over `ParasolBatch` or
  `SlurmBatch` as `--batchSys` selects: split queries,
  UTR-hard-masked target FASTA, `bin/proteinTranscriptAlignJob` per job (blat `-q=prot -t=dnax`
  or blastall tblastn, then `pslMapPostChain`), then collect best-per-query/target pair.
- `depends.py` is a make-like done-file check (`runIfNotDone`, `runIfOutOfDate`) so an
  interrupted alignment work directory resumes instead of restarting. A failed batch can be
  re-run with `-batch=` and then have its done file touched.
- `conf.py` hardcodes the blast install path, which must match `bin/proteinTranscriptAlignJob`.

## Conventions

- `xxxId` includes the version, `xxxAcc` does not. `dropVersion` converts.
- `raw.psl` means an intermediate that is not yet fully filtered.
- `--interPrefix` on the mapping programs saves every pslMap intermediate and mapInfo file for
  debugging; `TmpOrSaveFile` plus `cleanTmpFiles` make that transparent to the code.
- New outputs are written with `fileOps.AtomicFileCreate`.
- In the org design docs, lines beginning with `->` (sometimes under a heading, as `** ->`) are
  markd's review comments on the text above them: decisions, corrections, open questions. Act on
  them and delete the comment; do not leave them in place or answer them inline.
- pycbio supplies TSV reading, PSL/genePred/BED/decoration, SymEnum, fileOps, and cli.
  pipettor runs subprocesses. Biopython only for FASTA parsing.
- Requires kent tools on PATH: pslMap, pslMapPostChain, pslRecalcMatch, pslProtToRnaCoords,
  pslCheck, blat, faSplit, faToTwoBit, genePredToFakePsl, bedToBigBed, bigBedToBed, hubCheck,
  tawk, tmlr.
