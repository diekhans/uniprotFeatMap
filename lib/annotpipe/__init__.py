"""
Configuration layer for the annotation pipeline.

Importable python with no snakemake dependency, so a Snakefile and a bin/ tool
derive the same paths and read the same catalogs.  This package lives in the
pipeline tree and holds no data: an application tree (projs/hg38, ...) supplies
the assembly catalog, the geneset definitions, and the results root.

- assemblies.py: the assembly catalog
- genesets.py: what a (assembly, geneset) pair is and how it is obtained
- annots.py: the annotation source registry
- paths.py: the path grammar, one product per attribute
"""
import os.path as osp

class AnnotPipeError(Exception):
    "configuration or catalog error"
    pass

# the pipeline tree, lib/annotpipe/__init__.py -> ../..
pipeline_root = osp.normpath(osp.join(osp.dirname(__file__), "../.."))
bin_dir = osp.join(pipeline_root, "bin")
etc_dir = osp.join(pipeline_root, "etc")
rules_dir = osp.join(pipeline_root, "rules")

def prog_path(prog):
    "absolute path to one of the pipeline's bin/ tools"
    path = osp.join(bin_dir, prog)
    if not osp.exists(path):
        raise AnnotPipeError(f"no such pipeline program: {path}")
    return path

def etc_path(name):
    "absolute path to a file in the pipeline's etc/, such as a decoration .as"
    path = osp.join(etc_dir, name)
    if not osp.exists(path):
        raise AnnotPipeError(f"no such pipeline etc file: {path}")
    return path
