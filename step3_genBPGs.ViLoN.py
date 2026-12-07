#!/usr/bin/python3
# -*- coding: utf-8 -*-
# step3: genBPGs (merged)
#
# Convert each ranked list written by step2 into a bi-partite graph
# (bpg) of KEGG pathways and GO processes with tools/genBPGs.pl, using
# the GO and KEGG gene-set data files from the code root.
#
# Run FROM the output root (the directory the step1/step2 artifacts
# are in):
#
#     cd <outroot>
#     snakemake -s <code-root>/step3_genBPGs.ViLoN.py -j N
#
# create a DAG: snakemake -s step3_genBPGs.ViLoN.py --dag | dot -Tpdf > dag.pdf # visualization of this particular computation; does not always work (needs more dependencies; see Snakemake online, for more details)
#
# The perl panel and the gene-set files are resolved against the code
# root (this file's own directory), so the working directory only
# needs the step2 outputs.  The input file names carry no cancer-type
# or method tokens the rules care about: everything found in
# normalized/ is converted.

import os
from os import listdir
from os.path import abspath, isfile, join

def _is_code_root(d):
    return isfile(join(d, 'tools', 'genBPGs.pl'))

def _code_root():
    ## code-root resolution (mirrors vilon_common.R on the R side):
    ##   1. the VILON_ROOT environment variable
    ##   2. this file's own directory (the script lives at the code root)
    ##   3. the CWD (running from inside the repo)
    ## (workflow.snakefile, not __file__: under snakemake >= 8 the job
    ## subprocess execs the workflow file, so __file__ points into the
    ## snakemake package.)
    r = os.environ.get('VILON_ROOT', '')
    if r:
        r = abspath(r)
        if not _is_code_root(r):
            raise SystemExit("VILON_ROOT is set to '%s' but it is not a "
                              "ViLoN code root (missing tools/genBPGs.pl)." % r)
        return r
    cands = []
    try:
        cands.append(os.path.dirname(abspath(workflow.snakefile)))
    except NameError:
        pass
    cands.append(os.getcwd())
    for c in cands:
        if _is_code_root(c):
            return c
    raise SystemExit("Cannot locate the ViLoN code root: set the "
                     "VILON_ROOT environment variable to the repo "
                     "directory, or run from the repo.")

## PROGZ ## (resolved against the code root)
ROOT = _code_root()
PNL = join(ROOT, 'tools', 'genBPGs.pl')
PNL_MODE='abs'

## VARIABLES ## (working root = CWD, flat model)
INDIR='normalized/'
OUTDIR='bpgs/'

INFILES = [f for f in listdir(INDIR) if isfile(join(INDIR, f))]
INFILES = ''.join(INFILES).replace('.P.rnk', ' ').split()

def _gene_sets():
    ## GO/KEGG gene-set tables: the working root's data/ first (the flat
    ## online model: uploads and the compare harness carry their own
    ## gene-set extracts there; a user running from the repo root finds
    ## the repo's own data/ as the CWD, so nothing changes for them),
    ## the code root's data/ as fallback.  BOTH files come from the same
    ## place: the bpg dimensions are set by these files, and step4
    ## resolves its node labels with the same rule.
    cwd_data = join(os.getcwd(), 'data')
    go_cwd = join(cwd_data, 'c5.bp.v6.0.symbols.tsv')
    kegg_cwd = join(cwd_data, 'c2.cp.kegg.v6.0.symbols.tsv')
    if isfile(go_cwd) and isfile(kegg_cwd):
        return (go_cwd, kegg_cwd)
    return (join(ROOT, 'data', 'c5.bp.v6.0.symbols.tsv'),
            join(ROOT, 'data', 'c2.cp.kegg.v6.0.symbols.tsv'))

GO, KEGG = _gene_sets()

########################
### --- WORKFLOW --- ###
########################

### TRIGGER ###
rule all:
        input: expand(OUTDIR+'{infile}.bpg', infile=INFILES)

###  ###
rule p2bpg:
        input: INDIR+'{infile}.P.rnk'
        output: OUTDIR+'{infile}.bpg'
        run:
            ## mkdir: the output dir may not exist yet (the shell
            ## redirect would fail otherwise)
            shell("mkdir -p {OUTDIR} && perl {PNL} {input} {GO} {KEGG} {PNL_MODE} > {output}")
