import os
import re
exec(open("config").read())

# Differential analysis of the MCC-seq CpG methylation (replaces the R loops of 01_custom_preprocessing.sh):
#   03_bsseq.Rmd (bsseq::read.bismark on the bismark cov.gz, coverage filter, bs.rds, beta / mval matrices)
#   -> 04_da.Rmd (DSS::DMLfit.multiFactor + DMLtest.multiFactor on the first term of the formula, ewas4combp bed.gz,
#      and DSS::callDMR regions dmrdss_* when there are any)
#   -> 04_combp.Rmd (comb-p DER per seed threshold: slk / fdr / regions-t bed, annotation and enrichment of the regions)
# Unlike GSE310360 (ChIP-seq, featureCounts on peaks<N>), the feature set here is the CpG set of bs.rds: a single
#   prefix ("bsseq"). 04_da.Rmd names the ewas bed WITHOUT the prefix (prefix3 = <gse>_<mfn>_~<formula>), so several
#   prefixes would make two da jobs write the same bed -> the guard below.
# Each Rmd is rendered from a uniquely named copy (.render_XXXXXXXX.Rmd): parallel renders of the same Rmd would share <Rmd>.knit.md.
# FORCE=TRUE of the former loop: snakemake -R <rule> (e.g. -R bsseq to rebuild bs.rds and redo everything downstream,
#   -R da to redo the models).
#
# snakemake -k -s 04_differential_analysis.py --cores 16 -pn
# on DRAC
# snakemake -k -s 04_differential_analysis.py --jobs 50 --cluster "sbatch --account=def-trasler --time=6:0:0 --mem-per-cpu=3G --nodes=1 --ntasks=1 --cpus-per-task={threads} " --latency-wait 60 -pn

include: "04_differential_analysis_sa.py"   # prefixes, model_func_names, models, pval_threshs, count

if len(prefixes) != 1:
  raise WorkflowError("04_differential_analysis_sa.py: exactly one prefix is supported (04_da.Rmd writes "
                      "ewas4combp_<gse>_<model_func_name>_~<formula>.bed.gz, without the prefix); got: " + str(prefixes))
prefix0 = prefixes[0]   # the only prefix: written into the names of rule da, whose ewas bed carries no wildcard prefix
                        # (snakemake requires all the outputs of a rule to share the same wildcards)

# the permuted models (models_rnd of 04_differential_analysis_sa.py, built by exp_grp.R) stop after da: they are
#   there for the null distribution of the per-CpG statistics, not for DER. Listed by name rather than matched on a
#   substring, because the permuted term is named after the permuted variable (log2DDEugg44rnd<i>, age<i>, ...).
models_rnd   = models_rnd if "models_rnd" in dir() else []
models_combp = [model for model in models if model not in models_rnd]

ewas = ["ewas4combp_"+gse+"_"+model_func_name+"_~"+model+".bed.gz"                                 for model in models for model_func_name in model_func_names]
das  = ["04_da_"+gse+"_"+prefix+"_"+model_func_name+"_~"+model+".html"                          for prefix in prefixes for model in models for model_func_name in model_func_names]
ders = ["dmrcombp_"+prefix+"_"+model_func_name+"_~"+model+"_"+thresh+".regions-t.bed"           for prefix in prefixes for model in models_combp for model_func_name in model_func_names for thresh in pval_threshs]

wildcard_constraints:
  prefix          = "[a-z]+[0-9]*",
  model_func_name = "[a-z0-9]+",
  # model terms: a letter then letters, digits and _ (log2DDEugg44, hiloDDE, tss_ratio), joined by +
  formula         = "[A-Za-z][A-Za-z0-9_]*(\\+[A-Za-z][A-Za-z0-9_]*)*",
  # comb-p seed: 0.05 or 1e-3
  thresh          = "(?:[0-9]*\\.[0-9]+|[0-9]+e-[0-9]+)"

# render an Rmd with R variables, from a uniquely named copy in the project dir (children are found, parallel renders do not share <Rmd>.knit.md)
def render(rmd, rvars, html):
  return """
tmprmd=$(mktemp -p . --suffix=.Rmd .render_XXXXXXXX)
trap "rm -f $tmprmd" EXIT
cp """+rmd+""" $tmprmd
Rscript -e '""" + rvars + """ rmarkdown::render("'$tmprmd'", output_file="""+'"'+html+'"'+""")'
"""

env = """
set +u
source ~/conda_config.sh
conda activate rrbs_env
set -u
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
"""

localrules: target

rule target:
    threads: 1
    message: "-- Rule target completed. --"
    input:
      ewas,
      das,
      ders,
    shell:"""
echo workflow \"04_differential_analysis.py\" completed at `date`.
          """


# inputs of bs.rds: the bismark cov.gz of the samples (samples.Rmd builds e$covgz from samples.R and config), so that
#   new cov.gz trigger the rebuild and everything downstream. They live in datashare and are NOT synced locally (only
#   bs.rds is): declared only when they are all there, otherwise snakemake would refuse to build the DAG here with
#   "Missing input files for rule bsseq" although bs.rds is present and up to date.
def c(*args): return list(args)   # to read samples.R
exec(open("samples.R").read())
covgz = ["/home/chuffarf/projects/datashare/"+gse+"/"+species+"_"+annotation+"_"+version+"."+s+
         "_R1_val_1_bismark_bt2_"+sr_or_pe.lower()+"_sortedbyname.deduplicated.CpG_report.merged_CpG_evidence.cov.gz"
         for s in samples]
def bsseq_inputs(wildcards):
  ret = {"rmd": "03_bsseq.Rmd", "samples": "samples.R"}
  if all(os.path.exists(f) for f in covgz):
    ret["covgz"] = covgz
  return ret

rule bsseq:
    # bsseq::read.bismark on the cov.gz, standard chromosomes, coverage filter (>=10x in >=80% of the samples),
    #   bs.rds and the beta / mval matrices (COUNT = TRUE); PCA and latent factors of the CpG set
    input: unpack(bsseq_inputs)
    output:
      html = "03_bsseq.html",
      bs   = "bs.rds",
      beta = "datashare/"+gse+"/beta_matrix.rds",
      mval = "datashare/"+gse+"/mval_matrix.rds",
    threads: 32   # single threaded (SerialParam); 8 cpus for the memory of the CpG x samples matrix (--mem-per-cpu=3G)
    shell: env + render("03_bsseq.Rmd", 'gse = "'+gse+'"; prefix = "'+prefixes[0]+'"; COUNT = '+count+';', "{output.html}")


rule da:
    # DSS::DMLfit.multiFactor ~<formula> then DMLtest.multiFactor on the first term of the formula (beta-binomial,
    #   dispersion shrunk per CpG); per-CpG table, ewas bed for comb-p, and the DSS::callDMR regions when there are any
    #   (dmrdss_*, conditional: not declared as outputs)
    input:
      rmd = "04_da.Rmd",
      bs  = "bs.rds",
    output:
      html = "04_da_"+gse+"_"+prefix0+"_{model_func_name}_~{formula}.html",
      ewas = "ewas4combp_"+gse+"_{model_func_name}_~{formula}.bed.gz",
    threads: 4
    shell: env + render("04_da.Rmd", 'gse = "'+gse+'"; prefix = "'+prefix0+'"; model_func_name = "{wildcards.model_func_name}"; model_formula = "~{wildcards.formula}";', "{output.html}")


rule combp:
    # comb-p (--step 100 -c 5 --dist 1000 --region-filter-p 0.05 --region-filter-n 3), seed threshold <thresh>;
    #   DER, their annotation and the enrichment plots of 04_combp.Rmd
    input:
      rmd  = "04_combp.Rmd",
      ewas = "ewas4combp_"+gse+"_{model_func_name}_~{formula}.bed.gz",
      beta = "datashare/"+gse+"/beta_matrix.rds",   # s$data of 04_combp.Rmd (methylation profile of the regions)
    output:
      html    = "04_combp_"+gse+"_{prefix}_{model_func_name}_~{formula}_{thresh}.html",
      regions = "dmrcombp_{prefix}_{model_func_name}_~{formula}_{thresh}.regions-t.bed",
      slk     = "dmrcombp_{prefix}_{model_func_name}_~{formula}_{thresh}.slk.bed.gz",
      fdr     = "dmrcombp_{prefix}_{model_func_name}_~{formula}_{thresh}.fdr.bed.gz",
      bed     = "dmrcombp_{prefix}_{model_func_name}_~{formula}_{thresh}.bed",
    threads: 4
    shell: env + render("04_combp.Rmd", 'gse = "'+gse+'"; prefix = "{wildcards.prefix}"; model_func_name = "{wildcards.model_func_name}"; model_formula = "~{wildcards.formula}"; pval_thresh = "{wildcards.thresh}";', "{output.html}")
