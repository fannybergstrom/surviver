#!/usr/bin/env bash
#SBATCH --job-name=mf08-compile
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
cd "${MF15_BUNDLE:?Set MF15_BUNDLE to the unpacked bundle}"
if [[ -n "${MF15_CLUSTER_SETUP:-}" ]]; then source "$MF15_CLUSTER_SETUP"; fi
export MAKEFLAGS=-j1
Rscript --vanilla -e 'p<-c("cmdstanr","posterior","jsonlite","ggplot2");bad<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(bad))stop("Install R packages: ",paste(bad,collapse=", "));cmdstanr::cmdstan_path()'
Rscript --vanilla run.R compile "$PWD"
