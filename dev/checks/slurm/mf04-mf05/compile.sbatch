#!/usr/bin/env bash
#SBATCH --job-name=surviver-compile
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
cd "${MF45_BUNDLE:?MF45_BUNDLE must point to the unpacked bundle}"
if [[ -n "${MF45_CLUSTER_SETUP:-}" ]]; then source "$MF45_CLUSTER_SETUP"; fi
export MAKEFLAGS=-j1
if [[ -n "${CMDSTAN:-}" ]]; then export CMDSTAN; fi
Rscript --vanilla -e 'p<-c("cmdstanr","posterior","jsonlite","ggplot2","scales"); bad<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(bad))stop("Install R packages before submission: ",paste(bad,collapse=", "));cmdstanr::cmdstan_path()'
Rscript --vanilla run.R compile "$PWD"
