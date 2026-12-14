# Copy outside the immutable code/input bundle and adapt to your cluster.
# The selected environment needs R, cmdstanr, posterior and jsonlite;
# reporting additionally needs ggplot2 and scales.
# module load R/<your-version>
# export CMDSTAN=/path/to/your/cmdstan
# export R_LIBS_USER=/path/to/your/R/library
# Before submission:
# export MF45_CLUSTER_SETUP=/absolute/path/to/your/cluster-setup.sh
