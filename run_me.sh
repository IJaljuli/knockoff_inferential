#!usr/bin/env bash

# sequentially run scrips for full simulation excecution and processing 
#

# tmux

Rscript /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/create_scenario_mats.R

bash /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/submit_simulation_scenarios.sh

srun -c 16 --mem 128G -t 12:00:00 -A smontgom -p batch --pty zsh

Rscript /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/simulation_combibg_results.R

# scripts below import the combined results file by recreating the file name. This works if thet were ran withn the same calendar day of the simulation excecution. Otherwise, filename should be set manually.

Rscript /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/simulation_processing.R
Rscript /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/errors_plots.R

Rscript /labs/smontgom/grps_smontgom/jaljuli/knockoffs/scripts/correlation_plot.R


scancel -u jaljuli
