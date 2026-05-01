#!/usr/bin/env Rscript
## simulation_single_scenario.R
# library(devtools)
library(mvnfast)
library(vroom)
library(knockoff)
library(knockoffsr)
library(argparser)
library(tidyverse)
library(knockoffsr)

parser <- arg_parser("Script to run full simulation per pre-specified scenario") %>%
  add_argument("--chunk_file", help = "Path to single-row scenario file") %>%
  add_argument("--output_directory", help = "Path to save output")


parsed_args <- parse_args(parser)
chunk_file <- parsed_args$chunk_file
output_directory <- parsed_args$output_directory

#chunk_file <- '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/scenarios/scenario_LD.rho_0.7_p_100_sample_size_1000_fixedX_FALSE_sim.round_1.rds'
simulation_scenarios <- read_rds(chunk_file)
scenario_basename <- basename(chunk_file)
simulation_output_filename <- str_c(output_directory, "/results_per_scenario", scenario_basename)

source('all_functions_rewrite_BensPackage.R')
# source('projection_funs.R')
# source("Simulation_wrapper_functions.R")

# Simulation Scenarios
rounds <- 10

# print('###############################################################################')
# str_remove(chunk_file,pattern = '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/scenarios/' ) %>%
#   print(str_c('Testing scenario ', . ,collapse = '' ))
# print('###############################################################################')

sims_all <-  NULL
for( ss in 1:nrow(simulation_scenarios)){
  print('--------------------------------------------')
  print(str_c('simulation scenario ------- ', ss))
  print('--------------------------------------------')
  LD.matrix <- build_LD_matrix(LD.rho = simulation_scenarios$LD.rho[ss],
                               p = simulation_scenarios$p[ss],type = simulation_scenarios$cor_structure[ss])
  if(simulation_scenarios$knockoffs_type[ss]=='sdp'){
    diag_s <- NULL # create.solve_sdp(LD.matrix)
  }else{
    diag_s <- NULL
  }
  # diag_s <- rep(1,simulation_scenarios$p[ss])
  
  sims_all <- as.list( 1:rounds) %>%
    map(  scenario_mat_1round,
          scenarios_for1round = simulation_scenarios[ss,],
          diag_s=diag_s, 
          LD.matrix = LD.matrix,
          knockoffs_type = simulation_scenarios$knockoffs_type[ss],
          correlation_structure = simulation_scenarios$cor_structure[ss],
          family = simulation_scenarios$family[ss]) %>%
    bind_rows() %>%
    mutate(Knockoff_mode = ifelse(simulation_scenarios$fixedX[ss], 'FixedX', 'ModelX'),
           Figure = simulation_scenarios$Figure[ss],
           knockoffs_type = simulation_scenarios$knockoffs_type[ss],
           correlation_structure=simulation_scenarios$cor_structure[ss]) %>%
    bind_rows(sims_all)
}


#write_rds(sims_all,file = 'sim_2026-04-23.rds' )

