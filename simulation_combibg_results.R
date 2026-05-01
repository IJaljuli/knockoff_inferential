# combine simulation results

library(tidyverse)

# results_drectory <- "/labs/smontgom/grps_smontgom/jaljuli/knockoffs/results_per_scenario_p_1000_sample_size_500_fixedX_FALSE_EstimationUnderFXAssumptions"
results_drectory <- "/labs/smontgom/grps_smontgom/jaljuli/knockoffs/results_per_scenario"


combined_results_directory <- str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/all_scenatios_', as.character(Sys.Date()), '.rds'), collapse = '')

# combined_results_directory <- str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/all_scenatios_2025-12-17.rds'), collapse = '')
# results_drectory <- '/Users/jaljuli/Downloads/results_per_scenario'
# combined_results_directory <- str_c(c('/Users/jaljuli/Downloads/all_scenatios_', as.character(Sys.Date()), '.rds'), collapse = '')

read_n_adjust <- function(x){
  
  sim_round_shiftfactor <- str_remove_all(string = x, '.rds') %>% str_split(pattern =  '_sim.round_') 
  sim_round_shiftfactor <- as.numeric((sim_round_shiftfactor[[1]])[2])
  
  sim_round_shiftfactor <- (sim_round_shiftfactor -1)*10
  
  read_rds(x) %>% mutate(sim.round = sim.round + sim_round_shiftfactor) 
  
}


list.files(path = results_drectory, pattern = '.rds' ) %>% 
  str_c(results_drectory, . , sep='/') %>%
  map(., read_n_adjust) %>%
  bind_rows() %>%
  write_rds(combined_results_directory)




