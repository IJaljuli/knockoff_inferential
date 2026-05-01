rounds_factor_of_10 <- 1

tmp1 <- expand_grid(LD.rho = 0.5, 
                    knockoffs_type = c('mvr', 'sdp', 'fixedx', 'maxent'), # 'OATK'),
                    cor_structure = 'AR1',
                    family = 'gaussian',
                    k = c(1, seq(2,30,2)),
                    effects.min = NA,
                    effects.max = 6,
                    sample_size = 700,
                    p  = c(50, 200, 300, 500, 1000,1500),
                    Figure ='PvaryKfixedNfixed')

tmp2 <- expand_grid(LD.rho = 0.5, 
                    knockoffs_type = c('mvr', 'sdp', 'fixedx', 'maxent'), #  'OATK'),
                    cor_structure = 'AR1',
                    family = 'gaussian',
                    k = c(0.01, 0.03, 0.05),
                    effects.min = NA,
                    effects.max = 6,
                    sample_size = 700,
                    p  = c(50, 200, 300, 500, 1000,1500),
                    Figure ='PvaryK%fixedNfixed') %>%
  mutate(k = k*p)

tmp3 <- tmp4 <- expand_grid(LD.rho = 0.5, 
                            knockoffs_type = c('mvr', 'sdp', 'fixedx',  'maxent'), # 'OATK'),
                            cor_structure = 'AR1',
                            family = 'gaussian',
                            k = c(1, seq(2,30,2)),
                            effects.min = NA,
                            effects.max = 6,
                            sample_size = NA,
                            p  = c(50, 200, 300, 500, 1000,1500),
                            Figure ='KvaryPfixedN%p')
tmp3$sample_size <- round(0.7*tmp3$p)
tmp4$sample_size <- round(2.5*tmp4$p)

simulation_scenarios <- tmp1 %>% bind_rows(tmp2) %>% bind_rows(tmp3)  %>% bind_rows(tmp4)

simulation_scenarios <- simulation_scenarios %>%
  mutate(fixedX = (knockoffs_type %in% c('OATK', 'fixedx'))) %>%
  filter( ! (fixedX&(sample_size<=p)) ) %>%
  filter(!(fixedX&(family=='binomial'))  ) %>%
  group_by(LD.rho,cor_structure,k, effects.min, effects.max, sample_size,p, fixedX,knockoffs_type,family) %>% 
  summarise(Figure=str_c(Figure, collapse = ', ')) 

simulation_scenarios  <- simulation_scenarios %>% 
  mutate(effects.max=effects.max) %>% # /sqrt(sample_size)) %>%
  mutate(effects.min=-effects.max) %>%
  group_by(knockoffs_type,LD.rho,cor_structure, p, sample_size, fixedX,Figure,family) %>%
  summarise(outcomes_options = list(data.frame(k,effects.min, effects.max)))%>%
  expand_grid( data.frame(sim.round = 1:rounds_factor_of_10) )

simulation_scenarios  <- simulation_scenarios %>% filter(knockoffs_type!='sdp', p==50, sample_size==700)
# simulation_scenarios  <- simulation_scenarios[1,,drop=F]




save_sin_mat <- function(sin_mat, sin_dir){
  
  file_name <- sin_mat %>% select(-c('outcomes_options')) %>% colnames()
  file_name <-  sin_mat %>% select(-c('outcomes_options')) %>% str_c(file_name,., sep = '_')  %>% str_c(collapse = '_')
  file_name <-   str_c(c(sin_dir,'/' ,'scenario_', file_name, '.rds'), collapse = '')
  
  write_rds(sin_mat, file = file_name)
  
}


sin_dir <- '/oak/stanford/groups/smontgom/jaljuli/knockoffs/scenarios'
if(dir.exists(sin_dir)){
  file.remove(list.files(sin_dir, full.names = TRUE))
}else{
  dir.create(sin_dir)
}

sinl_dir <- '/oak/stanford/groups/smontgom/jaljuli/knockopy/scenario_lists'
if(dir.exists(sinl_dir)){
  file.remove(list.files(sinl_dir, full.names = TRUE))
}else{
  dir.create(sinl_dir)
}


x <- simulation_scenarios
split(x, 1:nrow(x)) %>%
  map(save_sin_mat, sin_dir = sin_dir)
