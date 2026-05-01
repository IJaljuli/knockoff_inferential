# correlation_plot

combined_results_directory <- '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/simulation_combined_results/all_scenatios_2026-03-12.rds'

library(tidyverse)
library(Hmisc)
library(ggdensity)

sim_results <- read_rds(combined_results_directory) %>% mutate(effects.min = -abs(effects.min),
                                                               effects.max = abs(effects.max))
# pvalues_df <- sim_results %>%   
#   filter(Statistic=='z_value', Component %in% c('adjusted_Diff', 'marginal') ) %>%
#   pivot_wider(id_cols = c("Variable","Statistic","k","effects.min", "effects.max", 
#                           "p","LD.rho","n", "Knockoff_mode", 'sim.round'), 
#               names_from = 'Component',values_from = 'Value')   %>% 
#   group_by(k , effects.min, effects.max, p,LD.rho,n,Knockoff_mode) %>%
#   group_split(.keep = F)

pvalues_marginal <- sim_results %>%   
  filter(Statistic=='p_value', Component == 'marginal') %>%
  pivot_wider(id_cols = c("Statistic","k","effects.min", "effects.max", 
                          "p","LD.rho","n", "Knockoff_mode", 'sim.round'), 
              names_from = 'Variable',values_from = 'Value')   %>% 
  select(-c('sim.round','Statistic' )) %>%
  group_by(k , effects.min, effects.max, p,LD.rho,n,Knockoff_mode) 

pvalues_marginal <- pvalues_marginal %>% group_split(.keep = T)


pvalues_multiple <- sim_results %>%   
  filter(Statistic=='p_value', Component == 'MultiXRegression') %>%
  pivot_wider(id_cols = c("Statistic","k","effects.min", "effects.max", 
                          "p","LD.rho","n", "Knockoff_mode", 'sim.round'), 
              names_from = 'Variable',values_from = 'Value')   %>% 
  select(-c('sim.round','Statistic' )) %>%
  group_by(k , effects.min, effects.max, p,LD.rho,n,Knockoff_mode) 

pvalues_multiple <- pvalues_multiple %>% group_split(.keep = T)




pvalues_suggested <- sim_results %>%   
  filter(Statistic=='p_value', Component == 'adjusted_Diff') %>%
  pivot_wider(id_cols = c("Statistic","k","effects.min", "effects.max", 
                          "p","LD.rho","n", "Knockoff_mode", 'sim.round'), 
              names_from = 'Variable',values_from = 'Value')   %>% 
  select(-c('sim.round','Statistic' )) %>%
  group_by(k , effects.min, effects.max, p,LD.rho,n,Knockoff_mode) 

# split_keys_suggested <- pvalues_suggested %>% group_keys()

pvalues_suggested <- pvalues_suggested %>% group_split(.keep = T) 




my_corr_f <- function(x, corr_colname = 'corr'){
  sim_parameters <- x %>% select(-starts_with('var')) 
  x <- x %>% select(starts_with('var'))  %>% as.matrix() 
  # x <- rcorr(x) 
  x <- cov(x)
  x <- x %>% as.data.frame() %>% 
    rownames_to_column('first_var') %>% 
    pivot_longer(cols = -c('first_var') , names_to = 'second_var',values_to = corr_colname) 
  x <- sim_parameters[rep(1, nrow(x)),] %>% bind_cols(x)
  x 
  # colnames(x)[3] <- corr_colname
  # x
}

corr_mats_marginal <- pvalues_marginal %>% map(my_corr_f, corr_colname = 'marginal_corr') %>%
  bind_rows()
# for( i in 1:length(corr_mats_marginal)){
#   # id_cols <- split_keys_marginal[[i]]
#   corr_mats_marginal[[i]] <- bind_cols(split_keys_marginal[i,], corr_mats_marginal[[i]])
# }
# corr_mats_marginal <- corr_mats_marginal %>% bind_rows()


corr_mats_suggested <- pvalues_suggested %>% map(my_corr_f, corr_colname = 'suggested_corr') %>%
  bind_rows()
# for( i in 1:length(corr_mats_suggested)){
#   # id_cols <- split_keys_marginal[[i]]
#   corr_mats_suggested[[i]] <- bind_cols(split_keys_suggested[i,], corr_mats_suggested[[i]])
# }
# corr_mats_suggested <- corr_mats_suggested %>% bind_rows()

corr_mats_multiple <- pvalues_multiple %>% map(my_corr_f, corr_colname = 'multiple_corr') %>%
  bind_rows()

Ks <- sort(unique(corr_mats_multiple$k)) %>% str_c('k=',.)
ps <- sort(unique(corr_mats_multiple$p)) %>% str_c('p=',.)
LDs <- sort(unique(corr_mats_multiple$LD.rho)) %>% str_c('rho=',.)
Ns <- sort(unique(corr_mats_multiple$n)) %>% str_c('n=',.)

corr_mats <- corr_mats_suggested %>% full_join(corr_mats_marginal)%>% full_join(corr_mats_multiple) %>%
  mutate(k = factor(str_c('k=',k), levels = Ks), 
         p = factor(str_c('p=',p), levels = ps),
         LD.rho = factor(str_c('rho=',LD.rho), levels = LDs),
         n= factor( str_c('n=',n), levels = Ns))

#View(corr_mats)

tmp_fn <- str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/correlations_', as.character(Sys.Date()), '.rds'), collapse = '')
write_rds(corr_mats, file = tmp_fn)

tmp_fn <- str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/correlations_summary', as.character(Sys.Date()), '.rds'), collapse = '')
correlations_summary <- corr_mats %>% group_by( k,effects.min, effects.max, p,LD.rho,n, Knockoff_mode) %>%
  summarise(marginal_larger_suggested = mean(abs(marginal_corr) > abs(suggested_corr), na.rm=T),
            multiple_larger_suggested = mean(abs(multiple_corr) > abs(suggested_corr), na.rm=T),
            rounds = sum( !(is.na(marginal_corr)|is.na(suggested_corr)) )  ) 
correlations_summary %>% write_rds(., file = tmp_fn)

pdf( str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/Correlation_plot_2026-03-12.pdf'), collapse = ''), width = 10, height=10 )

correlations_summary %>% pivot_longer(cols = c('marginal_larger_suggested', 'multiple_larger_suggested'),
                                      names_to = 'method', values_to = 'prop') %>%
  mutate(Amplitude = str_c('Amplitude=', effects.max)) %>% 
  filter( (!is.nan(prop))) %>%
  ggplot(., aes(x=method, y=prop, fill = Knockoff_mode)) +
  geom_bar(position = 'dodge' ,stat = 'identity') +
  ylim(c(0,1))+
  facet_grid(p + LD.rho ~ k+ n +Amplitude) + 
  theme(axis.text.x = element_text(angle=90))+
  geom_hline(yintercept = 0.5)

axis.scales <- range(c(corr_mats$suggested_corr, corr_mats$marginal_corr, corr_mats$multiple_corr))

ps <- corr_mats %>% pull(p) %>% unique()


# 
# 
# for (sp in ps){
# 
#   tmp <- corr_mats %>% filter(p == sp)
# 
#   print(ggplot(tmp,
#                aes(x=marginal_corr, y=suggested_corr)) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode)) +
#     ggtitle('Empirical covariance -  Marginal VS Suggested') + 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
#   print(ggplot(tmp,
#                aes(x=abs(marginal_corr), y=abs(suggested_corr))) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode)) +
#     ggtitle('Abs Empirical covariance -  Marginal VS suggested')+ 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
# 
#   print(ggplot(tmp,
#                aes(x=multiple_corr, y=suggested_corr)) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode))+
#     ggtitle('Empirical covariance - Multiple Vs Suggested')+ 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
#   print(ggplot(tmp,
#                aes(x= abs(multiple_corr), y=abs(suggested_corr))) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode))+
#     ggtitle('Abs Empirical covariance - Multiple Vs Suggested')+ 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
#   print(ggplot(tmp,
#                aes(x=marginal_corr, y=multiple_corr)) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode))+
#     ggtitle('Empirical covariance -  Marginal VS Multiple')+ 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
#   print(ggplot(tmp,
#                aes(x= abs(marginal_corr), y=abs(multiple_corr))) +
#           stat_density_2d(geom = "polygon", colour="white") +
#           facet_grid(p + LD.rho ~ k + n + Knockoff_mode))+
#     ggtitle('Abs empirical covariance  - Marginal VS Multiple')+ 
#     xlim(axis.scales) + ylim(axis.scales) 
# 
# } # correlation 2d heatmap


for (sp in ps){
  
  tmp <- corr_mats %>% filter(p == sp) 
  
  print(ggplot(tmp,
               aes(x=marginal_corr, y=suggested_corr)) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr() + 
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode)) + 
    ggtitle('Empirical covariance -  Marginal VS Suggested')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) 
  
  print(ggplot(tmp,
               aes(x=abs(marginal_corr), y=abs(suggested_corr))) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr()+
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode) + 
    ggtitle('Abs Empirical covariance -  Marginal VS suggested')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) )
  
  
  print(ggplot(tmp,
               aes(x=multiple_corr, y=suggested_corr)) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr()+
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode)+ 
    ggtitle('Empirical covariance - Multiple Vs Suggested')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) )
  
  print(ggplot(tmp,
               aes(x= abs(multiple_corr), y=abs(suggested_corr))) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr()+
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode)+ 
    ggtitle('Abs Empirical covariance - Multiple Vs Suggested')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) )
  
  print(ggplot(tmp,
               aes(x=marginal_corr, y=multiple_corr)) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr()+
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode)+ 
    ggtitle('Empirical covariance -  Marginal VS Multiple')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) )
  
  print(ggplot(tmp,
               aes(x= abs(marginal_corr), y=abs(multiple_corr))) +
          geom_abline(intercept = 0,slope = 1)+
          geom_hdr()+
          facet_grid(p + LD.rho ~ k + n + Knockoff_mode)+ 
    ggtitle('Abs empirical covariance  - Marginal VS Multiple')+
    theme_minimal()+ 
    xlim(axis.scales) + ylim(axis.scales) )
  
} # correlation 2d heatmap 


dev.off()
