# library(tidyverse)

# combined_results_directory <- str_c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/all_scenatios_2026-02-04.rds')

# combined_results_directory <- '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/simulation_combined_results/all_scenatios_2026-03-16.rds'
    #("~/Documents/Knockoffs/simulation_scripts_4scg/simulation_results/all_scenatios_2026-02-04.rds")

# sims_all <- read_rds(combined_results_directory)

# combined_results_directory <- '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/all_scenatios_2025-12-17.rds'
# sims_all <- read_rds(combined_results_directory) %>% filter(Component != 'SUSIE') %>% bind_rows(sims_all)

sims_all <- sims_all %>% mutate(LD.rho = paste0('LD.rho=',LD.rho),
                               k = paste0('k=',k),
                               p = paste0('p=',p),
                                n = paste0('n=',n)) 



# pdf( str_c(c('/labs/smontgom/grps_smontgom/jaljuli/knockoffs/simulation_plots_', as.character(Sys.Date()), '.pdf'), collapse = ''),
#      width = 20 )

# pdf( 'bias_plots_2026-04-24.pdf', width = 15 )



#presen1.1_dat <- sim_sce %>%
#  filter( BH=='No BH') # %>% filter(!(method %in% c("MultiXRegression"))) 

#presen1.1_dat <- presen1.1_dat %>% 
#  filter(method!='Suggested') %>% 
#  filter(Knockoff_mode =='FixedX') %>%
#  mutate(Knockoff_mode='') %>%
#  bind_rows(subset(presen1.1_dat, method=='Suggested'))

#(presen1.1 <- presen1.1_dat %>%
#    ggplot(., aes(x=Variable, y= rejection_rate, fill = true_causal)) +
#    geom_hline(yintercept = 0.05, color='green', size = 0.5) +
#    geom_bar(stat = 'identity',position = 'dodge') +
#    geom_errorbar( aes(x=Variable, y= rejection_rate, 
#                       ymin=rejection_rate - SE, 
#                       ymax=rejection_rate + SE),
#                   width=0.4, alpha=0.5, size=0.3) +
#    facet_grid( method + n + Knockoff_mode~ BH + p + k + LD.rho  ) + # + effects.min +effects.max ) +
#    theme(axis.text.x = element_text(angle=90), text = element_text(size=6))+
#    ylim(c(0,1)))



#lds <-unique(sim_sce$LD.rho)

#sim_sce %>%
#  filter(LD.rho == lds[2], Knockoff_mode =='FixedX') %>%
#  ggplot(., aes(x=Variable, y= rejection_rate, fill = true_causal)) +
#  geom_hline(yintercept = 0.05, color='green', size = 0.5) +
#  geom_bar(stat = 'identity',position = 'dodge') +
#  geom_errorbar( aes(x=Variable, y= rejection_rate, 
#                     ymin=rejection_rate - SE, 
#                     ymax=rejection_rate + SE),
#                 width=0.4, alpha=0.5, size=0.3) +
#  facet_grid( method + n + p + LD.rho ~ BH + k + `effect mag` ) + # + effects.min +effects.max ) +
#  theme(axis.text.x = element_text(angle=90), text = element_text(size=6))+
#  ggtitle('FixedX knockoffs') + 
#  ylim(c(0,1))


#for(ldrho in lds){
#print( sim_sce %>%
#  # filter(p==100) %>% 
#  filter(LD.rho == ldrho, Knockoff_mode=='ModelX')%>%
#  ggplot(., aes(x=Variable, y= rejection_rate, fill = true_causal)) +
#  geom_hline(yintercept = 0.05, color='green', size = 0.5) +
#  geom_bar(stat = 'identity',position = 'dodge') +
#  geom_errorbar( aes(x=Variable, y= rejection_rate, 
#                     ymin=rejection_rate - SE, 
#                     ymax=rejection_rate + SE),
#                 width=0.4, alpha=0.5, size=0.3) +
#  facet_grid( method + n + p + LD.rho ~ BH + k + `effect mag`   ) + # + effects.min +effects.max ) +
#  theme(axis.text.x = element_text(angle=90), text = element_text(size=6))+
#  ggtitle('ModelX knockofss') + 
#  ylim(c(0,1)))
#}








## Bias figure

suggested_bias <- sims_all %>% # t_value is for the indidvual alpha-s testing. z_value is for the difference-of-adjusted alphas test. 
  mutate(`effect mag` = str_c('gamma1 in [',effects.max,'-' ,effects.min,']'),
         bias = Value - gamma1 ) %>% 
  # k = str_c( 'K=', k ),
  # LD.rho = str_c('rho=', LD.rho)) %>%
  filter( Statistic =='Estimate') %>% 
  mutate(Knockoff_mode = if_else(Component=='marginal', '', Knockoff_mode )) %>%
  group_by(Component,beta, gamma1, LD.rho,k,n,p, true_causal, Knockoff_mode, knockoffs_type, correlation_structure, family) %>%
  summarise(bias = mean(bias, na.rm=T), 
            bias_error = sd(bias, na.rm=T),
            n_NA = sum(is.na(Value)), total_rounds=n(),
            bias_med = median(bias, na.rm=T)) %>% 
  filter(!((Component=='marginal')&(Knockoff_mode=='ModelX')) ) %>%
  filter(!((Component=='MultiXRegression')&(Knockoff_mode=='ModelX')) ) %>%
  mutate(Component = recode(Component, 'adjusted_Diff'='Suggested Estimator'),
    Knockoff_mode = if_else( Component %in% c('MultiXRegression', 'marginal'),'',Knockoff_mode))
  

ps <- unique(suggested_bias$p)

for (sp in ps ){
  
  
print(ggplot(  suggested_bias %>% filter(p==sp) , 
               aes( x = beta, y = bias, color = true_causal, shape = as.character(k))) +
  geom_hline(yintercept = 0.0, color='green', size = 0.5, alpha = 0.4) +
  geom_point(size=0.5) +
  facet_grid( LD.rho + n + p +k~ Component + Knockoff_mode+ knockoffs_type+ correlation_structure+ family) + # + effects.min +effects.max ) +
  theme(axis.text.x = element_text(angle=90), text = element_text(size=6)) +
  ggtitle('Mean bias'))


  print(ggplot(  suggested_bias_byVariable %>% ungroup %>% #filter( !((Component=='Suggested Estimator')&(knockoffs_type=='fixedx')&(Knockoff_mode=="FixedX")) ) %>%
                 filter(p==sp) , 
                 aes( x =Variable, y = bias, fill = true_causal)) +
          geom_hline(yintercept = 0.0, color='green', size = 0.5, alpha = 0.4) +
          geom_bar(stat = 'identity') +
          facet_grid( LD.rho + n + p +k~ Component + Knockoff_mode+ knockoffs_type+ correlation_structure+ family) + # + effects.min +effects.max ) +
          theme(axis.text.x = element_text(angle=90), text = element_text(size=6)) +
          ggtitle('Mean bias'))
  
}




zz_scenarios <- sims_all %>% 
  filter(Component=='adjusted_Diff', Statistic=='z_value') %>%
  select( p, n) %>%
  mutate(Component ='adjusted_Diff', Statistic = 'z_value') %>%
  distinct()

# pdf('newSJ_n300_p100_k3OR30_beta05_FIXEDandMODELX_zplots.pdf')

for(sp in 1:nrow(zz_scenarios)){
tmp <- sims_all %>% #filter((sim.round<100)&(abs(Value)<3)) %>%  #right_join(zz_scenarios[sp,, drop=F]) %>% 
  drop_na() %>% ungroup() %>%
  filter(!is.nan(Value)) %>%
  mutate(H0 = recode(as.character(true_causal), 'TRUE'='H0 false', 'FALSE'='H0 true'),
         Amplitude = paste0('A=', effects.max)) %>%
  right_join(zz_scenarios[sp,,drop=F])

fig_lims <- range(tmp$Value)

print(tmp %>% filter(sim.round<101) %>%
  ggplot(.,aes(sample = Value)) +
          geom_abline(slope = 1,intercept = 0, alpha=0.5)+
          stat_qq(size=0.5, aes(color=as.factor(k)))+
          stat_qq_line(color='green', alpha=0.5) +
          theme_minimal()+
          facet_grid( H0  +LD.rho + p  ~  k+Knockoff_mode + Amplitude+ knockoffs_type+ correlation_structure+ family, scales='free')+
          xlim(fig_lims)+ ylim(fig_lims))
        
        
}

dev.off()


