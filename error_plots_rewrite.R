library(tidyverse)


# combined_results_directory <- '/labs/smontgom/grps_smontgom/jaljuli/knockoffs/simulation_combined_results/all_scenatios_2026-03-30.rds'
# 
# sims_all <- read_rds(combined_results_directory)

ave_rejection_rate <-  sims_all %>% # z_value is for the indidvual alpha-s testing. z_value is for the difference-of-adjusted alphas test. 
  filter(Statistic %in% c('p_value', 'p_valueBH', 'Rejection index')) %>%
  mutate(abs_effect = abs( round(effects.min,digits = 3)),
         rejection_threshold = if_else(Statistic=='p_valueBH', 0.1, 0.05)) %>% 
  group_by(LD.rho,k,n,p, Statistic, Component, true_causal, abs_effect,Knockoff_mode, knockoffs_type, correlation_structure, family,Figure) %>% 
  summarise(value  = mean(Value <= rejection_threshold),
            SE  = sd(Value <= rejection_threshold)) %>%
  ungroup() %>% # recall: Rejection index = 0 means that the variable is selected
  mutate(FDR_control= (str_detect(Statistic,'BH') | (Component == 'Knockoff_filter_fdr0.1'))) %>%
  mutate(method = recode(Component, 'adjusted_Diff'='Suggested', 'Knockoff_filter_fdr0.1'='KF_q0.1')) %>%
  ungroup()%>%
  mutate( value_type = if_else(true_causal, 'Power', 'Type I error')) %>%
  select(-c( 'SE', 'true_causal'))%>%
  ungroup() 



FDR <- sims_all %>% # z_value is for the indidvual alpha-s testing. z_value is for the difference-of-adjusted alphas test. 
  filter(Statistic %in% c('p_value', 'p_valueBH', 'Rejection index')) %>%
  mutate(abs_effect = abs( round(effects.min,digits = 3)),
         rejection_threshold = if_else(Statistic=='p_valueBH', 0.1, 0.05)) %>% 
  mutate(method = recode(Component, 'adjusted_Diff'='Suggested', 'Knockoff_filter_fdr0.1'='KF_q0.1')) %>%
  mutate(FDR_control= (str_detect(Statistic,'BH') | (Component == 'Knockoff_filter_fdr0.1'))) %>%
  group_by(sim.round,method,FDR_control,LD.rho,k,n,p, Statistic, Component, abs_effect,Knockoff_mode, knockoffs_type, correlation_structure, family,Figure) %>% 
  summarise( R = max(c(sum(Value<=rejection_threshold),1)),
             V = sum((Value<=rejection_threshold)&(!true_causal))) %>%
  ungroup() %>%
  group_by(method,FDR_control,LD.rho,k,n,p, Statistic, Component, abs_effect,Knockoff_mode, knockoffs_type, correlation_structure, family,Figure) %>% 
  summarise( value = mean(V/R)) %>%
  mutate(value_type = 'FDR') %>%
  ungroup() 


errors_table <- ave_rejection_rate %>% 
  bind_rows(FDR[colnames(ave_rejection_rate)]) %>%
  mutate(LD.rho = str_c('LD.rho=', LD.rho))

# figures <- c( "KvaryPfixedN%p", "PvaryK%fixedNfixed", "PvaryKfixedNfixed")

# pdf('error_plots_2026-04-23_A=6.pdf')



sub_errors_table <- errors_table  %>% 
  filter(str_detect(Figure,pattern = "PvaryK%fixedNfixed")) %>%
  mutate(k = k/p)


ggplot(sub_errors_table%>% 
         mutate( n = str_c('n=',n), 
                 abs_effect = str_c('|effect size|=', abs_effect)),
       aes(x=k,
           y=value,
           fill = method,
           shape = method,
           color = method,
           linetype = FDR_control#, #interaction(FDR_0.1, method)
       ))+
  geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
  geom_point()+
  geom_line()+
  # geom_bar(stat = 'identity', position = 'dodge') +
  facet_grid(value_type + correlation_structure ~ knockoffs_type + LD.rho+ family+n+abs_effect+p)+
  ylim(c(0,1))+
  ggtitle(str_c('Varying percentage of non-null effects k/p for fixed p = ', sp))


ggplot(sub_errors_table%>%
         mutate( k = str_c('k/p=',k), n = str_c('n=',n), 
                 abs_effect = str_c('|effect size|=', abs_effect)),
       aes(x=p,
           y=value,
           fill = method,
           shape = method,
           color = method,
           linetype = FDR_control#, #interaction(FDR_0.1, method)
       ))+
  geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
  geom_point()+
  geom_line()+
  # geom_bar(stat = 'identity', position = 'dodge') +
  facet_grid(value_type + knockoffs_type + correlation_structure ~ LD.rho+ family+n+abs_effect+k)+
  ylim(c(0,1))+
  ggtitle('Fixed percentage of non-null effects k/p')


ps <- unique(sub_errors_table$p)
for(sp in ps){
  
  print(
  ggplot(sub_errors_table%>% filter(p==sp) %>%
           mutate( n = str_c('n=',n), 
                   abs_effect = str_c('|effect size|=', abs_effect)),
         aes(x=k,
             y=value,
             fill = method,
             shape = method,
             color = method,
             linetype = FDR_control#, #interaction(FDR_0.1, method)
         ))+
    geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
    geom_point()+
    geom_line()+
    # geom_bar(stat = 'identity', position = 'dodge') +
    facet_grid(value_type + correlation_structure ~ LD.rho+ family+n+abs_effect+p+ knockoffs_type )+
    ylim(c(0,1))+
    ggtitle(str_c('Varying percentage of non-null effects k/p for fixed p = ', sp))
  )
  
}




sub_errors_table <- errors_table %>% filter(str_detect(Figure,pattern = "PvaryKfixedNfixed"))
ks <- unique(sub_errors_table$k)

for( sk in ks){
  print(
    ggplot(sub_errors_table %>% 
             filter(k==sk) %>%
             mutate( k = str_c('k=',k), n = str_c('n=',n), 
                     abs_effect = str_c('|effect size|=', abs_effect)),
           aes(x=p,
               y=value,
               fill = method,
               shape = method,
               color = method,
               linetype = FDR_control#, #interaction(FDR_0.1, method)
           ))+
      geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
      geom_point()+
      geom_line()+
      # geom_bar(stat = 'identity', position = 'dodge') +
      facet_grid(value_type + knockoffs_type + correlation_structure ~ LD.rho+ family+n+abs_effect+k)+
      ylim(c(0,1))+
      ggtitle(str_c('Fixed # of non-null effects k =', sk))
  )
  
}



sub_errors_table <- errors_table %>% filter(str_detect(Figure,pattern = "KvaryPfixedN%p")) %>% mutate(n=str_c('n = p*',n/p))
ps <- unique(sub_errors_table$p)

for( sp in ps){
  print(
    ggplot(sub_errors_table %>%
             filter(p==sp) %>%
             mutate( p = str_c('p=',p), 
                     abs_effect = str_c('|effect size|=', abs_effect)),
           aes(x=k,
               y=value,
               fill = method,
               shape = method,
               color = method,
               linetype = FDR_control#, #interaction(FDR_0.1, method)
           ))+
      geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
      geom_point()+
      geom_line()+
      # geom_bar(stat = 'identity', position = 'dodge') +
      facet_grid(value_type   + knockoffs_type + correlation_structure ~ Knockoff_mode+LD.rho+p+ family+n)+
      ylim(c(0,1))+
      ggtitle(str_c('Total # of predictors fixed at p=', sp))
  )
  
}



sub_errors_table <- errors_table %>% filter(method=='Suggested') %>% 
  mutate(p = str_c('p=',p),  n = str_c('n=',n)) %>%
  mutate( np_combo = str_c(p,n,sep = ', '), 
          abs_effect = str_c('|effect size|=', abs_effect))


ggplot(sub_errors_table, 
       aes(x=k,
           y=value,
           fill = np_combo,
           shape = np_combo,
           color = np_combo,
           linetype = FDR_control#, #interaction(FDR_0.1, method)
       ))+
  geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
  geom_point()+
  geom_line()+
  # geom_bar(stat = 'identity', position = 'dodge') +
  facet_grid(value_type   + knockoffs_type + correlation_structure ~ Knockoff_mode+LD.rho+ family+FDR_control)+
  ylim(c(0,1))+
  theme(legend.position = 'bottom')+
  ggtitle(str_c('Total # of predictors fixed at p=', sp))


dev.off()















ggplot(errors_table %>% 
         mutate( k = str_c('k=',k)),
       aes(x=p,
           y=value,
           fill = method,
           shape = method,
           color = method,
           linetype = FDR_control#, #interaction(FDR_0.1, method)
       ))+
  geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
  geom_point()+
  geom_line()+
  # geom_bar(stat = 'identity', position = 'dodge') +
  facet_grid(value_type +abs_effect+n  + knockoffs_type + correlation_structure ~ Knockoff_mode+LD.rho+k+ family)+
  ylim(c(0,1))

errors_table %>% filter(n=='n=3000') %>%
  ggplot( .,
          aes(x=LD.rho,
              y=value,
              fill = method,
              shape = method
          ))+
  geom_hline(yintercept = c(0.1,0.05), color = 'red', alpha = 0.5)+
  geom_bar(stat = 'identity', position = 'dodge') +
  facet_grid(value_type +`effect mag`+n  + knockoffs_type + correlation_structure ~ Knockoff_mode+FDR_0.1+ family)+
  ylim(c(0,1))+ggtitle('k=30, n=3000')


dev.off()
