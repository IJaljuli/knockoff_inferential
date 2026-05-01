


scenario_mat_1round <- function(round.ID = NA,
                                scenarios_for1round = NULL,# list of rho, p, n, k and effect range values
                                knockoffs_type = 'sdp', # mvr, fixedx, OATK
                                diag_s=NULL, 
                                LD.matrix = NULL,
                                correlation_structure = 'equi',
                                scale_X = F,
                                family='gaussian'){
  message(paste0('Starting round - ', round.ID)) 
  
  p <- scenarios_for1round$p
  p <- ifelse(p==0, nrow(original_LD), p )
  
  if(is.null(LD.matrix)){
    LD.matrix <- build_LD_matrix(type = correlation_structure, LD.rho = scenarios_for1round$LD.rho , p = p,)
  }
  
  
  #if(is.null(diag_s)&(knockoffs_type=='sdp')){
  #  diag_s <- create.solve_sdp(LD.matrix)
  #}
  
  # Generate X-s and knockoffs and extract s_j-s: set n, p, Ld-matrix

  
  if(knockoffs_type=='OATK'){
    X_Xtilde_E <-generate_X_OATK(n=scenarios_for1round$sample_size,
                                 p = p,
                                 LD.matrix = LD.matrix,
                                 LD.rho = NULL)
  }else{
    X_Xtilde_E <- generate_X(diag_s = NULL,
                             n = scenarios_for1round$sample_size,
                             p = p, 
                             LD.matrix = LD.matrix,
                             LD.rho = NULL,
                             knockoffs_type =  knockoffs_type )
    
  }
  
  X <- X_Xtilde_E$original_X
  KF_object <- X_Xtilde_E$KF_object
  X_Xtilde_E <- X_Xtilde_E$decomposition.matrix  
  
  
  
  if(is.null(diag_s)&(knockoffs_type!='OATK')){
    diag_s <- X_Xtilde_E %>% select(ends_with('.s_j'))# %>% as.data.frame()
    diag_s <- unlist(diag_s[1,], use.names = TRUE)
    names(diag_s) <- str_remove(names(diag_s), '.s_j')
  }
  
  if(is.null(names(diag_s))&(!is.null(diag_s))){
    names(diag_s) <- colnames(X_Xtilde_E)[1:p]
  }
  
  
  
  scenarios_one_round <- scenarios_for1round$outcomes_options[[1]]
  sims_one_round <- list()
  for(j in 1:nrow(scenarios_one_round)){
    sims_one_round[[j]] <- generateY_n_analyze( decomposition.matrix = X_Xtilde_E,
                                                X = X,
                                                diag_s = diag_s, 
                                                k_and_effectrange = scenarios_one_round[j,],
                                                fixed_x = (knockoffs_type =='fixedx'),
                                                knockoffs_type= knockoffs_type, 
                                                family=family,
                                                KF_object = KF_object) # %>% bind_rows(sims_one_round )
  }
  sims_one_round <- sims_one_round %>% bind_rows
  message(paste0('Finished round - ', round.ID)) 
  
  LD.rho <- scenarios_for1round$LD.rho
  sims_one_round %>% 
    mutate( p = p, LD.rho = LD.rho, 
            n = scenarios_for1round$sample_size,
            sim.round = round.ID) %>%
    return()
  
}

#########################################################################################################
replace_tokens <- function(x, lookup) {
  for (old in names(lookup)) {
    new <- lookup[[old]]
    pattern <- paste0("(?<![A-Za-z0-9])", old, "(?![A-Za-z0-9])")
    x <- str_replace_all(x, regex(pattern), new)
  }
  x
}

# function for selecting causal variables by residuals method: 

bivar_regres <- function(X, y,E,s_j, family = 'gaussian'){
  s_j <- s_j[1]
  if(family=='gaussian'){
    lm.tmp <- as.data.frame(coef(summary(lm(y~X+E))))[-1,]  
    # lm.bi <- lm(y~X+E)
    # lm.tmp <- as.data.frame(coef(summary(lm.bi)))[-1,]  
    # resids <-  as.matrix(lm.bi$residuals, ncol = 1)
    # tmp <- (matrix(X,ncol=1) %*% t(X)) + (matrix(E,ncol=1) %*% t(E) )/(s_j*(2-s_j))
    # vcov_errors_inv <- (diag(x = rep(1, length(X))) - tmp )
    # vcov_errors_inv <- solve(vcov_errors_inv)
    # adjusted_resid_var <- t(resids) %*% vcov_errors_inv %*% resids %>% as.numeric()
    # # adjusted_resid_var <- sum(resids^2)
    # vcov.mat <-  XtX.inv * (adjusted_resid_var/(n1-3)) # XtX.inv * sum(resids^2)/( n1 - 3 )
  }
  if(family=='binomial'){
    lm.tmp <- as.data.frame(coef(summary(glm(y~X+E, family = 'binomial'))))[-1,]  
  }
  colnames(lm.tmp) <- c('Estimate','SE','z_value','p_value'  )
  rownames(lm.tmp) <-NULL
  results.tab <- data.frame(factor = c('knockoff', 'projection'),
                            lm.tmp)
  
  return(results.tab)
}





## direct E estimation: --------------------------------------------------------------------------
# my.lm <- function(x_original, x_tilde, fixed_x = TRUE, s_j = NULL){
#   
#   lm.X <- lm(x_original ~ x_tilde)
#   b <-  as.numeric(lm.X$coefficients[2]) # change back 2 -> 1 if  want to include the intercept
#   e1 <- lm.X$residuals
#   
#   # if(fixed_x){
#   #   return(data.frame( E = e1, a_1j = b, s_j = 1-b))
#   # }
#   
#   return(data.frame( E = e1, a_1j = b, s_j = s_j[1])) 
#   
# }


## calculating E using assumptions: 

my.lm <- function(x_original, x_tilde, fixed_x = TRUE, s_j = NULL){
  
  if(fixed_x){
    e1 <- x_original - (1-s_j)*x_tilde
    s_j <- s_j[1]
    if(is.null(s_j[1])|is.na(s_j[1])){
      s_j <- sum(x_original*x_tilde)
    }
    return(data.frame( E = e1, a_1j = 1-s_j, s_j = s_j))
  }
  
  lm.X <- lm(x_original ~ x_tilde)
  b <-  as.numeric(lm.X$coefficients[2])
  e1 <- lm.X$residuals
  return(data.frame( E = e1, a_1j = b, s_j = s_j[1])) 
  
}


marginal.regres <- function(X,y, family = 'gaussian'){
  if(family=='gaussian'){
    lm.X <- lm(y ~ X)
  }
  if(family=='binomial'){
    lm.X <- glm(y ~ X, family = 'binomial')
  }
  
  sums <- summary(lm.X)$coefficients[-1,,drop=F]
  colnames(sums) <- c('Estimate', 'SE', 'z_value', 'p_value')
  sums <- data.frame(factor = c('marginal'), sums)
  return(sums)
}


project_variables <- function(X, # in case of Fixed-X knockoffs, X is the normalized X matrix. Otherwise, it's the original matrix.
                              X_knockoff,
                              fixed_x = FALSE,
                              diag_s = NULL){
  # this can easily be extended to multiple/group knockoffs by finding the projection of on the space spun by the multiple knockoffs, we'll have a single vector. 
  # for now, it's assumed that X is a nXp matrix with matching p knockoffs in X_knockoffs
  
  if( (!is.null(colnames(X))) & is.null(colnames(X_knockoff)) ){
    colnames(X_knockoff) <- str_c(colnames(X),'.tilde')
  }
  
  if(!is.null(diag_s)){
    if(is.null(names(diag_s)) & (!fixed_x) ){
      names(diag_s) <- colnames(X)
    }
  }
  
  original_X_names <- original_X_knockoff_names <- NULL
  if( is.null(colnames(X)) ){
    colnames(X) <- paste0('oX', 1:ncol(X))
    colnames(X_knockoff) <- paste0('kX', 1:ncol(X))
  }else{
    if(all(startsWith( colnames(X), 'X')) ){
      colnames(X) <- paste0('o', colnames(X))
      colnames(X_knockoff) <- paste0('k', colnames(X_knockoff))
    }else{
      original_X_names <- colnames(X)
      original_X_knockoff_names <- colnames(X_knockoff)
      colnames(X) <- paste0('oX', 1:ncol(X))
      colnames(X_knockoff) <- paste0('kX', 1:ncol(X))
      lookup <- setNames(c(original_X_names,
                           original_X_knockoff_names,
                           str_c(original_X_names, '.s_j'),
                           str_c(original_X_names, '.a_1j'),
                           str_c(original_X_names, '.E')),
                         c(colnames(X),
                           colnames(X_knockoff),
                           str_c(colnames(X), '.s_j'),
                           str_c(colnames(X), '.a_1j'),
                           str_c(colnames(X), '.E')))
      
      
    }
  }
  
  if(!is.null(diag_s)){
    diag_s_mat <- matrix(diag_s, nrow=1)[rep(1,nrow(X)),]
    colnames(diag_s_mat) <- str_replace(colnames(X), "oX", "s_joX")
  }else{
    diag_s_mat <- matrix(NA, nrow=nrow(X), ncol = ncol(X))
    colnames(diag_s_mat) <- str_replace(colnames(X), "oX", "s_joX")
  }
  
  X_all <- X %>% bind_cols(X_knockoff)  %>% bind_cols(diag_s_mat) %>% as.data.frame()
  e_all <- X_all %>%
    mutate(across(starts_with('oX'), ~ my.lm(x_original = .,
                                             x_tilde = get(str_replace(cur_column(), "oX", "kX")),
                                             fixed_x = fixed_x,
                                             s_j = get(str_replace(cur_column(), "oX", "s_joX")) ) ,
                  .names = "{.col}.decomposition"))
  
  e_all <- suppressWarnings(e_all %>% unnest(names_sep = ".") %>% select(-starts_with('s_joX')))
  
  if( !is.null(original_X_names )){
    # put original names back: 
    e_all <- e_all %>%
      rename_with(~str_remove(.x, ".decomposition"))  %>% 
      rename_with(~ replace_tokens(.x, lookup))
    
    
  }
  return(e_all)
}



single.variant.regressions <- function(knockoff_projections, outcome , family = 'gaussian'){ # calculate alpha1j and alpha2j, their SEs
  
  
  inputs_all <- suppressWarnings(
    knockoff_projections %>% 
      transmute(across(ends_with('.tilde'), ~ list(bivar_regres(X = .,
                                                                y = outcome,
                                                                E = get(str_replace(cur_column(), ".tilde", ".E")),
                                                                s_j = get(str_replace(cur_column(), ".tilde", ".s_j")),
                                                                family = family) ) ,
                       .names = "{.col}")))
  inputs_all <- inputs_all[1,]  
  colnames(inputs_all) <- str_remove(colnames(inputs_all), '.tilde')
  
  
  inputs_all <- inputs_all  %>%
    unnest(names_sep='.', cols = colnames(inputs_all) ) %>%
    select(-contains(match = c('z_value', 'p_value')))
  colnames(inputs_all)[1] <- 'Component'
  
  inputs_all <- inputs_all %>% select(-c(ends_with('factor'), ends_with('fitted_values'), ends_with('R2')))
  
  
  inputs_all <- inputs_all %>% 
    pivot_longer(cols = -c('Component'),names_to = 'Statistic', values_to = 'Value') %>%
    mutate( temp = str_split(Statistic,pattern = '[.]', n=2)) %>% 
    rowwise() %>%
    mutate(Variable=temp[[1]], Statistic = temp[[2]]) %>%
    ungroup() %>% 
    arrange(Variable,Component) %>%
    select(Variable,Component, Statistic, Value) 
  
  # R2.all <- inputs_all %>% filter(Statistic == 'R2') %>% # R2-related code
  #   drop_na(Value) %>%
  #   mutate(Component = 'ALL', Variable = 'ALL') %>%
  #   group_by(Variable, Component, Statistic) %>%
  #   summarise(Value = mean(Value))
  
  return(inputs_all)
}


single.variant.regressions.marginal <- function(variables, outcome,family = 'gaussian'){
  
  inputs_all <- suppressWarnings( variables %>% 
                                    transmute_all( list( ~ marginal.regres(X = ., y = outcome, family=family) ) ,
                                                   .names = "{.col}") %>%
                                    unnest(names_sep='.')) %>%
    ungroup() %>%
    distinct()
  colnames(inputs_all)[1] <- 'Component'
  
  
  inputs_all <- inputs_all %>% select(-ends_with('factor'))
  
  inputs_all <- inputs_all %>% 
    pivot_longer(cols = -c('Component'),names_to = 'Statistic', values_to = 'Value') %>%
    mutate( temp = str_split(Statistic,pattern = '[.]', n=2)) %>% 
    rowwise() %>%
    mutate(Variable=temp[[1]], Statistic = temp[[2]]) %>%
    select(-c('temp')) %>%
    ungroup() %>% 
    arrange(Variable,Component) %>%
    select(Variable,Component, Statistic, Value) %>% 
    ungroup()
  
  return(inputs_all)
}





build_LD_matrix<- function(type = 'equi', # AR1
                           LD.rho = NULL, p = NULL, Sigma = NULL){
  
  if(!is.numeric(LD.rho)){
    stop('Provide valid rho value or LD matrix')
  }
  if( (1<=LD.rho)|(LD.rho<0)){
    stop('Provide valid rho value or LD matrix')
  }
  if(!((p>0)& (round(p) == p)) ) stop('Provide valid p (number of variables)')
  
  # create LD matrix where the first SNP is uncorrelated to all other SNPS
  if(LD.rho==0){
    return(diag(1, nrow = p, ncol = p))
  }
  
  if(type=='equi'){
    LD.matrix <- matrix(LD.rho, nrow = p, ncol = p)
    diag(LD.matrix) <- 1
    return(LD.matrix)
  }
  if(type=='AR1'){
    return(toeplitz(LD.rho^(0:(p-1))))
  }
  
  message('Correlation matrix cannot be produced. Revise input. ')
  return(NULL)
}

# simulation wrapper functions: 
generate_X <- function(diag_s = NULL, # to be used for model-X only in the testing phase.
                       n=NULL,
                       p = NULL,
                       LD.matrix = NULL,
                       LD.rho = NULL,
                       X.matrix = NULL,
                       knockoffs_type = NULL){
  
  fixed_x <- (knockoffs_type=='fixedx')
  
  if(is.null(LD.matrix)){
    if(is.null(LD.rho)){
      stop('Error: provide LD matrix or 0<rho<1 value')
    }
    LD.matrix <- toeplitz(LD.rho^(0:(p-1)))
  }
  
  if( is.null(X.matrix) ){
    
    # Generate X: 
    mu <- rep(0, p)
    X <- mvnfast::rmvn(n, mu, 
                       LD.matrix,
                       ncores = 8)
  }else{
    X <- X.matrix
  }
  
  
  
  if( is.null(p)){
    p <- ncol(X)
  }
  if( is.null(colnames(X))){
    colnames(X) <- paste0('var', 1:p)
  }
  
  x.names <- colnames(X)
  
  
  if(fixed_x){
    
    X <- X %>%
      as.data.frame() %>%
      mutate(across(everything(), ~ .x - mean(.x))) %>%                 # center
      mutate(across(everything(), ~ .x / sqrt(sum(.x^2)))) %>%          # L2-norm = 1
      as.matrix()
    
    
    Xknockoffs <- ko$fixed_knockoffs(X, "maxent", center=TRUE)
    # X_normalized <- Xknockoffs$X %>% as.matrix()
    diag_s <- Xknockoffs$s
    X_knockoffs <- Xknockoffs$Xko # %>% # the following is not permissible but is a desperate attempt. 
    print('test the similarity between X and Xknockoffs$X')
    # as.data.frame() %>%
    # mutate(across(everything(), ~ .x - mean(.x))) %>%                 # center
    # mutate(across(everything(), ~ .x / sqrt(sum(.x^2)))) %>%          # L2-norm = 1
    # as.matrix()
    
    # diag_s <- 1 - colSums(X_normalized * X_knockoffs)
    
    # # the following chunk is needed for prediction
    # calculate the normalization factors
    # X_ave <- X %>% as.data.frame %>% as.list() %>% map(mean) %>% bind_rows
    # X_ave <- X_ave[rep(1,nrow(X)),] 
    # X_SS <- (X - X_ave)  %>%
    #   as.data.frame %>% as.list() %>%
    #   map(function(x) sqrt(sum(x^2)) ) %>% 
    #   bind_rows
    # X_SS <- X_SS[rep(1,nrow(X)),] 
    
  }
  if(knockoffs_type == 'sdp'){
    diag_s <- create.solve_sdp(LD.matrix)
    Xknockoffs <- NULL # ko$modelX_gaussian_knockoffs(X, knockoffs_type, mu, LD.matrix)# %>% as.matrix()
    X_knockoffs <- create.gaussian(X, mu, LD.matrix, diag_s=diag_s, method = "sdp") %>% as.matrix()
    X_normalized <- NULL
  }
  
  if(knockoffs_type %in% c('maxent','mvr')){
    Xknockoffs <- ko$modelX_gaussian_knockoffs(X, knockoffs_type, mu, LD.matrix)# %>% as.matrix()
    X_knockoffs <- Xknockoffs$Xko
    diag_s <- Xknockoffs$s
    
    X_normalized <- NULL
  }
  
  
  
  
  colnames(X_knockoffs) <- str_c(x.names, '.tilde')
  if(!is.null(diag_s)){
    names(diag_s) <- x.names
  }
  # Generate knockoff projections 
  # if(fixed_x){
    decomposition <- project_variables(X = X,#_normalized,
                                       X_knockoff = X_knockoffs,
                                       fixed_x = fixed_x, 
                                       diag_s = diag_s)  
    
  # }else{
  #   decomposition <- project_variables(X = X,
  #                                      X_knockoff = X_knockoffs,
  #                                      fixed_x = FALSE,
  #                                      diag_s = diag_s) 
  # }
  
  return(list(decomposition.matrix = decomposition, original_X = X, KF_object = Xknockoffs))
  
}

generate_X_OATK <- function(n=NULL,
                            p = NULL,
                            LD.matrix = NULL,
                            LD.rho = NULL){
  
  if(is.null(LD.matrix)){
    if(is.null(LD.rho)){
      stop('Error: provide LD matrix or 0<rho<1 value')
    }
    LD.matrix <- toeplitz(LD.rho^(0:(p-1)))
  }
  
  # Generate X: 
  mu <- rep(0, p)
  X <- rmvn(n, mu, 
            LD.matrix,
            ncores = 8) 
  
  if( is.null(colnames(X))){
    colnames(X) <- paste0('var', 1:p)
  }
  x.names <- colnames(X)
  
  X_normalized <- X %>%
    as.data.frame() %>%
    mutate(across(everything(), ~ .x - mean(.x))) %>%                 # center
    mutate(across(everything(), ~ .x / sqrt(sum(.x^2)))) %>%          # L2-norm = 1
    as.matrix()
  
  decomposition <- X_normalized %>%
    bind_cols(matrix(NA, ncol = ncol(X), nrow=nrow(X),dimnames = list( NULL, str_c(x.names, '.tilde')))) %>%
    bind_cols(matrix(NA, ncol = ncol(X), nrow=nrow(X),dimnames = list( NULL, str_c(x.names, '.E')))) %>%
    bind_cols(matrix(NA, ncol = ncol(X), nrow=nrow(X),dimnames = list( NULL, str_c(x.names, '.a_1j'))))
  
  return(list(decomposition.matrix = decomposition, original_X = X))
  
}


# simulation wrapper functions: 
generate_X_MVR <- function(n=NULL,
                           p = NULL,
                           LD.matrix = NULL,
                           LD.rho = NULL,
                           X.matrix = NULL,
                           fixed_x = F,
                           scale_X = F){
  
  if(is.null(LD.matrix)){
    if(is.null(LD.rho)){
      stop('Error: provide LD matrix or 0<rho<1 value')
    }
    LD.matrix <- toeplitz(LD.rho^(0:(p-1)))
  }
  
  if( is.null(X.matrix) ){
    # Generate X: 
    mu <- rep(0, p)
    X <- rmvn(n, mu, 
              LD.matrix,
              ncores = 8)
    X <- X.matrix
  }
  
  # if(fixed_x){
  # X <- scale(X, center = TRUE, scale = FALSE)
  # }
  
  if(scale_X){
    # Normalize X matrix. 
    X <- scale(X) / sqrt(nrow(X)-1) # do we need it?  
  }
  
  if( is.null(p)){
    p <- ncol(X)
  }
  if( is.null(colnames(X))){
    colnames(X) <- paste0('var', 1:p)
  }
  
  x.names <- colnames(X)
  
  X_knockoffs <- MVR_knockoffs(X = X, mu = mu, Sigma = LD.matrix) #, seed = seed + 1000)
  diag_s <- X_knockoffs$diag_s; names(diag_s) <- x.names
  X_knockoffs <- X_knockoffs$Xk ; colnames(X_knockoffs) <- str_c(x.names, '.tilde')
  
  
  # Generate knockoff projections 
  decomposition <- project_variables(X = X,
                                     X_knockoff = X_knockoffs,
                                     fixed_x = FALSE, 
                                     diag_s = diag_s)  
  
  return(list(decomposition.matrix = decomposition,
              original_X = X))
  
}

oatk_knockoffs <- function(j,Z,U, X0){ 
  U[,-j] %*% t(U[,-j]) %*% X0[,j,drop=F] + Z[,j,drop=F] 
}

generateY_n_analyze <- function(decomposition.matrix = NULL, 
                                X = NULL,
                                k_and_effectrange = NULL, # data frame containing k, effect.sizes.min,effect.sizes.max
                                diag_s = NULL,
                                fixed_x = FALSE,
                                KF_FDR = 0.1,
                                knockoffs_type=NULL,
                                family = 'gaussian',
                                KF_object = NULL){
  
  k <- k_and_effectrange$k
  effect.sizes.min <- k_and_effectrange$effects.min
  effect.sizes.max <- k_and_effectrange$effects.max
  causal_betas <- k_and_effectrange$causal_betas
  
  p <- ncol(X)
  gamma1 <- rep(0,p)
  names(gamma1) <- colnames(X)
  # n <- nrow(decomposition.matrix)
  if(is.null(causal_betas)){
    if(ceiling(k)==1){
      causal_betas <- ceiling(p/2)
      gamma1[causal_betas] <- effect.sizes.max
    }else{
      # set.seed(19920703)
      causal_betas <- sample(x = 1:p,size = ceiling(k),replace = F)
      gamma1[causal_betas] <-  # 0.06 * sample(x = c(-1,1), size = k, replace = T)
        sample(x = c(effect.sizes.max, effect.sizes.min), size = ceiling(k), replace = T)
      # rm(list=".Random.seed", envir=globalenv())
    }
  }
  
  beta <- gamma1 <- gamma1*ifelse(fixed_x,1,1/sqrt(nrow(X)))
  beta <- data.frame( gamma1 = gamma1, beta = beta ) %>%
    rownames_to_column('Variable')
  
  y <- X %*% matrix(beta$beta, ncol = 1)
  
  if(family == 'gaussian'){
    y <- y + matrix(rnorm( n =length(y), mean = 0, sd = 1 ), ncol = 1)
  }
  if(family == 'binomial'){
    p_y <- 1/(1+exp(-y))
    N <- length(y)
    y <- rbinom(n = rep(1,N), size = rep(1,N), prob = p_y) 
  }
  
  if( knockoffs_type == 'OATK'){
    
    ### Find lambda and s_j values: 
    # addition by OATK
    y0 <- y - mean(y)
    X0 = scale(X) / sqrt(nrow(X)-1)  ## normalize the design matrix
    SVD.X = svd(X0) #X = U%*%diag(D)%*%t(V)
    U = SVD.X$u #nxp matrix
    V = SVD.X$v #pxp matrix
    D = SVD.X$d #px1 vector
    lam.ridge = max(D^2)*(2/3)^(0:40) #set to 0 for OLS, or a fixed scalar for ridge with specified regularization constant
    mdl.ridge = ridge.reg(Y=y0, U=U, D=D, V=V, lam=lam.ridge)
    lam.ridge = mdl.ridge$lam.best
    diag_s <- diag( V %*% diag((D^(-2))+lam.ridge) %*% t(V) )^(-1) # my implementaion based on pg 41
    names(diag_s) <- colnames(X0)
    
    ### Calculate r_j vactors, build knockoffs 
    n0 <- length(y)
    Z = matrix(rnorm(n0 * p),n0)
    Z = Z - U %*% (t(U) %*% Z) #orthogonalize Z w.r.t. X
    Z = scale(Z) / sqrt(n0-1)
    
    X_knockoffs <- as.list(1:p) %>% 
      map( oatk_knockoffs, Z=Z, U=U, X0=X0) %>%
      bind_cols()
    X_knockoffs <- X_knockoffs[,colnames(X)]
    colnames(X_knockoffs) <- str_c(colnames(X_knockoffs), '.tilde')
    decomposition.matrix <- project_variables(X = X0,# testing chunk, remove later
                                              X_knockoff = X_knockoffs,
                                              fixed_x = F, 
                                              diag_s = diag_s)
    remove(X0); remove(y0)
  }
  
  
  # Knockoff filter q=0.1 results:
  if( knockoffs_type %in% c('fixedx','OATK') ){
    if(family=='binomial'){
      stop('Binomial regression unvailable for Fixed-X knockoffs')
    }
    knockfilter_results <- data.frame(Variable = colnames(X)) %>%
      mutate(Component='Knockoff_filter_fdr0.1',
             Statistic = 'Rejection index', 
             Value = 1 )
    
    result <- knockoff.filter(X = X,
                              y = y,
                              knockoffs = create.fixed,
                              statistic = stat.glmnet_lambdasmax,
                              fdr = KF_FDR)$selected %>% names()
    if(!is_empty(result)){
      knockfilter_results$Value <- (!(knockfilter_results$Variable %in% result)) # 0 is when selected 
    }
    
    
    
  }else{
    
    knockfilter_results <- data.frame(Variable = colnames(X)) %>%
      mutate(Component='Knockoff_filter_fdr0.1',
             Statistic = 'Rejection index', 
             Value = 1 )
    # # Old version
    # ko_filter <- knockoff.filter(X = X, y = y, fdr = KF_FDR)
    # result <- names(ko_filter$selected)
    # if(!is_empty(result)){
    #   knockfilter_results$Value <- (!(knockfilter_results$Variable %in% result)) # 0 is when selected 
    # }
    # Manual KF implementation
    X_k <- decomposition.matrix %>% select( ends_with('.tilde') ) %>% as.matrix()
    # W = stat.glmnet_lambdasmax(X, X_k, y, family = family)
    # t = knockoff.threshold(W, fdr=0.1, offset=1)
    # selected = which(W >= t)
    
    # using Ben's package: 
    print('test here -> line 713')
    knockoff_filter <- ko$fit_lasso(y,KF_object)
    print('come here')
    # # Compute and store the fdp
    result <- colnames(X)[knockoff_filter$qvalues<0.1]
    if(!is_empty(result)){
      knockfilter_results$Value <- (!(knockfilter_results$Variable %in% result)) # 0 is when selected
    }
    
  }
  ### put back later?-----------??????????????????????????? 
  # For the fixedx and OATK: trying out to see what happens if I streach back the X and knockoffs matrices to their pre-normalization scale.
  # if( knockoffs_type %in% c('fixedx','OATK')){
  #   
  #   params <- X %>% 
  #     as.data.frame %>%
  #     summarise(across(
  #       everything(),
  #       list(
  #         center = ~ mean(.x),
  #         l2     = ~ sqrt(sum((.x - mean(.x))^2))
  #       ),
  #       .names = "{.col}__{.fn}"
  #     ))
  #   
  #   centers <- as.numeric(params[1, grepl("__center$", names(params))])
  #   l2s     <- as.numeric(params[1, grepl("__l2$",     names(params))])
  #   names(centers) <- sub("__center$", "", names(params)[grepl("__center$", names(params))])
  #   names(l2s)     <- sub("__l2$",     "", names(params)[grepl("__l2$",     names(params))])
  #   
  #   Xk <- decomposition.matrix %>% select(ends_with('.tilde')) %>%
  #     rename_at(vars(ends_with('.tilde')),
  #               ~ sub(paste0('.tilde', "$"), "", .x)) %>%
  #     mutate(across(
  #       everything(),
  #       ~ .x * l2s[cur_column()] + centers[cur_column()]
  #     )) %>%
  #     rename_with(~ paste0(.x, '.tilde')) %>%
  #     as.matrix()
  #   
  #   projections <- decomposition.matrix %>% select(ends_with('.E')) %>%
  #     rename_at(vars(ends_with('.E')),
  #               ~ sub(paste0('.E', "$"), "", .x)) %>%
  #     mutate(across(
  #       everything(),
  #       ~ .x * l2s[cur_column()]
  #     )) %>%
  #     rename_with(~ paste0(.x, '.E')) %>%
  #     as.matrix()
  #   
  #   # #the following is not needed when X is originally centered and scaled.
  #   # decomposition.matrix[,colnames(X)] <- X 
  #   # decomposition.matrix[,colnames(Xk)] <- Xk
  #   # decomposition.matrix[,colnames(projections)] <- projections
  #   
  # }
  
  
  suggested_method_results <- suggested_method(y=y,
                                               diag_s=diag_s,
                                               decomposition.matrix=decomposition.matrix,
                                               family=family)
  
  # marginal / nominal regression
  SVRs_marginal_results <- single.variant.regressions.marginal(variables = as.data.frame(X), outcome = y) 
  tmp <- SVRs_marginal_results %>% 
    filter(Statistic == 'p_value') %>% mutate(Statistic = 'p_valueBH')
  tmp$Value <- p.adjust(tmp$Value, method = 'BH')
  SVRs_marginal_results <- SVRs_marginal_results %>% bind_rows(tmp)
  remove(tmp)
  
  # Multivariate regression: 
  if(family=='gaussian'){
    tmp <- summary(lm(y~X))  
  }
  if(family=='binomial'){
    tmp <- summary(glm(y~X, family='binomial'))  
  }
  
  multiXreg <- tmp$coefficients[-1,] %>% 
    as.data.frame(.) %>%
    rownames_to_column(var = 'Variable') %>%
    mutate(Variable = str_remove(Variable, 'X')) 
  colnames(multiXreg)[4:5] <-  c('z_value', 'p_value')
  
  multiXreg <- multiXreg  %>%
    mutate(p_valueBH = NA) %>% 
    select(Variable, z_value, p_value, p_valueBH, Estimate)
  
  multiXreg$p_valueBH <- p.adjust(multiXreg$p_value, method = 'BH')
  multiXreg <- multiXreg %>% pivot_longer(cols = c('p_valueBH', 'p_value', 'z_value','Estimate'), names_to = 'Statistic', values_to = 'Value') %>%
    mutate( # Statistic = str_remove(Statistic, 'multireg_'),
      Component = 'MultiXRegression') %>%
    select(Variable, Component, Statistic, Value ) %>% ungroup() #%>%
  # bind_rows( data.frame(Variable = 'ALL',               # R2-related code
  #                       Component = 'MultiXRegression',
  #                       Statistic = 'R2',
  #                       Value =  tmp$r.squared ))
  
  
  
  suppressMessages(
    knockfilter_results %>%
      bind_rows(suggested_method_results) %>%
      bind_rows(SVRs_marginal_results) %>%
      bind_rows( multiXreg )  %>% ungroup %>% # %>% select(Statistic, Component) %>% distinct()
      # bind_rows(susie_results) %>%
      mutate(k = k, 
             effects.min = effect.sizes.min, 
             effects.max = effect.sizes.max ) %>%
      left_join(beta) %>% 
      mutate(true_causal =  (gamma1!=0),
             family = family)
  )
}


suggested_method <- function(y,diag_s, decomposition.matrix, family = family){ # analyze where the expectations-factors are simplified using the Fixed-X generation assumptions. 
  
  SVRs_results <- single.variant.regressions(knockoff_projections = decomposition.matrix, outcome = y, family = family)%>%
    pivot_wider(names_from = 'Statistic', values_from = 'Value')
  # R2_values <- SVRs_results %>% filter(Statistic =='R2') # R2-related code
  # SVRs_results <- SVRs_results %>% filter(Statistic !='R2') # R2-related code
  
  alpha_testing <-  suppressMessages( data.frame( Variable = names(diag_s),
                                                  factor= unname(2-diag_s) ,
                                                  Component = 'projection' ) %>% 
                                        bind_rows(data.frame( Variable = names(diag_s),
                                                              factor= -1,
                                                              Component = 'knockoff' )) %>%
                                        full_join(SVRs_results) %>%
                                        mutate(Estimate_adjusted = Estimate*factor,
                                               Var_adjusted = SE^2 * factor^2) %>%
                                        group_by(Variable) %>%
                                        summarise(Estimate = sum(Estimate_adjusted),
                                                  adjusted_Diff_SE = sqrt(sum(Var_adjusted))) %>%
                                        mutate(z_value = Estimate / adjusted_Diff_SE ) %>%
                                        mutate(p_value = 2*pnorm(abs(z_value), lower.tail = F),
                                               p_valueBH = NA))
  # # adaptive BH
  # alpha_testing$p_valueBH <- mutoss::adaptiveBH(pValues = alpha_testing$p_value, alpha = 0.1, silent = T)$adjPValues
  
  ## two-stage BH
  # tmp <- mutoss::two.stage(alpha_testing$p_value, alpha=0.1)
  # if(is.null(tmp$Pvals)){
  #   alpha_testing$p_valueBH <- tmp$adjPValues
  # }else{
  #   tmp <- tmp$Pvals
  #   alpha_testing$p_valueBH <- tmp[,"adjusted.pvals"] 
  # }
  # if(!('p_valueBH' %in% colnames(alpha_testing))){
  #   print('come here')
  # }
  
  ## standard BH
  alpha_testing$p_valueBH <- p.adjust(alpha_testing$p_value, method = 'BH')
  
  alpha_testing %>%
    select(-c('adjusted_Diff_SE')) %>%
    pivot_longer(cols = c("Estimate","z_value","p_value","p_valueBH"), 
                 names_to = 'Statistic',
                 values_to = 'Value') %>% 
    mutate(Component = 'adjusted_Diff') %>%
    select(Variable, Component, Statistic, Value) %>%
    ungroup() %>%
    return()
  
}
