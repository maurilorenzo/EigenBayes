source('simulations/helpers_simulations.R')
library(infinitefactor)

Rcpp::sourceCpp("competitors/FABLE/extras/MGSP-functions.cpp")

n_sim <- 50
scenario <- 4
if(scenario == 1 | scenario == 2 ){
  k <- 10
  p <- 1000
  n <- 500
  if(scenario == 2){
    n <- 1000
  }
}
if(scenario == 3 | scenario == 4 ){
  k <- 10
  p <- 5000
  n <- 500
  if(scenario == 4){
    n <- 1000
  }
}

subsample_index<- 1:100 


mgsp_k_def <- data.frame()


adapt_to_outcome <- F; sparse <- T

if(adapt_to_outcome){
  scenario <- scenario + 4
}
if(sparse){
  scenario <- scenario + 8
}

k_sqrt_p <- floor(sqrt(p))

n_sim <- 50
pSub = 100

covStor = matrix(0, nrow = n_sim, ncol = pSub * (pSub+1)/2)
widthStor = rep(0, n_sim)

for(sim in 1:n_sim){
  set.seed(sim)
  print(sim)
  data <- gen_factor_data(
    n=n, p=p, psi_min=1, psi_max=5, r=k, 
    loading_scales=seq(0.15, 0.25, length.out = k),
    adapt_to_outcome = adapt_to_outcome, sparse = sparse
  )
  
  idx_cvg=sample(1:p, 100)
  relevantIndices<- idx_cvg
  
  idx_fr=(floor(p * 2 / 3)+1):p
  if(sparse){
    idx_fr = data$sparse_idx 
  }
  
  #compute_coverage=T, idx_cvg=idx_cvg, idx_fr=idx_fr
  
  
  Lambda_outer_0 <- tcrossprod(data$Lambda)
  Theta_0 <- Lambda_outer_0 + diag(data$Sigma)
  X <- data$F_mat %*% t(data$Lambda)
  
  
  MGSPSamplingOutput = infinitefactor::linearMGSP(X = data$Y,
                                                  nrun = 3000,
                                                  burn = 1000,
                                                  output = c("factSamples",
                                                             "sigSamples"))
  
  VY = apply(data$Y, 2, var) #correction factor
  MGSPPostProcess = MGSPPostProcessingSubmatrix_Optimized(MGSPSamplingOutput$lambdaSamps,
                                                          MGSPSamplingOutput$sigmaSamps,
                                                          0.05,
                                                          relevantIndices,
                                                          VY)
  
  truePsi0 = Theta_0[relevantIndices, relevantIndices]
  lowPsi0 = MGSPPostProcess$LowerQuantileMatrix
  highPsi0 = MGSPPostProcess$UpperQuantileMatrix
  
  truePsi0Vec = truePsi0[upper.tri(truePsi0, diag = TRUE)]
  lowPsi0Vec = lowPsi0[upper.tri(lowPsi0, diag = TRUE)]
  highPsi0Vec = highPsi0[upper.tri(highPsi0, diag = TRUE)]
  
  covStor[sim,] = as.numeric((lowPsi0Vec <= truePsi0Vec) & (truePsi0Vec <= highPsi0Vec))
  widthStor[sim] = mean(highPsi0Vec - lowPsi0Vec) 
  
  print(mean(covStor[sim,]))
  print(mean(widthStor[sim]))
  
  
}

scenario
mean(covStor)
mean(widthStor[1:sim])




