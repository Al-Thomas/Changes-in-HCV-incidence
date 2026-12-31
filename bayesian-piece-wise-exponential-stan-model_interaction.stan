functions{
  real survp(real lin,
  real gamma1,
  real gamma2,
  real delta1_c, #additional interaction
  real delta2_c, #additional interaction
  real t,
  real t1, 
  real t2){
    
    
    real H;  //Specify piecewise Hazard function
     if (t<=t1) { //Baseline Hazard: Early Broad DAA to 2020-01-30
     
       H = exp(lin)*t; // For this both variables are 0, hazard is just baseline linear components 
       
       } else if (t <= t2) { // Early Broad-DAA to Acute COVID Restrictions (COVID relative to baseline )
         
         H = exp(lin) * t1 + exp(lin+gamma1+delta1_c)*(t-t1); #The change here is the addition of delta1_c. 
         
         } else { // Late-Broad DAA - Early Broad-DAA  (late DAA period relative to baseline )
           
           H = exp(lin)* t1 + exp(lin+gamma1+delta1_c)*(t2-t1) + exp(lin+gamma2+delta2_c)*(t-t2);
           #Similar to above the second gamma term now has additional additive delta term 
           
         }
    
    return exp(-H);
    #return exp(-exp(lin + gamma) * (t - (1 - exp(-gamma) * fmin(t, t0)))); [ This was the previous one timeset code ]
    
  }
}
data {
  int<lower=1> N;
  int<lower=1> p_cov;#Design matrix of covariates (i.e. country & key population)
  int<lower=0,upper=1> event[N]; #indicator of incidenct infection event primary infection or reinfection. 
  vector[N] t1; # Note: This is a vector because each person has different baseline:  First Covid 2020-01-31 timepoint to <2021-12-31 
  vector[N] t2; # Note: This is a vector because each person has different baseline: Second covid timepoint from 2021-12-31 - Data end 
  vector[N] a; #Time: from first susceptible in DAA period to last observed negative 
  vector[N] b; #Time: From first susceptible in DAA period to positive test date indicating infection 
  matrix[p_cov, N] covariates;
}
parameters{
  real gamma1;
  real gamma2;
  row_vector[p_cov] beta; // note: country main effects --> needs to be a row_vector to use * operator later 
  vector[p_cov] delta1;   // country * time period 1 // assume these are okay as vectors because we are taking dot products 
  vector[p_cov] delta2;   //  country * time period 2
  
}

transformed parameters{
  vector[N] lin;
  lin = to_vector(beta*covariates);
}

#First lines of code create the Cauchy priors.
model {
  target  += cauchy_lpdf(gamma1 | 0, 10);
  target  += cauchy_lpdf(gamma2 | 0, 10);
  target  += cauchy_lpdf(delta1 | 0, 10);
  target  += cauchy_lpdf(delta2 | 0, 10);
  
  for (k in 1:p_cov) {
    target += cauchy_lpdf(beta[k] | 0, 10);
  }
  
  
  #Construct the likelihood for interval censored data 
  
  for (k in 1:N) {
    
    
    
    real delta1_c = dot_product(delta1, covariates[, k]);
    real delta2_c = dot_product(delta2, covariates[, k]);

    
    // Use survp function as defined above to 
    // compute survival at lower bound (up to last negative test observed)
    // addition of delta terms now 
    real Sa = survp(lin[k], gamma1, gamma2, delta1_c, delta2_c, a[k], t1[k],t2[k]); 

    
    if (event[k] == 1){ 
      
          // Use survp function as defined above to 
          //Compute survival at upper bound (only compute in the case of infection )
    real Sb = survp(lin[k], gamma1, gamma2, delta1_c, delta2_c, b[k], t1[k],t2[k]); 
      
      target += log(fmax(1e-12,Sa - Sb)); #For interval censored outcomes take the difference between survival up
      #to the last susceptible test and the first positive test indicating incident infection. 
      #S(a) - S(b) = P(event occurs in (a,b]) 
      #note: We have added a floor here to stop the function from going to zero. 
      } else { 
        
      target += log(fmax(1e-12,Sa)); #note: for observations in which no infection was observed return SA. 
      
        }
    

  }
}


