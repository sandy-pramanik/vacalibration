
data {

  int<lower=2> nCause;
  int<lower=1> nAlgo;
  array[nAlgo,nCause] int<lower=0> aj;
  array[nAlgo] int<lower=2> nTocalib;
  array[sum(nTocalib)] int<lower=1,upper=nCause> idtocalib;
  array[nAlgo+1] int<lower=0,upper=(nAlgo*nCause)> nCumtocalib;

  simplex[nCause] p0;
  array[nAlgo,nCause] vector<lower=0>[nCause] Mmatprior_asDirich;
  real<lower=0> pss;
  real<lower=0,upper=1> lambda;
  matrix[nCause,nCause] Imat;

}

parameters {

  array[nAlgo,nCause] simplex[nCause] Mmat_bysimplex;
  simplex[nCause] p_calib;

}

transformed parameters {

  array[nAlgo] matrix[nCause,nCause] Mmat;

  for(k in 1:nAlgo){

    Mmat[k] = Imat;

    for(i in 1:nTocalib[k]){

      Mmat[k][idtocalib[nCumtocalib[k]+i],idtocalib[(nCumtocalib[k]+1):nCumtocalib[k+1]]] = ((Mmat_bysimplex[k,idtocalib[nCumtocalib[k]+i]])[idtocalib[(nCumtocalib[k]+1):nCumtocalib[k+1]]]/sum((Mmat_bysimplex[k, idtocalib[nCumtocalib[k]+i]])[idtocalib[(nCumtocalib[k]+1):nCumtocalib[k+1]]]))';

    }

  }

}

model {

  target += dirichlet_lpdf(p_calib | 1 + nCause*pss*p0);

  for(k in 1:nAlgo){

    for(i in 1:nCause){

      target += dirichlet_lpdf(Mmat_bysimplex[k,i] | Mmatprior_asDirich[k,i]);

    }

    target += multinomial_lpmf(aj[k,] | ((lambda*Imat + (1-lambda)*Mmat[k])')*p_calib);

  }

}

generated quantities {

  vector[nAlgo] loglik;

  for(k in 1:nAlgo){

    loglik[k] = multinomial_lpmf(aj[k,] | ((lambda*Imat + (1-lambda)*Mmat[k])')*p_calib);

  }

}
