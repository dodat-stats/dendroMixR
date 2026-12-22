library(dendroMixR)
set.seed(909)
cat('=== Valid-input invariants ===\n')
checks <- 0L
for (dim in c(1,2,4)) for (K in c(2,3,7)) for (weak in c(FALSE,TRUE)) for (r in 1:10) {
 p<-rexp(K);p<-p/sum(p);mu<-matrix(rnorm(K*dim),K,dim)
 sig<-if(!weak) NULL else if(dim==1) rexp(K)+.1 else lapply(1:K,function(i){a<-matrix(rnorm(dim*dim),dim);tcrossprod(a)+diag(.1,dim)})
 obj<-dendrogram_mixing(p,mu,sig)
 mom1<-colSums(mu*p)
 mom2<-if(weak) Reduce('+',lapply(1:K,function(i)p[i]*(if(dim==1) sig[i]+mu[i,]^2 else sig[[i]]+tcrossprod(mu[i,])))) else NULL
 stopifnot(length(obj$Gs)==K, all(is.finite(obj$hc$height)), all(obj$hc$height>=0),identical(sort(obj$hc$order),1:K))
 for(j in 1:K){g<-obj$Gs[[j]];m<-as.matrix(g$thetas);stopifnot(length(g$ps)==K-j+1,abs(sum(g$ps)-1)<1e-12,max(abs(colSums(m*g$ps)-mom1))<1e-10)
 if(weak){m2<-Reduce('+',lapply(seq_along(g$ps),function(i)g$ps[i]*(if(dim==1)g$sigmas[i]+m[i,]^2 else g$sigmas[[i]]+tcrossprod(m[i,]))));stopifnot(max(abs(m2-mom2))<1e-10)}
 }
 for(j in 1:(K-1)) {
  g<-obj$Gs[[j]]; m<-as.matrix(g$thetas); kj<-length(g$ps)
  ds<-matrix(Inf,kj,kj)
  for(i in 1:(kj-1)) for(l in (i+1):kj) {
   delta<-sum((m[i,]-m[l,])^2)
   if(weak) delta<-delta+if(dim==1) abs(g$sigmas[i]-g$sigmas[l]) else sqrt(sum((g$sigmas[[i]]-g$sigmas[[l]])^2))
   ds[i,l]<-g$ps[i]*g$ps[l]/(g$ps[i]+g$ps[l])*delta
  }
  pair<-obj$merge_pair[j,]
  stopifnot(abs(obj$hc$height[j]-min(ds))<1e-10,abs(ds[pair[1],pair[2]]-min(ds))<1e-10)
 }
 checks<-checks+1L
}
cat(checks,'randomized dendrograms passed mass/mean/covariance and independent greedy-merge checks\n')
