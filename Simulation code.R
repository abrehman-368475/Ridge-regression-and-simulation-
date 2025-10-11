
rm(list=ls())
library(MASS)
sigma = 5
n=100
p=10
rho=0.999
 I=diag(1,p,p)
  N=500                                 #Simulation runs
    
    z.sn=matrix(0,n,p)
    for (i in 1:p) {
      z.sn[,i]=rnorm(n,0,1)                       #Random no generation   
    }
    
x=matrix(0,n,p)

      x=matrix(0,n,p)
      for (i in 1:p) {
        x[,i]=sqrt(1-rho^2)*z.sn[,i]+rho*z.sn[,p]    #Generating x-matrix
      }


x=scale(x,center = TRUE,scale = TRUE)    #standardizing x-matrix
      ev=eigen(cor(x))
      e.v=ev$values
      e.vec=ev$vectors
      beta=e.vec[,1]
      c=t(x)%*%x
      D=eigen(c)$vectors
      alpha=t(D)%*%beta
 Z=x%*%D
 y=Z%*%alpha+e


      Ac=t(Z)%*%Z
	Bc=t(Z)%*%y
     
        beta.hat=solve(t(x)%*%x)%*%t(x)%*%y
        y.hat=x%*%beta.hat
        e.res=y-y.hat
        sigma.hat=sum((e.res)^2)/(n-p)

      alpha.hat=solve(Ac, Bc)
alphahat.ols[,i]=alpha.hat



##---------------------HKB (1975)-------------------------------------
 
        HKB=p*A2/(sum(alphahat.m[,i]^2))
        alphahat.HKB1[,i]=solve(Ac+I*HKB,Bc)


#---------------------HKBadj (1975)-------------------------------
        
sigma.hat1=p^(1+3/p)*sigma.hat

        HKB1=p*sigma.hat1/(sum(alphahat.m[,i]^2))
        alphahat.HKB2[,i]= solve(Ac+I*HKB1,Bc)

###--------------Lawless and Wang LW (1976) ------------###
	
	LW= p*A2/sum(e.v*alphahat.m[,i]^2)
        alphahat.LW1[,i]=solve(Ac+I*LW,Bc)


###--------------Lawless and Wang LWadj (1976) ------------###
	
	LW1= p*sigma.hat1/sum(e.v*alphahat.m[,i]^2)
        alphahat.LW2[,i]=solve(Ac+I*LW1,Bc)

      

      MSE.ols=sum((alphahat.ols-c(alpha))^2)/(p*N)
	MSE.m=sum((alphahat.m-c(alpha))^2)/(p*N)
 
      
      MSE.HKB1=sum((alphahat.HKB1-c(alpha))^2)/(p*N)
	MSE.HKB2=sum((alphahat.HKB2-c(alpha))^2)/(p*N)
	MSE.HSL1=sum((alphahat.HSL1-c(alpha))^2)/(p*N)
	MSE.HSL2=sum((alphahat.HSL2-c(alpha))^2)/(p*N)

	MSE.GM1=sum((alphahat.GM1-c(alpha))^2)/(p*N)
	MSE.GM2=sum((alphahat.GM2-c(alpha))^2)/(p*N)
	MSE.KMS1=sum((alphahat.KMS1-c(alpha))^2)/(p*N)
	MSE.KMS2=sum((alphahat.KMS2-c(alpha))^2)/(p*N)

	MSE.LW1=sum((alphahat.LW1-c(alpha))^2)/(p*N)
	MSE.LW2=sum((alphahat.LW2-c(alpha))^2)/(p*N)
	


      MSE=c(MSE.ols,MSE.m,MSE.HKB1,MSE.HKB2,MSE.LW1,MSE.LW2,
	MSE.HSL1,MSE.HSL2,MSE.GM1,MSE.GM2,MSE.KMS1,MSE.KMS2)
      
      
      MSE=round(MSE,4)
      as.matrix(MSE)


