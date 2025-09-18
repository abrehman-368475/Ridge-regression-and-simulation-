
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

    #Defining matrices
      alphahat.ols=matrix(0,nrow = p,ncol = N)
alphahat.m=matrix(0,nrow = p,ncol = N)
     
	alphahat.HKB1=matrix(0,nrow = p,ncol = N)
	alphahat.HKB2=matrix(0,nrow = p,ncol = N)
	alphahat.HSL1=matrix(0,nrow = p,ncol = N)
	alphahat.HSL2=matrix(0,nrow = p,ncol = N)
	alphahat.GM1=matrix(0,nrow = p,ncol = N)
	alphahat.GM2=matrix(0,nrow = p,ncol = N)
	alphahat.KMS1=matrix(0,nrow = p,ncol = N)
	alphahat.KMS2=matrix(0,nrow = p,ncol = N)
	alphahat.LW1=matrix(0,nrow = p,ncol = N)
	alphahat.LW2=matrix(0,nrow = p,ncol = N)

for (i in 1:N) {
    e1=rnorm(ceiling(0.90*n),0,sigma)
    e2=rnorm(floor(0.10*n),0,sigma+10)
    e=c(e1,e2)

 y=Z%*%alpha+e


      Ac=t(Z)%*%Z
	Bc=t(Z)%*%y
     
        beta.hat=solve(t(x)%*%x)%*%t(x)%*%y
        y.hat=x%*%beta.hat
        e.res=y-y.hat
        sigma.hat=sum((e.res)^2)/(n-p)

      alpha.hat=solve(Ac, Bc)
alphahat.ols[,i]=alpha.hat

r.fit=rlm(y~x-1,psi=psi.huber,k=1.345,maxit = 500)
    alphahat.m[,i]=as.vector(r.fit$coefficients)
    # To obtain A2
    e=r.fit$residuals
    s=r.fit$s
    u=e/s
    w.psi=psi.huber(u)
    u.psi=u*w.psi
    deriv.psi=psi.huber(u,deriv = 1)
    num.a2=((s^2)*sum(u.psi^2))/(n-p)
    denum.a2=(sum(deriv.psi)/n)^2
    A2=num.a2/denum.a2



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



###-----------------HSL (1976)---------------------###
          
        HSL=A2*sum((e.v*alphahat.m[,i])^2)/(sum(e.v*alphahat.m[,i]^2))^2
        alphahat.HSL1[,i]=solve(Ac+I*HSL,Bc) 
  


#############-----HSL Proposed----#########
        
        HSL1=sigma.hat1*sum((e.v*alphahat.m[,i])^2)/(sum(e.v*alphahat.m[,i]^2))^2
        alphahat.HSL2[,i]=solve(Ac+I*HSL1,Bc)

 ###-----------------Kibria (2003)   GM ---------------------###
    
        GM=A2/((prod(alphahat.m[,i])^2)^(1/p))
        alphahat.GM1[,i]=solve(Ac+I*GM,Bc)


 ###-----------------Kibria (2003)  GM proposed---------------------###
    
        
        GM1=sigma.hat1/((prod(alphahat.m[,i])^2)^(1/p))
        alphahat.GM2[,i]=solve(Ac+I*GM1,Bc)

 ###--------------KMS (2013) -------------------###


	KMS= (max(e.v)/sum(abs(alphahat.m[,i])))*(A2/max(alphahat.m[,i]^2))
	alphahat.KMS1[,i]=solve(Ac+I*KMS,Bc)


 ###--------------KMS (2013) proposed------------###

	
	KMS1= (max(e.v)/sum(abs(alphahat.m[,i])))*(sigma.hat1/max(alphahat.m[,i]^2))
      alphahat.KMS2[,i]=solve(Ac+I*KMS1,Bc)


   } #End of simulation loop for N=1000 runs.
      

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

