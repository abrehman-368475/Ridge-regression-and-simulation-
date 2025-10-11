
#-Applied data R code for data with multocollinearity and heteroscedatisity -#


rm(list=ls())
library(lmtest)
library(car)
library(MASS)
data<-read.csv("C://Users//HP//OneDrive//Desktop//new article inshALLAh (1)//Tobacco.csv")
y<-data[,5]   #GDP as dependant variable
x1<-data[,1]  
x2<-data[,2]
x3<-data[,3]
x4<-data[,4]
n=length(y)
p=4
I=diag(p)

x<-cbind(x1,x2,x3,x4)
model<-lm(y~x1+x2+x3+x4)
vif(model)

 x=scale(x,center = TRUE,scale = TRUE)    #standardizing x-matrix
 y=scale(y,center = TRUE,scale = TRUE) 	# No need to standardize y

    
      c=t(x)%*%x
	e.v=eigen(cor(x))$values
      D=eigen(c)$vectors
CN=sqrt(max(e.v)/min(e.v))         # condition number
CN
      Z=x%*%D
      Ac=t(Z)%*%Z
	Bc=t(Z)%*%y
      alpha.hat=solve(Ac, Bc)
y.hat=Z%*%alpha.hat
 e.res=y-y.hat

    alphahat.m=as.vector(r.fit$coefficients)
    # To obtain A2
    e=r.fit$residuals
    w.psi=huber(u)
    u.psi=u*w.psi
    num.a2=((s^2)*sum(u.psi^2))/(n-p)
    denum.a2=(sum(deriv.psi)/n)^2
    A2=num.a2/denum.a2

##---------------------HKB (1975)-------------------------------------
 
        HKB=p*A2/(sum(alphahat.m^2))
        alphahat.HKB1=solve(Ac+I*HKB,Bc)
#---------------------HKBadj (1975)-------------------------------       

        HKB1=p*sigma.hat1/(sum(alphahat.m^2))
        alphahat.HKB2= solve(Ac+I*HKB1,Bc)

###--------------Lawless and Wang LW (1976) ------------###	
	LW= p*A2/sum(e.v*alphahat.m^2)
        alphahat.LW1=solve(Ac+I*LW,Bc)

###--------------Lawless and Wang LWadj (1976) ------------###	
	LW1= p*sigma.hat1/sum(e.v*alphahat.m^2)
        alphahat.LW2=solve(Ac+I*LW1,Bc)


###--------------------MSE--------------------------#########

K <- c(HKB,HKB1, LW,LW1, HSL,HSL1, GM,GM1, KMS,KMS1)
E <- matrix(c(alphahat.HKB1,alphahat.HKB2,alphahat.LW1,alphahat.LW2, alphahat.HSL1,
               alphahat.HSL2, alphahat.GM1, alphahat.GM2, alphahat.KMS1,alphahat.KMS2), p, st)


###------------------ PRESS for Ridge-type Estimators ----------------###

press.mat <- rep(NA, length=st)

  # Ridge hat matrix for penalty K[j]
  S_j <- x %*% solve(t(x) %*% x + K * I) %*% t(x)
  
# Diagonal leverage values
  h_j <- diag(S_j)
 
  # PRESS for estimator j
  press.mat[j] <- sum((e_j / (1 - h_j))^2)
}

# Convert to PRESS-based prediction MSE
PMSE <- press.mat / n
