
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
sigma.hat<-sum((e.res)^2)/(n-p-1)


r.fit=rlm(y~x-1,psi=psi.huber,k=1.345,maxit = 500)
    alphahat.m=as.vector(r.fit$coefficients)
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
 
        HKB=p*A2/(sum(alphahat.m^2))
        alphahat.HKB1=solve(Ac+I*HKB,Bc)
#---------------------HKBadj (1975)-------------------------------       
sigma.hat1=p^(1+3/p)*sigma.hat

        HKB1=p*sigma.hat1/(sum(alphahat.m^2))
        alphahat.HKB2= solve(Ac+I*HKB1,Bc)

###--------------Lawless and Wang LW (1976) ------------###	
	LW= p*A2/sum(e.v*alphahat.m^2)
        alphahat.LW1=solve(Ac+I*LW,Bc)

###--------------Lawless and Wang LWadj (1976) ------------###	
	LW1= p*sigma.hat1/sum(e.v*alphahat.m^2)
        alphahat.LW2=solve(Ac+I*LW1,Bc)

###-----------------HSL (1976)---------------------###        
        HSL=A2*sum((e.v*alphahat.m)^2)/(sum(e.v*alphahat.m^2))^2
        alphahat.HSL1=solve(Ac+I*HSL,Bc) 
  
#############-----HSL Proposed----#########
        HSL1=sigma.hat1*sum((e.v*alphahat.m)^2)/(sum(e.v*alphahat.m^2))^2
        alphahat.HSL2=solve(Ac+I*HSL1,Bc)

 ###-----------------Kibria (2003)   GM ---------------------###
        GM=A2/((prod(alphahat.m)^2)^(1/p))
        alphahat.GM1=solve(Ac+I*GM,Bc)

 ###-----------------Kibria (2003)  GM proposed---------------------###      
        GM1=sigma.hat1/((prod(alphahat.m)^2)^(1/p))
        alphahat.GM2=solve(Ac+I*GM1,Bc)

 ###--------------KMS (2013) -------------------###
	KMS= (max(e.v)/sum(abs(alpha.hat)))*(A2/max(alpha.hat^2))
	alphahat.KMS1=solve(Ac+I*KMS,Bc)

 ###--------------KMS (2013) proposed------------###	
	KMS1= (max(e.v)/sum(abs(alphahat.m)))*(sigma.hat1/max(alphahat.m^2))
      alphahat.KMS2=solve(Ac+I*KMS1,Bc)



###--------------------MSE--------------------------#########

K <- c(HKB,HKB1, LW,LW1, HSL,HSL1, GM,GM1, KMS,KMS1)
st<-length(K)
E <- matrix(c(alphahat.HKB1,alphahat.HKB2,alphahat.LW1,alphahat.LW2, alphahat.HSL1,
               alphahat.HSL2, alphahat.GM1, alphahat.GM2, alphahat.KMS1,alphahat.KMS2), p, st)


###------------------ PRESS for Ridge-type Estimators ----------------###

press.mat <- rep(NA, length=st)

for (j in 1:st) {
  # Ridge hat matrix for penalty K[j]
  S_j <- x %*% solve(t(x) %*% x + K[j] * I) %*% t(x)
  
# Diagonal leverage values
  h_j <- diag(S_j)


 # Ridge fitted values
  yhat_j <-  x%*% E[,j]

  
  # Ridge residuals
  e_j <- y - yhat_j

  
  # PRESS for estimator j
  press.mat[j] <- sum((e_j / (1 - h_j))^2)
}

# Convert to PRESS-based prediction MSE
PMSE <- press.mat / n

# Combine with your MSE table
res2 <- data.frame(PMSE = round(PMSE,5), t(E))
colnames(res2)[-1] <- c("B1","B2","B3","B4")
rownames(res2) <- c("alphahat.HKB","alphahat.HKB1","alphahat.LW","alphahat.LW1",
                    "alphahat.HSL","alphahat.HSL1","alphahat.GM","alphahat.GM1",
                    "alphahat.KMS","alphahat.KMS1")

res2
