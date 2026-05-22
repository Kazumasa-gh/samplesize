library(mise)
mise()

# /*soh************************************************************************************************************************
# Eli Lilly and Company (required)-   GSS-J
# CODE NAME (required)              : lillyce\prd\ly3502970\common\Japan_consistency\consistency_GZPR.r
# PROJECT NAME (required)           : j2a-mc-GZPR | ly3502970
# DESCRIPTION (required)            : Japanese population consistency probability
# SPECIFICATIONS(required)          : lillyce\prd\ly3502970\common\Japan_consistency\consistency_GZPR_spec.docx
# VALIDATION TYPE (required)        : Independent replication
# INDEPENDENT REPLICATION (required): lillyce\prd\ly3502970\common\Japan_consistency\ir_consistency_GZPR
# ORIGINAL CODE (required)          : N/A, this is the original code
# COMPONENT CODE MODULES            : N/A
# SOFTWARE/VERSION# (required)      : R version 4.1.2 (2021-11-01)
# INFRASTRUCTURE                    : CLUWE
# DATA INPUT                        : N/A
# OUTPUT                            : lillyce\prd\ly3502970\common\Japan_consistency\consistency_GZPR.txt
# SPECIAL INSTRUCTIONS              : N/A
# -------------------------------------------------------------------------------------------------------------------------------
# DOCUMENTATION AND REVISION HISTORY SECTION (required):
# 
#        Author &
# Ver# Validator                      Date       Code History Description
# ---- -----------------------------  ---------  ---------------------------------------------------------------------------------------------------------------
# 1.0  Kazumasa Takenouchi(Primary)   13AUG2025  first version
#     & Kenji Beppu(Validation)   
# **eoh***********************************************************************************************************************************************/

library(dplyr)
library(mise)
mise()
rm(list=ls(all=TRUE)) #rm Zombies
cat("\014")
sink(file="consistency_gzpz.log",split = TRUE, append = FALSE)
outfile="consistency_gzpz.txt"
print(sessionInfo())
datetext <- as.character(as.POSIXlt(Sys.time(),tz="Japan"))
cat("Date:",datetext,"\n",file=outfile, append=FALSE)
cat("---\n",file=outfile, append=TRUE)
# stopwatch
tbase<-proc.time()
today <- Sys.Date()
# t.test
t.test2 <- function(m1,m2,s1,s2,n1,n2,m0=0,alpha=0.05,equal.variance=FALSE)
{
  if( equal.variance==FALSE ) 
  {
    se <- sqrt( (s1^2/n1) + (s2^2/n2) )
    # welch-satterthwaite df
    df <- ( (s1^2/n1 + s2^2/n2)^2 )/( (s1^2/n1)^2/(n1-1) + (s2^2/n2)^2/(n2-1) )
  } else
  {
    # pooled standard deviation, scaled by the sample sizes
    se <- sqrt( (1/n1 + 1/n2) * ((n1-1)*s1^2 + (n2-1)*s2^2)/(n1+n2-2) ) 
    df <- n1+n2-2
  }      
  t <- (m1-m2-m0)/se 
  lci <- m1-m2 + qt(alpha/2, df=df) * se
  uci <- m1-m2 - qt(alpha/2, df=df) * se
  dat <- c(m1-m2, se, t, min(pt(t,df,lower.tail=FALSE),pt(t,df,lower.tail=TRUE))*2,lci,uci)
  names(dat) <- c("Difference of means", "Std Error", "t", "p-value","LCI","UCI")
  return(dat) 
}

fisher01=0  # binary test, 1:fisher, 0:Chisq
names=
  c(
    "mu.1", # response mean of Placebo
    "mu.2", # response mean of LY
    "sd.1", # response sd of Placebo
    "sd.2", # response sd of LY
    "n.JP.1", # number of Placebo JP
    "n.JP.2", # number of LY JP
    "n.All.1", # number of Placebo All
    "n.All.2", # number of LY All
    "threshold1", # threshold JP/All>k
    "threshold2",# threshold JP>k nonJP>k
    "alpha", # primary significant level for All, two-sided
    "nim", # Non-inferiority margin
    "dorate1", # dropout rate, Non-JP
    "dorate2", # dropout rate, JP
    "n.All.t", # n.All.total
    "n.JP.t",  # n.JP.total
    "pi.1", # % of patients, co-primary, Placebo
    "pi.2",  # % of patients, co-primary, LY
    "fisher"  # binary test, 1:fisher, 0:Chisq
  )

# dummy
asm.pi=matrix(c(0.10,0.90),ncol=2) # % of patients, co-primary, Placebo, LY

########################################
nsim=100000 #Number of trials simulated, need more time for fisher
########################################

asm.th1  = c(0.5) # threshold 1
asm.th2  = c(0) # threshold 2

asm.sd=matrix(c(6.5,6.5),ncol=2) # response sd of Placebo, LY
asm.mu=matrix(c(0,2),ncol=2) # response mean of Placebo, LY

asm.nim=c(0) # NIM

#asm.JP =c(11,seq(22,41,by=1),42)
# number of subjects in JP and overall
asm.JP.P  = c( 8,11,  13,16)
asm.JP.LY = c(25,22,  35,32)

asm.All.P  = c(250)
asm.All.LY = c(500)

asm.alpha = 0.05

d11=  data.frame(asm.mu,asm.sd,
                 asm.JP.P,asm.JP.LY,
                 asm.All.P,asm.All.LY,
                 asm.th1, 0,
                 asm.alpha,0,
                 0,
                 0,
                 asm.All.P+asm.All.LY,
                 asm.JP.P+asm.JP.LY,
                 asm.pi,
                 fisher01)
colnames(d11)<-names

scenarios = rbind(d11)


RES = matrix(NA,
             ncol = 2,
             nrow=nrow(scenarios))
RES = data.frame(RES)
colnames(RES) <- c("X1"="nsim","X2"="scenario.no")
#Simulation of trials and treatment groups
set.seed(123)
#Simulate data for v1: Placebo, LY
x.JP     <- cbind(runif(nsim,0,1),runif(nsim,0,1))
x.NonJP  <- cbind(runif(nsim,0,1),runif(nsim,0,1))
#Simulate data for v2: Placebo, LY
y.JP     <- cbind(runif(nsim,0,1),runif(nsim,0,1))
y.NonJP  <- cbind(runif(nsim,0,1),runif(nsim,0,1))
for(s in 1:nrow(scenarios)){
  mu.x=c(scenarios$mu.1[s], # placebo response mean
         scenarios$mu.2[s]) # LY response mean
  sd.x=c(scenarios$sd.1[s], # placebo response sd
         scenarios$sd.2[s]) # LY response sd
  pi.x=c(scenarios$pi.1[s], # placebo % of patients
         scenarios$pi.2[s]) # LY % of patients
  n.JP.x=floor(c(scenarios$n.JP.1[s],
                 scenarios$n.JP.2[s])*(1-scenarios$dorate2[s])) # number of placebo, LY
  
  n.NonJP.x=floor(c(scenarios$n.All.1[s]-scenarios$n.JP.1[s],
                    scenarios$n.All.2[s]-scenarios$n.JP.2[s]) * (1-scenarios$dorate1[s])) # number of placebo, LY
  n.All.x  =n.NonJP.x    + n.JP.x
  
  m1.k=scenarios$threshold1[s] # threshold JP/All>k
  m2.k=scenarios$threshold2[s] # threshold JP>k nonJP>k
  alpha=scenarios$alpha[s] # alpha
  nim=scenarios$nim[s] # nim
  dorate1=scenarios$dorate1[s] # dropout rate
  dorate2=scenarios$dorate2[s] # dropout rate
  
  fisher=scenarios$fisher[s] # binary test
  
  mu.JP.s       =matrix(0, nrow=nsim, ncol=2)  
  mu.NonJP.s    =matrix(0, nrow=nsim, ncol=2)  
  mu.All.s      =matrix(0, nrow=nsim, ncol=2)
  sd2.JP.s       =matrix(0, nrow=nsim, ncol=2)  
  sd2.NonJP.s    =matrix(0, nrow=nsim, ncol=2)  
  sd2.All.s      =matrix(0, nrow=nsim, ncol=2)
  pi.JP.s       =matrix(0, nrow=nsim, ncol=2)  
  pi.NonJP.s    =matrix(0, nrow=nsim, ncol=2)  
  pi.All.s      =matrix(0, nrow=nsim, ncol=2)
  n1.JP.s       =matrix(0, nrow=nsim, ncol=2)  
  n1.NonJP.s    =matrix(0, nrow=nsim, ncol=2)  
  n1.All.s      =matrix(0, nrow=nsim, ncol=2)
  n2.JP.s       =matrix(0, nrow=nsim, ncol=2)  
  n2.NonJP.s    =matrix(0, nrow=nsim, ncol=2)  
  n2.All.s      =matrix(0, nrow=nsim, ncol=2)
  count.m1.v1.cst =matrix(0, nrow=nsim, ncol=1)
  count.m1.v1.cst2 =matrix(0, nrow=nsim, ncol=1)
  count.m1.v2.cst =matrix(0, nrow=nsim, ncol=1)
  count.m1.v2.cst2 =matrix(0, nrow=nsim, ncol=1)
  count.m1.cst =matrix(0, nrow=nsim, ncol=1)
  count.m1.cst2 =matrix(0, nrow=nsim, ncol=1)
  
  count.m2.v1.cst2=matrix(0, nrow=nsim, ncol=1)
  
  dvs1.v1.All      =matrix(0, nrow=nsim, ncol=1)  
  dvs1.v1.JP       =matrix(0, nrow=nsim, ncol=1)  
  dvs1.v1.NonJP    =matrix(0, nrow=nsim, ncol=1)  
  
  dvs1.v2.All      =matrix(0, nrow=nsim, ncol=1)  
  dvs1.v2.JP       =matrix(0, nrow=nsim, ncol=1)  
  dvs1.v2.NonJP    =matrix(0, nrow=nsim, ncol=1)  
  
  tpval=matrix(0, nrow=nsim, ncol=1)  
  lci=matrix(0, nrow=nsim, ncol=1)  
  fpval=matrix(0, nrow=nsim, ncol=1)  
  count.tpow =matrix(0, nrow=nsim, ncol=1)  
  count.fpow =matrix(0, nrow=nsim, ncol=1)  
  count.bothpow =matrix(0, nrow=nsim, ncol=1)  
  count.dvs1pos.v1.All=matrix(0, nrow=nsim, ncol=1)
  count.dvs1pos.v2.All=matrix(0, nrow=nsim, ncol=1)
  # simulation data, proportion
  
  for (d in 1:2) {
    # response mu
    mu.JP.s[,d]     =qnorm(x.JP[,d],     mean=mu.x[d],sd=sd.x[d]/sqrt(n.JP.x[d]))
    mu.NonJP.s[,d]  =qnorm(x.NonJP[,d],  mean=mu.x[d],sd=sd.x[d]/sqrt(n.NonJP.x[d]))
    mu.All.s[,d]  =(mu.JP.s[,d]    *n.JP.x[d] + 
                      mu.NonJP.s[,d]*n.NonJP.x[d]
    )/n.All.x[d]; 
    
    #Simulation of S_squared for normal distributed endpoint
    sd2.JP.s[,d]    =rchisq(nsim,n.JP.x[d]    -1)*sd.x[d]^2/(n.JP.x[d]-1)
    sd2.NonJP.s[,d] =rchisq(nsim,n.NonJP.x[d] -1)*sd.x[d]^2/(n.NonJP.x[d]-1)
    # variance of combined groups, transfer to sample variance for calculation, then transfer to unbiased variance
    sd2.All.s[,d]=(sd2.JP.s[,d]   *(n.JP.x[d]-1)   +n.JP.x[d]   *mu.JP.s[,d]^2  +
                     sd2.NonJP.s[,d]*(n.NonJP.x[d]-1)+n.NonJP.x[d]*mu.NonJP.s[,d]^2 -
                     n.All.x[d]*mu.All.s[,d]^2) / (n.All.x[d]-1)
    # When JP is n = 1, add one subject to NonJP and use the NonJP SD as a substitute for the overall SD.
    if (n.JP.x[d] == 1) {sd2.All.s[,d] =rchisq(nsim,n.NonJP.x[d] -1+1)*sd.x[d]^2/(n.NonJP.x[d]-1+1)}
    
    
    # response bin
    n1.JP.s[,d]     = qbinom(y.JP[,d],   n.JP.x[d],   pi.x[d])
    n1.NonJP.s[,d]  = qbinom(y.NonJP[,d],n.NonJP.x[d],pi.x[d])
    n2.JP.s[,d]     = n.JP.x[d]    - n1.JP.s[,d]
    n2.NonJP.s[,d]  = n.NonJP.x[d] - n1.NonJP.s[,d]
    
    n1.All.s[,d]   = n1.JP.s[,d] + n1.NonJP.s[,d]
    n2.All.s[,d]   = n2.JP.s[,d] + n2.NonJP.s[,d]
    
    pi.JP.s[,d]     = n1.JP.s[,d]     /n.JP.x[d]
    pi.NonJP.s[,d]  = n1.NonJP.s[,d]  /n.NonJP.x[d]
    pi.All.s[,d]    = n1.All.s[,d]    /n.All.x[d]
  }
  # treatment difference comapre to Placebo
  dvs1.v1.All       =mu.All.s[,2]       - mu.All.s[,1]
  dvs1.v1.JP        =mu.JP.s[,2]        - mu.JP.s[,1]
  dvs1.v1.NonJP     =mu.NonJP.s[,2]     - mu.NonJP.s[,1]
  
  dvs1.v2.All       =pi.All.s[,2]       - pi.All.s[,1]
  dvs1.v2.JP        =pi.JP.s[,2]        - pi.JP.s[,1]
  dvs1.v2.NonJP     =pi.NonJP.s[,2]     - pi.NonJP.s[,1]
  
  for(i in 1:nsim){
    #Calculation of t-test results based on simulated means and standard deviations
    t.temp1=t.test2(mu.All.s[i,2],
                    mu.All.s[i,1],
                    sqrt(sd2.All.s[i,2]),
                    sqrt(sd2.All.s[i,1]),
                    n.All.x[2],
                    n.All.x[1],
                    alpha=alpha)
    
    tpval[i]=t.temp1[4]
    
    lci[i]=t.temp1[5]
    # bin power
    ftab <- c(n1.All.s[i,1],
              n2.All.s[i,1],
              n1.All.s[i,2],
              n2.All.s[i,2]) 
    dim(ftab) <- c(2,2)
    
    if(fisher==1){fout <- fisher.test(ftab)}
    if(fisher==0){fout <- chisq.test(ftab)}
    fpval[i]= matrix(fout$p.va)
    
    # Primary power for All    
    if(
      nim==0 && 
      dvs1.v1.All[i]>0 && 
      tpval[i]<=alpha
    )
    {count.tpow[i]=1}
    
    if(nim!=0 && lci[i]+nim>0){count.tpow[i]=1}
    
    if(
      nim==0 && 
      dvs1.v2.All[i]>0 && 
      fpval[i]<=alpha
    )
    {count.fpow[i]=1}
    if(
      nim==0 && 
      dvs1.v1.All[i]>0 && 
      tpval[i]<=alpha  &&
      dvs1.v2.All[i]>0 && 
      fpval[i]<=alpha
    )
    {count.bothpow[i]=1}
    
    
    # dvs1.v1.All>0    
    if(dvs1.v1.All[i]>0){count.dvs1pos.v1.All[i]=1}
    # dvs1.v2.All>0    
    if(dvs1.v2.All[i]>0){count.dvs1pos.v2.All[i]=1}
    
    # consistency method 1 with primary significant
    if(
      nim==0 && 
      dvs1.v1.All[i]>0 && 
      tpval[i]<=alpha && 
      dvs1.v2.All[i]>0 && 
      fpval[i]<=alpha
    ){
      if(dvs1.v1.JP[i]    - dvs1.v1.All[i]   *m1.k > 0){count.m1.v1.cst[i]=1}
    }
    if(
      nim==0 && 
      (dvs1.v1.All[i]<=0 || tpval[i]>alpha ||
       dvs1.v2.All[i]<=0 || fpval[i]>alpha)
    )
    {
      count.m1.v1.cst[i]   =NA
    }
    if(
      nim==0 && 
      dvs1.v1.All[i]>0 && 
      tpval[i]<=alpha && 
      dvs1.v2.All[i]>0 && 
      fpval[i]<=alpha
    ){
      if(dvs1.v2.JP[i]    - dvs1.v2.All[i]   *m1.k > 0){count.m1.v2.cst[i]=1}
    }
    if(
      nim==0 && 
      (dvs1.v1.All[i]<=0 || tpval[i]>alpha ||
       dvs1.v2.All[i]<=0 || fpval[i]>alpha)
    )
    {
      count.m1.v2.cst[i]   =NA
    }
    # consistency method 1 regardless primary significant
    if(dvs1.v1.JP[i]+nim- (dvs1.v1.All[i]+nim)*m1.k > 0){count.m1.v1.cst2[i]=1}
    
    if(nim==0){
      if(dvs1.v2.JP[i]    - dvs1.v2.All[i]   *m1.k > 0){count.m1.v2.cst2[i]=1}
    }
    
    # consistency method 2 regardless primary significant
    if(dvs1.v1.JP[i]+nim>m2.k && dvs1.v1.NonJP[i]+nim>m2.k){count.m2.v1.cst2[i]=1}
    
  }
  RES$scenario.no[s]=s
  RES$frac.JP.sim[s] = round(scenarios$n.JP.t[s]/scenarios$n.All.t[s],digit=3)
  
  RES$n.JP1.s[s]=n.JP.x[1]
  RES$n.All1.s[s]=n.All.x[1]
  
  RES$n.JP2.s[s]=n.JP.x[2]
  RES$n.All2.s[s]=n.All.x[2]
  
  RES$sd.All1.sim[s]       =round(mean(sqrt(sd2.All.s[,1])),digit=3)
  RES$sd.JP1.sim[s]        =round(mean(sqrt(sd2.JP.s[,1])),digit=3)
  RES$sd.NonJP1.sim[s]     =round(mean(sqrt(sd2.NonJP.s[,1])),digit=3)
  RES$dAll.v1.sim[s]    =round(mean(dvs1.v1.All),digit=3)
  RES$dJP.v1.sim[s]     =round(mean(dvs1.v1.JP),digit=3)
  RES$dAll.v2.sim[s]    =round(mean(dvs1.v2.All),digit=3)
  RES$dJP.v2.sim[s]     =round(mean(dvs1.v2.JP),digit=3)
  RES$tpow[s] = mean(count.tpow) *100
  RES$dvs1pos.v1[s] = round(mean(count.dvs1pos.v1.All)*100,digit=1)
  RES$fpow[s] = mean(count.fpow) *100
  RES$dvs1pos.v2[s] = round(mean(count.dvs1pos.v2.All)*100,digit=1)
  RES$bothpow[s] = mean(count.bothpow)
  RES$m1.v1.cst[s]   = mean(count.m1.v1.cst,na.rm = TRUE)*100
  RES$m1.v2.cst[s]   = mean(count.m1.v2.cst,na.rm = TRUE)*100
  RES$m1.cst[s]      = mean(count.m1.v1.cst*count.m1.v2.cst,na.rm = TRUE)*100
  RES$m1.v1.cst2[s]   = mean(count.m1.v1.cst2,na.rm = TRUE)*100
  RES$m1.v2.cst2[s]   = mean(count.m1.v2.cst2,na.rm = TRUE)*100
  RES$m1.cst2[s]      = mean(count.m1.v1.cst2*count.m1.v2.cst2,na.rm = TRUE)*100
  
  RES$m2.v1.cst2[s]   = mean(count.m2.v1.cst2,na.rm = TRUE)*100
  
  RES$elapsed.time[s] =proc.time()[3] - tbase[3]
}
RES$nsim=nsim
RES$nim=nim

RES2 <- cbind(today,scenarios,RES)
# RES2_selected <- RES2 %>% select(mu.1, mu.2, sd.2, n.JP.1, n.All.1, m1.v1.cst2)
# write.csv(RES2_selected, "consistency_verve102.csv", row.names = FALSE)
# stopwatch
proc.time() - tbase
for(s in 1:nrow(scenarios)){
  RES2 <- cbind(scenarios,RES)[s,]
  cat("Number of simulations           :",RES2$nsim,"\n",file=outfile, append=TRUE)
  cat("Endpoint1, Mean Placebo         :",RES2$mu.1,"\n",file=outfile, append=TRUE)
  cat("Endpoint1, Mean LY              :",RES2$mu.2,"\n",file=outfile, append=TRUE)
  cat("Endpoint1, common SD            :",RES2$sd.2,"\n",file=outfile, append=TRUE)
  #  cat("Endpoint2, Response rate Placebo:",RES2$pi.1,"\n",file=outfile, append=TRUE)
  #  cat("Endpoint2, Response rate LY     :",RES2$pi.2,"\n",file=outfile, append=TRUE)
  cat("Method1 threshold:",RES2$threshold1,"\n",file=outfile, append=TRUE)
  cat("Method2 threshold:",RES2$threshold2,"\n",file=outfile, append=TRUE)
  cat("NIM:",RES2$nim,"\n",file=outfile, append=TRUE)
  cat("---------------\n",file=outfile, append=TRUE)
  #  cat("Number of randomize subjects in Placebo per arm    :",RES2$n.All.1,"\n",file=outfile, append=TRUE)
  #  cat("Number of randomize subjects in LY      per arm    :",RES2$n.All.2,"\n",file=outfile, append=TRUE)
  #  cat("Number of randomize subjects in Placebo per arm(JP):",RES2$n.JP.1,"\n",file=outfile, append=TRUE)
  #  cat("Number of randomize subjects in LY      per arm(JP):",RES2$n.JP.2,"\n",file=outfile, append=TRUE)
  #  cat("---------------\n",file=outfile, append=TRUE)
  cat("Number of complete subjects in Placebo per arm    :",RES2$n.All.1,"\n",file=outfile, append=TRUE)
  cat("Number of complete subjects in LY      per arm    :",RES2$n.All.2,"\n",file=outfile, append=TRUE)
  cat("Number of complete subjects in Placebo per arm(JP):",RES2$n.JP.1,"\n",file=outfile, append=TRUE)
  cat("Number of complete subjects in LY      per arm(JP):",RES2$n.JP.2,"\n",file=outfile, append=TRUE)
  cat("---------------\n",file=outfile, append=TRUE)
  cat("Enpoint1, overall power:",RES2$tpow,"\n",file=outfile, append=TRUE)
  # cat("Enpoint2, overall power:",RES2$fpow,"\n",file=outfile, append=TRUE)
  cat("JP/Overall:",RES2$frac.JP.sim,"\n",file=outfile, append=TRUE)
  cat("---------------\n",file=outfile, append=TRUE)
  cat("Method1, assurance probability of consistency:",RES2$m1.v1.cst2,"\n",file=outfile, append=TRUE)
  cat("Method2, assurance probability of consistency:",RES2$m2.v1.cst2,"\n",file=outfile, append=TRUE)
  cat("--------------------------------------------------------------------------\n",file=outfile, append=TRUE)
}
cat("[EOF]\n",file=outfile, append=TRUE)


sink()

