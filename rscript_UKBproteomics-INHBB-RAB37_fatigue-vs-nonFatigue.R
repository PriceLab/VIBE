rm(list=ls())
library(ggplot2)
library(plyr)
library(matrixStats)
meta = read.delim("PATH_TO_DATA/UKB-phenotypes_fatigue.tsv")
colnames(meta) = c("eid","sex","age_i0","age_i2","age_i3",
                   "mild_fatigue","len_mild_fatigue", "severe_fatigue","len_severe_fatigue","chronic_fatigue", "fatigue_severity","easily_fatigued","last_6M")

p0 = read.delim("PATH_TO_DATA/prot0_fatigueMarkers.tsv") #UKB's INHBB and RAB37 levels

eid.comm = intersect(meta$eid, p0$eid)

meta = meta[match(eid.comm, meta$eid),]

meta$mild_fatigue[meta$mild_fatigue<0]=NA
meta$severe_fatigue[meta$severe_fatigue<0]=NA
meta$len_mild_fatigue[meta$len_mild_fatigue<0]=NA
meta$len_severe_fatigue[meta$len_severe_fatigue<0]=NA
meta$chronic_fatigue[meta$chronic_fatigu<0]=NA

table(meta$fatigue_severity)
meta$fatigue_severity = factor(meta$fatigue_severity)
levels(meta$fatigue_severity)=c(NA, 3,2,1,0)
meta$fatigue_severity = as.numeric(as.character(meta$fatigue_severity))
meta$easily_fatigued[meta$easily_fatigued<0]=NA
meta$last_6M[meta$last_6M<0]=NA
p0 = p0[match(eid.comm, p0$eid),]

df = cbind(meta, p0[,-1])

df$no.fatigue = NA
df$no.fatigue[which(df$severe_fatigue==0 & df$mild_fatigue==0 & df$fatigue_severity==0 & df$last_6M==0)]=1
table(df$no.fatigue)


# df$no_fatigue[which(df$severe_fatigue==0|df$fatigue_severity==0)]=1
# # # ## remove data for the cases that don't experice fatigue currently:
df$len_severe_fatigue[which(df$severe_fatigue==0)]=NA

table(df$len_severe_fatigue)

# # # ## remove data for the cases that don't experice fatigue currently:
df$len_mild_fatigue[which(df$mild_fatigue==0)]=NA

table(df$len_mild_fatigue)

#==============================================
## Field 120114: Persistent or recurrent tiredness, weariness or fatigue that has lasted for at least 6 months
t.test(df[which(df$last_6M==1),"rab37"], df[which(df$no.fatigue==1),"rab37"])
# t = 1.0861, df = 7835.5, p-value = 0.2775
t.test(df[which(df$last_6M==1),"inhbb"], df[which(df$no.fatigue==1),"inhbb"])
# t = 5.1399, df = 6427.7, p-value = 2.83e-07
#==============================================
# ## Mild fatigue
t.test(df[which(df$mild_fatigue==1),"rab37"], df[which(df$no.fatigue==1),"rab37"])
# # t = 0.72377, df = 10522, p-value = 0.4692
t.test(df[which(df$mild_fatigue==1),"inhbb"], df[which(df$no.fatigue==1),"inhbb"])
# # t = 3.07, df = 9001.5, p-value = 0.002147
#==============================================
# ## Severe fatigue
t.test(df[which(df$severe_fatigue==1),"rab37"], df[which(df$no.fatigue==1),"rab37"])
# # t = 1.4156, df = 340.9, p-value = 0.1578
t.test(df[which(df$severe_fatigue==1),"inhbb"], df[which(df$no.fatigue==1),"inhbb"])
# # t = 1.925, df = 286.47, p-value = 0.05522

#==============================================
## Field 120040: Fatigue severity over the past week 
# (0:No problem, 
#   1:Slight or mild problems: generally mild or intermittent, 
#   2:Moderate: considerable problems; often present and/or at a moderate level, 
#   3:Severe: pervasive, continuous, life disturbing problems)

ddply(df, .(fatigue_severity), function(x){
  r=t.test(x$rab37, df[which(df$no.fatigue==1),"rab37"])
  return(c(tval=r$statistic, p=r$p.value))
})
# fatigue_severity      tval.t           p
# 1                0 -0.40549744 0.685120251
# 2                1  1.60201306 0.109182476
# 3                2  1.62127891 0.105033827
# 4                3 -0.02805254 0.977631383
# 5               NA -2.83033982 0.004664438

ddply(df, .(fatigue_severity), function(x){
  r=t.test(x$inhbb, df[which(df$no.fatigue==1),"inhbb"])
  return(c(tval=r$statistic, p=r$p.value))
})
# fatigue_severity    tval.t            p
# 1                0  1.616278 1.060704e-01
# 2                1  1.543714 1.226931e-01
# 3                2  5.139675 2.903691e-07***
# 4                3  3.122901 1.922553e-03**
# 5               NA 14.193214 5.948672e-45
#===============================================
# Length of having severe/mild fatigue

ddply(df, .(len_severe_fatigue), function(x){
  r=t.test(x$inhbb, df[df$len_severe_fatigue==0,"inhbb"])
  return(c(t=r$statistic, p=r$p.value))
})

ddply(df, .(len_severe_fatigue), function(x){
  r=t.test(x$inhbb, df[df$len_severe_fatigue==0,"rab37"])
  return(c(t=r$statistic, p=r$p.value))
})



ddply(df, .(len_mild_fatigue), function(x){
  r=t.test(x$inhbb, df[df$len_mild_fatigue==0,"inhbb"])
  return(c(t=r$statistic, p=r$p.value))
})

ddply(df, .(len_mild_fatigue), function(x){
  r=t.test(x$inhbb, df[df$len_mild_fatigue==0,"rab37"])
  return(c(t=r$statistic, p=r$p.value))
})
