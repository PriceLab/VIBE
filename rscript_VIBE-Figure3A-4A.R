## Rule out following factors:
## Response: Weight Change, Fatigue, Hot Flash, pains

## (old vs young / post vs pre menopause)
# - Age (regression)
# - Baseline weight (regression)
# - Menopause (two sample test)
# - HR therapy (two sample test)
# - Thyroid HR therapy (two sample test)
# - Diet habits
# - Cancer stage 

#----------------------------------------------------
# Clean enviornment
rm(list=ls())

#----------------------------------------------------
# Load libraries
library(ggplot2)
library(ggrepel)
library(plyr)
library(ComplexHeatmap)
library(pheatmap)
library(pals)
library(matrixStats)
library(cowplot)
library(ggpubr)
library(openxlsx)
library(gee)
##================================================
# Load patient self-reported data
d= read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx",sheet="Patient_General")

d$time = factor(d$Event.Name, levels=unique(d$Event.Name))
levels(d$time)=c('Baseline','Mid','<1M', '3M','6M','12M','18M','24M',NA,NA)

d = d[!is.na(d$time) & d$Record.ID!="113",] # Patient 113 was dropped after BL.
# table(d$Record.ID)

##-------------------------------------------------------
dsub = d[,c("Record.ID","time")]
colnames(dsub) = c("id","time")
dsub$age = as.numeric(d$Age.at.Cancer.Diagnosis)
dsub$age = rep(dsub$age[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))

dsub$weight = as.numeric(d$Weight)
dsub$height = as.numeric(d$Height)
dsub$bmi = dsub$weight/(dsub$height/100)^2 # Calculate BMI

wt.bl = rep(dsub$weight[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))
dsub$weight.bl = wt.bl
dsub$weight.percent.change=(dsub$weight - wt.bl)/wt.bl*100 # Calculate % weight change

#--------------------------------------------------------
# Patient clinical information (Tumor type, HR status, endocrine treatment)

d2 = read.xlsx("PATH_TO_DATA/Hormone Receptor Data_plus_HN-2025-01-13.xlsx", sheet = "Sheet2", startRow = 1)
d2 = d2[match(dsub$id, d2$Subject.Number),]

dsub$tumor.stage = factor(d2$Tumor_stage1, levels=c("0","1","2A","2B","3A","3C"))
# dsub$tumor.stage2 = factor(d2$Tumor_stage2, levels=c("0","1","2A","2B","3A","3C"))
dsub$HR.status = factor(d2$HR_status)
dsub$menopause = factor(d2$Menopause_status, levels=c("pre","post"))
dsub$endocrine.treatment = factor(d2$Endocrine.treatment)
dsub$`ERnPRnHER2n` = as.numeric(dsub$HR.status=="ER-/PR-/HER2-")
dsub$`ERpPRnHER2n` = as.numeric(dsub$HR.status=="ER+/PR-/HER2-")
dsub$`ERpPRnHER2p` = as.numeric(dsub$HR.status=="ER+/PR-/HER2+")
dsub$`ERpPRpHER2n` = as.numeric(dsub$HR.status=="ER+/PR+/HER2-")
dsub$`ERpPRpHER2p` = as.numeric(dsub$HR.status=="ER+/PR+/HER2+")
dsub$`ERpPRpHER2n` = as.numeric(dsub$HR.status=="ER+/PR+/HER2-")
dsub$`HRp` = as.numeric(grepl("PR\\+|^ER\\+", dsub$HR.status))
dsub$`HER2p` = as.numeric(grepl("HER2+", dsub$HR.status, fixed = T))
dsub$`TNBC`= as.numeric(dsub$HR.status=="ER-/PR-/HER2-")

# Neoadjuvant/adjuvant groups
dsub$neoAdj = 0
dsub$neoAdj[is.element(dsub$id,c("102","103","104","105","106","108","109","110","111","112","114","118"))]=1

## Mastectomy
d4 = read.xlsx("PATH_TO_DATA/VIBE-treatment-timelines_HN-2025-08-05.xlsx", sheet="mastectomy")
dsub$mastectomy = d4$mastectomy[match(dsub$id, d4$id)]

## number of surgeries
d5 = read.xlsx("PATH_TO_DATA/VIBE-treatment-timelines_HN-2025-08-05.xlsx", sheet="surgery")
d5 = d5[match(paste(dsub$id,dsub$time,sep="_"), paste(d5$id, d5$time, sep="_")),]

d5.sum = ddply(d5,.(id), function(x) sum(x$n_Surgery,na.rm=T))
colnames(d5.sum) = c("id","n_surgery")

dsub$n_surgery =d5.sum$n_surgery[match(dsub$id, d5.sum$id)]
#--------------------------------------------------------
## Chemotherapy information
chemo = read.delim("PATH_TO_DATA/Chemotherapies.tsv")

chemo.start.months = ddply(chemo,.(Record.ID), function(x) min(x[,6],na.rm=T)/30)
chemo.end.months = ddply(chemo,.(Record.ID), function(x) max(x[,7],na.rm=T)/30)

table(chemo$Regimen)
chemo$drugs = factor(chemo$Regimen)
levels(chemo$drugs)

levels(chemo$drugs)[grep("paclitaxel",levels(chemo$drugs), ignore.case = T)]="Paclitaxel"
levels(chemo$drugs)[grep("trastuzumab",levels(chemo$drugs), ignore.case = T)]="Trastuzumab"
levels(chemo$drugs)[grep("pertuzumab",levels(chemo$drugs), ignore.case = T)]="Pertuzumab"
levels(chemo$drugs)[grep("pembrolizumab",levels(chemo$drugs), ignore.case = T)]="Pembrolizumab"
levels(chemo$drugs)[grep("carboplatin",levels(chemo$drugs), ignore.case = T)]="Carboplatin"
levels(chemo$drugs)[grep("dose dense|dose-dense|Docetaxel \\+ Cyclophosphamide",levels(chemo$drugs), ignore.case = T)]="Dose-dense AC"
levels(chemo$drugs)[grep("cyclophosphamide",levels(chemo$drugs), ignore.case = T)]="Cyclophosphamide"
levels(chemo$drugs)[grep("doxorubicin",levels(chemo$drugs), ignore.case = T)]="Doxorubicin"
levels(chemo$drugs)[grep("docetaxel|doxotaxel",levels(chemo$drugs), ignore.case = T)]="Docetaxel"
levels(chemo$drugs)[levels(chemo$drugs)==""]=NA
levels(chemo$drugs)

chemo = chemo[,c('Record.ID','drugs')]
chemo = chemo[!is.na(chemo$drugs),]
chemo = unique(chemo)
d.chemo = as.data.frame.matrix(table(chemo))
rownames(d.chemo) = rownames(table(chemo))
d.chemo = d.chemo[match(dsub$id, rownames(d.chemo)),]
d.chemo[grep("Baseline|3M|6M|12M|18M|24M",dsub$time),]=0
colnames(d.chemo) = paste0("chemo_",colnames(d.chemo))

#--------------------------------------------------------
# Dietary information  (Time-series) 
d.diet = read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx", sheet="diet2score_avg", colNames = F)
rownames(d.diet) = d.diet[,1]
d.diet= d.diet[,-1]

d.diet= data.frame(Record.ID= unlist(d.diet[1,]),
                   time= unlist(d.diet[2,]),
                   apply(t(d.diet[-c(1:2),]),2,as.numeric))
d.diet$time = factor(d.diet$time, levels=c("Screening & Baseline", "Mid-treatment","Post chemo", "3m post chemo", "6m post chemo","12m post chemo", "18m post chemo","24m post chemo"))
levels(d.diet$time)=c('Baseline','Mid','<1M', '3M','6M','12M','18M','24M')

d.diet = d.diet[match(paste(dsub$id,dsub$time,sep="_"), 
                      paste(d.diet$Record.ID, d.diet$time,sep="_")),]

colnames(d.diet) = paste0("diet_", colnames(d.diet))
#--------------------------------------------------------
# Self-reported side effect data (in order to retrieve fatigue and activity data)
d.surv = read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx", sheet="survey2score_avg")
d.surv$Time = factor(d.surv$Time, levels=c("Screening & Baseline", "Mid-treatment","Post chemo", "3m post chemo", "6m post chemo","12m post chemo", "18m post chemo","24m post chemo"))
levels(d.surv$Time)=c('Baseline','Mid','<1M', '3M','6M','12M','18M','24M')

d.surv = d.surv[match(paste(dsub$id,dsub$time,sep="_"), paste(d.surv$Record.ID, d.surv$Time,sep="_")),]

d.surv.norm = ddply(d.surv, .(Record.ID), function(x){
  r=x[,-c(1:2)] - x[rep(which(x$Time=="Baseline"),nrow(x)),-c(1:2)]
  return(r)
})
#--------------------------------------------------------
# Endocrine exposure length by 24 months post-treatment
d.exp = read.xlsx("PATH_TO_DATA/VIBE-treatment-timelines_HN-2025-08-05.xlsx", sheet="endocrine_exposure")
d.exp = d.exp[d.exp$time=="24M",]

dsub$endocrine_length = d.exp$`endocrine_exposure[months]`[match(dsub$id, d.exp$id)]

#--------------------------------------------------------
# Change binary class data (e.g. TNBC TRUE/FALSE into numeric variable)
d.num = do.call(cbind, lapply(colnames(dsub)[-1],function(x) as.numeric(dsub[,x])))
colnames(d.num) = colnames(dsub)[-1]

d.tot = cbind(id=dsub$id, d.num, 
              d.chemo, 
              d.diet[,-c(1:2)],
              activity=d.surv.norm[,"Activity"],
              fatigue=d.surv.norm[,"Fatigue"])

colnames(d.tot) = gsub(" |-",".",colnames(d.tot))
##=======================================================
# GLM analysis: weightChange (at 24M) ~ clinical variables
#--------------------------------------------------------
d.glm = dsub[dsub$time=="24M",]
d.glm = d.glm[,!is.element(colnames(d.glm), c("weight","height","weight.gain.group","time","id","ERnPRnHER2n","ERpPRnHER2n","ERpPRnHER2p","ERpPRpHER2n","ERpPRpHER2p","HR.status"))]
d.glm$tumor.stage = as.numeric(d.glm$tumor.stage)


glm.wt = lapply(setdiff(colnames(d.glm), "weight.percent.change"), function(x){
  print(x)
  df = data.frame(weight.percent.change= d.glm$weight.percent.change,
                  var= d.glm[,x])
  df$var = scale(as.numeric(df$var))
  
    r = glm(formula=as.formula(paste0("weight.percent.change ~ var")),
            family = gaussian, data=df, method = "brglmFit") 
    
    r = as.data.frame(summary(r)$coefficients)
    return(data.frame(var=x, r))
})

glm.wt = lapply(glm.wt, function(x) x["var",])
glm.wt = do.call(rbind, glm.wt)
glm.wt$fdr = p.adjust(glm.wt$Pr...z.., method="fdr") # FDR correction
glm.wt = glm.wt[order(glm.wt$Pr...z..),]
rownames(glm.wt) = NULL
glm.wt$var = factor(glm.wt$var, levels=glm.wt$var)

#--------------------------------------------------------
# Forest plot of the GLM results:
nVar =  colSums(!is.na(d.glm)) # sample size
glm.wt$n = nVar[match(glm.wt$var, names(nVar))]
glm.wt = glm.wt[order(glm.wt$Estimate),]
glm.wt$var = factor(glm.wt$var, levels=glm.wt$var)

gforest.glm.wt <- ggplot(glm.wt) + 
  geom_vline(xintercept = 0, col="red") + 
  geom_errorbar(aes(xmin=Estimate - 1.96*Std..Error, xmax=Estimate + 1.96*Std..Error, y=var), width=0.25, col="skyblue2") +
  geom_point(aes(x=Estimate, y=var, fill=Estimate), shape=22, col="grey30") +
  scale_fill_gradient2(low="blue3", mid="white", high="red3", midpoint=0, name="Beta") +
  
  geom_text(aes(x=10, y=var, label=n), hjust=1, size=3) +
  geom_text(aes(x=11.8, y=var, label=round(Estimate,digits=1)), hjust=1, size=3) +
  geom_text(aes(x=12, y=var, label=paste0("(", round(Estimate - 1.96*Std..Error, digits=1)," to ",
                                           round(Estimate + 1.96*Std..Error, digits=1),")")), hjust=0, size=3) +
  geom_text(aes(x=17,y=var, label=round(fdr,digits=4)), hjust=0, size=3) +
  xlab("Beta coefficient with 95% CI") + ylab(NULL) +
  scale_x_continuous(breaks=seq(-6,8,by=2), limits=c(-8,18)) +
  theme_classic() + 
  
  theme(legend.position = c(0.55, 0.2), 
        legend.title.position = "top",
        legend.key.width = unit(0.25, "cm"),
        legend.key.height = unit(0.3, "cm"))

##=======================================================
# GEE analysis: weightChange ~ dietary variables
#--------------------------------------------------------
d.gee = d.diet
d.gee$weight.percent.change = d.tot$weight.percent.change
colnames(d.gee) = gsub("diet_","",colnames(d.gee))
colnames(d.gee)[1]="id"

gee.wt = lapply(setdiff(colnames(d.gee),c("id","time","weight.percent.change")), function(x){
  print(x)
    df = data.frame(d.gee[,c("id","time","weight.percent.change")],
                    var=d.gee[,x])
    r = gee(formula=as.formula("weight.percent.change ~ var"),
            corstr="independence",
            id= id, family = gaussian, data=df)
    r = as.data.frame(summary(r)$coefficients)
    r$p.value = 2*pnorm(-abs(r$`Robust z`))
    return(data.frame(var=x, r))
})
gee.wt= do.call(rbind, lapply(gee.wt,function(x) x["var",]))
gee.wt$fdr = p.adjust(gee.wt$p.value, method="fdr")
gee.wt = gee.wt[order(gee.wt$p.value),]
rownames(gee.wt) = NULL
gee.wt$var = factor(gee.wt$var, levels=gee.wt$var)
head(gee.wt)


#--------------------------------------------------------
# Forest plot of the GEE results:
nVar =  colSums(!is.na(d.gee))
gee.wt$n = nVar[match(gee.wt$var, names(nVar))]
gee.wt = gee.wt[order(gee.wt$Estimate),]
gee.wt$var = factor(gee.wt$var, levels=gee.wt$var)


gforest.gee.wt <-
  ggplot(gee.wt) + 
  geom_vline(xintercept = 0, col="red") + 
  geom_errorbar(aes(xmin=Estimate - 1.96*Robust.S.E., xmax=Estimate + 1.96*Robust.S.E., y=var), width=0.25, col="skyblue2") +
  
  geom_point(aes(x=Estimate, y=var, fill=Estimate), shape=22, col="grey30") +
  scale_fill_gradient2(low="blue3", mid="white", high="red3", midpoint=0, name="Beta") +
  
  geom_text(aes(x=5.0, y=var, label=n), hjust=0, size=3) +
  geom_text(aes(x=6.4, y=var, label=round(Estimate,digits=1)), hjust=1, size=3) +
  geom_text(aes(x=6.5, y=var, label=paste0("(", round(Estimate - 1.96*Robust.S.E., digits=1)," to ",
                                            round(Estimate + 1.96*Robust.S.E., digits=1),")")), hjust=0, size=3) +
  geom_text(aes(x=8.5,y=var, label=round(fdr,digits=4)), hjust=0, size=3) +
  xlab("Beta coefficient with 95% CI") + ylab(NULL) +
  scale_x_continuous(breaks=seq(-2,4,by=1), limits=c(-2,9)) +
  theme_classic() +
  theme(legend.position = c(0.55, 0.15), 
        legend.title.position = "top",
        legend.key.width = unit(0.25, "cm"),
        legend.key.height = unit(0.3, "cm"))


gforest.wt <- plot_grid(gforest.glm.wt, gforest.gee.wt,
          ncol=1, rel_heights = c(0.6, 1), align="hv")
gforest.wt


# save the figures:
ggsave(gforest.wt, filename="PATH_TO_DATA/forestPlot_GLMGEE-wtGain-vs-bodyMeas-diet.pdf", width=6, height=8, dpi=600)
ggsave(gforest.wt, filename="PATH_TO_DATA/forestPlot_GLMGEE-wtGain-vs-bodyMeas-diet.png", width=6, height=8, dpi=600)

##=======================================================
# GLM analysis: Fatigue (at 24M) ~ clinical variables
#--------------------------------------------------------

d.glm = dsub[dsub$time=="24M",]
d.glm = d.glm[,!is.element(colnames(d.glm), c("weight","height","weight.gain.group","ERnPRnHER2n","ERpPRnHER2n","ERpPRnHER2p","ERpPRpHER2n","ERpPRpHER2p","HR.status"))]
d.glm$tumor.stage = as.numeric(d.glm$tumor.stage)

d.glm$fatigue.group = NA
d.glm$fatigue.group[is.element(d.glm$id, c(101,104,105,114))]=TRUE
d.glm$fatigue.group[is.element(d.glm$id, c(102, 103, 106, 108, 110, 112, 115, 116))]=FALSE

# install.packages("brglm2")
library(brglm2)

glm.fa = lapply(setdiff(colnames(d.glm), c("id","time","fatigue.group")), 
                function(x){
  print(x)
  df = data.frame(group= d.glm$fatigue.group,
                  var= d.glm[,x])
  df$var = scale(as.numeric(df$var))

  
  r = glm(formula=as.formula(paste0("group ~ var")),
          family = binomial(), data=df, method = "brglmFit") 
  
  r = as.data.frame(summary(r)$coefficients)
  return(data.frame(var=x, r))
})
glm.fa = lapply(glm.fa, function(x) x["var",])
glm.fa = do.call(rbind, glm.fa)
glm.fa$fdr = p.adjust(glm.fa$Pr...z.., method="fdr")
glm.fa = glm.fa[order(glm.fa$Pr...z..),]
rownames(glm.fa) = NULL
glm.fa$var = factor(glm.fa$var, levels=glm.fa$var)
#--------------------------------------------------------
# Forest plot of the GLM results:
nVar =  colSums(!is.na(d.glm))
glm.fa$n = nVar[match(glm.fa$var, names(nVar))]
glm.fa = glm.fa[order(glm.fa$Estimate),]
glm.fa$var = factor(glm.fa$var, levels=glm.fa$var)

gforest.glm.fa <-
  ggplot(glm.fa) + 
  geom_vline(xintercept = 0, col="red") + 
  geom_errorbar(aes(xmin=Estimate - 1.96*Std..Error, xmax=Estimate + 1.96*Std..Error, y=var), width=0.25, col="skyblue2") +
  geom_point(aes(x=Estimate, y=var, fill=Estimate), shape=22, col="grey30") +
  scale_fill_gradient2(low="blue3", mid="white", high="red3", midpoint=0, name="Beta") +
  
  geom_text(aes(x=4.3, y=var, label=n), hjust=1, size=3) +
  geom_text(aes(x=5.3, y=var, label=round(Estimate,digits=1)), hjust=1, size=3) +
  geom_text(aes(x=5.5, y=var, label=paste0("(", round(Estimate - 1.96*Std..Error, digits=1)," to ",
                                          round(Estimate + 1.96*Std..Error, digits=1),")")), hjust=0, size=3) +
  geom_text(aes(x=7.5,y=var, label=round(fdr,digits=4)), hjust=0, size=3) +
  xlab("Beta coefficient with 95% CI") + ylab(NULL) +
  scale_x_continuous(breaks=seq(-3,4,by=1), limits=c(-3,8)) +
  theme_classic() + 
  
  theme(legend.position = c(0.55, 0.2), 
        legend.title.position = "top",
        legend.key.width = unit(0.25, "cm"),
        legend.key.height = unit(0.3, "cm"))

##=======================================================
# GEE analysis: fatigueGroup ~ dietary variables
#--------------------------------------------------------
d.gee = d.diet
colnames(d.gee) = gsub("diet_","",colnames(d.gee))
colnames(d.gee)[1]="id"

d.gee$fatigue.group = NA
d.gee$fatigue.group[is.element(d.gee$id, c(101,104,105,114))]=TRUE
d.gee$fatigue.group[is.element(d.gee$id, c(102, 103, 106, 108, 110, 112, 115, 116))]=FALSE



gee.fa = lapply(setdiff(colnames(d.gee),c("id","time","fatigue.group")), function(x){
  print(x)
  df = data.frame(d.gee[,c("id","time","fatigue.group")],
                  var=d.gee[,x])
  r = gee(formula=as.formula("fatigue.group ~ var"),
          # corstr="exchangeable",
          corstr="independence",
          # corstr="AR-M",
          id= id, family = binomial, data=df)
  
  r = as.data.frame(summary(r)$coefficients)
  r$p.value = 2*pnorm(-abs(r$`Robust z`))
  return(data.frame(var=x, r))
})
gee.fa= do.call(rbind, lapply(gee.fa,function(x) x["var",]))
gee.fa$fdr = p.adjust(gee.fa$p.value, method="fdr")
gee.fa = gee.fa[order(gee.fa$p.value),]
rownames(gee.fa) = NULL
gee.fa$var = factor(gee.fa$var, levels=gee.fa$var)
head(gee.fa)

#--------------------------------------------------------
# Forest plot of the GEE results:
nVar =  colSums(!is.na(d.gee))
gee.fa$n = nVar[match(gee.fa$var, names(nVar))]
gee.fa = gee.fa[order(gee.fa$Estimate),]
gee.fa$var = factor(gee.fa$var, levels=gee.fa$var)


gforest.gee.fa <-
  ggplot(gee.fa) + 
  geom_vline(xintercept = 0, col="red") + 
  geom_errorbar(aes(xmin=Estimate - 1.96*Robust.S.E., xmax=Estimate + 1.96*Robust.S.E., y=var), width=0.25, col="skyblue2") +
  
  geom_point(aes(x=Estimate, y=var, fill=Estimate), shape=22, col="grey30") +
  scale_fill_gradient2(low="blue3", mid="white", high="red3", midpoint=0, name="Beta") +
  
  geom_text(aes(x=3, y=var, label=n), hjust=0, size=3) +
  geom_text(aes(x=4.3, y=var, label=round(Estimate,digits=1)), hjust=1, size=3) +
  geom_text(aes(x=4.5, y=var, label=paste0("(", round(Estimate - 1.96*Robust.S.E., digits=1)," to ",
                                           round(Estimate + 1.96*Robust.S.E., digits=1),")")), hjust=0, size=3) +
  geom_text(aes(x=6.5,y=var, label=round(fdr,digits=4)), hjust=0, size=3) +
  xlab("Beta coefficient with 95% CI") + ylab(NULL) +
  scale_x_continuous(breaks=seq(-4, 2, by=1), limits=c(-3.5,7)) +
  theme_classic() +
  theme(legend.position = c(0.55, 0.15), 
        legend.title.position = "top",
        legend.key.width = unit(0.25, "cm"),
        legend.key.height = unit(0.3, "cm"))

gforest.fa <- plot_grid(gforest.glm.fa, gforest.gee.fa,
                        ncol=1, rel_heights = c(0.6, 1), align="hv")
gforest.fa


ggsave(gforest.fa, filename="PATH_TO_DATA//forestPlot_GLMGEE-fatigue-vs-bodyMeas-diet.pdf", width=6, height=8, dpi=600)
ggsave(gforest.fa, filename="PATH_TO_DATA//forestPlot_GLMGEE-fatigue-vs-bodyMeas-diet.png", width=6, height=8, dpi=600)
