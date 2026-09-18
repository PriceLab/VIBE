# initialization:
rm(list=ls())

# load libraries:
library(ggplot2)
library(plyr)
library(ComplexHeatmap)
library(pheatmap)
library(pals)
library(matrixStats)
library(gee)
library(ggrepel)
library(pals)
library(openxlsx)
library(logistf)
##================================================
d= read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx",sheet="Patient_General")

d$time = factor(d$Event.Name, levels=unique(d$Event.Name))
levels(d$time)=c('Baseline','Mid','<1M', '3M','6M','12M','18M','24M',NA,NA)

d = d[!is.na(d$time) & d$Record.ID!="113",]
table(d$Record.ID)

##-------------------------------------------------------
dsub = d[,c("Record.ID","time")]
colnames(dsub) = c("id","time")
dsub$age = as.numeric(d$Age.at.Cancer.Diagnosis)
dsub$age = rep(dsub$age[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))

dsub$weight = as.numeric(d$Weight)
dsub$height = as.numeric(d$Height)
dsub$bmi = dsub$weight/(dsub$height/100)^2


wt.bl = rep(dsub$weight[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))
dsub$weight.bl = wt.bl
dsub$weight.percent.change=(dsub$weight - wt.bl)/wt.bl*100

#=========================================

d.var = do.call(cbind, lapply(colnames(dsub)[-1],function(x) as.numeric(dsub[,x])))
colnames(d.var) = colnames(dsub)[-1]

d.tot = data.frame(id=dsub$id, d.var)

##=======================================================
# Microbiome data:
d1 = read.delim("PATH_TO_DATA/VIBE/microbiome/diversigen/metaphlan/S_counts.csv", sep=",") # Batch 1
d2 = read.delim("PATH_TO_DATA/VIBE/microbiome/cosmosid/metaphlan/S_counts.csv", sep=",").# Batch 2
meta= read.delim("PATH_TO_DATA/VIBE/microbiome/diversigen/processed_old/map.txt") # Sample ID mapping table

d1.acc = ddply(d1,.(sample, s), function(x) sum(x$reads))
d2.acc = ddply(d2,.(sample, s), function(x) sum(x$reads))
d2.acc = d2.acc[!grepl("^MS", d2.acc$sample),]

d.acc = rbind(d1.acc, d2.acc)

# g.comm = unique(d.acc$g)
g.comm = intersect(d1.acc$s, d2.acc$s)
d.mib = ddply(d.acc,.(sample), function(x){
  r=x$V1[match(g.comm, x$s)]
  return(r)
})
rownames(d.mib) = d.mib$sample
d.mib = d.mib[,-1]
colnames(d.mib) = g.comm

meta = meta[is.element(meta$Sample_Name, rownames(d.mib)),]
rownames(d.mib)[match(meta$Sample_Name, rownames(d.mib))] = meta$TubeLabel
rownames(d.mib) = gsub("-STOOL_.+","", rownames(d.mib))
rownames(d.mib) = gsub("-","_", rownames(d.mib))

d.mib = t(d.mib)

# Check if the data are normalized 
# hist(colSums(d.mib))

# Normalization (reads/total_reads)
d.mib = apply(d.mib, 2, function(x) x/sum(x))
d.mib = t(d.mib)
d.mib = data.frame(id=gsub("VIBE|_.+","",rownames(d.mib)), 
                   time=factor(gsub("VIBE[0-9]+_","",rownames(d.mib)),
                            levels=c("BL","END","6M","12M","24M",NA)), 
                   d.mib)
levels(d.mib$time)=c(1,3,5,6,8)
d.mib = d.mib[order(d.mib$id, d.mib$time),]

# remove columns with a few measurement (<3)
d.mib = d.mib[!is.na(d.mib$time),]
d.mib = d.mib[,which(colSums(d.mib!=0,na.rm=T)>5)]

#..................................................
## microbiome data at a specific time
mi = match(paste(d.mib$id, d.mib$time, sep="_"), paste(d.tot$id, d.tot$time, sep="_"))
d.tot = d.tot[mi,]

d.mib = d.mib[d.mib$time==8,] # 8: 24M post
d.mib = d.mib[, colSums(d.mib==0)/nrow(d.mib) < 0.60] # Choose microorganisms with nonzero data >60%

d.mib = data.frame(fatigue.group=NA, 
                   d.mib)


## fatigue group:
d.mib$fatigue.group[is.element(d.mib$id, c(101,104,105,114))] = TRUE
d.mib$fatigue.group[is.element(d.mib$id, c(102, 103, 106, 108, 110, 112, 115, 116))] = FALSE

# Logistic regression:
res = lapply(colnames(d.mib)[-c(1:5)], function(x){
  print(x)
 
  df = data.frame(fraction=scale(d.mib[,x]), 
                  fatigue.group=d.mib$fatigue.group)
  
  df = df[!is.na(df$fatigue.group),]
  
  if(length(unique(df$fraction))>2){ # measurements at least more than 2
    r = logistf(as.formula("fatigue.group ~ fraction"), 
                control = logistf.control(maxit = 1000),
                data = df)
    
    # Extract summary table into a data frame
    r <- data.frame(
      name = x,
      Term       = names(coef(r)),
      Estimate   = coef(r),
      Std_Error  = sqrt(diag(vcov(r))),
      Lower_CI   = r$ci.lower,
      Upper_CI   = r$ci.upper,
      p_value    = r$prob
    )
  }else{
    r= NULL
  }
  return(r)
})

res = lapply(res, function(x) x["fraction",])
res = do.call(rbind, res)
res$fdr = p.adjust(res$p_value, method="fdr")
res = res[order(res$p_value),]
rownames(res) = NULL
head(res, n=10)

# Persistent fatigue is related to Lower levels of short-chain fatty acid (SCFA) producing bacteria, such as Faecalibacterium prausnitzii, Roseburia, and Eubacterium rectale [15], [16]

res.sub = res[grep("Faecalibacterium_prausnitzii|Roseburia_intestinalis|Eubacterium_rectale", res$name),]
res.sub$fdr = NA
res.sub


df.target = data.frame(group = factor(d.mib$fatigue.group, levels=c(FALSE,TRUE)),
                       rel.abundance = d.mib$Faecalibacterium_prausnitzii)
levels(df.target$group) = c("non-fatigue","fatigue")

ggplot(df.target[!is.na(df.target$group),]) + 
  geom_boxplot(aes(x=group,y=rel.abundance))
