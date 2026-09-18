# Initialization:
rm(list=ls())

# Load libraries:
library(ggplot2)
library(ggrepel)
library(plyr)
library(ComplexHeatmap)
library(pheatmap)
library(pals)
library(matrixStats)
library(openxlsx)
library(geepack)
##================================================
d= read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx",sheet="Patient_General")

d$time = factor(d$Event.Name, levels=unique(d$Event.Name))
levels(d$time)=c('Baseline','Mid','<1M', '3M','6M','12M','18M','24M',NA,NA)

d = d[!is.na(d$time) & d$Record.ID!="113",] # patient 113 dropped after baseline
table(d$Record.ID)

##-------------------------------------------------------
dsub = d[,c("Record.ID","time")]
colnames(dsub) = c("id","time")
dsub$age = as.numeric(d$Age.at.Cancer.Diagnosis)
dsub$age = rep(dsub$age[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))

dsub$weight = as.numeric(d$Weight)
dsub$height = as.numeric(d$Height)

wt.bl = rep(dsub$weight[!duplicated(dsub$id)], sapply(unique(dsub$id), function(x) sum(dsub$id==x)))
dsub$weight.bl = wt.bl
dsub$weight.percent.change=(dsub$weight - wt.bl)/wt.bl*100


# height --> avg heights to complete missing measurements
dsub= ddply(dsub, .(id), function(x){
  x$height=rep(mean(x$height,na.rm=T), nrow(x))
  return(x)
})

dsub$bmi = dsub$weight/(dsub$height/100)^2

#--------------------------------------------------------
d.num = do.call(cbind, lapply(colnames(dsub)[-1],function(x) as.numeric(dsub[,x])))
colnames(d.num) = colnames(dsub)[-1]

d.tot = data.frame(id=dsub$id, d.num)
colnames(d.tot) = gsub(" |-",".",colnames(d.tot))

d.tot$fatigue.group = NA
d.tot$fatigue.group[is.element(d.tot$id, c(101,104,105,114))] = TRUE
d.tot$fatigue.group[is.element(d.tot$id, c(102, 103, 106, 108, 110, 112, 115, 116))] = FALSE

##=======================================================

base.columns = c("id","time","age","bmi","fatigue.group")
resp = "fatigue.group"


time.sel = c(6,7,8) # 6:12M, 7:18M, 8:24M
corstr="independence"
formula.sub = "~"

#========================================================
## GEE: Fatigue ~ labs
##-------------------------------------------------------
## Laboratory items:
d.lab = d[,376:442]
d.lab = apply(d.lab, 2, as.numeric)

# Replace zero measurements with the next smallest value*0.5 for log-transformation
d.lab.scaled = apply(as.matrix(d.lab), 2, function(x){
  x[which(x==0)] = 0.5*min(x[which(x!=0)])
  return(x)
})

d.lab.scaled = log2(d.lab.scaled) # log-transformation
d.lab.scaled = t(d.lab.scaled) - colMeans(d.lab.scaled, na.rm=T) # centering
d.lab.scaled = t(d.lab.scaled)



dat= data.frame(d.tot[,base.columns], d.lab.scaled)

lab.anno = data.frame(org=c(base.columns, colnames(d.lab.scaled)),
                      new=colnames(dat))


## Post-chemo data: ..................................
dat.post = dat[is.element(dat$time, time.sel),] # Baseline

dat.post = dat.post[rowSums(is.na(dat.post[,!is.element(colnames(dat.post), base.columns)]))/ncol(dat.post[,!is.element(colnames(dat.post), base.columns)])< 1,] # remove cases with >50% NAs

dat.post = dat.post[, colSums(!is.na(dat.post))/nrow(dat.post)>0.5] # remove lab measurements with >50% NAs
lab.anno = lab.anno[match(colnames(dat.post), lab.anno$new),]

## GEE analysis -----------------------
gee.lab = lapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  print(x)
  
    r = tryCatch(
      {
        geeglm(data=dat.post[!is.na(dat.post[,resp]),], id=id,
               
               formula=as.formula(paste0(resp, formula.sub, x)),
               family = binomial(),
               
               corstr = corstr,
               std.err = "san.se")  # compute sandwich SE once at the end
        
      },
      error = function(e){
        return(NULL)
      }
    )
    if(is.null(r)){
      return(r)
    }else{
      r = cbind(analyte=lab.anno$org[match(x, lab.anno$new)], data.frame(summary(r)$coefficients))
      return(r)
    }
})
gee.lab = do.call(rbind, lapply(gee.lab,function(x) x[nrow(x),]))
gee.lab$fdr = p.adjust(gee.lab$Pr...W.., method="fdr")
gee.lab = gee.lab[order(gee.lab$Pr...W..),]


## Simple U-test
p=sapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  r=wilcox.test(dat.post[dat.post[,resp]==1,x], 
                dat.post[dat.post[,resp]==0,x])$p.value
  return(r)
})
padj = p.adjust(p, method="fdr")

gee.lab$wilcoxon.pval = p[match(gee.lab$analyte, names(p))]
gee.lab$wilcoxon.fdr = padj[match(gee.lab$analyte, names(p))]
gee.lab$analyte = gsub("....","",gee.lab$analyte, fixed = T)
# head(gee.lab[,c(1,2,5,6)],n=20)


#========================================================
## GEE: Fatigue ~ metabolites
##-------------------------------------------------------
# Metabolites
d.met = read.delim("PATH_TO_DATA/VIBE_metabolomics_2024-08-13.tsv")
d.met = d.met[grep("VIBE",d.met$public_client_id),]

met.meta = read.delim("PATH_TO_DATA/metabolite_metadata_2024-08-13.tsv")

d.met = cbind(id = gsub("VIBE", "", d.met$public_client_id),
              time=gsub("VIBE[0-9]+-|-Plasma|-MET","",d.met$sample_id), 
              d.met[,-2])
d.met$time= factor(d.met$time, levels=c("BL","MID","END","3M","6M","12M","18M","24M"))
levels(d.met$time) = c("Baseline","Mid","<1M","3M","6M","12M","18M","24M")

colnames(d.met)[3:ncol(d.met)] = paste0("MET_", colnames(d.met)[3:ncol(d.met)])

d.met = d.met[,colSums(!is.na(d.met))/nrow(d.met)> 0.8]

d.met = d.met[match(paste(dsub$id, dsub$time, sep="_"), 
                    paste(d.met$id, d.met$time, sep="_")),]

d.met.scaled= log(as.matrix(d.met[,-c(1:3)]))
d.met.scaled= d.met.scaled - colMeans(d.met.scaled, na.rm=T)
dim(d.met.scaled)

dat= data.frame(d.tot[,base.columns], d.met.scaled)
# dat= data.frame(d.tot[,base.columns], d.met[,-c(1:3)])

## postChemo data: ..................................
dat.post = dat[is.element(dat$time, time.sel),] # postChemo

dat.post = dat.post[rowSums(is.na(dat.post[,!is.element(colnames(dat.post), base.columns)]))/ncol(dat.post[,!is.element(colnames(dat.post), base.columns)])< 1,] # remove cases with >50% NAs

dat.post = dat.post[, colSums(!is.na(dat.post))/nrow(dat.post)>0.5] # remove lab measurements with >50% NAs


## GEE analysis -----------------------

time_order= as.numeric(factor(dat.post$time))

gee.met = lapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  print(x)
  
  if(sum(d.met.scaled[,x]!=0, na.rm=T)<3){
    return(NULL)
  }else{
    
    r = tryCatch(
      {
        geeglm(data=dat.post[!is.na(dat.post[,resp]),], id=factor(id),
          
          formula=as.formula(paste0(resp, formula.sub, x)),
          family = binomial,
          
          corstr = corstr,
          std.err = "san.se")  # compute sandwich SE once at the end
        

      },
      error = function(e){
        return(NULL)
      }
    )
    if(is.null(r)){
      return(r)
    }else{
      r = cbind(analyte=x, data.frame(summary(r)$coefficients))
      return(r)
    }
  }
})
gee.met = do.call(rbind, lapply(gee.met,function(x) x[nrow(x),]))
gee.met$fdr = p.adjust(gee.met$Pr...W.., method="fdr")
gee.met = gee.met[order(gee.met$Pr...W..),]


## Simple U-test
p=sapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  r=wilcox.test(dat.post[dat.post[,resp]==1,x], 
                dat.post[dat.post[,resp]==0,x])$p.value
  return(r)
})
padj = p.adjust(p, method="fdr")

gee.met$wilcoxon.pval = p[match(gee.met$analyte, names(p))]
gee.met$wilcoxon.fdr = padj[match(gee.met$analyte, names(p))]
gee.met$analyte = gsub("^MET_X","",gee.met$analyte)
head(gee.met[,c(1,2,5,6)],n=20)

gee.met = cbind(gee.met, met.meta[match(gee.met$analyte, met.meta$CHEMICAL_ID),c("BIOCHEMICAL_NAME","SUPER_PATHWAY","SUB_PATHWAY")])
gee.met$CHEMICAL_ID = gee.met$analyte
gee.met$analyte = gee.met$BIOCHEMICAL_NAME


#========================================================
## GEE: Fatigue ~ proteins
##-------------------------------------------------------
# Proteins
d.prot = read.delim("PATH_TO_DATA/VIBE-proteomics_HN-2024-07-30.tsv")
d.prot = d.prot[,colSums(!is.na(d.prot))>0]
prot.meta = read.delim("PATH_TO_DATA/VIBE-proteomics-annotation_HN-2024-07-30.tsv")

colnames(d.prot)= paste0("PROT_",prot.meta$Assay[match(colnames(d.prot), prot.meta$OlinkID)])


d.prot = d.prot[!grepl("Control|MS", rownames(d.prot)),]
d.prot = cbind(id=gsub("VIBE|-.*","",rownames(d.prot)), 
               time=gsub("VIBE[0-9]+-|-Plasma.*","",rownames(d.prot)), 
               d.prot)
table(d.prot$time)
d.prot$time = factor(d.prot$time, levels=c("BL","MID","END","3M","6M","12M","18M","24M"))
levels(d.prot$time)=c("Baseline","Mid","<1M","3M","6M","12M","18M","24M")

d.prot= d.prot[match(paste(dsub$id, dsub$time, sep="_"), paste(d.prot$id, d.prot$time, sep="_")),]

d.prot = d.prot[,!duplicated(colnames(d.prot))]
colnames(d.prot) = gsub("-",".",colnames(d.prot))

d.prot.scaled = scale(d.prot[,-c(1:2)])
dat= data.frame(d.tot[,base.columns], d.prot.scaled)


## postChemo data: ..................................
dat.post = dat[is.element(dat$time, time.sel),] # Baseline

dat.post = dat.post[rowSums(is.na(dat.post[,!is.element(colnames(dat.post), base.columns)]))/ncol(dat.post[,!is.element(colnames(dat.post), base.columns)])< 1,] # remove cases with >50% NAs

dat.post = dat.post[, colSums(!is.na(dat.post))/nrow(dat.post)>0.5] # remove lab measurements with >50% NAs


dim(dat.post)

## GEE analysis (Fatigue) -----------------------
gee.prot = lapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  print(x)
  
  if(sum(d.prot[,x]!=0, na.rm=T)<3){
    return(NULL)
  }else{
    
    r = tryCatch(
      {
        geeglm(data=dat.post[!is.na(dat.post[,resp]),], id=id,
          
          formula=as.formula(paste0(resp,formula.sub, x)),
          family = binomial, 
          
          corstr = corstr,
          std.err = "san.se")  # compute sandwich SE once at the end
      },
      error = function(e){
        return(NULL)
      }
    )
    if(is.null(r)){
      return(r)
    }else{
      r = cbind(analyte=x, data.frame(summary(r)$coefficients))
      return(r)
    }
  }
})
gee.prot = do.call(rbind, lapply(gee.prot,function(x) x[nrow(x),]))
gee.prot$fdr = p.adjust(gee.prot$Pr...W.., method="fdr")
gee.prot = gee.prot[order(gee.prot$Pr...W..),]


## Simple U-test
p=sapply(colnames(dat.post)[!is.element(colnames(dat.post), base.columns)], function(x){
  r=wilcox.test(dat.post[dat.post[,resp]==1,x], 
                dat.post[dat.post[,resp]==0,x])$p.value
  return(r)
})
padj = p.adjust(p, method="fdr")

gee.prot$wilcoxon.pval = p[match(gee.prot$analyte, names(p))]
gee.prot$wilcoxon.fdr = padj[match(gee.prot$analyte, names(p))]

gee.prot$analyte = gsub("^PROT_","",gee.prot$analyte)
gee.prot$analyte = gsub("\\.","-",gee.prot$analyte)
gee.prot = data.frame(gee.prot, panel=prot.meta[match(gee.prot$analyte, prot.meta$Assay),c("Panel")])
head(gee.prot[,c(1,2,5,6)],n=20)

colSums(gee.prot[,c("Pr...W..","fdr")]<0.05)
nrow(gee.prot)

##=================================================================
# Combine reuslts:
gee.final = rbind(data.frame(type="lab", gee.lab[,1:8]), 
                  data.frame(type="met", gee.met[,1:8]), 
                  data.frame(type="prot",gee.prot[,1:8]))
gee.final$fdr = p.adjust(gee.final$Pr...W.., method="fdr")
gee.final = gee.final[order(gee.final$Pr...W..),]
rownames(gee.final)=NULL


# table(gee.final$type[gee.final$fdr<0.01])
# plot(gee.final$Estimate, -log10(gee.final$fdr), xlim=c(-5,5))



write.table(gee.final, sep="\t", quote=F, row.names = F,
            file=paste0("PATH_TO_DATA/geeTable-corstr-independence_",gsub("\\..+","",resp),"-vs-3omics_postChemo.tsv"))
