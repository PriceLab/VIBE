rm(list=ls())
library(openxlsx)
library(plyr)
library(ggplot2)
library(pals)
library(cowplot)
library(ggnewscale)

# Load patient self-reported data:
d = read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx", sheet="survey")
d = t(d)
d  = d[,!is.na(d[2,])]

##====================================================
# Change self-resported answers into digit scores

mat = d[-c(1:4),] # response matrix, which exclude first 4 rows (questionnair grouping) in d

# Change text responses into digit scales [0-5]
mat[grep("not at all|none|never|notat all|Poor|No|Less than 4 hours",mat, ignore.case = T)]=1
mat[grep("a little|mild|rarely|fair|once per week or less|Less than once per week|Less than weekly|4 hours|5 hours",mat,ignore.case = T)]=2
mat[grep("moderate|occasionally|somewhat|average|more than 1 time per week|some of the time|Sometimes|1-2 times per week|6 hours|7 hours",mat,ignore.case = T)]=3
mat[grep("extremely|very severe|almost constantly|Very much|excellent|daily|all of the time|Yes|Much of the time|At least 5 times a week|At least 7 times per week|More than 9 hours",mat,ignore.case = T)]=5
mat[grep("quite a bit|severe|frequently|Quite a bit|good|several times per week|most of the time|At least 3 times a week|8 hours|9 hours",mat,ignore.case = T)]=4

# Change 1-10 scores responses into 0-5 scales. 
mat[which(mat=="1.0")]=0.5
mat[which(mat=="2.0")]=1
mat[which(mat=="3.0")]=1.5
mat[which(mat=="4.0")]=2
mat[which(mat=="5.0")]=2.5
mat[which(mat=="6.0")]=3
mat[which(mat=="7.0")]=3.5
mat[which(mat=="8.0")]=4
mat[which(mat=="9.0")]=4.5
mat[which(mat=="10.0")]=5

# Reconstruct response matrix including the questionnair grouping rows
res = rbind(d[1:4,], mat)

write.table(res, file="PATH_TO_DATA/VIBE-survey2score.tsv",quote=F, sep="\t")

##====================================================
# Average scores for the questions belonging to the same group

df = as.data.frame(t(res[,-1]))
colnames(df)[1:4]=c("Event.Name","Event.Group","Event.Group2","Event.Weight")
df[,4:ncol(df)] = apply(df[,4:ncol(df)],2,as.numeric)

df.avg = ddply(df[!is.na(df$Event.Group2),], .(Event.Group2),function(x){
  v = x[,5:ncol(x)]*x[,4]
  r=colMeans(v,na.rm=T)
  return(r)
})
rownames(df.avg) = df.avg$Event.Group2
df.avg= t(df.avg[,-1])
df.avg = data.frame(Record.ID=rownames(res)[-c(1:4)],
                    Time=res[-c(1:4),1],
                    df.avg)
write.table(df.avg, file="PATH_TO_DATA/VIBE-survey2score_averaged.tsv",quote=F, sep="\t",row.names = F)

##====================================================
## SuppFig1: Visualize using bar plots (delta_score) after wilcoxon test
##----------------------------------------------------

df.avg$Time = factor(df.avg$Time, levels=c("Screening & Baseline","Mid-treatment","Post chemo","3m post chemo","6m post chemo","12m post chemo","18m post chemo","24m post chemo"))
levels(df.avg$Time) = c("Baseline","Mid","<3M","<3M","6M","12M","18M","24M")


# calculate delta_score:
df.norm = ddply(df.avg, .(Record.ID), function(x){
  r=x[,3:ncol(x)] - x[rep(grep("Baseline",x$Time),nrow(x)),3:ncol(x)]
  return(cbind(time=x$Time,r))})


df.stack = data.frame(ID=rep(df.norm$Record.ID, ncol(df.norm)-2),
                      time=rep(df.norm$time, ncol(df.norm)-2),
                      score=unlist(df.norm[,3:ncol(df.norm)]),
                      event=rep(colnames(df.norm)[-c(1:2)], each=nrow(df.norm)))

levels(df.stack$time) = c(NA,"Chemo","Chemo","Post Chemo","Post Chemo","Post Chemo","Post Chemo")

# p-values of variables at post-chemotherapy
p.post = ddply(df.stack,.(event), function(x){
  r=wilcox.test(x$score[x$time=="Post Chemo"])$p.value
  return(c(mean=mean(x$score[x$time=="Post Chemo"],na.rm=T),
           med=median(x$score[x$time=="Post Chemo"],na.rm=T), pvalue=r))
})
p.post = p.post[order(-p.post$med, sign(p.post$mean)*log(p.post$pvalue)),]
p.post$pvalue[p.post$med==0]=NA # Exclude factors having zero median (zero-inflated variables)
p.post$fdr = p.adjust(p.post$pvalue, method="fdr")
p.post$sign= 0
p.post$sign[p.post$fdr<0.01 & p.post$med>0]=1
p.post$sign[p.post$fdr<0.01 & p.post$med<0]=-1
p.post$x = 1:nrow(p.post)
p.post$y = 4.0
p.post$fdr.label = round(p.post$fdr, digits = 3)
p.post$fdr.label[which(p.post$fdr.label==0)] = round(p.post$fdr[which(p.post$fdr.label==0)], digits = 4)
p.post$fdr.label[is.na(p.post$fdr)] = "--"

# p-values of variables during chemotherapy
p.chemo = ddply(df.stack,.(event), function(x){
  r=wilcox.test(x$score[x$time=="Chemo"])$p.value
  return(c(mean=mean(x$score[x$time=="Chemo"],na.rm=T),
           med=median(x$score[x$time=="Chemo"],na.rm=T), pvalue=r))
})
p.chemo$pvalue[p.chemo$med==0]=NA # Exclude factors having zero median (zero-inflated variables)
p.chemo$fdr = p.adjust(p.chemo$pvalue, method="fdr")
p.chemo$event = factor(p.chemo$event, levels=p.post$event)
p.chemo = p.chemo[order(p.chemo$event),]
p.chemo$sign= 0
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med>0]=1
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med<0]=-1
p.chemo$x = 1:nrow(p.chemo)
p.chemo$y = 4.3
p.chemo$fdr.label = round(p.chemo$fdr, digits = 3)
p.chemo$fdr.label[which(p.chemo$fdr.label==0)] = round(p.chemo$fdr[which(p.chemo$fdr.label==0)], digits = 4)
p.chemo$fdr.label[is.na(p.chemo$fdr)] = "--"

df.stack$event = factor(df.stack$event, levels=p.post$event)


# Box plot for self-reported side effects during and after chemotherapy:
gbox1 =
  ggplot(df.stack[!is.na(df.stack$time),],aes(x=event, y=score)) + 
  geom_hline(yintercept = 0, linetype="solid", color="grey")+
  
  geom_boxplot(aes(fill=time), color="white", fatten=15, lwd=0.1, width=0.5) +
  scale_fill_manual(values=c("#6EB1D6","#185865"), name=NULL) +
  geom_boxplot(aes(col=time), fill=NA, fatten = NULL, outlier.size = 0.5, width=0.5)+
  scale_color_manual(values=c("#6EB1D6","#185865"),name=NULL) +
  
  new_scale_color() + 
  geom_text(data=p.chemo, aes(x,y+0.6,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold", show.legend = FALSE) +
  geom_text(data=p.post, aes(x,y+0.5,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("score (self-reported)") + ylim(c(-3.5, 5)) +
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.position="bottom",legend.direction="horizontal")

##-----------------------------------------------------
## Load basic body measurements (e.g. weight, height, BP, etc)

b = read.xlsx("PATH_TO_DATA/Patient_General_edited-by-HN-2025-09.xlsx", sheet="basic_meas")
colnames(b)[2] = "time"
b[,3:ncol(b)] = apply(b[,3:ncol(b)],2,as.numeric)
b$BMI = b$Weight/(b$Height/100)^2

b$time = factor(b$time, levels=c("Screening & Baseline","Mid-treatment","Post chemo","3m post chemo","6m post chemo","12m post chemo","18m post chemo","24m post chemo"))
levels(b$time) = c("Baseline","Mid","<3M","<3M","6M","12M","18M","24M")

## calculate percent change
b.norm = ddply(b,.(Record.ID), function(x){
  r=x[,-c(1:2)] - x[rep(grep("Baseline",x$time),nrow(x)),-c(1:2)]
  r = r/x[rep(grep("Baseline",x$time),nrow(x)),-c(1:2)]*100 ## change in percentage
})
b.norm= cbind(time=b$time, b.norm)


df.stack = data.frame(ID=rep(b.norm$Record.ID, ncol(b.norm)-3),
                      time=rep(b.norm$time, ncol(b.norm)-3),
                      delta=unlist(b.norm[,4:ncol(b.norm)]),
                      item=rep(colnames(b.norm)[-c(1:3)], each=nrow(b.norm)))

levels(df.stack$time) = c(NA,"Chemo","Chemo","Post Chemo","Post Chemo","Post Chemo","Post Chemo","Post Chemo")

# p-values of variables at post-chemotherapy
p.post = ddply(df.stack,.(item), function(x){
  r=wilcox.test(x$delta[x$time=="Post Chemo"])$p.value
  return(c(mean=mean(x$delta[x$time=="Post Chemo"],na.rm=T),
           med=median(x$delta[x$time=="Post Chemo"],na.rm=T), pvalue=r))
})
p.post = p.post[order(-p.post$med, sign(p.post$mean)*log(p.post$pvalue)),]
p.post$pvalue[p.post$med==0]=NA # Exclude factors having zero median (zero-inflated variables)
p.post$fdr = p.adjust(p.post$pvalue, method="fdr")
p.post$sign= 0
p.post$sign[p.post$fdr<0.01 & p.post$med>0]=1
p.post$sign[p.post$fdr<0.01 & p.post$med<0]=-1
p.post$x = 1:nrow(p.post)
p.post$y = 66
p.post$y[is.element(p.post$item,c("Weight","BMI","Temperature"))]=20
p.post$fdr.label = round(p.post$fdr, digits = 3)
p.post$fdr.label[which(p.post$fdr.label==0)] = round(p.post$fdr[which(p.post$fdr.label==0)], digits = 4)
p.post$fdr.label[is.na(p.post$fdr)] = "--"

# p-values of variables during chemotherapy
p.chemo = ddply(df.stack,.(item), function(x){
  r=wilcox.test(x$delta[x$time=="Chemo"])$p.value
  return(c(mean=mean(x$delta[x$time=="Chemo"],na.rm=T),
           med=median(x$delta[x$time=="Chemo"],na.rm=T), pvalue=r))
})
p.chemo$pvalue[p.chemo$med==0]=NA # Exclude factors having zero median (zero-inflated variables)
p.chemo$fdr = p.adjust(p.chemo$pvalue, method="fdr")
p.chemo$item = factor(p.chemo$item, levels=p.post$item)
p.chemo = p.chemo[order(p.chemo$item),]
p.chemo$sign= 0
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med>0]=1
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med<0]=-1
p.chemo$x = 1:nrow(p.chemo)
p.chemo$y = 70
p.chemo$y[is.element(p.chemo$item,c("Weight","BMI","Temperature"))]=25
p.chemo$fdr.label = round(p.chemo$fdr, digits = 3)
p.chemo$fdr.label[which(p.chemo$fdr.label==0)] = round(p.chemo$fdr[which(p.chemo$fdr.label==0)], digits = 4)
p.chemo$fdr.label[is.na(p.chemo$fdr)] = "--"


df.stack$item = factor(df.stack$item, levels=p.post$item)

df.sub = df.stack[!is.na(df.stack$time) & is.element(df.stack$item,c("Weight","BMI","Temperature")),]
levels(df.sub$item) = c(NA,"Weight","BMI",NA,NA,"Temperature",NA)

p.chemo.sub = p.chemo[is.element(p.chemo$item, c("Weight","BMI","Temperature")),]
levels(p.chemo.sub$item) = c(NA,"Weight","BMI",NA,NA,"Temperature",NA)
p.chemo.sub$x= 1:3

p.post.sub = p.post[is.element(p.post$item, c("Weight","BMI","Temperature")),]
p.post.sub$item= factor(p.post.sub$item, levels=c("Weight","BMI","Temperature"))
p.post.sub$x= 1:3

# Box plot for body measurment changes during and after chemotherapy:
gbox2 =
  ggplot(df.sub, aes(x=item, y=delta)) + 
  geom_hline(yintercept = 0, linetype="solid", color="grey")+
  
  geom_boxplot(aes(fill=time), color="white", fatten=15, lwd=0.1, width=0.5) +
  scale_fill_manual(values=c("#6EB1D6","#185865"), name=NULL) +
  geom_boxplot(aes(col=time), fill=NA, fatten = NULL, outlier.size = 0.5, width=0.5)+
  scale_color_manual(values=c("#6EB1D6","#185865"),name=NULL) +
  
  new_scale_color() + 
  geom_text(data=p.post.sub, aes(x,y+8,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold", show.legend = FALSE) +
  geom_text(data=p.chemo.sub, aes(x,y+5,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("% change") + 
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.position="none",legend.direction="horizontal") +
  scale_y_continuous(breaks=seq(-20,20,by=10), limits=c(-20,30)) 

##.....................................................
df.sub = df.stack[!is.na(df.stack$time) & !is.element(df.stack$item,c("Weight","BMI","Temperature")),]
levels(df.sub$item) = c("Systolic.BP",NA,NA,"Diastolic.BP","Respiration.Rate",NA,"Heart.Rate")

p.chemo.sub = p.chemo[!is.element(p.chemo$item, c("Weight","BMI","Temperature")),]
levels(p.chemo.sub$item) = c("Systolic.BP",NA,NA,"Diastolic.BP","Respiration.Rate",NA,"Heart.Rate")
p.chemo.sub$x= 1:4

p.post.sub = p.post[!is.element(p.post$item, c("Weight","BMI","Temperature")),]
p.post.sub$item = factor(p.post.sub$item, levels=c("Systolic.BP",NA,NA,"Diastolic.BP","Respiration.Rate",NA,"Heart.Rate"))
p.post.sub$x= 1:4

# Box plot for self-reported side effects (2) during and after chemotherapy:
gbox3 =
  ggplot(df.sub, aes(x=item, y=delta)) + 
  geom_hline(yintercept = 0, linetype="solid", color="grey")+
  
  geom_boxplot(aes(fill=time), color="white", fatten=15, lwd=0.1, width=0.5) +
  scale_fill_manual(values=c("#6EB1D6","#185865"), name=NULL) +
  geom_boxplot(aes(col=time), fill=NA, fatten = NULL, outlier.size = 0.5, width=0.5)+
  scale_color_manual(values=c("#6EB1D6","#185865"),name=NULL) +
  
  new_scale_color() + 
  geom_text(data=p.post.sub, aes(x,y+5,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold", show.legend = FALSE) +
  geom_text(data=p.chemo.sub, aes(x,y+6,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("% change") +
  scale_y_continuous(breaks=seq(-40,60, by=20)) +
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.position="none",legend.direction="horizontal") 


gbox_tot <- plot_grid(gbox2, gbox3, nrow=1, align="hv", rel_widths = c(1, 1.2))
gbox_tot <- plot_grid(gbox_tot, gbox1, ncol=1)
gbox_tot

ggsave(gbox_tot, filename="PATH_TO_DATA/boxplot-basicMeas-sideEffects_chemo-vs-postChemo_exactPval_full.pdf", width=15, height=8)
ggsave(gbox_tot, filename="PATH_TO_DATA/boxplot-basicMeas-sideEffects_chemo-vs-postChemo_exactPval_full.png", width=15, height=8, dpi=600)
