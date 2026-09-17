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
## Fig2: Visualize using bar plots (delta_score) after wilcoxon test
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
p.post$y = 4.5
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
p.chemo = p.chemo[match(p.post$event, p.chemo$event),]
p.chemo$sign= 0
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med>0]=1
p.chemo$sign[p.chemo$fdr<0.01 & p.chemo$med<0]=-1
p.chemo$x = 1:nrow(p.chemo)
p.chemo$y = 4.8
p.chemo$fdr.label = round(p.chemo$fdr, digits = 3)
p.chemo$fdr.label[which(p.chemo$fdr.label==0)] = round(p.chemo$fdr[which(p.chemo$fdr.label==0)], digits = 4)
p.chemo$fdr.label[is.na(p.chemo$fdr)] = "--"




df.stack$event = factor(df.stack$event, 
                        levels=p.post$event[which(!(is.na(p.chemo$fdr) & is.na(p.post$fdr)))])
df.stack = df.stack[!is.na(df.stack$event),]

p.chemo$event = factor(p.chemo$event, levels=levels(df.stack$event))
p.chemo = p.chemo[!is.na(p.chemo$event),]
p.chemo$x = 1:nrow(p.chemo)

p.post$event = factor(p.post$event, levels=levels(df.stack$event))
p.post = p.post[!is.na(p.post$event),]
p.post$x = 1:nrow(p.post)


df.n = ddply(df.stack[!is.na(df.stack$time) & !is.na(df.stack$score),], 
             .(event), 
             function(x){paste0(x$event[1], " (",sum(x$time=="Chemo"),"/",sum(x$time=="Post Chemo"),")")})


# Box plot for self-reported side effects during and after chemotherapy:
gbox1 =
  ggplot(df.stack[!is.na(df.stack$time),],aes(x=event, y=score)) + 
  geom_hline(yintercept = 0, linetype="solid", color="grey")+
  
  geom_boxplot(aes(fill=time), color="white", fatten=15, lwd=0.1, width=0.5) +
  scale_fill_manual(values=c("#6EB1D6","#185865"), name=NULL) +
  geom_boxplot(aes(col=time), fill=NA, fatten = NULL, outlier.size = 0.5, width=0.5)+
  scale_color_manual(values=c("#6EB1D6","#185865"),name=NULL) +
  
  new_scale_color() + 
  geom_text(data=p.chemo, aes(x,y+0.95,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold", show.legend = FALSE) +
  geom_text(data=p.post, aes(x,y+0.5,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("score (self-reported)") + 
  scale_x_discrete(labels=df.n$V1) + 
  scale_y_continuous(breaks=seq(-2,4,by=2),limits=c(-3.5, 6)) +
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


df.stack$item = factor(df.stack$item, 
                        levels=p.post$item[which(!(is.na(p.chemo$fdr) & is.na(p.post$fdr)))])
df.stack = df.stack[!is.na(df.stack$item),]

p.chemo$item = factor(p.chemo$item, levels=levels(df.stack$item))
p.chemo = p.chemo[!is.na(p.chemo$item),]
p.chemo$x = 1:nrow(p.chemo)

p.post$item = factor(p.post$item, levels=levels(df.stack$item))
p.post = p.post[!is.na(p.post$item),]
p.post$x = 1:nrow(p.post)



df.sub = df.stack[!is.na(df.stack$time) & is.element(df.stack$item,c("Weight","BMI","Temperature")),]
df.sub$item = factor(df.sub$item, levels=c("Weight","BMI","Temperature"))


p.chemo.sub = p.chemo[is.element(p.chemo$item, c("Weight","BMI","Temperature")),]
p.chemo.sub$x= 1:nrow(p.chemo.sub)

p.post.sub = p.post[is.element(p.post$item, c("Weight","BMI","Temperature")),]
p.post.sub$x= 1:nrow(p.post.sub)


df.n = ddply(df.sub[!is.na(df.sub$time) & !is.na(df.sub$delta),], 
             .(item), 
             function(x){paste0(x$item[1], " (",sum(x$time=="Chemo"),"/",sum(x$time=="Post Chemo"),")")})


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
  geom_text(data=p.chemo.sub, aes(x,y+8,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("% change") + 
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.position="none",legend.direction="horizontal") +
  scale_x_discrete(labels=df.n$V1) +
  scale_y_continuous(breaks=seq(-20,20,by=10), limits=c(-20,33)) 

##.....................................................
df.sub = df.stack[!is.na(df.stack$time) & !is.element(df.stack$item,c("Weight","BMI","Temperature")),]
df.sub$item= factor(df.sub$item, levels=c("Systolic.BP","Diastolic.BP","Heart.Rate"))

p.chemo.sub = p.chemo[!is.element(p.chemo$item, c("Weight","BMI","Temperature")),]
p.chemo.sub$x= 1:nrow(p.chemo.sub)

p.post.sub = p.post[!is.element(p.post$item, c("Weight","BMI","Temperature")),]
p.post.sub$x= 1:nrow(p.post.sub)


df.n = ddply(df.sub[!is.na(df.sub$time) & !is.na(df.sub$delta),], 
             .(item), 
             function(x){paste0(x$item[1], " (",sum(x$time=="Chemo"),"/",sum(x$time=="Post Chemo"),")")})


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
  geom_text(data=p.chemo.sub, aes(x,y+12,label=fdr.label, col=factor(sign)),  size=3, fontface = "bold",  show.legend = FALSE) +
  scale_color_manual(values=c("red","grey40","blue"), breaks=c(1,0,-1), name=NULL) + 
  
  theme_classic() + xlab(NULL) + ylab("% change") +
  scale_x_discrete(labels=df.n$V1) +
  scale_y_continuous(breaks=seq(-40,60, by=20)) +
  theme(axis.text.x = element_text(angle=90, hjust=1, vjust=0.5),
        legend.position="none",legend.direction="horizontal") 


gbox_tot <- plot_grid(gbox2, gbox3, nrow=1, align="hv")
gbox_tot <- plot_grid(gbox_tot, gbox1, ncol=1,rel_heights = c(1, 1.4))
gbox_tot

ggsave(gbox_tot, filename="PATH_TO_DATA/boxplot-basicMeas-sideEffects_chemo-vs-postChemo_exactPval.pdf", width=8, height=7)
ggsave(gbox_tot, filename="PATH_TO_DATA/boxplot-basicMeas-sideEffects_chemo-vs-postChemo_exactPval.png", width=8, height=7, dpi=600)


#=========================================================
## Fig3B: Time vs weight percent change (trajectories)
#---------------------------------------------------------
### Load endocrine duration data:
d.exp = read.xlsx("PATH_TO_DATA/VIBE-treatment-timelines_HN-2025-08-05.xlsx", sheet="endocrine_exposure")
d.exp  = d.exp[is.element(d.exp$time, c("24M","18M","12M")),]
d.exp = d.exp[order(d.exp$time, d.exp$id),]

## grouping (menopause, pre-menopause, short-term_endocrine_exposure) in weight analysis (*Here menopause and pre-menopause are for long-term endocrine_exposure)
b.norm$wtGain.24M = NA
b.norm$wtGain.24M[is.element(b.norm$Record.ID, d.exp$id[d.exp$`endocrine_exposure[months]`>=10 & d.exp$time=="24M" & d.exp$menopause==TRUE])] = "menopause"
b.norm$wtGain.24M[is.element(b.norm$Record.ID, d.exp$id[d.exp$`endocrine_exposure[months]`>=10 & d.exp$time=="24M" & d.exp$menopause==FALSE])] = "pre-menopause"
b.norm$wtGain.24M[is.element(b.norm$Record.ID, d.exp$id[d.exp$`endocrine_exposure[months]`<10 & d.exp$time=="24M"])] = "short-term_endocrine_exposure"

b.norm$wtGain.24M = factor(b.norm$wtGain.24M, levels=c("menopause","pre-menopause","short-term_endocrine_exposure"))


# Check statisics between groups
ddply(b.norm[!is.na(b.norm$time) & b.norm$time!="Baseline",], .(time), 
      function(x){
        print(x$time[1])
        wilcox.test(x$Weight[x$wtGain.24M=="short-term_endocrine_exposure"], x$Weight[x$wtGain.24M!="short-term_endocrine_exposure"])$p.value})


ddply(b.norm[!is.na(b.norm$time) & b.norm$time!="Baseline",], .(time), 
      function(x){
        print(x$time[1])
        wilcox.test(x$Weight[x$wtGain.24M=="menopause"], x$Weight[x$wtGain.24M!="pre-menopause"])$p.value})

# average weight data in each group within the same time point
wt.avg2 = ddply(b.norm[!is.na(b.norm$time),], .(wtGain.24M, time), 
                function(x) mean(x$Weight,na.rm=T))
colnames(wt.avg2) =c("wtGain.24M","time","wt.avg")

# Weight trajectory plot:
gbox_wt2 <-
  ggplot(b.norm[!is.na(b.norm$Weight) & !is.na(b.norm$wtGain.24M) & !is.na(b.norm$time),], 
         aes(x=time, y=Weight, fill=wtGain.24M)) +
  geom_hline(yintercept = 0, col="grey", linetype="dashed")+
  geom_boxplot(alpha=0.7, outlier.alpha = 0) +
  geom_jitter(aes(color=wtGain.24M), alpha=1, size=1, position=position_dodge(0.8)) +
  
  scale_fill_manual(values=c("#CE735A","skyblue2","grey90"),breaks=c("menopause","pre-menopause","short-term_endocrine_exposure"),name=NULL) +
  scale_color_manual(values=c("#9C1C06","blue","grey30"), breaks=c("menopause","pre-menopause","short-term_endocrine_exposure"),name=NULL) +
  
  geom_line(aes(x=as.numeric(time) + (as.numeric(wtGain.24M) - 2)/3,  
                group=Record.ID, col=wtGain.24M), alpha=0.3) +
  
  geom_line(data=wt.avg2[!is.na(wt.avg2$wtGain.24M),], 
            aes(x=as.numeric(time) + (as.numeric(wtGain.24M) - 2)/3, 
                y=wt.avg, group=wtGain.24M, col=wtGain.24M), linewidth=1) +
  
  theme_bw() + xlab(NULL) + ylab("weight change[%]") +
  theme(legend.position = "bottom", legend.direction = "vertical")
gbox_wt2


ggsave(gbox_wt2, filename="PATH_TO_DATA/boxplot-trajectory_time-vs-wtChange_groupByEndocrine-Menopause.pdf", width=5, height=4)
ggsave(gbox_wt2, filename="PATH_TO_DATA/boxplot-trajectory_time-vs-wtChange_groupByEndocrine-Menopause.png", width=5, height=4, dpi=600)


#=========================================================
## Fig3C: Endocrne treatment length vs % weight change (menopause status)
#---------------------------------------------------------

library(ggpubr)
gbox.wtDiff <-
  ggplot(d.exp[d.exp$`endocrine_exposure[months]`>=10,], 
         aes(x=menopause, y=weight.percent.change, fill=menopause)) + 
  geom_violin(alpha=0.3, scale="width") + geom_boxplot(width=0.25) +
  scale_fill_manual(values=c("red","dodgerblue"), breaks=c(TRUE,FALSE)) + 
  scale_x_discrete(name=NULL, labels=c("pre-menopause","menopause")) + 
  # ylab(expression("weight change[%] (patients with">="10M-treatment)")) +
  ylab(bquote(atop("weight change[%]","(patients with">="10M-treatment"))) +
  geom_jitter(width=0.25)+
  stat_compare_means() + theme_bw() + ylim(c(-5,23)) + theme(legend.position = "bottom")

gbox.wtDiff


## Regression for weight change ~ endocrine lengths
reg1 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$menopaus==TRUE], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$menopaus==TRUE]))
reg1=summary(reg1)

reg0 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$menopaus==FALSE], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$menopaus==FALSE]))
reg0=summary(reg0)

gplot.wtDiff <- ggplot(d.exp, aes(x=`endocrine_exposure[months]`, y=weight.percent.change)) + 
  geom_point(aes(col=menopause)) + 
  scale_color_manual(values=c("red","dodgerblue"), breaks=c(TRUE,FALSE)) +
  geom_abline(slope=reg0$coefficients[2,"Estimate"], 
              intercept=reg0$coefficients[1,"Estimate"], col="dodgerblue") +
  geom_abline(slope=reg1$coefficients[2,"Estimate"], 
              intercept=reg1$coefficients[1,"Estimate"], col="red") +
  geom_text(x=10, y=-6, col="dodgerblue", hjust=0, size=3.5,
            label=paste0("r2=", round(reg0$adj.r.squared, digits=3)," (p=",format(reg0$coefficients["x","Pr(>|t|)"], digits=2),")")) + 
  geom_text(x=10, y=-10, col="red", hjust=0, size=3.5,
            label=paste0("r2=", round(reg1$adj.r.squared, digits=3)," (p=",format(reg1$coefficients["x","Pr(>|t|)"], digits=2),")")) + 
  xlab("endocrine treatment length [M]") + 
  ylab("weight change[%]\nbetween 12-24M") +
  theme_bw() + theme(legend.position = "bottom")


ggplot(d.exp[is.element(d.exp$time,c("12M","18M","24M")),], 
       aes(x=`endocrine_exposure[months]`, y=weight.percent.change)) + 
  geom_point(aes(col=menopause)) + 
  scale_color_manual(values=c("red","dodgerblue"), breaks=c(TRUE,FALSE)) +
  xlab("endocrine treatment length [M]") + 
  ylab("weight change[%]") + ggtitle("12-24M")

ggplot(d.exp[is.element(d.exp$time,c("12M","18M","24M")),], 
       aes(x=`endocrine_exposure[months]`)) + 
  geom_density(aes(col=menopause), bw=2.5) + 
  scale_color_manual(values=c("red","dodgerblue"), breaks=c(TRUE,FALSE)) +
  xlab("endocrine treatment length [M]") + 
  # ylab("weight change[%]") + 
  ggtitle("12-24M")


gplot.wtDiff.final <- plot_grid(gplot.wtDiff, gbox.wtDiff)
gplot.wtDiff.final

ggsave(gplot.wtDiff.final, filename="PATH_TO_DATA/boxplot_wtChange-vs-endocrineLengths.pdf", width=6, height=3, dpi=600)

ggsave(gplot.wtDiff.final, filename="PATH_TO_DATA/boxplot_wtChange-vs-endocrineLengths.png", width=6, height=3, dpi=600)

#=========================================================
## SuppFig2A: Endocrne treatment length vs Age
#---------------------------------------------------------

gbox.wtDiff.age <-
  ggplot(d.exp[d.exp$`endocrine_exposure[months]`>=10,], 
         aes(x=age>=45, y=weight.percent.change, fill=age>=45)) + 
  geom_violin(alpha=0.3, scale="width") + geom_boxplot(width=0.25) +
  scale_fill_manual(values=c(inferno(10)[8],inferno(10)[3]), breaks=c(TRUE,FALSE)) +
  scale_x_discrete(name=NULL, labels=c("age<45",expression("age">="45"))) + 
  # ylab("weight change[%]\n(patients with >10M-treatment)") +
  ylab(bquote(atop("weight change[%]","(patients with">="10M-treatment")))+
  geom_jitter(width=0.25)+
  stat_compare_means() + theme_bw() + ylim(c(-5,23)) + theme(legend.position = "bottom")


## Regression for weight change ~ endocrine lengths
reg1 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$age>=45], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$age>=45]))
reg1=summary(reg1)

reg0 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$age<45], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$age<45]))
reg0=summary(reg0)

gpoint.wtDiff.age <-
  ggplot(d.exp, aes(x=`endocrine_exposure[months]`, y=weight.percent.change)) + 
  geom_point(aes(col=age)) + 
  scale_color_gradientn(colors=inferno(100)) +
  geom_abline(slope=reg0$coefficients[2,"Estimate"],
              intercept=reg0$coefficients[1,"Estimate"], col=inferno(10)[3]) +
  geom_abline(slope=reg1$coefficients[2,"Estimate"],
              intercept=reg1$coefficients[1,"Estimate"], col=inferno(10)[8]) +
  geom_text(x=10, y=-6, col=inferno(10)[3], hjust=0, size=3.5,
            label=paste0("r2=", round(reg0$adj.r.squared, digits=3)," (p=",format(reg0$coefficients["x","Pr(>|t|)"], digits=2),")")) +
  geom_text(x=10, y=-10, col=inferno(10)[8], hjust=0, size=3.5,
            label=paste0("r2=", round(reg1$adj.r.squared, digits=3)," (p=",format(reg1$coefficients["x","Pr(>|t|)"], digits=2),")")) +
  xlab("endocrine treatment length [M]") + 
  ylab("weight change[%]\nbetween 12-24M") +
  theme_bw() + theme(legend.position = "bottom")

gplot.wtDiff.age <- plot_grid(gpoint.wtDiff.age, gbox.wtDiff.age)

gplot.wtDiff.age
ggsave(gplot.wtDiff.age, filename="PATH_TO_DATA/boxplot-ageGroups_wtChange-vs-endocrineLengths.pdf", width=6, height=3, dpi=600)
# 
ggsave(gplot.wtDiff.age, filename="PATH_TO_DATA/boxplot-ageGroups_wtChange-vs-endocrineLengths.png", width=6, height=3, dpi=600)

#=========================================================
## SuppFig2B: Endocrne treatment length vs Baseline weight
#---------------------------------------------------------

gbox.wtDiff.wtbl <-
  ggplot(d.exp[d.exp$`endocrine_exposure[months]`>=10,], 
         aes(x=weight.bl>=80, y=weight.percent.change, fill=weight.bl>=80)) + 
  geom_violin(alpha=0.3, scale="width") + geom_boxplot(width=0.25) +
  scale_fill_manual(values=c(viridis(10)[8], viridis(10)[3]), 
                    breaks=c(TRUE,FALSE), name=expression("weight"[BL]>="80kg")) +
  scale_x_discrete(name=NULL, labels=c(expression("weight"[BL]~"<80kg"),expression("weight"[BL]>="80kg"))) + 
  # ylab("weight change[%]\n(patients with >10M-treatment)") +
  ylab(bquote(atop("weight change[%]","(patients with">="10M-treatment")))+
  geom_jitter(width=0.25)+
  stat_compare_means() + theme_bw() + ylim(c(-5,23)) + theme(legend.position = "bottom")


## Regression for weight change ~ endocrine lengths
reg1 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$weight.bl>=80], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$weight.bl>=80]))
reg1=summary(reg1)

reg0 = lm(formula='y~x', 
          data=data.frame(y=d.exp$weight.percent.change[d.exp$weight.bl<80], 
                          x=d.exp$`endocrine_exposure[months]`[d.exp$weight.bl<80]))
reg0=summary(reg0)

gpoint.wtDiff.wtbl <-
  ggplot(d.exp, aes(x=`endocrine_exposure[months]`, y=weight.percent.change)) + 
  geom_point(aes(col=weight.bl)) + 
  scale_color_gradientn(colors=viridis(100), name=expression("weight"[BL]~"[kg]")) +
  geom_abline(slope=reg0$coefficients[2,"Estimate"],
              intercept=reg0$coefficients[1,"Estimate"], col=viridis(10)[3]) +
  geom_abline(slope=reg1$coefficients[2,"Estimate"],
              intercept=reg1$coefficients[1,"Estimate"], col=viridis(10)[8]) +
  geom_text(x=10, y=-6, col=viridis(10)[3], hjust=0, size=3.5,
            label=paste0("r2=", round(reg0$adj.r.squared, digits=3)," (p=",format(reg0$coefficients["x","Pr(>|t|)"], digits=2),")")) +
  geom_text(x=10, y=-10, col=viridis(10)[8], hjust=0, size=3.5,
            label=paste0("r2=", round(reg1$adj.r.squared, digits=3)," (p=",format(reg1$coefficients["x","Pr(>|t|)"], digits=2),")")) +
  xlab("endocrine treatment length [M]") + 
  ylab("weight change[%]\nbetween 12-24M") +
  theme_bw() + theme(legend.position = "bottom")

gplot.wtDiff.wtbl <- plot_grid(gpoint.wtDiff.wtbl, gbox.wtDiff.wtbl)

gplot.wtDiff.wtbl

ggsave(gplot.wtDiff.wtbl, filename="PATH_TO_DATA/boxplot-blWeightGroups_wtChange-vs-endocrineLengths.pdf", width=6, height=3, dpi=600)
# 
ggsave(gplot.wtDiff.wtbl, filename="PATH_TO_DATA/boxplot-blWeightGroups_wtChange-vs-endocrineLengths.png", width=6, height=3, dpi=600)


#=========================================================
## Fig4B: Fatigue time trajectories
#---------------------------------------------------------

## Time vs fatigue change (24M-outlier trajectories)
df.norm$fatigue.24M = NA
df.norm$fatigue.24M[is.element(df.norm$Record.ID, c(101,104,105,114))] = TRUE
df.norm$fatigue.24M[is.element(df.norm$Record.ID, c(102, 103, 106, 108, 110, 112, 115, 116))] = FALSE

df.norm[df.norm$Record.ID=="109",c("Record.ID","time","fatigue.24M")]
df.norm[df.norm$Record.ID=="111",c("Record.ID","time","fatigue.24M")]
df.norm[df.norm$Record.ID=="117",c("Record.ID","time","fatigue.24M")]
df.norm[df.norm$Record.ID=="118",c("Record.ID","time","fatigue.24M")]


table(df.norm$fatigue.24M)

# average fatigue score changes for each group
fatigue.avg2 = ddply(df.norm[!is.na(df.norm$time),], .(fatigue.24M, time), 
                     function(x) mean(x$Fatigue,na.rm=T))
colnames(fatigue.avg2) =c("fatigue.24M","time","fatigue.avg")

# check statistics:
ddply(df.norm[!is.na(df.norm$Fatigue) & !is.na(df.norm$fatigue.24M) & !is.na(df.norm$time),], .(time), function(x) wilcox.test(x$Fatigue[x$fatigue.24M==T], x$Fatigue[x$fatigue.24M==F])$p.value)


gbox_fatigue <-
  ggplot(df.norm[!is.na(df.norm$Fatigue) & !is.na(df.norm$fatigue.24M) & !is.na(df.norm$time),], 
         aes(x=time, y=Fatigue, fill=fatigue.24M)) +
  geom_hline(yintercept = 0, col="grey", linetype="dashed")+
  geom_boxplot(alpha=0.7, outlier.alpha = 0) +
  geom_jitter(aes(color=fatigue.24M), alpha=1, size=1, position=position_dodge(0.8)) +
  scale_fill_manual(values=c("#CE735A","#D2E5D2"),breaks=c(TRUE,FALSE)) +
  scale_color_manual(values=c("#9C1C06","#58A890"), breaks=c(TRUE,FALSE)) +
  geom_line(aes(x=as.numeric(time) + (as.numeric(fatigue.24M) - 0.5)/2,  
                group=Record.ID, col=fatigue.24M), alpha=0.3) +
  
  geom_line(data=fatigue.avg2[!is.na(fatigue.avg2$fatigue.24M),], 
            aes(x=as.numeric(time) + (as.numeric(fatigue.24M) - 0.5)/2, 
                y=fatigue.avg, group=fatigue.24M, col=fatigue.24M), linewidth=1) +
  
  theme_bw() + xlab(NULL) + ylab(expression(Delta*"Fatigue")) +
  theme(legend.position = "bottom", legend.direction = "horizontal")
gbox_fatigue

ggsave(gbox_fatigue, file="PATH_TO_DATA/boxPlot_fatigueTrajectories.png", height=3.5, width=4, dpi=400)
ggsave(gbox_fatigue, file="PATH_TO_DATA/boxPlot_fatigueTrajectories.pdf", height=3.5, width=4, dpi=400)



