rm(list=ls())
library(ggplot2)
map= read.delim("PATH_TO_DATA/map_62samples.txt") # a table mapping microbiome sample IDs to patient IDs and time point

pred = read.delim("PATH_TO_DATA/091726_SCFA_predictions.csv", sep=",") # Butyrate prediction results
pred$SCFA = rowSums(pred[,-c(1:2)]) 
pred = cbind(map[match(pred$sample_id, map$sample_ID),-1], pred)

pred$patient_ID = gsub("VIBE","",pred$patient_ID)


pred$fatigue.group = NA
pred$fatigue.group[is.element(pred$patient_ID, c(101,104,105,114))]=TRUE
pred$fatigue.group[is.element(pred$patient_ID, c(102,103,106,108,110,112,115,116))]=FALSE

pred$time = factor(pred$time, levels=c("BL","END","12M","24M"))

#---------------------------------------------------
# Butyrate flux difference
x.diff = lapply(levels(pred$time), function(k){
  x = pred[pred$time==k,]
  x0= x$Butyrate[x$fatigue.group==FALSE]
  x0 = x0[!is.na(x0)]
  
  x1= x$Butyrate[x$fatigue.group==TRUE]
  x1 = x1[!is.na(x1)]
  
  tmp = expand.grid(x0=x0, x1=x1)
  r = tmp$x1 - tmp$x0
  return(r)
})
  
x.diff = data.frame(time=rep(levels(pred$time), sapply(x.diff,length)), 
                    diff=unlist(x.diff))
x.diff$time = factor(x.diff$time, levels=c("BL","END","12M","24M"))

# Statistics: N, mean, t-score, p-value by t-test, p-value by signed-rank test
x.stat = sapply(levels(x.diff$time), function(k){
  m = mean(x.diff$diff[x.diff$time==k])
  tval = t.test(x.diff$diff[x.diff$time==k])$statistic
  p1 = t.test(x.diff$diff[x.diff$time==k])$p.value
  p2 = wilcox.test(x.diff$diff[x.diff$time==k])$p.value
  return(c(n=sum(x.diff$time==k), mean=m, tval=tval, pval.ttest=p1, pval.wilcox=p2))
})
x.stat = data.frame(time=colnames(x.stat),t(x.stat))
x.stat$fdr.wilcox = p.adjust(x.stat$pval.wilcox, method="fdr")

# Generate boxplot of the flux difference results:
gbox <- 
  ggplot(x.diff) + 
  geom_violin(aes(x=time, y=diff)) + 
  geom_boxplot(aes(x=time, y=diff), width=0.15, outliers=FALSE, col="blue4") +
  geom_jitter(aes(x=time, y=diff), width=0.2, alpha=0.5, size=0.5) +
  geom_hline(yintercept = 0, col="red") + 
  
  geom_text(data=x.stat, aes(x=time, y=17, label = paste0("mean=", format(mean, digits=2)))) + 
  geom_text(data=x.stat, aes(x=time, y=15, label = paste0("p=", format(fdr.wilcox, digits=2)))) + 
  scale_x_discrete(labels=paste0(c("BL","EndChemo","12M Post","24M Post"),"\n(",x.stat["n",],")")) +
  scale_y_continuous(breaks=seq(-5,10,by=5)) +
  xlab(NULL) + ylab("delta_butyrate") +
  theme_bw()
gbox



ggsave(gbox, filename="PATH_TO_DATA/boxPlot_deltaButyrate_fatigue-vs-nonFatigue.pdf", width=4.0, height=3, dpi=600)
ggsave(gbox, filename="PATH_TO_DATA/boxPlot_deltaButyrate_fatigue-vs-nonFatigue.png", width=4.0, height=3, dpi=600)
