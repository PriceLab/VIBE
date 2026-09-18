rm(list=ls())
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(plyr)
library(cowplot)

#========================================================
## Fig4C: Volcano plot of fatigue omics signature
#--------------------------------------------------------
# Load results of multomics association analyses (GEE)

r = read.delim("PATH_TO_DATA/geeTable-corstr-independence_fatigue-vs-3omics_postChemo.tsv")

r$fdr.0.05 = (r$fdr<0.05)

gvol <- ggplot(r, aes(x=Estimate, y=-log10(fdr), col=fdr.0.05)) + 
  geom_point(alpha=0.3) +
  scale_color_manual(values=c("red","black"), breaks=c(TRUE,FALSE),
                     name="FDR<0.05") + 
  geom_vline(xintercept = 0, col="grey30", linetype="dashed") + 
  geom_hline(yintercept = 1, col="red", linetype="dashed") +
  geom_text_repel(data=r[r$fdr.0.05==TRUE,], 
                  aes(x=Estimate, y=-log10(fdr), 
                      label=paste0(analyte,"\n(logOR=",round(Estimate,digits=1),")")), show.legend = FALSE) + 
  xlab("log(OddRatio)") + ylab("-log10(FDR)") + xlim(c(-30,30)) + 
  theme_bw() + theme(legend.position="bottom",
                     legend.direction = "horizontal")

gvol
# ggsave(gvol, file="PATH_TO_DATA/volcanoPlot_fatigueSig.png", height=3.5, width=3, dpi=400)
# ggsave(gvol, file="PATH_TO_DATA/volcanoPlot_fatigueSig.pdf", height=3.5, width=3, dpi=400)


#========================================================
## Fig4D-4E: INHBB and RAB37 trajectories over time
#--------------------------------------------------------
# Load proteomics data

d.prot = read.delim("PATH_TO_DATA/VIBE-proteomics_HN-2024-07-30.tsv")
# dim(d.prot)
# [1]   88 2943
d.prot = d.prot[,colSums(!is.na(d.prot))>0]
prot.meta = read.delim("PATH_TO_DATA/VIBE-proteomics-annotation_HN-2024-07-30.tsv")

colnames(d.prot)= paste0("PROT_",prot.meta$Assay[match(colnames(d.prot), prot.meta$OlinkID)])


d.prot = d.prot[!grepl("Control|MS", rownames(d.prot)),]
d.prot = cbind(id=gsub("VIBE|-.*","",rownames(d.prot)), 
               time=gsub("VIBE[0-9]+-|-Plasma.*","",rownames(d.prot)), 
               d.prot)
table(d.prot$time)
d.prot$time = factor(d.prot$time, levels=c("BL","MID","END","3M","6M","12M","18M","24M"))
levels(d.prot$time)=c("Baseline","midChemo","endChemo","endChemo",NA,"postChemo","postChemo","postChemo")

d.prot = d.prot[order(d.prot$id, d.prot$time),]

#-----------------------------------------------------
### Fig4D (INHBB)
prot.k = "PROT_INHBB"
df = data.frame(time=d.prot$time, 
                fatigue.group=d.prot$fatigue.group, 
                prot=d.prot[,prot.k])
df = df[!is.na(df$time) & !is.na(df$fatigue.group),]

# Mean INHBB levels
df.avg = ddply(df, .(time, fatigue.group), function(x) mean(x$prot))
colnames(df.avg) = c("time","fatigue.group","mean")


# Check statistics:
ddply(df, .(time), function(x) wilcox.test(x$prot[x$fatigue.group==TRUE],
                                           x$prot[x$fatigue.group==FALSE])$p.value)

n_df = ddply(df,.(time), function(x) table(x$fatigue.group)) # sample size at each time point

# Box plot
gbox1 <- ggplot(df, aes(x=time, y=prot, fill=fatigue.group, col=fatigue.group)) + 
  geom_boxplot(alpha=0.5, outliers=FALSE) + 
  geom_jitter(position = position_jitterdodge(jitter.width=0.4),size=1) + 
  geom_line(data=df.avg, linewidth=1,
            aes(x=as.numeric(time)+0.4*(as.numeric(fatigue.group)-0.5), 
                y= mean, col=fatigue.group, group=fatigue.group)) +
  scale_fill_manual(values=c("#CE735A","#D2E5D2"),breaks=c(TRUE,FALSE)) +
  scale_color_manual(values=c("#9C1C06","#58A890"), breaks=c(TRUE,FALSE)) +
  scale_x_discrete(labels=paste0(n_df$time,  "\n(", n_df$`TRUE`,"/", n_df$`FALSE`,")"), breaks=n_df$time) + 
  scale_y_continuous(limits=c(-1.6, 1.5)) + 
  xlab(NULL) + ylab(gsub("PROT_","",prot.k))  + theme_bw()+
  theme(legend.position = "none")

### Fig4E (RAB37)
prot.k = "PROT_RAB37"
df = data.frame(time=d.prot$time, 
                fatigue.group=d.prot$fatigue.group, 
                prot=d.prot[,prot.k])
df = df[!is.na(df$time) & !is.na(df$fatigue.group),]

# Average RAB37 levels over time
df.avg = ddply(df, .(time, fatigue.group), function(x) mean(x$prot))
colnames(df.avg) = c("time","fatigue.group","mean")

# Check statistic:
ddply(df, .(time), function(x) wilcox.test(x$prot[x$fatigue.group==TRUE],
                                           x$prot[x$fatigue.group==FALSE])$p.value)

n_df = ddply(df,.(time), function(x) table(x$fatigue.group)) # sample size

# box plot
gbox2 <-
  ggplot(df, aes(x=time, y=prot, fill=fatigue.group, col=fatigue.group)) + 
  geom_boxplot(alpha=0.5, outliers=FALSE) + 
  geom_jitter(position = position_jitterdodge(jitter.width=0.4), size=1) + 
  
  geom_line(data=df.avg, linewidth=1,
            aes(x=as.numeric(time)+0.4*(as.numeric(fatigue.group)-0.5), 
                y= mean, col=fatigue.group, group=fatigue.group)) +
  scale_fill_manual(values=c("#CE735A","#D2E5D2"),breaks=c(TRUE,FALSE)) +
  scale_color_manual(values=c("#9C1C06","#58A890"), breaks=c(TRUE,FALSE)) +
  scale_x_discrete(labels=paste0(n_df$time,  "\n(", n_df$`TRUE`,"/", n_df$`FALSE`,")"), breaks=n_df$time) + 
  scale_y_continuous(limits=c(-5, 6)) + 
  xlab(NULL) + ylab(gsub("PROT_","",prot.k)) + theme_bw()+
  theme(legend.position = "none")

gbox_tot = plot_grid(gbox1, gbox2, ncol=1)
gbox_tot

ggsave(gbox_tot, file="PATH_TO_DATA/boxPlot_fatigueMarkerTrajectories-INHBB-RAB37.png", height=5, width=4, dpi=400)
ggsave(gbox_tot, file="PATH_TO_DATA/boxPlot_fatigueMarkerTrajectories-INHBB-RAB37.pdf", height=5, width=4, dpi=400)
