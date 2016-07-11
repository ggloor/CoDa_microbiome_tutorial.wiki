Load the ALDEx library (needs to have been previously installed)
````
library(ALDEx2)
````
We will use the same table from before (d) and make a copy for ALDEx
````
aldex.in<-d
````
Make a vector of conditions. This must be in the same order and the same number as the columns (samples) of the input table (aldex.in)
````
conds<-c(rep("td", length(grep("td", colnames(d.1)))), rep("bm", length(grep("bm", colnames(d.1)))))

td<-rep("td", length(grep("td", colnames(d.1))))
bm<-rep("bm", length(grep("bm", colnames(d.1))))

conds<-c(td,bm)

#shortform
#conds<-c(rep("td", length(grep("td", colnames(d.1)))), rep("bm", length(grep("bm", colnames(d.1)))))
````

Get the clr values. This is using a Dirichlet estimate for zeros, rather than a constant point estimate we used in the biplots (czm function)
````
# this is the main ALDEx function for all downstream analyses
# mc.samples=128 is often sufficient. This is the number of Monte-Carlo samples from the Dirichlet distribution
x <- aldex.clr(d.1, mc.samples=128, verbose=TRUE)
````
Perform t-test between conditions
````
# both Welches and Wilcoxon t-test, plus a Benjamini-Hochberg multiple test correction
x.tt <- aldex.ttest(x, conds, paired.test=FALSE)
x.effect <- aldex.effect(x, conds, include.sample.summary=FALSE, verbose=TRUE)
````
Estimate effect size and the within and between condition values
````
#include indiv. samples or not with include.sample.summary
x.effect <- aldex.effect(x, conds, include.sample.summary=TRUE, verbose=TRUE)

# Combine the results in one table
x.all <- data.frame(x.tt, x.effect)
````
Write a .txt table with your results
````
write.table(x.all, file="aldex_output.txt", sep="\t", quote=F, col.names=NA)
````

MA and MV (Effect) Plots
````
pdf("MA.pdf")
aldex.plot(x.all, type="MA", test="welch")
dev.off()

pdf("MW.pdf")
aldex.plot(x.all, type="MW", test="welch")
dev.off()
````
Find significant OTUs by p-value, and effect size cutoff
````
psig <- which(x.all$we.eBH < 0.05 & abs(x.all$effect) > 1)
# or
subset(x.all, x.all$we.eBH < 0.05 & abs(x.all$effect) > 1)
````