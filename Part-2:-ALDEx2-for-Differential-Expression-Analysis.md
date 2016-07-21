ALDEx is a tool developed for differential expression analysis using principles of CoDa.....

#### References
* [ALDEx2 Bioconductor page](https://bioconductor.org/packages/release/bioc/html/ALDEx2.html)
* Fernandes, Andrew D., et al. "Unifying the analysis of high-throughput sequencing datasets: characterizing RNA-seq, 16S rRNA gene sequencing and selective growth experiments by compositional data analysis." Microbiome 2.1 (2014): 1. (https://microbiomejournal.biomedcentral.com/articles/10.1186/2049-2618-2-15)
* Fernandes, Andrew D., et al. "ANOVA-like differential expression (ALDEx) analysis for mixed population RNA-Seq." PLoS One 8.7 (2013): e67019. (http://journals.plos.org/plosone/article?id=10.1371/journal.pone.0067019)

***

Load the ALDEx library (needs to have been previously installed)  
`library(ALDEx2)`

We will use the same subsampled table from before (`d.r`), but use a more lenient cutoff for our OTUs
````r
# We will keep more OTUs for this exercise by using a lower cutoff
# Remove OTUs <= mean read count
count <- 1
aldex.in <- data.frame(d.r[which(apply(d.r, 1, function(x){mean(x)}) > count),], 
    check.names=F)

````
Make a vector of conditions. This must be in the same order and the same number as the columns (samples) of the input table (aldex.in)
````r
# Make a list of the number of ak samples and the number of op samples
# NOTE: This only works if all your samples are ordered with one group 
# first and the other group following
# If your table is not set up this way, you will have to order the columns

ak<-rep("ak", length(grep("ak", colnames(aldex.in))))
op<-rep("op", length(grep("op", colnames(aldex.in))))

#Combine into one vector
conds<-c(ak,op)

## CHECK this vector in your console by typing: conds
#    This should match the order and number of columns you have: colnames(aldex.in)

# Shortform way to do this:
#conds<-c(rep("ak", length(grep("ak", colnames(aldex.in)))), rep("op", length(grep("op", colnames(aldex.in)))))
````

Generate a distribution of clr values. This is by Monte-Carlo sampling from a Dirichlet distribution, which is a good estimate for random sampling of molecules from a large population. This estimate gives us a range of clr values for all OTUs, including those with a count of 0. Bayesian language, we are using the actual data as a prior to calculate a posterior distribution of the data. This approach, is usually more accurate than using the point estimates we used in the biplots (CZM estimation)
````r
# This is the main ALDEx function for all downstream analyses
# This is the number of Monte-Carlo samples from the Dirichlet distribution
# mc.samples=128 is often sufficient. 
x <- aldex.clr(aldex.in, mc.samples=128, verbose=TRUE)
````
Perform t-test between conditions (ak vs op)
````r
# Both Welches and Wilcoxon rank-sum t-test, plus a Benjamini-Hochberg multiple test correction
x.tt <- aldex.ttest(x, conds, paired.test=FALSE)
````

Estimate effect size and the within and between condition values
````r
# Calculate effect size (standardized mean difference)
x.effect <- aldex.effect(x, conds, include.sample.summary=FALSE, verbose=TRUE)
````
Combine the results in one table
````r
x.all <- data.frame(x.tt, x.effect)
````
Write a .txt table with your results
````r
write.table(x.all, file="aldex_output.txt", sep="\t", quote=F, col.names=NA)
````

MA and MW (Effect) Plots
````r
pdf("MA.pdf")
aldex.plot(x.all, type="MA", test="welch")
dev.off()

pdf("MW.pdf")
aldex.plot(x.all, type="MW", test="welch")
dev.off()
````
Find significant OTUs by p-value, and effect size cutoff
Welches t-test and Wilcoxon rank-sum non-parametric test are both supported
````r
# Get the OTUs with a Benjamini-Hochberg corrected p-value less than 0.05, 
# AND an effect size greater than 1
# OTUs with a higher relative abundance in op will have positive effect 
# values, OTUs higher in ak will have negative effect values
# we can use Wilcoxon test results: wi.eBH, or raw p values (wi.ep, we.ep)
# from either test
sig.ak <- rownames(x.all)[which(x.all$we.eBH < 0.05 & x.all$effect < -1)]
sig.op <- rownames(x.all)[which(x.all$we.eBH < 0.05 & x.all$effect > 1)]

# What are the taxa that are significantly different?
# Using the OTU names, we can get the taxonomy from our taxon table
taxon[sig.ak,]

# We can also look at the ALDEx output for the significant OTUs
x.all[sig.ak,]

````

- **Q:** _What is the Effect Size in ALDEx? What does it mean?_

Advanced questions:  
- **Q:** _Why/when would you use a Wilcoxon rank-sum t-test vs a Welches t-test?_
- **Q:** _What happens to zeros?_
- **Q:** _What are the relative abundance values (e.g. rab.all, rab.win.ak, rab.win.op) relative to?_