
We will show how to use the clr values, and the ALDEx output to generate bar plots and cluster diagrams, strip charts for visual display and additional data exploration, and additional code as we find things that are useful. 


***
#### Table of Contents
* [Stripchart](#part-1-generating-strip-charts-showing-difference-by-taxonomic-level)
* [Barplot](#part-2-an-example-bargraph-at-the-genus-level)
* [Principal Co-ordinates Plot (PCoA)](#part-3-principal-co-ordinates-plots-similar-to-those-found-in)
***


Part 1: generating strip charts showing difference by taxonomic level
-----

First copy and paste this function into your console

````r
# a function to plot strip charts at various taxonomic levels, cutoffs and x axes
aldex.stripchart <- function(
    aldex.out=x.all, group.label="genus", 
    x.axis="diff.btw", cex=0.8, cutoff=0.1)
  {
  # aldex.out holds the new data frame
  # group.label is the column name from the taxon file
  # x.axis should be either diff.btw (difference) or effect
  # cex controls plot size
  # cutoff is the BH corrected wilcoxon rank test statistic
  # copy the aldex output data frame
  aldex.out <- data.frame(aldex.out, taxon[rownames(x.all), group.label])
  colnames(aldex.out)[ncol(aldex.out)] <- group.label
  # some R housekeeping
  aldex.out <- droplevels(aldex.out)

  # get a vector of significant and non-significant rows
  cutoff <- 0.1 # change this to whatever you want
  non.sig <- aldex.out$wi.eBH >= cutoff
  sig.pos <- aldex.out$wi.eBH < cutoff & aldex.out$effect > 0
  sig.neg <- aldex.out$wi.eBH < cutoff & aldex.out$effect < 0

  # make a list of unique taxa in the dataset
  # there may be empty groups, ignore these for now
  groups <- unique(aldex.out$group.label)

  # generate a y axis plotting limit a bit larger than needed
  ylim<-c(length(groups) - (length(groups)+0.5), length(groups) + 0.5)
 
  x.axis <- x.axis # we find the effect or diff.btw columns to be most useful
  xlim = c(min(-1 * max(abs(aldex.out[,x.axis]))), max(aldex.out[,x.axis]))

  # basically can call the different significant groups within strip chart
  par(mar=c(5,15,5,1), las=1, cex=cex)
  stripchart(aldex.out[non.sig,x.axis] ~ aldex.out[non.sig,group.label],
    col=rgb(0,0,0,0.3), method="jitter", pch=19, xlim=xlim, xlab=x.axis,
    main=group.label)
  stripchart(aldex.out[sig.pos,x.axis] ~ aldex.out[sig.pos,group.label], 
    col=rgb(0,0,1,0.5),method="jitter", pch=19, add=T)
  stripchart(aldex.out[sig.neg,x.axis] ~ aldex.out[sig.neg,group.label], 
    col=rgb(1,0,0,0.5),method="jitter", pch=19, add=T)

  abline(v=0, lty=2, col=rgb(0,0,0,0.2),lwd=2)
}
````

Now we can do a couple of exploratory plots. You can play with the variables a bit. 

* **Q:** _What can we observe about membership in each sample type?_
* **Q:** _How can grouping up be misleading?_

````r
aldex.stripchart(aldex.out=x.all, group.label="genus", x.axis="diff.btw", cex=0.8, cutoff=0.1)
aldex.stripchart(aldex.out=x.all, group.label="genus", x.axis="effect", cex=0.8, cutoff=0.1)
aldex.stripchart(aldex.out=x.all, group.label="phylum", x.axis="diff.btw", cex=0.8, cutoff=0.1)

# you can save any plot by doing
pdf("my_plot.pdf")
aldex.stripchart
dev.off()
````

Part 2: an example bargraph at the genus level
----
````r
# get a vector of genus names in the same order as in the dataset

tax <- taxon[rownames(d.1), "genus"]

# sum counts by name
d1.agg <- aggregate(d.1, by=list(tax), FUN=sum)
tax.agg <- d1.agg$Group.1
d1.agg$Group.1 <- NULL

# convert to  abundances
d1.prop <- apply(d1.agg, 2, function(x){x/sum(x)})

# filter so that organisms must be at least x proportionally abundant in any sample
# you can use any abundance, by default the pipeline uses an abundance of 0.001 in any sample, but this 
# usually results in more OTUs than can be reasonably plotted.
# the choice of cutoff is arbitrary and depends on your hypothesis. If you believe that 
# abundant organisms are the major difference, then increase your values, if you believe that rare 
# organisms are important, decrease your cutoffs. 0.01 is a happy medium usually
abund <- 0.01
d1.abund <- d1.agg[apply(d1.prop, 1, max) > abund,]
tax.abund.u <- tax.agg[apply(d1.prop, 1, max) > abund]

# add a prior expectation for 0 count reads, all OTUs have at least one column with > 0 reads
# so our prior expectation is that the value of 0 represents a sampling depth problem and not
# in practice it does not make much difference if we use an additive pseudo-count as here
# or an actual prior (add 0.5 to all), or if we use the count zero multiplicative approach
# of zCompositions. We will use zCompositions as usual
d1.abund <- t(cmultRepl(t(d1.abund), label=0, method="CZM"))


# get proportions of the filtered data for plotting below
# in log-ratio speak, you are re-closing your dataset
d1.P.u <- apply(d1.abund, 2, function(x){x/sum(x)})

# order by OTU abundances
new.order <- rownames(d1.P.u)[ order( apply(d1.P.u, 1, sum), decreasing=T)]
tax.abund <- tax.abund.u[ order( apply(d1.P.u, 1, sum), decreasing=T)]
d1.P <- d1.P.u[new.order,]

# apply the centered log ratio function as per Aitchison
# this moves values from a constrained set, to an open set of numbers
# distances between values are represented as differences in the ratio between the value
# and the geometric mean value, so a differenc of 1 is a 2 fold change
#### important #### distances between ratios are linear, so we can use euclidian distances
# using euclidian distance and average linkage distance

d1.clr <- apply(d1.P, 2, function(x){log2(x) - mean(log2(x))})
dist.d1.clr <- dist(t(d1.clr), method="euclidian")
clust.d1 <- hclust(dist.d1.clr, method="average")

# standard colour scheme (Jean Macklaim)
colours <- c("steelblue3", "skyblue1", "indianred1", "mediumpurple1", "olivedrab3", "pink", "#FFED6F", "mediumorchid3", "ivory2", "tan1", "aquamarine3", "#C0C0C0", "royalblue4", "mediumvioletred", "#999933", "#666699", "#CC9933", "#006666", "#3399FF", "#993300", "#CCCC99", "#666666", "#FFCC66", "#6699CC", "#663366", "#9999CC", "#CCCCCC", "#669999", "#CCCC66", "#CC6600", "#9999FF", "#0066CC", "#99CCCC", "#999999", "#FFCC00", "#009999", "#FF9900", "#999966", "#66CCCC", "#339966", "#CCCC33", "#EDEDED")

# setup a new plot
# location parameters are (x1,x2,y1,y2)
# these can overlap
par(fig=c(0,1,0,1), new=TRUE)

# plot the dendrogram in the top left two thirds  
par(fig=c(0,0.7,0.3,1), new=TRUE)

plot(clust.d1, main=NULL, cex=0.8, xlab="")

# plot the bargraph in the bottom left half
par(fig=c(0,0.7,0,0.55), new=TRUE)
barplot(d1.P[,clust.d1$order], space=0, col=colours, las=2, axisnames=F)

# plot the legend in the right one-third
par(fig=c(0.6,1,0,1), new=TRUE)

legend(x="center", legend=tax.abund, col=colours, lwd=5, cex=0.8, border=NULL)
````

Part 3: Principal co-ordinates plots
----
This is similar to the famous Enterotypes paper: Arumugam, M., Raes, J., et al. (2011) Enterotypes of the human gut microbiome, Nature, doi://10.1038/nature09944. The main difference is that we are using the Aitchison distance (Euclidian distance of the clr values) rather than a Jensen-Shannon distance.

````r
# from enterotypes tutorial
# http://enterotype.embl.de/enterotypes.html

library(cluster)
library(clusterSim)
library(ade4)
                  
# determine the optimal number of clusters for the dataset using the mediod
# as a midpoint

nclusters= (0)

# cluster of 1 returns NaN
for (k in 2:11) { 
    # find mediod clusters and return a vector of clusters
    data.cluster_temp <- as.vector(pam(dist.d1.clr, k)$cluster)
    # determine the fit to the cluster
    nclusters[k] <- index.G1(t(d1.clr),data.cluster_temp,  d = dist.d1.clr,
    centrotypes = "medoids")
}

# plot the results. Higher is better and suggests 2 groups
plot(nclusters, type="h", xlab="k clusters", ylab="CH index")

# make a vector of the optimal cluster with k=2	
data.cluster <- as.vector(pam(dist.d1.clr, k)$cluster)

# pcoa analysis using the Aitchison distance calculated for the 
# dendrogram
# this is an ade4 function
obs.pcoa=dudi.pco(dist.d1.clr, scannf=F, nf=3)
# plot the pico
s.class(obs.pcoa$li, fac=as.factor(data.cluster), grid=F, col=seq(1:k)) 

# add text labels 
text(obs.pcoa$li,labels=colnames(d1.clr),cex=0.8)

````