
We will show how to use the clr values, and the ALDEx output to generate bar plots and cluster diagrams, and strip charts for visual display and additional data exploration. 

###Part 1: generating strip charts showing difference by taxonomic level

First copy and paste this function into you console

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

-What can we observe about membership in each sample type?

-How can grouping up be misleading?

````r
aldex.stripchart(aldex.out=x.all, group.label="genus", x.axis="diff.btw", cex=0.8, cutoff=0.1)
aldex.stripchart(aldex.out=x.all, group.label="genus", x.axis="effect", cex=0.8, cutoff=0.1)
aldex.stripchart(aldex.out=x.all, group.label="phylum", x.axis="diff.btw", cex=0.8, cutoff=0.1)

# you can save any plot by doing
pdf("my_plot.pdf")
aldex.stripchart
dev.off()
````

###Part 2: an example barograph at the genus level

````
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