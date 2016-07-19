Load the ALDEx library (needs to have been previously installed)
````
library(ALDEx2)
library(graph)
source("chunk/R/propr-functions.R")
````
We will use the same random table from before (d.r) and make a copy for ALDEx
````
aldex.in<-d.r
# we will keep more OTUs for this exercise
# Remove OTUs <= mean read count
count <- 1
d.1 <- data.frame(d.r[which(apply(d.r, 1, function(x){mean(x)}) > count),], 
    check.names=F)
````

Generate a distribution of clr values. This is by Monte-Carlo sampling from a Dirichlet distribution, which is a good estimate for random sampling of molecules from a large population. 

Then calculate the phi statistic. This is a strength of association measure, and small values mean that the ratios between the OTUs is close to being constant.
````
# this is the main ALDEx function for all downstream analyses
# mc.samples=128 is often sufficient. 
# This is the number of Monte-Carlo samples from the Dirichlet distribution
x <- aldex.clr(d.1, mc.samples=128, verbose=TRUE)

# propr: calculate the phi statistic.
d.sma.df <- propr.aldex.phi(x)
````

The next functions are from igraph. Learning how to manipulate graphical objects is a complete course in itself! This set of functions generates a connectivity graph for the taxa with low phi values. In the HMP oral dataset it is common to find pairs of OTUs from the same genera. It is less common to find clusters of mixed taxon clusters. In practice the taxon cutoff can be very low for transcriptomes and somewhat higher for microbiomes. Somewhere between 0.2 and 0.3 is a good place to start, and you should play with the cutoff a bit.

````
# choose a cutoff.  
phi.cutoff <- 0.25

# get the subset of OTUs that are joined by one or more low phi connections
d.sma.lo.phi <- subset(d.sma.df, phi < phi.cutoff)

# igraph: convert the connections into a graphical object
g <- graph.data.frame(d.sma.lo.phi, directed=FALSE)

# igraph: group by clusters
g.clust <- clusters(g)
# make a table to examine the cluster membership by hand
g.df <- data.frame(Systematic.name=V(g)$name, cluster=g.clust$membership, 
    cluster.size=g.clust$csize[g.clust$membership])

# generate a set of clusters larger than some size # minimum is 2 (obviously)
big <- g.df[which(g.df$cluster.size >= 2),] colnames(big) <- colnames(g.df)

# igraph: rename the cluster members by their genus name
V(g)$name <- gsub("(^[A-Za-z]{3}).+", "\\1", as.vector(taxon[names(V(g)),"genus"]), 
    perl=TRUE)

# igraph:
plot(g, vertex.size=5, vertex.color=rgb(0,0,0,0.2), vertex.frame.color="white")
````
