Phi is statistic to measure the strength of association between OTUs or genes. It tests the proportionality of features, such that those where the ratio is nearly constant have a high association: this corresponds to a low phi value. It is closely related to other measures of correlation but enforces the notion that correlations must go through the origin to be real. See the introductory notes for the course [here](https://github.com/ggloor/CoDa_microbiome_tutorial/blob/master/multi_comp.pdf).

#### Reference
Lovell D, Pawlowsky-Glahn V, Egozcue JJ, Marguerat S, Bahler J. Proportionality: A Valid Alternative to Correlation for Relative Data 2015 PLoS Computational Biology (http://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004075)

````r
# Load the libraries
library(ALDEx2)
library(igraph)

# Import the Phi function
source("chunk/R/propr-functions.R")

# List of colours for plotting
colours <- c("indianred1", "steelblue3",  "skyblue1", "mediumorchid","royalblue4", "olivedrab3",
   "pink", "#FFED6F", "mediumorchid3", "ivory2", "tan1", "aquamarine3", "#C0C0C0",
    "mediumvioletred", "#999933", "#666699", "#CC9933", "#006666", "#3399FF",
   "#993300", "#CCCC99", "#666666", "#FFCC66", "#6699CC", "#663366", "#9999CC", "#CCCCCC",
   "#669999", "#CCCC66", "#CC6600", "#9999FF", "#0066CC", "#99CCCC", "#999999", "#FFCC00",
   "#009999", "#FF9900", "#999966", "#66CCCC", "#339966", "#CCCC33", "#EDEDED"
)

````
We will use the same random table from before (`d.r`)
````r
# Keep only those OTUs with a mean count of less than 1 for this exercise (this is the same cutoff we used for ALDEx)
# Remove OTUs <= mean read count
count <- 1
d.1 <- data.frame(d.r[which(apply(d.r, 1, function(x){mean(x)}) > count),], 
    check.names=F)
````

#### Generate a distribution of clr values
This is by Monte-Carlo sampling from a Dirichlet distribution, and is a good estimate for random sampling of molecules from a large population into a set with a set number of molecules. 

````r
# this is the main ALDEx function for all downstream analyses
# mc.samples=128 is often sufficient. 
# This is the number of Monte-Carlo samples from the Dirichlet distribution
x <- aldex.clr(d.1, mc.samples=128, verbose=TRUE)
````
#### Then calculate the phi statistic
This is a strength of association measure, and small values mean that the ratios between the OTUs are close to a constant in all samples.
````r
# propr: calculate the phi statistic.
d.sma.df <- propr.aldex.phi(x)
````

The next functions are from `igraph`. Learning how to manipulate graphical objects is a complete course in itself! This set of functions generates a connectivity graph for the taxa with low phi values. In the HMP oral dataset it is common to find pairs of OTUs from the same genera, likely indicating suboptimal OTU clustering. It is less common to find clusters of mixed taxon clusters. In practice the taxon cutoff can be very low for transcriptomes (functional units) and somewhat higher for microbiomes (16S OTUs). Somewhere between 0.2 and 0.3 is a good place to start, and you should play with the cutoff a bit.

Try looking at `summary(d.sma.df$phi)` or `quantile(d.sma.df$phi, probs=c(0.01, 1))` to see the distribution of your Phi values

````r
# choose a cutoff.  
phi.cutoff <- 0.25

# get the subset of OTUs that are joined by one or more low phi connections
d.sma.lo.phi <- subset(d.sma.df, phi < phi.cutoff)

# igraph: convert the connections into a graphical object
g <- graph.data.frame(d.sma.lo.phi, directed=FALSE)

# igraph: find the clusters
g.clust <- clusters(g)

# make a table to examine the cluster membership by hand
g.df <- data.frame(Systematic.name=V(g)$name, cluster=g.clust$membership, 
    cluster.size=g.clust$csize[g.clust$membership])

# generate a set of clusters larger than some size # minimum is 2 (obviously)
big <- g.df[which(g.df$cluster.size >= 2),] 
colnames(big) <- colnames(g.df)

# igraph: rename the cluster members by their genus name
# gsub(pattern, replacement, strings, perl-syntax)
V(g)$name <- gsub("(^[A-Za-z]{3}).+", "\\1", as.vector(taxon[names(V(g)),"genus"]), 
    perl=TRUE)

# igraph:
# vertex.size controls point and text color
# vertex.color controls point color
# vertex.frame controls point outline color
plot(g, vertex.size=5, vertex.color=rgb(0,0,0,0.2), vertex.frame.color="white")
````

Now we will add these associated taxa networks to a biplot made from this dataset. We must regenerate the clr object from data that has had 0 values replaced. 

````r
# this is exactly the same procedure as for the biplot example, 
# just a larger table
library(zCompositions)

d.czm <- cmultRepl(t(d.1),  label=0, method="CZM")
d.clr <- t(apply(d.czm, 1, function(x){log(x) - mean(log(x))}))
d.pcx <- prcomp(d.clr)
d.mvar <- sum(d.pcx$sdev^2)
PC1 <- paste("PC1: ", round(sum(d.pcx$sdev[1]^2)/d.mvar, 3))
PC2 <- paste("PC2: ", round(sum(d.pcx$sdev[2]^2)/d.mvar, 3))

col.g=c("black",rgb(0,0,0,0))
size.g=c(0.5, 0.01) #Relative scale, 1 is 100%

biplot(d.pcx, cex=size.g, col=col.g, var.axes=F,
    xlab=paste("PC1: ", round(sum(d.pcx$sdev[1]^2)/d.mvar, 3)),
    ylab=paste("PC2: ", round(sum(d.pcx$sdev[2]^2)/d.mvar, 3)),
    scale=0, xlabs=samples
)

# get the names of the clusters in big
lev <- factor(big$cluster)

# step through each cluster and plot the genus name
# at the point in the biplot that the OTU would have been plotted
# OTU positions are in pcx$rotation
for(i in as.numeric(levels(lev))){ nms <- rownames(big)[big$cluster==i]
text(d.pcx$rotation[nms,][,1], d.pcx$rotation[nms,][,2],
labels = gsub("(^[A-Za-z]{3}).+", "\\1", taxon[rownames(big)[big$cluster==i],"genus"], 
    perl=TRUE),col=colours[i], cex=1)
}
abline(h=0, lty=2, col=rgb(0,0,0,0.1))
abline(v=0, lty=2, col=rgb(0,0,0,0.1))
````

***
* **Q:** _What cutoff did you choose and why?_
* **Q:** _All the associations from Phi are positive. Do you know why there are no negative associations?_