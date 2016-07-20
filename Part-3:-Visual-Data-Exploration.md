We will show how to use the clr values, and the ALDEx output to generate bar plots and cluster diagrams, and strip charts for visual display and additional data exploration. 

````
all.plot <- data.frame(x.all, tax.df[rownames(x.all), "class"])
colnames(all.plot)[ncol(all.plot)] <- "taxa.level"
all.plot <- droplevels(all.plot)

no.sig <- all.plot$wi.eBH > 0.01
sig.pos <- all.plot$wi.eBH < 0.01 & all.plot$effect > 0
sig.neg <- all.plot$wi.eBH < 0.01 & all.plot$effect < 0

groups <- unique(all.plot$taxa.level)
ylim<-c(length(groups) - (length(groups)+0.5), length(groups) + 0.5)

xlim = c(min(-1 * max(abs(all.plot$effect))), max(all.plot$effect))

# basically can call the different significant groups within strip chart
par(mar=c(5,15,5,1), las=1, cex=0.5)
stripchart(effect ~ taxa.level, data=all.plot[no.sig,], col=rgb(0,0,0,0.3),method="jitter", pch=19, xlim=xlim, xlab="effect", maiin="class")
stripchart(effect ~ taxa.level, data=all.plot[sig.pos,], col=rgb(0,0,1,0.3),method="jitter", pch=19, xlim=xlim, xlab="effect", add=T)
stripchart(effect ~ taxa.level, data=all.plot[sig.neg,], col=rgb(1,0,0,0.3),method="jitter", pch=19, xlim=xlim, xlab="effect", add=T)
````

