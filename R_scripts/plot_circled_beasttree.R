setwd("~/Desktop/working") 

library(ape) 
library(ggplot2)
library(ape) 
library(ggtree)
library(phytools)
library(treeio)
library(strap)
library(tidytree)
library(ggfun)
library(grid)
library(tidytree)
library(stringr)
library(phylobase)
library(phytools)
library(plotrix)

source("utilities.R")

mytree <- treeio::read.beast("all_plastid_genes_mcc_beast_rooted.nexus")
revised_tree <- mytree@phylo 
revised_tree$tip.label <- gsub(">", " (", revised_tree$tip.label)
revised_tree$tip.label <- gsub("<", ")", revised_tree$tip.label)
revised_tree$tip.label <- gsub("_", " ", revised_tree$tip.label) 
revised_tree$tip.label <- sub("^Puya$", "Puya sp.", revised_tree$tip.label)  
revised_tree$tip.label <- sub("Aechmea nudicaulis  \\(SRR13700328\\)", 
                              "Aechmea nudicaulis", 
                              revised_tree$tip.label)  
revised_tree$tip.label <- sub("^Aechmea$", "Aechmea sp.", revised_tree$tip.label) 
mytree@phylo <- revised_tree 

# There is a species called Puya 

subfamily_data <- read.csv("genus_to_subfamily.csv")
tip_metadata <- assign_genus_subfamily(
  tree = mytree@phylo,
  genus_to_subfamily = subfamily_data) 

subfamily_colors <- c(
  Bromelioideae     = "#D55E00",  
  Tillandsioideae   = "#0072B2",  
  Pitcairnioideae   = "#009E73", 
  Puyoideae         = "#CC79A7", 
  Navioideae        =  "tomato",  
  Hechtioideae      = "yellowgreen",  
  Lindmanioideae    = "plum",  
  Brocchinioideae   = "#56B4E9", 
  Typhaceae         = "#000000"   
)
tip_color_vec <- subfamily_colors[tip_metadata$subfamily]
any(is.na(tip_color_vec))

# Rotate a node so that Puya and Pitcairnia stay with each other 
node <- getMRCA(mytree@phylo, c("Dyckia sp.", "Puya mirabilis"))
mytree@phylo <- ape::rotate(mytree@phylo, node)

node_Pit <- getMRCA(mytree@phylo, c("Pitcairnia rubiginosa", "Dyckia sp.")) 
node_Puya_Pit <- getMRCA(mytree@phylo, c("Puya nitida", "Pitcairnia punicea"))
node_Brome <- getMRCA(mytree@phylo, c("Bromelia agavifolia", "Deinacanthon urbanianum"))
node_Hect <- getMRCA(mytree@phylo, c("Hechtia glomerata", "Bakerantha purpusii"))
node_Broc <- getMRCA(mytree@phylo, 
            c("Brocchinia micrantha  (NC081906)", "Brocchinia paniculata  (NC085608)"))
node_Till <- getMRCA(mytree@phylo, 
                     c("Catopsis morreniana", "Mezobromelia capituligera")) 
node_Lim <- getMRCA(mytree@phylo, 
                    c("Connellia sp. GY-2021", "Lindmania longipes")) 
node_Navia <- getMRCA(mytree@phylo, 
                      c("Navia igneosicola  (NC085611)", "Navia igneosicola  (SRR31371521)"))
node_Puya <- getMRCA(mytree@phylo, 
                     c("Puya coerulea", "Puya alpestris"))
node_Typha <- getMRCA(mytree@phylo, 
                      c("Typha latifolia", "Typha domingensis"))
node_bromeliaceae <- getMRCA(mytree@phylo, 
                      c("Brocchinia micrantha  (NC081906)", "Catopsis morreniana"))

grep("Brocchinia", mytree@phylo$tip.label, value = TRUE)
 

pdf("Plastid_phylogeny.pdf") 
plot(mytree@phylo, type="fan", font=2, adj=0.5, no.margin=TRUE, edge.width=1, 
     show.tip.label=TRUE, label.offset=0.01, cex=0.2, tip.color = tip_color_vec)
h <- max(nodeHeights(mytree@phylo)) 
g <- signif(h, digits=2)
d <- (g-85)
e <- (g-70)
f <- (g-45)
m <- (g-30)
q <- (g-15)
s <- (g-0)
obj <- axis(1,pos=-0.015*g, at=seq(0,92.5,by=15), labels=c(g,q,m,f,e,d,""), hadj=0.6, mgp=c(3,0.25,1), cex.axis=0.75, lwd=0.85)
text(x=0.4*g, y=-0.14*g, "Time (Million Years Ago)", cex=0.75)
for(j in 1:(length(obj))){
  draw.arc(0,0,radius=obj[j], deg1=0,deg2=360,lwd=1, col=make.transparent("gray",0.35))
}	
arc.cladelabels(text = "Pitcairniodeae", node = node_Pit, mark.node = FALSE, ln.offset = 1.2, 
  lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Pit, pch = 21, bg  = "#009E73", col = "black", cex = 1.0) 

arc.cladelabels(text = "Puyoideae + Pitcairniodeae", node = node_Puya_Pit, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Puya_Pit, pch = 21, bg  = "#999999", col = "black", cex = 1.0) 

arc.cladelabels(text = "Bromelioideae", node = node_Brome, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Brome, pch = 21, bg  = "#D55E00", col = "black", cex = 1.0) 

arc.cladelabels(text = "Hechtioideae", node = node_Hect, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Hect, pch = 21, bg  = "yellowgreen", col = "black", cex = 1.0) 

arc.cladelabels(text = "Brocchinioideae", node = node_Broc, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Broc, pch = 21, bg  = "#56B4E9", col = "black", cex = 1.0) 

arc.cladelabels(text = "Tillandsioideae", node = node_Till, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Till, pch = 21, bg  = "#0072B2", col = "black", cex = 1.0) 

# Add the label later since it could be too crowded 
arc.cladelabels(text = " ", node = node_Lim, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Lim, pch = 21, bg  = "plum", col = "black", cex = 1.0) 

arc.cladelabels(text = " ", node = node_Navia, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Navia, pch = 21, bg  = "tomato", col = "black", cex = 1.0) 

arc.cladelabels(text = " ", node = node_Puya, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)
nodelabels(node = node_Navia, pch = 21, bg  = "#CC79A7", col = "black", cex = 1.0) 

arc.cladelabels(text = " ", node = node_Typha, mark.node = FALSE, ln.offset = 1.2, 
                lab.offset = 1.23, cex = 0.5)

# The node for bromeliaceae 
nodelabels(node = node_bromeliaceae, pch = 21, bg  = "gray", col = "black", cex = 1.0) 

dev.off()

#------------------------------# 
# Plot for the genus tree only 
#------------------------------# 


# load the genus tree: 
genus_tree <- read.tree("plastid_beast_genus_tree.tre")
tip_metadata <- assign_genus_subfamily(
  tree = genus_tree,
  genus_to_subfamily = subfamily_data)  
tip_color_vec <- subfamily_colors[ tip_metadata$subfamily ]
any(is.na(tip_color_vec))

node <- getMRCA(genus_tree, c("Dyckia", "Greigia"))
genus_tree <- ape::rotate(genus_tree, node)

pdf("plastid_beast_genus.pdf")
plot(genus_tree, type="fan", font=2, adj=0.5, no.margin=TRUE, edge.width=1, 
     show.tip.label=TRUE, label.offset=0.01, cex=0.7, tip.color = tip_color_vec)
h <- max(nodeHeights(genus_tree)) 
g <- signif(h, digits=2)
d <- (g-85)
e <- (g-70)
f <- (g-45)
m <- (g-30)
q <- (g-15)
s <- (g-0)
obj <- axis(1,pos=-0.015*g, at=seq(0,92.5,by=15), labels=c(g,q,m,f,e,d,""), hadj=0.6, mgp=c(3,0.25,1), cex.axis=0.75, lwd=0.85)
text(x=0.4*g, y=-0.14*g, "Time (Million Years Ago)", cex=0.75)
for(j in 1:(length(obj))){
  draw.arc(0,0,radius=obj[j], deg1=0,deg2=360,lwd=1, col=make.transparent("gray",0.35))
}	
dev.off()
