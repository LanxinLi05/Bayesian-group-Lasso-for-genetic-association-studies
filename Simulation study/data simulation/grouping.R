load("snps_simulation.RData")

########### grouping: take each gene as a group, split large gene (p>200) ########
gene_gp_info <- cbind(1:47,all_gene_info)
colnames(gene_gp_info) <- c("gp_index","gene_index","group_loci","mg")
which(gene_gp_info$mg>200) # genes 21, 28 and 39

# for gene 21 #
colnames_snps_gene21 <- colnames(snps_gene21)
colnames(snps_gene21) <- 1:ncol(snps_gene21)
gplots::heatmap.2(cor(snps_gene21)^2,
                  main="gene 21",trace="none", col=rev(heat.colors(200)),Rowv=F,Colv=F)

library(adjclust)
library(snpStats)
gene21_clus_r2 <- snpClust(as(snps_gene21,"SnpMatrix"),stats = "R.squared")
gene21_clus_D <- snpClust(as(snps_gene21,"SnpMatrix"),stats = "D.prime") 
#Warning message:In run.snpClust(x, h = h, stats = stats):Forcing the LD similarity to be smaller than or equal to 1

gene21_select_r2_c <- adjclust::select(gene21_clus_r2,type="capushe")
gene21_select_r2_b <- adjclust::select(gene21_clus_r2,type="bstick")
gene21_select_D_c <- adjclust::select(gene21_clus_D,type="capushe")
gene21_select_D_b <- adjclust::select(gene21_clus_D,type="bstick")

# grouping #
table(gene21_select_r2_c) #A
table(gene21_select_r2_b) #B
table(gene21_select_D_c) #C
table(gene21_select_D_b) #D

# pick up grouping C #
gene21_gp <- as.data.frame(table(gene21_select_D_c))
colnames(gene21_gp) <- c("gp_index","mg")
gene21_gp$"gene_index" <- rep(21,4)
gene21_gp$"group_loci" <- c(
  median(snps_info_gene21$chrom_start[which(snps_info_gene21$refsnp_id%in%colnames_snps_gene21[1:88])]),
  median(snps_info_gene21$chrom_start[which(snps_info_gene21$refsnp_id%in%colnames_snps_gene21[88+(1:81)])]),
  median(snps_info_gene21$chrom_start[which(snps_info_gene21$refsnp_id%in%colnames_snps_gene21[169+(1:100)])]),
  median(snps_info_gene21$chrom_start[which(snps_info_gene21$refsnp_id%in%colnames_snps_gene21[269+(1:112)])]))



# for gene 28 #
colnames_snps_gene28 <- colnames(snps_gene28)
colnames(snps_gene28) <- 1:ncol(snps_gene28)
gplots::heatmap.2(cor(snps_gene28)^2,
                  main="gene 28",trace="none", col=rev(heat.colors(200)),Rowv=F,Colv=F)

gene28_clus_r2 <- snpClust(as(snps_gene28,"SnpMatrix"),stats = "R.squared")
gene28_clus_D <- snpClust(as(snps_gene28,"SnpMatrix"),stats = "D.prime") 
#Warning message:In run.snpClust(x, h = h, stats = stats):Forcing the LD similarity to be smaller than or equal to 1

gene28_select_r2_c <- adjclust::select(gene28_clus_r2,type="capushe")
gene28_select_r2_b <- adjclust::select(gene28_clus_r2,type="bstick")
gene28_select_D_c <- adjclust::select(gene28_clus_D,type="capushe")
gene28_select_D_b <- adjclust::select(gene28_clus_D,type="bstick")

# grouping #
table(gene28_select_r2_c) #A
table(gene28_select_r2_b) #B
table(gene28_select_D_c) #C
table(gene28_select_D_b) #D

# pick up grouping C #
gene28_gp <- as.data.frame(table(gene28_select_D_c))
colnames(gene28_gp) <- c("gp_index","mg")
gene28_gp$"gene_index" <- rep(28,9)
gene28_gp$"group_loci" <- c(
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[1:81])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[81+(1:87)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[168+(1:80)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[248+(1:30)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[278+(1:43)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[321+(1:60)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[381+(1:92)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[473+(1:51)])]),
  median(snps_info_gene28$chrom_start[which(snps_info_gene28$refsnp_id%in%colnames_snps_gene28[524+(1:16)])]))


# for gene 39 #
colnames_snps_gene39 <- colnames(snps_gene39)
colnames(snps_gene39) <- 1:ncol(snps_gene39)
gplots::heatmap.2(cor(snps_gene39)^2,
                  main="gene 39",trace="none", col=rev(heat.colors(200)),Rowv=F,Colv=F)

gene39_clus_r2 <- snpClust(as(snps_gene39,"SnpMatrix"),stats = "R.squared")
gene39_clus_D <- snpClust(as(snps_gene39,"SnpMatrix"),stats = "D.prime") 
#Warning message:In run.snpClust(x, h = h, stats = stats):Forcing the LD similarity to be smaller than or equal to 1

gene39_select_r2_c <- adjclust::select(gene39_clus_r2,type="capushe")
gene39_select_r2_b <- adjclust::select(gene39_clus_r2,type="bstick")
gene39_select_D_c <- adjclust::select(gene39_clus_D,type="capushe")
gene39_select_D_b <- adjclust::select(gene39_clus_D,type="bstick")

# grouping #
table(gene39_select_r2_c) #A
table(gene39_select_r2_b) #B
table(gene39_select_D_c) #C
table(gene39_select_D_b) #D

# pick up grouping C #
gene39_gp <- as.data.frame(table(gene39_select_D_c))
colnames(gene39_gp) <- c("gp_index","mg")
gene39_gp$"gene_index" <- rep(39,3)
gene39_gp$"group_loci" <- c(
  median(snps_info_gene39$chrom_start[which(snps_info_gene39$refsnp_id%in%colnames_snps_gene39[1:74])]),
  median(snps_info_gene39$chrom_start[which(snps_info_gene39$refsnp_id%in%colnames_snps_gene39[74+(1:31)])]),
  median(snps_info_gene39$chrom_start[which(snps_info_gene39$refsnp_id%in%colnames_snps_gene39[105+(1:193)])]))



# final grouping #
gene_gp_info <- gene_gp_info[,c(2,3,1,4)]
gene21_gp <- gene21_gp[,c(3,4,1,2)]
gene28_gp <- gene28_gp[,c(3,4,1,2)]
gene39_gp <- gene39_gp[,c(3,4,1,2)]

which(gene_gp_info$mg>200)
gp_info <- rbind(gene_gp_info[1:26,],
                 gene21_gp,
                 gene_gp_info[28:32,],
                 gene28_gp,
                 gene_gp_info[34:36,],
                 gene39_gp,
                 gene_gp_info[38:47,])

gp_info$gp_index <- 1:60
gp_info$"col_start" <- c(1,cumsum(gp_info$mg)[1:59]+1)
gp_info$"col_end" <- cumsum(gp_info$mg)
###################################################################

save.image(file="snps_simulation.RData")
