########################## snps simulation #############################
# take first 50 genes in chr4 #
set.seed(1536)
# Read vcf file names #
# These vcf files can be downloaded from https://github.com/adimitromanolakis/sim1000G-vcf-files/tree/master/for-manuscript/pop1
vcf_file <- list.files("vcf_pop1", pattern="*.vcf.gz", full.names=TRUE)
gene_match <- matrix(0,ncol=2,nrow=50)
library(stringr)
for(i in 1:50){
  vcf_txt <- strsplit(vcf_file[i],"chr4-")[[1]][2]
  vcf_txt_2 <- word(vcf_txt,1,sep=fixed("."))
  gene_match[i,] <- strsplit(vcf_txt_2,"-")[[1]]
}
rm(vcf_txt,vcf_txt_2,i)
gene_match <- as.data.frame(gene_match)
colnames(gene_match) <- c("num","name")
gene_match$num <- as.numeric(as.character(gene_match$num))
gene_match <- gene_match[order(gene_match$num),]

# AF func #
allelefrequncy <- function(data){apply(data,2,sum)/(dim(data)[1]*2) }

# SNPs Simulation #
library(sim1000G)
missed_gene <- NULL
sink(file="vcf_filetr_info.txt")
for(i in 1:length(vcf_file)){
  k <- gene_match$num[i]
  cat("read vcf file for gene",k,"\n")
  # filetered SNPs whose MAF < 0.05
  vcf <- readVCF(vcf_file[i], maxNumberOfVariants = 1e10 , min_maf = 0.05, max_maf = 0.95)
  assign(paste("vcf",k,sep=""),vcf)
  if(vcf$total_number_of_variants_within_maf == 0){
    missed_gene <- rbind(missed_gene,c(k,0))
  }
  if(vcf$total_number_of_variants_within_maf == 1){
    missed_gene <- rbind(missed_gene,c(k,1))
  }
  if(vcf$total_number_of_variants_within_maf > 1){
    simu_enviro <- startSimulation(vcf,totalNumberOfIndividuals = 1e4)
    assign(paste("simu_enviro",k,sep=""),simu_enviro)
    # simulate n=1e4 observations#
    ids <- generateUnrelatedIndividuals(1e3)
    snps <- retrieveGenotypes(ids)
    colnames(snps) <- vcf$vcf$ID
    assign(paste("o_snps_gene",k,sep=""),snps)
    #check MAF and remove rare SNPs (MAF < 0.05)
    af <- allelefrequncy(snps)
    rare_ind <- which(af<0.05|af>0.95)
    if(length(rare_ind)!=0){
      snps <- snps[,-rare_ind]
      assign(paste("rare_ind_gene",k,sep=""),rare_ind)
    }
    #remove non polymorphic SNPs
    nonpoly <- which(apply(snps,2,function(x) all(x==0)|all(x==1)|all(x==2)))
    if(length(nonpoly)!=0){
      snps <- snps[,-nonpoly]
      assign(paste("nonpoly_gene",k,sep=""),nonpoly)
    }
    #remove abs(cor)=1
    cor <- round(cor(snps),4)
    cor[lower.tri(cor,diag = T)] <- 0
    cor1_pair <- as.data.frame(which(cor==1.0000|cor==-1.0000,arr.ind = T))
    if(dim(cor1_pair)[1]!=0){
      snps <- snps[,-unique(cor1_pair$col)]
      assign(paste("cor1_pair_gene",k,sep=""),cor1_pair)
    }
    assign(paste("snps_gene",k,sep=""),snps)
    rm(vcf,simu_enviro,ids,snps,rare_ind,nonpoly,cor,cor1_pair)
  }
}
sink()
#save.image(file="snps_simulation.RData")

# genes after filtering #
missed_gene
gene_num <- gene_match$num[gene_match$num!=32&gene_match$num!=33]

# snps loci #
library(biomaRt)
mart <- useEnsembl(biomart="ENSEMBL_MART_SNP",dataset="hsapiens_snp",mirror = "useast")
for(i in 1:length(gene_num)){
  snps <- get(paste("snps_gene",gene_num[i],sep=""))
  snps_info <- getBM(attributes=c("refsnp_id","chr_name","chrom_start"), 
                     filters="snp_filter", 
                     values=colnames(snps), mart=mart, uniqueRows=TRUE)
  snps_info <- snps_info[snps_info$chr_name==4,]
  assign(paste("snps_info_gene",gene_num[i],sep=""),snps_info)
  rm(snps_info,snps)
}

# overlapped genes #
#gene_1 and gene_12, gene_1 is part of gene12, only take gene12 #
plot(snps_info_gene1$chrom_start,rep(1,length(snps_info_gene1$chrom_start)),pch=16)
points(snps_info_gene12$chrom_start,rep(1.2,length(snps_info_gene12$chrom_start)),pch=16)

#snps_info_gene1 <- snps_info_gene1[order(snps_info_gene1$chrom_start),]
#snps_info_gene14 <- snps_info_gene14[order(snps_info_gene14$chrom_start),]
#which(snps_info_gene1$refsnp_id%in%snps_info_gene14$refsnp_id)
length(which(colnames(snps_gene1)%in%colnames(snps_gene12)))

#gene_85, gene_86 and gene_87, one SNP in both gene_86 and gene_87#
plot(snps_info_gene85$chrom_start,rep(1,length(snps_info_gene85$chrom_start)),pch=16,xlim=c(1.78e7,1.81e7))
points(snps_info_gene86$chrom_start,rep(1.2,length(snps_info_gene86$chrom_start)),pch=16)
points(snps_info_gene87$chrom_start,rep(1.4,length(snps_info_gene87$chrom_start)),pch=16)

length(which(colnames(snps_gene85)%in%colnames(snps_gene86)))
which(colnames(snps_gene87)%in%colnames(snps_gene86))
snps_gene87_o <- snps_gene87
snps_gene87 <- snps_gene87_o[,-2]

# combine genes together by their locations #
# gene_info #
gene_num_updated <- gene_num[gene_num!=1]
all_gene_info <- NULL
library(Matrix)
gene_not_fullrank <- NULL
for(i in 1:length(gene_num_updated)){
  snps <- get(paste("snps_gene",gene_num_updated[i],sep=""))
  snps_info <- get(paste("snps_info_gene",gene_num_updated[i],sep=""))
  all_gene_info <- rbind(all_gene_info,
                         c(gene_num_updated[i],median(snps_info$chrom_start),ncol(snps)))
  # rank check #
  if(ncol(snps)!=rankMatrix(snps)){
    gene_not_fullrank <- c(gene_not_fullrank,gene_num_updated[i])
  }
  rm(snps)
}
all_gene_info <- as.data.frame(all_gene_info)
colnames(all_gene_info) <- c("gene_num","med","p")
all_gene_info <- all_gene_info[order(all_gene_info$med),]

gene_not_fullrank

# combine genes by their location #
genodata <- NULL
for(i in 1:length(all_gene_info$gene_num)){
  snps <- get(paste("snps_gene",all_gene_info$gene_num[i],sep=""))
  genodata <- cbind(genodata,snps)
  rm(snps)
}
dim(genodata)

# check rank #
rankMatrix(genodata[,1:900])
rankMatrix(genodata[,901:1800])
rankMatrix(genodata[,1801:2700])
rankMatrix(genodata[,2701:3630])

length(unique(colnames(genodata)))

# center SNPs #
genodata_centered <- scale(genodata,center = T,scale = F)
################################################################################

save.image(file="snps_simulation.RData")











