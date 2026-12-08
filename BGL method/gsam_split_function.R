# splitting func #
snp_split <- function(p, grouping, n_splits){
  # p is the total number of SNPs #
  library(dplyr)
  
  gp_split_point <- NULL
  snp_split_point <- NULL
  
  G <- nrow(grouping)
  p_subs <- round(p/n_splits)
  
  if(n_splits==G){
    gp_split_point <- 1:G
    snp_split_point <- grouping$col_end
  }else{
    # beginging #
    sub_left <- 1
    sub_right <- p_subs
    g_end_col <- grouping$col_end
    g_index <- grouping$gp_index
    for(i in 1:(n_splits-1)){
      index_t <- which(between(g_end_col,sub_left,sub_right)) 
      index_f <- which(between(g_end_col,sub_left,sub_right)==F)
      if(length(index_t)==0){
        end_g <- g_index[index_f[1]]
      }else{
        # difference between p_subs and take the last group fall in the interval as end #
        diff_t <- abs(g_end_col[tail(index_t,n=1)]-sub_right) 
        # difference between p_subs and take the first group that not fall in the interval as end #
        diff_f <- abs(g_end_col[index_f[1]]-sub_right)
        if(which.min(c(diff_t,diff_f))==1){
          end_g <- g_index[tail(index_t,n=1)]
        }else{
          end_g <- g_index[index_f[1]]
        }
      }
      
      # store info
      gp_split_point <- c(gp_split_point,end_g)
      snp_split_point <- c(snp_split_point,grouping$col_end[end_g])
      
      # update info
      sub_left <- grouping$col_end[end_g]+1
      sub_right <- p_subs*(i+1)
      g_end_col <- grouping$col_end[(end_g+1):G]
      g_index <- grouping$gp_index[(end_g+1):G]
    }
    
    gp_split_point <- c(gp_split_point,G)
    snp_split_point <- c(snp_split_point,p)
  }
  
  # summary #
  splits_info <- cbind(1:n_splits,
                       c(1,gp_split_point[1:(n_splits-1)]+1),
                       gp_split_point)
  splits_info <- data.frame(splits_info)
  colnames(splits_info) <- c("split_index","group_start","group_end")
  splits_info$"n_groups" <- splits_info$group_end-splits_info$group_start+1
  splits_info$"snp_start" <- c(1,snp_split_point[1:(n_splits-1)]+1)
  splits_info$"snp_end" <- snp_split_point
  splits_info$"n_snps" <- splits_info$snp_end-splits_info$snp_start+1
  
  # return
  splits_info
}