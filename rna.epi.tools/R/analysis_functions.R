#' format_heatmap_data: A function to format heatmap data for ComplexHeatmap plot
#'
#' This function creates a heatmat_object, which is a list of 3 objects.
#' The first is input_log2TPM which is a matrix where rownames are genes and colnames are samples.
#' The second is group_var which is a group variable and order matches colnames.
#' The third is condition_var which is the condition variable and order matches colnames.
#' The function creates an object that can be passed to createheatmap_withkmeans or createheatmap plotting functions
#'
#' @param input_log2TPM a matrix where rownames are genes and colnames are samples and values are abundance data.
#' @param group_var a vector of group variable names.
#' @param condition_var a vector of condition variable names.
#' @param new_condition_order a vector of the new reorder condition_var to use for heatmap plotting (in case reording is needed).
#' @param ingeneset a list of genes used to create the heatmap
#' @return returns a formatted heatmap_object list of objects needed for createheatmap_withkmeans or createheatmap plotting functions
#' @export
format_heatmap_data<-function(input_log2TPM,group_var,condition_var,new_condition_order,ingeneset){
  group.levels<-group_var
  names(group.levels)<-as.character(colnames(input_log2TPM))

  condition.levels<-condition_var
  names(condition.levels)<-as.character(colnames(input_log2TPM))

  condition_plot<-condition_var
  group_plot<-group_var
  input_log2TPM<-input_log2TPM[row.names(input_log2TPM)%in%ingeneset,]
  log2TPM_plot<-as.matrix(input_log2TPM)
  neworder<-new_condition_order
  toreorder<-unlist(lapply(neworder, function(x) which(condition_plot%in% x)) )
  condition_plot<-condition_plot[toreorder]
  group_plot<-group_plot[toreorder]
  log2TPM_plot<-log2TPM_plot[,toreorder]

  log2TPM_plot_long<-reshape2::melt(log2TPM_plot)
  colnames(log2TPM_plot_long)<-c("gene","sample","Log2TPM")
  log2TPM_plot_long$group<- group.levels[as.character(log2TPM_plot_long$sample)]
  log2TPM_plot_long$condition<- condition.levels[as.character(log2TPM_plot_long$sample)]
  log2TPM_plot_long<-log2TPM_plot_long %>%
    dplyr::group_by(gene, group) %>%
    dplyr::mutate(zscore = scale(Log2TPM))

  log2TPM_plot_wide<-reshape2::dcast(log2TPM_plot_long, gene ~ sample,value.var = "zscore")
  row.names(log2TPM_plot_wide)<-log2TPM_plot_wide$gene
  log2TPM_plot_wide<-log2TPM_plot_wide[,-1]
  heatmap_object<-list(heatmap_plot= log2TPM_plot_wide, group_plot=group_plot, condition_plot=condition_plot,heatmap_long_object=log2TPM_plot_long)
  return(heatmap_object)
}

#' format_pathways: A function to format pathways object
#'
#' This function accepts a named list where the names are pathway names and the list is a list of hugo gene symbols.
#' Then the function formats that input pathway to have shorter names and converts the pathway
#' to be in the correct format for ClusterProfiler pathway analysis.
#'
#' @param input_pathways a named list where the names are pathway names and the list is a list of hugo gene symbols.
#' @return returns a formatted pathway object that is ready for  ClusterProfiler pathway analysis.
#' @export
format_pathways<-function(input_pathways){
  names(input_pathways)<-make.names(strtrim(unlist(toupper(as.character(names(input_pathways)))),50),unique = T)
  input_pathways.long<-as.data.frame(stack(input_pathways))
  inpathway<-tibble::as_tibble(data.frame("gs_name"=input_pathways.long$ind,"hugo_gene"=input_pathways.long$values))
  return(inpathway)
}

#' select_up_genes: A function to select upregulated genes from a results table
#'
#' This function accepts a results table and selects the unique upregulated gene names based on FDR and LogFC thresholds.
#'
#' @param result_in a results table from a diff. expression where  rows are gene names and columns are logFC or FDR columns for a contrast
#' @param FDR_column a column name specifying the FDR column used to select up genes from the results table.
#' @param LogFC_column a column name specifying the log2 fold change column used to select up genes from the results table.
#' @param FDR_threshold an optional variable specifying the FDR threshold to select significant up genes default is 0.05
#' @param logFC_threshold an optional variable specifying the log2FC threshold to select significant up genes default is log2(1) or all significant up genes.
#' @param logFC_threshold an optional variable specifying a different gene_names_column other than default "row.names"
#' @return returns a list of upregulated genes based on set criterion.
#' @export
select_up_genes<-function(result_in,FDR_column,LogFC_column,FDR_threshold=0.05,logFC_threshold=log2(1), gene_names_column="row.names"){
  result_in<-result_in[order(getElement(result_in,FDR_column),decreasing = F),]
  idx<-intersect(which(getElement(result_in,LogFC_column)>logFC_threshold),which(getElement(result_in,FDR_column)<FDR_threshold))
  if(gene_names_column=="row.names"){
    return_genes<-unique(row.names(result_in)[idx])
  }else{
    return_genes<-unique(getElement(result_in,gene_names_column))
  }
  return(return_genes)
}

#' select_down_genes: A function to select downregulated genes from a results table
#'
#' This function accepts a results table and selects the unique downregulated gene names based on FDR and LogFC thresholds.
#'
#' @param result_in a results table from a diff. expression where  rows are gene names and columns are logFC or FDR columns for a contrast
#' @param FDR_column a column name specifying the FDR column used to select down genes from the results table.
#' @param LogFC_column a column name specifying the log2 fold change column used to select down genes from the results table.
#' @param FDR_threshold an optional variable specifying the FDR threshold to select significant down genes default is 0.05
#' @param logFC_threshold an optional variable specifying the log2FC threshold to select significant down genes default is -log2(1) or all significant down genes.
#' @param gene_names_column an optional variable specifying a different gene_names_column other than default "row.names"
#' @return returns a list of downregulated genes based on set criterion.
#' @export
select_down_genes<-function(result_in,FDR_column,LogFC_column,FDR_threshold=0.05,logFC_threshold= -log2(1), gene_names_column="row.names"){
  result_in<-result_in[order(getElement(result_in,FDR_column),decreasing = F),]
  idx<-intersect(which(getElement(result_in,LogFC_column)<logFC_threshold),which(getElement(result_in,FDR_column)<FDR_threshold))
  if(gene_names_column=="row.names"){
    return_genes<-unique(row.names(result_in)[idx])
  }else{
    return_genes<-unique(getElement(result_in,gene_names_column))
  }
  return(return_genes)
}

#' select_gsea: A function to select GSEA ready object for ClusterProfiler GSEA analysis
#'
#' This function accepts a results table and creates a ClusterProfiler GSEA analysis object from FDR and LogFC columns
#'
#' @param result_in a results table from a diff. expression where  rows are gene names and columns are logFC or FDR columns for a contrast
#' @param FDR_column a column name specifying the FDR column used to create GSEA object
#' @param LogFC_column a column name specifying the log2 fold change used to create GSEA object.
#' @param gene_names_column an optional variable specifying a different gene_names_column other than default "row.names"
#' @return returns an object for FDR and LogFC columns ready for ClusterProfiler GSEA analysis.
#' @export
select_gsea<-function(result_in,LogFC_column, gene_names_column="row.names"){
  result_in<-result_in[order(getElement(result_in,LogFC_column),decreasing = T),]
  result_in<-result_in[!is.na(getElement(result_in,LogFC_column)),]
  return_genes<-list()
  return_genes<-getElement(result_in,LogFC_column)
  if(gene_names_column=="row.names"){
    names(return_genes)<-unique(row.names(result_in))
  }else{
    names(return_genes)<-unique(getElement(result_in,gene_names_column))
  }
  return(return_genes)
}

#' verify_design_table: An extremely important function that verifies that the order of the design table matches the counts or abundance table matrix.
#'
#' This function accepts an experimental design table and a matrix of gene counts or abundance such as log2TPM matrix.
#' The function will verify the sample name order in the design table matches the order of column names in gene counts matrix.
#'
#' @param design_table a sample design table for an experiment
#' @param sample_name_column a column name specifying the sample names in the design table that should match column names of gene counts table.
#' @param gene_counts a gene counts matrix or log2TPM matrix to verify that sample names match order of design table.
#' @return Does not return an object but will print whether sample names in design table match gene counts or log2TPM matrix column names.
#' @export
verify_design_table<-function(design_table,sample_name_column,gene_counts){
  check<-getElement(design_table,sample_name_column)
  ifelse(sum(check==colnames(gene_counts))==length(colnames(gene_counts)),
         print("names Match- good job"),
         stop("Error: names do not match"))
}

#' diff_normdata: A function for differential expression of near normal (noncount) data using limma.
#'
#' This function is used for differential proteomics analysis of normalized proteomics counts data. Or other data types
#' where the input is not a count and follows a near normal distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in normdata_matrix match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in normdata_matrix.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param normdata_matrix a data matrix of near normal (noncount) data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of normdata_matrix
#' @param group_var a vector of group variables, which matches the order of samples in columns of normdata_matrix
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified separately for each group.
#' @export
diff_normdata<-function(normdata_matrix,condition_var,group_var,input_contrasts){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(paste(check_contrast),"not in input conditions..."))}}
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    y <- normdata_matrix[,idx]
    fit <- limma::lmFit(y, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-tobind
      } else{
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-cbind(results,tobind)
      }
    }
  }
  return(results)
}

#' diff_normdata_cov: A function for differential expression of near normal (noncount) data using limma, plus covariate by group variable
#'
#' This function is used for differential proteomics analysis of normalized proteomics counts data. Or other data types
#' where the input is not a count and follows a near normal distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in normdata_matrix match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in normdata_matrix.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done across all groups
#' using the group variable as a covariate in the analysis. Which differs from the companion function diff_normdata.
#'
#' @param normdata_matrix a data matrix of near normal (noncount) data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of normdata_matrix
#' @param group_var a vector of group variables, which matches the order of samples in columns of normdata_matrix
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified done across groups using a covariate.
#' @export
diff_normdata_cov<-function(normdata_matrix,group_var,condition_var,input_contrasts){
  design <- model.matrix(~0+condition_var+group_var)
  colnames(design)<-sub("condition_var","",sub("group_var","",colnames(design)))
  contrasts_variable<-c()
  for(check_contrast in strsplit(input_contrasts,"-")){
    if(check_contrast[[1]]%in%condition_var&check_contrast[[2]]%in%condition_var){
      contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
    }else{print(paste(check_contrast,"not in input conditions..."))}}
  contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
  y <- normdata_matrix
  fit <- limma::lmFit(y, design)
  fit <- limma::contrasts.fit(fit,contrasts)
  fit.de <- limma::eBayes(fit, robust=TRUE)
  for(i in contrasts_variable){
    if(contrasts_variable[1]==i){
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-tobind
    } else{
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-cbind(results,tobind)
    }
  }
  return(results)
}

#' diff_normdata.global.bygroup: A function for differential expression of near normal (noncount) data using limma using a global F test within each group.
#'
#' This function is used for differential proteomics analysis of normalized proteomics counts data. Or other data types
#' where the input is not a count and follows a near normal distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in normdata_matrix match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in normdata_matrix.
#'
#' You also need to specify a list of contrasts to do the comparisons.  This function uses a global F test unlike its companion function
#' diff_normdata_cov.  Instead of comparing each contrast, this function will examine which genes change the most in any contrast comparison.
#'
#' @param normdata_matrix a data matrix of near normal (noncount) data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of normdata_matrix
#' @param group_var a vector of group variables, which matches the order of samples in columns of normdata_matrix
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified with a global F statistic.
#' @export
diff_normdata.global.bygroup<-function(normdata_matrix,group_var,condition_var,input_contrasts){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}

    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    y <- normdata_matrix[,idx]
    fit <- limma::lmFit(y, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    if(group_var[1]==i){
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-tobind
    }else{
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-cbind(results,tobind)
    }
  }
  return(results)
}

#' diff_rnaseq_limma: A function for differential expression of counts data using limma-voom.
#'
#' This function is used for RNA-seq analysis of counts data. Or other data types
#' where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified separately for each group.
#' @export
diff_rnaseq_limma<-function(counts_table,group_var,condition_var,input_contrasts){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}

    y <- edgeR::DGEList(counts=counts_table[,idx])
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    v <- limma::voom(y,design,plot=F,normalize.method = "quantile")
    fit <- limma::lmFit(v, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-tobind
      } else{
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-cbind(results,tobind)
      }
    }
  }
  return(results)
}

#' diff_rnaseq_limma_cov: A function for differential expression of counts data using limma-voom with group as a covariate.
#'
#' This function is used for RNA-seq analysis of counts data. Or other data types
#' where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done across groups using
#' group variable as a covariate.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified with group as a covariate
#' @export
diff_rnaseq_limma_cov<-function(counts_table,group_var,condition_var,input_contrasts){
  design <- model.matrix(~0+condition_var+group_var)
  colnames(design)<-sub("condition_var","",sub("group_var","",colnames(design)))
  contrasts_variable<-c()
  for(check_contrast in strsplit(input_contrasts,"-")){
    if(check_contrast[[1]]%in%condition_var&check_contrast[[2]]%in%condition_var){
      contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
    }else{print(paste(check_contrast,"not in input conditions..."))}}
  contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
  y <- edgeR::DGEList(counts=counts_table)
  v <- limma::voom(y,design,plot=F,normalize.method = "quantile")
  fit <- limma::lmFit(v, design)
  fit <- limma::contrasts.fit(fit,contrasts)
  fit.de <- limma::eBayes(fit, robust=TRUE)
  for(i in contrasts_variable){
    if(contrasts_variable[1]==i){
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-tobind
    } else{
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-cbind(results,tobind)
    }
  }
  return(results)
}

#' diff_rnaseq_limma.global.bygroup: A function for differential expression of counts data using limma-voom with global F test by group.
#'
#' This function is used for RNA-seq analysis of counts data. Or other data types
#' where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table
#'
#' You also need to specify a list of contrasts to do the comparisons.  This function uses a global F test unlike its companion function
#' diff_rnaseq_limma  Instead of comparing each contrast, this function will examine which genes change the most in any contrast comparison.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results table with differential expression for the contrasts specified using a global F test.
#' @export
diff_rnaseq_limma.global.bygroup<-function(counts_table,group_var,condition_var,input_contrasts){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}

    y <- edgeR::DGEList(counts=counts_table[,idx])
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    v <- limma::voom(y,design,plot=F,normalize.method = "quantile")
    fit <- limma::lmFit(v, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    if(group_var[1]==i){
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-tobind
    }else{
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-cbind(results,tobind)
    }
  }
  return(results)
}



#' diff_peak_limma: A function for differential peak analysis of counts data using limma-voom.
#'
#' This function is used for differential peak analysis of counts data.
#' Where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table.  Unlike its RNA-seq analysis companion function diff_rnaseq_limma this function
#'  will store the normalized counts form limma voom in a list of results.  The function will also use quantile normalization
#'  as the default normalization method.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param norm.method option to change limma voom normalization method.  Default is quantile for differential peaks.
#' @return Returns a results.list "DiffExp_peaks" with differential expression table and "logCPM_peaks" with normalized peaks.
#' @export
diff_peak_limma<-function(consensus_peak,group_var,condition_var,input_contrasts, norm.method="quantile"){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}

    y <- edgeR::DGEList(counts=consensus_peak[,idx])
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    v <- limma::voom(y,design,plot=F,normalize.method = norm.method)
    fit <- limma::lmFit(v, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    #colnames(v$E)<-paste(i,colnames(v$E),sep="_")
    if(group_var[1]==i){
      results.list<-list()
      results.list[["logCPM_peaks"]]<-v$E
    }else{
      results.list[["logCPM_peaks"]]<-cbind(results.list[["logCPM_peaks"]],v$E)
    }
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-tobind
      } else{
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-cbind(results,tobind)
      }
    }
  }
  results.list[["DiffExp_peaks"]]<-results
  return(results.list)
}

#' diff_peak_limma_cov: A function for differential peak analysis of counts data using limma-voom, with group variable covariate.
#'
#' This function is used for differential peak analysis of counts data.
#' Where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table.  Unlike its companion function diff_peak_limma this function
#'  will use a group variable covariant and look across groups.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done across groups
#' using group variable as a covariate.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param norm.method option to change limma voom normalization method.  Default is quantile for differential peaks.
#' @return Returns a results.list "DiffExp_peaks" with differential expression table and "logCPM_peaks" with normalized peaks.
#' @export
diff_peak_limma_cov<-function(consensus_peak,group_var,condition_var,input_contrasts, norm.method="quantile"){
  design <- model.matrix(~0+condition_var+group_var)
  colnames(design)<-sub("condition_var","",sub("group_var","",colnames(design)))
  contrasts_variable<-c()
  for(check_contrast in strsplit(input_contrasts,"-")){
    if(check_contrast[[1]]%in%condition_var&check_contrast[[2]]%in%condition_var){
      contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
    }else{print(paste(check_contrast,"not in input conditions..."))}}
  contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
  y <- edgeR::DGEList(counts=consensus_peak)
  v <- limma::voom(y,design,plot=F,normalize.method = norm.method)
  fit <- limma::lmFit(v, design)
  fit <- limma::contrasts.fit(fit,contrasts)
  fit.de <- limma::eBayes(fit, robust=TRUE)
  results.list<-list()
  results.list[["logCPM_peaks"]]<-v$E
  for(i in contrasts_variable){
    if(contrasts_variable[1]==i){
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-tobind
    } else{
      tobind<-limma::topTable(fit.de,coef = i,number = Inf,sort.by = "none")[,c(1,2,5)]
      colnames(tobind)<-paste(colnames(tobind),i,sep="_")
      results<-cbind(results,tobind)
    }
  }
  results.list[["DiffExp_peaks"]]<-results
  return(results.list)
}

#' diff_peak_limma.global.bygroup: A function for differential peak analysis of counts data using limma-voom, using global F test.
#'
#' This function is used for differential peak analysis of counts data.
#' Where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table.  Unlike its companion function diff_peak_limma this function
#'  will look across all contrasts to find the changes most significant in any comparison.  This global F test is done separately
#'  across each group variable.
#'
#' You also need to specify a list of contrasts to do the comparisons.  This function uses a global F test is done separately
#'  across each group variable to ask across all contrasts what changes are the most significant in any comparison.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param norm.method option to change limma voom normalization method.  Default is quantile for differential peaks.
#' @return Returns a results.list "DiffExp_peaks" with differential expression table and "logCPM_peaks" with normalized peaks.
#' @export
diff_peak_limma.global.bygroup<-function(consensus_peak,group_var,condition_var,input_contrasts, norm.method="quantile"){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}

    y <- edgeR::DGEList(counts=consensus_peak[,idx])
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    v <- limma::voom(y,design,plot=F,normalize.method = norm.method)
    fit <- limma::lmFit(v, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    #colnames(v$E)<-paste(i,colnames(v$E),sep="_")
    if(group_var[1]==i){
      results.list<-list()
      results.list[["logCPM_peaks"]]<-v$E
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-tobind
    }else{
      results.list[["logCPM_peaks"]]<-cbind(results.list[["logCPM_peaks"]],v$E)
      tobind<-limma::topTable(fit.de,number = Inf,sort.by = "none")[,c("AveExpr","F","adj.P.Val")]
      toadd<-paste("Global_",i,sep="")
      colnames(tobind)<-paste(toadd,colnames(tobind),sep="_")
      results<-cbind(results,tobind)
    }
  }
  results.list[["DiffExp_peaks"]]<-results
  return(results.list)
}


#' sig_peak_bed_export: A function to export significant peaks from a differential peak result
#'
#' This function can be used to export significant peaks from a ChipPeakAnno annotated data frame.
#' Given a differential peak results object where rownames match an ID column in ChipPeakAnno annotated data frame.
#'
#' @param diffpeak_results a differential peak results from a differential peak analysis.
#' @param input_contrasts a list of contrasts to export on
#' @param ChipPeakAnno_peakcounts a ChipPeakAnno (annotated peak counts) file with "peak_id", "seqnames","start","end","strand" columns
#' @param peak_id_column a name of the column to match rownames(diffpeak_results) with in ChipPeakAnno like peak_id
#' @param bed_fileout_prefix a fileout prefix name that will be used to save files.
#' @param FDR_threshold an optional variable of FDR threshold. Default is 0.05.
#' @param effect_size_threshold an optional variable of effect_size threshold. Default is log2(1.5).
#' @return Does not return but saves to file bedfiles of up and down peaks.
#' @export
sig_peak_bed_export<-function(diffpeak_results,input_contrasts,ChipPeakAnno_peakcounts,peak_id_column,bed_fileout_prefix,FDR_threshold=0.05,effect_size_threshold=log2(1.5)){
  for(each_contrast in input_contrasts){
    uppeaks_filter<-row.names(diffpeak_results[which(getElement(diffpeak_results,paste("adj.P.Val_",each_contrast,sep=""))<FDR_threshold&
                      getElement(diffpeak_results,paste("logFC_",each_contrast,sep=""))>=effect_size_threshold),])
    idx_up<- which(getElement(ChipPeakAnno_peakcounts,peak_id_column)%in%uppeaks_filter)
    if(length(idx_up)>0){
    up_peaks<-GenomicRanges::makeGRangesFromDataFrame(ChipPeakAnno_peakcounts[idx_up,c("seqnames","start","end","strand" )])
    write.table(up_peaks, file=paste(bed_fileout_prefix,"_up_",each_contrast,".bed",sep=""), quote=F, sep="\t", row.names=F, col.names=F)
    }

    downpeaks_filter<-row.names(diffpeak_results[which(getElement(diffpeak_results,paste("adj.P.Val_",each_contrast,sep=""))<FDR_threshold&
                                                       getElement(diffpeak_results,paste("logFC_",each_contrast,sep=""))<= - effect_size_threshold),])
    idx_down<- which(getElement(ChipPeakAnno_peakcounts,peak_id_column)%in%downpeaks_filter)
    if(length(idx_up)>0){
    down_peaks<-GenomicRanges::makeGRangesFromDataFrame(ChipPeakAnno_peakcounts[idx_down,c("seqnames","start","end","strand" )])
     write.table(down_peaks, file=paste(bed_fileout_prefix,"_down_",each_contrast,".bed",sep=""), quote=F, sep="\t", row.names=F, col.names=F)
    }
}}

#' diff_peak_DESeq2: A function for differential peak analysis of counts data using DESeq2.
#'
#' This function is used for differential peak analysis of counts data.
#' Where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table.  Unlike its limma-voom companion function diff_peak_limma this function
#'  has options for scalar normalization.  This is turned on by providing new_size_factors variable which order should
#'  match the column names in the consensus peak counts_table. It is set by DESeq2::sizeFactors(dds)<-new_size_factors in DESeq2.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param counts_table a data matrix of consensus peak count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param new_size_factors an optional variable of size factors to do a scaler which is used for normalizing to spike-in or total mapped reads.
#' @return Returns a results.list "DiffExp_peaks" with differential expression result table and "DESeq2_normalized" with normalized peaks.
#' @export
diff_peak_DESeq2<-function(consensus_peak,group_var,condition_var,input_contrasts,new_size_factors=NA){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    counts<-consensus_peak[,idx]
    condition<-condition_var[idx]
    deseq2_design<-data.frame("samples"=colnames(counts),
                              "condition"=factor(condition))
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                          colData = deseq2_design,
                                          design = ~ condition )
    dds <- DESeq2::DESeq(dds)
    #overrides default size factors from DESeq to a new_size_factors_scaler, when new_size_factors is not NA
    if(is.na(new_size_factors[1])==FALSE){
      sizefactors<-new_size_factors[idx]
      DESeq2::sizeFactors(dds)<-sizefactors
      dds <- DESeq2::estimateDispersions(dds)
      dds <- DESeq2::nbinomWaldTest(dds)
    }
    print(DESeq2::sizeFactors(dds))
    DESeq2::plotDispEsts(dds)
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}
    if(group_var[1]==i){
      results.list<-list()
      results.list[["DESeq2_normalized"]]<-DESeq2::counts(dds, normalized=TRUE)
    }else{
      results.list[["DESeq2_normalized"]]<-cbind(results.list[["DESeq2_normalized"]],DESeq2::counts(dds, normalized=TRUE))
    }
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        case=strsplit(k,"-")[[1]][[1]]
        control=strsplit(k,"-")[[1]][[2]]
        tobind<-DESeq2::results(dds,contrast = c("condition",case,control), independentFiltering=FALSE)
        tobind<-tobind[,c("baseMean","log2FoldChange","padj")]
        colnames(tobind)<-c("AveExpr","logFC","adj.P.Val")
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-tobind
      } else{
        case=strsplit(k,"-")[[1]][[1]]
        control=strsplit(k,"-")[[1]][[2]]
        tobind<-DESeq2::results(dds,contrast = c("condition",case,control), independentFiltering=FALSE)
        tobind<-tobind[,c("baseMean","log2FoldChange","padj")]
        colnames(tobind)<-c("AveExpr","logFC","adj.P.Val")
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-cbind(results,tobind)
      }
    }
  }
  results.list[["DiffExp_peaks"]]<-as.data.frame(results)
  results.list[["DESeq2_normalized"]]<-as.data.frame(results.list[["DESeq2_normalized"]])
  return(results.list)
}


#' diff_rnaseq_DESeq2: A function for differential rna-seq of counts data using DESeq2.
#'
#' This function is used for differential rna-seq of counts data. Where the input is a count and follows a negative binomial distribution.
#' Before running use verify_design_table to verify the order of design table sample names and column names in counts_table match.
#' Then set condition_var<-design_table$condition and group_var<-design_table$group.
#' This will ensure that the order of condition_var and group_var vector matches the order of columns in counts_table.
#' Unlike its limma-voom companion function diff_rnaseq_limma this function has options for scalar normalization.
#' This is turned on by providing new_size_factors variable which order should match the column names in the rna-seq counts data.
#' It is set by DESeq2::sizeFactors(dds)<-new_size_factors in DESeq2.
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param new_size_factors an optional variable of size factors to do a scaler which is used for normalizing to spike-in or total mapped reads.
#' @return  Returns a differential rna-seq result list with normalized count named "DESeq2_normalized" and diff expr. result named "Diffexp"
#' @export
diff_rnaseq_DESeq2<-function(counts_table,group_var,condition_var,input_contrasts,new_size_factors=NA){
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    counts<-counts_table[,idx]
    condition<-condition_var[idx]
    deseq2_design<-data.frame("samples"=colnames(counts),
                              "condition"=factor(condition))
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                  colData = deseq2_design,
                                  design = ~ condition )
    dds <- DESeq2::DESeq(dds)
    #overrides default size factors from DESeq to a new_size_factors_scaler, when new_size_factors is not NA
    if(is.na(new_size_factors[1])==FALSE){
      sizefactors<-new_size_factors[idx]
      DESeq2::sizeFactors(dds)<-sizefactors
      dds <- DESeq2::estimateDispersions(dds)
      dds <- DESeq2::nbinomWaldTest(dds)
    }
    print(DESeq2::sizeFactors(dds))
    DESeq2::plotDispEsts(dds)
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}
    if(group_var[1]==i){
      results.list<-list()
      results.list[["DESeq2_normalized"]]<-DESeq2::counts(dds, normalized=TRUE)
    }else{
      results.list[["DESeq2_normalized"]]<-cbind(results.list[["DESeq2_normalized"]],DESeq2::counts(dds, normalized=TRUE))
    }
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        case=strsplit(k,"-")[[1]][[1]]
        control=strsplit(k,"-")[[1]][[2]]
        tobind<-DESeq2::results(dds,contrast = c("condition",case,control), independentFiltering=FALSE)
        tobind<-tobind[,c("baseMean","log2FoldChange","padj")]
        colnames(tobind)<-c("AveExpr","logFC","adj.P.Val")
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-tobind
      } else{
        case=strsplit(k,"-")[[1]][[1]]
        control=strsplit(k,"-")[[1]][[2]]
        tobind<-DESeq2::results(dds,contrast = c("condition",case,control), independentFiltering=FALSE)
        tobind<-tobind[,c("baseMean","log2FoldChange","padj")]
        colnames(tobind)<-c("AveExpr","logFC","adj.P.Val")
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        results<-cbind(results,tobind)
      }
    }
  }
  results.list[["DiffExp"]]<-as.data.frame(results)
  results.list[["DESeq2_normalized"]]<-as.data.frame(results.list[["DESeq2_normalized"]])
  return(results.list)
}

#' diff_rnaseq_DESeq2_cov: A function for differential rna-seq of counts data using DESeq2 with group variable as a covariate.
#'
#' This function is used for differential rna-seq of counts data.
#' Where the input is a count and follows a negative binomial distribution.  Before running use verify_design_table to verify the order of
#' design table sample names and column names in counts_table match.  Then set condition_var<-design_table$condition and
#' group_var<-design_table$group. This will ensure that the order of condition_var and group_var vector matches
#'  the order of columns in counts_table.  Unlike its companion function diff_rnaseq_DESeq2 this function
#'  will use the group variable as a covariate in the model..
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done across all groups
#' using the group variable as a covariate in the model.
#'
#' @param counts_table a data matrix of count data to perform differential analysis on.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of counts_table
#' @param group_var a vector of group variables, which matches the order of samples in columns of counts_table
#' @param input_contrasts a list of contrasts to compare
#' @param new_size_factors an optional variable of size factors to do a scaler which is used for normalizing to spike-in or total mapped reads.
#' @return Returns a differential rna-seq result list with normalized count named "DESeq2_normalized" and diff expr. result named "Diffexp_cov"
#' @export
diff_rnaseq_DESeq2_cov<-function(counts_table,group_var,condition_var,input_contrasts,new_size_factors=NA){
  counts<-counts_table
  condition<-condition_var
  group<-group_var
  deseq2_design<-data.frame("samples"=colnames(counts),
                            "group"=factor(group),
                            "condition"=factor(condition))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts,
                                colData = deseq2_design,
                                design = ~ group+ condition )
  dds <- DESeq2::DESeq(dds)
  #overrides default size factors from DESeq to a new_size_factors_scaler, when new_size_factors is not NA
  if(is.na(new_size_factors[1])==FALSE){
    sizefactors<-new_size_factors
    DESeq2::sizeFactors(dds)<-sizefactors
    dds <- DESeq2::estimateDispersions(dds)
    dds <- DESeq2::nbinomWaldTest(dds)
  }
  print(DESeq2::sizeFactors(dds))
  results.list<-list()
  results.list[["DESeq2_normalized"]]<-DESeq2::counts(dds, normalized=TRUE)
  case=strsplit(input_contrasts,"-")[[1]][[1]]
  control=strsplit(input_contrasts,"-")[[1]][[2]]
  res <- DESeq2::results(dds,contrast = c("condition",case,control), independentFiltering=FALSE)
  res<-res[,c("baseMean","log2FoldChange","padj")]
  colnames(res)<-c("AveExpr","logFC","adj.P.Val")
  colnames(res)<-paste(colnames(res),input_contrasts,sep = "_")
  results.list[["Diffexp_cov"]]<-as.data.frame(res)
  results.list[["DESeq2_normalized"]]<-as.data.frame(results.list[["DESeq2_normalized"]])
  return(results.list)
}

#' diff_gsva_limma: A function for differential pathway analysis of individual sample GSVA pathway scores using limma.
#'
#' This function performs GSVA individual sample scoring on a gene expression abundance matrix like log2TPM.  Input required is
#' an approximately normal data type of gene expression abundance.  Before running use verify_design_table
#' to verify the order of design table sample names and column names in counts_table match.
#' Then set condition_var<-design_table$condition and group_var<-design_table$group.
#' This will ensure that the order of condition_var and group_var vector matches
#' the order of columns in log2TPM abundance matrix
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be done separately within each
#' group variable using this function.  It is OK to provide only one group to this function.
#'
#' @param abundance_matrix a data matrix of gene expression abundances such as Log2TPM.
#' @param group_var a vector of group variables, which matches the order of samples in columns of the gene expression abundances table.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of the gene expression abundances table.
#' @param pathway_input a named pathway list where names are pathway names and list items are hugo gene symbols
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results_gsva_obj where "GSVA_results" is the differential GSVA results and "GSVA_matrix" are the per sample GSVA scores.
#' @export
diff_gsva_limma<-function(abundance_matrix,group_var,condition_var,pathway_input,input_contrasts){
  results_gsva_obj<-list()
  for(i in unique(group_var)){
    idx=which(as.character(group_var)%in%i)
    condition<-condition_var[idx]
    design <- model.matrix(~0+condition)
    colnames(design)<-sub("condition","",colnames(design))
    contrasts_variable<-c()
    for(check_contrast in strsplit(input_contrasts,"-")){
      if(check_contrast[[1]]%in%condition&check_contrast[[2]]%in%condition){
        contrasts_variable<-c(contrasts_variable,paste(paste(check_contrast[[1]]),paste(check_contrast[[2]]),sep="-"))
      }else{print(paste(check_contrast,"not in input conditions..."))}}
    # Create a gsvaParam object
    gsva_param <- GSVA::gsvaParam(expr = as.matrix(abundance_matrix[,idx]),
                                  geneSets = pathway_input,maxDiff = TRUE,
                                  minSize = 10)
    y <- GSVA::gsva(gsva_param)
    contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),levels=design)
    fit <- limma::lmFit(y, design)
    fit <- limma::contrasts.fit(fit,contrasts)
    fit.de <- limma::eBayes(fit, robust=TRUE)
    if(unique(group_var)[1]==i){
      results_gsva_matrix<-y
    }else{
      results_gsva_matrix<-cbind(results_gsva_matrix,y)
    }
    for(k in contrasts_variable){
      if(contrasts_variable[1]==k&group_var[1]==i){
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        contrasts_variable<-c(contrasts_variable,paste(i,k,sep="_"))
        results_gsva<-tobind
      } else{
        tobind<-limma::topTable(fit.de,coef = k,number = Inf,sort.by = "none")[,c(1,2,5)]
        colnames(tobind)<-paste(colnames(tobind),i,k,sep="_")
        contrasts_variable<-c(contrasts_variable,paste(i,k,sep="_"))
        results_gsva<-cbind(results_gsva,tobind)
      }
    }
  }
  results_gsva_obj[["GSVA_results"]]<-results_gsva
  results_gsva_obj[["GSVA_matrix"]]<-results_gsva_matrix
  return(results_gsva_obj)
}

' diff_gsva_limma_cov: A function for differential pathway analysis of individual sample GSVA pathway scores using limma across groups with covariate.
#'
#' This function performs GSVA individual sample scoring on a gene expression abundance matrix like log2TPM.  Input required is
#' an approximately normal data type of gene expression abundance.  Before running use verify_design_table
#' to verify the order of design table sample names and column names in counts_table match.
#' Then set condition_var<-design_table$condition and group_var<-design_table$group.
#' This will ensure that the order of condition_var and group_var vector matches
#' the order of columns in log2TPM abundance matrix
#'
#' You also need to specify a list of contrasts to do the comparisons.  The contrast comparisons will be across groups using a group
#' level covariate variable.
#'
#' @param abundance_matrix a data matrix of gene expression abundances such as Log2TPM.
#' @param group_var a vector of group variables, which matches the order of samples in columns of the gene expression abundances table.
#' @param condition_var a vector of condition variables, which matches the order of samples in columns of the gene expression abundances table.
#' @param pathway_input a named pathway list where names are pathway names and list items are hugo gene symbols
#' @param input_contrasts a list of contrasts to compare
#' @return Returns a results_gsva_obj where "GSVA_results" is the differential GSVA results and "GSVA_matrix" are the per sample GSVA scores.
#' @export
diff_gsva_limma_cov<-function (abundance_matrix, group_var, condition_var, pathway_input,
    input_contrasts){
    results_gsva_obj <- list()
    design <- model.matrix(~0 + condition_var + group_var)
    colnames(design) <- sub("condition_var", "", sub("group_var",
        "", colnames(design)))
    contrasts_variable <- c()
    for (check_contrast in strsplit(input_contrasts, "-")) {
        if (check_contrast[[1]] %in% condition_var & check_contrast[[2]] %in%
            condition_var) {
            contrasts_variable <- c(contrasts_variable, paste(paste(check_contrast[[1]]),
                paste(check_contrast[[2]]), sep = "-"))
        }
        else {
            print(paste(check_contrast, "not in input conditions..."))
        }
    }
    # Ensure rownames (gene names) are present
  if (is.null(rownames(abundance_matrix))) {
    stop("abundance_matrix must have rownames (gene names)")
  }

  # Ensure pathway_input is a list of character vectors
  if (!is.list(pathway_input) || !all(sapply(pathway_input, is.character))) {
    stop("pathway_input must be a list of character vectors")
  }
  # Create a gsvaParam object
  gsva_param <- GSVA::gsvaParam(expr = as.matrix(abundance_matrix),
                                  geneSets = pathway_input,maxDiff = TRUE)
  y <- GSVA::gsva(gsva_param)
  contrasts <- limma::makeContrasts(contrasts = paste(contrasts_variable),
      levels = design)
  fit <- limma::lmFit(y, design)
  fit <- limma::contrasts.fit(fit, contrasts)
  fit.de <- limma::eBayes(fit, robust = TRUE)
  results_gsva_matrix <- y
    for (i in contrasts_variable) {
        if (contrasts_variable[1] == i) {
            tobind <- limma::topTable(fit.de, coef = i, number = Inf,
                sort.by = "none")[, c(1, 2, 5)]
            colnames(tobind) <- paste(colnames(tobind), i, sep = "_")
            results_gsva <- tobind
        }
        else {
            tobind <- limma::topTable(fit.de, coef = i, number = Inf,
                sort.by = "none")[, c(1, 2, 5)]
            colnames(tobind) <- paste(colnames(tobind), i, sep = "_")
            results_gsva <- cbind(results_gsva, tobind)
        }
    }
    results_gsva_obj[[1]] <- results_gsva
    results_gsva_obj[[2]] <- results_gsva_matrix
    return(results_gsva_obj)
}
