#' plot_single_gene: Plot a single gene from log2TPM Matrix
#'
#' This function inputs a log2TPM matrix where rows are genes and columns are samples.
#' The function also requires two vectors in the same order as colnames group_var and condition_var.
#' It will then plot the gene colored by condition and faceted by group.
#'
#' @param log2TPM_matrix Log2TPM data frame where the rows are genes and columns are samples.
#' @param filter_gene The gene rowname to filter log2TPM data frame for plotting.
#' @param group_var The group level variable to facet the plot by, order should match log2TPM data frame samples.
#' @param condition_var The condition variable to color the plot by, order should match log2TPM data frame samples.
#' @param condition_levels The order the condition variable should have in the final plot.
#' @return prints a plot of gene log2TPM colored by condition variable and faceted by group variable
#' @export
plot_single_gene<-function(log2TPM_matrix,filter_gene, group_var, condition_var,condition_levels){
  toplot<-reshape2::melt(log2TPM_matrix[row.names(log2TPM_matrix)== filter_gene,])
  colnames(toplot)<-c("sample","log2TPM")
  toplot$cellline<-group
  toplot$condition<-condition
  toplot$condition<-factor(toplot$condition,levels=condition_levels)
  pal<-ggpubr::get_palette("npg",k = length(condition_levels))
  p<-ggpubr::ggboxplot(toplot,x="condition",y="log2TPM",add="jitter",color="condition",palette = pal)+ggpubr::rotate_x_text(angle = 45)
  print(ggpubr::ggpar(p,legend = "right")+ggplot2::facet_wrap(~cellline)+ggplot2::ggtitle(paste(toupper(gsub("_"," ",filter_gene)))))
}

#' plot_GSVA_pathway: Plot a single pathway score from GSVA matrix
#'
#' This function inputs a GSVA matrix where rows are genes and columns are samples.
#' The function also requires two vectors in the same order as colnames group_var and condition_var.
#' It will then plot the gene colored by condition and faceted by group.
#'
#' @param gsva_matrix GSVA matrix data frame where the rows are pathway scores and columns are samples.
#' @param filter_pathway The pathway rowname to filter GSVA matrix data frame for plotting.
#' @param group_var The group level variable to facet the plot by, order should match GSVA matrix data frame samples.
#' @param condition_var The condition variable to color the plot by, order should match GSVA matrix data frame samples.
#' @param condition_levels The order the condition variable should have in the final plot.
#' @return prints a plot of a pathway score colored by condition variable and faceted by group variable
#' @export
plot_GSVA_pathway<-function(gsva_matrix,filter_pathway, group_var, condition_var,condition_levels){
  toplot<-reshape2::melt(gsva_matrix[row.names(gsva_matrix)== filter_pathway,])
  colnames(toplot)<-c("sample","GSVA_score")
  toplot$cellline<-group_var
  toplot$condition<-condition_var
  toplot$condition<-factor(toplot$condition,levels=condition_levels)
  pal=ggpubr::get_palette("npg",k = length(condition_levels))
  p<-ggpubr::ggboxplot(toplot,x="condition",y="GSVA_score",add="jitter",color="condition",palette = pal)+ggpubr::rotate_x_text(angle = 45)
  print(ggpubr::ggpar(p,legend = "right")+ggplot2::ggtitle(~cellline)+ggplot2::ggtitle(paste(toupper(gsub("_"," ",filter_pathway)))))
}

#' createheatmap_withkmeans: Plot a ComplexHeatmap with kmeans clustering
#'
#' This function requires a heatmat_object, which is a list of 3 objects.
#' The first is heatmap_matrix which is a matrix where rownames are genes and colnames are samples.
#' The second is condition_var which is the condition variable and order matches colnames.
#' The third is group_var which is a group variable and order matches colnames.
#' The function then prints and saves a ComplexHeatmap.
#' 
#' @param heatmat_object heatmat_object is a list of 3 objects, heatmap_matrix a matrix, condition_var a vector, and group_var a vector.
#' @param fileout an optional pdf filename for the file to save the heatmap (must end in .pdf extension).  Default is NA which does not save.
#' @param in_column_title A title for the heatmap
#' @param in_k The number of K for kmeans
#' @param heatmap_color_vector A color vector for the ComplexHeatmap- see ComplexHeatmap tutorial on how to create the color vector
#' @return returns and prints a ComplexHeatmap for the heatmap_object
#' @export
createheatmap_withkmeans<-function(heatmap_object,heatmap_color_vector, fileout=NA,in_column_title="",in_k=4){
  expressionvalues<-heatmap_object[["heatmap_plot"]]
  condition_var<-heatmap_object[["condition_plot"]]
  group_var<-heatmap_object[["group_plot"]]
  condition_var<-factor(condition_var,levels=unique(condition_var))
  ha = ComplexHeatmap::HeatmapAnnotation(
    condition = condition_var, 
    group=group_var,
    col = heatmap_color_vector)
  expression_in<-as.matrix(expressionvalues)
  expression_in<-expression_in[order(rowSums(expression_in),decreasing = T),]
  expression_plot<-expression_in
  expression_plot<-expression_plot[complete.cases(expression_plot),]
  p<-ComplexHeatmap::Heatmap(expression_plot,row_names_max_width = ComplexHeatmap::max_text_width(rownames(expression_plot),
    gp =  grid::gpar(fontsize = 8)),column_names_max_height = ComplexHeatmap::max_text_width(colnames(expression_plot),
    gp =  grid::gpar(fontsize = 9)),row_names_gp =  grid::gpar(fontsize =5),column_names_gp =  grid::gpar(fontsize = 10),
    row_km = in_k,name = "Z-scored",top_annotation = ha, cluster_columns = F, cluster_rows = T,
    column_title =in_column_title,column_split =group_var, heatmap_legend_param =list(by_col=T),
    show_row_names = T,show_column_names = F)
  if(is.na(fileout)==FALSE){
  pdf(fileout,width = 6,height = 7)
  print(p)
  dev.off()
  }
  print(p)
  return(p)
}


#' createheatmap: Plot a ComplexHeatmap object
#'
#' This function requires a heatmat_object, which is a list of 3 objects.
#' The first is heatmap_matrix which is a matrix where rownames are genes and colnames are samples.
#' The second is condition_var which is the condition variable and order matches colnames.
#' The third is group_var which is a group variable and order matches colnames.
#' The function then prints and saves a ComplexHeatmap.
#' 
#' @param heatmat_object heatmat_object is a list of 3 objects, heatmap_matrix a matrix, condition_var a vector, and group_var a vector.
#' @param fileout an optional pdf filename for the file to save the heatmap (must end in .pdf extension).  Default is NA which does not save.
#' @param in_column_title A title for the heatmap
#' @param heatmap_color_vector A color vector for the ComplexHeatmap- see ComplexHeatmap tutorial on how to create the color vector
#' @return returns and prints a ComplexHeatmap for the heatmap_object
#' @export
createheatmap<-function(heatmap_object,heatmap_color_vector, fileout=NA,in_column_title=""){
  expressionvalues<-heatmap_object[["heatmap_plot"]]
  condition_var<-heatmap_object[["condition_plot"]]
  group_var<-heatmap_object[["group_plot"]]
  condition_var<-factor(condition_var,levels=unique(condition_var))
  ha = ComplexHeatmap::HeatmapAnnotation(
    condition = condition_var, 
    group=group_var,
    col = heatmap_color_vector)
  expression_in<-as.matrix(expressionvalues)
  expression_in<-expression_in[order(rowSums(expression_in),decreasing = T),]
  expression_plot<-expression_in
  expression_plot<-expression_plot[complete.cases(expression_plot),]
  p<-ComplexHeatmap::Heatmap(expression_plot,row_names_max_width = ComplexHeatmap::max_text_width(rownames(expression_plot),
     gp =  grid::gpar(fontsize = 8)),column_names_max_height = ComplexHeatmap::max_text_width(colnames(expression_plot),
     gp =  grid::gpar(fontsize = 9)),row_names_gp =  grid::gpar(fontsize =5),column_names_gp =  grid::gpar(fontsize = 10),
     name = "Z-scored",top_annotation = ha, cluster_columns = F, cluster_rows = T,
     column_title =in_column_title,column_split =group_var, heatmap_legend_param =list(by_col=T),
     show_row_names = T,show_column_names = F)
  if(is.na(fileout)==FALSE){
    pdf(fileout,width = 6,height = 7)
    print(p)
    dev.off()
  }
  print(p)
  return(p)
}
#' pathway_dotplot: Plot a ClusterProfiler Dotplot pathway enrichment result
#'
#' This function requires an enrichment_genelist which is a list of significant genes (Hugo Gene Names)
#' to run pathway enrichment on. And a ClusterProfiler formatted pathway_set with Hugo Gene Names.
#' The function runs pathway enrichment using ClusterProfiler and returns pathway dotplot.
#' 
#' 
#' @param enrichment_genelist which is a list of significant genes (Hugo Gene Names) to perform pathway enrichment on.
#' @param pathway_set A ClusterProfiler formatted pathway set
#' @param intitle A title for the dotplot that is output
#' @param fileout  an optional pdf filename for the file to save the dotplot (must end in .pdf extension).  Default is NA which does not save.
#' @param number_pathways an optional number of pathways to display in dotoplot, default=15
#' @return Prints and saves a pathway enrichment dotplot using ClusterProfiler
#' @export
pathway_dotplot<-function(enrichment_genelist,pathway_set, intitle,fileout=NA, number_pathways=15){
  em <- clusterProfiler::enricher(enrichment_genelist, TERM2GENE=pathway_set)
  if(length(row.names(em[,]))>2){
    p<- clusterProfiler::dotplot(em, showCategory=number_pathways)+ggplot2::ggtitle(paste("Top ",number_pathways,": ",intitle,sep=""))+ggplot2::theme(text = ggplot2::element_text(size=10), axis.text.y=ggplot2::element_text(size=8))
    if(is.na(fileout)==FALSE){
    ggplot2::ggsave(fileout,p,height = 6,width = 8,units =  "in")
    }
    return(p)
  }
}

#' pathway_cnetplot: Plot a ClusterProfiler cnetplot pathway enrichment result
#'
#' This function requires an enrichment_genelist which is a list of significant genes (Hugo Gene Names)
#' to run pathway enrichment on. And a ClusterProfiler formatted pathway_set with Hugo Gene Names.
#' The function runs pathway enrichment using ClusterProfiler and returns pathway cnetplot
#' 
#' 
#' @param enrichment_genelist which is a list of significant genes (Hugo Gene Names) to perform pathway enrichment on.
#' @param pathway_set A ClusterProfiler formatted pathway set
#' @param fileout  An optional pdf filename for the file to save the cneptplot (must end in .pdf extension).  Default is NA which does not save.
#' @param number_pathways The number of pathways to display in cnetplot, default=10
#' @param intitle A title for the cnetplot that is output
#' @return Prints and saves a pathway enrichment cnetplot using ClusterProfiler
#' @export
pathway_cnetplot<-function(enrichment_genelist,pathway_set, fileout=NA,number_pathways=10, intitle){
  em <- clusterProfiler::enricher(enrichment_genelist, TERM2GENE=pathway_set)
  if(length(row.names(em[,]))>2){
    p<- clusterProfiler::cnetplot(em,showCategory = number_pathways)+ggplot2::ggtitle(paste("Top ",number_pathways,": ",intitle,sep=""))+ggplot2::theme(text = ggplot2::element_text(size=10), axis.text.y=ggplot2::element_text(size=8))
    if(is.na(fileout)==FALSE){
    ggplot2::ggsave(fileout,p,height = 6,width = 8,units =  "in")
    }
    return(p)
  }
}

#' gsea_ridgeplot: Plot a ClusterProfiler GSEA pathway enrichment result
#'
#' This function requires a gene_foldchange dataframe where column 1 is Hugo gene name and column 2 is log2FC.
#' The dataframe is used to run ClusterProfiler GSEA with a formatted pathway_set with Hugo Gene Names.
#' The function runs pathway enrichment using ClusterProfiler and returns pathway cnetplot
#' 
#' 
#' @param enrichment_genelist which is a list of significant genes (Hugo Gene Names) to perform pathway enrichment on.
#' @param pathway_set A ClusterProfiler formatted pathway set
#' @param intitle A title for the ridgeplot that is output
#' @param fileout  optional output prefix to save the gesea ridgeplot plot to file location. Default is NA.
#' @param number_pathways The number of pathways to display in ridgeplot, default=15
#' @return Returns GSEA pathway ridgeplot using ClusterProfiler
#' @export
gsea_ridgeplot<-function(gene_foldchange,pathway_set,intitle, fileout=NA,number_pathways=15){
  em <- clusterProfiler::GSEA(gene_foldchange, TERM2GENE=pathway_set)
  if(length(row.names(em[,]))>2){
    p <- clusterProfiler::ridgeplot(em, showCategory=number_pathways)+ggplot2::ggtitle(paste("Top",number_pathways,"pathways for",intitle))+ggplot2::theme(text = ggplot2::element_text(size=10), axis.text.y=ggplot2::element_text(size=8))+ggplot2::xlim(c(-3,3))
    print(p)
    if(is.na(fileout)==FALSE){
    ggplot2::ggsave(fileout,p,height = 10,width = 8,units =  "in")
    }
    return(p)
  }
}

#' create_PCA: Create a PCA plot from continuous data matrix for example a gene expression matrix. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the PCA plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @param group_shape an optional variable to set group_var to be the shape.  Default is FALSE.
#' @return Prints and optionally saves a PCA plot.
#' @export
create_PCA<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg",group_shape=FALSE){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  PCA_abundance_table <- prcomp(t(na.omit(abundance_table[variable_genes,])))
  PCA_res <- as.data.frame(PCA_abundance_table$x)
  PCA_res$condition<- condition_var
  PCA_res$group<-group_var
  PCA_res$sample<-row.names(PCA_res)
  if(group_shape==FALSE){
    p<-ggpubr::ggscatter(data = PCA_res,x="PC1",y="PC2",color="condition",palette = palettein,size=3)
    pout<-ggpubr::ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggplot2::ggtitle("PCA by treatment")
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
  } else{
    p<-ggpubr::ggscatter(data = PCA_res,x="PC1",y="PC2",color="condition",shape="group",palette = palettein,size=3)
    pout<-ggpubr::ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggplot2::ggtitle("PCA by treatment")
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
  }
  return(pout)
}

#' create_PCA_by_group: Create a PCA plot from continuous data matrix for example a gene expression matrix, with a separate PCA for each group. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.  The function will create a separate 
#' PCA fore each group variable.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the PCA plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @return Prints and optionally saves a PCA plot.
#' @export
create_PCA_by_group<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg"){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  pout<-list()
  for(group_sub in unique(group_var)){
    i=which(unique(group_var)%in%group_sub)
    PCA_abundance_table <- prcomp(t(na.omit(abundance_table[variable_genes,which(group_var%in%group_sub)])))
    PCA_res <- as.data.frame(PCA_abundance_table$x)
    PCA_res$condition<- condition_var[which(group_var%in%group_sub)]
    PCA_res$group<-group_sub
    PCA_res$sample<-row.names(PCA_res)
    p<-ggpubr::ggscatter(data = PCA_res,x="PC1",y="PC2",color="condition",palette = palettein,size=3)
    pout[[i]]<-ggpubr::ggpar(p,legend="right",font.main = 10,font.x = 10,font.y=10,font.legend = 8)+ggplot2::ggtitle(paste("PCA by treatment:",group_sub))
  }
  gout<-do.call(gridExtra::arrangeGrob,c(pout,ncol=2))
  if(is.na(fileout)==FALSE){
  ggsave(filename =fileout ,gout,width = 8,height=6)
  }
  return(gout)
}

#' create_PCA_auto: Create a PCA plot with percentage of PC1/2 from continuous data matrix for example a gene expression matrix. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the PCA plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @param group_shape an optional variable to set group_var to be the shape.  Default is FALSE.
#' @return Prints and optionally saves a PCA plot.
#' @export
create_PCA_auto<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg",group_shape=FALSE){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  PCA_abundance_table <- prcomp(t(na.omit(abundance_table[variable_genes,])))
  Loadings <- as.data.frame(PCA_abundance_table$rotation[,1:3])
  tabl <- Loadings[order(Loadings$PC1,decreasing = TRUE),]
  hm = cbind(gene = rownames(tabl), tabl)
  hmm = melt(hm, id = c("gene"))
  write_tsv(hm,paste("PC1_table.tsv",sep="_"))
  PCA_res <- as.data.frame(PCA_abundance_table$x)
  PCA_res$condition<- condition_var
  PCA_res$group<-group_var
  PCA_res$sample<-row.names(PCA_res)
  if(group_shape==FALSE){
    p<-autoplot(PCA_abundance_table,data=PCA_res,  colour = 'condition',palette = palettein,size=3)+
      theme_pubr()
    pout<-ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggtitle("PCA by treatment")
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
  } else{
    p<-autoplot(PCA_abundance_table,data=PCA_res,  colour = 'condition',palette = palettein,size=3,shape="group")+
      theme_pubr()
    pout<-ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggtitle("PCA by treatment")
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
    
  }
  return(pout)
}

#' create_PCA_auto_sample_label: Create a PCA plot with percentage of PC1/2 and sample labels from continuous data matrix for example a gene expression matrix. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the PCA plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @param group_shape an optional variable to set group_var to be the shape.  Default is FALSE.
#' @return Prints and optionally saves a PCA plot.
#' @export
create_PCA_auto_sample_label<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg",group_shape=FALSE){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  PCA_abundance_table <- prcomp(t(na.omit(abundance_table[variable_genes,])))
  Loadings <- as.data.frame(PCA_abundance_table$rotation[,1:3])
  tabl <- Loadings[order(Loadings$PC1,decreasing = TRUE),]
  hm = cbind(gene = rownames(tabl), tabl)
  hmm = melt(hm, id = c("gene"))
  write_tsv(hm,paste("PC1_table.tsv",sep="_"))

  PCA_res <- as.data.frame(PCA_abundance_table$x)
  PCA_res$condition<- condition_var
  PCA_res$group<-group_var
  PCA_res$sample<-row.names(PCA_res)
  if(group_shape==FALSE){
    p<-autoplot(PCA_abundance_table,data=PCA_res,  colour = 'condition',palette = palettein,size=3)+
      theme_pubr()
     pout<-ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggtitle("PCA by treatment")+  geom_text_repel(aes(label = sample))
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }  } else{
    p<-autoplot(PCA_abundance_table,data=PCA_res,  colour = 'condition',palette = palettein,size=3,shape="group")+
      theme_pubr()
    pout<-ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggtitle("PCA by treatment")+  geom_text_repel(aes(label = sample))
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }    
  }
  return(pout)
}


#' create_PCA_by_group_auto: Create a PCA plot with percentage of PC1/2 from continuous data matrix for example a gene expression matrix, with a separate PCA for each group. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.  The function will create a separate 
#' PCA fore each group variable.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the PCA plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @return Prints and optionally saves a PCA plot.
#' @export
create_PCA_by_group_auto<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg"){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  pout<-list()
  for(group_sub in unique(group)){
    i=which(unique(group)%in%group_sub)
    PCA_abundance_table <- prcomp(t(na.omit(abundance_table[variable_genes,which(group%in%group_sub)])))
    Loadings <- as.data.frame(PCA_abundance_table$rotation[,1:3]) 
    tabl <- Loadings[order(Loadings$PC1,decreasing = TRUE),]
    hm = cbind(gene = rownames(tabl), tabl)
    hmm = melt(hm, id = c("gene"))
    write_tsv(hm,paste("PCA1_table.tsv",sep="_"))
    PCA_res <- as.data.frame(PCA_abundance_table$x)
    PCA_res$condition<- condition_var[which(group%in%group_sub)]
    PCA_res$group<-group_sub
    PCA_res$sample<-row.names(PCA_res)
    p<-autoplot(PCA_abundance_table,data=PCA_res,  colour = 'condition',palette = palettein,size=3)+
      theme_pubr()
       pout[[i]]<-ggpar(p,legend="right",font.main = 10,font.x = 10,font.y=10,font.legend = 8)+ggtitle(paste("PCA by treatment:",group_sub))
  }
  gout<-do.call(arrangeGrob,pout)
  if(is.na(fileout)==FALSE){
    ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
  }  
  return(gout)
}

#' create_tSNE: Create a tSNE plot from continuous data matrix for example a gene expression matrix. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the tSNE plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @param group_shape an optional variable to set group_var to be the shape.  Default is FALSE.
#' @return Prints and optionally saves a tSNE plot.
#' @export
create_tSNE<-function(abundance_table,condition_var,group_var, fileout=NA, variance_filter=0.25,palettein = "npg",group_shape=FALSE){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  set.seed(9)
  tsne_model_1 = Rtsne::Rtsne(t(as.matrix(na.omit(abundance_table[variable_genes,]))), check_duplicates=FALSE, pca=TRUE, perplexity=2, theta=0.5, dims=2)
  d_tsne_1 = as.data.frame(tsne_model_1$Y)
  row.names(d_tsne_1)<-make.names(row.names(t(as.matrix(na.omit(abundance_table[variable_genes,])))),unique = T)
  d_tsne_1$condition <- condition_var
  d_tsne_1$group<-group_var
  d_tsne_1$sample<-row.names(d_tsne_1)
  if(group_shape==FALSE){
    p<-ggpubr::ggscatter(data = d_tsne_1,x="V1",y="V2",color="condition",palette = palettein,size=3)
    pout<-ggpubr::ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggplot2::ggtitle("tSNE by treatment")
    if(is.na(fileout)==FALSE){
    ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
  } else{
    p<-ggpubr::ggscatter(data = d_tsne_1,x="V1",y="V2",color="condition",shape="group",palette = palettein,size=3)
    pout<-ggpubr::ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggplot2::ggtitle("tSNE by treatment")
    if(is.na(fileout)==FALSE){
      ggplot2::ggsave(filename =fileout ,pout,width = 8,height=6)
    }
  }
  return(pout)
}

#' create_tSNE_by_group: Create a tSNE plot from continuous data matrix for example a gene expression matrix, with a separate tSNE for each group. 
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform principal component analysis.  The function will create a separate 
#' tSNE fore each group variable.
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the tSNE plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @param palettein an optional variable to define a palette the default is npg from ggpubr.
#' @return Prints and optionally saves a tSNE plot.
#' @export
create_tSNE_by_group<-function(abundance_table,condition_var,group_var, fileout=NA,variance_filter=0.25,palettein = "npg"){
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  set.seed(9)
  pout<-list()
  for(group_sub in unique(group)){
    i=which(unique(group)%in%group_sub)
    tsne_model_1 = Rtsne::Rtsne(t(as.matrix(na.omit(abundance_table[variable_genes,which(group%in%group_sub)]))), check_duplicates=FALSE, pca=TRUE, perplexity=2, theta=0.5, dims=2)
    d_tsne_1 = as.data.frame(tsne_model_1$Y)
    row.names(d_tsne_1)<-make.names(row.names(t(as.matrix(na.omit(abundance_table[variable_genes,which(group%in%group_sub)])))),unique = T)
    d_tsne_1$condition <- condition_var[which(group%in%group_sub)]
    d_tsne_1$group<-group_sub
    d_tsne_1$sample<-row.names(d_tsne_1)
    p<-ggpubr::ggscatter(data = d_tsne_1,x="V1",y="V2",color="condition",palette = palettein,size=3)
    pout[[i]]<-ggpubr::ggpar(p,legend="right",font.main = 16,font.x = 16,font.y=16,font.legend = 14)+ggplot2::ggtitle("tSNE by treatment")
  }
  gout<-do.call(gridExtra::arrangeGrob,c(pout,ncol=2))
  if(is.na(fileout)==FALSE){
  ggplot2::ggsave(filename =fileout ,gout,width = 8,height=6)
  }
  return(gout)
}


#' create_dendrogram: Function to conduct hierarchical clustering and to create dendogram.
#'
#' This function requires a continuous data matrix such as a gene expression matrix.
#' where the columns are samples and the rows are genes or transcripts. The function also takes
#' a conditions vector and a group variable vector.  The function will filter the variance_filter defined
#' least variable genes then perform hierarchical clustering using euclidean distance and ward.D method.  
#' 
#' 
#' @param abundance_table a continuous data matrix for example a gene expression matrix here the columns are samples and the rows are genes or transcripts.
#' @param condition_var The condition variable to color the plot by.
#' @param group_var The group level variable to can be used to optionally create a shape for points.
#' @param fileout an optional output prefix to save the dendogram plot to file location. Default is NA.
#' @param variance_filter an optional variance filter to change. Default is to remove lowest 0.25 (e.g. 25%)
#' @return Does not return an object. Instead Prints a dendogram plot to device.
#' @export
create_dendrogram<-function(abundance_table,group_var,condition_var, fileout=NA,variance_filter=0.25){
  twelve_cols<-c("#0084da","#8dff44","#00128e","#ffeb6a","#eb006d","#00c0e5","#ac2a00",
                 "#e2ffea","#481f00","#dfbeff","#db9400","#143a00")
  custom_palette<-c("#386cb0","#fdb462","#7fc97f","#ef3b2c","#662506","#a6cee3",
                    "#fb9a99","#984ea3","#ffff33","#3c2565","#7cda47","#6e3dc5",
                    "#d1d13e","#cf4fc6","#69db90","#d74277","#5a9439","#7776d4",
                    "#c5d17d","#933f79","#74dbcd","#dc4e33","#7ab2d2","#cf8f3c",
                    "#576389","#8c3928","#538c71","#d6787c","#5c2d0b","#cda0cf",
                    "#6a672c","#522a32","#3e402b","#b28977","#000000","#FF0000",
                    "#FF1493", "#f2aa79", "#331b00", "#d99100", "#593c00", "#a69553")
  variance_threshold<-quantile(apply(abundance_table,1,function(x){var(na.omit(x))}),variance_filter,na.rm = T)
  variable_genes<-which(apply(abundance_table,1,function(x){var(na.omit(x))})>variance_threshold)
  data_in<-t(na.omit(abundance_table[variable_genes,]))
  dend<- data_in %>% dist(method = "euclidean") %>% hclust(method ="ward.D") %>% as.dendrogram
  condition_var<-factor(condition_var)
  group_var<-factor(group_var)
  col_group_var<-twelve_cols[group_var]
  col_condition_var <- custom_palette[condition_var]
  dendextend::labels_colors(dend) <- col_condition_var[order.dendrogram(dend)]
  if(is.na(fileout)==FALSE){
    pdf(fileout,width = 6,height = 7)
    par(mar = c(16,4,2,2))
    plot(dend,main="Clustering by experimental values")
    dendextend::colored_bars(cbind( col_condition_var,col_group_var), dend, rowLabels = c("Treatment","Cell Line"))
    legend("topleft", legend = levels(condition_var), fill = custom_palette)
    legend("topright", legend = levels(group_var), fill = twelve_cols)
    dev.off()
  }
  par(mar = c(16,4,2,2))
  plot(dend,main="Clustering by experimental values")
  dendextend::colored_bars(cbind( col_condition_var,col_group_var), dend, rowLabels = c("Treatment","Cell Line"))
  legend("topleft", legend = levels(condition_var), fill = custom_palette)
  legend("topright", legend = levels(group_var), fill = twelve_cols)
}

#' create_volcano_plot: Function to create a volcano plot from a differential result.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create volcano plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create volcano plots of.
#' @param fileout an optional output prefix to save the volcano plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the volcano plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the volcano plot.  Default is two fold or 0.05.
#' @param label_top an optional variable to label a certain number of genes up and down.  Default is 25. 
#' @return Returns a list of volcano plots and prints to device the volcano plots listed in contrast list.
#' @export
create_volcano_plot<-function(results,contrastslist, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05,label_top=25){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("-"," vs ",gsub("_"," ",contrastslist[i])), " volcano plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    if(length(which(emphasize_up))>=1|length(which(emphasize_down))>=1){
      top_up<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_up))][1:label_top]
      top_down<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_down))][1:label_top]
      volcano_data$changing[emphasize_up]<-"up"
      volcano_data$changing[emphasize_down]<-"down"
      if(length(which(emphasize_up))>25){volcano_data$changing[row.names(volcano_data)%in%top_up&emphasize_up]<-"up"}
      if(length(which(emphasize_down))>25){volcano_data$changing[row.names(volcano_data)%in%top_down&emphasize_down]<-"down"}
      addlabels<-c(top_up,top_down)
      volcano_data<-volcano_data[,c("gene","plot_fc","minus_log10_FDR","changing")]
      volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down"))
      if("up"%in%volcano_data$changing&"down"%in%volcano_data$changing){
        custom.palette=c("grey","darkred","darkblue")
      } else if ("up"%in%volcano_data$changing){ 
        custom.palette=c("grey","darkred")
      } else if ("down"%in%volcano_data$changing){ custom.palette=c("grey","darkblue") } 
      p<-ggpubr::ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                   xlab="Log2FC",ylab="-log10 adj. p-value",title=title,
                   palette = custom.palette,label="gene",repel=T,label.select=addlabels,
                   font.label = c(8, "bold",color="black"),size=1,legend = "none",label.rectangle = F)+
        ggplot2::geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
        ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
        ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    } else{
      p<-ggpubr::ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                   xlab="fold change",ylab="-log10 adj. p-value",title=title,palette=c("grey","orangered"))+
        ggplot2::geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
        ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
        ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    }
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}

#' create_maplot: Function to create a MA plot from a differential result.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create MA plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create MA plots of.
#' @param fileout an optional output prefix to save the MA plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the MA plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the MA plot.  Default is two fold or 0.05.
#' @param label_top an optional variable to label a certain number of genes up and down.  Default is 25. 
#' @return Returns a list of MA plots and prints to device the MA plots listed in contrast list.
#' @export
create_maplot<-function(results,contrastslist, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05,label_top=25){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    avg_abundance_column=paste("AveExpr_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column,avg_abundance_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("-"," vs ",gsub("_"," ",contrastslist[i])), " MA plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    volcano_data$abundance<-as.numeric(as.character(volcano_data[,avg_abundance_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    if(length(which(emphasize_up))>=1|length(which(emphasize_down))>=1){
      top_up<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_up))][1:label_top]
      top_down<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_down))][1:label_top]
      volcano_data$changing[emphasize_up]<-"up"
      volcano_data$changing[emphasize_down]<-"down"
      if(length(which(emphasize_up))>label_top){volcano_data$changing[row.names(volcano_data)%in%top_up&emphasize_up]<-"up"}
      if(length(which(emphasize_down))>label_top){volcano_data$changing[row.names(volcano_data)%in%top_down&emphasize_down]<-"down"}
      addlabels<-as.character(na.omit(c(top_up,top_down)))
      volcano_data<-volcano_data[,c("gene","plot_fc","abundance","changing")]
      volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down"))
      if("up"%in%volcano_data$changing&"down"%in%volcano_data$changing){
        custom.palette=c("grey","darkred","darkblue")
      } else if ("up"%in%volcano_data$changing){ 
        custom.palette=c("grey","darkred")
      } else if ("down"%in%volcano_data$changing){ custom.palette=c("grey","darkblue") } 
      p<-ggpubr::ggscatter(volcano_data, x="abundance",y="plot_fc",color="changing",legend.title="Significant status:",
                   xlab="Avg. abundance",ylab="Log2FC",title=title,
                   palette = custom.palette,label="gene",repel=T,label.select=addlabels,
                   font.label = c(8, "bold",color="black"),size=1,legend = "none",label.rectangle = F)+
        ggplot2::geom_hline(yintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_hline(yintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
        ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    } else{
      p<-ggpubr::ggscatter(volcano_data,x="abundance",y="plot_fc" ,color="changing",legend.title="Significant status:",
                   xlab="Avg. abundance",ylab="Log2FC",title=title,palette=c("grey","orangered"))+
        ggplot2::geom_hline(yintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggplot2::geom_hline(yintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
        ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
        ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    }
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}

#' create_volcano_customlabs: Function to create a volcano plot from a differential result with custom labels.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create volcano plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create volcano plots of.
#' @param custom_labels_up A list of up direction genes to label if present in volcano plot.
#' @param custom_labels_down A list of down direction genes to label if present in volcano plot.
#' @param fileout an optional output prefix to save the volcano plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the volcano plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the volcano plot.  Default is two fold or 0.05.
#' @param label_top an optional variable to label a certain number of genes up and down.  Default is 25. 
#' @return Returns a list of volcano plots and prints to device the volcano plots listed in contrast list.
#' @export
create_volcano_customlabs<-function(results,contrastslist,custom_labels_up, custom_labels_down, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("-"," vs ",gsub("_"," ",contrastslist[i])), " volcano plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    volcano_data$changing[emphasize_up]<-"up"
    volcano_data$changing[emphasize_down]<-"down"
    volcano_data$changing[row.names(volcano_data)%in%custom_labels_up]<-"up"
    volcano_data$changing[row.names(volcano_data)%in%custom_labels_down]<-"down"
    volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down"))
    addlabels<-c(custom_labels_up,custom_labels_down)
    volcano_data<-volcano_data[,c("gene","plot_fc","minus_log10_FDR","changing")]
    p<-ggpubr::ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                 xlab="Log2FC",ylab="-log10 adj. p-value",title=title,
                 palette =  c("grey","darkred","darkblue"),label="gene",repel=T,label.select=addlabels,
                 font.label = c(10, "bold",color="black"),size=1,legend = "none",label.rectangle = T)+
      ggplot2::geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
      ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
      ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    ggpubr::ggsave(filename =fileout ,p,width = 7,height=7)
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}

#' create_maplot_customlabs: Function to create a MA plot from a differential result.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create MA plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create MA plots of.
#' @param custom_labels_up A list of up direction genes to label if present in MA plot.
#' @param custom_labels_down A list of down direction genes to label if present in MA plot.
#' @param fileout an optional output prefix to save the MA plot to file location. Default is NA.
#' @param fc_cuttoff an optional fold change cuttoff to mark the MA plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the MA plot.  Default is two fold or 0.05.
#' @param label_top an optional variable to label a certain number of genes up and down.  Default is 25. 
#' @return Returns a list of MA plots and prints to device the MA plots listed in contrast list.
#' @export
create_maplot_customlabs<-function(results,contrastslist,custom_labels_up, custom_labels_down,fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    avg_abundance_column=paste("AveExpr_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column,avg_abundance_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("_"," ",contrastslist[i]), " MA plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    volcano_data$abundance<-as.numeric(as.character(volcano_data[,avg_abundance_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    volcano_data$changing[emphasize_up]<-"up"
    volcano_data$changing[emphasize_down]<-"down"
    volcano_data$changing[row.names(volcano_data)%in%custom_labels_up]<-"up"
    volcano_data$changing[row.names(volcano_data)%in%custom_labels_down]<-"down"
    volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down","yes;up","yes;down"))
    addlabels<-c(custom_labels_up,custom_labels_down)
    volcano_data<-volcano_data[,c("gene","plot_fc","abundance","changing")]
    p<-ggpubr::ggscatter(volcano_data, x="abundance",y="plot_fc",color="changing",legend.title="Significant status:",
                 xlab="Avg. abundance",ylab="Log2FC",title=title,
                 palette = c("grey","darkred","darkblue"),label="gene",repel=T,label.select=addlabels,
                 font.label = c(8, "bold",color="black"),size=1,legend = "none",label.rectangle = F)+
      ggplot2::geom_hline(yintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_hline(yintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
      ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}

#' create_volcano_nolabs: Function to create a volcano plot from a differential result with no labels.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create volcano plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create volcano plots of.
#' @param fileout an optional output prefix to save the volcano plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the volcano plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the volcano plot.  Default is two fold or 0.05.
#' @return Returns a list of volcano plots and prints to device the volcano plots listed in contrast list.
#' @export
create_volcano_nolabs<-function(results,contrastslist, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("-"," vs ",gsub("_"," ",contrastslist[i])), " volcano plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    volcano_data$changing[emphasize_up]<-"up"
    volcano_data$changing[emphasize_down]<-"down"
    volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down"))
    volcano_data<-volcano_data[,c("gene","plot_fc","minus_log10_FDR","changing")]
    p<-ggpubr::ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                 xlab="Log2FC",ylab="-log10 adj. p-value",title=title,
                 palette =  c("grey","darkred","darkblue"),size=1,legend = "none")+
      ggplot2::geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
      ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
      ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    ggpubr::ggsave(filename =fileout ,p,width = 7,height=7)
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}

#' create_maplot_nolabs: Function to create a MA plot from a differential result.
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create MA plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create MA plots of.
#' @param fileout an optional output prefix to save the MA plot to file location. Default is NA.
#' @param fc_cuttoff an optional fold change cuttoff to mark the MA plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the MA plot.  Default is two fold or 0.05.
#' @return Returns a list of MA plots and prints to device the MA plots listed in contrast list.
#' @export
create_maplot_nolabs<-function(results,contrastslist,fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    avg_abundance_column=paste("AveExpr_",contrastslist[i],sep="")
    volcano_data<-results[,c(fold_change_column,fdr_column,avg_abundance_column)]
    row.names(volcano_data)<-row.names(results)
    volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
    title=paste(gsub("_"," ",contrastslist[i]), " MA plot",sep = "")
    volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
    volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
    volcano_data$abundance<-as.numeric(as.character(volcano_data[,avg_abundance_column]))
    emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
    volcano_data$changing<-"no"
    volcano_data$changing[emphasize_up]<-"up"
    volcano_data$changing[emphasize_down]<-"down"
    volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down","yes;up","yes;down"))
    volcano_data<-volcano_data[,c("gene","plot_fc","abundance","changing")]
    p<-ggpubr::ggscatter(volcano_data, x="abundance",y="plot_fc",color="changing",legend.title="Significant status:",
                 xlab="Avg. abundance",ylab="Log2FC",title=title,
                 palette = c("grey","darkred","darkblue"),size=1,legend = "none")+
      ggplot2::geom_hline(yintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggplot2::geom_hline(yintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      ggpubr::font("title", size = 14)+ggpubr::font("subtitle", size = 14)+ggpubr::font("xlab", size = 14)+ggpubr::font("ylab", size = 14)+
      ggpubr::font("xy.text", size = 14)+ggpubr::font("legend.title",size=14)+ggpubr::font("legend.text",size=14)
    if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}


#' create_volcano_plot_with_annot: Function to create a volcano plot from a differential result with number of up and down genes annotation
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create volcano plot.
#' 
#' 
#' @param results a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create volcano plots of.
#' @param fileout an optional output prefix to save the volcano plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the volcano plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the volcano plot.  Default is two fold or 0.05.
#' @param label_top an optional variable to label a certain number of genes up and down.  Default is 25. 
#' @return Returns a list of volcano plots and prints to device the volcano plots listed in contrast list.
#' @export
create_volcano_plot_with_annot<-function(results,contrastslist, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05,label_top=25){
for (i in 1:length(contrastslist)) {
  fold_change_column=paste("logFC_",contrastslist[i],sep="")
  fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
  volcano_data<-results[,c(fold_change_column,fdr_column)]
  row.names(volcano_data)<-row.names(results)
  volcano_data$minus_log10_FDR<- -log10(as.numeric(as.character(volcano_data[,fdr_column])))
  title=paste(gsub("_"," ",contrastslist[i]), " volcano plot;\n","FDR<",fdr_cuttoff," abs(log2FC)>",round(log2(fc_cuttoff),3),sep = "")
  volcano_data$gene<-make.names(row.names(volcano_data),unique=T)
  volcano_data$plot_fc<-as.numeric(as.character(volcano_data[,fold_change_column]))
  emphasize_up<-(volcano_data[,fold_change_column]>=log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
  emphasize_down<-(volcano_data[,fold_change_column]<= -log2(fc_cuttoff)&volcano_data[,fdr_column]<=fdr_cuttoff)
  volcano_data$changing<-"no"
  if(length(which(emphasize_up))>=1|length(which(emphasize_down))>=1){
    top_up<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_up))][1:label_top]
    top_down<-row.names(volcano_data)[intersect(order(volcano_data$minus_log10_FDR,decreasing = T),which(emphasize_down))][1:label_top]
    volcano_data$changing[emphasize_up]<-"up"
    volcano_data$changing[emphasize_down]<-"down"
    upnum<-paste(length(volcano_data$changing[volcano_data$changing=="up"])," Upregulated",sep="")
    downnum<-paste(length(volcano_data$changing[volcano_data$changing=="down"])," Downregulated",sep="")
    up_and_down_genes<-paste(upnum,downnum,sep="\n")
    if(length(which(emphasize_up))>25){volcano_data$changing[row.names(volcano_data)%in%top_up&emphasize_up]<-"up"}
    if(length(which(emphasize_down))>25){volcano_data$changing[row.names(volcano_data)%in%top_down&emphasize_down]<-"down"}
    addlabels<-c(top_up,top_down)
    volcano_data<-volcano_data[,c("gene","plot_fc","minus_log10_FDR","changing")]
    volcano_data$changing<-factor( volcano_data$changing,levels=c("no","up","down"))
    if("up"%in%volcano_data$changing&"down"%in%volcano_data$changing){
      custom.palette=c("grey","darkred","darkblue")
    } else if ("up"%in%volcano_data$changing){ 
      custom.palette=c("grey","darkred")
    } else if ("down"%in%volcano_data$changing){ custom.palette=c("grey","darkblue") } 
      p<-ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                 xlab="Log2FC",ylab="-log10 adj. p-value",title=title,
                 palette = custom.palette,label="gene",repel=T,label.select=addlabels,
                 font.label = c(8, "bold",color="black"),size=1,legend = "none",label.rectangle = F)+
      geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
      font("title", size = 14)+font("subtitle", size = 14)+font("xlab", size = 14)+font("ylab", size = 14)+
      font("xy.text", size = 14)+font("legend.title",size=14)+font("legend.text",size=14)+
        annotate(geom="text",x=Inf-0.5,y=Inf-0.5, hjust = 1, vjust = 1,label=up_and_down_genes,color="black")
      
  } else{
    p<-ggscatter(volcano_data, x="plot_fc",y="minus_log10_FDR",color="changing",legend.title="Significant status:",
                 xlab="fold change",ylab="-log10 adj. p-value",title=title,palette=c("grey","orangered"))+
      geom_vline(xintercept= - log2(fc_cuttoff),color="grey",linetype="dashed")+
      geom_vline(xintercept= log2(fc_cuttoff),color="grey",linetype="dashed")+
      geom_hline(yintercept= -log10(as.numeric(fdr_cuttoff)),color="grey",linetype="dashed")+
      font("title", size = 14)+font("subtitle", size = 14)+font("xlab", size = 14)+font("ylab", size = 14)+
      font("xy.text", size = 14)+font("legend.title",size=14)+font("legend.text",size=14)  
  }
  if(is.na(fileout)==FALSE){
      newfileout=paste(paste(fileout,gsub(" ","_",title),sep = "_"),".pdf",sep="")
      ggplot2::ggsave(filename =newfileout ,p,width = 7,height=7)
    }
  print(p)
}
}

#' create_pathway_barplot: Function to create a pathway barplot from a GSVA result
#'
#' This function requires a differential result with "logFC_" and "adj.P.Val_" columns for GSVA.
#' The function also takes a contrast list e.g. "logFC_Contrast1","adj.P.Val_Contrast1" and list is "Contrast1", "Contrast2"
#' for each contrast in the contrast list the fold change and adjusted p-value columns are extracted to create the pathway barplot.
#' 
#' 
#' @param gsva_result a results table with columns that begin with "logFC_" and "adj.P.Val_"
#' @param contrastslist A list of contrasts to search the "logFC_" and "adj.P.Val_" to create MA plots of.
#' @param fileout an optional output prefix to save the MA plot to file location. Default is NA. Example prefix is "./results/ProjectA"
#' @param fc_cuttoff an optional fold change cuttoff to mark the MA plot.  Default is two fold or 2.
#' @param fdr_cuttoff an optional fdr cuttoff to mark the MA plot.  Default is two fold or 0.05.
#' @param show_n an optional variable to label a certain number of genes up and down.  Default is 10. 
#' @return Returns a list of pathway barplots and prints to device the pathway barplots listed in contrast list.
#' @export
create_pathway_barplot<-function(gsva_result,contrastslist, fileout=NA,fc_cuttoff=2,fdr_cuttoff=0.05,show_n=10){
  output_list=list()
  for (i in 1:length(contrastslist)) {
    fold_change_column=paste("logFC_",contrastslist[i],sep="")
    fdr_column=paste("adj.P.Val_",contrastslist[i],sep="")
    gsva_bar_data<-gsva_result[,c(fold_change_column,fdr_column)]
    gsva_bar_data<-data.frame("Pathway"=as.character(row.names(gsva_result)),"LogFC"=gsva_result[,fold_change_column],
                              "FDR"=gsva_result[,fdr_column])
    gsva_bar_data<-gsva_bar_data[order(gsva_bar_data$FDR,decreasing=F),]
    gsva_bar_data<-rbind(head(gsva_bar_data[gsva_bar_data$LogFC>log2(fc_cuttoff),],n=show_n),head(gsva_bar_data[gsva_bar_data$LogFC< - log2(fc_cuttoff),],n=show_n))
    gsva_bar_data<-gsva_bar_data[order(gsva_bar_data$LogFC,decreasing=F),]
    title=paste(contrastslist[i])
    p<-ggpubr::ggbarplot(gsva_bar_data, x="Pathway",y="LogFC",fill="FDR",legend.title="FDR value:",orientation = "horiz",
                 xlab="Pathway",ylab="Log2 fold change",title=paste("GSVA:",title))+ggplot2::scale_fill_viridis_c()
    p<-ggpubr::ggpar(p,legend = "right",font.ytickslab=c(10, "bold"))
    if(is.na(fileout)==FALSE){
      ggpubr::ggsave(filename =fileout ,p,width = 7,height=7)
    }
    output_list[[title]] <- p
    print(p)
  }
  return(output_list)
}
