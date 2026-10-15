save_both <- function(p,path,cfg,w=8,h=6) {
 need("ggplot2");ggplot2::ggsave(paste0(path,".png"),p,width=w,height=h,dpi=cfg$plots$dpi,bg="white")
 ggplot2::ggsave(paste0(path,".pdf"),p,width=w,height=h,device=grDevices::cairo_pdf,bg="white")
}
thesis_theme <- function(cfg) {
 ggplot2::theme_bw(base_size=cfg$plots$base_size,base_family=cfg$plots$font)+ggplot2::theme(
 panel.grid.major=ggplot2::element_line(color="#E5E5E5",linewidth=.4),panel.grid.minor=ggplot2::element_blank(),
 axis.text=ggplot2::element_text(color="black"),axis.title=ggplot2::element_text(color="black",face="bold"),
 plot.title=ggplot2::element_text(face="bold",hjust=.5,color="black"),plot.subtitle=ggplot2::element_text(hjust=.5,color="black"),
 legend.title=ggplot2::element_text(face="bold",color="black"),legend.text=ggplot2::element_text(color="black"))
}
plot_target_categories <- function(x,cfg,out) {
 d<-as.data.frame(table(factor(x$availability_category,levels=c("Approved","Clinical","Reported","Unknown","No_link_in_export"))))
 names(d)<-c("category","n");p<-ggplot2::ggplot(d,ggplot2::aes(category,n,fill=category))+ggplot2::geom_col(width=.7)+ggplot2::geom_text(ggplot2::aes(label=n),vjust=-.4)+ggplot2::labs(x=NULL,y="Number of targets",title="OTTM target availability in supplied export")+thesis_theme(cfg)+ggplot2::theme(legend.position="none",axis.text.x=ggplot2::element_text(angle=25,hjust=1))
 save_both(p,file.path(out,"OTTM_target_availability"),cfg,9,5)
}
plot_prism <- function(s,cfg,out) {
 need("ggrepel");d<-s[is.finite(s$RMS_mean_log2FC)&is.finite(s$NonRMS_mean_log2FC),,drop=FALSE];if(!nrow(d)) stop("No finite PRISM mean pairs")
 d$highlight<-ifelse(d$RMS_mean_log2FC<=cfg$prism$highlight_rms_max&d$NonRMS_mean_log2FC<=cfg$prism$highlight_nonrms_max&d$relative_selectivity>=cfg$prism$highlight_delta_min,"Highlight","All")
 label<-d[key(d$compound_name)%in%key(cfg$plots$label_drugs),,drop=FALSE]
 export(d,file.path(out,"DepMap_style_scatter_plotdata.csv"))
 p<-ggplot2::ggplot(d,ggplot2::aes(RMS_mean_log2FC,NonRMS_mean_log2FC))+ggplot2::geom_point(ggplot2::aes(color=highlight),size=4,alpha=.8)+
 ggplot2::geom_hline(yintercept=0,linetype="dashed",color="grey30",linewidth=.75)+ggplot2::geom_vline(xintercept=0,linetype="dashed",color="grey30",linewidth=.75)+ggplot2::geom_abline(slope=1,intercept=0,linetype="dashed",color="grey30",linewidth=.75)+
 ggrepel::geom_text_repel(data=label,ggplot2::aes(label=compound_name),size=4,color="black",seed=cfg$seed,max.overlaps=Inf)+ggplot2::scale_color_manual(values=c(All="#6A6BD1",Highlight="#3F46A8"))+
 ggplot2::labs(title="RMS versus non-RMS drug sensitivity",subtitle=cfg$prism$release,x="Mean log2 fold change of RMS models",y="Mean log2 fold change of non-RMS models",color=NULL)+thesis_theme(cfg)+ggplot2::theme(panel.grid=ggplot2::element_blank())
 save_both(p,file.path(out,"DepMap_style_RMS_vs_nonRMS_meanLFC"),cfg,10,8)
 cols<-c("Core Candidate"="#E41A1C","Extended Candidate"="#FF7F00","Other Candidate"="#756BB1","Non-Candidate"="#999999")
 label<-d[d$candidate_level%in%c("Core Candidate","Extended Candidate"),,drop=FALSE]
 p2<-ggplot2::ggplot(d,ggplot2::aes(RMS_vs_NotRMS_diff,RMS_mean_log2FC))+ggplot2::geom_point(ggplot2::aes(color=candidate_level,size=sensitivity_strength),alpha=.8)+
 ggplot2::geom_vline(xintercept=cfg$prism$delta_cut,linetype="dashed",linewidth=.75)+ggplot2::geom_hline(yintercept=0,linetype="dashed",linewidth=.75)+ggplot2::geom_hline(yintercept=cfg$prism$core_cut,color="#E41A1C",linewidth=.8)+
 ggrepel::geom_text_repel(data=label,ggplot2::aes(label=compound_name),seed=cfg$seed,size=4,color="black",max.overlaps=Inf)+ggplot2::scale_color_manual(values=cols)+ggplot2::scale_size_continuous(range=c(2,6),breaks=c(1,2,3))+
 ggplot2::labs(title="RMS Drug Specificity vs Sensitivity",x="RMS mean LFC - non-RMS mean LFC (lower = more RMS-selective)",y="RMS mean LFC (lower = more sensitive)",color="Candidate Level",size="Absolute mean LFC")+thesis_theme(cfg)+ggplot2::theme(legend.position="bottom")
 export(d,file.path(out,"RMS_Specificity_vs_Sensitivity_plotdata.csv"));save_both(p2,file.path(out,"RMS_Specificity_vs_Sensitivity"),cfg,12,9)
}
plot_gdsc_two <- function(dat,cfg,out) {
 for(metric in c("IC50_uM","AUC_use")) {
  d<-dat[is.finite(dat[[metric]]),,drop=FALSE];if(metric=="IC50_uM")d<-d[d[[metric]]>0,,drop=FALSE]
  if(!nrow(d)) stop("No valid GDSC observations for ",metric)
  med<-tapply(d[[metric]],d$DRUG_NAME,median);d$DRUG_NAME<-factor(d$DRUG_NAME,levels=names(sort(med)))
  d$value<-d[[metric]];d$highlight<-ifelse(key(d$DRUG_NAME)==key("CUDC-101"),"CUDC-101","Other drugs")
  p<-ggplot2::ggplot(d,ggplot2::aes(DRUG_NAME,value,fill=highlight))+ggplot2::geom_boxplot(outlier.shape=NA,width=.65,color="black")+
    ggplot2::geom_point(ggplot2::aes(color=highlight),position=ggplot2::position_jitter(width=.15,height=0,seed=cfg$seed),size=2,alpha=.8)+
    ggplot2::scale_fill_manual(values=c("CUDC-101"="#D73027","Other drugs"="#D9D9D9"))+ggplot2::scale_color_manual(values=c("CUDC-101"="#D73027","Other drugs"="#7F7F7F"))+
    ggplot2::labs(title=if(metric=="IC50_uM")"Comparison of IC50 across RMS cell lines" else "Comparison of AUC across RMS cell lines",subtitle="GDSC: CUDC-101 versus EGFR/ERBB2-related drugs",x=NULL,y=if(metric=="IC50_uM")"IC50 (uM, log scale)" else "AUC",fill=NULL,color=NULL)+ggplot2::coord_flip()+thesis_theme(cfg)
  if(metric=="IC50_uM") p<-p+ggplot2::scale_y_log10(labels=scales::label_number(accuracy=.1))
  name<-if(metric=="IC50_uM")"Fig1_IC50_boxplot_total_RMS" else "Fig2_AUC_boxplot_total_RMS"
  export(d,file.path(out,paste0(name,"_plotdata.csv")));save_both(p,file.path(out,name),cfg,8.8,6)
 }
}
