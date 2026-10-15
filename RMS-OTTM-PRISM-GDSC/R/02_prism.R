# Primary 24Q2 LFC effect screening; inferential statistics only from model-level values.
classify_prism <- function(x,cfg) {
 x$RMS_vs_NotRMS_diff<-x$RMS_mean_log2FC-x$NonRMS_mean_log2FC
 x$is_core_qualified<-is.finite(x$RMS_mean_log2FC)&is.finite(x$NonRMS_mean_log2FC)&x$RMS_mean_log2FC<0&x$RMS_vs_NotRMS_diff<cfg$delta_cut
 x$candidate_level<-"Non-Candidate"
 x$candidate_level[x$is_core_qualified]<-"Other Candidate"
 x$candidate_level[x$is_core_qualified & x$RMS_mean_log2FC<cfg$extended_cut]<-"Extended Candidate"
 x$candidate_level[x$is_core_qualified & x$RMS_mean_log2FC<cfg$core_cut]<-"Core Candidate"
 x$candidate_level[!is.finite(x$RMS_mean_log2FC)|!is.finite(x$NonRMS_mean_log2FC)]<-"Missing Data"
 x$sensitivity_strength<-abs(x$RMS_mean_log2FC) # Retain historical visual size; positive LFC is not inhibition.
 x$relative_selectivity<- -x$RMS_vs_NotRMS_diff
 x$legacy_nonRMS_gt_minus2<-is.finite(x$RMS_mean_log2FC)&is.finite(x$NonRMS_mean_log2FC)&x$RMS_mean_log2FC< -3&x$NonRMS_mean_log2FC> -2
 x
}
match_features <- function(features,dict,matched,out) {
 selected<-dict[dict$compound_key%in%matched$compound_key,,drop=FALSE];rows<-list();amb<-list()
 for(f in features) {
  ids<-brd_full(f);h<-which(vapply(selected$IDs,function(x) length(ids)>0&&any(ids%in%brd_full(x)),logical(1)))
  method<-"Exact_full_ID"
  # An unadorned exact compound name is accepted for a portal mean table; matrix path still requires exact ID.
  if(!length(h) && !length(ids)) {h<-which(selected$compound_key==key(f));method<-"Exact_name"}
  if(length(h)>1) {amb[[length(amb)+1]]<-data.frame(compound_sample=f,compound_key=selected$compound_key[h]);next}
  if(length(h)==1) rows[[length(rows)+1]]<-data.frame(compound_sample=f,compound_key=selected$compound_key[h],compound_name=selected$compound_name[h],feature_match_type=method)
 }
 if(length(amb)) {export(do.call(rbind,amb),file.path(out,"ambiguous_feature_mapping.csv"));stop("Ambiguous PRISM feature IDs")}
 if(!length(rows)) stop("No exact candidate features in PRISM input; inspect full IDs and metadata")
 unique(do.call(rbind,rows))
}
raw_prism <- function(cfg,dict,matched,out) {
 pc<-cfg$prism
 meta<-rename_by_map(read_table(pc$cell_metadata_file),pc$cell_columns,"cell metadata")
 required(meta,c("cell_id","depmap_id","group"),"cell metadata")
 meta$cell_id<-text0(meta$cell_id);meta$depmap_id<-text0(meta$depmap_id);meta$group<-text0(meta$group)
 check_unique(meta$cell_id,"cell_id");if(any(!meta$group%in%c("RMS","NonRMS","Exclude"))) stop("group must be RMS/NonRMS/Exclude")
 check_unique(unique(meta$depmap_id),"depmap_id")
 if(any(vapply(split(meta$group,meta$depmap_id),function(x) length(unique(x))>1,logical(1)))) stop("Conflicting group assignments for a DepMap model")
 export(meta,file.path(out,"PRISM_input_cell_metadata.csv"))
 x<-read_table(pc$lfc_file)
 if(pc$format=="long") {
  x<-rename_by_map(x,pc$long_columns,"long LFC");required(x,c("compound_sample","cell_id","LFC"),"long LFC")
  vals<-x[,c("compound_sample","cell_id","LFC")];vals$LFC<-number(vals$LFC,"LFC")
 } else {
  idcol<-pc$matrix_id_column;required(x,idcol,"wide LFC")
  ids<-text0(x[[idcol]]); check_unique(ids,"matrix IDs"); other<-setdiff(names(x),idcol)
  orient<-pc$format
  if(orient=="auto") {
   nr<-sum(ids%in%meta$cell_id);nc<-sum(other%in%meta$cell_id)
   if((nr>0)==(nc>0)) stop("Cannot uniquely infer matrix orientation; choose compounds_by_cells or cells_by_compounds")
   orient<-if(nc>0) "compounds_by_cells" else "cells_by_compounds"
  }
  if(orient=="compounds_by_cells") {
   features<-ids;mapping<-match_features(features,dict,matched,out); keep<-match(mapping$compound_sample,ids)
   cells<-intersect(other,meta$cell_id);if(!length(cells)) stop("No exact cell metadata matches")
   z<-as.matrix(x[keep,cells,drop=FALSE]); vals<-data.frame(compound_sample=rep(ids[keep],times=length(cells)),cell_id=rep(cells,each=length(keep)),LFC=number(as.vector(z),"LFC"))
  } else if(orient=="cells_by_compounds") {
   mapping<-match_features(other,dict,matched,out);cells<-which(ids%in%meta$cell_id);if(!length(cells)) stop("No exact cells")
   fs<-mapping$compound_sample;z<-as.matrix(x[cells,fs,drop=FALSE]);vals<-data.frame(compound_sample=rep(fs,each=length(cells)),cell_id=rep(ids[cells],times=length(fs)),LFC=number(as.vector(z),"LFC"))
  } else stop("Unsupported prism format")
 }
 mapping<-match_features(unique(vals$compound_sample),dict,matched,out)
 if(any(mapping$feature_match_type!="Exact_full_ID")) stop("Raw LFC extraction requires exact full treatment IDs from compound list")
 export(mapping,file.path(out,"PRISM_exact_feature_mapping.csv"))
 vals<-merge(vals,mapping,by="compound_sample",sort=FALSE)
 unknown<-vals[!vals$cell_id%in%meta$cell_id,,drop=FALSE]; export(unknown,file.path(out,"PRISM_unannotated_cells.csv"))
 vals<-merge(vals,meta[,c("cell_id","depmap_id","group")],by="cell_id",sort=FALSE)
 vals<-vals[vals$group!="Exclude",,drop=FALSE]
 if(!nrow(vals)) stop("No included PRISM values")
 # Multiple profiles of the same model are averaged once per treatment feature, before testing.
 g<-interaction(vals$compound_sample,vals$depmap_id,drop=TRUE)
 model<-do.call(rbind,lapply(split(seq_len(nrow(vals)),g),function(i) data.frame(compound_sample=vals$compound_sample[i[1]],compound_key=vals$compound_key[i[1]],compound_name=vals$compound_name[i[1]],depmap_id=vals$depmap_id[i[1]],group=vals$group[i[1]],LFC=finite_mean(vals$LFC[i]),n_input_values=length(i))))
 export(model,file.path(out,"PRISM_model_level_LFC.csv"))
 result<-lapply(split(seq_len(nrow(model)),model$compound_sample),function(i) {
  z<-model[i,];a<-z$LFC[z$group=="RMS"&is.finite(z$LFC)];b<-z$LFC[z$group=="NonRMS"&is.finite(z$LFC)]
  p<-if(length(a)>=pc$min_rms_n&&length(b)>=pc$min_nonrms_n) tryCatch(wilcox.test(a,b,alternative="two.sided",exact=FALSE)$p.value,error=function(e) NA_real_) else NA_real_
  data.frame(compound_sample=z$compound_sample[1],compound_key=z$compound_key[1],compound_name=z$compound_name[1],RMS_mean_log2FC=finite_mean(a),NonRMS_mean_log2FC=finite_mean(b),RMS_n=length(a),NonRMS_n=length(b),RMS_median_LFC=qfinite(a,.5),NonRMS_median_LFC=qfinite(b,.5),p_value=p)
 })
 s<-do.call(rbind,result);s$BH_FDR<-p.adjust(s$p_value,"BH");s$statistics_source<-"Model-level two-sided Wilcoxon; BH across eligible features";s
}
run_prism <- function(cfg,dict,matched,out) {
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 if(cfg$prism$mode=="raw") s<-raw_prism(cfg,dict,matched,out) else if(cfg$prism$mode=="summary") {
  s<-rename_by_map(read_table(cfg$prism$summary_file),cfg$prism$summary_columns,"portal summary")
  required(s,c("compound_sample","RMS_mean_log2FC","NonRMS_mean_log2FC"),"portal summary")
  s$compound_sample<-text0(s$compound_sample); check_unique(s$compound_sample,"compound_sample in mean table")
  for(n in c("RMS_mean_log2FC","NonRMS_mean_log2FC")) s[[n]]<-number(s[[n]],n)
  m<-match_features(s$compound_sample,dict,matched,out);export(m,file.path(out,"PRISM_summary_feature_mapping.csv"))
  export(s[!s$compound_sample%in%m$compound_sample,,drop=FALSE],file.path(out,"PRISM_unmatched_summary_rows.csv"))
  s<-merge(s,m,by="compound_sample",sort=FALSE)
  # Group counts supplied in config describe the portal query, not per-feature nonmissing coverage.
  s$RMS_n<-NA_integer_;s$NonRMS_n<-NA_integer_;s$p_value<-NA_real_;s$BH_FDR<-NA_real_
  s$statistics_source<-"Imported group means only; no inferential statistics"
 } else stop("prism mode must be summary or raw")
 s<-classify_prism(s,cfg$prism)
 s$low_coverage<-ifelse(is.na(s$RMS_n)|is.na(s$NonRMS_n),NA,s$RMS_n<cfg$prism$min_rms_n|s$NonRMS_n<cfg$prism$min_nonrms_n)
 s$FDR_supported_candidate<-!is.na(s$BH_FDR)&s$BH_FDR<cfg$prism$fdr_cut&s$is_core_qualified&!s$low_coverage
 export(s,file.path(out,"PRISM_RMS_nonRMS_all_drugs_classified.csv"));export(s[s$is_core_qualified,,drop=FALSE],file.path(out,"PRISM_core_extended_candidates.csv"))
 export(as.data.frame(table(s$candidate_level)),file.path(out,"PRISM_candidate_level_counts.csv"))
 check_expected(nrow(s),cfg$prism$expected_features,"PRISM analyzed features",file.path(out,"PRISM_expected_features.csv"))
 plot_prism(s,cfg,out); s
}
