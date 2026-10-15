# Only the two explicitly selected total-RMS boxplots are produced.
# Uses the source script's published-first IC50, auc-first AUC, and broad ERBB regex.
metric_cleanup <- function(x,cfg) {
 for(n in c("IC50_PUBLISHED","AUC_PUBLISHED","auc","log2.ic50")) {if(!n%in%names(x))x[[n]]<-NA_real_;x[[n]]<-number(x[[n]],n)}
 if(!cfg$published_ic50_unit %in% c("uM","nM","M")||!cfg$log2_ic50_unit%in%c("uM","nM","M")) stop("Explicit GDSC IC50 unit required: uM/nM/M")
 mult<-c(uM=1,nM=.001,M=1e6)
 a<-x$IC50_PUBLISHED*mult[cfg$published_ic50_unit];b<-2^x$log2.ic50*mult[cfg$log2_ic50_unit]
 x$IC50_source<-ifelse(!is.na(a),"IC50_PUBLISHED",ifelse(cfg$allow_log2_fallback & !is.na(b),"2^log2.ic50","missing"))
 x$IC50_before_filter<-ifelse(!is.na(a),a,if(cfg$allow_log2_fallback)b else NA_real_)
 x$IC50_uM<-x$IC50_before_filter
 x$IC50_exclusion<-ifelse(is.na(x$IC50_uM),"missing",ifelse(!is.finite(x$IC50_uM)|x$IC50_uM<=0,"invalid_nonpositive_or_nonfinite",ifelse(x$IC50_uM>cfg$max_ic50_uM,"above_historical_cap","included")))
 x$IC50_uM[x$IC50_exclusion!="included"]<-NA_real_
 x$AUC_source<-ifelse(!is.na(x$auc),"auc",ifelse(!is.na(x$AUC_PUBLISHED),"AUC_PUBLISHED","missing"))
 x$AUC_use<-ifelse(!is.na(x$auc),x$auc,x$AUC_PUBLISHED);x$AUC_use[!is.finite(x$AUC_use)]<-NA_real_
 x
}
gdsc_brd_map <- function(dict,cfg,out) {
 bases<-unique(unlist(lapply(dict$IDs,brd_base)));rows<-list();conflicts<-list()
 for(b in bases) {
  h<-which(vapply(dict$IDs,function(x)b%in%brd_base(x),logical(1)))
  if(length(h)>1)conflicts[[length(conflicts)+1]]<-data.frame(BROAD_ID=b,compound_name=dict$compound_name[h],target_info=dict$target_info[h])
  # All annotations retained. Never silently take first row of a BROAD_ID join.
  rows[[length(rows)+1]]<-data.frame(BROAD_ID=b,cmpd_drug_name=unique_text(dict$compound_name[h]),target_info=unique_text(dict$target_info[h]),moa_info=unique_text(dict$MOA[h]),synonym_info=unique_text(dict$Synonyms[h]))
 }
 if(length(conflicts)) {
  export(do.call(rbind,conflicts),file.path(out,"Compound_BROADID_collisions.csv"))
  if(cfg$annotation_collision_policy=="error")stop("Multiple compound identities for a GDSC BROAD_ID; inspect collision table; curated annotations or explicit union required")
  if(cfg$annotation_collision_policy!="union")stop("Unknown annotation collision policy")
 }
 if(!length(rows))stop("No BROAD_ID annotations in compound list")
 do.call(rbind,rows)
}
run_gdsc <- function(cfg,dict,out) {
 dir.create(out,recursive=TRUE,showWarnings=FALSE);gc<-cfg$gdsc
 if(gc$mode=="parameter_table") {
  d<-read_table(gc$parameter_file);required(d,c("DRUG_NAME","depmap_id","IC50_uM","AUC_use"),"original GDSC parameter table")
  for(n in c("IC50_uM","AUC_use")) d[[n]]<-number(d[[n]],n)
  d$IC50_before_filter<-d$IC50_uM;d$IC50_exclusion<-ifelse(is.finite(d$IC50_uM)&d$IC50_uM>0&d$IC50_uM<=gc$max_ic50_uM,"included","invalid_or_above_cap")
  d$IC50_uM[d$IC50_exclusion!="included"]<-NA_real_;d$AUC_use[!is.finite(d$AUC_use)]<-NA_real_
 } else if(gc$mode=="raw") {
  ref<-rename_by_map(read_table(gc$rms_reference_file),gc$rms_columns,"RMS reference");required(ref,c("depmap_id","cell_name","subtype"),"RMS reference")
  ref$depmap_id<-text0(ref$depmap_id);check_unique(ref$depmap_id,"RMS reference depmap_id")
  ref$subtype<-toupper(text0(ref$subtype));ref$subtype[ref$subtype=="ALVEOLAR"]<-"ARMS";ref$subtype[ref$subtype=="EMBRYONAL"]<-"ERMS"
  if(any(!ref$subtype%in%c("ARMS","ERMS")))stop("RMS reference subtype must be ARMS/ERMS")
  export(ref,file.path(out,"RMS_reference_table_cleaned.csv"))
  dose<-read_table(gc$dose_file);required(dose,c("DATASET","DRUG_ID","ARXSPAN_ID","DRUG_NAME","BROAD_ID"),"sanger-dose-response")
  if(!any(c("IC50_PUBLISHED","log2.ic50")%in%names(dose)))stop("No IC50 columns")
  if(!any(c("auc","AUC_PUBLISHED")%in%names(dose)))stop("No AUC columns")
  dose$depmap_id<-text0(dose$ARXSPAN_ID);dose$DRUG_NAME<-text0(dose$DRUG_NAME)
  if(!is.null(gc$dataset_filter)) dose<-dose[dose$DATASET%in%gc$dataset_filter,,drop=FALSE]
  dose$BROAD_ID<-vapply(dose$BROAD_ID,function(x){b<-brd_base(x);if(length(b)>1)stop("Multiple BROAD_IDs in one GDSC row");if(length(b))b else ""},character(1))
  ann<-gdsc_brd_map(dict,gc,out);export(ann,file.path(out,"Compound_list_cleaned_from_IDs.csv"))
  dose<-merge(dose,ann,by="BROAD_ID",all.x=TRUE,sort=FALSE)
  export(dose[dose$depmap_id%in%ref$depmap_id&is.na(dose$target_info),,drop=FALSE],file.path(out,"GDSC_RMS_unmatched_compound_annotations.csv"))
  rms<-merge(dose,ref[,c("depmap_id","cell_name","subtype")],by="depmap_id",sort=FALSE)
  if(!nrow(rms))stop("No exact RMS DepMap ID matches in GDSC")
  search<-toupper(paste(text0(rms$target_info),text0(rms$moa_info),text0(rms$synonym_info),sep=" | "))
  rms$is_focus<-key(rms$DRUG_NAME)==key("CUDC-101");rms$is_egfr_erbb2<-grepl(gc$target_regex,search,perl=TRUE)
  drugs<-unique(rms[rms$is_focus|rms$is_egfr_erbb2,c("DRUG_NAME","DRUG_ID","BROAD_ID","target_info","moa_info","synonym_info"),drop=FALSE])
  export(drugs,file.path(out,"Candidate_drugs_GDSC_by_BROADID_match.csv"))
  # Source script included every RMS row of each selected name, retaining per-dataset observations.
  d<-rms[key(rms$DRUG_NAME)%in%key(drugs$DRUG_NAME),,drop=FALSE];d<-metric_cleanup(d,gc)
 } else stop("gdsc mode must be raw or parameter_table")
 if(!nrow(d)) stop("No GDSC comparator rows")
 d$depmap_id<-text0(d$depmap_id);d$DRUG_NAME<-text0(d$DRUG_NAME)
 if(any(!nzchar(d$depmap_id))||any(!nzchar(d$DRUG_NAME)))stop("Empty GDSC model or drug identifiers")
 if(!any(key(d$DRUG_NAME)==key("CUDC-101")))warning("No CUDC-101 in selected GDSC data; no synthetic values added")
 # Exact duplicate rows removed; conflicting repeated fits do not silently expand boxplots.
 d<-unique(d);ids<-intersect(c("DATASET","DRUG_ID","depmap_id"),names(d));if(length(ids)<3)ids<-c("DRUG_NAME","depmap_id")
 rowkey<-do.call(paste,c(d[ids],sep="\r"));dups<-duplicated(rowkey)|duplicated(rowkey,fromLast=TRUE)
 export(d[dups,,drop=FALSE],file.path(out,"GDSC_duplicate_fit_rows.csv"))
 if(any(dups)&&gc$duplicate_policy=="error")stop("Repeated GDSC fit observations; review duplicate table or explicitly choose keep_rows for source-script fidelity")
 if(!gc$duplicate_policy%in%c("error","keep_rows"))stop("Unsupported GDSC duplicate policy")
 export(d,file.path(out,"GDSC_RMS_parameter_table.csv"))
 export(d[d$IC50_exclusion!="included",,drop=FALSE],file.path(out,"GDSC_IC50_excluded_observations.csv"))
 sum<-do.call(rbind,lapply(split(seq_len(nrow(d)),d$DRUG_NAME),function(i) {
  a<-d$IC50_uM[i];b<-d$AUC_use[i];data.frame(DRUG_NAME=d$DRUG_NAME[i[1]],n_rows=length(i),n_models=length(unique(d$depmap_id[i])),IC50_n=sum(is.finite(a)),AUC_n=sum(is.finite(b)),IC50_median=qfinite(a,.5),IC50_Q1=qfinite(a,.25),IC50_Q3=qfinite(a,.75),AUC_median=qfinite(b,.5),AUC_Q1=qfinite(b,.25),AUC_Q3=qfinite(b,.75))
 }))
 export(sum,file.path(out,"Drug_summary_total_RMS.csv"));plot_gdsc_two(d,cfg,out);d
}
