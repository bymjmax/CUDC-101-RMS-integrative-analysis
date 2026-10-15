# Local OTTM export -> target availability -> drug dictionary matching.
parse_drug_txt <- function(path) {
 if(!file.exists(path)) stop("Missing RMS_Drug.txt: ",path)
 s<-paste(readLines(path,warn=FALSE,encoding="UTF-8"),collapse=" ")
 items<-trimws(unlist(strsplit(gsub("\ufeff","",s),",")));items<-items[nzchar(items)]
 if(!length(items)) stop("Empty drug list")
 data.frame(drug_name=trimws(sub("\\s*\\(.*\\)$","",items)),broad_id=vapply(items,function(x) paste(brd_full(x),collapse=";"),character(1)),raw=items)
}
match_candidates <- function(candidates,dict) {
 required(candidates,c("drug_name","broad_id"),"OTTM candidates");matched<-list();unmatched<-list();ambiguous<-list()
 for(i in seq_len(nrow(candidates))) {
  drug<-text0(candidates$drug_name[i]); ids<-brd_full(candidates$broad_id[i]); method<-"BRD_ID"
  hit<-if(length(ids)) which(vapply(dict$IDs,function(x) any(ids %in% brd_full(x)),logical(1))) else integer()
  if(!length(hit)) {method<-"DrugName"; hit<-which(dict$compound_key==key(drug))}
  if(!length(hit)) {method<-"Synonyms";hit<-which(vapply(dict$Synonyms,function(s) key(drug) %in% key(split_tokens(s)),logical(1)))}
  if(!length(hit)) {unmatched[[length(unmatched)+1]]<-candidates[i,,drop=FALSE];next}
  if(length(hit)>1) {a<-dict[hit,,drop=FALSE];a$candidate_name<-drug;a$match_type<-method;ambiguous[[length(ambiguous)+1]]<-a;next}
  a<-dict[hit,,drop=FALSE];a$candidate_name<-drug;a$match_type<-method;matched[[length(matched)+1]]<-a
 }
 list(matched=if(length(matched)) unique(do.call(rbind,matched)) else empty_match(),
      unmatched=if(length(unmatched)) do.call(rbind,unmatched) else candidates[FALSE,,drop=FALSE],
      ambiguous=if(length(ambiguous)) do.call(rbind,ambiguous) else empty_match())
}
run_ottm <- function(cfg,dict,out) {
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 if(!is.null(cfg$ottm$export_file)) {
  x<-rename_by_map(read_table(cfg$ottm$export_file),cfg$ottm$columns,"OTTM export")
  required(x,c("target_symbol","drug_name","broad_id","drug_status"),"OTTM export")
  x$target_symbol<-toupper(text0(x$target_symbol));x$drug_name<-text0(x$drug_name);x$drug_status<-tolower(text0(x$drug_status))
  if(any(!nzchar(x$target_symbol))) stop("Empty target symbol in OTTM export")
  allowed<-c("approved","clinical","reported","unknown","")
  if(any(!x$drug_status %in% allowed)) stop("drug_status must be approved/clinical/reported/unknown; translate source categories explicitly")
  if(!is.null(cfg$ottm$target_list_file)) {
   targets<-unique(toupper(trimws(readLines(cfg$ottm$target_list_file,warn=FALSE,encoding="UTF-8"))));targets<-targets[nzchar(targets)]
  } else targets<-sort(unique(x$target_symbol))
  x<-unique(x[x$target_symbol %in% targets,,drop=FALSE]);export(x,file.path(out,"OTTM_target_drug_links.csv"))
  target_rows<-lapply(targets,function(t) {
   z<-x[x$target_symbol==t,,drop=FALSE];has<-nzchar(z$drug_name)
   st<-z$drug_status[has]; cat<-if("approved"%in%st) "Approved" else if("clinical"%in%st) "Clinical" else if("reported"%in%st) "Reported" else if(any(has)) "Unknown" else "No_link_in_export"
   data.frame(target_symbol=t,availability_category=cat,n_linked_drugs=length(unique(key(z$drug_name[has]))),drug_names=unique_text(z$drug_name[has]))
  })
  target_table<-do.call(rbind,target_rows);export(target_table,file.path(out,"OTTM_target_availability.csv"))
  export(as.data.frame(table(target_table$availability_category)),file.path(out,"OTTM_target_availability_counts.csv"))
  check_expected(nrow(target_table),cfg$ottm$expected_targets,"OTTM target count",file.path(out,"OTTM_expected_targets.csv"))
  drugs<-unique(x[nzchar(x$drug_name),c("drug_name","broad_id"),drop=FALSE])
 } else {target_table<-NULL;drugs<-parse_drug_txt(cfg$ottm$drug_txt_file)}
 if(!nrow(drugs)) stop("No OTTM drug candidates")
 m<-match_candidates(drugs,dict)
 export(m$matched,file.path(out,"RMS_Drug_PRISM24_matched.csv"));export(m$unmatched,file.path(out,"RMS_Drug_PRISM24_unmatched.csv"));export(m$ambiguous,file.path(out,"RMS_Drug_PRISM24_ambiguous.csv"))
 if(nrow(m$ambiguous)) stop("Ambiguous compound mapping; review RMS_Drug_PRISM24_ambiguous.csv; do not select the first match")
 if(!nrow(m$matched)) stop("No candidates matched to PRISM compound list")
 check_expected(length(unique(m$matched$compound_key)),cfg$ottm$expected_drugs,"PRISM matched compounds",file.path(out,"PRISM_expected_compounds.csv"))
 if(!is.null(target_table)) {
  links<-merge(x[nzchar(x$drug_name),,drop=FALSE],m$matched,by.x="drug_name",by.y="candidate_name",all.x=TRUE,sort=FALSE)
  export(links,file.path(out,"OTTM_targets_PRISM_available_links.csv"))
  a<-lapply(targets,function(t) data.frame(target_symbol=t,n_PRISM_available_drugs=length(unique(links$compound_key[links$target_symbol==t&!is.na(links$compound_key)]))))
  export(do.call(rbind,a),file.path(out,"OTTM_targets_PRISM_availability.csv"))
  plot_target_categories(target_table,cfg,out)
 }
 m$matched
}
