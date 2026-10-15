# Shared input validation; no simulated-data fallback.
need <- function(pkg) { if (!requireNamespace(pkg, quietly=TRUE)) stop("Missing package: ",pkg,". Run scripts/install_dependencies.R.") }
read_table <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) stop("Input file not found: ",path)
  if (grepl("\\.xlsx?$",path,ignore.case=TRUE)) {need("readxl"); return(as.data.frame(readxl::read_excel(path),check.names=FALSE))}
  need("data.table"); as.data.frame(data.table::fread(path,check.names=FALSE,encoding="UTF-8"))
}
required <- function(x, cols, label) { z<-setdiff(cols,names(x)); if(length(z)) stop(label," missing columns: ",paste(z,collapse=", ")) }
key <- function(x) {x<-as.character(x);x[is.na(x)]<-""; toupper(gsub("[^[:alnum:]]","",trimws(as.character(x))))}
text0 <- function(x) {x<-as.character(x);x[is.na(x)]<-"";trimws(x)}
unique_text <- function(x) paste(sort(unique(text0(x)[nzchar(text0(x))])),collapse="; ")
brd_full <- function(x) unique(unlist(regmatches(toupper(text0(x)),gregexpr("BRD-[A-Z0-9]+(?:-[0-9]+)*",toupper(text0(x)),perl=TRUE))))
brd_base <- function(x) unique(sub("^(BRD-[A-Z0-9]+).*$","\\1",brd_full(x)))
split_tokens <- function(x) unique(trimws(unlist(strsplit(text0(x),"[,;|/]+"))))
number <- function(x, label) {
  z <- suppressWarnings(as.numeric(x)); bad<-nzchar(text0(x)) & !is.na(x) & is.na(z)
  if(any(bad)) stop("Invalid numeric values in ",label,": ",paste(head(unique(x[bad])),collapse=", "))
  z
}
export <- function(x,path) {dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")}
rename_by_map <- function(x,map,label) {
  for(n in names(map)) {from<-map[[n]]; if(!is.null(from)&&nzchar(from)) {required(x,from,label); x[[n]]<-x[[from]]}}
  x
}
check_unique <- function(x, label) { if(anyNA(x)||any(!nzchar(text0(x)))||anyDuplicated(x)) stop(label," must be nonempty and unique") }
finite_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
qfinite <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
check_expected <- function(actual,expected,label,path) {
  if(is.null(expected)) return(invisible(NULL))
  d<-data.frame(item=label,actual=actual,expected=expected,match=actual==expected); export(d,path)
  if(any(!d$match)) warning(label,": observed ",actual,"; historical reference ",expected,". No automatic adjustment.")
}
empty_match <- function() data.frame(candidate_name=character(),compound_key=character(),compound_name=character(),match_type=character(),IDs=character(),target_info=character(),MOA=character(),Synonyms=character())
compound_dictionary <- function(path,map) {
 x<-rename_by_map(read_table(path),map,"compound list"); required(x,c("compound_name","IDs"),"compound list")
 for(n in c("target_info","MOA","Synonyms")) if(!n %in% names(x)) x[[n]]<-""
 x$compound_name<-text0(x$compound_name); if(any(!nzchar(x$compound_name))) stop("Empty compound names")
 x$compound_key<-key(x$compound_name)
 # All metadata rows of the same normalized name contribute annotations/IDs, never LFC values.
 rows<-lapply(split(seq_len(nrow(x)),x$compound_key),function(i) data.frame(compound_key=x$compound_key[i[1]],compound_name=x$compound_name[i[1]],IDs=unique_text(x$IDs[i]),target_info=unique_text(x$target_info[i]),MOA=unique_text(x$MOA[i]),Synonyms=unique_text(x$Synonyms[i])))
 do.call(rbind,rows)
}
