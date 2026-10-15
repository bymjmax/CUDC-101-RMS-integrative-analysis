#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE)
if("--help"%in%args) {cat("Usage: Rscript run_pipeline.R --config config/config.R [--modules ottm,prism,gdsc]\n");quit(status=0)}
allargs<-commandArgs();self<-sub("^--file=","",allargs[grepl("^--file=",allargs)][1]);root<-dirname(normalizePath(self,mustWork=TRUE));setwd(root)
arg<-function(flag,default) {i<-match(flag,args);if(is.na(i))default else {if(i==length(args))stop("Missing value for ",flag);args[i+1]}}
config_path<-normalizePath(arg("--config","config/config.R"),mustWork=TRUE);source(config_path)
if(!exists("config")||!is.list(config))stop("config file must define config list")
for(f in sort(list.files("R",pattern="\\.R$",full.names=TRUE)))source(f)
for(pkg in c("data.table","ggplot2","ggrepel","scales"))need(pkg)
mods<-strsplit(arg("--modules",paste(config$modules,collapse=",")),",")[[1]]
if(any(!mods%in%c("ottm","prism","gdsc")))stop("Unknown module")
if(!is.finite(config$prism$core_cut)||config$prism$core_cut>=config$prism$extended_cut)stop("core_cut must be lower than extended_cut")
set.seed(config$seed);out<-config$output_dir;dir.create(out,recursive=TRUE,showWarnings=FALSE)
audit<-file.path(out,"00_audit");dir.create(audit,recursive=TRUE,showWarnings=FALSE)
file.copy(config_path,file.path(audit,"config_used.R"),overwrite=TRUE);capture.output(sessionInfo(),file=file.path(audit,"sessionInfo.txt"))
need_dictionary<-any(mods%in%c("ottm","prism"))||("gdsc"%in%mods&&config$gdsc$mode=="raw")
input_paths<-c(if(need_dictionary)config$compound$file,if(any(mods%in%c("ottm","prism")))c(config$ottm$export_file,config$ottm$target_list_file,config$ottm$drug_txt_file),if("prism"%in%mods)if(config$prism$mode=="summary")config$prism$summary_file else c(config$prism$lfc_file,config$prism$cell_metadata_file),if("gdsc"%in%mods)if(config$gdsc$mode=="raw")c(config$gdsc$dose_file,config$gdsc$rms_reference_file)else config$gdsc$parameter_file)
input_paths<-unique(input_paths[!is.na(input_paths)&nzchar(input_paths)])
export(data.frame(path=input_paths,exists=file.exists(input_paths),md5=unname(tools::md5sum(input_paths))),file.path(audit,"input_checksums.csv"))
code<-c("run_pipeline.R",sort(list.files("R",full.names=TRUE)),config_path);export(data.frame(file=code,md5=unname(tools::md5sum(code))),file.path(audit,"code_checksums.csv"))
status<-data.frame(module=unique(c(if(need_dictionary)"compound_dictionary",if(any(mods%in%c("ottm","prism")))"ottm",mods)),status="pending",error="")
save_status<-function()export(status,file.path(audit,"module_status.csv"));save_status()
run<-function(n,fun) {
 status$status[status$module==n]<<-"running";save_status()
 value<-tryCatch(fun(),error=function(e){status$status[status$module==n]<<-"failed";status$error[status$module==n]<<-conditionMessage(e);save_status();stop(e)})
 status$status[status$module==n]<<-"completed";save_status();value
}
dict<-if(need_dictionary)run("compound_dictionary",function()compound_dictionary(config$compound$file,config$compound$columns))else NULL
if(any(mods%in%c("ottm","prism")))matched<-run("ottm",function()run_ottm(config,dict,file.path(out,"01_OTTM")))
if("prism"%in%mods)invisible(run("prism",function()run_prism(config,dict,matched,file.path(out,"02_PRISM"))))
if("gdsc"%in%mods)invisible(run("gdsc",function()run_gdsc(config,dict,file.path(out,"03_GDSC"))))
cat("Completed modules: ",paste(mods,collapse=", "),"\nOutputs: ",normalizePath(out),"\n",sep="")
