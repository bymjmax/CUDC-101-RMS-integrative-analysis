# All relative input/output paths are resolved against repository root.
# Copy/rename an input template, fill with real data, then edit this file.
config <- list(
 seed=20261008L, output_dir="results", modules=c("ottm","prism","gdsc"),
 compound=list(file="data/Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv",
   columns=list(compound_name="Drug.Name",IDs="IDs",target_info="repurposing_target",MOA="MOA",Synonyms="Synonyms")),
 ottm=list(export_file="data/OTTM_target_drug_export.tsv",target_list_file=NULL,drug_txt_file=NULL,
   columns=list(target_symbol="target_symbol",drug_name="drug_name",broad_id="broad_id",drug_status="drug_status"),
   expected_targets=NULL,expected_drugs=NULL),
 prism=list(mode="summary",release="DepMap PRISM Repurposing Public 24Q2",
   summary_file="data/PRISM_RMS_nonRMS_meanLFC.csv",
   summary_columns=list(compound_sample="compound_sample",RMS_mean_log2FC="RMS_mean_log2FC",NonRMS_mean_log2FC="NonRMS_mean_log2FC"),
   lfc_file="data/Repurposing_Public_24Q2_LFC_COLLAPSED.csv",cell_metadata_file="data/PRISM_cell_metadata.tsv",
   format="auto",matrix_id_column="V1",cell_columns=list(cell_id="cell_id",depmap_id="depmap_id",group="group"),
   long_columns=list(compound_sample="compound_sample",cell_id="cell_id",LFC="LFC"),
   delta_cut= -1,core_cut= -3,extended_cut= -1,min_rms_n=3L,min_nonrms_n=20L,fdr_cut=.05,
   highlight_rms_max= -.40,highlight_nonrms_max=.05,highlight_delta_min=.15,
   expected_features=NULL,portal_rms_query_n=12L,portal_nonrms_query_n=902L),
 gdsc=list(mode="raw",dose_file="data/sanger-dose-response.csv",rms_reference_file="data/RMS_reference.tsv",
   rms_columns=list(depmap_id="depmap_id",cell_name="cell_name",subtype="subtype"),
   parameter_file="data/GDSC_RMS_parameter_table.csv",dataset_filter=NULL,
   target_regex="EGFR|ERBB2|HER2|ERBB",max_ic50_uM=100,
   published_ic50_unit="uM",log2_ic50_unit="uM",allow_log2_fallback=TRUE,
   duplicate_policy="error",annotation_collision_policy="error"),
 plots=list(dpi=300L,base_size=14,font="sans",label_drugs=c("CUDC-101","DOLASTATIN-10","MERIMEPODIB","TAK-285","ETHINYL-ESTRADIOL","MARIMASTAT","MASOPROCOL"))
)
