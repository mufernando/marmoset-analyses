#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 2)

library(Rlabkey)
library(readr)

labkey.setCurlOptions(ssl_verifyhost=0, ssl_verifypeer=FALSE)

subject_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="laboratory", 
    queryName="subjects", 
    viewName="", 
    colSelect="subjectname,species,geographic_origin,gender,mother,father", 
    colSort="subjectname", 
    colFilter=NULL, 
    containerFilter=NULL, 
    colNameOpt="rname"
)

gvcf_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="sequenceanalysis", 
    queryName="outputfiles", 
    viewName="", 
    colSelect="rowid,name,readset,readset/subjectid,library_id,category,analysis_id,runid,readset/name,runid/jobid,fileSets,readset/instrument_run_id/rundate,dataid,dataid/Folder/DisplayName,dataid/Folder/Path,dataid/WebDavUrl,dataid/WebDavUrlRelative", 
    colSort="-rowid", 
    colFilter=makeFilter(c("fileSets", "EQUAL", "MCC gvcf"),c("category", "EQUAL", "gVCF File"),c("category", "EQUAL", "gVCF File")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

write_tsv(subject_dataset, args[1])
write_tsv(gvcf_dataset, args[2])