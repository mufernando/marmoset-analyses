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
    colSelect="rowid,name,description,readset,readset/subjectid,readset/sampletype,library_id,category,analysis_id,runid,readset/sampledate,readset/platform,readset/name,readset/sampleid,runid/jobid,fileSets,workbook,dataid/ViewOrDownload,sra_accession,dataid,dataid/WebDavUrlRelative,dataid/WebDavUrl,readset/application", 
    colSort="-rowid", 
    colFilter=makeFilter(c("readset/name", "CONTAINS", "MCC"),c("category", "EQUAL", "gVCF File"),c("readset/application", "NOT_EQUAL_OR_MISSING", "Whole Exome")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

write_tsv(subject_dataset, args[1], quote="needed")
write_tsv(gvcf_dataset, args[2], quote="needed")