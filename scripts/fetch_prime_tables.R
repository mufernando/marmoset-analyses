#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 4)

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

print("got subjects")

gvcf_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="sequenceanalysis", 
    queryName="outputfiles", 
    viewName="With Filepath", 
    colSelect="rowid,name,description,readset,readset/subjectid,readset/sampletype,readset/sampledate,readset/platform,readset/name,library_id,category,analysis_id,analysisSets,runid,readset/sampleid,runid/jobid,fileSets,workbook,dataid,dataid/DataFileUrl,dataid/FileExists,dataid/FileSize,sra_accession,dataid,dataid/WebDavUrlRelative,dataid/WebDavUrl", 
    colSort="-rowid", 
    colFilter=makeFilter(c("fileSets", "EQUAL", "MCC WGS"),c("category", "EQUAL", "gVCF File")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

print("got gvcf")

alig_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="sequenceanalysis", 
    queryName="outputfiles", 
    viewName="With Filepath", 
    colSelect="rowid,name,description,readset,readset/subjectid,readset/sampletype,library_id,category,analysis_id,analysisSets,runid,runid/jobid,fileSets,workbook,dataid,dataid/DataFileUrl,dataid/FileExists,dataid/FileSize", 
    colSort="-rowid", 
    colFilter=makeFilter(c("fileSets", "EQUAL", "MCC WGS"),c("category", "EQUAL", "Alignment")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

print("got alignments")

spp_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad/28", 
    schemaName="sequenceanalysis", 
    queryName="sequence_readsets", 
    viewName="", 
    colSelect="rowid,name,subjectid,sampledate,platform,librarytype,application,sampletype,comments,barcode5,barcode3,concentration,sampleid,instrument_run_id,runIds,jobIds,created,status,totalForwardReads,totalReverseReads,workbook,files", 
    colSort="-rowid", 
    colFilter=makeFilter(c("comments", "DOES_NOT_CONTAIN", "Callithrix")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

other_spp_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="sequenceanalysis", 
    queryName="outputfiles", 
    viewName="With Filepath", 
    colSelect="rowid,name,description,readset,readset/subjectid,readset/sampletype,library_id,category,analysis_id,analysisSets,runid,runid/jobid,fileSets,workbook,dataid,dataid/DataFileUrl,dataid/FileExists,dataid/FileSize", 
    colSort="-rowid", 
    colFilter=makeFilter(c("readset/name", "CONTAINS", "PD_"),c("fileSets", "NOT_MISSING", ""),c("category", "EQUAL", "gVCF File")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

gvcf_dataset = gvcf_dataset[!gvcf_dataset$readset_subjectid %in% spp_dataset$name,]
alig_dataset = alig_dataset[!alig_dataset$readset_subjectid %in% spp_dataset$name,]

write_tsv(subject_dataset, args[1], quote="needed")
write_tsv(gvcf_dataset, args[2], quote="needed")
write_tsv(alig_dataset, args[3], quote="needed")
write_tsv(other_spp_dataset, args[4], quote="needed")