#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 2)

library(Rlabkey)
library(readr)

labkey.setCurlOptions(ssl_verifyhost=0, ssl_verifypeer=FALSE)

gvcf_dataset <- labkey.selectRows(
    baseUrl="https://prime-seq.ohsu.edu", 
    folderPath="/Labs/Conrad", 
    schemaName="sequenceanalysis", 
    queryName="outputfiles", 
    viewName="", 
    colSelect="rowid,name,description,readset,readset/subjectid,readset/sampletype,library_id,category,analysis_id,runid,readset/sampledate,readset/platform,readset/name,readset/sampleid,runid/jobid,fileSets,workbook,dataid/ViewOrDownload,sra_accession,dataid,dataid/Name,dataid/Description,dataid/Created,dataid/CreatedBy,dataid/Modified,dataid/ModifiedBy,dataid/DownloadLink,library_id/rowid,library_id/fasta_file,readset/librarytype,readset/chemistry,readset/totalForwardReads,readset/totalReverseReads,readset/isArchived", 
    colSort="-rowid", 
    colFilter=makeFilter(c("fileSets", "EQUAL", "MCC gvcf"),c("fileSets", "EQUAL", "MCC gvcf"),c("category", "EQUAL", "gVCF File"),c("category", "EQUAL", "gVCF File")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

write_tsv(gvcf_dataset, args[1])
