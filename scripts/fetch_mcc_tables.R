#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 2)

library(Rlabkey)
library(readr)

labkey.setCurlOptions(ssl_verifyhost=0, ssl_verifypeer=FALSE)

pedigree_dataset <- labkey.selectRows(
    baseUrl="https://mcc.ohsu.edu", 
    folderPath="/AnimalData", 
    schemaName="study", 
    queryName="demographicsOffspring", 
    viewName="", 
    colSelect="Id,Offspring,date,sire,dam,sex,qcstate", 
    colFilter=NULL, 
    containerFilter=NULL, 
    colNameOpt="rname"
)
genomics_dataset <- labkey.selectRows(
    baseUrl="https://mcc.ohsu.edu", 
    folderPath="/AnimalData", 
    schemaName="study", 
    queryName="genomicDatasets", 
    viewName="", 
    colSelect="Id,date,datatype,sra_accession,history", 
    colSort="-date", 
    colFilter=makeFilter(c("datatype", "CONTAINS", "Whole Genome")), 
    containerFilter=NULL, 
    colNameOpt="rname"
)

write_tsv(pedigree_dataset, args[1])
write_tsv(genomics_dataset, args[2])
