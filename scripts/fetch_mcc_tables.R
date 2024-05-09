#!/usr/bin/env Rscript

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 2)

library(Rlabkey)
library(readr)

labkey.setCurlOptions(ssl_verifyhost=0, ssl_verifypeer=FALSE)

demography_dataset <- labkey.selectRows(
    baseUrl="https://mcc.ohsu.edu", 
    folderPath="/AnimalData", 
    schemaName="study", 
    queryName="Demographics", 
    viewName="", 
    colSelect="colony,u24_status,Id,gender,Id/ageClass/label,calculated_status,dam,sire,birth,death,availability,current_housing_status,infant_history,fertility_status,medical_history,date_of_observations,geographic_origin,species,alternateIds,source", 
    colSort="-birth", 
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

write_tsv(demography_dataset, args[1])
write_tsv(genomics_dataset, args[2])
