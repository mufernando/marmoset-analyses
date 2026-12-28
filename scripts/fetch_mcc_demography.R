#!/usr/bin/env Rscript
# Fetch MCC demography (birth/death/status), full weight histories and departures.
# Usage: Rscript fetch_mcc_demography.R <demography.tsv> <weights.tsv> <departures.tsv>
# Auth: ~/.netrc entry for mcc.ohsu.edu, or MCC_API_KEY env var if set.

args = commandArgs(trailingOnly=TRUE)

stopifnot(length(args) == 3)

library(Rlabkey)
library(readr)

labkey.setCurlOptions(ssl_verifyhost=0, ssl_verifypeer=FALSE)
if (nzchar(Sys.getenv("MCC_API_KEY"))) labkey.setDefaults(apiKey=Sys.getenv("MCC_API_KEY"))

base_url <- "https://mcc.ohsu.edu"
folder <- "/AnimalData"

# Guard against silently truncated pulls: compare against a server-side count
check_count <- function(df, query) {
    n_server <- labkey.executeSql(base_url, folder, "study", paste("SELECT COUNT(*) AS cnt FROM", query))[[1]]
    if (nrow(df) != n_server) stop(sprintf("%s: got %d rows but server has %d", query, nrow(df), n_server))
    message(sprintf("%s: %d rows", query, nrow(df)))
}

demography <- labkey.selectRows(
    baseUrl=base_url,
    folderPath=folder,
    schemaName="study",
    queryName="Demographics",
    viewName="all",
    colSelect="colony,Id,gender,species,geographic_origin,source,alternateIds,Id/age/yearAndDays,Id/ageClass/label,calculated_status,calculated_status/code,calculated_status/meaning,calculated_status/description,u24_status,birth,death,lastDayAtCenter,excludeFromCensus,dam,sire,litterId,availability,current_housing_status,infant_history,fertility_status,medical_history,usage_current,usage_future,date_of_observations,remark",
    colSort="Id",
    colFilter=NULL,
    containerFilter=NULL,
    colNameOpt="rname"
)
check_count(demography, "Demographics")
print(table(demography$calculated_status, useNA="ifany"))

weights <- labkey.selectRows(
    baseUrl=base_url,
    folderPath=folder,
    schemaName="study",
    queryName="weight",
    viewName="",
    colSelect="Id,date,weightGrams,QCState/Label,remark",
    colSort="Id,date",
    colFilter=NULL,
    containerFilter=NULL,
    colNameOpt="rname"
)
check_count(weights, "weight")
message(sprintf("weights: %d animals, %s to %s", length(unique(weights$id)), min(weights$date), max(weights$date)))
missing_ids <- setdiff(weights$id, demography$id)
if (length(missing_ids) > 0) warning(sprintf("%d weighed animals not in Demographics", length(missing_ids)))

departures <- labkey.selectRows(
    baseUrl=base_url,
    folderPath=folder,
    schemaName="study",
    queryName="departure",
    viewName="",
    colSelect="Id,date,source,destination,mccRequestId,remark",
    colSort="Id,date",
    colFilter=NULL,
    containerFilter=NULL,
    colNameOpt="rname"
)
check_count(departures, "departure")

write_tsv(demography, args[1], quote="needed")
write_tsv(weights, args[2], quote="needed")
write_tsv(departures, args[3], quote="needed")
