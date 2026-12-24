#!/usr/bin/env Rscript
## Script name: RedcapOutput.R
## Purpose: Manage REDCap records and import methylation results
## Date Created: August 11, 2022
## Version: 1.0.0
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2025-2026

gb <- globalenv()
redcapLnk <- "https://github.com/NYU-Molecular-Pathology/Methylation/blob/main/R/Report-Scripts/RedcapOutput.R"
apiLink <- "https://redcap.nyumc.org/apps/redcap/api/"
gb$UPLOAD_LOG_TSV <- "redcap_failed_file_uploads.tsv"

suppressWarnings(suppressPackageStartupMessages({
    library(jsonlite)
    library(crayon)
    library(RCurl)
}))

msgFunName <- function(pthLnk, funNam) {
    message("\nExecuting function: ", crayon::black$bgYellow(funNam),
            " from RScript in:\n", pthLnk, "\n")
}

# REDCap requests and logging
redcapLog <- function(logfile, text) {
    if (is.null(logfile)) { return(invisible(NULL)) }
    tryCatch(
        cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), text, "\n",
            file = logfile, append = TRUE, sep = ""),
        error = function(e) warning("Could not write the REDCap log", call. = FALSE)
    )
}

redcapWarning <- function(text, logfile = NULL) {
    redcapLog(logfile, paste0("ERROR: ", text))
    warning(text, call. = FALSE)
    return(invisible(NULL))
}

redcapRequest <- function(body, url = gb$apiLink, token = gb$ApiToken, encode = "form", logfile = NULL) {
    tryCatch({
        credentials <- trimws(c(url, token))
        if (length(credentials) != 2L || anyNA(credentials) || any(credentials == "")) {
            return(redcapWarning("Missing REDCap URL or token", logfile))
        }

        response <- httr::POST(url, body = c(list(token = token), body), encode = encode)
        if (httr::status_code(response) >= 300L) {
            return(redcapWarning(paste("REDCap request failed with status", httr::status_code(response)), logfile))
        }

        result <- trimws(httr::content(response, as = "text", encoding = "UTF-8"))
        if (grepl("^(<|\\{?\\s*[\"']?error[\"']?[:,])", result, ignore.case = TRUE)) {
            return(redcapWarning("REDCap returned an error or unexpected response", logfile))
        }
        if (!nzchar(result) && body$content != "file" && !identical(body$returnContent, "nothing")) {
            return(redcapWarning("Empty response from REDCap", logfile))
        }
        return(result)
    }, error = function(e) {
        return(redcapWarning("REDCap request failed. Skipping this operation", logfile))
    })
}

# A failed lookup must not be treated as an empty record set
readRedcapCsv <- function(result, fields = "record_id") {
    if (is.null(result)) { return(NULL) }
    tryCatch({
        data <- utils::read.csv(text = result, colClasses = "character", fill = FALSE)
        if (!all(fields %in% names(data))) {
            return(redcapWarning("Missing columns in the REDCap response"))
        }
        return(data)
    }, error = function(e) redcapWarning("Could not read the REDCap response"))
}

hasRedcapIds <- function(record_ids) {
    return(length(record_ids) > 0L && !anyNA(record_ids) && all(nzchar(trimws(record_ids))))
}

postRedcapOutput <- function(rcon, data, returnContent, logfile = NULL, gb = globalenv()) {
    tryCatch({
        if (is.null(rcon)) {
            rcon <- list(url = gb$apiLink, token = gb$ApiToken)
        }
        url <- rcon$url
        token <- rcon$token
        if (!hasRedcapIds(data[["record_id"]])) {
            return(redcapWarning("Missing REDCap record ID", logfile))
        }

        csv_data <- paste(utils::capture.output(utils::write.csv(data, row.names = FALSE, na = "")), collapse = "\n")
        result <- redcapRequest(
            list(content = "record", format = "csv", type = "flat", overwriteBehavior = "normal",
                 forceAutoNumber = "false", returnContent = returnContent, returnFormat = "csv", data = csv_data),
            url = url, token = token, logfile = logfile
        )
        return(invisible(result))
    }, error = function(e) redcapWarning("Could not prepare the REDCap import", logfile))
}

makePost <- function(dfNewRed, rcon) {
    data <- dfNewRed[1, , drop = FALSE]
    res <- postRedcapOutput(rcon, data, "ids", logfile = "REDCapImportLog.txt")
    if (is.null(res)) { return(invisible(NULL)) }
    message("~~", crayon::bgBlue("Record data uploaded:"), " ", res)
}

supM <- function(objTing) { return(suppressMessages(suppressWarnings(objTing))) }

writeRedcapPred <- function(run_id = NULL, dfNewRed, fi_end = "_Redcap.csv") {
    if (!isTRUE(nzchar(trimws(run_id), keepNA = TRUE))) {
        return(redcapWarning("Missing run ID. Skipping REDCap CSV output"))
    }
    if (is.null(dfNewRed) || !nrow(dfNewRed)) { return(invisible(NULL)) }
    redDir <- file.path(fs::path_home(), "Desktop", run_id)
    if (!dir.exists(redDir)) {
        dir.create(redDir, recursive = TRUE)
    }

    redcsv <- file.path(redDir, paste0(run_id, fi_end))
    if (file.exists(redcsv)) {
        dfRedcap <- utils::read.csv(redcsv, header = TRUE, row.names = NULL)
        dfRedcap <- as.data.frame(dfRedcap, row.names = NULL)
        redDF <- rbind(dfRedcap, dfNewRed)
    } else {
        redDF <- dfNewRed
    }
    row.names(redDF) <- NULL
    utils::write.csv(redDF, redcsv, row.names = FALSE)
}

SetDesktopOutput <- function(run_id) {
    redfolder <- file.path(fs::path_home(), "Desktop", run_id)
    redcsv <- file.path(redfolder, paste0(run_id, "_v11_Redcap.csv"))
    redcapDF <- data.frame(
        record_id = character(),
        b_number = character(),
        barcode_and_row_column = character(),
        array_type = character(),
        classifier_sex = character(),
        classifier_score = character(),
        classifier_value = character(),
        subgroup = character(),
        subgroup_score = character(),
        mgmt_status = character(),
        mlh1_status = character(),
        mlh1_pos_loci = character(),
        second_tech = character(),
        primary_tech = character(),
        run_number = character(),
        tm_number = character()
    )
    if (!dir.exists(redfolder)) {
        dir.create(redfolder)
    }
    if (!file.exists(redcsv)) {
        utils::write.csv(x = redcapDF, file = redcsv, row.names = FALSE)
    }
}

FormatSuppInfo <- function(suppinfo) {
    names(suppinfo) <- c(
        "ID", "Batch ID", "Tech", "B-number", "MP-TN#",
        "Sentrix ID", "Array type", "Material type", "Gender"
    )
    suppinfo <- as.data.frame(suppinfo)
    colnames(suppinfo) <- ""
    return(suppinfo)
}

DebugDataFrame <- function(e, gb) {
    eMsg <- crayon::bgRed("Potentially missing variable(s) in REDCap dataframe:")
    message(e, "\n", eMsg, "\n")
    fixNull <- function(obj) {
        if (is.null(obj) || length(obj) == 0) { return("NONE or Missing") }
        return(obj)
    }

    gb$is450k <- gb$RGset@annotation[["array"]] != "IlluminaHumanMethylationEPIC"
    array_opt1 <- ifelse(gb$is450k, yes = "450k", no = "EPIC")
    array_opt <- ifelse(
        gb$RGset@annotation[["array"]] == "IlluminaHumanMethylationEPICv2",
        yes = "EPICV2", no = array_opt1
    )

    if (array_opt == "EPICV2") {
        familia <- gb$outList["family", "predicted"]
        fscore <- gb$outList["family", "maxscore"]
        subfam <- gb$outList["subclass", "predicted"]
        subScore <- gb$outList["subclass", "maxscore"]
        mgmtStat1 <- as.data.frame(gb$mgmtValues)
    } else {
        out <- fixNull(gb$outList$out)
        familia <- fixNull(gb$outList$out_class_family$`Methylation Family`[1])
        fscore <- fixNull(gb$outList$out_class_family$`Class Score`[1])
        subfam <- fixNull(gb$out$`Methylation Subgroup`[1])
        subScore <- fixNull(gb$out$`Subgroup Score`[1])
        mgmtStat1 <- fixNull(gb$mgmtValues$mgmtVal)
    }

    mlh_status <- gb$mlh1Pred$theValue$m.reslt
    mlh_total <- gb$mlh1Pred$theValue$MLH1.pos.loci
    mlh1_status <- fixNull(paste0(mlh_status))
    mlh1_pos_loci <- fixNull(paste0(mlh_total))
    run_id <- fixNull(paste(gb$dat$run_id))

    message("sampleID: ", gb$dat$sampleID)
    message("paste(dat$bnumber): ", paste(gb$dat$bnumber))
    message("colnames(RGset): ", colnames(gb$RGset))
    message("is450k: ", array_opt)
    message("sex: ", tolower(gb$msetDat$sex))
    message("familia: ", familia)
    message("fscore: ", fscore)
    message("subfam: ", subfam)
    message("subScore: ", subScore)
    message("mgmtStat1$Status: ", paste0(mgmtStat1$Status))
    message("mlh1_status: ", mlh1_status)
    message("mlh1_pos_loci: ", mlh1_pos_loci)
    message("second_tech: ", paste(gb$dat$tech2))
    message("primary_tech: ", paste(gb$dat$tech))
    message("run_id: ", run_id)
    message("mlh1_pos_loci: ", paste(gb$dat$mp_number))
}

GetRedcapDF <- function(gb) {
    gb$is450k <- gb$RGset@annotation[["array"]] != "IlluminaHumanMethylationEPIC"
    array_opt1 <- ifelse(gb$is450k, yes = "450k", no = "EPIC")
    array_opt <- ifelse(
        gb$RGset@annotation[["array"]] == "IlluminaHumanMethylationEPICv2",
        yes = "EPICV2", no = array_opt1
    )

    familia <- gb$outList["family", "predicted"]
    fscore <- gb$outList["family", "maxscore"]
    subfam <- gb$outList["subclass", "predicted"]
    subScore <- gb$outList["subclass", "maxscore"]
    mgmtStat1 <- as.data.frame(gb$mgmtValues)
    mlh_status <- gb$mlh1Pred$theValue$m.reslt
    mlh_total <- gb$mlh1Pred$theValue$MLH1.pos.loci

    dfNewRed <- data.frame(
        record_id = paste0(gb$dat$sampleID),
        b_number = paste0(gb$dat$bnumber),
        barcode_and_row_column = paste0(colnames(gb$RGset)),
        array_type = array_opt,
        classifier_sex = paste0(tolower(gb$msetDat$sex)),
        classifier_score = gsub(",", "", familia),
        classifier_value = gsub(",", "", fscore),
        subgroup = gsub(",", "", subfam),
        subgroup_score = gsub(",", "", subScore),
        mgmt_status = paste0(mgmtStat1$Status),
        mlh1_status = paste0(mlh_status),
        mlh1_pos_loci = paste0(mlh_total),
        second_tech = paste0(gb$dat$tech2),
        primary_tech = paste0(gb$dat$tech),
        run_number = paste0(gb$dat$run_id),
        tm_number = paste0(gb$dat$mp_number)
    )
    if (!nrow(dfNewRed) || is.null(dfNewRed$run_number)) {
        warning("No REDCap data or run number", call. = FALSE)
    }
    return(dfNewRed)
}

GetRedcapDF_v12 <- function(gb) {
    gb$is450k <- gb$RGset@annotation[["array"]] != "IlluminaHumanMethylationEPIC"
    array_opt1 <- "NA"
    if (gb$is450k == FALSE) {
        array_opt1 <- "EPIC"
    } else {
        array_opt1 <- "450K"
    }
    array_opt <- "NA"
    array_opt <- ifelse(
        gb$RGset@annotation[["array"]] == "IlluminaHumanMethylationEPICv2",
        yes = "EPICV2", no = array_opt1
    )

    superFam <- gb$outList["super family", "predicted"]
    familia <- gb$outList["family", "predicted"]
    classFam <- gb$outList["class", "predicted"]
    subfam <- gb$outList["subclass", "predicted"]

    super_score <- gb$outList["super family", "maxscore"]
    fam_score <- gb$outList["family", "maxscore"]
    class_score <- gb$outList["class", "maxscore"]
    subScore <- gb$outList["subclass", "maxscore"]

    mgmt_df <- as.data.frame(gb$mgmtValues)
    mlh_status <- gb$mlh1Pred$theValue$m.reslt
    mlh_total <- gb$mlh1Pred$theValue$MLH1.pos.loci

    dfNewRed <- data.frame(
        record_id = paste0(gb$dat$sampleID),
        barcode_and_row_column = paste0(colnames(gb$RGset)),
        array_type = array_opt,

        v12_super_fam_pred = gsub(",", "", superFam),
        v12_fam_pred = gsub(",", "", familia),
        v12_class_pred = gsub(",", "", classFam),
        v12_subclass_pred = gsub(",", "", subfam),

        v12_super_fam_score = paste0(super_score),
        v12_fam_score = paste0(fam_score),
        v12_class_score = paste0(class_score),
        v12_subclass_score = paste0(subScore),

        mgmt_status_v12 = paste0(mgmt_df$Status),
        mgmt_estimate_v12 = paste0(mgmt_df$Estimated),
        mgmt_ci_lower_v12 = paste0(mgmt_df$CI_Lower),
        mgmt_ci_upper_v12 = paste0(mgmt_df$CI_Upper),
        mgmt_ci_cutoff_v12 = paste0(mgmt_df$Cutoff)
    )

    if (!nrow(dfNewRed)) {
        warning("No REDCap data to upload", call. = FALSE)
        return(dfNewRed)
    }
    makePost(dfNewRed, gb$rcon)
    return(dfNewRed)
}

import_description <- function(gb) {
    dat_in <- data.frame(
        record_id = paste0(gb$dat$sampleID),
        v12_class_desc = as.character(gb$theRefLi)
    )
    return(invisible(postRedcapOutput(gb$rcon, dat_in, "nothing", gb = gb)))
}

TryREDCap <- function(gb) {
    tryCatch(
        gb$writeRedcapPred(gb$dat$run_id, dfNewRed = gb$GetRedcapDF(gb)),
        error = function(e) {
            try(gb$DebugDataFrame(e, gb), silent = TRUE)
            redcapWarning(paste("REDCap CSV saving failed:", conditionMessage(e)))
        }
    )
}

TryREDCap_v12 <- function(gb) {
    tryCatch(
        writeRedcapPred(gb$dat$run_id, dfNewRed = gb$GetRedcapDF_v12(gb), fi_end = "_Redcap_v12.csv"),
        error = function(e) {
            try(gb$DebugDataFrame(e, gb), silent = TRUE)
            redcapWarning(paste("REDCap CSV saving failed:", conditionMessage(e)))
        }
    )
}

CheckScoreCsv <- function(targets) {
    deskDir <- file.path(fs::path_home(), "Desktop", targets$RunID[1])
    if (!dir.exists(deskDir)) {
        dir.create(deskDir)
    }
}

# Record creation
CreateRedcapRecord <- function(runID = NULL, recordWord = "QC", rd = NULL) {
    msgFunName(redcapLnk, "CreateRedcapRecord")
    if (recordWord == "regular") {
        record_name <- rd
    } else {
        record_name <- paste0(runID, "_", recordWord)
    }

    if (!isTRUE(nzchar(trimws(runID), keepNA = TRUE)) || !hasRedcapIds(record_name)) {
        return(redcapWarning("Missing REDCap run or record ID"))
    }
    result <- redcapRequest(list(
        content = "record", format = "csv", `records[0]` = record_name, `fields[0]` = "record_id"
    ))
    existing <- readRedcapCsv(result)
    if (is.null(existing)) { return(invisible(NULL)) }
    if (nrow(existing) > 0) {
        message(record_name, " already exists in the REDCap database.")
        return(invisible(TRUE))
    }

    new_record_df <- data.frame(record_id = record_name, run_number = runID, stringsAsFactors = FALSE)
    csv_data <- paste(utils::capture.output(utils::write.csv(new_record_df, row.names = FALSE)), collapse = "\n")
    result <- redcapRequest(list(
        content = "record", format = "csv", type = "flat", data = csv_data, returnContent = "count"
    ))
    if (is.null(result)) { return(invisible(NULL)) }
    if (!grepl("^(count[[:space:]]+)?1$", gsub('"', "", result, fixed = TRUE))) {
        return(redcapWarning("REDCap did not confirm record creation"))
    }
    message("Created REDCap Record: ", record_name)
    return(invisible(TRUE))
}

get_latest_record_id <- function() {
    msgFunName(redcapLnk, "get_latest_record_id")
    # Use server time to the nearest minute
    result <- redcapRequest(list(
        content = "log", format = "csv",
        beginTime = format(as.POSIXct(Sys.Date() - 30, tz = Sys.timezone()), "%Y-%m-%d %H:%M"),
        endTime = format(Sys.time(), "%Y-%m-%d %H:%M")
    ))
    logs <- readRedcapCsv(result, c("action", "record", "timestamp"))
    if (is.null(logs)) { return(NULL) }

    creates <- !is.na(logs$action) & grepl("Create", logs$action)
    created_logs <- logs[creates, , drop = FALSE]
    rd_numbs <- !is.na(created_logs$record) & grepl("RD-", created_logs$record)
    created_logs <- created_logs[rd_numbs, , drop = FALSE]

    if (nrow(created_logs) == 0L) {
        return(redcapWarning("No new RD record found in the last 30 days"))
    }

    created_logs$timestamp <- as.POSIXct(
        created_logs$timestamp,
        format = "%Y-%m-%d %H:%M",
        tz = Sys.timezone()
    )
    if (all(is.na(created_logs$timestamp))) {
        return(redcapWarning("Unable to parse REDCap logging timestamps"))
    }

    latest_record <- created_logs$record[which.max(created_logs$timestamp)]
    return(latest_record)
}

name_next_records <- function(latest_record, how_many) {
    msgFunName(redcapLnk, "name_next_records")
    if (is.null(latest_record) || !how_many) { return(character()) }
    parts <- strsplit(latest_record, "-", fixed = TRUE)[[1]]
    prefix <- paste(parts[1], parts[2], sep = "-")
    current_num <- suppressWarnings(as.integer(parts[3]))
    if (is.na(current_num)) { return(redcapWarning("Invalid REDCap record number")) }
    num_width <- nchar(parts[3])
    new_nums <- seq.int(current_num + 1L, current_num + how_many)
    formatted <- formatC(new_nums, width = num_width, flag = "0")
    next_records <- paste(prefix, formatted, sep = "-")
    return(next_records)
}

make_new_rd_number <- function(record_name = NULL, runID) {
    msgFunName(redcapLnk, "make_new_rd_number")
    return(invisible(CreateRedcapRecord(runID = runID, recordWord = "regular", rd = record_name)))
}

fill_missing_rd <- function(samplesSheet, missing_rd) {
    total_missing <- length(which(missing_rd))
    if (!total_missing) { return(samplesSheet) }
    latest_record <- get_latest_record_id()
    if (is.null(latest_record)) { return(samplesSheet) }
    next_records <- name_next_records(latest_record, how_many = total_missing)
    if (is.null(next_records)) { return(samplesSheet) }

    for (rd in next_records) {
        if (!isTRUE(make_new_rd_number(rd, gb$runID))) { return(samplesSheet) }
    }
    samplesSheet[missing_rd, 1] <- next_records
    return(samplesSheet)
}

ensureRedcapRecords <- function(runID, record_ids) {
    record_ids <- unique(as.character(record_ids))
    if (!hasRedcapIds(record_ids)) {
        return(redcapWarning("Missing REDCap record IDs"))
    }

    record_filters <- stats::setNames(
        as.list(record_ids),
        paste0("records[", seq_along(record_ids) - 1L, "]")
    )
    result <- redcapRequest(c(
        list(content = "record", format = "csv", fields = "record_id"), record_filters
    ))
    exist_record <- readRedcapCsv(result)
    if (is.null(exist_record)) { return(invisible(NULL)) }

    missing_rd <- setdiff(record_ids, exist_record$record_id)
    for (rd_num in missing_rd) {
        if (!isTRUE(CreateRedcapRecord(runID, recordWord = "regular", rd = rd_num))) {
            return(invisible(NULL))
        }
    }
    return(invisible(TRUE))
}

# Control samples
NameControl <- function(data, runId) {
    msgFunName(redcapLnk, "NameControl")
    suppressPackageStartupMessages(library("data.table"))
    cntrl <- which(stringr::str_detect(
        data[, 1], pattern = stringr::regex('control', ignore_case = TRUE)))
    if (length(cntrl) >= 1) {
        control_sams <- data[cntrl, 1]
        if (all(stringr::str_detect(control_sams, runId))) { return(data) }
        notNamed <- !stringr::str_detect(string = control_sams, pattern = runId)
        newCntrls <- paste(runId, control_sams[notNamed], sep = "_")
        control_sams[notNamed] <- newCntrls
        if (length(control_sams) > 1) {
            control_sams <- make.unique(control_sams, sep = "_")
        }
        data[cntrl, 1] <- control_sams
    } else {
        warning('No word "control" in RD-number found in samplesheet')
    }
    return(data)
}

CreateControlRecords <- function(cntrl, runID, control_sams) {
    if (length(cntrl) == 1) {
        CreateRedcapRecord(runID = runID, recordWord = "control")
    } else {
        for (sam_idx in seq_along(cntrl)) {
            curr_sam <- control_sams[sam_idx]
            curr_splt <- stringr::str_split_fixed(curr_sam, "_", 2)
            curr_runID <- curr_splt[1, 1]
            curr_recordWord <- curr_splt[1, 2]
            CreateRedcapRecord(runID = curr_runID, recordWord = curr_recordWord)
        }
    }
}

check_control_sam1 <- function(csv_data, cntrl, runID) {
    control_sams <- csv_data[cntrl, 1]
    isNamed <- stringr::str_detect(string = control_sams, pattern = runID)
    if (!all(isNamed)) {
        notNamed <- !isNamed
        newCntrls <- paste(runID, control_sams[notNamed], sep = "_")
        clean_controls <- stringr::str_replace_all(newCntrls, pattern = " ", "-")
        control_sams[notNamed] <- clean_controls
        if (length(control_sams) > 1) {
            control_sams <- make.unique(control_sams, sep = "-")
        }
        csv_data[cntrl, 1] <- control_sams
        CreateControlRecords(cntrl, runID, control_sams)
    } else {
        control_sams <- make.unique(control_sams, sep = "_")
        CreateControlRecords(cntrl, runID, control_sams)
    }
    return(csv_data)
}

# Sample sheet validation
check_rd_numb_db <- function(csv_data) {
    msgFunName(redcapLnk, "check_rd_numb_db")
    is_rd <- grepl("^RD-", csv_data[, 1])
    all_rd <- csv_data[is_rd, 1]
    if (!length(all_rd)) { return(invisible(NULL)) }

    result <- redcapRequest(list(content = "record", format = "csv", `fields[0]` = "record_id"))
    all_records <- readRedcapCsv(result)
    if (is.null(all_records)) { return(invisible(NULL)) }

    current_records <- all_records$record_id[grepl("^RD-", all_records$record_id)]
    for (rd_sam in seq_along(all_rd)) {
        curr_idx <- match(all_rd[rd_sam], csv_data[, 1])
        curr_sam <- csv_data[curr_idx, 1]
        if (curr_sam %in% current_records) {
            message(curr_sam, " ", "exists in REDCap")
            next
        }
        curr_run <- csv_data$RunID[curr_idx]
        CreateRedcapRecord(runID = curr_run, recordWord = "regular", rd = curr_sam)
    }
}

check_csv_data <- function(sheetName = "samplesheet.csv") {
    csv_data <- utils::read.csv(sheetName, strip.white = TRUE)
    toKeep <- !(is.na(csv_data[, 1]) | csv_data[, 1] == 0 | csv_data[, 1] == "")
    if (any(!toKeep)) {
        csv_data <- csv_data[toKeep, ]
        rownames(csv_data) <- NULL
    }

    sheetRunID <- paste0(csv_data$RunID[1])

    if (sheetRunID != gb$runID) {
        message("Batch ID in sheet is: ", sheetRunID)
        message("Batch ID provided is: ", gb$runID)
        if (stringr::str_detect(pattern = "new-template", gb$runID)) {
            message(csv_data$Project[1])
        } else if (!isTRUE(gb$runID == csv_data$Project[1])) {
            return(redcapWarning("Run ID mismatch. Skipping sample sheet changes"))
        }
    }

    runID <- paste0(csv_data$RunID[1])
    cntrl <- which(stringr::str_detect(
        csv_data[, 1], pattern = stringr::regex('control', ignore_case = TRUE)))

    if (length(cntrl) >= 1) {
        csv_data <- check_control_sam1(csv_data, cntrl, runID)
    } else {
        warning("No control found in the samplesheet csv file!")
    }

    check_rd_numb_db(csv_data)

    utils::write.csv(csv_data, file = sheetName, row.names = FALSE, quote = FALSE)

    return(csv_data)
}

ReadSamSheet <- function(runOrder) {
    msgFunName(redcapLnk, "ReadSamSheet")

    wb_path <- gb$GrabSampleSheet()
    if (is.null(wb_path)) { return(as.data.frame(utils::read.csv("samplesheet.csv"))) }

    xlSheets <- readxl::excel_sheets(wb_path)
    redSheet <- as.integer(which(grepl("REDCap", xlSheets) == TRUE))

    message("Excel workbook sheet names:\n")
    message(paste(seq_along(xlSheets), xlSheets, collapse = "\n"))

    if (length(redSheet) == 0) {
        warning('"REDCap" tab name is missing from workbook sheet names!')
        warning("Defaulting to reading sheet index #3 in:\n", wb_path)
        redSheet <- 3
    }

    message(gb$bkGrn("Sheet index containing 'REDCap_Import':", redSheet), "\n")
    redcap_tab_raw <- as.data.frame(
        readxl::read_excel(wb_path, sheet = redSheet, range = "A1:S97", col_types = "text")
    )
    last_row <- is.na(redcap_tab_raw[, 1]) | redcap_tab_raw[, 1] == 0
    cuttoff_idx <- match(TRUE, last_row, nomatch = nrow(redcap_tab_raw) + 1L) - 1L
    redcap_tab_df <- redcap_tab_raw[seq_len(cuttoff_idx), ]
    dotColName <- stringr::str_detect(colnames(redcap_tab_df), pattern = "^\\.\\.\\.")

    if (any(dotColName)) {
        redcap_tab_df <- redcap_tab_df[, !dotColName]
    }

    csv_sheet <- dir(path = getwd(), pattern = "samplesheet.csv")
    csv_sheet_df <- as.data.frame(utils::read.csv(csv_sheet))
    if (nrow(csv_sheet_df) != nrow(redcap_tab_df)) {
        return(redcapWarning("REDCap and sample sheet row counts differ"))
    }
    na_val <- is.na(csv_sheet_df)
    if (any(na_val)) {
        csv_sheet_df[na_val] <- ""
    }

    na_val <- is.na(redcap_tab_df)
    if (any(na_val)) {
        redcap_tab_df[na_val] <- ""
    }
    for (n_row in seq_len(nrow(csv_sheet_df))) {
        curr_csv_id <- csv_sheet_df[n_row, c("DNA_Number", "MP_num")]
        curr_red_id <- redcap_tab_df[n_row, c("b_number", "tm_number")]
        message("curr_csv_id: ", paste(curr_csv_id, collapse = "_"), " & ",
                "curr_red_id: ", paste(curr_red_id, collapse = "_"))
        if (!isTRUE(all(curr_csv_id == curr_red_id))) {
            return(redcapWarning(paste("REDCap sample mismatch at row", n_row)))
        }
        redcap_tab_df[n_row, "record_id"] <- csv_sheet_df[n_row, 1]
    }

    message(gb$bkGrn("REDCap sheet:"))
    gb$msg_df(redcap_tab_df)
    missing_rd <- is.na(redcap_tab_df$record_id) | redcap_tab_df$record_id %in% c("0", "")

    if (any(missing_rd)) {
        warning(paste("Sample #", which(missing_rd), "is missing an RD-number!\n"))
        message(gb$bkRed("Creating new RD for sample #", which(missing_rd),
                      "from SampleSheet!\n"))
        redcap_tab_df <- fill_missing_rd(redcap_tab_df, missing_rd)
    }

    return(redcap_tab_df)
}

Check_sam_csv <- function(runOrder) {
    msgFunName(redcapLnk, "Check_sam_csv")

    require(rmarkdown)

    isMC <- stringr::str_detect(gb$runID, "MGDM") | stringr::str_detect(gb$runID, "MC")
    is_validation <- stringr::str_detect(gb$runID, "VAL")
    is_research <- grepl("MR", gb$runID)
    redcap_tab_df <- tryCatch(ReadSamSheet(runOrder), error = function(e) {
        redcapWarning(paste("Could not read the REDCap worksheet:", conditionMessage(e)))
    })
    if (is_validation) {
        gb$CopyRmdFile(gb$runID, gb$reportMd)
    }
    if (is.null(redcap_tab_df)) { return(NULL) }

    if (isMC && !is_validation && !is_research) {
        redcap_tab_df <- NameControl(redcap_tab_df, redcap_tab_df$run_number[1])
    }
    all_unique <- !anyDuplicated(redcap_tab_df[, 1])
    if (!all_unique || !hasRedcapIds(redcap_tab_df[, 1])) {
        warning("Missing or duplicate RD numbers. Keeping existing row names", call. = FALSE)
        return(redcap_tab_df)
    }
    rownames(redcap_tab_df) <- redcap_tab_df[, 1]
    return(redcap_tab_df)
}

# Run data and imports
get_red_csv <- function(runID) {
    desk_dir <- file.path(fs::path_home(), "Desktop", runID)
    if (!dir.exists(desk_dir)) {
        desk_dir <- dir(file.path(fs::path_home(), "Desktop"), pattern = runID)[1]
    }
    redCsv <- file.path(desk_dir, paste0(runID, "_Redcap.csv"))
    if (!file.exists(redCsv)) {
        redCsv <- dir(getwd(), pattern = "_Redcap.csv", full.names = TRUE)[1]
    }
    return(redCsv)
}

merge_xlsm_redcap_data <- function(runID) {
    msgFunName(redcapLnk, "merge_xlsm_redcap_data")
    redCsv <- get_red_csv(runID)
    xlsm_sheet <- dir(getwd(), pattern = "*.xlsm")[1]
    import_data <- readxl::read_excel(path = xlsm_sheet, sheet = "REDCap_Import", n_max = 100)
    last_zero <- match("0", as.character(import_data$record_id), nomatch = nrow(import_data) + 1L)
    last_naVal <- match(TRUE, is.na(import_data$record_id), nomatch = nrow(import_data) + 1L)
    cutoff_idx <- min(last_zero, last_naVal) - 1L
    if (!cutoff_idx) { return(redcapWarning("No records in the REDCap worksheet")) }
    scores_data <- unique(utils::read.csv(redCsv))
    import_data <- import_data[seq_len(cutoff_idx), ]

    common_cols <- setdiff(colnames(import_data), colnames(scores_data))

    merged_data <- merge(
        x = scores_data,
        y = import_data[, c("record_id", common_cols), drop = FALSE],
        by = "record_id",
        all.x = TRUE,
        sort = FALSE
    )

    merged_data[is.na(merged_data)] <- ""
    return(unique(merged_data))
}

prepareRedcapData <- function(runID) {
    merged_data <- merge_xlsm_redcap_data(runID)
    if (is.null(merged_data) || !nrow(merged_data)) { return(merged_data) }
    if (length(merged_data$sex) == 0) {
        merged_data$sex <- ""
    } else {
        merged_data$sex <- tolower(merged_data$sex)
        merged_data$sex[!merged_data$sex %in% c("male", "female")] <- ""
    }
    return(merged_data)
}

ImportRedcap <- function(data, logfile) {
    msgFunName(redcapLnk, "ImportRedcap")
    if (is.null(data) || !nrow(data)) { return(invisible(NULL)) }
    if (any(vapply(data, is.factor, logical(1)))) {
        return(redcapWarning("Convert factors to REDCap raw codes before importing", logfile))
    }
    result <- postRedcapOutput(NULL, data, "ids", logfile)
    if (is.null(result)) { return(invisible(NULL)) }
    redcapLog(logfile, paste0("Imported IDs: ", result))
    return(invisible(result))
}

importRunRecords <- function(runID) {
    merged_data <- tryCatch(prepareRedcapData(runID), error = function(e) {
        redcapWarning(paste("Could not prepare REDCap data:", conditionMessage(e)), "REDCapImportLog.txt")
    })
    if (is.null(merged_data) || !nrow(merged_data)) { return(invisible(NULL)) }
    if (!isTRUE(ensureRedcapRecords(runID, merged_data$record_id))) { return(invisible(NULL)) }
    message("Importing scores and sample information to REDCap...")
    return(invisible(ImportRedcap(merged_data, "REDCapImportLog.txt")))
}

# Retry reports for records missing from the export
final_upload_check <- function() {
    samList <- tryCatch(utils::read.csv("samplesheet.csv")[, 1], error = function(e) {
        redcapWarning("Could not read samplesheet.csv for the REDCap upload check")
    })
    if (is.null(samList)) { return(invisible(NULL)) }
    rd_numbers <- samList[grepl("RD", samList)]
    if (length(rd_numbers) == 0L) { return(invisible(NULL)) }

    record_filters <- stats::setNames(
        as.list(as.character(rd_numbers)),
        paste0("records[", seq_along(rd_numbers) - 1L, "]")
    )
    result <- redcapRequest(c(
        list(content = "record", format = "csv", `fields[0]` = "record_id", `fields[1]` = "classifier_pdf"),
        record_filters
    ))
    fetched_rds <- readRedcapCsv(result)
    if (is.null(fetched_rds)) { return(invisible(NULL)) }

    missing_rds <- !rd_numbers %in% fetched_rds$record_id
    if (!any(missing_rds)) { return(invisible(NULL)) }
    to_upload <- rd_numbers[missing_rds]
    message("Missing REDCap reports: ", paste(to_upload, collapse = ", "))
    all_reports <- dir(getwd(), pattern = "\\.html$", full.names = TRUE)

    for (rd in to_upload) {
        rd_html <- all_reports[grepl(rd, basename(all_reports), fixed = TRUE)]
        if (length(rd_html) != 1L) {
            warning("Expected one HTML report for ", rd, ". Skipping upload", call. = FALSE)
            next
        }
        response <- redcapRequest(
            list(content = "file", action = "import", record = rd, field = "classifier_pdf",
                 file = httr::upload_file(rd_html)),
            encode = "multipart"
        )
        if (is.null(response)) { next }
        message("Uploaded report to REDCap for ", rd)
    }
}

# Completion notification
launchEmailNotify <- function(runID) {
    msgFunName(redcapLnk, "launchEmailNotify")

    isMC <- sjmisc::str_contains(runID, "MGDM") | sjmisc::str_contains(runID, "MC")
    is_validation <- sjmisc::str_contains(runID, "VAL")

    if (is_validation) { return(message("Run is Validation. No email will be generated")) }
    if (sjmisc::str_contains(runID, "EPICV1")) {
        return(message("Run is Validation. No email will be generated"))
    }

    com <- ifelse(isMC, "sample_qc", "sample_research")
    record_df <- data.frame(
        record_id = paste0(runID, "_QC"),
        run_number = runID,
        year_email = format(Sys.Date(), "%Y"),
        comments = com,
        stringsAsFactors = FALSE
    )
    csv_data <- paste(utils::capture.output(utils::write.csv(record_df, row.names = FALSE, na = "")), collapse = "\n")
    res <- redcapRequest(list(
        content = "record", format = "csv", type = "flat", overwriteBehavior = "overwrite",
        returnContent = "ids", data = csv_data
    ))
    if (is.null(res)) { return(invisible(NULL)) }
    message(gb$bkBlu("Check email to confirm notification created for", trimws(res)))
}
