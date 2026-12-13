#!/usr/bin/env Rscript
## Script name: pipelineHelper.R
## Purpose: source of global scripts to help execute Methylation Pipeline
## Date Created: August 5, 2021
## Version: 1.0.2
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2026

gb <- globalenv(); assign("gb", gb)
dsh = "-----------"
bky <- function(...) {crayon::black$bgYellow$bold(paste(...))}
bkRed <- function(...) {crayon::bgRed$bold$white(paste(...))}
bkGrn <- function(...) {crayon::black$bgGreen$bold(paste(...))}
bkBlu <- function(...) {crayon::bgBlue$bold$white(paste(...))}

gb$redcapUp <- redcapUp <- FALSE

# Global Variables ----------------------------------
apiLink = "https://redcap.nyumc.org/apps/redcap/api/"
reportMd <- "/Volumes/CBioinformatics/Methylation/EPIC_V2_report_2.Rmd"
QC_file <- file.path(fs::path_home(),"Methyl_QC.Rmd")
METH_GIT <- "https://github.com/NYU-Molecular-Pathology/Methylation"
pipeLnk <- file.path(METH_GIT, "tree/main/R/pipelineHelper.R")

gb$UPLOAD_LOG_TSV <- "redcap_failed_file_uploads.tsv"

cbioLn <- switch(
    Sys.info()[['sysname']],
    "Darwin" = "/Volumes/CBioinformatics/Methylation/classifiers",
    "Linux" = "/gpfs/data/molecpathlab/production/Methylation/classifiers"
)

# List of three mount paths needed to run the pipleine
critical_mounts <- c(
    "/Volumes/CBioinformatics/Methylation",
    "/Volumes/molecular/",
    "/Volumes/snudem01labspace/idats"
)
researchMount = "smb://research-cifs.nyumc.org/Research/"
molecularDrive = "smb://shares-cifs.nyumc.org/apps"

# Message Functions and Variables for Debugging -------------------------------
msgFunName <- function(pthLnk, funNam) {
    message("Executing function: ", bky(funNam), " from RScript in:", pthLnk)
}

msgParams <- function(...) {
    args <- list(...)
    names <- sapply(substitute(list(...))[-1], deparse)
    
    message(bkGrn("Params passed:"))
    for (i in seq_along(args)) {
        message(names[i], ": ", capture.output(print(args[[i]])), sep = "")
    }
}

# Helper function to return the index of priority selected samples first ------
reOrderRun <- function(selectRDs, sh="samplesheet.csv") {
    msgFunName(pipeLnk,"reOrderRun"); msgParams(selectRDs, sh)
    
    if (is.null(selectRDs)) {return(NULL)}
    allRd <- as.data.frame(read.csv(sh))
    runFirst <- which(allRd[,1] %in% selectRDs)
    runAfter <- which(!(allRd[,1] %in% selectRDs))
    return(c(runFirst,runAfter))
}


SetKnitProgress <- function() {
    suppressPackageStartupMessages(library("knitr"))
    suppressPackageStartupMessages(library("progressr"))
    suppressPackageStartupMessages(library("cli"))
    knitr::opts_knit$set(verbose = TRUE)
    options(knitr.package.verbose = FALSE)
    progressr::handlers(global = TRUE)
    progressr::handlers("cli")
    options(rmarkdown.render.message = FALSE)
    options(
        knitr.progress.fun = function(total, labels) {
            p <- progressr::progressor(
                steps = total,
                along = labels,
                trace = TRUE,
                auto_finish = FALSE,
                on_exit = FALSE
            )
            list(
                update = function(i) {
                    p(message = sprintf('Current Chunk: %s......', labels[i]),
                      class = "sticky")
                    newLab <- ifelse(labels[i] == "", "In-line Code", labels[i])
                    message("Chunk #", i, ": ", newLab, " - ",
                            round((i / total) * 100), "% complete")
                },
                done = function() p(type = 'finish')
            )
        }
    )
}

check_html_file_sizes <- function(meth_dir) {
    msgFunName(pipeLnk,"check_html_file_sizes")
    html_files <- list.files(meth_dir, pattern = "\\.html$", full.names = TRUE)
    
    if (length(html_files) == 0) {
        warning("No HTML files found in the directory.")
        return(invisible(NULL))
    }
    
    # Iterate through files and check their sizes
    for (file in html_files) {
        file_size_mb <- file.info(file)$size / (1024 * 1024)
        if (file_size_mb < 1) {
            warning(sprintf("File '%s' is smaller than 1MB (%.2f MB).", basename(file), file_size_mb))
        }
    }
    
    message("File size check completed.")
}

CopyRmdFile <- function(runID, rmdFile) {
    msgFunName(pipeLnk, "CopyRmdFile")
    message("runID: ", runID, " rmdFile: ",rmdFile)
    if (!file.exists(rmdFile)) {
        message(bkRed("rmdFile.rmd not found:"), "\n", rmdFile)
    }
    qcFileName = paste0(runID, "_QC.html") # output file name
    if (stringr::str_detect(rmdFile, pattern = "QC") == T) {
        if (file.exists(file.path(getwd(), qcFileName))) {
            warning(qcFileName, " Already Exists! Detete file to output new QC")
            return(NULL)
        }
    }else{
        if (file.exists(file.path(getwd(), rmdFile))) {
            warning(rmdFile, " Already Exists! Detete file to output new rmd")
            return(NULL)
        }
    }
    file.copy(
        from = rmdFile,
        to = file.path(getwd(), basename(rmdFile)),
        copy.mode = F,
        overwrite = F
    )
    return(qcFileName)
}


getRGset <- function(runPath, sentrix) {
    msgFunName(pipeLnk,"getRGset")
    barcode = stringr::str_split_fixed(sentrix, "_", 2)[1]
    RGsetEpic <- minfi::read.metharray(file.path(runPath, sentrix),
                                       verbose = T, force = T)
    aEpic = c(array = "IlluminaHumanMethylationEPIC", annotation = "ilm10b4.hg19")
    a450k = c(array = "IlluminaHumanMethylation450k", annotation = "ilmn12.hg19")
    arrayAnno <- RGsetEpic@annotation[['array']]
    if (arrayAnno == "IlluminaHumanMethylationEPICv2") {
        is_validation <- T
        is_validation <<- T
        return(RGsetEpic)
    }
    if (arrayAnno == "IlluminaHumanMethylationEPIC") {
        return(RGsetEpic)
    }
    if (arrayAnno == "IlluminaHumanMethylation450k") {
        RGsetEpic@annotation = a450k
        return(RGsetEpic)
    }
    if (as.numeric(barcode) <= as.numeric("204220033000")) {
        RGsetEpic@annotation = a450k
    } else{
        RGsetEpic@annotation = aEpic
    }
    return(RGsetEpic)
}


CheckSampleQCmetrics <- function(runID) {
    msgFunName(pipeLnk, "CheckSampleQCmetrics")
    qcValsFile <- dir(getwd(), pattern = "qc_data.csv", full.names = TRUE)[1]
    if (!file.exists(qcValsFile)) {
        stop("File not found: ", qcValsFile)
    }
    
    qc_cols <- c(
        "RD.number",
        "Log2sqrt.M.U.",
        "log2sqrt.R.G.",
        "BS_log2sqrt.R.G.",
        "log2sqrt.H.L.",
        "Pvalue"
    )
    qcVals <- as.data.frame(read.csv(qcValsFile)[qc_cols])
    qcVals <- gb$NameControl(qcVals, runID)
    qcVals[is.na(qcVals)] <- 0
    qcVals$Passed_SI <- as.integer(qcVals$Log2sqrt.M.U. <= 9.0)
    qcVals$Passed_BP <- as.integer(qcVals$log2sqrt.R.G. <= 11.0)
    qcVals$Passed_BS <- as.integer(qcVals$BS_log2sqrt.R.G. <= 10.0)
    qcVals$Passed_HC <- as.integer(qcVals$log2sqrt.H.L. <= 12.75)
    qcVals$Passed_NC <- as.integer(qcVals$Pvalue <= 0.95)
    qcVals$passed_qc <- with(qcVals, Passed_SI + Passed_BP + Passed_BS + Passed_HC + Passed_NC)
    qcVals$passed_qc <- ifelse(qcVals$passed_qc < 2, "yes", "no")
    final_qc <- data.frame(record_id = qcVals$RD.number,
                           qc_passed = qcVals$passed_qc)
    currVals <- final_qc$passed_qc
    if (any(is.na(currVals))) {
        final_qc$passed_qc[is.na(currVals)] <- "no"
    }
    return(final_qc)
}

my_html_document <- function(...) {
    msgFunName(pipeLnk,"my_html_document")
    fmt <- rmarkdown::html_document(...)
    fmt$pandoc$convert_fun <- function(input, output, from, to, ...) {
        # Call pandoc_convert with verbose = FALSE
        rmarkdown::pandoc_convert(input = input, to = to, from = from,
                                  output = output, verbose = FALSE)
    }
    fmt
}

# QC REPORT maker: knits the QC RMD file --------------------------------------
generateQCreport <- function(runID = NULL) {
    msgFunName(pipeLnk, "generateQCreport")
    if (is.null(runID)) {
        runID <- paste0(basename(getwd()))
    }
    qcFileName <- CopyRmdFile(runID, gb$QC_file)
    if (!is.null(qcFileName)) {
        outQCpath <- file.path(getwd(), qcFileName)
        rmdToKnit <- dir(getwd(), "*QC.Rmd", full.names = T)[1]
        deskRunDir <- file.path(fs::path_home(), "Desktop", runID)
        message("Knitting RMD file:\n", rmdToKnit, "\nWith params:")
        message(paste0(capture.output(
            data.frame(
                runID = runID,
                baseDir = deskRunDir,
                knitDir = getwd()
            )
        ), collapse = "\n"))
        runID_knit <- runID
        if (stringr::str_detect(pattern = "new-template", runID)) {
            runID_knit <- stringr::str_remove_all(runID, pattern = "-new-template")
        }
        
        rmarkdown::render(
            rmdToKnit,
            output_file = outQCpath,
            quiet = TRUE,
            output_format = "html_document",
            params = list(runID = runID_knit,
                          baseDir = deskRunDir,
                          knitDir = getwd())
        )
        qcCache <- stringr::str_replace_all(string = rmdToKnit, ".Rmd", "_cache")
        if (dir.exists(qcCache)) unlink(qcCache, recursive = TRUE)  # clear cache
        try(gb$uploadToRedcap(outQCpath, FALSE), silent = TRUE)
    } else{
        message("Skipping QC render: QC file already exists in the directory!")
        message(bkRed("Delete QC rmd and QC.html to generate new output."))
    }
}


# Sends an email notification that the run is complete from redcap admin ------
launchEmailNotify <- function(runID) {
    msgFunName(pipeLnk, "launchEmailNotify")
    
    isMC <- sjmisc::str_contains(runID, "MGDM") |
        sjmisc::str_contains(runID, "MC")
    is_validation <- sjmisc::str_contains(runID, "VAL")
    
    if (is_validation) {
        return(message("Run is Validation. No email will be generated"))
    }
    if (sjmisc::str_contains(runID, "EPICV1")) {
        return(message("Run is Validation. No email will be generated"))
    }
    
    com <- ifelse(isMC, "sample_qc", "sample_research")
    record_df <- data.frame(
        record_id = paste0(runID, "_QC"),
        comments = com,
        stringsAsFactors = FALSE
    )
    
    csv_data <- paste(
        utils::capture.output(
            utils::write.csv(record_df, row.names = FALSE, na = "")
        ),
        collapse = "\n"
    )
    
    response <- httr::POST(
        gb$apiLink,
        body = list(
            token = gb$ApiToken,
            content = "record",
            format = "csv",
            type = "flat",
            overwriteBehavior = "overwrite",
            returnContent = "ids",
            data = csv_data
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    res <- httr::content(response, as = "text", encoding = "UTF-8")
    message(bkBlu("Check email to confirm notification created for", trimws(res)))
}


#' Check for and Create a REDCap Record if It Does Not Exist
#'
#' This function checks whether a record with a given record_name exists in the REDCap database.
#' If the record is not found, it creates a new record with that record_name.
#'
#' @param runID The pipeline run identifier.
#' @param recordWord Record suffix or "regular" for a specified RD-number.
#' @param rd The record ID when recordWord is "regular".
#'
#' @return Invisibly returns NULL for an existing record; otherwise prints a creation message.
#'
CreateRedcapRecord <- function(runID = NULL, recordWord = "QC", rd = NULL) {
    msgFunName(pipeLnk, "CreateRedcapRecord")
    if (recordWord != "QC" & recordWord == "regular") {
        record_name <- rd
    } else {
        record_name <- paste0(runID, "_", recordWord)
    }
    
    # Check whether the record already exists
    response <- httr::POST(
        gb$apiLink,
        body = list(
            token = gb$ApiToken,
            content = "record",
            format = "csv",
            `records[0]` = record_name,
            `fields[0]` = "record_id"
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    result <- httr::content(response, as = "text", encoding = "UTF-8")
    existing <- if (nzchar(trimws(result))) {
        utils::read.csv(text = result, colClasses = "character")
    } else {
        data.frame()
    }
    
    if (nrow(existing) > 0) {
        message(record_name, " already exists in the REDCap database.")
        return(invisible(NULL))
    }
    
    # Create the new record
    new_record_df <- data.frame(
        record_id = record_name,
        run_number = runID,
        stringsAsFactors = FALSE
    )
    
    csv_data <- paste(
        utils::capture.output(utils::write.csv(new_record_df, row.names = FALSE)),
        collapse = "\n"
    )
    
    response <- httr::POST(
        gb$apiLink,
        body = list(
            token = gb$ApiToken,
            content = "record",
            format = "csv",
            type = "flat",
            data = csv_data,
            returnContent = "count"
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    message("Created REDCap Record: ", record_name)
    
}

# Checks if the QC File will be read ------------------------------------------
checkRunOutput <- function(runID) {
    msgFunName(pipeLnk,"checkRunOutput")
    base_run <- runID
    is_new <- stringr::str_detect(runID, pattern = "new")
    if (is_new == TRUE) {
        runID <- stringr::str_split_fixed(runID, pattern = "-new", 2)[, 1]
    }
    redcapFi <- paste0(runID,"_Redcap.csv")
    csvLocation <- file.path(fs::path_home(),"Desktop", runID, redcapFi)
    
    if (is_new == TRUE) {
        csv_old_dir <- file.path(fs::path_home(),"Desktop", runID)
        csv_file_old <- dir(csv_old_dir, pattern = "_Redcap.csv", full.names = TRUE)[1]
        new_red_csv <- paste0(base_run, "_Redcap.csv")
        csv_new_dir <- file.path(fs::path_home(),"Desktop", base_run, new_red_csv)
        file.copy(csv_file_old, csv_new_dir, overwrite = TRUE, copy.mode = TRUE)
    }
    
    if (!file.exists(csvLocation)) {
        message(bkRed("File not found:")," ", csvLocation)
        message("QC Report may generate without the Summary Table which needs ", bkGrn(redcapFi))
    } else{
        outputPath <- getwd()
        if (file.exists(file.path(getwd(), redcapFi))) {
            outputPath <- file.path(getwd(), paste0(Sys.Date(), "_", redcapFi))
        }
        message("Copying file: ", outputPath)
        fs::file_copy(path = csvLocation, new_path = outputPath, overwrite = TRUE)
    }
}

# Gets rid of Desktop files if run is successful ------------------------------
tidyUpFiles <- function(runID) {
    msgFunName(pipeLnk,"tidyUpFiles")
    deskDir <- file.path(fs::path_home(), "Desktop", runID)
    backupD <- file.path(gb$methDir, "csvRedcap")
    if (!dir.exists(backupD)) dir.create(backupD)
    file.copy(
        deskDir,
        backupD,
        overwrite = T,
        recursive = T,
        copy.mode = T
    )
    unlink(deskDir, T, T)
}


msgProgress <- function(msg, i, samList) {
    startEnd <- ifelse(msg == 1, "Now Running Index", "Completed Report")
    nOfTotal <- paste(i, "of", length(samList), dsh)
    cat("\n", bky(dsh, startEnd , nOfTotal),"\n")
}


msgRunUp <- function(sampleID, run_id, senLi) {
    message("\nsamplename_data = ", bkBlu(sampleID),
            "\nrun_id = ", bkBlu(run_id),
            "\npathEpic: ", bkBlu(file.path(getwd(), senLi)))
}


msgSamSheet <- function(samSh) {
    if (length(samSh) > 1) {
        message(bkRed("Multiple samplesheets found:"))
        cat(samSh, sep = "\n")
        samSh <- samSh[stringr::str_detect(samSh, pattern = "\\$", negate = T)]
        message(bkGrn("Reading the following .xlsm in current directory:"))
    } else{message(bkGrn("Reading the following .xlsm in current directory:"))}
    cat(samSh, sep = "\n")
    stopifnot(!length(samSh) > 1)
    return(samSh)
}


getRunData <- function(single_data, fi_end = ".html") {
    if (is.null(single_data)) {
        stop((bkRed("single_data is NULL: Check the SampleSheet.csv in the directory")))
    }
    
    tech1 <- nTech2 <- ""
    if (ncol(single_data) >= 10) {
        tech1 <- paste0(single_data[, 9])
        nTech2 <- paste0(single_data[, 10])
    }
    
    dat <- data.frame(
        sampleID  = paste0(single_data[, "Sample_Name"]),
        bnumber   = paste0(single_data[, "DNA_Number"]),
        senLi     = paste0(single_data[, "SentrixID_Pos"]),
        run_id    = paste0(single_data[, "RunID"]),
        mp_number = paste0(single_data[, "MP_num"]),
        tech      = tech1,
        tech2     = nTech2,
        outFi     = paste0(single_data[, 1], fi_end)
    )
    
    message(paste(capture.output(dat), collapse = "\n"))
    return(dat)
}


NameControl <- function(data, runId) {
    msgFunName(pipeLnk,"NameControl")
    suppressPackageStartupMessages(library("data.table"))
    cntrl <- which(stringr::str_detect(
        data[, 1], pattern = stringr::regex('control', ignore_case = T)))
    if (length(cntrl) >= 1) {
        control_sams <- data[cntrl, 1]
        if (all(stringr::str_detect(control_sams, runId))) {
            return(data)
        }
        notNamed <- !stringr::str_detect(string = control_sams, pattern = runId)
        newCntrls <- paste(runId, control_sams[notNamed], sep = "_")
        control_sams[notNamed] <- newCntrls
        if (length(control_sams) > 1) {
            control_sams <- make.unique(control_sams, sep = "_")
        }
        data[cntrl, 1] <- control_sams
    } else{
        warning('No word "control" in RD-number found in samplesheet')
    }
    return(data)
}


get_latest_record_id <- function() {
    msgFunName(pipeLnk,"get_latest_record_id")
    # REDCap logging uses the server's local time, formatted to minutes.
    response <- httr::POST(
        gb$apiLink,
        body = list(
            token = gb$ApiToken,
            content = "log",
            format = "csv",
            beginTime = format(
                as.POSIXct(Sys.Date() - 30, tz = Sys.timezone()),
                "%Y-%m-%d %H:%M"
            ),
            endTime = format(Sys.time(), "%Y-%m-%d %H:%M")
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    result <- httr::content(response, as = "text", encoding = "UTF-8")
    if (!nzchar(trimws(result))) {
        stop("No REDCap logging entries were returned in the last 30 days.")
    }
    
    logs <- utils::read.csv(text = result, colClasses = "character")
    if (!all(c("action", "record", "timestamp") %in% names(logs))) {
        stop("Unexpected REDCap logging response: missing expected columns.")
    }
    
    creates <- !is.na(logs$action) & grepl("Create", logs$action)
    created_logs <- logs[creates, , drop = FALSE]
    rd_numbs <- !is.na(created_logs$record) & grepl("RD-", created_logs$record)
    created_logs <- created_logs[rd_numbs, , drop = FALSE]
    
    if (nrow(created_logs) == 0L) {
        stop("No newly created RD- record was found in the last 30 days.")
    }
    
    created_logs$timestamp <- as.POSIXct(
        created_logs$timestamp,
        format = "%Y-%m-%d %H:%M",
        tz = Sys.timezone()
    )
    if (all(is.na(created_logs$timestamp))) {
        stop("Unable to parse REDCap logging timestamps.")
    }
    
    latest_record <- created_logs$record[which.max(created_logs$timestamp)]
    return(latest_record)
}


name_next_records <- function(latest_record, how_many) {
    msgFunName(pipeLnk,"name_next_records")
    parts <- strsplit(latest_record, "-", fixed = TRUE)[[1]]
    prefix <- paste(parts[1], parts[2], sep = "-")
    current_num <- as.integer(parts[3])
    num_width <- nchar(parts[3])
    new_nums <- seq.int(current_num + 1L, current_num + how_many)
    formatted <- formatC(new_nums, width = num_width, flag = "0")
    next_records <- paste(prefix, formatted, sep = "-")
    return(next_records)
}


make_new_rd_number <- function(record_name = NULL, runID) {
    msgFunName(pipeLnk,"make_new_rd_number")
    # Reuse the httr-based existence check and record creation.
    CreateRedcapRecord(runID = runID, recordWord = "regular", rd = record_name)
}


# Generates new RD-numbers in REDCap from last created and assigns sheet
fill_missing_rd <- function(samplesSheet, missing_rd) {
    total_missing <- length(which(missing_rd == T))
    latest_record <- get_latest_record_id()
    next_records <- name_next_records(latest_record, how_many = total_missing)
    
    for (rd in next_records) {
        make_new_rd_number(rd, gb$runID)
    }
    samplesSheet[missing_rd, 1] <- next_records
    return(samplesSheet)
}


# Reads both xlsx RC sheet and csv sample sheet to ensure rows match in dataframes
# Returns the REDCap sample data frame
ReadSamSheet <- function(runOrder) {
    msgFunName(pipeLnk, "ReadSamSheet")
    msgParams("runOrder")
    msgParams(runOrder)
    
    wb_path <- gb$GrabSampleSheet()
    if (is.null(wb_path)) {
        return(as.data.frame(read.csv("samplesheet.csv")))
    }
    
    xlSheets <- readxl::excel_sheets(wb_path)
    redSheet <- as.integer(which(grepl("REDCap", xlSheets) == TRUE))
    
    message("Excel workbook sheet names:\n")
    message(paste(1:length(xlSheets), xlSheets, collapse = "\n"))
    
    if (length(redSheet) == 0) {
        warning('"REDCap" tab name is missing from workbook sheet names!')
        warning("Defaulting to reading sheet index #3 in:\n", wb_path)
        redSheet <- 3
    }
    
    message(bkGrn("Sheet index containing 'REDCap_Import':", redSheet), "\n")
    redcap_tab_raw <- readxl::read_excel(wb_path, sheet = redSheet, range = "A1:S97",
                                         col_types = c("text")) %>% as.data.frame()
    last_row <- is.na(redcap_tab_raw[, 1]) | redcap_tab_raw[, 1] == 0
    cuttoff_idx <- as.integer(which(last_row)[1]) - 1
    
    redcap_tab_df <- redcap_tab_raw[1:cuttoff_idx, ]
    dotColName <- stringr::str_detect(colnames(redcap_tab_df), pattern = "^\\.\\.\\.")
    
    if (any(dotColName)) {
        redcap_tab_df <- redcap_tab_df[, !dotColName]
    }
    
    csv_sheet <- dir(path = getwd(), pattern = "samplesheet.csv")
    csv_sheet_df <- as.data.frame(read.csv(csv_sheet))
    stopifnot(nrow(csv_sheet_df) == nrow(redcap_tab_df))
    na_val <- is.na(csv_sheet_df)
    if (any(na_val)) {
        csv_sheet_df[na_val] <- ""
    }
    
    na_val <- is.na(redcap_tab_df)
    if (any(na_val)) {
        redcap_tab_df[na_val] <- ""
    }
    
    for (n_row in 1:nrow(csv_sheet_df)) {
        curr_csv_id <- csv_sheet_df[n_row, c("DNA_Number", "MP_num")]
        curr_red_id <- redcap_tab_df[n_row, c("b_number", "tm_number")]
        message("curr_csv_id: ", paste(curr_csv_id, collapse = "_"), " & ",
                "curr_red_id: ", paste(curr_red_id, collapse = "_"))
        stopifnot(all(curr_csv_id == curr_red_id))
        redcap_tab_df[n_row, "record_id"] <- csv_sheet_df[n_row, 1]
    }
    
    message(bkGrn("REDCap sheet:"))
    gb$msg_df(redcap_tab_df)
    
    missing_rd <- redcap_tab_df$record_id == 0 | is.na(redcap_tab_df$record_id)
    
    if (any(missing_rd)) {
        warning(paste("Sample #", which(missing_rd), "is missing an RD-number!\n"))
        message(bkRed("Creating new RD for sample #", which(missing_rd),
                      "from SampleSheet!\n"))
        #redcap_tab_df <- redcap_tab_df[!missing_rd, ]
        redcap_tab_df <- fill_missing_rd(redcap_tab_df, missing_rd)
    }
    
    return(redcap_tab_df)
}

# FUN: Parses the WetLab .xlsm sheet in the current directory -----------------
Check_sam_csv <- function(runOrder) {
    msgFunName(pipeLnk, "Check_sam_csv")
    msgParams("runOrder")
    msgParams(runOrder)
    
    require(rmarkdown)
    
    isMC <- stringr::str_detect(gb$runID, "MGDM") |
        stringr::str_detect(gb$runID, "MC")
    is_validation <- stringr::str_detect(gb$runID, "VAL")
    is_research <- grepl("MR", gb$runID)
    
    redcap_tab_df <- ReadSamSheet(runOrder)
    if (is_validation) {
        reportMd <<-
            "/Volumes/CBioinformatics/Methylation/EPIC_V2_report_2.Rmd"
        CopyRmdFile(gb$runID, reportMd)
    }
    
    if (isMC == TRUE & is_validation == F & is_research == F) {
        redcap_tab_df <- NameControl(redcap_tab_df, redcap_tab_df$run_number[1])
    }
    
    stopifnot(!is.null(redcap_tab_df))
    all_unique <- !anyDuplicated(redcap_tab_df[, 1])
    if (!all_unique) {
        message("Not all RD-numbers are unique in redcap_tab_df!")
    }
    rownames(redcap_tab_df) <- redcap_tab_df[,1]
    return(redcap_tab_df)
}


getRunList <- function(data, samList) {
    msgFunName(pipeLnk, "getRunList")
    all_html <- dir(pattern = ".html")
    if (length(all_html) == 0) {
        return(samList)
    }
    toRun <- unlist(lapply(samList, FUN = function(i) {
        currSam <- data[i, 1]
        if (any(stringr::str_detect(all_html, pattern = currSam))) {
            message(bky(basename(currSam), "already exists! Skipping..."),"\n")
        }else{return(i)}
    }))
    return(toRun)
}


make_knit_report <- function(dat, reportMd, params_init) {
    rmarkdown::render(
        input = reportMd, output_format = "html_document",
        output_file = file.path(getwd(), paste0(dat$outFi)),
        output_dir = getwd(), knit_root_dir = getwd(),
        clean = TRUE, quiet = FALSE,
        output_options = list(self_contained = TRUE, clean_supporting = TRUE),
        params = params_init
    )
}


handle_knit_error <- function(e, dat, params) {
    try(beepr::beep(1), silent = TRUE)
    message("Report generation failed for:", "\n", dat$outFi,
            "\nThe following error returned:\n", e)
    home_path <- Sys.getenv("HOME")
    tb <- capture.output(traceback())
    if (length(tb) > 0) {
        writeLines(tb, file.path(home_path, "error_log.txt"))
        message(tb)
    }
    saveRDS(params, file.path(home_path, "params.rds"))
    saveRDS(gb$chunk_env, file.path(home_path, "chunk_env.rds"))
    message("Saving logs to:", home_path)
    stop("Check error_log.txt, params.rds, and chunk_env.rds for details.")
}


# Knits the output HTML reports given single row of data from samplesheet -----
do_report <- function(single_data = NULL, genCn = FALSE) {
    msgFunName(pipeLnk, "do_report")
    msgParams("data")
    
    reportMd <- "/Volumes/CBioinformatics/Methylation/EPIC_V2_report_2.Rmd"
    dat <- getRunData(single_data)
    
    RGsetEpic <- getRGset(runPath = getwd(), sentrix = dat$senLi)
    
    if (genCn == T) gb$generate_cnv_png(RGsetEpic, dat$sampleID)
    
    msgRunUp(dat$sampleID, dat$run_id, dat$senLi)
    
    params_init <- list(
        token = gb$ApiToken,
        rundata  = dat,
        RGsetEpic = RGsetEpic,
        knitDir = getwd()
    )
    
    tryCatch(
        expr = make_knit_report(dat, reportMd, params_init),
        error = function(e) {handle_knit_error(e, dat, params_init)},
        finally = message("\nRunning next sample\n")
    )
}


# FUN: Iterates over each sample in the csv file to generate a report ---------
# DEBUG: data <- read.csv("samplesheet.csv", strip.white=T)
loopRender <- function(runOrder = NULL, csv_data = NULL, redcapUp = FALSE) {
    gb$redcapUp <- redcapUp <- FALSE
    msgFunName(pipeLnk, "loopRender")
    stopifnot(!is.null(csv_data))
    if (is.null(runOrder)) {
        runOrder <- 1:length(csv_data$Sample_Name != 0)
    }
    redcap_tab_df <- Check_sam_csv(runOrder)
    toRun <- getRunList(csv_data, runOrder)
    SetKnitProgress()
    requireNamespace("mnp.v12epicv2")
    currIdx = 1
    for (sam_idx in toRun) {
        totLeft <- length(toRun) - currIdx
        message(bkGrn(dsh, totLeft, "of", length(toRun), "samples remain to be run", dsh))
        remain_percent <- 100 - round((totLeft/length(toRun)) * 100 )
        #remain_percent <- 100 - round((((totLeft - 0.5) / length(toRun)) * 100), 1)
        perc_comp <- paste0(remain_percent, "%")
        message(bkGrn("Run is approximately", perc_comp, "complete"))
        
        msgProgress(1, sam_idx, runOrder)
        single_data = csv_data[sam_idx, ]
        do_report(single_data = single_data)
        msgProgress(2, sam_idx, runOrder)
        message("redcapUp: ", redcapUp)
        if (redcapUp == TRUE) {
            sh_Dat <- redcap_tab_df[sam_idx, ]
            stopifnot(sh_Dat$record_id == single_data$Sample_Name)
            gb$importSingle(sh_Dat)
        }
        currIdx = currIdx + 1
    }
    message(bkGrn(dsh, "RUN COMPLETE", dsh))
}


RenameFailed <- function(qcVals) {
    msgFunName(pipeLnk, "RenameFailed")
    
    if (!is.null(qcVals)) {
        message("qcVals")
        qcVals[is.na(qcVals)] <- "no"
        print(qcVals)
        
        if (any(qcVals$qc_passed == "no")) {
            file.list <- dir(getwd(), pattern = ".html", full.names = T)
            toRename <- qcVals$record_id[qcVals$qc_passed == "no"]
            for (rd_num in toRename) {
                findFile <- stringr::str_detect(file.list, pattern = rd_num)
                old_name <- file.list[findFile]
                is_renamed <- stringr::str_detect(old_name, pattern = "_QC_FAILED.html")
                if (!is_renamed) {
                    new_name <- stringr::str_replace_all(
                        old_name, ".html", "_QC_FAILED.html")
                    base::file.rename(old_name, new_name)
                }
            }
        }
    }
}

# Adds control samples new record_id into RC DB from samplesheet RunID
CreateControlRecords <- function(cntrl, runID, control_sams) {
    if (length(cntrl) == 1) {
        CreateRedcapRecord(runID = runID, recordWord = "control")
    } else {
        for (sam_idx in 1:length(cntrl)) {
            curr_sam <- control_sams[sam_idx]
            curr_splt <- stringr::str_split_fixed(curr_sam, "_", 2)
            curr_runID <- curr_splt[1,1]
            curr_recordWord <- curr_splt[1,2]
            CreateRedcapRecord(runID = curr_runID, recordWord = curr_recordWord)
        }
    }
}

# Checks if the samplesheet sample name(s) with keyword "control" are named with runID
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
    } else{
        control_sams <- make.unique(control_sams, sep = "_")
        CreateControlRecords(cntrl, runID, control_sams)
    }
    return(csv_data)
}

# Searches the RC DB to ensure all RD-numbers exist.
check_rd_numb_db <- function(csv_data){
    msgFunName(pipeLnk, "check_rd_numb_db")
    is_rd <- grepl("^RD-", csv_data[, 1])
    all_rd <- csv_data[is_rd, 1]
    
    response <- httr::POST(
        gb$apiLink,
        body = list(
            token = gb$ApiToken,
            content = "record",
            format = "csv",
            `fields[0]` = "record_id"
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    all_records <- utils::read.csv(
        text = httr::content(response, as = "text", encoding = "UTF-8"),
        colClasses = "character"
    )
    
    current_records <- all_records$record_id[
        grepl("^RD-", all_records$record_id)
    ]
    for (rd_sam in seq_along(all_rd)) {
        curr_idx <- which(csv_data[, 1] == all_rd[rd_sam])
        curr_sam <- csv_data[curr_idx, 1]
        if (curr_sam %in% current_records) {
            message(curr_sam, " ", "exists in REDCap")
            next
        }
        curr_run <- csv_data$RunID[curr_idx]
        CreateRedcapRecord(runID = curr_run, recordWord = "regular", rd = curr_sam)
    }
}

# Verifies the csv samplesheet for minfi input is correctly formatted
check_csv_data <- function(sheetName = "samplesheet.csv") {
    csv_data <- utils::read.csv(sheetName, strip.white = T)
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
        } else {
            stopifnot(gb$runID == csv_data$Project[1])
        }
    }
    
    runID <- paste0(csv_data$RunID[1])
    cntrl <- which(stringr::str_detect(
        csv_data[, 1], pattern = stringr::regex('control', ignore_case = T)))
    
    if (length(cntrl) >= 1) {
        csv_data <- check_control_sam1(csv_data, cntrl, runID)
    } else {
        warning("No control found in the samplesheet csv file!")
    }
    
    check_rd_numb_db(csv_data)
    
    write.csv(csv_data, file = sheetName, row.names = FALSE, quote = FALSE)
    
    return(csv_data)
}

# Checks if any HTML reports are missing from the samplesheet to upload.
final_upload_check <- function() {
    samList <- utils::read.csv("samplesheet.csv")[, 1]
    rd_numbers <- samList[grepl("RD", samList)]
    if (length(rd_numbers) == 0L) {
        return(invisible(NULL))
    }
    
    record_filters <- stats::setNames(
        as.list(as.character(rd_numbers)),
        paste0("records[", seq_along(rd_numbers) - 1L, "]")
    )
    
    response <- httr::POST(
        gb$apiLink,
        body = c(
            list(
                token = gb$ApiToken,
                content = "record",
                format = "csv",
                `fields[0]` = "record_id",
                `fields[1]` = "classifier_pdf"
            ),
            record_filters
        ),
        encode = "form"
    )
    httr::stop_for_status(response)
    
    result <- httr::content(response, as = "text", encoding = "UTF-8")
    fetched_rds <- if (nzchar(trimws(result))) {
        utils::read.csv(text = result, colClasses = "character")
    } else {
        data.frame(record_id = character(), classifier_pdf = character())
    }
    
    # Preserve the original check: identify record IDs absent from the export.
    missing_rds <- !rd_numbers %in% fetched_rds$record_id
    if (any(missing_rds)) {
        to_upload <- rd_numbers[missing_rds]
        message(
            "The following reports are missing from REDCap: ",
            paste(to_upload, collapse = ", ")
        )
        all_reports <- dir(getwd(), pattern = ".html", full.names = TRUE)
        
        for (rd in to_upload) {
            rd_html <- all_reports[grepl(rd, all_reports)]
            if (length(rd_html) == 0L) {
                message("No report found for ", rd)
            } else {
                if (length(rd_html) != 1L) {
                    stop("Expected exactly one HTML report for ", rd)
                }
                
                response <- httr::POST(
                    gb$apiLink,
                    body = list(
                        token = gb$ApiToken,
                        content = "file",
                        action = "import",
                        record = rd,
                        field = "classifier_pdf",
                        file = httr::upload_file(rd_html)
                    ),
                    encode = "multipart"
                )
                httr::stop_for_status(response)
                message("Uploaded report to REDCap for ", rd)
            }
        }
    }
}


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
    msgFunName(pipeLnk,"merge_xlsm_redcap_data")
    redCsv <- get_red_csv(runID)
    xlsm_sheet <- dir(getwd(), pattern = "*.xlsm")[1]
    import_data <- readxl::read_excel(path = xlsm_sheet, sheet = "REDCap_Import", n_max = 100)
    last_zero <- min(which(import_data$record_id == 0))
    last_naVal <- suppressWarnings(min(which(is.na(import_data$record_id))))
    cutoff_idx <- min(c(last_zero, last_naVal)) - 1
    if (length(cutoff_idx) == 0) {
        message(crayon::bgRed("ERROR Reading 'REDCap_Import' sheet in workbook:"), "\n", xlsm_sheet)
    }
    scores_data <- unique(read.csv(redCsv))
    import_data <- import_data[1:cutoff_idx, ]
    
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


# Reusable REDCap import function ---------------------------------------------
ImportRedcap <- function(data, logfile) {
    tryCatch({
        msgFunName(pipeLnk, "ImportRedcap")
        
        if (nrow(data) == 0) {
            return(invisible(NULL))
        }
        
        if (any(vapply(data, is.factor, logical(1)))) {
            stop("Convert factor columns to REDCap raw codes before importing.")
        }
        
        csv_data <- paste(
            utils::capture.output(
                utils::write.csv(data, row.names = FALSE, na = "")
            ),
            collapse = "\n"
        )
        
        response <- httr::POST(
            gb$apiLink,
            body = list(
                token = gb$ApiToken,
                content = "record",
                format = "csv",
                type = "flat",
                overwriteBehavior = "normal",
                returnContent = "ids",
                data = csv_data
            ),
            encode = "form"
        )
        
        result <- httr::content(response, as = "text", encoding = "UTF-8")
        
        if (httr::http_error(response)) {
            stop("REDCap import failed: ", result)
        }
        
        cat(
            format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "),
            "Imported IDs: ", result, "\n",
            file = logfile,
            append = TRUE,
            sep = ""
        )
        
        return(invisible(result))
        
    }, error = function(e) {
        cat(
            format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "),
            "ERROR: ", conditionMessage(e), "\n",
            file = logfile,
            append = TRUE,
            sep = ""
        )
        
        message("ImportRedcap: ", conditionMessage(e))
        
        return(invisible(NULL))
    })
}

# MAIN: Generates Html reports with samplesheet.csv for V12_EPICV2 --------------------------------
makeHtmlReports <- function(runOrder = NULL, skipQC = FALSE, email = TRUE, redcapUp = FALSE) {
    msgFunName(pipeLnk, "makeHtmlReports")
    gb$redcapUp <- redcapUp <- FALSE
    assign("redcapUp", FALSE, envir = gb)
    suppressPackageStartupMessages(library("data.table"))
    assign("genCn", FALSE, envir = gb)
    
    csv_data <- check_csv_data(sheetName = "samplesheet.csv")
    runID <- paste0(csv_data$RunID[1])
    
    reportMd <- "/Volumes/CBioinformatics/Methylation/EPIC_V2_report_2.Rmd"
    CopyRmdFile(gb$runID, reportMd)
    suppressWarnings(suppressPackageStartupMessages({
        library("mnp.v12epicv2")
        library("pander")
        library("htmltools")
    }))
    
    loopRender(runOrder, csv_data, redcapUp)
    
    if (stringr::str_detect(basename(getwd()), pattern = "new-template")) {
        runID <- basename(getwd())
    }
    
    # Main workflow
    checkRunOutput(runID)
    merged_data <- merge_xlsm_redcap_data(runID)
    
    message("Importing Scores and Sample Info to REDCap...")
    
    record_ids <- unique(as.character(merged_data$record_id))
    
    if (anyNA(record_ids) || any(!nzchar(record_ids))) {
        stop("Missing or empty REDCap record IDs.")
    }
    
    record_filters <- stats::setNames(
        as.list(record_ids),
        paste0("records[", seq_along(record_ids) - 1L, "]")
    )
    
    response <- httr::POST(
        gb$apiLink,
        body = c(
            list(
                token = gb$ApiToken,
                content = "record",
                format = "csv",
                fields = "record_id"
            ),
            record_filters
        ),
        encode = "form"
    )
    
    httr::stop_for_status(response)
    
    result <- httr::content(response, as = "text", encoding = "UTF-8")
    
    exist_record <- if (nzchar(trimws(result))) {
        utils::read.csv(text = result, colClasses = "character")
    } else {
        data.frame(record_id = character())
    }
    
    missing_rd <- setdiff(record_ids, exist_record$record_id)
    
    if (length(missing_rd) > 0) {
        for (rd_num in missing_rd) {
            CreateRedcapRecord(runID, recordWord = "regular", rd = rd_num)
        }
    }

    if (length(merged_data$sex) == 0) {
        merged_data$sex <- ""
    }else{
        merged_data$sex <- tolower(merged_data$sex)
        merged_data$sex[!merged_data$sex %in% c("male", "female")] <- ""
    }

    ImportRedcap(merged_data, "REDCapImportLog.txt")
    
    qcVals <- NULL
    runID <- basename(getwd())
    
    if (!skipQC) {
        CreateRedcapRecord(runID)
        generateQCreport(runID)
        
        qcVals <- CheckSampleQCmetrics(runID)
        qcVals <- gb$NameControl(qcVals, runID)
        
        ImportRedcap(qcVals, "REDCapQCimports.txt")
    }
    
    if (grepl("TEST", runID)) {
        redcapUp <- email <- FALSE
    }
    
    is_test <- stringr::str_detect(basename(getwd()), pattern = "new")
    
    if (redcapUp == TRUE) {
        file.list <- dir(getwd(), pattern = ".html", full.names = TRUE)
        gb$uploadToRedcap(file.list, F)
    }
    
    if (email == TRUE) {
        RenameFailed(qcVals)
        gb$CombineClassAndQC(
            output_fi = paste0(runID, "_qc_data.csv"),
            gb$ApiToken, runDir = NULL, runID
        )
        #if (redcapUp == TRUE) final_upload_check()
        input_dir <- getwd()
        if (is_test == FALSE) {
            gb$reports_to_pdf(input_dir)
            gb$import_files_redcap(input_dir)
        }
        launchEmailNotify(runID)
        check_html_file_sizes(getwd()) # checks files copied size
    }
    
    try(beepr::beep(2), T)
    tidyUpFiles(runID)
}


# FUN: Checks if all the paths are accessible to the Rscript location ---------
checkMounts <- function() {
    msgFunName(pipeLnk,"checkMounts")
    failMount <- lapply(critical_mounts, function(driveMount) {
        ifelse(!dir.exists(driveMount), return(T), return(F))
    })
    if (any(failMount == T)) {
        toFix <- paste(critical_mounts[which(failMount == T)])
        cat("PATH does not exist, ensure network drive is mounted:",
            bkRed(toFix),"\n")
        cat("You may need to re-mount one of the following paths:",
            bkBlu(researchMount,"CBioinformatics/"),
            bkGrn(researchMount,"snudem01lab/snudem01labspace"),
            bkBlu(molecularDrive,"/acc_pathology/molecular"), sep = "\n"
        )
        stopifnot(!any(failMount == T))
    }
}

# Checks and sets the base directory for executing the pipeline ---------------
CheckBaseDir <- function(baseFolder) {
    if (is.null(baseFolder)) {
        gb$baseDir <- gb$methDir <- gb$baseFolder <-
            "/Volumes/CBioinformatics/Methylation/Clinical_Runs"
    } else{
        gb$baseDir <- gb$methDir <- gb$baseFolder <- baseFolder
    }
    isDesktop <- stringr::str_detect(baseFolder, "Desktop")
    if (length(isDesktop) != 0)
        if (is.null(baseFolder) & isDesktop == T) {
            warning("The Methylation pipeline cannot be run from the Desktop")
            message("Try setting baseFolder to '~/Documents/' instead")
            stopifnot(isDesktop == F)
        }
    return(gb$baseFolder)
}

# Sets the working folder directory -------------------------------------------
SetBaseFolder <- function(token, baseFolder, runID) {
    baseFolder <- CheckBaseDir(baseFolder)
    methylPath <- gb$setRunDir(runID = gb$runID, workFolder = baseFolder)
    message("Working directory set to:\n", crayon::bgGreen(methylPath), "\n")
    gb$methDir <- gb$workFolder <- baseFolder
    gb$setVar("workFolder", baseFolder)
    gb$setVar("ApiToken", token)
    newPathRun <- file.path(baseFolder, runID)
    pathCdCmd <- paste("cd", newPathRun)
    message("Changing directory to:", pathCdCmd)
    system(pathCdCmd)
    setwd(file.path(baseFolder, runID))
    message(bkRed("Current Path"))
    message(getwd())
    return(baseFolder)
}


# Executes functions to check and create input and output files ---------------
PrepareRun <- function(token,
                       baseFolder = NULL,
                       runID,
                       runLocal = FALSE,
                       rdInput = FALSE) {
    mainHub <- "https://github.com/NYU-Molecular-Pathology/Methylation/main/R"
    gb$msgFunName(file.path(mainHub, "methylExpress.R"), "PrepareRun")
    if (runLocal == FALSE) {
        gb$checkMounts()
        gb$checkValidRun(runID)
        gb$SetBaseFolder(token, baseFolder, runID)
        gb$copyWorksheetFile(runID = runID) # copies the xlsm file to cwd
        gb$readSheetWrite(runID = runID) # generates input .csv sheet from xlsm
        gb$get.idats() # Copy idat files to current folder from shared drives
        gb$moveSampleSheet(baseFolder, runID)  # copies outputs to Desktop QC
    } else{
        baseFolder <- SetBaseFolder(token, baseFolder, runID)
        assign("baseFolder", baseFolder)
        if (rdInput == FALSE) {
            gb$RunLocalIdats(runID, token)
        }
    }
}


# Starts run knitting html reports loop ---------------------------------------
StartRun <- function(selectRDs = NULL, emailNotify = TRUE, redcapUp = FALSE) {
    mainHub <- "https://github.com/NYU-Molecular-Pathology/Methylation/main/R"
    gb$msgFunName(file.path(mainHub,"methylExpress.R"),"startRun")
    
    runOrder <- NULL
    if (!is.null(selectRDs)) {
        runOrder <- gb$reOrderRun(selectRDs)
    }
    gb$makeHtmlReports(
        runOrder = runOrder, # Prioritize specific RD-numbers
        skipQC = FALSE,      # Don't skip QC generation
        email = emailNotify, # to email after Run complete
        redcapUp = FALSE    # Flag to import files to REDCap
    )
}


GetPriorityCases <- function(selectRDs = NULL,
                             samSheet = "samplesheet.csv",
                             kwd = "BN0") {
    msgFunName(pipeLnk, "GetPriorityCases")
    csvFi <- read.csv(file.path(getwd(), samSheet))
    BN00 <- which(stringr::str_detect(csvFi$MP_num, kwd))
    if (length(BN00) > 0) {
        if (is.null(selectRDs)) {
            selectRDs <- c(csvFi$Sample_Name[BN00])
        }else{
            selectRDs <- c(selectRDs, csvFi$Sample_Name[BN00])
        }
        message("Prioritizing these cases first:\n",
                paste(capture.output(selectRDs), collapse = " "))
    }
    return(selectRDs)
}


AssignArgs <- function(runID,
                       baseFolder = NULL,
                       token = NULL,
                       selectRDs = NULL,
                       redcapUp,
                       gb) {
    msgFunName(pipeLnk,"AssignArgs")
    stopifnot(!is.null(token))
    stopifnot(!is.null(runID))
    assign("token", token, envir = gb)
    assign("ApiToken", token, envir = gb)
    assign("redcapUp", redcapUp, envir = gb)
    assign("redcapUpload", redcapUp, envir = gb)
    gb$defineParams(methDir = baseFolder, baseDir = baseFolder,
                    ApiToken = token)
    gb$setVar("runID", runID)
    if (!is.null(selectRDs)) {
        selectRDs <- stringr::str_split(selectRDs, ",")
    }
    return(selectRDs)
}


CheckIdatsCopied <- function() {
    msgFunName(pipeLnk,"CheckIdatsCopied")
    idatFiles <- dir(getwd(), pattern = ".idat", full.names = T)
    idatSize <- paste(round(file.info(idatFiles)$size/1024.0 ^ 2, 2),"MB")
    idatFiSi <- as.data.frame(table(idatSize))
    
    if (nrow(idatFiSi) > 1) {
        message(crayon::bgRed("Some idat files are not the same size!"))
        message("Make sure Red_ and Grn_.idat pairs are the same file size!")
        message(paste0(capture.output(idatFiSi), collapse = "\n"))
    }
}


StartCustomRun <- function(redcapUp = T) {
    msgFunName(pipeLnk,"StartCustomRun")
    gb$makeHtmlReports(
        runOrder = NULL,
        skipQC = TRUE,
        email = FALSE,
        redcapUp = redcapUp
    )
}
