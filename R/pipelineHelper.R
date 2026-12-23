#!/usr/bin/env Rscript
# pipelineHelper.R
# Clinical run preparation, reporting and quality control
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2027

# External functions loaded by methylExpress.R --------------------------------

# R/CopyOutput.R : CombineClassAndQC(), uploadToRedcap()

# R/convert_html_pdf.R : reports_to_pdf(), import_files_redcap()

# R/Report-Scripts/RedcapOutput.R :
#   check_csv_data(), Check_sam_csv(), importRunRecords(), CreateRedcapRecord(),
#   NameControl(), ImportRedcap(), launchEmailNotify()

gb <- globalenv()
dsh <- "-----------"

reportMd <- "/Volumes/CBioinformatics/Methylation/EPIC_V2_report_2.Rmd"
QC_file <- file.path(fs::path_home(), "Methyl_QC.Rmd")
METH_GIT <- "https://github.com/NYU-Molecular-Pathology/Methylation"
pipeLnk <- file.path(METH_GIT, "blob/main/R/pipelineHelper.R")

cbioLn <- switch(
    Sys.info()[['sysname']],
    "Darwin" = "/Volumes/CBioinformatics/Methylation/classifiers",
    "Linux" = "/gpfs/data/molecpathlab/production/Methylation/classifiers"
)

# Required network drives
critical_mounts <- c(
    "/Volumes/CBioinformatics/Methylation",
    "/Volumes/molecular/",
    "/Volumes/snudem01labspace/idats"
)
researchMount <- "smb://research-cifs.nyumc.org/Research/"
molecularDrive <- "smb://shares-cifs.nyumc.org/apps"

# Run messages
bky <- function(...) { return(crayon::black$bgYellow$bold(paste(...))) }
bkRed <- function(...) { return(crayon::bgRed$bold$white(paste(...))) }
bkGrn <- function(...) { return(crayon::black$bgGreen$bold(paste(...))) }
bkBlu <- function(...) { return(crayon::bgBlue$bold$white(paste(...))) }

msgFunName <- function(pthLnk, funNam) {
    message("\nExecuting function: ", crayon::black$bgYellow(funNam),
            " from RScript in:\n", pthLnk, "\n")
}

msgProgress <- function(msg, i, samList) {
    startEnd <- ifelse(msg == 1, "Now Running Index", "Completed Report")
    nOfTotal <- paste(i, "of", length(samList), dsh)
    cat("\n", bky(dsh, startEnd, nOfTotal), "\n")
}

msgRunUp <- function(sampleID, run_id, senLi) {
    message("\nsamplename_data = ", bkBlu(sampleID),
            "\nrun_id = ", bkBlu(run_id),
            "\npathEpic: ", bkBlu(file.path(getwd(), senLi)))
}

# Run setup
checkMounts <- function() {
    msgFunName(pipeLnk, "checkMounts")
    failMount <- !dir.exists(critical_mounts)
    if (any(failMount)) {
        toFix <- paste(critical_mounts[which(failMount)])
        cat("PATH does not exist, ensure network drive is mounted:", bkRed(toFix), "\n")
        cat("You may need to re-mount one of the following paths:",
            bkBlu(researchMount, "CBioinformatics/"),
            bkGrn(researchMount, "snudem01lab/snudem01labspace"),
            bkBlu(molecularDrive, "/acc_pathology/molecular"), sep = "\n"
        )
        stopifnot(!any(failMount))
    }
}

# Report selection
getRunList <- function(data, samList) {
    msgFunName(pipeLnk, "getRunList")
    all_html <- dir(pattern = ".html")
    if (length(all_html) == 0) { return(samList) }
    toRun <- unlist(lapply(samList, FUN = function(i) {
        currSam <- data[i, 1]
        if (any(stringr::str_detect(all_html, pattern = currSam))) {
            message(bky(basename(currSam), "already exists! Skipping..."), "\n")
        } else {
            return(i)
        }
    }))
    return(toRun)
}

# Report templates and progress
CopyRmdFile <- function(runID, rmdFile) {
    msgFunName(pipeLnk, "CopyRmdFile")
    message("runID: ", runID, " rmdFile: ", rmdFile)
    if (!file.exists(rmdFile)) {
        message(bkRed("rmdFile.rmd not found:"), "\n", rmdFile)
    }
    qcFileName <- paste0(runID, "_QC.html")
    if (stringr::str_detect(rmdFile, pattern = "QC")) {
        if (file.exists(file.path(getwd(), qcFileName))) {
            warning(qcFileName, " Already Exists! Delete file to output new QC")
            return(NULL)
        }
    } else {
        if (file.exists(file.path(getwd(), rmdFile))) {
            warning(rmdFile, " Already Exists! Delete file to output new rmd")
            return(NULL)
        }
    }
    file.copy(
        from = rmdFile,
        to = file.path(getwd(), basename(rmdFile)),
        copy.mode = FALSE,
        overwrite = FALSE
    )
    return(qcFileName)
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
                    p(message = sprintf('Current Chunk: %s......', labels[i]), class = "sticky")
                    newLab <- ifelse(labels[i] == "", "In-line Code", labels[i])
                    message("Chunk #", i, ": ", newLab, " - ",
                            round((i / total) * 100), "% complete")
                },
                done = function() p(type = 'finish')
            )
        }
    )
}

# Sample reports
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

    message(paste(utils::capture.output(dat), collapse = "\n"))
    return(dat)
}

getRGset <- function(runPath = getwd(), sentrix) {
    msgFunName(pipeLnk, "getRGset")
    barcode <- stringr::str_split_fixed(sentrix, "_", 2)[1]
    RGsetEpic <- minfi::read.metharray(file.path(runPath, sentrix), verbose = TRUE, force = TRUE)
    aEpic <- c(array = "IlluminaHumanMethylationEPIC", annotation = "ilm10b4.hg19")
    a450k <- c(array = "IlluminaHumanMethylation450k", annotation = "ilmn12.hg19")
    arrayAnno <- RGsetEpic@annotation[['array']]
    if (arrayAnno == "IlluminaHumanMethylationEPICv2") {
        return(RGsetEpic)
    }
    if (arrayAnno == "IlluminaHumanMethylationEPIC") { return(RGsetEpic) }
    if (arrayAnno == "IlluminaHumanMethylation450k") {
        RGsetEpic@annotation <- a450k
        return(RGsetEpic)
    }
    if (as.numeric(barcode) <= as.numeric("204220033000")) {
        RGsetEpic@annotation <- a450k
    } else {
        RGsetEpic@annotation <- aEpic
    }
    return(RGsetEpic)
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
    message("Report generation failed for:", "\n", dat$outFi, "\nThe following error returned:\n", e)
    home_path <- Sys.getenv("HOME")
    tb <- utils::capture.output(traceback())
    if (length(tb) > 0) {
        writeLines(tb, file.path(home_path, "error_log.txt"))
        message(tb)
    }
    saveRDS(params, file.path(home_path, "params.rds"))
    saveRDS(gb$chunk_env, file.path(home_path, "chunk_env.rds"))
    message("Saving logs to:", home_path)
    stop("Check error_log.txt, params.rds, and chunk_env.rds for details.")
}

do_report <- function(single_data = NULL) {
    msgFunName(pipeLnk, "do_report")

    reportMd <- gb$reportMd
    dat <- getRunData(single_data)

    RGsetEpic <- getRGset(sentrix = dat$senLi)

    msgRunUp(dat$sampleID, dat$run_id, dat$senLi)

    params_init <- list(token = gb$ApiToken, rundata = dat,
                        RGsetEpic = RGsetEpic, knitDir = getwd())

    tryCatch(
        expr = make_knit_report(dat, reportMd, params_init),
        error = function(e) { handle_knit_error(e, dat, params_init) },
        finally = message("\nRunning next sample\n")
    )
}

loopRender <- function(runOrder = NULL, csv_data = NULL) {
    msgFunName(pipeLnk, "loopRender")
    stopifnot(!is.null(csv_data))
    if (is.null(runOrder)) {
        runOrder <- seq_along(csv_data$Sample_Name)
    }
    gb$Check_sam_csv(runOrder)
    toRun <- getRunList(csv_data, runOrder)
    SetKnitProgress()
    requireNamespace("mnp.v12epicv2")
    currIdx <- 1
    for (sam_idx in toRun) {
        totLeft <- length(toRun) - currIdx
        message(bkGrn(dsh, totLeft, "of", length(toRun), "samples remain to be run", dsh))
        remain_percent <- 100 - round((totLeft / length(toRun)) * 100)
        message(bkGrn("Run is approximately", paste0(remain_percent, "%"), "complete"))

        msgProgress(1, sam_idx, runOrder)
        single_data <- csv_data[sam_idx, ]
        do_report(single_data = single_data)
        msgProgress(2, sam_idx, runOrder)
        currIdx <- currIdx + 1
    }
    message(bkGrn(dsh, "RUN COMPLETE", dsh))
}

# Quality control and output files
generateQCreport <- function(runID = NULL) {
    msgFunName(pipeLnk, "generateQCreport")
    if (is.null(runID)) {
        runID <- basename(getwd())
    }
    qcFileName <- CopyRmdFile(runID, gb$QC_file)
    if (!is.null(qcFileName)) {
        outQCpath <- file.path(getwd(), qcFileName)
        rmdToKnit <- dir(getwd(), "*QC.Rmd", full.names = TRUE)[1]
        deskRunDir <- file.path(fs::path_home(), "Desktop", runID)
        message("Knitting RMD file:\n", rmdToKnit, "\nWith params:")
        message(paste0(utils::capture.output(
            data.frame(runID = runID, baseDir = deskRunDir, knitDir = getwd())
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
            params = list(runID = runID_knit, baseDir = deskRunDir, knitDir = getwd())
        )

        qcCache <- stringr::str_replace_all(string = rmdToKnit, ".Rmd", "_cache")
        if (dir.exists(qcCache)) {
            unlink(qcCache, recursive = TRUE)
        }
        try(gb$uploadToRedcap(outQCpath, FALSE), silent = TRUE)
    } else {
        message("Skipping QC render: QC file already exists in the directory!")
        message(bkRed("Delete QC rmd and QC.html to generate new output."))
    }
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
    qcVals <- as.data.frame(utils::read.csv(qcValsFile)[qc_cols])
    qcVals <- gb$NameControl(qcVals, runID)
    qcVals[is.na(qcVals)] <- 0
    qcVals$Passed_SI <- as.integer(qcVals$Log2sqrt.M.U. <= 9.0)
    qcVals$Passed_BP <- as.integer(qcVals$log2sqrt.R.G. <= 11.0)
    qcVals$Passed_BS <- as.integer(qcVals$BS_log2sqrt.R.G. <= 10.0)
    qcVals$Passed_HC <- as.integer(qcVals$log2sqrt.H.L. <= 12.75)
    qcVals$Passed_NC <- as.integer(qcVals$Pvalue <= 0.95)
    qcVals$passed_qc <- with(qcVals, Passed_SI + Passed_BP + Passed_BS + Passed_HC + Passed_NC)
    qcVals$passed_qc <- ifelse(qcVals$passed_qc < 2, "yes", "no")
    final_qc <- data.frame(record_id = qcVals$RD.number, qc_passed = qcVals$passed_qc)
    final_qc$qc_passed[is.na(final_qc$qc_passed)] <- "no"
    return(final_qc)
}

RenameFailed <- function(qcVals) {
    msgFunName(pipeLnk, "RenameFailed")

    if (!is.null(qcVals)) {
        message("qcVals")
        qcVals[is.na(qcVals)] <- "no"
        print(qcVals)

        if (any(qcVals$qc_passed == "no")) {
            file.list <- dir(getwd(), pattern = ".html", full.names = TRUE)
            toRename <- qcVals$record_id[qcVals$qc_passed == "no"]
            for (rd_num in toRename) {
                findFile <- stringr::str_detect(file.list, pattern = rd_num)
                old_name <- file.list[findFile]
                is_renamed <- stringr::str_detect(old_name, pattern = "_QC_FAILED.html")
                if (!is_renamed) {
                    new_name <- stringr::str_replace_all(old_name, ".html", "_QC_FAILED.html")
                    base::file.rename(old_name, new_name)
                }
            }
        }
    }
}

# Run output and cleanup
checkRunOutput <- function(runID) {
    msgFunName(pipeLnk, "checkRunOutput")
    base_run <- runID
    is_new <- stringr::str_detect(runID, pattern = "new")
    if (is_new) {
        runID <- stringr::str_split_fixed(runID, pattern = "-new", 2)[, 1]
    }
    redcapFi <- paste0(runID, "_Redcap.csv")
    csvLocation <- file.path(fs::path_home(), "Desktop", runID, redcapFi)

    if (is_new) {
        csv_old_dir <- file.path(fs::path_home(), "Desktop", runID)
        csv_file_old <- dir(csv_old_dir, pattern = "_Redcap.csv", full.names = TRUE)[1]
        new_red_csv <- paste0(base_run, "_Redcap.csv")
        csv_new_dir <- file.path(fs::path_home(), "Desktop", base_run, new_red_csv)
        file.copy(csv_file_old, csv_new_dir, overwrite = TRUE, copy.mode = TRUE)
    }

    if (!file.exists(csvLocation)) {
        message(bkRed("File not found:"), " ", csvLocation)
        message("QC Report may generate without the Summary Table which needs ", bkGrn(redcapFi))
    } else {
        outputPath <- getwd()
        if (file.exists(file.path(getwd(), redcapFi))) {
            outputPath <- file.path(getwd(), paste0(Sys.Date(), "_", redcapFi))
        }
        message("Copying file: ", outputPath)
        fs::file_copy(path = csvLocation, new_path = outputPath, overwrite = TRUE)
    }
}

check_html_file_sizes <- function(meth_dir = getwd()) {
    msgFunName(pipeLnk, "check_html_file_sizes")
    html_files <- list.files(meth_dir, pattern = "\\.html$", full.names = TRUE)

    if (length(html_files) == 0) {
        warning("No HTML files found in the directory.")
        return(invisible(NULL))
    }

    for (file in html_files) {
        file_size_mb <- file.info(file)$size / (1024 * 1024)
        if (file_size_mb < 1) {
            warning(sprintf("File '%s' is smaller than 1MB (%.2f MB).", basename(file), file_size_mb))
        }
    }

    message("File size check completed.")
}

tidyUpFiles <- function(runID) {
    msgFunName(pipeLnk, "tidyUpFiles")
    deskDir <- file.path(fs::path_home(), "Desktop", runID)
    backupD <- file.path(gb$methDir, "csvRedcap")
    if (!dir.exists(backupD)) {
        dir.create(backupD)
    }
    file.copy(deskDir, backupD, overwrite = TRUE, recursive = TRUE, copy.mode = TRUE)
    unlink(deskDir, TRUE, TRUE)
}

# Run workflow
makeHtmlReports <- function(runOrder = NULL, email = TRUE, csv_data = NULL) {
    msgFunName(pipeLnk, "makeHtmlReports")
    suppressPackageStartupMessages(library("data.table"))

    if (is.null(csv_data)) {
        csv_data <- gb$check_csv_data(sheetName = "samplesheet.csv")
    }
    runID <- paste0(csv_data$RunID[1])

    CopyRmdFile(gb$runID, gb$reportMd)
    suppressWarnings(suppressPackageStartupMessages({
        library("mnp.v12epicv2")
        library("pander")
        library("htmltools")
    }))

    loopRender(runOrder, csv_data)

    if (stringr::str_detect(basename(getwd()), pattern = "new-template")) {
        runID <- basename(getwd())
    }

    checkRunOutput(runID)
    gb$importRunRecords(runID)

    runID <- basename(getwd())
    gb$CreateRedcapRecord(runID)
    generateQCreport()

    qcVals <- CheckSampleQCmetrics(runID)
    qcVals <- gb$NameControl(qcVals, runID)
    gb$ImportRedcap(qcVals, "REDCapQCimports.txt")

    if (grepl("TEST", runID)) {
        email <- FALSE
    }

    is_test <- stringr::str_detect(basename(getwd()), pattern = "new")

    if (email) {
        RenameFailed(qcVals)
        gb$CombineClassAndQC(
            output_fi = paste0(runID, "_qc_data.csv"),
            gb$ApiToken, runDir = NULL, runID
        )
        input_dir <- getwd()
        if (!is_test) {
            gb$reports_to_pdf(input_dir)
            gb$import_files_redcap(input_dir)
        }
        gb$launchEmailNotify(runID)
        check_html_file_sizes()
    }

    try(beepr::beep(2), silent = TRUE)
    tidyUpFiles(runID)
}
