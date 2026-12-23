#!/usr/bin/env Rscript
# MethylExpress.R
# Run the clinical methylation pipeline
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2027

gb <- globalenv()
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript MethylExpress.R <token> <runID>", call. = FALSE)
}

load_pkgs <- function(pkgs){
    missing_pkgs <- setdiff(pkgs, rownames(utils::installed.packages()))

    if (length(missing_pkgs) > 0) {
        utils::install.packages(missing_pkgs, repos = "https://cloud.r-project.org",
                                dependencies = TRUE, ask = FALSE)
    }

    invisible(lapply(pkgs, library, character.only = TRUE))
}

load_pkgs(c("devtools", "crayon"))

# Load shared scripts
LoadGitHubScripts <- function(ghRepo, scriptList) {
    scripts <- file.path(ghRepo, scriptList)
    return(invisible(lapply(scripts, function(i) {
        message("Sourcing: ", i); invisible(devtools::source_url(i))
    })))
}

sup <- function(x) {return(suppressPackageStartupMessages(suppressWarnings(x)))}

mainHub <- "https://raw.githubusercontent.com/NYU-Molecular-Pathology/Methylation/main/R"
scriptList <- c(
    "LoadInstallPackages.R", "SetRunParams.R", "MakeSampleSheet.R",
    "CopyInputs.R", "CopyOutput.R", "pipelineHelper.R", "convert_html_pdf.R"
)
rmdScripts <- c("ClassTables.R", "MLH1_Functions.R", "RedcapOutput.R")

sup(LoadGitHubScripts(mainHub, scriptList))
invisible(sup(LoadGitHubScripts(file.path(mainHub, "Report-Scripts"), rmdScripts)))

# Clinical run settings
METH_GIT <- "https://github.com/NYU-Molecular-Pathology/Methylation"
entryLnk <- file.path(METH_GIT, "blob/main/R/MethylExpress.R")
baseFolder <- "/Volumes/CBioinformatics/Methylation/Clinical_Runs"

# Run setup
setVar <- function(valueName, val) {
    gb[[valueName]] <- val
    return(invisible(val))
}

CheckInputArg <- function(varValue, name) {
    varValue <- trimws(varValue)
    if (length(varValue) != 1L || is.na(varValue) || varValue %in% c("", "NULL")) {
        stop("Missing or empty ", name, call. = FALSE)
    }
    return(varValue)
}

msgFunName <- function(pthLnk, funNam) {
    message("\nExecuting function: ", crayon::black$bgYellow(funNam),
            " from RScript in:\n", pthLnk, "\n")
}

AssignArgs <- function(token, runID) {
    token <- CheckInputArg(token, "token")
    runID <- CheckInputArg(runID, "runID")

    setVar("token", token)
    setVar("runID", runID)
    setVar("ApiToken", token)
    setVar("workFolder", gb$baseFolder)

    # Keep the token out of the shared parameter log
    withCallingHandlers(
        gb$defineParams(methDir = gb$baseFolder, baseDir = gb$baseFolder, ApiToken = token),
        message = function(m) {
            if (startsWith(conditionMessage(m), "ApiToken = ")) {
                invokeRestart("muffleMessage")
            }
        }
    )
}

PrepareRun <- function() {
    msgFunName(entryLnk, "PrepareRun")
    gb$checkMounts()
    if (!dir.exists(gb$baseFolder)) {
        stop("Clinical runs folder not found: ", gb$baseFolder, call. = FALSE)
    }
    gb$checkValidRun(gb$runID)

    runPath <- gb$setRunDir(runID = gb$runID, workFolder = gb$baseFolder)
    setwd(runPath)
    message("Working directory set to ", crayon::bgGreen(runPath))

    gb$copyWorksheetFile(runID = gb$runID)
    gb$readSheetWrite(runID = gb$runID)
    gb$get.idats()
    gb$moveSampleSheet(gb$baseFolder, gb$runID)
    return(invisible(runPath))
}

CheckIdatsCopied <- function() {
    msgFunName(entryLnk, "CheckIdatsCopied")
    idatFiles <- dir(getwd(), pattern = "\\.idat$", full.names = TRUE)
    if (!length(idatFiles)) {
        stop("No IDAT files found in ", getwd())
    }

    idatSize <- paste(round(file.size(idatFiles) / 1024^2, 2), "MB")
    idatFiSi <- as.data.frame(table(idatSize))

    if (nrow(idatFiSi) > 1) {
        message(crayon::bgRed("Some idat files are not the same size!"))
        message("Make sure Red_ and Grn_.idat pairs are the same file size!")
        message(paste0(utils::capture.output(idatFiSi), collapse = "\n"))
    }

}

# Prioritize BN0 cases using the validated sample sheet
GetPriorityCases <- function(csv_data, kwd = "BN0") {
    msgFunName(entryLnk, "GetPriorityCases")
    priority <- which(stringr::str_detect(csv_data$MP_num, kwd))
    if (!length(priority)) { return(NULL) }

    message("Prioritizing cases: ", paste(csv_data$Sample_Name[priority], collapse = ", "))
    return(c(priority, setdiff(seq_len(nrow(csv_data)), priority)))
}

StartRun <- function(args, emailNotify = TRUE) {
    msgFunName(entryLnk, "StartRun")
    AssignArgs(token = args[1L], runID = args[2L])
    PrepareRun()
    CheckIdatsCopied()
    csv_data <- gb$check_csv_data(sheetName = "samplesheet.csv")
    if (is.null(csv_data) || !nrow(csv_data)) {
        stop("Missing or invalid samplesheet.csv")
    }
    runOrder <- GetPriorityCases(csv_data)
    gb$makeHtmlReports(runOrder = runOrder, email = emailNotify, csv_data = csv_data)
}

# Execute the run
StartRun(args, emailNotify = TRUE)
