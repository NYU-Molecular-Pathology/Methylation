#!/usr/bin/env Rscript
## Script name: convert_html_pdf.R
## Purpose: Convert methylation reports to PDF and upload to REDCap
## Version: 2.1.0
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2026
## Requires: R >= 4.4, WeasyPrint and PlotlyRenderer.R
# Load PlotlyRenderer.R before converting reports

gb <- globalenv()
options(stringsAsFactors = FALSE)
API_URL <- "https://redcap.nyumc.org/apps/redcap/api/"
TOKEN_PATH <- "/Volumes/CBioinformatics/scripts/METH_DB_API.txt"
WEASYPRINT_BIN <- Sys.which("weasyprint")

if (WEASYPRINT_BIN == "") {stop("missing module run brew install weasyprint")}

mainHub <- "https://raw.githubusercontent.com/NYU-Molecular-Pathology/Methylation/main/R"
devtools::source_url(file.path(mainHub, "PlotlyRenderer.R"))
if (!nzchar(WEASYPRINT_BIN)) {
    stop("weasyprint is not on the PATH", call. = FALSE)
}

REDCAP_API_TOKEN <- trimws(readLines(TOKEN_PATH, n = 1, warn = FALSE))

legend_css <- paste(
    readLines("/Volumes/CBioinformatics/scripts/legend_css.txt", warn = FALSE),
    collapse = "\n"
)

# Scale Letter pages by 4/3 to fit wide tables
PAGE_CSS <- "<style>
@page { size: 11.333in 14.667in; margin: 0.5in; }
h1, h2, h3, h4 { break-after: avoid; }
tr, img { break-inside: avoid; }
</style>"

PLOT_CSS <- "<style>
img { max-width: 100%; }
#second img { width: 200px; height: auto; }
.static-plot { width: auto; height: auto; max-width: 100%; max-height: 500px; }
.legend-block { break-inside: avoid; page-break-inside: avoid; }
.static-legend { columns: 5; column-gap: 12px; margin: 4px 0 12px; font-size: 10px; line-height: 1.35; }
.static-legend div { break-inside: avoid; padding-left: 13px; text-indent: -13px; }
.static-legend svg { width: 9px; height: 9px; margin-right: 4px; }
table.cnv-wrap {
    width: 100% !important; table-layout: fixed; break-inside: avoid; margin: 0 0 12px;
}
table.cnv-wrap th, table.cnv-wrap td {
    padding: 4px !important; font-size: 12px; white-space: normal !important; overflow-wrap: anywhere;
}
</style>"

not_installed <- function(pkgName) return(!pkgName %in% rownames(utils::installed.packages()))

required_pkgs <- c("base64enc", "htmltools", "httr", "jsonlite", "xml2")
missing_pkgs <- required_pkgs[not_installed(required_pkgs)]

if (length(missing_pkgs)) {
    stop("Missing R packages: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

sanitize_string <- function(input_file, ending = NULL) {
    input_file <- tools::file_path_sans_ext(basename(input_file))
    input_file <- iconv(input_file, from = "", to = "ASCII//TRANSLIT", sub = "")
    input_file <- gsub("[^A-Za-z0-9._-]+", "-", trimws(input_file))
    input_file <- gsub("-+", "-", input_file)
    input_file <- gsub("^[._-]+|[._-]+$", "", input_file)
    return(paste0(input_file, ending))
}

# Replace Plotly widgets and format the report for printing
inject_plotly_legend <- function(html_file, output_html = NULL) {
    report <- xml2::read_html(html_file, options = c("RECOVER", "NOERROR", "NOWARNING", "HUGE"))
    widgets <- xml2::xml_find_all(
        report, "//*[contains(concat(' ', normalize-space(@class), ' '), ' html-widget ')]"
    )

    for (widget_node in widgets) {
        widget_class <- xml2::xml_attr(widget_node, "class")
        if (!grepl("\\bplotly\\b", widget_class)) {
            stop("Unsupported HTML widget: ", widget_class, " in ", basename(html_file), call. = FALSE)
        }

        json_path <- sprintf("//script[@data-for='%s']", xml2::xml_attr(widget_node, "id"))
        widget_json <- xml2::xml_text(xml2::xml_find_first(report, json_path))
        widget <- jsonlite::fromJSON(
            widget_json, simplifyDataFrame = FALSE, simplifyMatrix = FALSE
        )$x

        style <- xml2::xml_attr(widget_node, "style", default = "")
        width <- widget$layout$width %||% style_pixels(style, "width", 960)
        height <- widget$layout$height %||% style_pixels(style, "height", 500)
        png_file <- tempfile(fileext = ".png")
        render_plotly_png(widget, width, height, png_file)

        static_html <- paste0(
            "<div><img class=\"static-plot\" src=\"", base64enc::dataURI(file = png_file, mime = "image/png"),
            "\">", plotly_legend_html(widget), "</div>"
        )
        unlink(png_file)
        static_node <- xml2::xml_find_first(
            xml2::read_html(static_html, options = c("RECOVER", "HUGE")), "//body/div"
        )
        xml2::xml_replace(widget_node, static_node)
    }

    # Split the CNV table into groups of eight genes
    for (widget_node in xml2::xml_find_all(
        report, "//div/table[tbody/tr/*[1][normalize-space(.)='Bin_Ratios']]"
    )) {
        xml2::xml_set_attr(
            xml2::xml_parent(widget_node), "style",
            "width:100%; height:auto; overflow:visible;"
        )

        width <- length(xml2::xml_find_all(widget_node, "./thead/tr[1]/*"))
        if (width < 2L) { next }

        for (head_end in seq.int(2L, width, by = 8L)) {
            static_node <- xml2::xml_add_sibling(
                widget_node, widget_node, .where = "before", .copy = TRUE
            )

            xml2::xml_set_attr(
                static_node, "class",
                paste(xml2::xml_attr(widget_node, "class", default = ""), "cnv-wrap")
            )

            xml2::xml_remove(xml2::xml_find_all(static_node, sprintf(
                "./*/tr/*[position() > 1 and (position() < %d or position() >= %d)]",
                head_end, head_end + 8L
            )))
        }

        xml2::xml_remove(widget_node)
    }

    xml2::xml_remove(xml2::xml_find_all(report, "//script"))
    if (is.null(output_html)) {
        output_html <- tempfile(fileext = ".html")
    }

    # Repair the malformed list tag in older reports
    html_text <- gsub(
        '<ul[[:space:]]+style="font-size:10px; list-style-type: none; class="[^>]*>',
        '<ul class="no-bullets" style="font-size:10px; list-style-type:none;">',
        as.character(report)
    )
    html_text <- sub("(<head[^>]*>)", paste0("\\1", PAGE_CSS), html_text)
    head_end <- regexpr("</head>", html_text, fixed = TRUE)
    html_text <- paste0(
        substr(html_text, 1, head_end - 1), legend_css, PLOT_CSS,
        substr(html_text, head_end, nchar(html_text))
    )
    writeLines(html_text, output_html, useBytes = TRUE)
    return(output_html)
}

# Screen styles keep the report colors. Bootstrap print styles remove them
html_to_pdf <- function(html_file, pdf_file) {
    patched_html <- inject_plotly_legend(html_file)
    temp_pdf <- tempfile(fileext = ".pdf")
    log_file <- tempfile(fileext = ".log")
    on.exit(unlink(c(patched_html, temp_pdf, log_file)))
    message("Converting html...")

    status <- system2(
        WEASYPRINT_BIN,
        c(
            "--media-type", "screen",
            "--presentational-hints",
            "--base-url", shQuote(html_file),
            shQuote(patched_html), shQuote(temp_pdf)
        ),
        stdout = log_file, stderr = log_file, timeout = 120
    )

    errors <- substr(grep("^ERROR|Error", readLines(log_file, warn = FALSE), value = TRUE), 1, 300)
    if (length(errors) > 0) { message(paste(errors, collapse = "\n")) }
    if (status != 0) { stop("PDF conversion failed: ", basename(html_file), call. = FALSE) }
    if (!file.copy(temp_pdf, pdf_file)) { warning("Cannot write PDF: ", pdf_file, call. = FALSE) }
}

reports_to_pdf <- function(input_dir, sam_name = NULL) {
    html_files <- list.files(
        path = input_dir, pattern = "\\.html?$", full.names = TRUE, ignore.case = TRUE
    )
    html_files <- html_files[!grepl("_QC\\.html$", html_files)]

    if (!length(html_files)) { return(message("No HTML files found in:\n", input_dir)) }

    if (!is.null(sam_name)) {
        html_files <- html_files[grepl(sam_name, basename(html_files), fixed = TRUE)]
        if (length(html_files) > 1) {
            sample_ids <- sub("(_.*|\\.html?)$", "", basename(html_files), ignore.case = TRUE)
            html_files <- html_files[sample_ids == sam_name]
        }
        if (length(html_files) != 1) {
            return(message("Expected 1 HTML file for sample ", sam_name, ", found ", length(html_files)))
        }
    }

    for (html_file in html_files) {
        pdf_file <- file.path(input_dir, sanitize_string(html_file, ".pdf"))
        if (file.exists(pdf_file)) { next }
        message("Converting file to PDF: ", basename(html_file))
        tryCatch(
            html_to_pdf(html_file, pdf_file),
            error = function(e) {
                warning("PDF conversion failed for ", basename(html_file),
                        "\n", conditionMessage(e), call. = FALSE)
            }
        )
    }
}

upload_pdf <- function(recordName, input_dir, fld = "classifier_pdf") {
    message("\nChecking PDF Record Report upload for: ", recordName)

    pdf_path <- dir(
        path = input_dir, pattern = sprintf("^%s([^0-9].*)?\\.pdf$", recordName), full.names = TRUE
    )
    if (length(pdf_path) > 1) {
        pdf_path <- pdf_path[grepl("V13_1\\.pdf$", pdf_path)]
    }
    if (length(pdf_path) != 1) {
        return(message("Expected 1 PDF for ", recordName, ", found ", length(pdf_path)))
    }

    check_payload <- list(
        token = REDCAP_API_TOKEN, content = "record",
        action = "export", format = "json", type = "flat", records = recordName,
        fields = fld, rawOrLabel = "raw", rawOrLabelHeaders = "raw",
        exportCheckboxLabel = "false", exportSurveyFields = "false",
        exportDataAccessGroups = "false"
    )
    res <- httr::POST(url = API_URL, body = check_payload, encode = "form")
    httr::stop_for_status(res)
    record <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"))

    if (is.data.frame(record) && fld %in% names(record) &&
        any(!is.na(record[[fld]]) & nzchar(trimws(record[[fld]])))) {
        return(message("File already exists for: ", recordName))
    }

    message("Uploading file:\n", pdf_path, "\nTo REDCap Record: ", recordName)

    api_payload <- list(
        token = REDCAP_API_TOKEN, content = "file",
        action = "import", record = recordName, field = fld,
        file = httr::upload_file(pdf_path, type = "application/pdf")
    )

    tryCatch({
        res <- httr::POST(url = API_URL, body = api_payload, encode = "multipart")

        if (httr::status_code(res) == 200) {
            message("Successfully uploaded PDF to REDCap record: ", recordName)
        } else {
            message("REDCap Import error for record: ", recordName,
                "\nError Code: ", httr::status_code(res), "\nDetails: ",
                httr::content(res, as = "text", encoding = "UTF-8"))
        }
    }, error = function(e) {
        message("REDCap Import error for record: ", recordName)
        message("File failed to upload: ", pdf_path, "\nReason: ", conditionMessage(e))
    })
}

import_files_redcap <- function(input_dir) {
    csv_file <- dir(input_dir, pattern = "samplesheet\\.csv$", full.names = TRUE)
    if (length(csv_file) != 1) {
        stop("Expected 1 samplesheet.csv in ", input_dir, ", found ", length(csv_file), call. = FALSE)
    }

    sam_sheet <- utils::read.csv(csv_file)
    for (sam in sam_sheet$Sample_Name) {
        upload_pdf(sam, input_dir)
    }
}
