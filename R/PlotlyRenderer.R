#!/usr/bin/env Rscript
## Script name: PlotlyRenderer.R
## Purpose: Render static Plotly figures and legends for PDF reports
## Version: 2.1.0
## Author: Jonathan Serrano
## Copyright (c) NYULH Jonathan Serrano, 2026
## Requires: R >= 4.4 and htmltools

# CSS names that R lacks or defines as a different color
CSS_COLORS <- c(
    green = "#008000", gray = "#808080", grey = "#808080", maroon = "#800000",
    purple = "#800080", lime = "#00FF00", teal = "#008080", silver = "#C0C0C0",
    olive = "#808000", aqua = "#00FFFF", fuchsia = "#FF00FF", indigo = "#4B0082",
    crimson = "#DC143C"
)

POINT_SHAPES <- c(
    circle = 21, square = 22, diamond = 23, "triangle-up" = 24, "triangle-down" = 25,
    cross = 3, x = 4, star = 8, asterisk = 8
)

# SVG outlines in an 8 by 8 box
LEGEND_PATHS <- c(
    circle = "M4 0C6.2 0 8 1.8 8 4S6.2 8 4 8 0 6.2 0 4 1.8 0 4 0z", square = "M0 0h8v8H0z",
    diamond = "M4 0l4 4-4 4-4-4z", "triangle-up" = "M4 0l4 8H0z", "triangle-down" = "M0 0h8L4 8z",
    cross = "M3 0h2v3h3v2H5v3H3V5H0V3h3z", x = "M1 0l3 3 3-3 1 1-3 3 3 3-1 1-3-3-3 3-1-1 3-3-3-3z",
    star = "M4 0l1 3h3L5.5 5l1 3L4 6.2 1.5 8l1-3L0 3h3z",
    asterisk = "M4 0l1 3h3L5.5 5l1 3L4 6.2 1.5 8l1-3L0 3h3z", line = "M0 3h8v2H0z"
)

LINE_TYPES <- c(
    solid = "solid", dash = "dashed", dot = "dotted",
    longdash = "longdash", dashdot = "dotdash", longdashdot = "twodash"
)

# Static Plotly rendering with one graphics unit per pixel

plain_text <- function(label) {
    label <- gsub("<br ?/?>", "\n", as.character(label))
    label <- gsub("</?[A-Za-z][^>]*>", "", label)
    label <- gsub("&nbsp;", " ", label, fixed = TRUE)
    label <- gsub("&lt;", "<", label, fixed = TRUE)
    label <- gsub("&gt;", ">", label, fixed = TRUE)
    return(gsub("&amp;", "&", label, fixed = TRUE))
}

title_text <- function(title) {
    if (is.list(title)) { return(plain_text(title$text %||% "")) }
    return(plain_text(title %||% ""))
}

# Older plotly layouts store the font outside the title
title_font <- function(parent) {
    return((if (is.list(parent$title)) { parent$title$font }) %||% parent$titlefont)
}

css_to_r_color <- function(css, opacity = 1) {
    is_known <- css %in% names(CSS_COLORS)
    css[is_known] <- CSS_COLORS[css[is_known]]
    is_rgb <- grepl("^rgb", css)
    channels <- matrix(0, nrow = 4, ncol = length(css))

    if (any(is_rgb)) {
        parts <- strsplit(gsub("[^0-9.,e-]", "", css[is_rgb]), ",")
        channels[, is_rgb] <- vapply(
            parts, function(part) as.numeric(c(part, 1)[1:4]) * c(1, 1, 1, 255), numeric(4)
        )
    }
    channels[, !is_rgb] <- grDevices::col2rgb(css[!is_rgb], alpha = TRUE)

    return(grDevices::rgb(
        channels[1, ], channels[2, ], channels[3, ], channels[4, ] * opacity,
        maxColorValue = 255
    ))
}

scale_colors <- function(marker, position) {
    stops <- vapply(marker$colorscale, function(stop) as.numeric(stop[[1]]), numeric(1))
    colors <- css_to_r_color(vapply(marker$colorscale, function(stop) stop[[2]], character(1)))
    colors <- grDevices::col2rgb(colors)
    channels <- vapply(1:3, function(channel) {
        stats::approx(stops, colors[channel, ], position, rule = 2)$y
    }, numeric(length(position)))
    channels <- matrix(channels, ncol = 3)
    has_value <- !is.na(position)
    scaled <- rep(NA_character_, length(position))
    scaled[has_value] <- grDevices::rgb(channels[has_value, , drop = FALSE], maxColorValue = 255)
    return(scaled)
}

marker_limits <- function(marker) {
    return(c(
        marker$cmin %||% min(marker$color, na.rm = TRUE),
        marker$cmax %||% max(marker$color, na.rm = TRUE)
    ))
}

marker_colors <- function(marker, opacity) {
    color <- marker$color %||% "#1f77b4"
    if (is.numeric(color)) {
        limits <- marker_limits(marker)
        color <- scale_colors(marker, (color - limits[1]) / diff(limits))
        color[is.na(color)] <- "transparent"
    }
    return(css_to_r_color(color, opacity * (marker$opacity %||% 1)))
}

# Maps plotly symbols such as "circle-open" to a base name. Unknown symbols become circles
base_symbols <- function(marker) {
    symbols <- sub("(-thin|-open|-dot)+$", "", as.character(marker$symbol %||% "circle"))
    return(ifelse(symbols %in% names(POINT_SHAPES), symbols, "circle"))
}

# Fall back to dashed lines for custom pixel patterns
line_type <- function(dash) {
    if (is.null(dash)) { return("solid") }
    if (!dash %in% names(LINE_TYPES)) { return("dashed") }
    return(LINE_TYPES[[dash]])
}

to_pixels <- function(axis, values) {
    if (!is.null(axis$categories) && is.character(values)) {
        values <- match(values, axis$categories) - 1
    }
    fraction <- (as.numeric(values) - axis$limits[1]) / diff(axis$limits)
    return(axis$pixels[1] + fraction * diff(axis$pixels))
}

build_axis <- function(axis, values, span) {
    axis_type <- axis$type %||% (if (is.character(values)) { "category" } else { "linear" })
    if (!axis_type %in% c("-", "linear", "category")) {
        stop("Unsupported plotly axis type: ", axis_type, call. = FALSE)
    }

    if (axis_type == "category") {
        axis$categories <- union(axis$categoryarray, values)
        limits <- c(-0.5, length(axis$categories) - 0.5)
        axis$tickvals <- axis$tickvals %||% axis$categories
    } else {
        limits <- grDevices::extendrange(as.numeric(values), f = 0.05)
    }

    axis$limits <- as.numeric(axis$range %||% limits)
    domain <- axis$domain %||% c(0, 1)
    axis$pixels <- span[1] + domain * diff(span)

    axis$tickvals <- axis$tickvals %||% pretty(axis$limits, n = 8)
    axis$ticktext <- plain_text(axis$ticktext %||% format(axis$tickvals, trim = TRUE))
    axis$tickpixels <- to_pixels(axis, axis$tickvals)
    in_range <- axis$tickpixels >= min(axis$pixels) - 0.5 & axis$tickpixels <= max(axis$pixels) + 0.5
    axis$tickpixels <- axis$tickpixels[in_range]
    axis$ticktext <- axis$ticktext[in_range]
    return(axis)
}

# Resolves "paper", "x2", and "y domain" references of shapes and annotations
ref_to_pixels <- function(ref, value, axes, span) {
    if (ref == "paper") { return(span[1] + as.numeric(value) * diff(span)) }
    axis <- axes[[sub(" domain", "", ref, fixed = TRUE)]]
    if (grepl("domain", ref, fixed = TRUE)) {
        return(axis$pixels[1] + as.numeric(value) * diff(axis$pixels))
    }
    return(to_pixels(axis, value))
}

draw_text <- function(x, y, label, font = NULL, default_size = 12, ...) {
    graphics::text(
        x, y, plain_text(label), cex = (font$size %||% default_size) / 12,
        col = css_to_r_color(font$color %||% "#444444"), xpd = NA,
        font = ifelse(grepl("<b>", label, fixed = TRUE), 2, 1), ...
    )
}

draw_markers <- function(marker, x_pos, y_pos, opacity) {
    point_count <- length(x_pos)
    is_open <- rep_len(grepl("-open", marker$symbol %||% "circle"), point_count)
    shapes <- rep_len(POINT_SHAPES[base_symbols(marker)], point_count)
    fill_colors <- rep_len(marker_colors(marker, opacity), point_count)
    border_width <- marker$line$width %||% 0
    is_outline_only <- is_open | shapes < 21

    if (any(border_width > 0) && is.character(marker$line$color)) {
        border_colors <- css_to_r_color(marker$line$color, opacity * (marker$opacity %||% 1))
        border_colors <- rep_len(border_colors, point_count)
    } else {
        border_colors <- fill_colors
    }
    border_colors <- ifelse(is_outline_only, fill_colors, border_colors)

    diameter <- marker$size %||% 6
    size_ref <- marker$sizeref %||% 1
    if (identical(marker$sizemode, "area")) {
        diameter <- 2 * sqrt(diameter / 2 / size_ref)
    } else {
        diameter <- diameter / size_ref
    }

    # A circle of cex 1 is 0.75 of the 12 px point size
    graphics::points(
        x_pos, y_pos, pch = shapes, cex = diameter / 9, col = border_colors,
        bg = ifelse(is_open, "transparent", fill_colors),
        lwd = pmax(border_width, 0.5) * 96 / 72
    )
}

draw_trace <- function(trace, axes) {
    trace_type <- trace$type %||% "scatter"
    if (!trace_type %in% c("scatter", "scattergl")) {
        stop("Unsupported plotly trace type: ", trace_type, call. = FALSE)
    }

    x_axis <- axes[[trace$xaxis %||% "x"]]
    y_axis <- axes[[trace$yaxis %||% "y"]]
    x_pos <- to_pixels(x_axis, trace$x)
    y_pos <- to_pixels(y_axis, trace$y)
    trace_mode <- trace$mode %||% "lines+markers"
    opacity <- trace$opacity %||% 1
    line <- trace$line
    line_color <- css_to_r_color(line$color %||% "#1f77b4", opacity)

    graphics::clip(x_axis$pixels[1], x_axis$pixels[2], y_axis$pixels[1], y_axis$pixels[2])

    fill <- trace$fill %||% "none"
    if (fill == "toself") {
        graphics::polygon(
            x_pos, y_pos, border = NA,
            col = css_to_r_color(trace$fillcolor %||% line$color %||% "#1f77b4", opacity)
        )
    } else if (fill != "none") {
        stop("Unsupported plotly fill: ", fill, call. = FALSE)
    }

    if (grepl("lines", trace_mode) && (line$width %||% 2) > 0) {
        graphics::lines(
            x_pos, y_pos, col = line_color, lty = line_type(line$dash),
            lwd = (line$width %||% 2) * 96 / 72
        )
    }

    if (grepl("markers", trace_mode)) { draw_markers(trace$marker, x_pos, y_pos, opacity) }

    if (grepl("text", trace_mode)) {
        placement <- strsplit(trace$textposition[1] %||% "middle center", " ")[[1]]
        draw_text(
            x_pos, y_pos, trace$text, trace$textfont,
            adj = c(
                switch(placement[2], left = 1.1, right = -0.1, 0.5),
                switch(placement[1], top = -0.6, bottom = 1.6, 0.5)
            )
        )
    }
}

draw_shape <- function(shape, axes, plot_area) {
    if (!shape$type %in% c("rect", "line")) {
        stop("Unsupported plotly shape type: ", shape$type, call. = FALSE)
    }

    edges <- function(side, span) {
        ref <- shape[[paste0(side, "ref")]] %||% side
        values <- c(shape[[paste0(side, "0")]], shape[[paste0(side, "1")]])
        if (identical(shape[[paste0(side, "sizemode")]], "pixel")) {
            return(ref_to_pixels(ref, shape[[paste0(side, "anchor")]], axes, span) + values)
        }
        return(ref_to_pixels(ref, values, axes, span))
    }

    x_edges <- edges("x", plot_area$x)
    y_edges <- edges("y", plot_area$y)
    opacity <- shape$opacity %||% 1
    width <- (shape$line$width %||% 2) * 96 / 72
    color <- css_to_r_color(shape$line$color %||% "#444444", opacity)
    if (width == 0) {
        color <- NA
    }

    if (shape$type == "line") {
        graphics::segments(
            x_edges[1], y_edges[1], x_edges[2], y_edges[2],
            col = color, lwd = width, lty = line_type(shape$line$dash)
        )
    } else {
        graphics::rect(
            x_edges[1], y_edges[1], x_edges[2], y_edges[2], border = color, lwd = width,
            col = css_to_r_color(shape$fillcolor %||% "transparent", opacity)
        )
    }
}

draw_annotation <- function(note, axes, plot_area) {
    x_pos <- ref_to_pixels(note$xref %||% "x", note$x, axes, plot_area$x)
    y_pos <- ref_to_pixels(note$yref %||% "y", note$y, axes, plot_area$y)
    x_adjust <- switch(note$xanchor %||% "center", left = 0, right = 1, 0.5)
    y_adjust <- switch(note$yanchor %||% "middle", bottom = 0, top = 1, 0.5)

    if (note$showarrow %||% TRUE) {
        x_tail <- x_pos + (note$ax %||% -10)
        y_tail <- y_pos - (note$ay %||% -30)
        graphics::arrows(
            x_tail, y_tail, x_pos, y_pos, length = 0.08, xpd = NA,
            col = css_to_r_color(note$arrowcolor %||% "#444444"),
            lwd = (note$arrowwidth %||% 1) * 96 / 72
        )
        x_pos <- x_tail
        y_pos <- y_tail
        y_adjust <- if ((note$ay %||% -30) <= 0) { -0.2 } else { 1.2 }
    }

    # Plotly anchors the rotated box. R anchors the text before rotation
    angle <- note$textangle %||% 0
    adjust <- c(x_adjust, y_adjust)
    if (angle == -90) {
        adjust <- c(y_adjust, 1 - x_adjust)
    }
    if (angle == 90) {
        adjust <- c(1 - y_adjust, x_adjust)
    }

    draw_text(
        x_pos + (note$xshift %||% 0), y_pos + (note$yshift %||% 0), note$text, note$font,
        adj = adjust, srt = -angle
    )
}

draw_grid <- function(axis, other, is_x) {
    if (isFALSE(axis$visible)) { return(invisible()) }

    draw_lines <- function(position, color, width) {
        color <- css_to_r_color(color)
        lwd <- width * 96 / 72
        if (is_x) {
            graphics::segments(position, other$pixels[1], y1 = other$pixels[2], col = color, lwd = lwd)
        } else {
            graphics::segments(other$pixels[1], position, other$pixels[2], col = color, lwd = lwd)
        }
    }

    if (!isFALSE(axis$showgrid)) {
        draw_lines(axis$tickpixels, axis$gridcolor %||% "#eeeeee", axis$gridwidth %||% 1)
    }
    has_zero <- is.null(axis$categories) && prod(axis$limits) < 0
    if (has_zero && !isFALSE(axis$zeroline)) {
        draw_lines(to_pixels(axis, 0), axis$zerolinecolor %||% "#444444", axis$zerolinewidth %||% 1)
    }
}

draw_axis <- function(axis, other, is_x, layout_font) {
    if (isFALSE(axis$visible)) { return(invisible()) }
    edge <- other$pixels[1]
    font <- axis$tickfont %||% layout_font
    angle <- axis$tickangle %||% 0
    if (angle == "auto") {
        angle <- 0
    }

    if (isTRUE(axis$showline)) {
        color <- css_to_r_color(axis$linecolor %||% "#444444")
        if (is_x) {
            graphics::segments(axis$pixels[1], edge, axis$pixels[2], col = color)
        } else {
            graphics::segments(edge, axis$pixels[1], y1 = axis$pixels[2], col = color)
        }
    }

    label_size <- 0
    if (!isFALSE(axis$showticklabels) && length(axis$ticktext) > 0) {
        text_cex <- (font$size %||% 12) / 12
        label_size <- max(graphics::strwidth(axis$ticktext, cex = text_cex))
        if (is_x) {
            label_adjust <- if (angle == 0) { c(0.5, 1) } else { c(if (angle < 0) { 1 } else { 0 }, 0.5) }
            draw_text(axis$tickpixels, edge - 6, axis$ticktext, font, adj = label_adjust, srt = -angle)
            label_size <- if (angle == 0) { 12 * text_cex } else { label_size * abs(sin(angle * pi / 180)) }
        } else {
            draw_text(edge - 6, axis$tickpixels, axis$ticktext, font, adj = c(1, 0.5))
        }
    }

    axis_font <- title_font(axis) %||% layout_font
    title_gap <- edge - label_size - 18
    if (is_x) {
        draw_text(mean(axis$pixels), title_gap, title_text(axis$title), axis_font, 14, adj = c(0.5, 0.5))
    } else {
        draw_text(title_gap, mean(axis$pixels), title_text(axis$title), axis_font, 14, adj = c(0.5, 0.5), srt = 90)
    }
}

draw_colorbar <- function(marker, plot_area, layout_font) {
    x_edges <- plot_area$x[2] + c(16, 30)
    y_edges <- mean(plot_area$y) + c(-0.3, 0.3) * diff(plot_area$y)
    limits <- marker_limits(marker)
    ramp <- scale_colors(marker, seq(1, 0, length.out = 100))
    ticks <- marker$colorbar$tickvals %||% pretty(limits)
    labels <- marker$colorbar$ticktext %||% format(ticks, trim = TRUE)
    is_shown <- ticks >= limits[1] & ticks <= limits[2]
    y_ticks <- y_edges[1] + (ticks - limits[1]) / diff(limits) * diff(y_edges)

    graphics::rasterImage(grDevices::as.raster(matrix(ramp)), x_edges[1], y_edges[1], x_edges[2], y_edges[2], xpd = NA)
    draw_text(x_edges[2] + 4, y_ticks[is_shown], labels[is_shown], layout_font, adj = c(0, 0.5))
    draw_text(x_edges[1], y_edges[2] + 8, title_text(marker$colorbar$title), layout_font, adj = c(0, 0))
}

# Reserve space for labels, titles and the color scale
plot_margins <- function(layout, traces, axis_list, has_colorbar) {
    label_width <- function(axis) {
        labels <- plain_text(axis$ticktext %||% axis$categoryarray %||% "-0.00")
        return(max(nchar(labels), 0) * (axis$tickfont$size %||% 12) * 0.55)
    }
    x_axes <- axis_list[startsWith(names(axis_list), "x")]
    y_axes <- axis_list[startsWith(names(axis_list), "y")]
    x_heights <- vapply(x_axes, function(axis) {
        angle <- suppressWarnings(as.numeric(axis$tickangle %||% 0))
        if (is.na(angle)) {
            angle <- 0
        }
        return(max(label_width(axis) * abs(sin(angle * pi / 180)), 14))
    }, numeric(1))

    return(list(
        l = max(layout$margin$l %||% 0, max(vapply(y_axes, label_width, numeric(1))) + 36),
        r = max(layout$margin$r %||% 0, if (has_colorbar) { 90 } else { 16 }),
        t = max(layout$margin$t %||% 0, 30),
        b = max(layout$margin$b %||% 0, max(x_heights) + 36)
    ))
}

render_plotly_png <- function(widget, width, height, png_file) {
    layout <- widget$layout
    traces <- Filter(function(trace) isTRUE(trace$visible %||% TRUE), widget$data)
    colorbars <- Filter(function(trace) {
        !is.null(trace$marker$colorbar) && !isFALSE(trace$marker$showscale)
    }, traces)

    axis_ids <- unique(c(
        "x", "y", unlist(lapply(traces, function(trace) c(trace$xaxis, trace$yaxis)))
    ))
    axis_list <- lapply(axis_ids, function(axis_id) {
        layout[[sub("^([xy])", "\\1axis", axis_id)]] %||% list()
    })
    names(axis_list) <- axis_ids

    margins <- plot_margins(layout, traces, axis_list, length(colorbars) > 0)
    plot_area <- list(x = c(margins$l, width - margins$r), y = c(margins$b, height - margins$t))

    axes <- lapply(axis_ids, function(axis_id) {
        side <- substr(axis_id, 1, 1)
        values <- unlist(lapply(traces, function(trace) {
            if ((trace[[paste0(side, "axis")]] %||% side) == axis_id) { return(trace[[side]]) }
        }))
        return(build_axis(axis_list[[axis_id]], values, plot_area[[side]]))
    })
    names(axes) <- axis_ids
    panels <- unique(lapply(traces, function(trace) c(trace$xaxis %||% "x", trace$yaxis %||% "y")))
    is_below <- vapply(layout$shapes, function(shape) identical(shape$layer, "below"), logical(1))

    grDevices::png(png_file, width = width * 3, height = height * 3, res = 72 * 3, pointsize = 12)
    on.exit(grDevices::dev.off())
    graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", family = "sans")
    graphics::plot.new()
    graphics::plot.window(c(0, width), c(0, height))
    reset_clip <- function() graphics::clip(0, width, 0, height)

    for (panel in panels) {
        x_axis <- axes[[panel[1]]]
        y_axis <- axes[[panel[2]]]
        graphics::rect(
            x_axis$pixels[1], y_axis$pixels[1], x_axis$pixels[2], y_axis$pixels[2],
            col = css_to_r_color(layout$plot_bgcolor %||% "#ffffff"), border = NA
        )
        draw_grid(x_axis, y_axis, is_x = TRUE)
        draw_grid(y_axis, x_axis, is_x = FALSE)
    }

    for (shape in layout$shapes[is_below]) draw_shape(shape, axes, plot_area)
    for (trace in traces) draw_trace(trace, axes)
    reset_clip()
    for (shape in layout$shapes[!is_below]) draw_shape(shape, axes, plot_area)

    for (axis_id in axis_ids) {
        axis <- axes[[axis_id]]
        is_x <- startsWith(axis_id, "x")
        other <- axes[[axis$anchor %||% (if (is_x) { "y" } else { "x" })]] %||%
            list(pixels = plot_area[[if (is_x) { "y" } else { "x" }]])
        draw_axis(axis, other, is_x, layout$font)
    }

    for (note in layout$annotations) draw_annotation(note, axes, plot_area)
    for (trace in colorbars) draw_colorbar(trace$marker, plot_area, layout$font)

    draw_text(
        mean(plot_area$x), height - 14, title_text(layout$title),
        title_font(layout), 17, adj = c(0.5, 0.5)
    )
}

# Include legend entries hidden behind the Plotly scrollbar
plotly_legend_html <- function(widget) {
    traces <- Filter(function(trace) !isFALSE(trace$visible), widget$data)
    is_shown <- widget$layout$showlegend %||% (length(traces) > 1)
    entries <- Filter(function(trace) !isFALSE(trace$showlegend) && !is.null(trace$name), traces)
    if (!is_shown || !length(entries)) { return("") }

    items <- vapply(entries, function(trace) {
        if (grepl("markers", trace$mode %||% "markers")) {
            color <- marker_colors(trace$marker, 1)[1]
            path <- LEGEND_PATHS[base_symbols(trace$marker)[1]]
        } else {
            color <- css_to_r_color(trace$line$color %||% trace$fillcolor %||% "#444444")
            path <- LEGEND_PATHS[["line"]]
        }
        return(sprintf(
            "<div><svg viewBox=\"0 0 8 8\"><path fill=\"%s\" d=\"%s\"/></svg>%s</div>",
            substr(color, 1, 7), path,
            htmltools::htmlEscape(plain_text(trace$name))
        ))
    }, character(1))

    legend_title <- htmltools::htmlEscape(title_text(widget$layout$legend$title))
    return(paste0(
        '<div class="legend-block"><b>', legend_title,
        '</b><div class="static-legend">',
        paste(items, collapse = ""), "</div></div>"
    ))
}

# Use the default size for percentage dimensions
style_pixels <- function(style, property, default) {
    pattern <- sprintf("(^|[; ])%s: *([0-9.]+)px.*", property)
    if (!grepl(pattern, style)) { return(default) }
    return(as.numeric(sub(paste0(".*?", pattern), "\\2", style, perl = TRUE)))
}
