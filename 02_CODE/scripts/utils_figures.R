# Common style of the figures of the project (colours, theme, saving, order of the cell types).
# Sourced by every notebook. Figures specific to one question are in that question's script.

library(ggplot2)

# Project colours (pastel = backgrounds, dark = accents), as in the slides and the report
project_colours <- list(
  preprocessing = c(light = "#cfd6f8", dark = "#3849a2"),
  Q1 = c(light = "#a8e6dc", dark = "#1b8a78"),
  Q2 = c(light = "#ffcf9e", dark = "#d46a00"),
  Q3 = c(light = "#e2a9f1", dark = "#8e3fb0"),
  Q4 = c(light = "#7ed957", dark = "#2f7d12"),
  Q5 = c(light = "#fbe38c", dark = "#a88600")
)

# Disease colours, identical in every notebook
col_disease <- c(SCZ = "#2166ac", BD = "#b2182b", "SCZ vs BD" = "grey40")

theme_project <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title          = element_text(face = "bold", size = base_size + 2, colour = "#3849a2"),
      plot.subtitle       = element_text(size = base_size, colour = "grey25"),
      plot.caption        = element_text(size = base_size - 2, colour = "grey40", hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      strip.background    = element_rect(fill = "grey95", colour = "grey70"),
      strip.text          = element_text(face = "bold"),
      legend.position     = "bottom",
      panel.grid.minor    = element_blank()
    )
}

# Save a figure as <name>.png (300 dpi); 10 x 6 inches fits a slide and a report page.
save_figure <- function(p, name, dir, width = 10, height = 6, dpi = 300) {
  path <- file.path(dir, paste0(name, ".png"))
  ggsave(path, p, width = width, height = height, dpi = dpi, bg = "white")
  invisible(path)
}

# "HALLMARK_INFLAMMATORY_RESPONSE" -> "Inflammatory response" (GO descriptions are already readable)
clean_set_name <- function(x, max_char = 60) {
  is_id <- grepl("^[A-Z0-9_]+$", x)
  name <- sub("^(HALLMARK|GOBP|REACTOME|SYNGO)_", "", x[is_id])
  name <- tolower(gsub("_", " ", name))
  # a few acronyms back in capitals
  for (a in c("TNFA", "NFKB", "MTORC1", "MYC", "E2F", "G2M", "KRAS", "IL6", "IL2", "JAK", "STAT3", "STAT5",
              "DNA", "RNA", "UV", "P53", "TGF", "PI3K", "AKT", "WNT", "GABA", "ROS", "MHC", "ECM")) {
    name <- gsub(paste0("\\b", tolower(a), "\\b"), a, name)
  }
  x[is_id] <- paste0(toupper(substr(name, 1, 1)), substr(name, 2, nchar(name)))
  ifelse(nchar(x) > max_char, paste0(substr(x, 1, max_char - 3), "..."), x)
}

# ---------------------------------------------------------------------------------------
# Cell types: families and order, the same in every figure of the project
# ---------------------------------------------------------------------------------------

# The four families of cell types (subclasses), in the order used in the figures.
FAMILIES <- c("Excitatory neurons", "Inhibitory neurons", "Glial cells", "Vascular cells")

# Family of each cell type: EN_* = excitatory neurons, IN_* = inhibitory neurons,
# Astro / Micro / Oligo / OPC = glial cells, the others (Endo, PC, SMC, VLMC...) = vascular cells.
cell_family <- function(x) {
  ifelse(grepl("^EN_", x), "Excitatory neurons",
  ifelse(grepl("^IN_", x), "Inhibitory neurons",
  ifelse(x %in% c("Astro", "Micro", "Oligo", "OPC"), "Glial cells", "Vascular cells")))
}

# Excitatory neurons, then inhibitory neurons, glial cells and vascular cells; alphabetical inside a family
# (method = "radix" gives the same order on every computer, whatever the language settings).
order_cell_types <- function(x) {
  u <- unique(as.character(x))
  u[order(match(cell_family(u), FAMILIES), gsub("_", " ", toupper(u)), method = "radix")]
}

# ---------------------------------------------------------------------------
# Reasoning diagram of a notebook (Overview)
# ---------------------------------------------------------------------------

# Columns of boxes linked by arrows, a conclusion box at the bottom.
# cols: data.frame(head, sub, fill, border); boxes: data.frame(col, step, text, out)
plot_reasoning_diagram <- function(cols, boxes, conclusion, title, subtitle, w = 0.42, h = 0.41) {
  cols$x <- seq_len(nrow(cols))
  boxes <- merge(boxes, cols[, c("x", "fill", "border")], by.x = "col", by.y = "x")
  boxes$x <- boxes$col
  boxes <- do.call(rbind, lapply(split(boxes, boxes$col), function(d) { d$y <- rev(seq_len(nrow(d))) + (4 - nrow(d)); d }))
  ymax <- 4
  arrows_in <- do.call(rbind, lapply(split(boxes, boxes$col), function(d) if (nrow(d) > 1) data.frame(x = d$x[-nrow(d)], y = d$y[-nrow(d)]) else NULL))
  n <- nrow(cols)
  ggplot() +
    geom_segment(data = arrows_in, aes(x = x, xend = x, y = y - h, yend = y - 1 + h),
                          arrow = arrow(length = unit(0.18, "cm"), type = "closed"), colour = "grey45") +
    (if (n > 1) annotate("segment", x = seq_len(n - 1) + w + 0.01, xend = seq_len(n - 1) + 1 - w - 0.01,
                                  y = ymax + 0.64, yend = ymax + 0.64,
                                  arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
                                  colour = "grey30", linewidth = 1.2)) +
    geom_rect(data = boxes, aes(xmin = x - w, xmax = x + w, ymin = y - h, ymax = y + h,
                                                  fill = I(fill), colour = I(border)), linewidth = 0.6) +
    geom_text(data = boxes, aes(x = x - w + 0.03, y = y + h - 0.06, label = step),
                       hjust = 0, vjust = 1, fontface = "bold", size = 4.4) +
    geom_text(data = boxes, aes(x = x, y = y + 0.04, label = text), size = 4.6, lineheight = 0.95) +
    geom_label(data = subset(boxes, out != ""), aes(x = x + w - 0.03, y = y - h + 0.06, label = out),
                        hjust = 1, vjust = 0, size = 4, fontface = "bold", fill = "white", label.size = 0.3) +
    geom_text(data = cols, aes(x = x, y = ymax + 0.75, label = head), fontface = "bold", size = 5.6) +
    geom_text(data = cols, aes(x = x, y = ymax + 0.53, label = sub), size = 4.3, colour = "grey35") +
    annotate("rect", xmin = 1 - w, xmax = n + w, ymin = -0.05, ymax = 0.4, fill = "grey95", colour = "grey40", linewidth = 0.5) +
    annotate("text", x = (n + 1) / 2, y = 0.175, size = 4.6, label = conclusion) +
    coord_cartesian(xlim = c(1 - w - 0.03, n + w + 0.03), ylim = c(-0.1, ymax + 0.9), expand = FALSE) +
    labs(title = title, subtitle = subtitle) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", colour = "#3849a2", size = 18),
                   plot.subtitle = element_text(size = 13.5, colour = "grey30"),
                   plot.margin = margin(10, 10, 10, 10), plot.background = element_rect(fill = "white", colour = NA))
}
