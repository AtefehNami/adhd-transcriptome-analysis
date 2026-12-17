library(data.table)
library(ggplot2)
font_list <- systemfonts::system_fonts()
if (!any(tolower(font_list$family) == "arial")) stop("Install or expose Arial to the graphics device.")
meta <- fread("config/sample_metadata.csv")
d <- merge(fread("results/maturation_scores.csv"), meta, by = c("Sample", "Group"))
d[, center := match(Group, c("Control", "ADHD"))]
# Fixed offsets preserve true y-coordinates and expose close observations.
setorder(d, center, Clone, Replicate)
d[, x := center + seq(-0.20, 0.20, length.out = .N), by = Group]
means <- d[, .(y = mean(Total_singscore)), by = center]
comparison <- fread("results/welch_comparison.csv")[Contrast == "ADHD minus HDFn"]
stopifnot(nrow(comparison) == 1L, is.finite(comparison$P))
span <- diff(range(d$Total_singscore))
bracket_y <- max(d$Total_singscore) + 0.11 * span
key_order <- c("HDFn", "mean", "A", "B")
panel <- ggplot(d) +
  geom_segment(data = means, aes(x = center - 0.20, xend = center + 0.20, y = y, yend = y,
                                 colour = "mean"), linewidth = 0.38, lineend = "butt", show.legend = TRUE) +
  geom_point(aes(x, Total_singscore, colour = Clone, shape = Clone), size = 2.1, stroke = 0.2,
             show.legend = TRUE) +
  annotate("segment", x = c(1, 1, 2), xend = c(1, 2, 2),
           y = bracket_y - c(0.035, 0, 0) * span,
           yend = bracket_y - c(0, 0, 0.035) * span, linewidth = 0.3) +
  annotate("text", x = 1.5, y = bracket_y + 0.055 * span,
           label = sprintf("p = %.3f", comparison$P), family = "Arial", size = 8, size.unit = "pt") +
  scale_colour_manual(name = NULL, breaks = key_order,
                      values = c(HDFn = "#287E8D", mean = "black", A = "#BD5A40", B = "#BD5A40"),
                      labels = c("HDFn control", "Group mean", "ADHD clone A", "ADHD clone B")) +
  scale_shape_manual(values = c(HDFn = 15, A = 16, B = 17), guide = "none") +
  guides(colour = guide_legend(nrow = 2, byrow = FALSE,
                               override.aes = list(shape = c(15, NA, 16, 17),
                                                   linetype = c(0, 1, 0, 0)))) +
  scale_x_continuous(breaks = 1:2, labels = c("Control", "ADHD"), limits = c(0.57, 2.43),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = scales::breaks_width(0.01),
                     labels = scales::label_number(accuracy = 0.01),
                     expand = expansion(mult = c(0.12, 0.12))) +
  labs(x = NULL, y = "Neuronal maturation singscore",
       caption = "Each point represents one differentiation culture.") +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.height = grid::unit(3.7, "mm"), legend.key.width = grid::unit(4.8, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "mm"),
        plot.caption = element_text(size = 8, hjust = 0.5, margin = margin(t = 3)),
        axis.text = element_text(size = 8, colour = "black"),
        axis.title.y = element_text(size = 8, margin = margin(r = 4)),
        axis.line = element_line(linewidth = 0.32), axis.ticks = element_line(linewidth = 0.32),
        axis.ticks.length = grid::unit(1.1, "mm"), plot.margin = margin(4, 5, 3, 3))
for (fmt in c("pdf", "svg", "png")) {
  # PNG devices use pixels. Request physical dimensions and resolution directly.
  path <- sprintf("figures/MS117_maturation.%s", fmt)
  if (fmt == "png") {
    grDevices::png(path, width = 72, height = 75, units = "mm", res = 600, type = "cairo")
    print(panel)
    grDevices::dev.off()
  } else {
    device <- switch(fmt, pdf = grDevices::cairo_pdf, svg = svglite::svglite)
    ggsave(path, panel, device = device, width = 72, height = 75, units = "mm", bg = "white")
  }
}
