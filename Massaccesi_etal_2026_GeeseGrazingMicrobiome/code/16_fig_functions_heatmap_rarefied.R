# ==============================================================================
# 16_fig_functions_heatmap_rarefied.R -- RAREFIED-DATA REPLICATE of the Fig 5
#   plain heatmap+dots figure (14_fig_functions_heatmap.R, mode "plain"),
#   plotting the tables written by 15_functions_selected_rarefied.R. The layout,
#   palette and styling are copied verbatim from script 20 so the two PDFs are
#   directly comparable side by side.
#
# Inputs : results/func_selected_{fungaltraits,faprotax,picrust2}_rarefied.csv
# Outputs: figures/Fig_5_functions_heatmap_dots_plain_rarefied.{pdf,png}
# ==============================================================================

# Locate the paper directory: this file is <ROOT>/code/<script>.R
ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressPackageStartupMessages(library(patchwork))

rd <- function(tool) read.csv(file.path(TAB_DIR, sprintf("func_selected_%s_rarefied.csv", tool)),
                              check.names = FALSE) %>% filter(tags != "")
sel <- bind_rows(rd("fungaltraits"), rd("faprotax"), rd("picrust2")) %>%
  mutate(letters = ifelse(is.na(letters), "", letters))

# ---------------------------------------------------------- categories -------
category_of <- function(tool, f) {
  f <- tolower(f)
  case_when(
    tool == "FungalTraits" & grepl("pathogen|trunk|black-foot|parasite", f) ~ "Pathotrophs",
    tool == "FungalTraits" & grepl("saprotroph", f)                          ~ "Saprotrophs",
    tool == "FungalTraits" & grepl("mycorrhizal|endophyte", f)               ~ "Symbiotrophs",
    tool == "FAPROTAX" & grepl("nitr|ammonia|urea|ureolysis", f)             ~ "N cycling",
    tool == "FAPROTAX" & grepl("parasite|pathogen|gut|symbiont", f)          ~ "Animal-associated",
    tool == "FAPROTAX"                                                       ~ "C cycling",
    tool == "PICRUSt2" & grepl("^(nif|amo|hao|nar|nap|nir|nor|nos|nrf|ure)", f) ~ "N cycling",
    tool == "PICRUSt2" & grepl("^(pho|app|phn|gcd|pqq|ppk|pst)", f)          ~ "P cycling",
    tool == "PICRUSt2"                                                       ~ "C cycling",
    TRUE ~ "Other")
}
CAT_ORDER <- c("Pathotrophs", "Saprotrophs", "Symbiotrophs",
               "N cycling", "P cycling", "C cycling", "Animal-associated", "Other")
TOOL_TITLE <- c(FungalTraits = "Fungi — FungalTraits",
                FAPROTAX     = "Prokaryotes — FAPROTAX",
                PICRUSt2     = "Prokaryotes — PICRUSt2")
TOOL_UNIT  <- c(FungalTraits = "% of fungal reads",
                FAPROTAX     = "% of prokaryotic reads",
                PICRUSt2     = "copies per genome")

sel <- sel %>%
  mutate(Category = factor(category_of(Tool, Function), levels = CAT_ORDER),
         RowLab = Label)

zs <- sel %>% select(Tool, Function, none, low, high) %>%
  pivot_longer(c(none, low, high), names_to = "Geese", values_to = "mean") %>%
  group_by(Tool, Function) %>%
  mutate(z = if (sd(mean) > 0) (mean - mean(mean)) / sd(mean) else 0) %>% ungroup() %>%
  mutate(Geese = factor(Geese, levels = GEESE_LEVELS))
lett <- sel %>% filter(letters != "") %>%
  mutate(l = strsplit(letters, " ")) %>% select(Tool, Function, l) %>% unnest_longer(l) %>%
  group_by(Tool, Function) %>% mutate(Geese = factor(GEESE_LEVELS, levels = GEESE_LEVELS)) %>% ungroup()

TXT <- 9
Z_LOW <- "#008B8B"; Z_MID <- "#FFFFFF"; Z_HIGH <- "#8B008B"
OPEN_GLYPH  <- c(none = "○", low = "△", high = "□")
X_LEVELS <- c("OTUs", GEESE_LEVELS, "q")
header_plain <- {
  col <- setNames(rep("#1A1A1A", 3), GEESE_LEVELS)
  c(OTUs = "<span style='color:#555555'>OTUs</span>",
    setNames(sprintf("<span style='color:%s'>%s</span> %s",
                     col[GEESE_LEVELS], OPEN_GLYPH[GEESE_LEVELS], GEESE_LEVELS), GEESE_LEVELS),
    q = "KW *q*")
}
Z_TITLE <- "Grazing effect within each function\n(z-score of the three group means)"
Z_LIM <- c(-1.2, 1.2)

block <- function(tool) {
  s <- sel %>% filter(Tool == tool) %>% arrange(Category, desc(mean_all)) %>%
    mutate(Key = factor(Function, levels = rev(Function)))
  labs_y <- setNames(s$RowLab, s$Function)
  z <- zs %>% filter(Tool == tool) %>% inner_join(s %>% select(Function, Key, Category), by = "Function")
  l <- lett %>% filter(Tool == tool) %>% inner_join(s %>% select(Function, Key, Category), by = "Function")
  facet <- facet_grid(Category ~ ., scales = "free_y", space = "free_y", switch = "y")

  heat <- ggplot(z, aes(Geese, Key, fill = z)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(data = l, aes(Geese, Key, label = l), size = TXT / 3, inherit.aes = FALSE) +
    geom_text(data = s, aes(x = "OTUs", y = Key, label = n_otus), size = TXT / 3.2,
              colour = "grey35", inherit.aes = FALSE) +
    geom_text(data = s, aes(x = "q", y = Key,
                            label = ifelse(is.na(q), "", ifelse(q < 0.001, "<0.001", sprintf("%.3f", q))),
                            fontface = ifelse(!is.na(q) & q <= 0.05, "bold", "plain"),
                            colour = !is.na(q) & q <= 0.05),
              size = TXT / 3.2, inherit.aes = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "grey5", `FALSE` = "grey50"), guide = "none") +
    facet +
    scale_fill_gradient2(Z_TITLE,
                         low = Z_LOW, mid = Z_MID, high = Z_HIGH,
                         limits = Z_LIM, oob = scales::squish, breaks = c(-1, 0, 1),
                         labels = c("-1\nlower", "0", "+1\nhigher"),
                         guide = guide_colorbar(barwidth = unit(5, "cm"),
                                                barheight = unit(0.45, "cm"),
                                                title.position = "top", frame.colour = "grey40",
                                                ticks.colour = "grey40")) +
    scale_x_discrete(position = "top", expand = expansion(add = c(0.25, 0.35)), limits = X_LEVELS,
                     labels = header_plain) +
    scale_y_discrete(labels = labs_y, expand = c(0, 0)) +
    labs(title = TOOL_TITLE[[tool]], x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = TXT) +
    theme(plot.title = element_text(face = "bold", size = TXT + 1.5, hjust = 1),
          plot.title.position = "plot",
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, size = TXT),
          strip.background = element_rect(fill = "grey95", colour = NA),
          axis.text.y = element_text(size = TXT, colour = "grey10"),
          axis.text.x.top = element_markdown(size = TXT + 0.5, face = "bold", colour = "grey10"),
          panel.grid = element_blank(), panel.spacing.y = unit(3, "pt"),
          plot.margin = margin(2, 2, 6, 2))

  pts <- s %>% select(Function, Key, Category, none, low, high) %>%
    pivot_longer(c(none, low, high), names_to = "Geese", values_to = "value") %>%
    mutate(Geese = factor(Geese, levels = GEESE_LEVELS), value = pmax(value, 1e-4))
  rng <- pts %>% group_by(Key, Category) %>% summarise(lo = min(value), hi = max(value), .groups = "drop")
  dots <- ggplot(pts, aes(value, Key)) +
    geom_segment(data = rng, aes(x = lo, xend = hi, y = Key, yend = Key),
                 colour = "grey45", linewidth = 0.35, linetype = "dotted", inherit.aes = FALSE) +
    geom_point(aes(shape = Geese), colour = "grey10", size = 2.7, stroke = 0.7) +
    scale_shape_manual(values = c(none = 1, low = 2, high = 0), guide = "none") +
    facet +
    scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
    labs(x = paste0("Group mean, ", TOOL_UNIT[[tool]], " (log)"), y = NULL) +
    theme_bw(base_size = TXT) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          strip.text = element_blank(), strip.background = element_blank(),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey93"),
          panel.spacing.y = unit(3, "pt"),
          axis.title.x = element_text(size = TXT), axis.text.x = element_text(size = TXT - 1),
          plot.margin = margin(2, 6, 6, 2))
  list(heat = heat, dots = dots, n = nrow(s))
}

b <- lapply(c("FungalTraits", "FAPROTAX", "PICRUSt2"), block)
n <- sapply(b, `[[`, "n")
rows <- lapply(b, function(x) x$heat + x$dots + plot_layout(widths = c(1.8, 1.5)))
Fig <- wrap_plots(rows, ncol = 1, heights = n + 2.5) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("a", "", "b", "", "c", ""))) &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = TXT, face = "bold", hjust = 0.5),
        legend.text = element_text(size = TXT),
        plot.tag = element_text(size = 13, face = "bold"))
W <- 10; H <- 0.24 * sum(n + 2.5) + 1.3
out <- file.path(FIG_DIR, "Fig_5_functions_heatmap_dots_plain_rarefied.pdf")
ggsave(out, Fig, width = W, height = H, device = cairo_pdf)
ggsave(sub("\\.pdf$", ".png", out), Fig, width = W, height = H, dpi = 300)
message("[fig] ", out, " (+ .png)")
