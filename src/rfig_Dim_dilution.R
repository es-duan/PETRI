# Script for sitching together Dim psweep figures

# Load packages ----
library(tidyverse)
library(patchwork)

# Read in figures ----
im90 <- readRDS("figures/panels/Dim_psweep90.rds")
im90d <- readRDS("figures/panels/Dim_psweep90d.rds")

# Edits to plots ----
# text variables
tx <- -14.5
ty <- 1.1
tsize <- 3.5

pA <- im90 +
  annotate("text", x = tx, y = ty,
           label = "100-fold",
           color = "white", hjust = 0, size = tsize) +
  guides(fill = guide_colourbar(position = "top",
                                display = "gradient",
                                ticks = FALSE,
                                theme = theme(legend.text = element_text(size = 6))),
         shape = guide_legend(position = "right"))


pB <- im90d +
  annotate("text", x = tx, y = ty,
           label = "1000-fold",
           color = "white", hjust = 0, size = tsize) +
  guides(fill = guide_colourbar(position = "top",
                                display = "gradient",
                                ticks = FALSE,
                                theme = theme(legend.text = element_text(size = 6))),
         shape = "none")

# Combine plots ----
final_plot <- pA + pB +
  plot_layout(nrow = 1,
              axes = "collect",
              axis_titles = "collect")

ggsave("figures/rfig_Dim_dilution.pdf",
       final_plot, width = 7, height = 4, units = "in")