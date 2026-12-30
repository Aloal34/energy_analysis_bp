#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# PKLR interface energy analysis - figures
#
# Takes the CSV tables written by energy.py and alascan.py and draws the
# figures used in the report.
#
#   Rscript plots_ggplot.R results figures AC
#   Rscript plots_ggplot.R results figures AB
# ---------------------------------------------------------------------------

library(ggplot2)

# We read the three arguments, and fall back to the paths that work from scripts/
args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "../results"
figures_dir <- if (length(args) >= 2) args[2] else "../figures"
pair        <- if (length(args) >= 3) args[3] else "AC"

dir.create(figures_dir, showWarnings = FALSE)

# A vdw energy above this value means the atoms are overlapping (steric clash)
CLASH_VDW <- 2.0

# One colour per energy component, the same in every figure
comp_colors <- c(
  elec = "#2c6fbb",
  vdw  = "#e08214",
  solv = "#4daf4a"
)

# A long name for each pair, so the titles say which interface we are looking at
pair_label <- c(
  AC = "A-C (large interface)",
  AB = "A-B (small interface)"
)[pair]

# We keep one common look: no heavy grid, no box, legend at the bottom
theme_iface <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.3, colour = "grey88"),
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(colour = "grey35", size = 9.5),
    plot.caption = element_text(colour = "grey45", size = 8, hjust = 0),
    axis.text.y = element_text(size = 8),
    legend.position = "bottom"
  )


# ===========================================================================
# 1. LOAD THE DATA
# ===========================================================================

# We build the two file paths, e.g. "results/AC_residues.csv"
res_file <- file.path(results_dir, paste0(pair, "_residues.csv"))
ala_file <- file.path(results_dir, paste0(pair, "_ala.csv"))

# We read both tables
res <- read.csv(res_file)
ala <- read.csv(ala_file)

# We build a readable residue label, e.g. "PHE350.C"
res$label <- paste0(res$resname, res$resnum, ".", res$chain)
ala$label <- paste0(ala$resname, ala$resnum, ".", ala$chain)

# We mark the residues that clash, comparing the whole vdw column at once
res$clash <- res$vdw > CLASH_VDW

# We carry the same flag to the Ala scan table, matching chain + resnum
key <- paste(res$chain, res$resnum)
ala$clash <- res$clash[match(paste(ala$chain, ala$resnum), key)]

# We keep the totals to show them in the subtitles
dg_all   <- sum(res$dG_share)
dg_clean <- sum(res$dG_share[!res$clash])
n_clash  <- sum(res$clash)


# ===========================================================================
# 2. FIGURE 1 - interaction energy of the top interface residues
# ===========================================================================

# We keep only the interface residues
iface <- res[res$interface == 1, ]

# We take the 25 most stabilising ones (most negative E_full)
top <- head(iface[order(iface$E_full), ], 25)

# We stack the three components one under the other, so ggplot can fill by them
long <- data.frame(
  label     = rep(top$label, times = 3),
  component = rep(c("elec", "vdw", "solv"), each = nrow(top)),
  energy    = c(top$elec, top$vdw, top$solv)
)

# We order the residues from most to least stabilising
long$label <- factor(
  long$label,
  levels = rev(top$label)
)
long$component <- factor(
  long$component,
  levels = c("elec", "vdw", "solv")
)

p1 <- ggplot(
  long,
  aes(x = energy, y = label, fill = component)
) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = comp_colors) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    colour = "grey30"
  ) +
  labs(
    title = paste("Interaction energy of the interface residues -", pair_label),
    subtitle = "25 most stabilising residues, split into its three components",
    x = "energy (kcal/mol)",
    y = NULL,
    fill = NULL
  ) +
  theme_iface

ggsave(
  filename = file.path(figures_dir, paste0("R_fig1_interface_energy_", pair, ".png")),
  plot = p1,
  width = 7.5,
  height = 8,
  dpi = 200
)


# ===========================================================================
# 3. FIGURE 2 - Ala scanning
# ===========================================================================

# We keep the interface residues without clashes, and the 25 largest ddG
ala_iface <- ala[ala$interface == 1 & !ala$clash, ]
top_ala <- head(ala_iface[order(-ala_iface$ddG_ala), ], 25)

# We stack the three components again, now the ones we remove with the sidechain
long_ala <- data.frame(
  label     = rep(top_ala$label, times = 3),
  component = rep(c("elec", "vdw", "solv"), each = nrow(top_ala)),
  energy    = c(top_ala$d_elec, top_ala$d_vdw, top_ala$d_solv)
)

long_ala$label <- factor(
  long_ala$label,
  levels = rev(top_ala$label)
)
long_ala$component <- factor(
  long_ala$component,
  levels = c("elec", "vdw", "solv")
)

p2 <- ggplot(
  long_ala,
  aes(x = energy, y = label, fill = component)
) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = comp_colors) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    colour = "grey30"
  ) +
  labs(
    title = paste("Computational Ala scanning -", pair_label),
    subtitle = "ddG > 0 means the sidechain was holding the interface together",
    x = "ddG on mutation to Ala (kcal/mol)",
    y = NULL,
    fill = NULL
  ) +
  theme_iface

ggsave(
  filename = file.path(figures_dir, paste0("R_fig2_alascan_", pair, ".png")),
  plot = p2,
  width = 7.5,
  height = 8,
  dpi = 200
)


# ===========================================================================
# 4. FIGURE 3 - does the Ala scan agree with the direct energies?
# ===========================================================================

# We take all the interface residues, keeping the clashes but marked apart
scat <- ala[ala$interface == 1, ]

# We correlate only the residues that do not clash
clean <- scat[!scat$clash, ]
r_clean <- cor(clean$E_full, clean$ddG_ala)
rho_clean <- cor(clean$E_full, clean$ddG_ala, method = "spearman")

# We name the five strongest hot spots on the plot
hot <- head(clean[order(-clean$ddG_ala), ], 5)

p3 <- ggplot(
  scat,
  aes(
    x = E_full,
    y = ddG_ala,
    colour = clash
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3,
    colour = "grey70"
  ) +
  geom_point(
    size = 2,
    alpha = 0.8
  ) +
  geom_text(
    data = hot,
    aes(label = label),
    hjust = -0.15,
    size = 2.9,
    colour = "grey20",
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c("FALSE" = "#2c6fbb", "TRUE" = "#d62728"),
    labels = c("FALSE" = "interface residue", "TRUE" = "steric clash")
  ) +
  labs(
    title = paste("Ala scan against direct interaction energy -", pair_label),
    subtitle = sprintf("Pearson r = %.2f, Spearman = %.2f, clashes left out of the fit",
                       r_clean, rho_clean),
    x = "direct interaction energy E_full (kcal/mol)",
    y = "ddG(Ala) (kcal/mol)",
    colour = NULL
  ) +
  theme_iface +
  theme(panel.grid.major.y = element_line(linewidth = 0.3, colour = "grey88"))

ggsave(
  filename = file.path(figures_dir, paste0("R_fig3_ala_vs_direct_", pair, ".png")),
  plot = p3,
  width = 7,
  height = 5.5,
  dpi = 200
)


# ===========================================================================
# 5. FIGURE 4 - the residues that clash
# ===========================================================================

# We only draw this one if the pair actually has clashes
if (n_clash > 0) {

  bad <- res[res$clash, ]
  bad$label <- factor(
    bad$label,
    levels = bad$label[order(bad$vdw)]
  )

  p4 <- ggplot(
    bad,
    aes(x = vdw, y = label)
  ) +
    geom_col(
      width = 0.7,
      fill = "#d62728",
      alpha = 0.9
    ) +
    labs(
      title = paste("Residues with steric clashes -", pair_label),
      subtitle = sprintf("dG = %.0f kcal/mol with them, %.0f without", dg_all, dg_clean),
      x = "vdw energy (kcal/mol)",
      y = NULL,
      caption = "The structure was never energy minimised, so a few rebuilt sidechains overlap."
    ) +
    theme_iface

  ggsave(
    filename = file.path(figures_dir, paste0("R_fig4_clashes_", pair, ".png")),
    plot = p4,
    width = 6.5,
    height = 3.4,
    dpi = 200
  )
}



# ===========================================================================
# 6. FIGURE 5 - known disease variants that sit on this interface
# ===========================================================================

# We only draw this if the variants file for this pair exists
var_file <- file.path(results_dir, paste0(pair, "_variants.csv"))

if (file.exists(var_file)) {

  var <- read.csv(var_file)

  # We keep the ones whose sidechain could be built without overlapping
  var_ok <- var[var$reliable == 1, ]
  var_ok$variant <- factor(
    var_ok$variant,
    levels = var_ok$variant[order(var_ok$ddG_vs_wt)]
  )

  # We colour by whether the variant weakens or not the interface
  var_ok$effect <- ifelse(var_ok$ddG_vs_wt > 0, "weakens", "does not weaken")

  p5 <- ggplot(
    var_ok,
    aes(x = ddG_vs_wt, y = variant, fill = effect)
  ) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("weakens" = "#c0392b", "does not weaken" = "#7f8c8d")) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.4,
      colour = "grey30"
    ) +
    labs(
      title = paste("Known PKLR variants on the", pair_label),
      subtitle = sprintf("%d of %d variants could be modelled without steric overlap",
                         nrow(var_ok), nrow(var)),
      x = "ddG against the wild type (kcal/mol)",
      y = NULL,
      fill = NULL,
      caption = "United-atom model, so the absolute values are larger than the full-atom ones."
    ) +
    theme_iface

  ggsave(
    filename = file.path(figures_dir, paste0("R_fig5_variants_", pair, ".png")),
    plot = p5,
    width = 7,
    height = 0.28 * nrow(var_ok) + 2.4,
    dpi = 200
  )
}


# ===========================================================================
# 7. FIGURE 6 - how much energy the distance cutoff actually captures
# ===========================================================================

# We add up each component over all residues, and over the interface ones only
comps <- c("elec", "vdw", "solv")
tot_all <- sapply(comps, function(cc) sum(res[[cc]]))
tot_ifa <- sapply(comps, function(cc) sum(res[[cc]][res$interface == 1]))

cover <- data.frame(
  component = factor(rep(comps, 2), levels = comps),
  group     = rep(c("all residues", "interface residues"), each = length(comps)),
  energy    = c(tot_all, tot_ifa)
)

# We write the recovered percentage on top of the interface bars
labs_pct <- data.frame(
  component = factor(comps, levels = comps),
  energy    = tot_ifa,
  pct       = sprintf("%.0f%%", 100 * tot_ifa / tot_all)
)

p6 <- ggplot(
  cover,
  aes(x = component, y = energy, fill = group)
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_text(
    data = labs_pct,
    mapping = aes(x = component, y = energy, label = pct),
    inherit.aes = FALSE,
    vjust = 1.3,
    nudge_x = 0.2,
    size = 3.2,
    colour = "grey20"
  ) +
  scale_fill_manual(values = c("all residues" = "#b0b7bd",
                               "interface residues" = "#2c6fbb")) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.4,
    colour = "grey30"
  ) +
  labs(
    title = paste("Energy captured by the 6.0 A interface -", pair_label),
    subtitle = "If the cutoff were too small, the blue bars would fall short",
    x = NULL,
    y = "energy (kcal/mol)",
    fill = NULL
  ) +
  theme_iface +
  theme(panel.grid.major.y = element_line(linewidth = 0.3, colour = "grey88"),
        panel.grid.major.x = element_blank())

ggsave(
  filename = file.path(figures_dir, paste0("R_fig6_coverage_", pair, ".png")),
  plot = p6,
  width = 6.5,
  height = 4.2,
  dpi = 200
)

cat(sprintf("%s: dG = %.1f kcal/mol (%.1f without the %d clashes), r = %.2f\n",
            pair, dg_all, dg_clean, n_clash, r_clean))
cat("figures written to", figures_dir, "\n")
