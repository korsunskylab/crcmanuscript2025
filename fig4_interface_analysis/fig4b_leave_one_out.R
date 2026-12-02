## Fig. 4B leave-one-out sensitivity analysis (reviewer concern: MMRd vs MMRp driven by one or two patients, e.g. C107).
##
## Test (as published, step2_hubPos_vs_hubNeg.ipynb cell 32): Welch two-sample t-test (R t.test default) on each
## patient's Hub-inside (Hub+) proportion of total tumor-stromal interface length, MMRd vs MMRp.
## Per-patient lengths are rebuilt exactly as in step2 cells 19, 20 and 27 to 32.
## Run 1 uses all 14 patients ("None" omitted); runs 2 to 15 each omit one patient.
##
## Usage (from fig4_interface_analysis/):
##   Rscript fig4b_leave_one_out.R check <reference.csv>   rebuild the per-patient table and compare it to a reference
##   Rscript fig4b_leave_one_out.R                         full run: CSV, PDF (cairo_pdf) and 300 dpi PNG
## Outputs: figs/fig4b_leave_one_out/

suppressPackageStartupMessages({
    library(data.table); library(sf); library(dplyr); library(purrr); library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else 'full'
out_dir <- 'figs/fig4b_leave_one_out'

## ---- Per-patient interface lengths ----
tiles_to_omit <- read.csv('../Tessera tiles/Tessera processed results/tiles_to_exclude_from_interface_analysis.csv') %>%
    filter(tiles_to_exclude_from_interface_analysis != '') %>% pull(agg_id)
cells <- readr::read_rds('../Tessera tiles/Tessera processed results/tile_metadata_2025-07-22.rds')
cells <- cells %>% filter(!agg_id %in% tiles_to_omit)
map_df <- cells %>% select(SampleID, PatientID, MMRstatus) %>% distinct
rm(cells); invisible(gc())

d <- '../Tessera tiles/Spatial objects for tumor-stromal interfaces in all MERFISH samples/'
f <- list.files(path = d, pattern = '_tumor_stromal_interfaces.rds', full.names = TRUE)
all_interfaces <- map(map_df$SampleID, function(.id) readRDS(normalizePath(f[grepl(f, pattern = .id)])))
names(all_interfaces) <- map_df$SampleID

len <- all_interfaces %>% rbindlist(ignore.attr = TRUE) %>% st_as_sf(sf_column_name = 'x') %>%
    filter(!st_is_empty(.)) %>% mutate(len = st_length(x)) %>% as.data.frame() %>%
    mutate(Type_of_Interface = case_when(
        Type_of_Interface == 'CXCLneg tumor & CXCLneg stroma' ~ 'Hub-',
        Type_of_Interface == 'CXCLpos tumor & CXCLpos stroma' ~ 'Hub+', .default = 'Heterotypic')) %>%
    group_by(Type_of_Interface, SampleID) %>% summarize(len = sum(len), .groups = 'drop')

pp <- len %>% left_join(map_df, by = 'SampleID') %>% group_by(Type_of_Interface, PatientID, MMRstatus) %>%
    summarize(len = sum(len), .groups = 'drop') %>% group_by(PatientID, MMRstatus) %>%
    mutate(total_len = sum(len), prop_len = len / total_len) %>% ungroup

## ---- Check mode: compare the rebuilt table to a reference CSV, then stop ----
if (mode == 'check') {
    ref_path <- args[2]
    tmp <- tempfile(fileext = '.csv')
    fwrite(pp, tmp)
    same_bytes <- identical(unname(tools::md5sum(tmp)), unname(tools::md5sum(ref_path)))
    a <- fread(tmp); b <- fread(ref_path)
    same_shape <- identical(dim(a), dim(b)) && identical(names(a), names(b))
    same_keys <- same_shape && identical(a[, .(Type_of_Interface, PatientID, MMRstatus)],
                                         b[, .(Type_of_Interface, PatientID, MMRstatus)])
    num_cols <- c('len', 'total_len', 'prop_len')
    max_diff <- if (same_keys) max(sapply(num_cols, function(cc) max(abs(a[[cc]] - b[[cc]])))) else NA
    cat('Reference:', ref_path, '\n')
    cat('Rows x cols rebuilt:', dim(a), ' reference:', dim(b), '\n')
    cat('Byte identical CSV:', same_bytes, '\n')
    cat('Same columns, rows and keys:', same_keys, '\n')
    cat('Max abs difference in len, total_len, prop_len:', max_diff, '\n')
    cat(if (same_bytes) 'CHECK PASSED\n' else 'CHECK FAILED\n')
    quit(status = if (same_bytes) 0 else 1)
}

## ---- Leave-one-out Welch t-tests ----
hp <- pp %>% filter(Type_of_Interface == 'Hub+') %>% select(PatientID, MMRstatus, prop_len) %>% as.data.frame
stopifnot(nrow(hp) == 14, sum(hp$MMRstatus == 'MMRd') == 8, sum(hp$MMRstatus == 'MMRp') == 6)

## x-axis order: None, then MMRd patients, then MMRp patients (alphabetical within status)
pt_order <- hp %>% arrange(factor(MMRstatus, levels = c('MMRd', 'MMRp')), PatientID)
omit_levels <- c('None', pt_order$PatientID)

runs <- map_dfr(seq_along(omit_levels), function(i) {
    om <- omit_levels[i]
    dd <- if (om == 'None') hp else hp[hp$PatientID != om, ]
    x <- dd$prop_len[dd$MMRstatus == 'MMRd']; y <- dd$prop_len[dd$MMRstatus == 'MMRp']
    tt <- t.test(x, y)  # Welch (var.equal = FALSE), two sided
    data.frame(run = i, omitted_patient = om,
               omitted_MMRstatus = if (om == 'None') 'None' else hp$MMRstatus[hp$PatientID == om],
               n_MMRd = length(x), n_MMRp = length(y),
               mean_hub_inside_prop_MMRd = mean(x), mean_hub_inside_prop_MMRp = mean(y),
               welch_p_value = tt$p.value)
})
## Sanity: run 1 must reproduce the published p = 0.07
stopifnot(abs(runs$welch_p_value[1] - 0.0725) < 5e-4)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(runs, file.path(out_dir, 'fig4b_leave_one_out_welch.csv'))
cat('\n== Leave-one-out Welch t-tests (Hub-inside proportion) ==\n')
print(runs %>% mutate(across(starts_with('mean'), ~ round(.x, 4)), welch_p_value = signif(welch_p_value, 4)),
      row.names = FALSE)

## ---- Figure ----
cmap_MMR <- c('MMRd' = '#BE1E2D', 'MMRp' = '#1C75BC')  # project palette, src/rload.R
font <- 'Arial'

plot_df <- map_dfr(omit_levels, function(om) {
    dd <- if (om == 'None') hp else hp[hp$PatientID != om, ]
    dd$omitted <- om
    dd
}) %>% mutate(omitted = factor(omitted, levels = omit_levels),
              MMRstatus = factor(MMRstatus, levels = c('MMRd', 'MMRp')))

star_y <- max(hp$prop_len) * 1.08
stars <- runs %>% mutate(omitted = factor(omitted_patient, levels = omit_levels),
                         label = case_when(welch_p_value < 0.01 ~ '**', welch_p_value < 0.05 ~ '*', .default = '')) %>%
    filter(label != '')

label_cols <- c('black', unname(cmap_MMR[pt_order$MMRstatus]))

p <- ggplot(plot_df, aes(x = omitted, y = prop_len, color = MMRstatus)) +
    geom_boxplot(aes(fill = MMRstatus), position = position_dodge(width = 0.8), width = 0.7, alpha = 0.15,
                 outlier.shape = NA, linewidth = 0.3, show.legend = FALSE) +
    geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8, seed = 1),
               size = 0.8, stroke = 0) +
    scale_color_manual(values = cmap_MMR, name = NULL) +
    scale_fill_manual(values = cmap_MMR, guide = 'none') +
    scale_y_continuous(limits = c(0, star_y * 1.06), breaks = seq(0, 0.8, 0.2), expand = expansion(mult = c(0.02, 0))) +
    labs(x = 'Omitted patient', y = 'Hub-inside proportion\nof total interface length') +
    cowplot::theme_half_open(7, font_family = font, line_size = 0.4) +
    theme(axis.text.x = suppressWarnings(element_text(angle = 45, hjust = 1, vjust = 1, colour = label_cols)),
          legend.position = 'top', legend.justification = 'left', legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, 'pt'), legend.key.size = unit(8, 'pt')) +
    guides(color = guide_legend(override.aes = list(size = 1.5)))
if (nrow(stars)) {
    p <- p + geom_text(data = stars, aes(x = omitted, y = star_y, label = label), inherit.aes = FALSE,
                       size = 7 / .pt, family = font)
}

w <- 5.5; h <- 2.6
ggsave(file.path(out_dir, 'fig4b_leave_one_out.pdf'), p, width = w, height = h, units = 'in', device = cairo_pdf)
ggsave(file.path(out_dir, 'fig4b_leave_one_out.png'), p, width = w, height = h, units = 'in', dpi = 300, bg = 'white')
cat('\nWrote', file.path(out_dir, c('fig4b_leave_one_out_welch.csv', 'fig4b_leave_one_out.pdf', 'fig4b_leave_one_out.png')), sep = '\n')
