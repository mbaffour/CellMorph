# =============================================================================
# 3.12.0: underscores shown as spaces on figures (display only), and the full
# comparison table behind the Distributions brackets.
# =============================================================================
load_cellmorphr_core()
library(ggplot2)

grob_text <- function(p) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplotGrob(p)
  out <- character(0)
  walk <- function(x) {
    if (inherits(x, "text") || inherits(x, "titleGrob")) out <<- c(out, as.character(x$label))
    if (!is.null(x$grobs)) for (ch in x$grobs) walk(ch)
    if (!is.null(x$children)) for (ch in x$children) walk(ch)
  }
  walk(g); unique(out)
}

test_that("despace_plot removes underscores from legends, axes, strips and titles without touching the data", {
  d <- data.frame(Cond = factor(c("Phage_MOI_1", "No_phage", "Phage_MOI_1", "No_phage")), y = 1:4,
                  Time_min = c(0, 0, 60, 60), Panel = c("p_1", "p_1", "p_2", "p_2"))
  p <- ggplot(d, aes(Cond, y, fill = Cond)) + geom_col() + facet_wrap(~ Panel) +
    scale_fill_manual(values = c(Phage_MOI_1 = "#0072B2", No_phage = "#D55E00")) + labs(title = "Area_by_condition")
  q <- despace_plot(p)
  txt <- grob_text(q)
  expect_false(any(grepl("_", txt)))
  expect_true(all(c("Phage MOI 1", "No phage", "p 1", "Area by condition") %in% txt))
  # the original plot (a reactive's cached object) is unchanged, and so is the data
  expect_true(any(grepl("_", grob_text(p))))
  expect_identical(levels(q$data$Cond), c("No_phage", "Phage_MOI_1"))
  # colours still map by the real names
  infos <- legend_scale_info(q)
  expect_equal(unname(infos[[1]]$values), c("#D55E00", "#0072B2"))
  expect_equal(infos[[1]]$labels, c("No phage", "Phage MOI 1"))
  # default scales and column-name axis titles too, and applying twice is harmless
  p2 <- ggplot(d, aes(Time_min, y, colour = Cond)) + geom_point()
  txt2 <- grob_text(despace_plot(despace_plot(p2)))
  expect_false(any(grepl("_", txt2)))
  expect_true("Time min" %in% txt2)
  # patchwork composites
  if (requireNamespace("patchwork", quietly = TRUE)) {
    expect_false(any(grepl("_", grob_text(despace_plot(patchwork::wrap_plots(p, p2))))))
  }
})

test_that("compute_sig_table returns every comparison with the same adjusted p as the brackets", {
  set.seed(3)
  rs <- expand.grid(Condition = c("Ctrl", "A", "B"), Time_min = c(0, 60), Replicate = 1:3, stringsAsFactors = FALSE)
  rs$median_val <- rnorm(nrow(rs), 10 + (rs$Condition == "B") * 4 * (rs$Time_min == 60), 0.5)
  rs$n_cells <- 50
  res <- compute_sig_table(rs, list(c("Ctrl", "A"), c("Ctrl", "B")), times = c(0, 60), show_ns = FALSE, max_per_time = 1)
  expect_equal(nrow(res$full), 4)
  expect_equal(res$family_size, 4)
  expect_equal(res$full$p_adj, p.adjust(res$full$p_raw, "holm"))
  shown <- res$full[res$full$Shown_on_figure, ]
  expect_equal(nrow(shown), nrow(res$annot))
  expect_equal(shown$p_adj, res$annot$p_adj)
  b <- res$full[res$full$Time_min == 60 & res$full$Group_2 == "B", ]
  expect_equal(b$Difference_2_minus_1, b$Mean_2 - b$Mean_1)
  expect_true(b$CI95_low < b$Difference_2_minus_1 && b$Difference_2_minus_1 < b$CI95_high)
  expect_equal(b$N_Cells_2, 150)
})

test_that("write-up helpers read group labels and format numbers for prose", {
  expect_equal(writeup_group("Condition=Phage_MOI_0.1 | Time_min=60 min"), "Phage MOI 0.1 at 60 min")
  expect_equal(writeup_group("Condition=Phage_MOI_0.1 | Time_min=60 min", drop = "Time_min"), "Phage MOI 0.1")
  expect_equal(writeup_stratum("Time_min=60")$phrase, "At 60 min")
  expect_equal(writeup_p(c(0.0004, 0.0123, 1)), c("p < 0.001", "p = 0.012", "p > 0.99"))
  expect_equal(writeup_num(c(2.4, -1.744, 15.83)), c("2.4", "−1.74", "15.8"))
  expect_equal(writeup_term("Condition:Time_fac"), "the condition × time interaction")
})
