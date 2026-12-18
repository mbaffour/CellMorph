# =============================================================================
# 3.13.0: the project file (.cmproj). One file holds the data as it stands,
# every restorable control, colours, units, timepoint labels, which analyses
# were run and an edited write-up; opening it brings all of that back.
# =============================================================================
load_cellmorphr_core()

project_fixture <- function() {
  df <- data.frame(
    Condition = c("Ctrl", "Phage_MOI_0.1", "Ctrl", "Phage_MOI_0.1", "µ-treated"),
    Time_min  = c(0, 0, 60, 60, 60),
    Replicate = factor(c("R2", "R10", "R2", "R10", "R1"), levels = c("R2", "R10", "R1")),
    Area = c(1.5, 2.123456789012, NA, 1e-9, 1/3),
    Count = c(1L, NA, 3L, 4L, 5L),
    Keep = c(TRUE, FALSE, NA, TRUE, TRUE),
    Note = c("a", NA, "with, comma", "quote \"x\"", ""),
    stringsAsFactors = FALSE)
  list(cm_project = 1L, app_version = "3.13.0", saved_at = "2026-12-17 10:00:00",
       data = list(source = "plate1.csv", frame = project_frame_to_doc(df), measure_cols = list("Area", "Count"),
                   time_synthetic = FALSE, time_labels = list(`0` = "start", `60` = "1 h")),
       units = list(Area = "µm²"),
       colour_map = list(Ctrl = "#0072b2", `Phage_MOI_0.1` = "#D55E00", bad = "red"),
       inputs = list(measure = "Count", show_sig = TRUE, dist_conditions = list(), dist_custom_y_min = NA,
                     traj_point_size = 2.5, pub_panels = list("dist", "traj"), dist_custom_title = "",
                     run_stats = 3L, dist_size_preset = "single", stat_writeup = "text", `data_table_state` = "x"),
       ran = list(stats = TRUE, trend = FALSE, clustering = TRUE, multifeature = FALSE),
       writeup = list(edited = TRUE, text = "My edited results."),
       df = df)
}

test_that("a data table survives the file column by column: types, level order, missing values, every digit", {
  fx <- project_fixture(); df <- fx$df
  back <- project_doc_to_frame(jsonlite::fromJSON(
    project_to_json(project_frame_to_doc(df)),
    simplifyVector = FALSE))
  expect_identical(names(back), names(df))
  expect_identical(back$Condition, df$Condition)
  expect_identical(levels(back$Replicate), c("R2", "R10", "R1"))   # not re-sorted
  expect_identical(as.character(back$Replicate), as.character(df$Replicate))
  expect_identical(back$Area, df$Area)                             # NA in place, small and long numbers exact
  expect_identical(back$Count, df$Count)
  expect_identical(back$Keep, df$Keep)
  expect_identical(back$Note, df$Note)
  # numbers come back bit for bit, including ones that need 17 digits
  set.seed(3); x <- c(stats::rlnorm(500), 0.1 + 0.2, 1e300, -1e-300, 0, Inf, -Inf, NaN, NA)
  rt <- project_doc_to_frame(jsonlite::fromJSON(
    project_to_json(project_frame_to_doc(data.frame(x = x))),
    simplifyVector = FALSE))$x
  expect_identical(rt, x)
  expect_identical(unclass(project_number_json(c(2.5, 0.1, NA, 2.527))), "[2.5,0.1,null,2.527]")   # short where short is exact
  # a one-row table is still a table
  one <- project_doc_to_frame(jsonlite::fromJSON(
    project_to_json(project_frame_to_doc(df[1, ])),
    simplifyVector = FALSE))
  expect_identical(nrow(one), 1L); expect_identical(one$Area, 1.5)
  expect_error(project_doc_to_frame(list(nrow = 2, columns = list(list(name = "a", type = "numeric", values = list(1))))),
               "different lengths")
})

test_that("a project file is compressed, recognised by name or content, and reads back whole", {
  fx <- project_fixture(); doc <- fx; doc$df <- NULL
  f <- tempfile(fileext = ".cmproj"); on.exit(unlink(f))
  project_write(doc, f)
  expect_identical(readBin(f, "raw", 2), as.raw(c(0x1f, 0x8b)))    # gzip
  expect_true(is_project_file(f, "anything.cmproj"))
  expect_true(is_project_file(f, "renamed.json"))                  # by its content
  expect_false(is_project_file(f, "data.csv"))
  pr <- project_read(f)
  expect_true(pr$ok)
  expect_identical(pr$data$Area, fx$df$Area)
  expect_identical(pr$data$Condition, fx$df$Condition)
  expect_true(is.factor(pr$data$Replicate))
  expect_identical(pr$measures, c("Area", "Count"))
  expect_identical(pr$source, "plate1.csv")
  expect_identical(pr$time_labels, c(`0` = "start", `60` = "1 h"))
  expect_identical(pr$units, c(Area = "µm²"))
  # colours: upper case, and anything that is not a hex colour is dropped
  expect_identical(pr$colour_map, c(Ctrl = "#0072B2", `Phage_MOI_0.1` = "#D55E00"))
  expect_identical(pr$ran, list(stats = TRUE, trend = FALSE, clustering = TRUE, multifeature = FALSE))
  expect_identical(pr$writeup, "My edited results.")
  # a plain (unzipped) copy opens too
  g <- tempfile(fileext = ".json"); on.exit(unlink(g), add = TRUE)
  writeLines(project_read_text(f), g)
  expect_true(is_project_file(g, "plain.json"))
  expect_true(project_read(g)$ok)
})

test_that("saved control values come back as plain values, and only the restorable ones", {
  fx <- project_fixture(); doc <- fx; doc$df <- NULL
  f <- tempfile(fileext = ".cmproj"); on.exit(unlink(f))
  project_write(doc, f)
  inp <- project_read(f)$inputs
  expect_identical(inp$measure, "Count")
  expect_identical(inp$show_sig, TRUE)
  expect_identical(inp$dist_conditions, character(0))              # nothing ticked stays nothing ticked
  expect_true(is.na(inp$dist_custom_y_min))                        # an emptied number box stays empty
  expect_equal(inp$traj_point_size, 2.5)
  expect_identical(inp$pub_panels, c("dist", "traj"))
  expect_identical(inp$dist_custom_title, "")
  # buttons, presets, table state and the separately restored write-up are not controls to restore
  expect_false(any(c("dist_size_preset", "stat_writeup", "data_table_state") %in% names(inp)))
  expect_false(project_input_restorable("run_stats", structure(3L, class = c("shinyActionButtonValue", "integer"))))
  for (id in c("file", "open_project", "dist_plot_dblclick", "data_table_rows_selected", "map_cond_col", "led_title",
               "cond_rename_2", "time_rename_1", "split_delim", "pca_size_preset", "measure_unit", "project_file_name"))
    expect_false(project_input_restorable(id, "x"), info = id)
  for (id in c("measure", "stat_group_cols", "color_1", "dist_custom_title", "pub_panels", "display_despace"))
    expect_true(project_input_restorable(id, "x"), info = id)
  expect_false(project_input_restorable("x", list(a = 1)))
  expect_false(project_input_restorable("x", data.frame(a = 1)))
  expect_true(project_input_restorable("x", NULL))
  expect_identical(project_input_value(NULL), list())
  expect_identical(project_input_value(c(a = "x")), "x")
  expect_identical(project_input_value(c("a", "b")), list("a", "b"))
})

test_that("a control already at its saved value is recognised, whatever form the value took", {
  expect_true(project_values_equal(0.6, 0.6000000000001))
  expect_true(project_values_equal(3L, 3))
  expect_true(project_values_equal("12", 12))
  expect_true(project_values_equal(NULL, character(0)))
  expect_true(project_values_equal(NA_real_, NA))
  expect_true(project_values_equal("", NA))
  expect_true(project_values_equal("#d55e00", "#D55E00"))
  expect_true(project_values_equal(c("a", "b"), c("a", "b")))
  expect_true(project_values_equal(TRUE, TRUE))
  expect_false(project_values_equal(TRUE, FALSE))
  expect_false(project_values_equal("Area", "area"))               # names are case-sensitive, colours are not
  expect_false(project_values_equal(c("a", "b"), "a"))
  expect_false(project_values_equal(NULL, "a"))
  expect_false(project_values_equal(5, NA))
  expect_false(project_values_equal(c("b", "a"), c("a", "b")))
})

test_that("a file that is not a usable project is refused with a reason, never an error", {
  write_tmp <- function(txt, ext = ".cmproj") { f <- tempfile(fileext = ext); writeLines(txt, f); f }
  fx <- project_fixture(); base <- fx; base$df <- NULL
  as_file <- function(doc) { f <- tempfile(fileext = ".cmproj"); project_write(doc, f); f }
  expect_match(project_read(write_tmp("not json at all"))$why, "not a CellMorphR project")
  expect_match(project_read(write_tmp("{\"a\": 1}"))$why, "not a CellMorphR project")
  expect_match(project_read(write_tmp("[1, 2, 3]"))$why, "not a CellMorphR project")
  expect_match(project_read(tempfile())$why, "could not be read")
  d <- base; d$data$frame <- NULL
  expect_match(project_read(as_file(d))$why, "holds no data")
  d <- base; d$data$frame <- project_frame_to_doc(fx$df[, c("Condition", "Area")])
  expect_match(project_read(as_file(d))$why, "lacks Time_min, Replicate")
  d <- base; d$data$frame <- project_frame_to_doc(fx$df[0, ])
  expect_match(project_read(as_file(d))$why, "empty")
  d <- base; d$data$measure_cols <- list("Note", "Missing")
  expect_match(project_read(as_file(d))$why, "no numeric measurement")
  d <- base; d$data$frame$columns[[1]]$values <- list("only one")
  expect_match(project_read(as_file(d))$why, "could not be read")
  # odd but harmless shapes are tolerated: no inputs, no units, no flags
  d <- base; d$inputs <- NULL; d$units <- NULL; d$ran <- NULL; d$writeup <- NULL; d$colour_map <- NULL
  pr <- project_read(as_file(d))
  expect_true(pr$ok)
  expect_length(pr$inputs, 0)
  expect_false(pr$ran$stats)
  expect_true(is.na(pr$writeup))
})

test_that("a seeded computation repeats and leaves the caller's random stream alone", {
  set.seed(1); a1 <- runif(1); x <- with_fixed_seed(42, runif(3)); a2 <- runif(1)
  set.seed(1); b1 <- runif(1); b2 <- runif(1)
  expect_identical(c(a1, a2), c(b1, b2))
  expect_identical(x, with_fixed_seed(42, runif(3)))
  m <- rbind(matrix(rnorm(60, 0), ncol = 2), matrix(rnorm(60, 4), ncol = 2), matrix(rnorm(60, 8), ncol = 2))
  expect_identical(find_optimal_k(m)$sil, find_optimal_k(m)$sil)
})

test_that("project file names are cleaned", {
  expect_identical(project_user_stem("  my run 3.cmproj "), "my run 3")
  expect_identical(project_user_stem("a/b\\c:d"), "a_b_c_d")
  expect_identical(project_user_stem(NULL), "")
  expect_identical(project_user_stem("...hidden"), "hidden")
})

# --- the app: save in one session, open in another ---------------------------
app_env <- new.env(parent = globalenv())
suppressWarnings(suppressMessages(
  sys.source(file.path(cellmorphr_root(), "CellMorphR_v3.R"), envir = app_env)))

test_that("a project saved in one session opens in another: data, labels, units, analyses and the edited write-up", {
  set.seed(11)
  dat <- make_cellmorph_data(ncell = 40, times = c(0, 30, 60), cond_effect = 2)
  dat$Perimeter <- dat$Area * 2 + stats::rnorm(nrow(dat), 0, 0.5)
  dat$Cell_ID <- NULL; dat$Cell <- NULL
  dat$Condition <- ifelse(dat$Condition == "Trt", "Trt_high", "Ctrl")
  f <- tempfile(fileext = ".cmproj"); on.exit(unlink(f))
  stat_inputs <- list(measure = "Area", stat_measure = "Perimeter", stat_summary = "mean_val",
    stat_group_cols = c("Condition", "Time_min"), stat_compare_mode = "within_time", stat_test = "welch",
    stat_p_adjust = "bonferroni", data_transform = "log", ref_condition = "Ctrl", stat_method = "anova",
    display_despace = TRUE, clust_method = "kmeans", clust_k_method = "manual", clust_k = 3, clust_on_pca = TRUE,
    clust_n_pcs = 2, pca_scale = TRUE, dist_custom_title = "My title", dist_custom_y_min = NA_real_)
  saved <- NULL
  shiny::testServer(app_env$server, {
    d <- dat; d$Replicate <- factor(d$Replicate, levels = c("R3", "R1", "R2"))
    raw_data(d); measure_cols(c("Area", "Perimeter")); data_source_name("plate_7.csv")
    do.call(session$setInputs, stat_inputs)
    measure_units[["Area"]] <- "µm²"
    time_label_map(c(`0` = "start", `30` = "30 min", `60` = "1 h"))
    session$setInputs(run_stats = 1)
    session$setInputs(run_clustering = 1)
    session$setInputs(stat_writeup = "Edited by hand: the treatment enlarged the cells.")
    doc <- project_doc()
    project_write(doc, f)
    saved <<- list(doc = doc, pairwise = stat_results()$pairwise, clusters = as.character(cluster_result()$df$Phenotype),
                   stem = project_file_stem())
  })
  expect_true(saved$doc$ran$stats); expect_true(saved$doc$ran$clustering)
  expect_false(saved$doc$ran$trend); expect_false(saved$doc$ran$multifeature)
  expect_true(saved$doc$writeup$edited)
  expect_match(saved$stem, "^plate_7_project_[0-9]{8}_[0-9]{6}$")
  expect_false("stat_writeup" %in% names(saved$doc$inputs))        # kept apart, as an edited write-up
  expect_identical(saved$doc$inputs$stat_measure, "Perimeter")
  expect_true("dist_custom_y_min" %in% names(saved$doc$inputs))    # an empty box is recorded, not skipped
  expect_true(is.na(saved$doc$inputs$dist_custom_y_min))

  opened <- NULL
  shiny::testServer(app_env$server, {
    # a different dataset is on screen first: opening replaces it
    other <- make_cellmorph_data(ncell = 5, times = 0)
    raw_data(other); measure_cols("Area"); measure_units[["Area"]] <- "px"; measure_units[["Old"]] <- "mm"
    session$setInputs(measure = "Area", stat_summary = "median_val", data_transform = "none")
    expect_true(open_project(f, "my_run.cmproj"))
    pr <- project_read(f)
    # the browser's part: each control takes the value it was sent
    do.call(session$setInputs, pr$inputs)
    session$elapse(300); session$elapse(300); session$elapse(300)
    opened <<- list(data = raw_data(), measures = measure_cols(), source = data_source_name(),
                    labels = time_label_map(), unit_area = measure_units[["Area"]], unit_old = measure_units[["Old"]],
                    pairwise = stat_results()$pairwise, clusters = as.character(cluster_result()$df$Phenotype),
                    mf = mf_results(), active = restore$active, waiting = length(restore$targets),
                    status = project_status(), writeup = pending_writeup(), colours = pending_colour_map())
  })
  expect_identical(opened$data$Area, dat$Area)                     # the very same numbers
  expect_identical(opened$data$Condition, dat$Condition)
  expect_identical(levels(opened$data$Replicate), c("R3", "R1", "R2"))
  expect_identical(opened$measures, c("Area", "Perimeter"))
  expect_identical(opened$source, "plate_7.csv")
  expect_identical(opened$labels, c(`0` = "start", `30` = "30 min", `60` = "1 h"))
  expect_identical(opened$unit_area, "µm²")
  expect_identical(opened$unit_old, "")                            # the earlier session's unit is gone
  expect_false(opened$active)
  # the analyses were run again from the restored state and give the same answers
  expect_equal(opened$pairwise, saved$pairwise)
  expect_identical(opened$clusters, saved$clusters)
  expect_null(opened$mf)                                           # one that was not run is not run
  expect_match(opened$status, "Project 'my_run.cmproj' opened")
  expect_match(opened$status, "run again: statistics, phenotype clustering")
  expect_null(opened$writeup)                                      # handed to the write-up box
  expect_identical(names(opened$colours), c("Ctrl", "Trt_high"))
})

test_that("an analysis that cannot be run again after opening is named, not passed over", {
  set.seed(4); d <- make_cellmorph_data(ncell = 6, times = c(0, 30)); d$Cell <- NULL; d$Cell_ID <- NULL
  d$Replicate <- factor(d$Replicate)
  f <- tempfile(fileext = ".cmproj"); on.exit(unlink(f))
  # the project says clustering was run, but one measurement leaves nothing to cluster on
  project_write(list(cm_project = 1L, data = list(source = "x.csv", frame = project_frame_to_doc(d), measure_cols = list("Area")),
                     inputs = list(measure = "Area"), ran = list(clustering = TRUE),
                     writeup = list(edited = TRUE, text = "left over")), f)
  st <- NULL
  shiny::testServer(app_env$server, {
    expect_true(open_project(f, "x.cmproj"))
    session$setInputs(measure = "Area")
    session$elapse(300); session$elapse(300); session$elapse(300)
    st <<- list(status = project_status(), writeup = pending_writeup(), clusters = cluster_result())
  })
  expect_null(st$clusters)
  expect_match(st$status, "could NOT be run again \\(run it from its tab\\): phenotype clustering")
  expect_false(grepl("run again: phenotype", st$status, fixed = TRUE))
  expect_null(st$writeup)                                          # no statistics, so no write-up kept waiting
})

test_that("a bad project changes nothing, and new data drops values still waiting from a project", {
  bad <- tempfile(fileext = ".cmproj"); writeLines("{\"cm_project\": 1}", bad); on.exit(unlink(bad))
  shiny::testServer(app_env$server, {
    d <- make_cellmorph_data(ncell = 5, times = c(0, 30))
    raw_data(d); measure_cols("Area")
    session$setInputs(measure = "Area")
    expect_false(open_project(bad, "bad.cmproj"))
    expect_identical(raw_data(), d)
    expect_false(restore$active)
    # values waiting for a control that never appeared are dropped when other data is loaded
    restore$targets <- list(color_9 = "#000000")
    d$Condition <- as.character(d$Condition)
    finalize_load(d, "Area")
    expect_length(restore$targets, 0)
  })
})

test_that("an older .rds session still opens, and a project chosen in a data picker opens as a project", {
  d <- make_cellmorph_data(ncell = 5, times = c(0, 30))
  rds <- tempfile(fileext = ".rds"); on.exit(unlink(rds))
  saveRDS(list(data = d, measure_cols = "Area", app_version = "3.9.0", saved_at = Sys.time(),
               settings = list(measure = "Area", data_source = "old_plate.csv", measure_units = list(Area = "px"))), rds)
  notrds <- tempfile(fileext = ".rds"); saveRDS(list(a = 1), notrds); on.exit(unlink(notrds), add = TRUE)
  proj <- tempfile(fileext = ".cmproj"); on.exit(unlink(proj), add = TRUE)
  d2 <- d; d2$Condition <- paste0(d2$Condition, "_x"); d2$Replicate <- factor(d2$Replicate)
  project_write(list(cm_project = 1L, data = list(source = "new.csv", frame = project_frame_to_doc(d2), measure_cols = list("Area"))), proj)
  shiny::testServer(app_env$server, {
    session$flushReact()                                           # the app has started, nothing loaded
    expect_false(open_saved_file(notrds, "other.rds"))
    expect_null(raw_data())
    expect_true(open_saved_file(rds, "old.rds"))
    expect_identical(as.character(raw_data()$Condition), as.character(d$Condition))
    expect_identical(data_source_name(), "old_plate.csv")
    session$flushReact()
    expect_identical(measure_units[["Area"]], "px")
    # the same file again, over the same columns, still applies its settings
    measure_units[["Area"]] <- "changed"
    expect_true(open_saved_file(rds, "old.rds")); session$flushReact()
    expect_identical(measure_units[["Area"]], "px")
    # a project in a data picker: opened as a project, alone
    expect_false(route_project(data.frame(name = "cells.csv", datapath = rds, stringsAsFactors = FALSE)))
    expect_true(route_project(data.frame(name = c("a.cmproj", "cells.csv"), datapath = c(proj, rds), stringsAsFactors = FALSE)))
    expect_identical(data_source_name(), "old_plate.csv")            # two files: refused, nothing changed
    expect_true(route_project(data.frame(name = "a.cmproj", datapath = proj, stringsAsFactors = FALSE)))
    expect_identical(data_source_name(), "new.csv")
    expect_identical(unique(raw_data()$Condition), c("Ctrl_x", "Trt_x"))
  })
})
