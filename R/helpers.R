library(data.table)
library(stringr)

safe_numeric <- function(x) {
  out <- suppressWarnings(as.numeric(x))
  out
}

parse_mgf_file <- function(path, max_entries = Inf) {
  lines <- readLines(path, warn = FALSE)
  begin_idx <- which(trimws(lines) == "BEGIN IONS")
  end_idx <- which(trimws(lines) == "END IONS")

  if (length(begin_idx) == 0 || length(begin_idx) != length(end_idx)) {
    stop("Invalid MGF file: BEGIN IONS / END IONS blocks are not balanced.")
  }

  n_use <- min(length(begin_idx), max_entries)
  entries <- vector("list", n_use)

  for (i in seq_len(n_use)) {
    block <- lines[begin_idx[i]:end_idx[i]]
    body <- block[-c(1, length(block))]
    header_lines <- body[grepl("=", body, fixed = TRUE)]
    spectrum_lines <- body[!grepl("=", body, fixed = TRUE) & nzchar(trimws(body))]

    header_mat <- if (length(header_lines) > 0) str_split_fixed(header_lines, "=", 2) else matrix(nrow = 0, ncol = 2)
    colnames(header_mat) <- c("key", "value")
    header_dt <- as.data.table(header_mat)

    get_header <- function(key) {
      val <- header_dt[key == !!key, value]
      if (length(val) == 0) NA_character_ else val[1]
    }

    pep <- get_header("PEPMASS")
    pep_split <- strsplit(ifelse(is.na(pep), "", pep), "\\s+")[[1]]
    pep_mz <- if (length(pep_split) >= 1) safe_numeric(pep_split[1]) else NA_real_
    pep_int <- if (length(pep_split) >= 2) safe_numeric(pep_split[2]) else NA_real_
    charge_raw <- get_header("CHARGE")
    charge <- safe_numeric(gsub("\\D", "", charge_raw %||% NA_character_))
    title <- get_header("TITLE")
    rt <- safe_numeric(get_header("RTINSECONDS"))

    spec_dt <- if (length(spectrum_lines) > 0) {
      split <- str_split_fixed(trimws(spectrum_lines), "[ \\t]+", 2)
      data.table(mz = safe_numeric(split[, 1]), intensity = safe_numeric(split[, 2]))
    } else {
      data.table(mz = numeric(), intensity = numeric())
    }

    if (nrow(spec_dt) > 0) {
      spec_dt <- spec_dt[!is.na(mz) & !is.na(intensity)]
      spec_dt[, rel_intensity := intensity / max(intensity)]
      spec_dt[, intensity_rank := frank(-intensity, ties.method = "average")]
    } else {
      spec_dt[, `:=`(rel_intensity = numeric(), intensity_rank = numeric())]
    }

    entries[[i]] <- list(
      index = i,
      title = title,
      rt_seconds = rt,
      pepmass = pep_mz,
      precursor_intensity = pep_int,
      charge = charge,
      n_fragments = nrow(spec_dt),
      header = header_dt,
      spectrum = spec_dt
    )
  }

  entries
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

entries_to_summary <- function(entries) {
  rbindlist(lapply(entries, function(e) {
    data.table(
      entry_index = e$index,
      title = e$title,
      rt_seconds = e$rt_seconds,
      precursor_mz = e$pepmass,
      precursor_intensity = e$precursor_intensity,
      charge = e$charge,
      n_fragments = e$n_fragments,
      basepeak_intensity = if (nrow(e$spectrum) > 0) max(e$spectrum$intensity, na.rm = TRUE) else NA_real_,
      tic = if (nrow(e$spectrum) > 0) sum(e$spectrum$intensity, na.rm = TRUE) else 0
    )
  }), fill = TRUE)
}

collect_fragments_long <- function(entries) {
  rbindlist(lapply(entries, function(e) {
    if (nrow(e$spectrum) == 0) return(NULL)
    copy(e$spectrum)[, `:=`(
      entry_index = e$index,
      title = e$title,
      rt_seconds = e$rt_seconds,
      precursor_mz = e$pepmass,
      charge = e$charge
    )]
  }), fill = TRUE)
}

within_any_window <- function(x, values, tol, tol_units = "Da") {
  if (length(values) == 0 || all(is.na(values)) || is.na(x)) return(FALSE)
  any(vapply(values, function(v) {
    if (length(v) == 1) {
      delta <- if (identical(tol_units, "ppm")) v * tol / 1e6 else tol
      x >= (v - delta) && x <= (v + delta)
    } else {
      x >= v[1] && x <= v[2]
    }
  }, logical(1)))
}

count_diagnostic_hits <- function(entries, targets, tol = 0.5, tol_units = "Da") {
  rbindlist(lapply(entries, function(e) {
    spec <- e$spectrum
    n_hits <- if (nrow(spec) == 0 || length(targets) == 0) 0 else sum(vapply(spec$mz, within_any_window, logical(1), values = targets, tol = tol, tol_units = tol_units))
    data.table(entry_index = e$index, title = e$title, diagnostic_hits = n_hits)
  }))
}

build_actions_from_inputs <- function(input) {
  actions <- list()

  add_named <- function(name, value) {
    actions[[length(actions) + 1]] <<- value
    names(actions)[length(actions)] <<- name
  }

  if (isTRUE(input$enable_filter_rt)) {
    add_named("filter.ret.time", list(
      time = list(c(input$rt_min, input$rt_max)),
      tol = 0
    ))
  }

  if (isTRUE(input$enable_filter_prec_mz)) {
    add_named("filter.prec.mz", list(
      mz = list(input$prec_mz_target),
      tol = input$prec_mz_tol,
      tol.units = input$prec_mz_tol_units
    ))
  }

  if (isTRUE(input$enable_filter_charge) && length(input$charge_values) > 0) {
    add_named("filter.prec.charge", list(value = as.numeric(input$charge_values)))
  }

  if (isTRUE(input$enable_filter_frag_n)) {
    add_named("filter.fragm.n", list(n = c(input$frag_n_min, input$frag_n_max)))
  }

  if (isTRUE(input$enable_prune_frag_mz) && nzchar(trimws(input$prune_frag_mz_values))) {
    mz_vals <- as.numeric(strsplit(gsub("\\s+", "", input$prune_frag_mz_values), ",")[[1]])
    mz_vals <- mz_vals[!is.na(mz_vals)]
    if (length(mz_vals) > 0) {
      add_named("prune.fragm.mz", list(
        mz = as.list(mz_vals),
        tol = input$prune_frag_mz_tol,
        tol.units = input$prune_frag_mz_tol_units
      ))
    }
  }

  if (isTRUE(input$enable_prune_frag_int)) {
    add_named("prune.fragm.int", list(
      mode = input$prune_frag_int_mode,
      value = c(input$prune_frag_int_min, input$prune_frag_int_max)
    ))
  }

  if (isTRUE(input$enable_prune_diagn_mz) && nzchar(trimws(input$diagn_mz_values))) {
    mz_vals <- as.numeric(strsplit(gsub("\\s+", "", input$diagn_mz_values), ",")[[1]])
    mz_vals <- mz_vals[!is.na(mz_vals)]
    if (length(mz_vals) > 0) {
      add_named("prune.diagn.mz", list(
        mz = as.list(mz_vals),
        tol = input$diagn_mz_tol,
        tol.units = input$diagn_mz_tol_units
      ))
    }
  }

  if (isTRUE(input$enable_filter_diagn_n)) {
    add_named("filter.diagn.n", list(n = c(input$diagn_n_min, input$diagn_n_max)))
  }

  if (isTRUE(input$enable_filter_entry_custom) && nzchar(trimws(input$filter_entry_custom_code))) {
    add_named("filter.entry.custom", list(code = input$filter_entry_custom_code))
  }

  if (isTRUE(input$enable_prune_frag_custom) && nzchar(trimws(input$prune_frag_custom_code))) {
    add_named("prune.fragm.custom", list(code = input$prune_frag_custom_code))
  }

  if (isTRUE(input$enable_prune_diagn_custom) && nzchar(trimws(input$prune_diagn_custom_code))) {
    add_named("prune.diagn.custom", list(code = input$prune_diagn_custom_code))
  }

  stat_blocks <- list(
    list(enabled = input$stat1_enable, id = input$stat1_id, code = input$stat1_code),
    list(enabled = input$stat2_enable, id = input$stat2_id, code = input$stat2_code),
    list(enabled = input$stat3_enable, id = input$stat3_id, code = input$stat3_code)
  )

  for (sb in stat_blocks) {
    if (isTRUE(sb$enabled) && nzchar(trimws(sb$id)) && nzchar(trimws(sb$code))) {
      add_named("stats", list(id = sb$id, code = sb$code))
    }
  }

  actions
}

format_actions_for_display <- function(actions) {
  if (length(actions) == 0) return(data.table(step = integer(), action = character(), details = character()))
  rbindlist(lapply(seq_along(actions), function(i) {
    nm <- names(actions)[i]
    details <- paste(capture.output(str(actions[[i]], give.attr = FALSE)), collapse = " ")
    data.table(step = i, action = nm, details = details)
  }))
}
