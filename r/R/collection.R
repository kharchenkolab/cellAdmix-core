#' Construct a Multi-Sample cellAdmix Collection
#'
#' Groups per-sample datasets that share one cell-type annotation scheme so
#' that factorization, scoring, and correction treat every sample by the same
#' procedure: one shared factor space (a consensus of the per-sample
#' factorizations), one set of removal rules derived from the evidence pooled
#' across samples, and sample-specific molecule labels and removal amounts.
#'
#' @param datasets Named list of [CellAdmixDataset] objects, one per sample,
#'   each with an active annotation. The names are the sample names.
#' @param sample_allocation How quantities with a per-dataset budget (profile
#'   averaging weights, scoring candidate caps) are split across samples:
#'   `"proportional"` to each sample's molecule count, or `"equal"`.
#'
#' @return A `CellAdmixCollection` object.
#' @export
cellAdmixCollection <- function(datasets, sample_allocation = c("proportional", "equal")) {
  CellAdmixCollection$new(datasets, sample_allocation = match.arg(sample_allocation))
}

#' Multi-Sample Collection of cellAdmix Datasets
#'
#' R6 object holding the per-sample datasets of a multi-sample analysis and
#' the fits made on them. Construct with [cellAdmixCollection()]. The
#' workflow is `fit()` (per-sample factorizations, cached like any fit),
#' `fit_consensus()` (cluster the pooled restart factors of all samples into
#' shared profiles and project every sample onto them), then
#' scoring, rules, and correction on the returned [CellAdmixConsensusFit].
#' @export
CellAdmixCollection <- R6::R6Class(
  "CellAdmixCollection",
  public = list(
    datasets = NULL,
    sample_allocation = NULL,
    fits = NULL,

    initialize = function(datasets, sample_allocation = "proportional") {
      if (!is.list(datasets) || !length(datasets)) {
        stop("datasets must be a non-empty named list of CellAdmixDataset objects")
      }
      if (is.null(names(datasets)) || any(!nzchar(names(datasets))) ||
          anyDuplicated(names(datasets))) {
        stop("datasets must carry unique, non-empty sample names")
      }
      for (name in names(datasets)) {
        if (!inherits(datasets[[name]], "CellAdmixDataset")) {
          stop("datasets[['", name, "']] is not a CellAdmixDataset")
        }
        if (is.null(datasets[[name]]$active_annotation)) {
          stop("dataset '", name, "' has no active annotation")
        }
      }
      self$datasets <- datasets
      self$sample_allocation <- match.arg(sample_allocation, c("proportional", "equal"))
      self$fits <- list()
    },

    print = function(...) {
      cat("cellAdmix collection\n")
      cat("  samples:", paste(names(self$datasets), collapse = ", "), "\n")
      cat("  allocation:", self$sample_allocation, "\n")
      cat("  per-sample fits:", if (length(self$fits)) paste(names(self$fits), collapse = ", ") else "none", "\n")
      invisible(self)
    },

    samples = function() {
      out <- do.call(rbind, lapply(names(self$datasets), function(name) {
        ds <- self$datasets[[name]]
        ann <- ds$annotation(as_vector = TRUE)
        data.frame(sample = name, annotated_cells = length(ann),
          cell_types = length(unique(ann)), output_dir = ds$output_dir,
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out
    },

    fit = function(...) {
      # One ordinary fit per sample; cached runs are reused like any fit.
      for (name in names(self$datasets)) {
        self$fits[[name]] <- self$datasets[[name]]$fit(...)
      }
      invisible(self)
    },

    audit_admixture = function(...) {
      # One admixture audit per sample, of each sample's fit after fit()
      # and otherwise of the dataset itself (the chain without a
      # factorization), gathered in a CellAdmixCollectionAudit whose
      # fit_generative() fits the generative model on every sample alike.
      audits <- lapply(names(self$datasets), function(name) {
        if (!is.null(self$fits[[name]])) self$fits[[name]]$audit_admixture(...)
        else self$datasets[[name]]$audit_admixture(...)
      })
      names(audits) <- names(self$datasets)
      CellAdmixCollectionAudit$new(self, audits)
    },

    fit_consensus = function(..., match_min = 0.3, min_restarts = 2L, min_stability = 0,
                             name = "consensus", num_threads = NULL) {
      state <- private$prepare_profiles(...)
      min_restarts <- max(1L, as.integer(min_restarts))
      min_stability <- min(1, max(0, as.numeric(min_stability)))
      # Every restart of every sample enters the pool; each sample's primary
      # restart is marked so the matching table can describe the sample's own
      # factors.
      pools <- lapply(state$samples, function(sample) {
        pool <- .celladmix_fit_member_profiles(state$fits[[sample]])
        lapply(pool, function(h) h[, state$genes, drop = FALSE])
      })
      names(pools) <- state$samples
      selected <- vapply(state$fits, function(fit) {
        as.integer(fit$run$nmf_diagnostics$selected_run)
      }, integer(1))
      consensus <- .celladmix_consensus_profiles(pools, state$weights, selected,
        match_min = match_min, min_restarts = min_restarts, min_stability = min_stability)
      if (!nrow(consensus$profiles)) {
        stop("no factor recurs across restarts at match_min = ", match_min,
          "; lower match_min, min_restarts, or min_stability")
      }
      # The matching table describes each sample's primary factors: the
      # consensus factor whose cluster they joined, their ownership correlation
      # with that consensus profile, their within-cluster agreement, and their
      # restart stability within the sample.
      matching <- do.call(rbind, lapply(state$samples, function(sample) {
        comp <- consensus$components[consensus$components$sample == sample &
          consensus$components$selected, , drop = FALSE]
        comp <- comp[order(comp$factor), , drop = FALSE]
        corr <- .celladmix_profile_correlation(pools[[sample]][[selected[[sample]]]], consensus$profiles)
        correlation <- vapply(seq_len(nrow(comp)), function(i) {
          k <- comp$consensus_factor[[i]]
          if (is.na(k)) NA_real_ else corr[comp$factor[[i]], k]
        }, numeric(1))
        data.frame(sample = sample, sample_factor = comp$factor,
          consensus_factor = comp$consensus_factor, correlation = correlation,
          matched = !is.na(comp$consensus_factor), agreement = comp$agreement,
          stringsAsFactors = FALSE)
      }))
      rownames(matching) <- NULL
      matching$own_stability <- .celladmix_own_factor_stability(
        state$fits, matching$sample, matching$sample_factor)
      # One member pool shared by every sample: the restart profiles of all
      # samples aligned to the consensus factor order and interleaved, so an
      # ensemble of any size draws from each sample alike and every member
      # votes with the same decisions in every sample. The consensus itself
      # leads the pool as member 0.
      aligned <- lapply(pools, function(pool) {
        .celladmix_align_members(pool, consensus$profiles, match_min = match_min)
      })
      shared <- .celladmix_interleave(aligned)
      members <- stats::setNames(rep(list(shared), length(state$samples)), state$samples)
      run_id <- paste0(.celladmix_clean_name(name, "run"), "_",
        .celladmix_profiles_hash(consensus$profiles, shared))
      CellAdmixConsensusFit$new(
        collection = self,
        fits = private$project(consensus$profiles, members, run_id, num_threads),
        own_fits = state$fits,
        profiles = consensus$profiles,
        matching = matching,
        factors = consensus$factors,
        components = consensus$components,
        unreproduced = consensus$unreproduced,
        loss = private$loss_table(state, consensus$profiles),
        params = list(match_min = match_min, min_restarts = min_restarts,
          min_stability = min_stability,
          weights = state$weights, restarts_total = consensus$restarts_total,
          name = name, run_id = run_id, source = "consensus")
      )
    },

    fit_profiles = function(profiles, members = NULL, name = "profiles",
                            match_min = 0.3, num_threads = NULL, ...) {
      # Project every sample onto given profiles (factor x gene matrix with
      # gene column names): profiles of a joint factorization, or one sample's
      # own, so that alternatives to the consensus run through the same
      # scoring, rules, and diagnostics. `members`, when given, is a list of
      # matrices shaped like `profiles` that becomes every sample's member
      # pool after alignment to the profiles' factor order.
      state <- private$prepare_profiles(...)
      profiles <- as.matrix(profiles)
      if (is.null(colnames(profiles))) {
        stop("profiles must carry gene names as column names")
      }
      genes <- .celladmix_common_genes(c(list(profiles), unname(state$profiles)))
      profiles <- profiles[, genes, drop = FALSE]
      dimnames(profiles) <- list(paste0("F", seq_len(nrow(profiles))), genes)
      profiles_norm <- .celladmix_normalize_profiles(profiles)
      matching <- do.call(rbind, lapply(state$samples, function(sample) {
        own <- .celladmix_normalize_profiles(state$profiles[[sample]])
        match <- .celladmix_match_factors(own, profiles_norm)
        matched <- !is.na(match$match) & is.finite(match$correlation) &
          match$correlation >= match_min
        data.frame(sample = sample, sample_factor = seq_len(nrow(own)),
          consensus_factor = ifelse(matched, match$match, NA_integer_),
          correlation = match$correlation, matched = matched, stringsAsFactors = FALSE)
      }))
      rownames(matching) <- NULL
      matching$own_stability <- .celladmix_own_factor_stability(
        state$fits, matching$sample, matching$sample_factor)
      aligned <- if (length(members)) {
        .celladmix_align_members(lapply(members, function(h) {
          h <- as.matrix(h)
          if (is.null(colnames(h))) stop("members must carry gene names as column names")
          h
        }), profiles, match_min = match_min)
      } else {
        list()
      }
      member_pools <- stats::setNames(rep(list(aligned), length(state$samples)), state$samples)
      run_id <- paste0(.celladmix_clean_name(name, "run"), "_", .celladmix_profiles_hash(profiles, aligned))
      # With given profiles the per-factor table counts the samples whose
      # primary factors matched each profile.
      matched <- matching[matching$matched, , drop = FALSE]
      samples_per_factor <- tabulate(matched$consensus_factor, nbins = nrow(profiles))
      factors <- data.frame(consensus_factor = seq_len(nrow(profiles)), cluster = NA_integer_,
        samples = samples_per_factor, recurrence = samples_per_factor / length(state$samples),
        restarts = NA_integer_, components = NA_integer_, stability = NA_real_,
        agreement = NA_real_, stringsAsFactors = FALSE)
      components <- data.frame(sample = matching$sample, restart = NA_integer_,
        factor = matching$sample_factor, group = NA_integer_, selected = TRUE,
        cluster = NA_integer_, agreement = NA_real_, consensus_factor = matching$consensus_factor,
        stringsAsFactors = FALSE)
      CellAdmixConsensusFit$new(
        collection = self,
        fits = private$project(profiles, member_pools, run_id, num_threads),
        own_fits = state$fits,
        profiles = profiles,
        matching = matching,
        factors = factors,
        components = components,
        unreproduced = components[0, , drop = FALSE],
        loss = private$loss_table(state, profiles),
        params = list(match_min = match_min, name = name, run_id = run_id, source = "profiles")
      )
    }
  ),
  private = list(
    # Per-sample fits with their raw-space profiles over the common gene panel
    # and the averaging weights.
    prepare_profiles = function(...) {
      if (!length(self$fits)) {
        self$fit(...)
      }
      fits <- self$fits
      samples <- names(fits)
      if (length(samples) < 2L) {
        stop("a collection fit needs at least two samples")
      }
      molecules <- vapply(fits, function(fit) as.numeric(fit$run$n_transcripts), numeric(1))
      weights <- if (identical(self$sample_allocation, "equal")) {
        stats::setNames(rep(1, length(samples)), samples)
      } else {
        molecules / sum(molecules)
      }
      profiles <- lapply(fits, .celladmix_fit_profiles_raw)
      genes <- .celladmix_common_genes(profiles)
      profiles <- lapply(profiles, function(h) h[, genes, drop = FALSE])
      list(fits = fits, samples = samples, molecules = molecules, weights = weights,
        profiles = profiles, genes = genes)
    },

    # How well shared profiles represent each sample's own training rows.
    loss_table = function(state, shared) {
      out <- do.call(rbind, lapply(state$samples, function(sample) {
        run <- state$fits[[sample]]$run
        own <- .celladmix_training_loss(run$path, state$profiles[[sample]])
        under_shared <- .celladmix_training_loss(run$path, shared)
        objectives <- run$nmf_candidate_final_objectives
        spread <- if (length(objectives) > 1L && min(objectives) > 0) {
          (max(objectives) - min(objectives)) / min(objectives)
        } else {
          NA_real_
        }
        data.frame(sample = sample, own_loss = own, consensus_loss = under_shared,
          loss_gap = under_shared / own - 1, restart_spread = spread,
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out
    },

    # Fixed-profile projection of every sample under one run id.
    project = function(shared, member_pools, run_id, num_threads) {
      projected <- lapply(names(self$fits), function(sample) {
        own <- self$fits[[sample]]
        ds <- self$datasets[[sample]]
        variant <- own$run$pipeline_options$nmf_variant %||% "ls_nmf"
        pool <- member_pools[[sample]]
        ds$fit(
          nmf_fixed_h = shared,
          nmf_fixed_h_members = if (length(pool)) pool else NULL,
          run_id = run_id,
          nmf_variant = variant,
          nmf_n_runs = 1L,
          num_threads = num_threads %||% ds$num_threads
        )
      })
      names(projected) <- names(self$fits)
      projected
    }
  )
)

#' Consensus Factorization Across Samples
#'
#' Result of [CellAdmixCollection]`$fit_consensus()`: the shared gene
#' profiles, the pooled clustering that produced them, one fixed-profile fit
#' per sample (whose molecule labels and ensemble members share the consensus
#' factor index), and diagnostics of how well the consensus represents each
#' sample. Scoring methods return a [CellAdmixCollectionScore] whose rules
#' pool the evidence of all samples.
#' @export
CellAdmixConsensusFit <- R6::R6Class(
  "CellAdmixConsensusFit",
  public = list(
    collection = NULL,
    fits = NULL,
    own_fits = NULL,
    profiles = NULL,
    matching = NULL,
    factors = NULL,
    components = NULL,
    unreproduced = NULL,
    loss = NULL,
    params = NULL,

    initialize = function(collection, fits, own_fits, profiles, matching, factors,
                          components, unreproduced, loss, params = list()) {
      self$collection <- collection
      self$fits <- fits
      self$own_fits <- own_fits
      self$profiles <- profiles
      self$matching <- matching
      self$factors <- factors
      self$components <- components
      self$unreproduced <- unreproduced
      self$loss <- loss
      self$params <- params
    },

    print = function(...) {
      cat("cellAdmix consensus fit\n")
      cat("  samples:", paste(names(self$fits), collapse = ", "), "\n")
      single <- sum(self$factors$samples == 1L, na.rm = TRUE)
      cat("  factors:", nrow(self$profiles),
        if (single) paste0("(", single, " from one sample only)") else "", "\n")
      if (identical(self$params$source, "consensus")) {
        cat("  recurrence across samples per factor: median",
          round(stats::median(self$factors$recurrence), 2),
          "; unreproduced components:", nrow(self$unreproduced), "\n")
      }
      if (nrow(self$matching)) {
        cat("  primary factors in the shared space:",
          sum(self$matching$matched), "of", nrow(self$matching),
          "; ownership correlation median",
          round(stats::median(self$matching$correlation, na.rm = TRUE), 3), "\n")
      }
      invisible(self)
    },

    samples = function() names(self$fits),
    loadings = function() self$profiles,

    factor_stability = function() {
      # Per consensus factor and sample: the number of that sample's restarts
      # with a component in the factor's cluster, and that number as a share
      # of the sample's restarts (the program's stability within the sample).
      # Zero rows mark samples that do not carry the factor at all.
      comp <- self$components[!is.na(self$components$consensus_factor), , drop = FALSE]
      totals <- self$params$restarts_total
      grid <- expand.grid(consensus_factor = seq_len(nrow(self$profiles)),
        sample = names(self$fits), stringsAsFactors = FALSE)
      grid$restarts <- vapply(seq_len(nrow(grid)), function(i) {
        rows <- comp$consensus_factor == grid$consensus_factor[[i]] & comp$sample == grid$sample[[i]]
        length(unique(comp$restart[rows]))
      }, integer(1))
      grid$restarts_total <- if (is.null(totals)) NA_integer_ else as.integer(totals[grid$sample])
      grid$stability <- grid$restarts / grid$restarts_total
      grid[order(grid$consensus_factor, grid$sample), , drop = FALSE]
    },

    stability = function() {
      # Within-sample restart stability of each own fit next to the agreement
      # of that sample's aligned restarts with the consensus profiles.
      out <- do.call(rbind, lapply(names(self$fits), function(sample) {
        own <- self$own_fits[[sample]]$run
        shared <- self$fits[[sample]]$run
        data.frame(
          sample = sample,
          within_sample_stability = own$nmf_candidate_best_match_correlation_mean %||% NA_real_,
          consensus_agreement = shared$nmf_candidate_best_match_correlation_mean %||% NA_real_,
          members = shared$fixed_profile_members %||% 0L,
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out
    },

    sample_usage = function() {
      # Share of each cell type's molecules labeled with each factor, per
      # sample, from the fixed-profile fits' cell factor fractions.
      out <- do.call(rbind, lapply(names(self$fits), function(sample) {
        fit <- self$fits[[sample]]
        cells <- fit$cell_factors()
        annotation <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
        cells$cell_type <- as.character(annotation[as.character(cells$cell_id)])
        cells <- cells[!is.na(cells$cell_type), , drop = FALSE]
        fraction_cols <- grep("^factor_[0-9]+_fraction$", names(cells), value = TRUE)
        fraction_cols <- fraction_cols[order(as.integer(sub("^factor_([0-9]+)_fraction$", "\\1", fraction_cols)))]
        molecules <- as.matrix(cells[, fraction_cols, drop = FALSE]) * cells$transcript_count
        by_type <- rowsum(molecules, cells$cell_type)
        share <- by_type / pmax(rowSums(by_type), 1)
        data.frame(
          sample = sample,
          cell_type = rep(rownames(by_type), ncol(by_type)),
          factor = rep(seq_len(ncol(by_type)), each = nrow(by_type)),
          molecules = as.vector(by_type),
          share = as.vector(share),
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out
    },

    usage_divergence = function(by_sample = FALSE) {
      # Per cell type: half the L1 distance between a sample's factor usage
      # and the pooled usage, maximized over samples (or, with `by_sample`,
      # one row per cell type and sample). Zero when every sample labels the
      # type's molecules alike.
      usage <- self$sample_usage()
      pooled <- stats::aggregate(molecules ~ cell_type + factor, usage, sum)
      totals <- stats::aggregate(molecules ~ cell_type, pooled, sum)
      pooled$share <- pooled$molecules / totals$molecules[match(pooled$cell_type, totals$cell_type)]
      key <- function(df) paste(df$cell_type, df$factor, sep = "\r")
      usage$pooled_share <- pooled$share[match(key(usage), key(pooled))]
      usage$deviation <- abs(usage$share - usage$pooled_share)
      per_sample <- stats::aggregate(deviation ~ cell_type + sample, usage, function(x) sum(x) / 2)
      names(per_sample)[names(per_sample) == "deviation"] <- "divergence"
      per_sample$molecules <- totals$molecules[match(per_sample$cell_type, totals$cell_type)]
      if (isTRUE(by_sample)) {
        out <- per_sample[order(per_sample$sample, -per_sample$divergence), , drop = FALSE]
        rownames(out) <- NULL
        return(out)
      }
      out <- stats::aggregate(divergence ~ cell_type, per_sample, max)
      out$molecules <- totals$molecules[match(out$cell_type, totals$cell_type)]
      out[order(-out$divergence), , drop = FALSE]
    },

    diagnostics = function() {
      # One row per sample: how well the shared factor space represents it
      # (the training loss under the shared profiles relative to its own fit,
      # with the sample's restart spread as the yardstick), how many of its
      # primary factors entered the shared space, its restart stability next
      # to its agreement with the consensus, and the largest factor-usage
      # divergence of any of its cell types. Flags are reports:
      # `representation_flag` when the loss gap exceeds the restart spread,
      # `shared_factors_flag` when fewer than half of the sample's primary
      # factors are in the shared space.
      first <- function(x) if (length(x)) x[[1]] else NA
      loss <- self$loss
      stability <- self$stability()
      deviation <- self$usage_divergence(by_sample = TRUE)
      out <- do.call(rbind, lapply(names(self$fits), function(sample) {
        m <- self$matching[self$matching$sample == sample, , drop = FALSE]
        l <- loss[loss$sample == sample, , drop = FALSE]
        st <- stability[stability$sample == sample, , drop = FALSE]
        d <- deviation[deviation$sample == sample, , drop = FALSE]
        worst <- if (nrow(d)) d[which.max(d$divergence), , drop = FALSE] else NULL
        gap <- as.numeric(first(l$loss_gap))
        spread <- as.numeric(first(l$restart_spread))
        shared <- sum(m$matched)
        data.frame(
          sample = sample,
          loss_gap = gap,
          restart_spread = spread,
          representation_flag = isTRUE(gap > spread),
          primary_factors = nrow(m),
          primary_factors_shared = shared,
          shared_fraction = if (nrow(m)) shared / nrow(m) else NA_real_,
          shared_factors_flag = nrow(m) > 0 && shared / nrow(m) < 0.5,
          within_sample_stability = as.numeric(first(st$within_sample_stability)),
          consensus_agreement = as.numeric(first(st$consensus_agreement)),
          max_usage_divergence = if (is.null(worst)) NA_real_ else worst$divergence,
          divergent_cell_type = if (is.null(worst)) NA_character_ else worst$cell_type,
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out
    },

    cells = function() {
      out <- do.call(rbind, lapply(names(self$fits), function(sample) {
        cells <- self$fits[[sample]]$cell_factors()
        cells$sample <- sample
        cells$orig_cell_id <- as.character(cells$cell_id)
        cells$cell_id <- paste0(sample, "_", cells$orig_cell_id)
        cells
      }))
      rownames(out) <- NULL
      out
    },

    counts = function(sample = NULL, ...) {
      if (!is.null(sample)) {
        return(self$fits[[sample]]$counts(...))
      }
      .celladmix_bind_sample_counts(lapply(self$fits, function(fit) fit$counts(...)))
    },

    audit_admixture = function(...) {
      audits <- lapply(self$fits, function(fit) fit$audit_admixture(...))
      CellAdmixCollectionAudit$new(self, audits)
    },

    score = function(method = c("bridge", "membrane"), name = NULL, ...) {
      method <- match.arg(method)
      private$score_samples(method, name = name %||% method, ...)
    },
    score_bridge = function(name = "bridge", ...) private$score_samples("bridge", name = name, ...),
    score_membrane = function(name = "membrane", ...) private$score_samples("membrane", name = name, ...),

    correct = function(score, rules = NULL, ...) {
      if (!inherits(score, "CellAdmixCollectionScore")) {
        stop("score must be a CellAdmixCollectionScore")
      }
      score$correct(rules = rules, ...)
    }
  ),
  private = list(
    score_samples = function(method, name, ...) {
      dots <- list(...)
      shares <- private$allocation_shares()
      defaults <- if (identical(method, "bridge")) {
        c(candidate_pairs_per_type_pair = 1000L, max_cells_per_type_pair = 400L)
      } else {
        c(candidate_pairs_per_type_pair = 400L, max_cells_per_type_pair = 400L)
      }
      scores <- lapply(names(self$fits), function(sample) {
        args <- dots
        # The candidate budget of k single-sample analyses is split across the
        # samples by the collection's allocation rule.
        for (cap in names(defaults)) {
          base <- dots[[cap]] %||% defaults[[cap]]
          args[[cap]] <- max(1L, as.integer(round(base * shares[[sample]])))
        }
        fn <- if (identical(method, "membrane")) self$fits[[sample]]$score_membrane else self$fits[[sample]]$score_bridge
        do.call(fn, c(list(name = name), args))
      })
      names(scores) <- names(self$fits)
      CellAdmixCollectionScore$new(self, method, name, scores, params = dots)
    },

    allocation_shares = function() {
      samples <- names(self$fits)
      if (identical(self$collection$sample_allocation, "equal")) {
        return(stats::setNames(rep(1, length(samples)), samples))
      }
      molecules <- vapply(self$fits, function(fit) as.numeric(fit$run$n_transcripts), numeric(1))
      stats::setNames(length(samples) * molecules / sum(molecules), samples)
    }
  )
)

#' Pooled Admixture Score Across Samples
#'
#' Per-sample scores of a consensus fit together with the pooled summary:
#' per target/source/factor, pair counts are summed, mean scores are
#' pair-weighted, and the one-sided p-values are combined by Stouffer's
#' method with weights proportional to the square root of each sample's pair
#' count. Rules derived from the pooled summary carry the fraction of samples
#' whose own evidence supports them (`sample_support`), as a report, never a
#' gate.
#'
#' `rules()` vets the pooled rules with the native-factor check on the
#' statistics of all samples stacked and, with `position_check = TRUE`, with
#' the position check on the molecules of all samples together: per target
#' type and factor the molecule counts of the samples are summed, the shares
#' over the nucleus are taken over the summed molecules of the samples that
#' carry nucleus-overlap flags, and the relative distance from the cell
#' centroid is averaged over the factor's molecules of all samples
#' (`position_stats(member = -1L)` returns that table for the runs' own
#' labels or one member of the shared pool). The thresholds
#' (`position_max_nuclear_ratio`, `position_min_relative_distance`,
#' `position_min_molecules`) are those of a single sample's check, so one
#' decision holds in every sample. `correct()` takes the same arguments and
#' then applies the pooled position check to the rules it derives and to
#' every member's rule set, each on that member's own labels.
#'
#' `correct()` applies the rules with a molecule-vote ensemble shared across
#' samples: every ensemble member is scored in every sample, its evidence is
#' pooled like the primary evidence, and one member rule set votes in every
#' sample. By default every rule is applied in every sample
#' (`apply_rules = "everywhere"`); with `apply_rules = "where_present"` a
#' rule is applied in a sample only when at least one of that sample's own
#' NMF restarts carries the rule's program, so a sample is not cleaned of a
#' program its own data never finds (the molecules labeled with it there are
#' nearest-factor artifacts). The returned rules list the samples whose
#' restarts do not carry each rule's program in `samples_without_program`.
#' The per-sample steps of the correction (labeling each sample's
#' molecules with every member, scoring every member in every sample, and
#' the vote in each sample) are independent jobs that run concurrently in
#' forked worker processes, as many at a time as fit a thread budget given
#' the threads each job uses: `num_threads` sets the budget (default: the
#' `CELLADMIX_NUM_THREADS` environment variable, or else the number of
#' available cores). `plot_heatmap()` draws the pooled evidence like a single
#' sample's scoring matrix: rows are cell types, columns the shared factors,
#' with the removal calls and the vetoes of the native-factor check marked.
#' @export
CellAdmixCollectionScore <- R6::R6Class(
  "CellAdmixCollectionScore",
  public = list(
    consensus = NULL,
    method = NULL,
    name = NULL,
    sample_scores = NULL,
    params = NULL,

    initialize = function(consensus, method, name, sample_scores, params = list()) {
      self$consensus <- consensus
      self$method <- method
      self$name <- .celladmix_clean_name(name, "score")
      self$sample_scores <- sample_scores
      self$params <- params
    },

    print = function(...) {
      cat("cellAdmix collection score\n")
      cat("  method:", self$method, "\n")
      cat("  samples:", paste(names(self$sample_scores), collapse = ", "), "\n")
      cat("  pooled summary rows:", nrow(self$summary()), "\n")
      invisible(self)
    },

    samples = function() names(self$sample_scores),

    sample_summaries = function() {
      .celladmix_stack_samples(
        lapply(self$sample_scores, function(score) score$summary()),
        empty_columns = c("target_cell_type", "source_cell_type", "factor", "n_pairs",
          "mean_score", "p_value", "neg_log10_p"))
    },

    pairs = function() {
      .celladmix_stack_samples(lapply(self$sample_scores, function(score) score$pairs()))
    },

    summary = function() {
      if (is.null(private$.pooled)) {
        private$.pooled <- .celladmix_pool_score_summaries(self$sample_summaries())
      }
      private$.pooled
    },

    annotation = function(p_thresh = 0.1, adjust_p = FALSE) {
      celladmix_bridge_annotation(self$summary(), p_thresh = p_thresh, adjust_p = adjust_p)
    },

    rules = function(p_thresh = 0.1, adjust_p = FALSE, targets = NULL,
                     native_check = TRUE, native_median_thresh = 0.1,
                     native_expr_thresh = 0.05, native_outlier_min_frac = 0.1,
                     neighbor_k = 15L, position_check = FALSE,
                     position_max_nuclear_ratio = 0.9,
                     position_min_relative_distance = 1.0,
                     position_min_molecules = 2000L) {
      rules <- celladmix_bridge_rules(self$summary(), p_thresh = p_thresh,
        adjust_p = adjust_p, target_cell_types = targets)
      rules <- private$add_sample_support(rules, p_thresh = p_thresh)
      if (isTRUE(native_check)) {
        rules <- private$pooled_native_check(rules,
          median_thresh = native_median_thresh, expr_thresh = native_expr_thresh,
          outlier_min_frac = native_outlier_min_frac, neighbor_k = neighbor_k)
      }
      if (isTRUE(position_check)) {
        # The position check on the statistics of all samples together, so a
        # rule is kept or vetoed alike in every sample.
        rules <- private$pooled_position_check(rules,
          position = list(max_nuclear_ratio = position_max_nuclear_ratio,
            min_relative_distance = position_min_relative_distance,
            min_molecules = position_min_molecules))
      }
      rules
    },

    position_stats = function(member = -1L) {
      # Positions of factor molecules within the cells of each type, over all
      # samples together: one row per cell type and factor under the runs'
      # own labels (member = -1) or one member of the shared pool, with the
      # columns of the single-sample statistics. Molecule counts are summed
      # over the samples; the shares over the nucleus are taken over the
      # summed molecules of the samples that carry nucleus-overlap flags; the
      # relative distance from the centroid is averaged over the factor's
      # molecules of all samples.
      fits <- self$consensus$fits
      if (as.integer(member) >= 0L) {
        # A member's statistics need its labels of every sample's molecules.
        private$prepare_members()
      }
      per_sample <- lapply(names(fits), function(sample) {
        .celladmix_position_stats(fits[[sample]],
          self$sample_scores[[sample]]$annotation_vector(), member = as.integer(member))
      })
      .celladmix_pool_position_stats(per_sample)
    },

    plot_heatmap = function(..., p_thresh = 0.1, adjust_p = FALSE, native_check = TRUE) {
      # The pooled summary drawn like a single sample's; removal calls the
      # native-factor check rejects are marked, as in the single-sample plot.
      vetoed <- NULL
      if (isTRUE(native_check)) {
        flagged <- tryCatch(self$rules(p_thresh = p_thresh, adjust_p = adjust_p),
          error = function(e) NULL)
        vetoed <- .celladmix_vetoed_calls(flagged)
      }
      summary <- self$summary()
      if (identical(self$method, "membrane")) {
        celladmix_plot_membrane_heatmap(summary, p_thresh = p_thresh, adjust_p = adjust_p,
          vetoed_calls = vetoed, ...)
      } else {
        celladmix_plot_bridge_heatmap(summary, p_thresh = p_thresh, adjust_p = adjust_p,
          vetoed_calls = vetoed, ...)
      }
    },

    correct = function(rules = NULL, name = NULL, p_thresh = 0.1, adjust_p = FALSE,
                       targets = NULL, ensemble = NULL, vote = 0.3,
                       apply_rules = c("everywhere", "where_present"), num_threads = NULL,
                       position_check = FALSE, position_max_nuclear_ratio = 0.9,
                       position_min_relative_distance = 1.0,
                       position_min_molecules = 2000L, ...) {
      apply_rules <- match.arg(apply_rules, c("everywhere", "where_present"))
      # With position_check, the pooled position check vets the rules derived
      # here and every member's rule set, each on that member's own labels in
      # all samples together.
      position <- if (isTRUE(position_check)) {
        list(max_nuclear_ratio = position_max_nuclear_ratio,
          min_relative_distance = position_min_relative_distance,
          min_molecules = position_min_molecules)
      } else {
        NULL
      }
      if (is.null(rules)) {
        rules <- self$rules(p_thresh = p_thresh, adjust_p = adjust_p, targets = targets,
          position_check = isTRUE(position_check),
          position_max_nuclear_ratio = position_max_nuclear_ratio,
          position_min_relative_distance = position_min_relative_distance,
          position_min_molecules = position_min_molecules)
      }
      kept <- rules
      if ("keep" %in% names(kept)) {
        kept <- kept[is.na(kept$keep) | kept$keep, , drop = FALSE]
      }
      if (!nrow(kept)) {
        stop("no rules to apply")
      }
      name <- .celladmix_clean_name(name %||% paste0(self$name, "_clean"), "correction")
      fits <- self$consensus$fits
      samples <- names(fits)

      # The programs each sample's own restarts carry, from the consensus
      # components (NULL for a fit whose profiles came from elsewhere).
      carried <- private$carried_factors()
      if (identical(apply_rules, "where_present") && is.null(carried)) {
        stop("apply_rules = \"where_present\" needs a consensus fit, whose restart components tell which programs each sample carries")
      }
      if (!is.null(carried)) {
        rules$samples_without_program <- vapply(as.integer(rules$factor), function(factor) {
          paste(samples[!vapply(samples, function(s) factor %in% carried[[s]], logical(1))], collapse = ",")
        }, character(1))
      }

      # The molecule-vote ensemble is shared across samples: the member pool
      # is the same in every sample's run, each member is scored in every
      # sample, its evidence pooled like the primary evidence, and one member
      # rule set votes in every sample.
      ensemble <- if (is.null(ensemble)) 10L else max(1L, as.integer(ensemble))
      member_rules <- NULL
      members <- integer(0)
      if (ensemble > 1L) {
        available <- min(unlist(private$prepare_members(num_threads)))
        if (available < 2L) {
          message("Runs carry no shared ensemble member pool; applying single-fit corrections.")
        } else {
          selected <- as.integer(fits[[1]]$run$nmf_diagnostics$selected_run) - 1L
          members <- unique(c(selected, setdiff(seq_len(available) - 1L, selected)))
          members <- members[seq_len(min(ensemble, length(members)))]
          member_rules <- private$pooled_member_rules(members, selected, kept,
            p_thresh = p_thresh, adjust_p = adjust_p, targets = targets,
            num_threads = num_threads, position = position)
        }
      }
      min_votes <- max(1L, as.integer(ceiling(vote * length(members))))
      # The rule rows applied in a sample: all of them, or only those whose
      # program the sample's own restarts carry.
      in_sample <- function(sample) {
        table <- if (is.null(member_rules)) kept else member_rules$rules
        if (identical(apply_rules, "where_present")) {
          .celladmix_rules_in_sample(table, member_rules$member, carried[[sample]])
        } else {
          list(rules = table, member = member_rules$member)
        }
      }
      # The vote in each sample is an independent job; the samples are
      # processed concurrently within the thread budget, each on its share
      # of the threads.
      vote_workers <- .celladmix_parallel_workers(num_threads, 1L, length(samples))
      threads_per_sample <- max(1L, .celladmix_thread_budget(num_threads) %/% max(1L, as.integer(vote_workers)))
      corrected_runs <- .celladmix_run_jobs(samples, function(sample) {
        fit <- fits[[sample]]
        out_dir <- file.path(fit$run$paths$corrected_dir, name)
        annotation <- self$sample_scores[[sample]]$annotation_vector()
        applied <- in_sample(sample)
        if (is.null(member_rules)) {
          celladmix_correct(fit$run, rules = applied$rules, out_dir = out_dir, annotation = annotation,
            num_threads = threads_per_sample)
        } else {
          celladmix_correct(fit$run, rules = applied$rules, out_dir = out_dir,
            annotation = annotation, rule_member = applied$member, min_votes = min_votes,
            num_threads = threads_per_sample)
        }
      }, workers = vote_workers)
      corrections <- lapply(samples, function(sample) {
        fit <- fits[[sample]]
        correction <- CellAdmixCorrection$new(name, fit, self$sample_scores[[sample]],
          corrected_runs[[sample]],
          params = c(list(p_thresh = p_thresh, adjust_p = adjust_p, targets = targets,
            ensemble = max(1L, length(members)),
            vote = if (length(members) > 1L) vote else NA_real_,
            pooled_members = !is.null(member_rules), apply_rules = apply_rules,
            rule_rows_applied = nrow(in_sample(sample)$rules)),
            if (is.null(position)) list() else list(position_check = TRUE,
              position_max_nuclear_ratio = position$max_nuclear_ratio,
              position_min_relative_distance = position$min_relative_distance,
              position_min_molecules = position$min_molecules)),
          rules = rules)
        fit$corrections_registry[[name]] <- correction
        correction$save_metadata()
        correction
      })
      names(corrections) <- samples
      if (!is.null(member_rules)) {
        rules$support <- .celladmix_rule_support(rules, member_rules$pair_sets)
        removed <- vapply(corrections, function(x) as.numeric(x$run$n_removed %||% NA_real_), numeric(1))
        message(sprintf(
          "Pooled ensemble correction over %d members shared by %d samples: molecules removed by >= %d members (vote >= %.2f) are dropped (%s)%s.",
          length(members), length(samples), min_votes, vote,
          paste(sprintf("%s: %s", samples, format(removed, big.mark = ",")), collapse = ", "),
          if (identical(apply_rules, "where_present")) "; rules on programs a sample's restarts do not carry were skipped there" else ""))
      }
      CellAdmixCollectionCorrection$new(self, name, corrections, rules = rules,
        params = list(apply_rules = apply_rules))
    }
  ),
  private = list(
    .pooled = NULL,

    add_sample_support = function(rules, p_thresh) {
      # Fraction of samples whose own summary reaches p_thresh for the rule's
      # factor and target (any source), plus their names. Report only.
      summaries <- self$sample_summaries()
      n_samples <- length(self$sample_scores)
      support <- vapply(seq_len(nrow(rules)), function(i) {
        rows <- summaries[summaries$factor == rules$factor[[i]] &
          summaries$target_cell_type == rules$target_cell_type[[i]], , drop = FALSE]
        if (!nrow(rows)) return(0)
        hits <- stats::aggregate(p_value ~ sample, rows, min)
        sum(hits$p_value < p_thresh, na.rm = TRUE) / n_samples
      }, numeric(1))
      rules$sample_support <- support
      rules$samples_significant <- vapply(seq_len(nrow(rules)), function(i) {
        rows <- summaries[summaries$factor == rules$factor[[i]] &
          summaries$target_cell_type == rules$target_cell_type[[i]], , drop = FALSE]
        if (!nrow(rows)) return("")
        hits <- stats::aggregate(p_value ~ sample, rows, min)
        paste(sort(hits$sample[!is.na(hits$p_value) & hits$p_value < p_thresh]), collapse = ",")
      }, character(1))
      rules
    },

    # Per sample, the consensus factors that at least one of the sample's
    # own restarts carries; NULL when the fit's profiles did not come from a
    # consensus of the samples' restarts.
    carried_factors = function() {
      consensus <- self$consensus
      if (!identical(consensus$params$source, "consensus")) {
        return(NULL)
      }
      stability <- consensus$factor_stability()
      lapply(stats::setNames(nm = names(consensus$fits)), function(sample) {
        as.integer(stability$consensus_factor[stability$sample == sample & stability$restarts > 0])
      })
    },

    # Threads one job on a sample uses: the largest dataset thread count.
    threads_per_sample = function() {
      max(vapply(self$consensus$fits, function(fit) {
        as.integer(fit$dataset$num_threads %||% 1L)
      }, integer(1)))
    },

    # Make sure every sample's run carries one labeling of its molecules per
    # member of the shared pool (written once, then reused), and return the
    # number of members available per sample. The samples are prepared
    # concurrently, each with its dataset's thread count.
    prepare_members = function(num_threads = NULL) {
      fits <- self$consensus$fits
      .celladmix_run_jobs(names(fits), function(sample) {
        .celladmix_ensemble_prepare(fits[[sample]]$run$path, fits[[sample]]$dataset$num_threads)
      }, workers = .celladmix_parallel_workers(num_threads, private$threads_per_sample(), length(fits)))
    },

    # Score the given ensemble members in every sample. The (sample, member)
    # jobs are independent and run concurrently, as many as the thread budget
    # allows given each dataset's own thread count; each worker writes its
    # summary to the run's cache, which the parent then reads.
    score_members = function(members, num_threads = NULL) {
      samples <- names(self$sample_scores)
      jobs <- expand.grid(sample = samples, member = members, stringsAsFactors = FALSE)
      if (!nrow(jobs)) {
        return(invisible(NULL))
      }
      workers <- .celladmix_parallel_workers(num_threads, private$threads_per_sample(), nrow(jobs))
      .celladmix_run_jobs(seq_len(nrow(jobs)), function(i) {
        private$member_summary(jobs$sample[[i]], jobs$member[[i]])
        NULL
      }, workers = workers)
      invisible(NULL)
    },

    # One ensemble member's score summary in one sample, with the same method
    # and parameters as the primary score; persisted in the sample's run so
    # re-corrections reuse it.
    member_summary = function(sample, member) {
      fit <- self$consensus$fits[[sample]]
      score_sample <- self$sample_scores[[sample]]
      key <- paste(self$method, member, score_sample$annotation_hash,
        paste(deparse(score_sample$params), collapse = ""), sep = "|")
      path <- file.path(fit$run$paths$scores_dir,
        sprintf("collection_member_summary_%s_m%d.rds", self$method, member))
      if (file.exists(path)) {
        stored <- tryCatch(readRDS(path), error = function(e) NULL)
        if (!is.null(stored) && identical(stored$key, key)) {
          return(stored$summary)
        }
      }
      summary <- .celladmix_score_member(fit, score_sample, member)$summary
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      saveRDS(list(key = key, summary = summary), path)
      summary
    },

    # Per-member rule sets for the shared molecule-vote ensemble: each
    # member's summaries from every sample are pooled like the primary
    # summaries, thresholded, vetted by the pooled native-factor check on
    # the member's own cell factor fractions (and, with `position`, the
    # thresholds of the position check, by the pooled position check on the
    # member's own labels), and restricted to the primary rules'
    # source -> target pairs. Returns the stacked (factor, target) rows with
    # their member indices and each member's kept pair set.
    pooled_member_rules = function(members, selected, primary_rules, p_thresh,
                                   adjust_p, targets, num_threads = NULL, position = NULL) {
      private$score_members(setdiff(members, selected), num_threads)
      pair_key <- function(df) paste(df$source_cell_type, df$target_cell_type, sep = "\r")
      restrict <- unique(pair_key(primary_rules))
      frames <- list()
      frame_members <- integer(0)
      pair_sets <- list()
      for (member in members) {
        rules_member <- if (member == selected) {
          primary_rules
        } else {
          summaries <- .celladmix_stack_samples(
            lapply(stats::setNames(nm = names(self$sample_scores)), function(sample) {
              private$member_summary(sample, member)
            }))
          pooled <- .celladmix_pool_score_summaries(summaries)
          rules_member <- celladmix_bridge_rules(pooled, p_thresh = p_thresh,
            adjust_p = adjust_p, target_cell_types = targets)
          rules_member <- private$pooled_native_check(rules_member,
            cell_factors_fn = function(fit) .celladmix_member_cell_factors(fit, member))
          rules_member <- rules_member[is.na(rules_member$keep) | rules_member$keep, , drop = FALSE]
          if (!is.null(position) && nrow(rules_member)) {
            rules_member <- private$pooled_position_check(rules_member, position, member = member)
            rules_member <- rules_member[is.na(rules_member$keep) | rules_member$keep, , drop = FALSE]
          }
          rules_member
        }
        if (nrow(rules_member)) {
          rules_member <- rules_member[pair_key(rules_member) %in% restrict, , drop = FALSE]
        }
        pair_sets[[as.character(member)]] <- unique(pair_key(rules_member))
        if (nrow(rules_member)) {
          frames[[length(frames) + 1L]] <- data.frame(
            factor = as.integer(rules_member$factor),
            target_cell_type = as.character(rules_member$target_cell_type),
            stringsAsFactors = FALSE)
          frame_members <- c(frame_members, rep(as.integer(member), nrow(rules_member)))
        }
      }
      list(
        rules = if (length(frames)) do.call(rbind, frames) else
          data.frame(factor = integer(0), target_cell_type = character(0), stringsAsFactors = FALSE),
        member = frame_members,
        pair_sets = pair_sets)
    },

    # The position check on the statistics of all samples together (the runs'
    # own labels, or one member's).
    pooled_position_check = function(rules, position, member = -1L) {
      stats <- if (is.null(rules) || !nrow(rules)) NULL else self$position_stats(member = member)
      .celladmix_apply_position_check(rules, fit = NULL,
        max_nuclear_ratio = position$max_nuclear_ratio,
        min_relative_distance = position$min_relative_distance,
        min_molecules = position$min_molecules,
        member = member, stats = stats)
    },

    pooled_native_check = function(rules, median_thresh = 0.1, expr_thresh = 0.05,
                                   outlier_min_frac = 0.1, neighbor_k = 15L,
                                   cell_factors_fn = function(fit) fit$cell_factors()) {
      # Source exposure is computed within each sample (its own cell
      # neighborhoods) and the per-cell tables are stacked, so the check's
      # statistics pool the samples without neighborhoods crossing them.
      # `cell_factors_fn` supplies the per-sample cell factor fractions: the
      # run's own, or one ensemble member's.
      fits <- self$consensus$fits
      annotations <- lapply(fits, function(fit) fit$dataset$annotation(fit$annotation_name, as_vector = TRUE))
      types <- sort(unique(unlist(lapply(annotations, function(ann) as.character(ann[!is.na(ann)])), use.names = FALSE)))
      pieces <- lapply(names(fits), function(sample) {
        cells <- cell_factors_fn(fits[[sample]])
        annotation <- annotations[[sample]]
        exposure <- .celladmix_source_exposure_counts(cells, annotation, neighbor_k, types = types)
        cells$cell_id <- paste0(sample, "_", as.character(cells$cell_id))
        names(annotation) <- paste0(sample, "_", names(annotation))
        list(cells = cells, counts = exposure$counts, annotation = annotation)
      })
      cells <- do.call(rbind, lapply(pieces, `[[`, "cells"))
      counts <- do.call(rbind, lapply(pieces, `[[`, "counts"))
      annotation <- unlist(unname(lapply(pieces, `[[`, "annotation")))
      .celladmix_apply_native_check(rules, fit = NULL,
        median_thresh = median_thresh, expr_thresh = expr_thresh,
        outlier_min_frac = outlier_min_frac, neighbor_k = neighbor_k,
        cell_factors = cells, annotation = annotation,
        exposure = list(counts = counts, types = types))
    }
  )
)

#' Per-Sample Corrections Under Shared Rules
#'
#' The corrections of every sample of a consensus fit under one pooled rule
#' set, with per-sample and pooled removal summaries, combined or per-sample
#' corrected counts, and per-sample diagnostics (`diagnostics()`): the rules
#' applied to a sample without evidence from that sample, the rules whose
#' program the sample's own restarts do not carry (applied there under
#' `apply_rules = "everywhere"`, skipped under `"where_present"`), the share
#' of the sample's removed molecules each accounts for, and, given a cleanup
#' report, the audit's leakage removed and own-marker false removal.
#' `params$apply_rules` records how the rules were applied.
#' @export
CellAdmixCollectionCorrection <- R6::R6Class(
  "CellAdmixCollectionCorrection",
  public = list(
    score = NULL,
    name = NULL,
    corrections = NULL,
    rules = NULL,
    params = NULL,

    initialize = function(score, name, corrections, rules = NULL, params = list()) {
      self$score <- score
      self$name <- name
      self$corrections <- corrections
      self$rules <- rules
      self$params <- params
    },

    to_sce = function(responses = NULL, by_sample = FALSE) {
      # Every sample's correction as one SingleCellExperiment (cells
      # "<sample>_<cell_id>", the sample in colData), or one per sample with
      # by_sample = TRUE; responses (the table of responses()) is stored with
      # its summary. See celladmix_as_sce().
      celladmix_as_sce(self, responses, by_sample = by_sample)
    },

    print = function(...) {
      cat("cellAdmix collection correction\n")
      cat("  samples:", paste(names(self$corrections), collapse = ", "), "\n")
      removed <- vapply(self$corrections, function(x) as.numeric(x$run$n_removed %||% NA_real_), numeric(1))
      cat("  molecules removed:", paste(format(removed, big.mark = ","), collapse = ", "), "\n")
      invisible(self)
    },

    samples = function() names(self$corrections),

    diagnostics = function(report = NULL) {
      # One row per sample: the number of rules applied in the sample; among
      # them, the number that lack local evidence (the sample is absent from
      # the rule's `samples_significant`) and the fraction of the sample's
      # removed molecules attributable to them; the number of rules whose
      # program none of the sample's own restarts carries (applied there
      # under apply_rules = "everywhere", skipped under "where_present") and
      # the fraction of its removed molecules attributable to those (a
      # removed molecule is attributed to the rule of its cell's type and its
      # primary factor label); and, when a cleanup report is given, the
      # audit's leakage removed, median pair sensitivity, and own-marker
      # false removal, with `false_removal_flag` when a sample's false
      # removal exceeds twice the median across samples. Flags are reports.
      rules <- self$rules
      if (!is.null(rules) && "keep" %in% names(rules)) {
        rules <- rules[is.na(rules$keep) | rules$keep, , drop = FALSE]
      }
      consensus <- self$score$consensus
      fits <- consensus$fits
      stability <- if (identical(consensus$params$source, "consensus")) consensus$factor_stability() else NULL
      where_present <- identical(self$params$apply_rules, "where_present")
      out <- do.call(rbind, lapply(names(self$corrections), function(sample) {
        removed <- .celladmix_removed_by_type_factor(fits[[sample]], self$corrections[[sample]])
        total <- sum(removed$removed)
        if (is.null(rules) || !nrow(rules)) {
          return(data.frame(sample = sample, rules_applied = 0L, rules_without_local_evidence = 0L,
            removed_without_local_evidence = NA_real_, rules_on_absent_programs = NA_integer_,
            removed_via_absent_programs = NA_real_, molecules_removed = total,
            stringsAsFactors = FALSE))
        }
        attributed <- function(subset) {
          mass <- removed$removed[match(
            paste(subset$target_cell_type, as.integer(subset$factor), sep = "\r"),
            paste(removed$cell_type, removed$factor, sep = "\r"))]
          sum(mass, na.rm = TRUE) / max(total, 1)
        }
        absent <- NULL
        applied <- rules
        if (!is.null(stability)) {
          carried <- stability$consensus_factor[stability$sample == sample & stability$restarts > 0]
          on_carried <- as.integer(rules$factor) %in% carried
          absent <- rules[!on_carried, , drop = FALSE]
          if (where_present) {
            applied <- rules[on_carried, , drop = FALSE]
          }
        }
        significant <- as.character(applied$samples_significant %||% rep("", nrow(applied)))
        significant[is.na(significant)] <- ""
        has_local <- vapply(strsplit(significant, ",", fixed = TRUE), function(x) sample %in% x, logical(1))
        without <- applied[!has_local, , drop = FALSE]
        data.frame(sample = sample, rules_applied = nrow(applied),
          rules_without_local_evidence = nrow(without),
          removed_without_local_evidence = attributed(without),
          rules_on_absent_programs = if (is.null(absent)) NA_integer_ else nrow(absent),
          removed_via_absent_programs = if (is.null(absent)) NA_real_ else attributed(absent),
          molecules_removed = total, stringsAsFactors = FALSE)
      }))
      if (!is.null(report)) {
        s <- report$summary()
        cols <- intersect(c("leakage_removed_overall", "median_pair_sensitivity",
          "own_marker_false_removal"), names(s))
        for (col in cols) out[[col]] <- s[[col]][match(out$sample, s$sample)]
        if ("own_marker_false_removal" %in% cols) {
          reference <- stats::median(out$own_marker_false_removal, na.rm = TRUE)
          out$false_removal_flag <- nrow(out) > 1L & !is.na(out$own_marker_false_removal) &
            out$own_marker_false_removal > 2 * reference
        }
      }
      rownames(out) <- NULL
      out
    },

    summary = function(by_sample = TRUE) {
      per_sample <- .celladmix_stack_samples(
        lapply(self$corrections, function(correction) correction$summary()))
      if (isTRUE(by_sample)) {
        return(per_sample)
      }
      pooled <- stats::aggregate(
        cbind(n_cells, n_modified_cells, molecules_before, molecules_after, molecules_removed) ~ cell_type,
        per_sample, sum)
      pooled$fraction_cells_modified <- pooled$n_modified_cells / pmax(pooled$n_cells, 1)
      pooled$fraction_molecules_removed <- pooled$molecules_removed / pmax(pooled$molecules_before, 1)
      pooled
    },

    ensemble = function() lapply(self$corrections, function(x) x$ensemble()),

    cells = function() {
      out <- do.call(rbind, lapply(names(self$corrections), function(sample) {
        cells <- self$corrections[[sample]]$cells()
        cells$sample <- sample
        cells$orig_cell_id <- as.character(cells$cell_id)
        cells$cell_id <- paste0(sample, "_", cells$orig_cell_id)
        cells
      }))
      rownames(out) <- NULL
      out
    },

    counts = function(sample = NULL, ...) {
      if (!is.null(sample)) {
        return(self$corrections[[sample]]$counts(...))
      }
      .celladmix_bind_sample_counts(lapply(self$corrections, function(x) x$counts(...)))
    }
  )
)

#' Per-Sample Admixture Audits of a Consensus Fit
#'
#' One [CellAdmixAudit] per sample, with pooled per-pair estimates and
#' per-sample cleanup verification. `plot_map()` draws each sample's
#' admixture map before any correction, one row per sample (`samples`
#' selects a subset), on one color scale; the map after a correction is
#' `evaluate(correction)$plot_map()`.
#' @export
CellAdmixCollectionAudit <- R6::R6Class(
  "CellAdmixCollectionAudit",
  public = list(
    consensus = NULL,
    audits = NULL,

    initialize = function(consensus, audits) {
      self$consensus <- consensus
      self$audits <- audits
    },

    samples = function() names(self$audits),

    pairs = function(by_sample = FALSE, detected_only = FALSE) {
      per_sample <- .celladmix_stack_samples(
        lapply(self$audits, function(audit) audit$pairs(detected_only = detected_only)),
        empty_columns = c("source", "target", "rate", "admixed_molecules", "detected"))
      if (isTRUE(by_sample) || !nrow(per_sample)) {
        if (isTRUE(by_sample)) return(per_sample)
        return(data.frame(source = character(), target = character(),
          admixed_molecules = numeric(), rate = numeric(), detected = logical(),
          n_samples = integer(), n_samples_detected = integer(), n_samples_reliable = integer(),
          stringsAsFactors = FALSE))
      }
      # Pooled estimate per pair: admixed molecules summed, the rate taken
      # over the samples' summed target molecule counts, detection when any
      # sample detects the pair.
      per_sample$target_molecules <- ifelse(per_sample$rate > 0,
        per_sample$admixed_molecules / per_sample$rate, NA_real_)
      key <- paste(per_sample$source, per_sample$target, sep = "\r")
      pooled <- do.call(rbind, lapply(split(per_sample, key), function(rows) {
        target_molecules <- sum(rows$target_molecules, na.rm = TRUE)
        data.frame(
          source = rows$source[[1]], target = rows$target[[1]],
          admixed_molecules = sum(rows$admixed_molecules),
          rate = if (target_molecules > 0) sum(rows$admixed_molecules) / target_molecules else 0,
          detected = any(rows$detected),
          n_samples = nrow(rows),
          n_samples_detected = sum(rows$detected),
          n_samples_reliable = if ("reliable" %in% names(rows)) sum(rows$reliable) else NA_integer_,
          stringsAsFactors = FALSE)
      }))
      rownames(pooled) <- NULL
      if (isTRUE(detected_only)) pooled <- pooled[pooled$detected, , drop = FALSE]
      pooled[order(-pooled$admixed_molecules), , drop = FALSE]
    },

    plot_map = function(value = c("rate", "molecules"), detected_only = TRUE, samples = NULL) {
      .celladmix_require_ggplot2()
      value <- match.arg(value)
      pairs <- self$pairs(by_sample = TRUE, detected_only = detected_only)
      if (!is.null(samples)) pairs <- pairs[pairs$sample %in% samples, , drop = FALSE]
      df <- data.frame(sample = pairs$sample, source = pairs$source, target = pairs$target,
        fill = if (identical(value, "rate")) 100 * pairs$rate else pairs$admixed_molecules,
        reliable = if ("reliable" %in% names(pairs)) pairs$reliable else rep(TRUE, nrow(pairs)), stringsAsFactors = FALSE)
      .celladmix_plot_pair_maps(df, value)
    },

    evaluate = function(correction, ...) {
      corrections <- if (!is.null(correction$corrections)) {
        correction$corrections
      } else {
        correction
      }
      # a generative correction also evaluates, in each sample, the pairs its
      # model fitted without the sample detecting them (pairs shared from
      # the other samples of its group)
      models <- if (!is.null(correction$model$models)) correction$model$models else list()
      reports <- lapply(names(self$audits), function(sample) {
        fitted <- models[[sample]]$pairs
        extra <- if (is.null(fitted) || !nrow(fitted)) NULL else unique(fitted[, c("source", "target")])
        self$audits[[sample]]$evaluate(corrections[[sample]], extra_pairs = extra, ...)
      })
      names(reports) <- names(self$audits)
      CellAdmixCollectionCleanupReport$new(reports)
    },

    plot_annotation_tree = function(...) {
      # The annotation tree (celladmix_plot_annotation_tree()) over every
      # sample at once, each label split by sample ("<type> <sample>") with
      # the type and the sample as the strips: a type should sit with its
      # own counterpart in the other samples; one nearer to another type
      # than to its counterpart is a label mismatch between the samples or
      # a difference larger than the type difference, to be settled before
      # the samples are fitted alike.
      mats <- list(); labels <- character(); types <- character(); samples <- character(); genes0 <- NULL
      for (s in names(self$audits)) {
        tt <- self$audits[[s]]$type_profiles_counts()
        if (is.null(genes0)) genes0 <- rownames(tt$counts)
        if (!setequal(rownames(tt$counts), genes0)) stop("the samples must share one gene panel")
        m <- tt$counts[genes0, , drop = FALSE]
        colnames(m) <- paste0(s, "_", colnames(m))
        mats[[s]] <- m
        lab <- tt$cell_types
        labels <- c(labels, stats::setNames(ifelse(is.na(lab), NA_character_, paste(lab, s)), colnames(m)))
        types <- c(types, stats::setNames(lab, colnames(m)))
        samples <- c(samples, stats::setNames(rep(s, length(lab)), colnames(m)))
      }
      counts <- do.call(cbind, unname(mats))
      celladmix_plot_annotation_tree(counts, labels[!is.na(labels)],
        levels = list(type = types[!is.na(types)], sample = samples), ...)
    },

    sample_distances = function(close_types_tv = 0.15) {
      # How far the same cell type's expression profile lies between
      # samples: per pair of samples the median total-variation distance
      # over the types both have, the number of types within close_types_tv
      # of each other, and the number of types nearer to another type in
      # the first sample than to their own counterpart in the second.
      # annotation_agreement() gives the distances per sample and type, and
      # plot_annotation_tree() shows them in a figure.
      profiles <- list()
      for (s in names(self$audits)) {
        tt <- self$audits[[s]]$type_gene_sums()
        for (t in names(tt$sums)) {
          v <- tt$sums[[t]]
          if (sum(v) > 0) profiles[[paste(s, t, sep = "\r")]] <- v / sum(v)
        }
      }
      tv <- function(p, q) {
        genes <- union(names(p), names(q))
        a <- p[genes]; a[is.na(a)] <- 0; b <- q[genes]; b[is.na(b)] <- 0
        0.5 * sum(abs(a - b))
      }
      types_of <- function(s) sub(paste0("^", s, "\r"), "", grep(paste0("^", s, "\r"), names(profiles), value = TRUE))
      samples <- names(self$audits)
      rows <- list()
      for (i in seq_along(samples)) for (j in seq_along(samples)) {
        if (j <= i) next
        a <- samples[[i]]; b <- samples[[j]]
        shared <- sort(intersect(types_of(a), types_of(b)))
        if (!length(shared)) next
        d <- vapply(shared, function(t) tv(profiles[[paste(a, t, sep = "\r")]], profiles[[paste(b, t, sep = "\r")]]), numeric(1))
        nearer <- vapply(shared, function(t) {
          others <- vapply(setdiff(shared, t), function(u) tv(profiles[[paste(a, t, sep = "\r")]], profiles[[paste(a, u, sep = "\r")]]), numeric(1))
          length(others) > 0 && min(others) < d[[t]]
        }, logical(1))
        rows[[length(rows) + 1]] <- data.frame(sample_a = a, sample_b = b, types = length(shared),
          median_distance = stats::median(d), max_distance = max(d), types_within_close = sum(d < close_types_tv),
          types_nearer_to_another_type = sum(nearer), stringsAsFactors = FALSE)
      }
      if (!length(rows)) {
        return(data.frame(sample_a = character(), sample_b = character(), types = integer(), median_distance = numeric(),
          max_distance = numeric(), types_within_close = integer(), types_nearer_to_another_type = integer()))
      }
      out <- do.call(rbind, rows); rownames(out) <- NULL
      out
    },

    annotation_agreement = function(groups = NULL) {
      # Whether each sample's labels are the same expression populations as
      # their counterparts in the other samples: one row per sample and
      # type, with the total-variation distance (0 identical to 1 disjoint)
      # of the type's pooled profile to the same type in the other samples
      # of its group (within_group_distance, with the nearest such sample)
      # and in the samples of other groups (between_group_distance), and to
      # the nearest other type of the same sample (nearest_type,
      # nearest_type_distance). groups maps samples to groups (a named
      # vector, e.g. patients); without it each sample is its own group.
      # nearer_to_another_type marks a label whose nearest other type in its
      # own sample lies closer than every counterpart: a label that does not
      # match its counterparts (labels the sample's expression does not
      # separate, a label assigned differently, or a sample or group effect
      # larger than the difference between the types), the rows the
      # annotation tree (plot_annotation_tree()) shows apart from their
      # type. Distances of labels with few cells carry their profiles'
      # sampling noise.
      samples <- names(self$audits)
      group_of <- stats::setNames(samples, samples)
      if (!is.null(groups)) {
        known <- intersect(samples, names(groups))
        group_of[known] <- as.character(groups[known])
      }
      prof <- list(); key_s <- character(); key_t <- character(); n_cells <- integer()
      for (s in samples) {
        tt <- self$audits[[s]]$type_gene_sums()
        for (t in names(tt$sums)) {
          v <- tt$sums[[t]]
          if (sum(v) > 0) {
            prof[[length(prof) + 1]] <- v / sum(v)
            key_s <- c(key_s, s); key_t <- c(key_t, t); n_cells <- c(n_cells, unname(tt$n_cells[[t]]))
          }
        }
      }
      tv <- function(p, q) {
        genes <- union(names(p), names(q))
        a <- p[genes]; a[is.na(a)] <- 0; b <- q[genes]; b[is.na(b)] <- 0
        0.5 * sum(abs(a - b))
      }
      rows <- vector("list", length(prof))
      for (i in seq_along(prof)) {
        s <- key_s[[i]]; t <- key_t[[i]]
        same <- which(key_t == t & key_s != s)
        d_same <- vapply(same, function(j) tv(prof[[i]], prof[[j]]), numeric(1))
        in_group <- group_of[key_s[same]] == group_of[[s]]
        within <- if (any(in_group)) min(d_same[in_group]) else NA_real_
        nearest_in <- if (any(in_group)) key_s[same][in_group][which.min(d_same[in_group])] else NA_character_
        between <- if (any(!in_group)) min(d_same[!in_group]) else NA_real_
        other <- which(key_s == s & key_t != t)
        d_other <- vapply(other, function(j) tv(prof[[i]], prof[[j]]), numeric(1))
        nearest <- if (length(other)) key_t[other][which.min(d_other)] else NA_character_
        d_nearest <- if (length(other)) min(d_other) else NA_real_
        counterpart <- suppressWarnings(min(c(within, between), na.rm = TRUE))
        rows[[i]] <- data.frame(sample = s, group = group_of[[s]], type = t, n_cells = n_cells[[i]],
          within_group_distance = within, nearest_in_group = nearest_in, between_group_distance = between,
          nearest_type = nearest, nearest_type_distance = d_nearest,
          nearer_to_another_type = !is.na(d_nearest) && is.finite(counterpart) && d_nearest < counterpart,
          stringsAsFactors = FALSE)
      }
      out <- do.call(rbind, rows)
      if (is.null(out)) {
        return(data.frame(sample = character(), group = character(), type = character(), n_cells = integer(),
          within_group_distance = numeric(), nearest_in_group = character(), between_group_distance = numeric(),
          nearest_type = character(), nearest_type_distance = numeric(), nearer_to_another_type = logical()))
      }
      out <- out[order(out$type, out$group, out$sample), ]
      rownames(out) <- NULL
      out
    },

    fit_generative = function(decisions = NULL, groups = NULL, decisions_over = c("group", "collection", "sample"),
                              programs_over = c("group", "collection", "sample"),
                              detect_over = c("group", "collection", "sample"), profiles = FALSE,
                              owner_margin = "samples", quorum = 0.2, max_programs = 24L, ...) {
      # The generative model on every sample, fitted alike. Each sample is
      # first fitted on its own. Two things can then be shared between
      # samples: the decisions (the pairs with their gene sets, the gene
      # ownership, the genes the screens selected), and the expression
      # programs that describe each type's own expression. decisions_over
      # and programs_over set the samples each is shared over: "group"
      # (the default), within each group that groups names; "collection",
      # over all samples; "sample", not at all, each sample keeping its own.
      # groups (a named character vector or list, sample name to group
      # label) marks the groups of replicates, such as the sections of one
      # patient; without it all samples form one group. Replicates should
      # agree after correction; different patients need not, since the
      # same label in different patients is seldom the same expression
      # population (sample_distances() shows which samples lie close
      # enough to share).
      # Shared decisions are pooled by celladmix_pool_decisions() and every
      # sample is fitted again with them, so that every gene is treated the
      # same way in every sample while the amounts (doses, per-cell
      # fractions) stay each sample's own, and the source profiles too
      # unless profiles = TRUE asks for each pair's fitted profile averaged
      # over the samples. A gene the samples' own fits assign to different
      # owners, the disagreeing samples holding at least `quorum` of the
      # gene's molecules, is contested and owned by both, untouchable in
      # both (owner_margin = "samples", the default;
      # celladmix_contested_genes(model$decisions) lists them); a number
      # above 1 instead contests every gene whose levels in two groups lie
      # within that margin, and 1 keeps one owner per gene. decisions gives
      # one set to use in every sample instead of pooling.
      # Shared programs are combined by celladmix_share_programs() (the
      # union, the closest merged beyond max_programs) and every sample is
      # fitted once more with that set held fixed, under its own decisions,
      # its cells still weighting the programs their own way. A type's own
      # expression is then described alike in every sample, and so is the
      # split of a gene the type does not own between its own expression
      # and admixture, which otherwise varies with each sample's own
      # programs and lowers the agreement between replicates after
      # correction.
      # Sharing over the collection across patients trades one error for
      # another: programs over the collection remove the variation that
      # each patient's own programs add to the types the patients have in
      # common, but let a state found in one patient's programs absorb some
      # admixture in the others; decisions over the collection make a gene
      # owned by one patient's state contested, and so untouchable, in
      # every patient.
      # detect_over sets the samples over which detection is pooled: a pair
      # that no sample of the set detects on its own is tested once on the
      # set's summed evidence (celladmix audits' detection_evidence()), and
      # a pair detected so is fitted in every sample of the set, in each
      # with its own amounts. "sample" keeps each sample's own detection.
      # Pooling is skipped when decisions are given.
      # Further arguments go to every sample's fit (init defaults to each
      # sample's own NMF fit).
      decisions_over <- match.arg(decisions_over)
      programs_over <- match.arg(programs_over)
      detect_over <- match.arg(detect_over)
      fit_margin <- if (identical(owner_margin, "samples")) 1 else as.numeric(owner_margin)
      models <- lapply(self$audits, function(audit) audit$fit_generative(decisions = decisions,
        owner_margin = fit_margin, ...))
      groups <- if (is.null(groups)) stats::setNames(rep("all", length(self$audits)), names(self$audits)) else
        stats::setNames(as.character(unlist(groups)), names(groups))
      missing <- setdiff(names(self$audits), names(groups))
      if (length(missing)) stop("groups must name every sample; missing ", paste(missing, collapse = ", "))
      samples <- names(self$audits)
      # the sets of samples a thing is shared over, by name
      sets <- function(over) switch(over,
        collection = list(all = samples),
        sample = stats::setNames(as.list(samples), samples),
        group = lapply(stats::setNames(sort(unique(groups)), sort(unique(groups))),
          function(g) samples[groups[samples] == g]))
      # pooled detection: the pairs found on each detection set's summed evidence, by sample
      pooled_pairs <- list()
      if (is.null(decisions) && detect_over != "sample") {
        for (members in sets(detect_over)) {
          if (length(members) < 2) next
          found <- .celladmix_pooled_detection(self$audits[members])
          for (s in members) pooled_pairs[[s]] <- found
        }
      }
      # the decisions: one given set, pooled within each set of samples, or each sample's own
      decision_sets <- if (!is.null(decisions)) list(all = samples) else sets(decisions_over)
      by_set <- list()
      set_of <- character()
      for (g in names(decision_sets)) {
        members <- decision_sets[[g]]
        set_decisions <- decisions
        if (is.null(decisions)) {
          set_decisions <- if (length(members) > 1) celladmix_pool_decisions(models[members], profiles = profiles,
            owner_margin = owner_margin, quorum = quorum) else models[[members]]$decisions
          # the pairs pooled detection found, added where the set's decisions lack them
          added <- do.call(rbind, pooled_pairs[intersect(members, names(pooled_pairs))])
          if (!is.null(added) && nrow(added)) {
            have <- paste(set_decisions$pairs$source, set_decisions$pairs$target, sep = "\r")
            k <- paste(added$source, added$target, sep = "\r")
            added <- added[!duplicated(k) & !(k %in% have), , drop = FALSE]
            set_decisions$pairs <- rbind(set_decisions$pairs, added[, names(set_decisions$pairs), drop = FALSE])
          } else added <- NULL
          if (length(members) > 1 || !is.null(added) && nrow(added)) {
            for (s in members) {
              # (the sample's first fit has given its decisions: it is released before the sample is fitted again)
              models[[s]]$release()
              models[s] <- list(NULL)
              models[[s]] <- self$audits[[s]]$fit_generative(decisions = set_decisions, owner_margin = fit_margin, ...)
            }
          }
        }
        by_set[[g]] <- set_decisions
        set_of[members] <- g
      }
      # the programs: shared within each set of samples, then every member refitted with them held fixed
      shared <- list()
      program_sets <- sets(programs_over)
      for (g in names(program_sets)) {
        members <- program_sets[[g]]
        if (length(members) < 2) next
        shared[[g]] <- celladmix_share_programs(models[members], max_programs = max_programs)
        for (s in members) {
          genes <- models[[s]]$genes()
          types <- names(models[[s]]$programs())
          args <- list(...)
          args$init <- lapply(shared[[g]][intersect(names(shared[[g]]), types)], function(P) {
            m <- matrix(0, nrow(P), length(genes), dimnames = list(NULL, genes))
            common <- intersect(genes, colnames(P))
            m[, common] <- P[, common]
            m
          })
          args$update_programs <- FALSE
          models[[s]]$release()         # released before the sample is fitted with the shared programs
          models[s] <- list(NULL)
          models[[s]] <- do.call(self$audits[[s]]$fit_generative,
            c(list(decisions = by_set[[set_of[[s]]]], owner_margin = fit_margin), args))
        }
      }
      pooled <- if (!is.null(decisions) || decisions_over != "sample") {
        if (length(by_set) == 1) by_set[[1]] else by_set
      } else NULL
      CellAdmixCollectionGenerativeModel$new(self, models, pooled, groups = groups, programs = shared)
    }
  )
)

# Pooled detection over several samples' audits: the pairs no sample
# detects, tested once on the samples' summed evidence (the marker molecules
# in exposed target cells against the number expected at the unexposed
# rate, a Poisson test; the exposure-gradient excess summed), with the
# audits' q threshold (Benjamini-Hochberg over the tested pairs) and minimum
# excess. Returns the detected pairs as decision rows: the union of the
# samples' marker pools, the genes strict in every sample, and the samples
# that estimated the pair.
.celladmix_pooled_detection <- function(audits) {
  ev <- lapply(names(audits), function(s) {
    e <- audits[[s]]$detection_evidence()
    if (nrow(e)) e$sample <- rep(s, nrow(e))
    e
  })
  ev <- do.call(rbind, ev)
  empty <- data.frame(source = character(), target = character(), stringsAsFactors = FALSE)
  empty$pool <- list(); empty$strict <- list(); empty$samples <- list()
  if (is.null(ev) || !nrow(ev)) return(empty)
  key <- paste(ev$source, ev$target, sep = "\r")
  found <- unique(key[ev$detected])
  cand <- setdiff(unique(key), found)
  if (!length(cand)) return(empty)
  params <- audits[[1]]$params
  tested <- lapply(cand, function(k) {
    e <- ev[key == k, , drop = FALSE]
    m <- sum(e$markers); expected <- sum(e$expected)
    list(source = e$source[[1]], target = e$target[[1]], excess = sum(e$excess),
      p = if (expected <= 0 || m <= expected) 1 else stats::ppois(m - 1, expected, lower.tail = FALSE),
      pool = Reduce(union, e$pool), strict = Reduce(intersect, e$strict), samples = e$sample)
  })
  q <- stats::p.adjust(vapply(tested, function(t) t$p, 0), "BH")
  keep <- which(q < params$q_thresh & vapply(tested, function(t) t$excess, 0) >= params$min_excess)
  if (!length(keep)) return(empty)
  out <- data.frame(source = vapply(tested[keep], function(t) t$source, ""),
    target = vapply(tested[keep], function(t) t$target, ""), stringsAsFactors = FALSE)
  out$pool <- lapply(tested[keep], function(t) t$pool)
  out$strict <- lapply(tested[keep], function(t) t$strict)
  out$samples <- lapply(tested[keep], function(t) t$samples)
  out
}

#' Per-Sample Generative Models Fitted Alike
#'
#' The generative model of every sample of a collection
#' (`audit$fit_generative()` on a [CellAdmixCollectionAudit]), fitted with
#' one set of decisions (`decisions`, a `celladmix_decisions` object, a list
#' of them by group when the decisions were pooled within groups, NULL when
#' every sample kept its own). `models` holds the
#' per-sample [CellAdmixGenerativeModel] objects; `pairs()`, `induced()`
#' and `close_types()` stack their tables with a `sample` column;
#' `decision_support()` lists, per pair and induced grant of the pooled
#' set, the samples whose own fit made it; `correct()` returns the
#' per-sample corrections as a [CellAdmixCollectionGenerativeCorrection].
#' `groups` records the groups of replicates the decisions were pooled
#' within, and `shared_programs` the programs the samples share (a list by
#' group, or "all" for the whole collection, of lists by type of
#' programs-by-genes matrices; empty when every sample kept its own).
#' @export
CellAdmixCollectionGenerativeModel <- R6::R6Class(
  "CellAdmixCollectionGenerativeModel",
  public = list(
    audit = NULL,
    models = NULL,
    decisions = NULL,
    groups = NULL,
    shared_programs = NULL,

    initialize = function(audit, models, decisions = NULL, groups = NULL, programs = NULL) {
      self$audit <- audit
      self$models <- models
      # the pooled decisions: one set, or a list by group when the samples were pooled in groups
      self$decisions <- decisions
      self$groups <- if (is.null(groups)) stats::setNames(rep("all", length(models)), names(models)) else groups
      # the programs shared within each group of replicates (group -> type -> programs by genes)
      self$shared_programs <- if (is.null(programs)) list() else programs
    },

    print = function(...) {
      cat(sprintf("cellAdmix collection generative model: %d samples (%s), %s\n",
        length(self$models), paste(names(self$models), collapse = ", "),
        if (is.null(self$decisions)) "fitted independently" else "pooled decisions"))
      invisible(self)
    },

    samples = function() names(self$models),

    for_saving = function() {
      # Copy the removals of every sample's model into the R objects, so
      # that saveRDS() stores them with the collection model (see
      # for_saving() of the generative model). Returns the collection model.
      for (s in names(self$models)) self$models[[s]]$for_saving()
      invisible(self)
    },

    pairs = function() {
      .celladmix_stack_samples(lapply(self$models, function(m) m$pairs),
        empty_columns = c("source", "target"))
    },

    induced = function() {
      .celladmix_stack_samples(lapply(self$models, function(m) m$induced),
        empty_columns = c("source", "target", "gene"))
    },

    close_types = function() {
      .celladmix_stack_samples(lapply(self$models, function(m) m$close_types),
        empty_columns = c("type_a", "type_b", "tv_distance"))
    },

    cell_summary = function(...) {
      .celladmix_stack_samples(lapply(self$models, function(m) m$cell_summary(...)))
    },

    decision_sets = function() {
      # The pooled decision sets by group (one, named "all", unless the
      # samples were pooled in groups); empty for independent fits.
      if (is.null(self$decisions)) return(list())
      if (inherits(self$decisions, "celladmix_decisions")) return(list(all = self$decisions))
      self$decisions
    },

    decision_support = function() {
      # Per decision of the pooled sets, the samples whose own fit made it:
      # one row per group, pair and induced grant.
      empty <- data.frame(group = character(), decision = character(), source = character(), target = character(),
        gene = character(), n_samples = integer(), stringsAsFactors = FALSE)
      sets <- self$decision_sets()
      if (!length(sets)) return(empty)
      rows <- list(); samples <- list()
      for (g in names(sets)) {
        pr <- sets[[g]]$pairs; ind <- sets[[g]]$induced
        if (nrow(pr)) {
          rows[[length(rows) + 1]] <- data.frame(group = g, decision = "pair", source = pr$source, target = pr$target,
            gene = NA_character_, n_samples = lengths(pr$samples), stringsAsFactors = FALSE)
          samples <- c(samples, pr$samples)
        }
        if (nrow(ind)) {
          rows[[length(rows) + 1]] <- data.frame(group = g, decision = "induced grant", source = ind$source,
            target = ind$target, gene = ind$gene, n_samples = lengths(ind$samples), stringsAsFactors = FALSE)
          samples <- c(samples, ind$samples)
        }
      }
      if (!length(rows)) return(empty)
      out <- do.call(rbind, rows)
      out$samples <- samples
      rownames(out) <- NULL
      out
    },

    responses = function(targets = NULL, min_cells = 50L, own = "type", cell_area = NULL, ...) {
      # The association test (detect_responses()) in every sample under one
      # design, as one table: per sample, target type, neighboring type and
      # gene the rate per neighbor (contact_rate, molecules of the gene per
      # neighboring cell of the type), its standard error and z, the
      # molecules the type's terms explain and their share, and the call;
      # beside them the dose as the test reports it (n_cells; exposed_fraction,
      # the fraction of the target's cells with at least one such neighbor;
      # mean_neighbors),
      # the removal (removed_fraction, the share of the target's molecules
      # the fit removed as that type's admixture; 0 where the pair was not
      # fitted) and pair_fitted. Every (sample, target, neighboring type,
      # gene) of the design has a row; a row a sample cannot estimate (the
      # target or the neighboring type absent, fewer than min_cells
      # target cells, or no fitted pair into the target) carries NA and a
      # reason. The effect is a within-sample contrast in units of
      # neighbors, which is what a comparison across samples should use. The test runs with the
      # type's pooled own profile as each cell's own expectation (own =
      # "type") rather than the programs of the sample's own fit, which
      # can isolate an exposure-linked state in one sample and not in
      # another and so read one response at different rates. cell_area, a
      # list from sample to the cells' areas named by cell id (e.g. the
      # cell_area column of each dataset's controls()), adds the area term
      # of detect_responses() in every sample; further arguments go to
      # detect_responses().
      all_types <- sort(unique(unlist(lapply(self$models, function(m) {
        colnames(m$type_totals(removed = FALSE)$molecules)
      }))))
      genes <- sort(unique(unlist(lapply(self$models, function(m) m$genes()))))
      targets <- if (is.null(targets)) all_types else as.character(targets)
      frames <- list()
      for (s in names(self$models)) {
        m <- self$models[[s]]
        tt <- m$type_totals(removed = FALSE)
        cs <- m$cell_summary()
        n_cells <- table(cs$cell_type)
        pairs <- m$pairs
        for (t in targets) {
          n <- if (t %in% names(n_cells)) as.integer(n_cells[[t]]) else 0L
          others <- setdiff(all_types, t)
          if (n < min_cells) {
            reason <- if (n == 0) "target absent" else paste("fewer than", min_cells, "target cells")
            frames[[length(frames) + 1]] <- data.frame(sample = s, target = t, source = rep(others, each = length(genes)),
              gene = rep(genes, length(others)), reason = reason, stringsAsFactors = FALSE)
            next
          }
          det <- m$detect_responses(target = t, own = own, verbose = FALSE,
            cell_area = if (is.null(cell_area)) NULL else cell_area[[s]], ...)
          if (is.null(det) || !NROW(det)) {
            frames[[length(frames) + 1]] <- data.frame(sample = s, target = t, source = rep(others, each = length(genes)),
              gene = rep(genes, length(others)), reason = "no fitted pair into the target", stringsAsFactors = FALSE)
            next
          }
          det$sample <- s
          key <- paste(pairs$source, pairs$target)
          det$pair_fitted <- paste(det$source, t) %in% key
          removed <- stats::setNames(pairs$removed_molecules_expected, key)[paste(det$source, t)]
          det$removed_fraction <- ifelse(is.na(removed), 0, removed / max(sum(tt$molecules[, t]), 1))
          det$reason <- NA_character_
          present <- paste(det$source, det$gene)
          absent <- expand.grid(source = others, gene = genes, stringsAsFactors = FALSE)
          absent <- absent[!(paste(absent$source, absent$gene) %in% present), , drop = FALSE]
          frames[[length(frames) + 1]] <- det
          if (nrow(absent)) {
            frames[[length(frames) + 1]] <- data.frame(sample = s, target = t, source = absent$source, gene = absent$gene,
              reason = "neighboring type absent", stringsAsFactors = FALSE)
          }
        }
      }
      if (!length(frames)) return(data.frame())
      cols <- unique(unlist(lapply(frames, names)))
      out <- do.call(rbind, lapply(frames, function(f) { for (c in setdiff(cols, names(f))) f[[c]] <- NA; f[, cols] }))
      front <- c("sample", "target", "source", "gene")
      out <- out[order(out$sample, out$target, out$source, out$gene), c(front, setdiff(cols, front)), drop = FALSE]
      rownames(out) <- NULL
      out
    },

    removed_shares = function(min_molecules = 100) {
      # Per cell type and gene, the share of the gene's molecules removed in
      # every sample (share_<sample>) with the molecules it was measured on
      # (molecules_<sample>); genes below min_molecules in a sample have no
      # share there. The table of one sample's removal against another's.
      out <- NULL
      for (s in names(self$models)) {
        tt <- self$models[[s]]$type_totals()
        rows <- do.call(rbind, lapply(colnames(tt$molecules), function(t) {
          keep <- tt$molecules[, t] >= min_molecules
          df <- data.frame(cell_type = t, gene = rownames(tt$molecules)[keep], stringsAsFactors = FALSE)
          df[[paste0("molecules_", s)]] <- tt$molecules[keep, t]
          df[[paste0("share_", s)]] <- tt$removed[keep, t] / tt$molecules[keep, t]
          df
        }))
        out <- if (is.null(out)) rows else merge(out, rows, by = c("cell_type", "gene"), all = TRUE)
      }
      out <- out[order(out$cell_type, out$gene), , drop = FALSE]
      rownames(out) <- NULL
      out
    },

    divergence = function(min_molecules = 100) {
      # How far the samples' corrections diverge, per cell type and pair of
      # samples: the mean absolute difference of the removed share per gene
      # (weighted by the geometric mean of the gene's molecules in the two
      # samples), the correlation of the removed share across genes, the
      # genes removed in one sample only (share above 0.02 in one and below
      # 0.002 in the other), and the total-variation distance between the
      # two samples' profiles of the type before and after the correction.
      # The correction of replicates should not drive the distance up.
      shares <- self$removed_shares(min_molecules)
      totals <- lapply(self$models, function(m) m$type_totals())
      tv <- function(p, q) 0.5 * sum(abs(p / max(sum(p), 1e-12) - q / max(sum(q), 1e-12)))
      names_ <- names(self$models)
      rows <- list()
      for (i in seq_along(names_)) for (j in seq_along(names_)) {
        if (j <= i) next
        a <- names_[[i]]; b <- names_[[j]]
        for (t in intersect(colnames(totals[[a]]$molecules), colnames(totals[[b]]$molecules))) {
          sub <- shares[shares$cell_type == t & !is.na(shares[[paste0("share_", a)]]) & !is.na(shares[[paste0("share_", b)]]), , drop = FALSE]
          sa <- sub[[paste0("share_", a)]]; sb <- sub[[paste0("share_", b)]]
          w <- sqrt(sub[[paste0("molecules_", a)]] * sub[[paste0("molecules_", b)]])
          genes <- union(rownames(totals[[a]]$molecules), rownames(totals[[b]]$molecules))
          # (a gene that one of the two samples lacks counts as zero there)
          get <- function(m, col) { v <- m[match(genes, rownames(m)), col]; v[is.na(v)] <- 0; v }
          pa <- get(totals[[a]]$molecules, t); pb <- get(totals[[b]]$molecules, t)
          ra <- pa - get(totals[[a]]$removed, t); rb <- pb - get(totals[[b]]$removed, t)
          rows[[length(rows) + 1]] <- data.frame(
            cell_type = t, sample_a = a, sample_b = b, genes = nrow(sub),
            share_difference = if (sum(w) > 0) sum(abs(sa - sb) * w) / sum(w) else NA_real_,
            correlation = if (nrow(sub) > 2 && stats::sd(sa) > 0 && stats::sd(sb) > 0) stats::cor(sa, sb) else NA_real_,
            genes_removed_in_one_only = sum((sa > 0.02 & sb < 0.002) | (sb > 0.02 & sa < 0.002)),
            tv_before = tv(pa, pb), tv_after = tv(ra, rb), stringsAsFactors = FALSE)
        }
      }
      if (!length(rows)) {
        return(data.frame(cell_type = character(), sample_a = character(), sample_b = character(), genes = integer(),
          share_difference = numeric(), correlation = numeric(), genes_removed_in_one_only = integer(),
          tv_before = numeric(), tv_after = numeric(), stringsAsFactors = FALSE))
      }
      out <- do.call(rbind, rows)
      rownames(out) <- NULL
      out
    },

    decision_agreement = function() {
      # How the samples' own decisions agree: per kind (pairs, gene
      # ownership, screened genes), the number made in every sample and in
      # some. For independent fits this is the divergence of the decisions
      # themselves; under pooled decisions the models carry the same ones
      # and decision_support() says which samples made each.
      sets <- function(f) lapply(self$models, function(m) f(m$decisions))
      count <- function(lst) {
        every <- Reduce(intersect, lst); some <- Reduce(union, lst)
        c(length(every), length(setdiff(some, every)))
      }
      pairs <- count(sets(function(d) paste(d$pairs$source, d$pairs$target, sep = "\r")))
      screened <- count(sets(function(d) paste(d$induced$source, d$induced$target, d$induced$gene, sep = "\r")))
      owners <- sets(function(d) d$owners)
      genes <- Reduce(union, lapply(owners, names))
      agree <- vapply(genes, function(g) {
        v <- unique(unlist(lapply(owners, function(o) o[[g]] %||% NA_character_)))
        length(v[!is.na(v)]) <= 1
      }, logical(1))
      data.frame(decision = c("pairs", "gene ownership", "screened genes"),
        in_every_sample = c(pairs[[1]], sum(agree), screened[[1]]),
        in_some_samples = c(pairs[[2]], sum(!agree), screened[[2]]), stringsAsFactors = FALSE)
    },

    correct = function(name = "generative", retain_induced = TRUE) {
      corrections <- lapply(self$models, function(m) m$correct(name = name, retain_induced = retain_induced))
      CellAdmixCollectionGenerativeCorrection$new(self, name, corrections)
    }
  )
)

#' Per-Sample Generative Corrections
#'
#' The generative corrections of every sample of a collection
#' (`correct()` on a [CellAdmixCollectionGenerativeModel]). `counts()`
#' binds the corrected counts with the collection's cell-id convention
#' (`<sample>_<cell_id>`); `counts(sample)` gives one sample with its
#' original ids; `cell_summary()` stacks the per-cell removal summaries
#' and `summary()` gives the molecules removed per sample and label.
#' @export
CellAdmixCollectionGenerativeCorrection <- R6::R6Class(
  "CellAdmixCollectionGenerativeCorrection",
  public = list(
    model = NULL,
    name = NULL,
    corrections = NULL,

    initialize = function(model, name, corrections) {
      self$model <- model
      self$name <- name
      self$corrections <- corrections
    },

    to_sce = function(responses = NULL, by_sample = FALSE) {
      # Every sample's correction as one SingleCellExperiment (cells
      # "<sample>_<cell_id>", the sample in colData), or one per sample with
      # by_sample = TRUE; responses (the table of responses()) is stored with
      # its summary. See celladmix_as_sce().
      celladmix_as_sce(self, responses, by_sample = by_sample)
    },

    print = function(...) {
      cat(sprintf("cellAdmix collection generative correction '%s': %d samples (%s)\n",
        self$name, length(self$corrections), paste(names(self$corrections), collapse = ", ")))
      invisible(self)
    },

    samples = function() names(self$corrections),

    counts = function(sample = NULL) {
      if (!is.null(sample)) {
        return(self$corrections[[sample]]$counts())
      }
      .celladmix_bind_sample_counts(lapply(self$corrections, function(x) x$counts()))
    },

    cell_summary = function() {
      .celladmix_stack_samples(lapply(self$corrections, function(x) x$cell_summary()))
    },

    summary = function() {
      # Molecules removed per sample and label.
      df <- self$cell_summary()
      key <- paste(df$sample, df$label, sep = "\r")
      out <- do.call(rbind, lapply(split(df, key), function(rows) {
        data.frame(sample = rows$sample[[1]], label = rows$label[[1]], cells = nrow(rows),
          molecules = .celladmix_sum_counts(rows$n_molecules_before),
          removed = .celladmix_sum_counts(rows$n_removed),
          stringsAsFactors = FALSE)
      }))
      rownames(out) <- NULL
      out$removed_fraction <- out$removed / pmax(out$molecules, 1)
      out[order(out$sample, out$label), , drop = FALSE]
    }
  )
)

#' Per-Sample Cleanup Reports
#'
#' The [CellAdmixCleanupReport] of every sample, with stacked summaries.
#' `plot_map()` draws, one row per sample, the admixture map before the
#' correction next to the admixture that remains after it, all panels on one
#' color scale; `plot_remaining()` the estimated admixture of each sample's
#' molecules before and after the correction as bars grouped by sample; and
#' `plot_exposure()` each sample's exposure profile before and after the
#' correction, one panel per sample. Each takes `samples` to draw a subset.
#' @export
CellAdmixCollectionCleanupReport <- R6::R6Class(
  "CellAdmixCollectionCleanupReport",
  public = list(
    reports = NULL,
    initialize = function(reports) self$reports <- reports,
    samples = function() names(self$reports),
    summary = function() {
      .celladmix_stack_samples(lapply(self$reports, function(report) report$summary()))
    },
    pairs = function() {
      .celladmix_stack_samples(lapply(self$reports, function(report) report$pairs()))
    },
    plot_map = function(value = c("rate", "molecules"), samples = NULL) {
      .celladmix_require_ggplot2()
      value <- match.arg(value)
      frames <- lapply(private$selected(samples), function(sample) {
        df <- .celladmix_cleanup_map_frame(self$reports[[sample]], value)
        df$sample <- rep(sample, nrow(df))
        df
      })
      .celladmix_plot_pair_maps(do.call(rbind, frames), value,
        subtitle_suffix = ", before and after the correction")
    },
    plot_remaining = function(samples = NULL) {
      # The estimated admixture of each sample's molecules before and after
      # the correction, as bars grouped by sample.
      .celladmix_require_ggplot2()
      frames <- lapply(private$selected(samples), function(sample) {
        report <- self$reports[[sample]]
        df <- report$audit$remaining(list(corrected = report$correction))
        df$sample <- rep(sample, nrow(df))
        df
      })
      .celladmix_plot_remaining(do.call(rbind, frames))
    },
    plot_exposure = function(source = NULL, target = NULL, strict = TRUE, samples = NULL,
                             ncol = NULL) {
      # Each sample's exposure profile before and after the correction, one
      # panel per sample; samples without a detected pair are left out.
      .celladmix_require_ggplot2()
      frames <- lapply(private$selected(samples), function(sample) {
        report <- self$reports[[sample]]
        df <- tryCatch(report$audit$exposure(source, target, correction = report$correction,
          strict = strict), error = function(e) NULL)
        if (!is.null(df)) df$sample <- rep(sample, nrow(df))
        df
      })
      frames <- Filter(Negate(is.null), frames)
      if (!length(frames)) {
        return(.celladmix_empty_plot("No detected admixture pairs"))
      }
      .celladmix_plot_exposure(do.call(rbind, frames), pooled = is.null(source),
        source = source, target = target, ncol = ncol)
    }
  ),
  private = list(
    selected = function(samples) {
      if (is.null(samples)) names(self$reports) else intersect(as.character(samples), names(self$reports))
    }
  )
)

# ---- consensus helpers -------------------------------------------------------

# Molecules removed from a sample per annotated cell type and primary factor
# label: each cell's per-factor molecule counts before the correction (factor
# fractions times molecule count in the fit) minus those after it.
.celladmix_removed_by_type_factor <- function(fit, correction) {
  before <- fit$cell_factors()
  after <- correction$cells()
  annotation <- fit$dataset$annotation(fit$annotation_name, as_vector = TRUE)
  fraction_cols <- grep("^factor_[0-9]+_fraction$", names(before), value = TRUE)
  fraction_cols <- fraction_cols[order(as.integer(sub("^factor_([0-9]+)_fraction$", "\\1", fraction_cols)))]
  mass_before <- as.matrix(before[, fraction_cols, drop = FALSE]) * before$transcript_count
  idx <- match(as.character(before$cell_id), as.character(after$cell_id))
  mass_after <- as.matrix(after[idx, fraction_cols, drop = FALSE]) * after$transcript_count[idx]
  mass_after[is.na(mass_after)] <- 0
  removed <- pmax(mass_before - mass_after, 0)
  type <- as.character(annotation[as.character(before$cell_id)])
  keep <- !is.na(type)
  if (!any(keep)) {
    return(data.frame(cell_type = character(), factor = integer(), removed = numeric(),
      stringsAsFactors = FALSE))
  }
  by_type <- rowsum(removed[keep, , drop = FALSE], type[keep])
  data.frame(
    cell_type = rep(rownames(by_type), ncol(by_type)),
    factor = rep(seq_len(ncol(by_type)), each = nrow(by_type)),
    removed = as.vector(by_type),
    stringsAsFactors = FALSE)
}

# Stack per-sample data frames with a leading `sample` column; empty or
# missing tables are skipped, and the result is an empty data frame with the
# requested columns when nothing remains.
.celladmix_stack_samples <- function(tables, empty_columns = character()) {
  pieces <- lapply(names(tables), function(sample) {
    df <- tables[[sample]]
    if (is.null(df)) {
      return(NULL)
    }
    if (!is.data.frame(df)) {
      # One-row summaries arrive as named lists.
      df <- as.data.frame(df, stringsAsFactors = FALSE)
    }
    if (!nrow(df)) {
      return(NULL)
    }
    df$sample <- rep(sample, nrow(df))
    df[, c("sample", setdiff(names(df), "sample")), drop = FALSE]
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (!length(pieces)) {
    out <- data.frame(sample = character(), stringsAsFactors = FALSE)
    for (column in empty_columns) out[[column]] <- logical(0)
    return(out)
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}


# A fit's gene profiles (factor x gene, gene column names) in raw gene space.
# Weighted least-squares fits store raw-space profiles. The inverse-square-root
# KL variant fits in a feature space where every gene is scaled by a weight
# recorded in the run; dividing by that weight returns the profiles to raw
# space, where profiles of different samples can be compared and averaged.
.celladmix_fit_profiles_raw <- function(fit, h = NULL) {
  run <- fit$run
  h <- as.matrix(h %||% run$h)
  if (is.null(colnames(h))) {
    colnames(h) <- run$genes
  }
  variant <- run$pipeline_options$nmf_variant %||% "ls_nmf"
  weights <- run$nmf_gene_weights
  if (identical(variant, "invsqrt_kl") && length(weights) == ncol(h)) {
    scale <- ifelse(weights > 0, 1 / weights, 0)
    h <- sweep(h, 2, scale, "*")
  }
  rownames(h) <- paste0("F", seq_len(nrow(h)))
  h
}

# Restart stability of given factors within their own sample's fit (the
# fit's matched ownership stability per factor), NA when not recorded.
.celladmix_own_factor_stability <- function(fits, samples, factors) {
  vapply(seq_along(samples), function(i) {
    stability <- fits[[samples[[i]]]]$run$nmf_factor_stability
    k <- as.integer(factors[[i]])
    if (is.null(stability) || is.na(k) || k < 1L || k > length(stability)) NA_real_ else as.numeric(stability[[k]])
  }, numeric(1))
}

# Every persisted restart profile matrix of a fit, in raw gene space.
.celladmix_fit_member_profiles <- function(fit) {
  pool <- .celladmix_ensemble_h(fit$run$path)
  lapply(pool, function(h) .celladmix_fit_profiles_raw(fit, h))
}

# Gene panel shared by all profile matrices; the panels must be identical.
.celladmix_common_genes <- function(profiles) {
  genes <- colnames(profiles[[1]])
  for (h in profiles[-1]) {
    if (!setequal(colnames(h), genes)) {
      missing <- union(setdiff(genes, colnames(h)), setdiff(colnames(h), genes))
      stop("samples do not share one gene panel (", length(missing),
        " genes differ, e.g. ", paste(utils::head(missing, 3), collapse = ", "), ")")
    }
  }
  genes
}

# Weighted median: the midpoint of the lower weighted median (the smallest
# value whose cumulative weight reaches half the total) and the upper one
# (the largest value whose cumulative weight from above reaches half), which
# reduces to the ordinary median for equal weights. The Python binding uses
# the same definition.
.celladmix_weighted_median <- function(x, w) {
  o <- order(x)
  x <- x[o]
  w <- w[o]
  half <- sum(w) / 2
  lower <- x[[which(cumsum(w) >= half)[[1]]]]
  upper <- x[[rev(which(rev(cumsum(rev(w))) >= half))[[1]]]]
  (lower + upper) / 2
}

# Rows rescaled to sum to one.
.celladmix_normalize_profiles <- function(h) {
  sums <- rowSums(h)
  sums[sums <= 0] <- 1
  h / sums
}

# Shared profiles by pooled clustering of every restart of every sample.
# `pools` is a named list (sample) of lists (restart) of raw-space profile
# matrices over common gene columns; `selected` gives each sample's primary
# restart (1-based). The pooled components are clustered by average linkage
# on gene-ownership correlation, cut at `match_min`; a cluster whose
# components come from at least `min_restarts` distinct restarts, of any
# samples, and from at least a share `min_stability` of the restarts of
# some sample, becomes a consensus factor, and the remaining components are
# reported as unreproduced. The consensus profile of a cluster is the
# weighted per-gene median of its unit-sum component profiles (every
# component weighted by its sample's weight, so a program found by more of a
# sample's restarts carries more of that sample's evidence), renormalized to
# unit sum and rescaled to the weighted mean of the original row sums so
# that labeling sees the usual profile scale; the median keeps the profile
# of a loosely agreeing cluster from blurring. Factors are ordered by the number
# of samples covered, then restarts, then profile mass.
.celladmix_consensus_profiles <- function(pools, weights, selected, match_min, min_restarts,
                                          min_stability = 0) {
  genes <- colnames(pools[[1]][[1]])
  blocks <- list()
  meta <- list()
  group <- 0L
  for (sample in names(pools)) {
    for (r in seq_along(pools[[sample]])) {
      h <- pools[[sample]][[r]]
      group <- group + 1L
      blocks[[group]] <- h
      meta[[group]] <- data.frame(sample = sample, restart = r, factor = seq_len(nrow(h)),
        group = group, selected = identical(as.integer(r), as.integer(selected[[sample]])),
        stringsAsFactors = FALSE)
    }
  }
  stacked <- do.call(rbind, blocks)
  components <- do.call(rbind, meta)
  rownames(components) <- NULL
  clustering <- .celladmix_cluster_factors(stacked, components$group, match_min)
  components$cluster <- as.integer(clustering$cluster)
  components$agreement <- as.numeric(clustering$within_correlation)
  row_sums <- rowSums(stacked)
  restarts_total <- vapply(pools, length, integer(1))
  summary <- do.call(rbind, lapply(sort(unique(components$cluster)), function(k) {
    idx <- which(components$cluster == k)
    per_sample <- tapply(components$group[idx], components$sample[idx], function(g) length(unique(g)))
    data.frame(cluster = k,
      samples = length(unique(components$sample[idx])),
      restarts = length(unique(components$group[idx])),
      components = length(idx),
      stability = max(as.numeric(per_sample) / as.numeric(restarts_total[names(per_sample)])),
      agreement = if (length(idx) > 1L) mean(components$agreement[idx], na.rm = TRUE) else NA_real_,
      mass = mean(row_sums[idx]),
      stringsAsFactors = FALSE)
  }))
  summary <- summary[order(-summary$samples, -summary$restarts, -summary$mass), , drop = FALSE]
  reproduced <- summary[summary$restarts >= min_restarts & summary$stability >= min_stability, , drop = FALSE]
  consensus <- matrix(0, nrow(reproduced), length(genes),
    dimnames = list(if (nrow(reproduced)) paste0("F", seq_len(nrow(reproduced))) else NULL, genes))
  normalized <- .celladmix_normalize_profiles(stacked)
  for (i in seq_len(nrow(reproduced))) {
    idx <- which(components$cluster == reproduced$cluster[[i]])
    w <- as.numeric(weights[components$sample[idx]])
    profile <- apply(normalized[idx, , drop = FALSE], 2, .celladmix_weighted_median, w = w)
    profile <- profile / max(sum(profile), .Machine$double.eps)
    consensus[i, ] <- profile * (sum(w * row_sums[idx]) / sum(w))
  }
  lookup <- stats::setNames(seq_len(nrow(reproduced)), reproduced$cluster)
  components$consensus_factor <- unname(lookup[as.character(components$cluster)])
  factors <- data.frame(consensus_factor = seq_len(nrow(reproduced)), cluster = reproduced$cluster,
    samples = reproduced$samples, recurrence = reproduced$samples / length(pools),
    restarts = reproduced$restarts, components = reproduced$components,
    stability = reproduced$stability, agreement = reproduced$agreement,
    stringsAsFactors = FALSE)
  rownames(factors) <- NULL
  unreproduced <- components[is.na(components$consensus_factor), , drop = FALSE]
  rownames(unreproduced) <- NULL
  list(profiles = consensus, components = components, factors = factors,
    unreproduced = unreproduced, restarts_total = restarts_total)
}

# Restart profiles of one sample reordered to the consensus factor index.
# Consensus factors without a counterpart in a restart take the consensus
# profile, so every member is a complete profile set in the shared index.
.celladmix_align_members <- function(pool, consensus, match_min) {
  consensus_norm <- .celladmix_normalize_profiles(consensus)
  lapply(pool, function(h) {
    h <- h[, colnames(consensus), drop = FALSE]
    match <- .celladmix_match_factors(.celladmix_normalize_profiles(h), consensus_norm)
    aligned <- consensus
    for (i in seq_len(nrow(h))) {
      j <- match$match[[i]]
      if (!is.na(j) && is.finite(match$correlation[[i]]) && match$correlation[[i]] >= match_min) {
        aligned[j, ] <- h[i, ]
      }
    }
    aligned
  })
}

# Number of concurrent worker processes for independent jobs that each use
# `per_job` threads, within a total thread budget: `num_threads`, or by
# default the `CELLADMIX_NUM_THREADS` environment variable, or else every
# available core. Jobs run sequentially on Windows, which cannot fork.
.celladmix_parallel_workers <- function(num_threads, per_job, n_jobs) {
  if (identical(.Platform$OS.type, "windows")) {
    return(1L)
  }
  max(1L, min(as.integer(n_jobs), .celladmix_thread_budget(num_threads) %/% max(1L, as.integer(per_job))))
}

# The total number of threads of a collection step: num_threads (at least
# one), or by default the CELLADMIX_NUM_THREADS environment variable, or else
# every available core.
.celladmix_thread_budget <- function(num_threads) {
  budget <- if (!is.null(num_threads) && length(num_threads) && !is.na(num_threads[[1]])) {
    as.integer(num_threads[[1]])
  } else {
    env <- suppressWarnings(as.integer(Sys.getenv("CELLADMIX_NUM_THREADS", NA_character_)))
    if (!is.na(env) && env > 0L) env else parallel::detectCores()
  }
  if (is.na(budget) || budget < 1L) 1L else budget
}

# Run independent jobs, one per element of `items`, in forked worker
# processes (`workers` at a time; in this process when `workers` is 1) and
# return their results as a list named like `items` when those are names.
# An error in any job is raised here with the job's message.
.celladmix_run_jobs <- function(items, fn, workers) {
  if (!length(items)) {
    return(list())
  }
  results <- if (workers <= 1L) {
    lapply(items, fn)
  } else {
    parallel::mclapply(items, function(item) {
      tryCatch(fn(item), error = function(e) e)
    }, mc.cores = workers, mc.preschedule = FALSE)
  }
  failed <- vapply(results, inherits, logical(1), c("error", "try-error"))
  if (any(failed)) {
    first <- results[[which(failed)[[1]]]]
    msg <- if (inherits(first, "error")) conditionMessage(first) else
      conditionMessage(attr(first, "condition"))
    stop("a worker job failed: ", msg, call. = FALSE)
  }
  if (is.character(items)) {
    names(results) <- items
  }
  results
}

# The rule rows applied in one sample under apply_rules = "where_present":
# those whose program is among `carried`, the factors the sample's own
# restarts carry; `member` (one entry per row, or NULL) is subset alongside.
.celladmix_rules_in_sample <- function(rules, member, carried) {
  rows <- as.integer(rules$factor) %in% as.integer(carried)
  list(rules = rules[rows, , drop = FALSE], member = member[rows])
}

# Round-robin interleaving of several lists (a list per sample) into one.
.celladmix_interleave <- function(lists) {
  lists <- lists[vapply(lists, length, integer(1)) > 0]
  if (!length(lists)) return(list())
  out <- list()
  for (i in seq_len(max(vapply(lists, length, integer(1))))) {
    for (items in lists) {
      if (i <= length(items)) out[[length(out) + 1L]] <- items[[i]]
    }
  }
  out
}

# Content hash of shared profiles together with their member pool, so a
# cached fixed-profile run is reused only for the same profiles and members.
.celladmix_profiles_hash <- function(profiles, members = list()) {
  stacked <- if (length(members)) rbind(profiles, do.call(rbind, members)) else profiles
  .celladmix_matrix_hash(stacked)
}

# Short content hash of a numeric matrix, for run ids tied to the profiles.
# The values are rounded to five decimals first, so that floating-point noise
# between two computations of the same consensus does not change the id.
.celladmix_matrix_hash <- function(x) {
  bytes <- as.numeric(serialize(round(as.numeric(x), 5), NULL, ascii = FALSE))
  sprintf("%08x", as.integer(sum(bytes * ((seq_along(bytes) %% 251) + 1)) %% 2147483647))
}

# Pool per-sample position statistics (the tables of
# .celladmix_position_stats, one per sample, in sample order) into one table
# per cell type and factor. Molecule counts are summed. The shares over the
# nucleus are ratios of summed counts over the samples that carry
# nucleus-overlap flags: for the factor over the samples in which the type
# carries it, for the type over all samples with cells of the type. The
# relative distance is the mean over samples weighted by the factor's
# molecule count. Sums of products are accumulated in sample order, so the
# pooled values do not depend on how a language sums a vector.
.celladmix_pool_position_stats <- function(frames) {
  columns <- c("cell_type", "factor", "n_molecules", "nuclear_fraction",
    "type_n_molecules", "type_nuclear_fraction", "relative_distance")
  flagged <- vapply(frames, function(f) isTRUE(attr(f, "has_overlaps_nucleus")), logical(1))
  fold <- function(values) Reduce(`+`, as.numeric(values), 0)
  type_total <- new.env(parent = emptyenv())
  rows <- list()
  for (s in seq_along(frames)) {
    frame <- frames[[s]]
    if (is.null(frame) || !nrow(frame)) next
    frame <- frame[, columns, drop = FALSE]
    frame$cell_type <- as.character(frame$cell_type)
    first <- !duplicated(frame$cell_type)
    for (i in which(first)) {
      type <- frame$cell_type[[i]]
      total <- if (exists(type, envir = type_total, inherits = FALSE)) {
        get(type, envir = type_total)
      } else {
        c(n = 0, nuclear = 0, nuclear_n = 0)
      }
      type_n <- as.numeric(frame$type_n_molecules[[i]])
      share <- as.numeric(frame$type_nuclear_fraction[[i]])
      total[["n"]] <- total[["n"]] + type_n
      if (flagged[[s]] && is.finite(share)) {
        total[["nuclear"]] <- total[["nuclear"]] + round(share * type_n)
        total[["nuclear_n"]] <- total[["nuclear_n"]] + type_n
      }
      assign(type, total, envir = type_total)
    }
    frame$flagged <- flagged[[s]]
    rows[[length(rows) + 1L]] <- frame
  }
  if (!length(rows)) {
    out <- data.frame(cell_type = character(0), factor = integer(0), n_molecules = numeric(0),
      nuclear_fraction = numeric(0), type_n_molecules = numeric(0),
      type_nuclear_fraction = numeric(0), relative_distance = numeric(0), stringsAsFactors = FALSE)
    attr(out, "has_overlaps_nucleus") <- any(flagged)
    return(out)
  }
  stacked <- do.call(rbind, rows)
  key <- paste(stacked$cell_type, as.integer(stacked$factor), sep = "\r")
  groups <- split(seq_len(nrow(stacked)), factor(key, levels = unique(key)))
  pooled <- do.call(rbind, lapply(groups, function(idx) {
    part <- stacked[idx, , drop = FALSE]
    n <- as.numeric(part$n_molecules)
    type <- part$cell_type[[1]]
    total <- get(type, envir = type_total)
    over <- part$flagged & is.finite(part$nuclear_fraction)
    far <- is.finite(part$relative_distance)
    data.frame(
      cell_type = type,
      factor = as.integer(part$factor[[1]]),
      n_molecules = fold(n),
      nuclear_fraction = if (any(over)) {
        fold(round(part$nuclear_fraction[over] * n[over])) / fold(n[over])
      } else NA_real_,
      type_n_molecules = total[["n"]],
      type_nuclear_fraction = if (total[["nuclear_n"]] > 0) {
        total[["nuclear"]] / total[["nuclear_n"]]
      } else NA_real_,
      relative_distance = if (any(far)) {
        fold(part$relative_distance[far] * n[far]) / fold(n[far])
      } else NA_real_,
      stringsAsFactors = FALSE)
  }))
  pooled <- pooled[order(pooled$cell_type, pooled$factor, method = "radix"), , drop = FALSE]
  rownames(pooled) <- NULL
  attr(pooled, "has_overlaps_nucleus") <- any(flagged)
  pooled
}

# Pool per-sample score summaries into one summary per target/source/factor:
# pair counts summed, mean scores pair-weighted, one-sided p-values combined by
# Stouffer's method with weights proportional to sqrt(pairs).
.celladmix_pool_score_summaries <- function(summaries) {
  if (is.null(summaries) || !nrow(summaries)) {
    return(data.frame(target_cell_type = character(), source_cell_type = character(),
      factor = integer(), n_pairs = integer(), mean_score = numeric(),
      p_value = numeric(), neg_log10_p = numeric(), n_samples = integer(),
      stringsAsFactors = FALSE))
  }
  key <- paste(summaries$target_cell_type, summaries$source_cell_type, summaries$factor, sep = "\r")
  has_null <- "mean_null_score" %in% names(summaries)
  pooled <- do.call(rbind, lapply(split(summaries, key), function(rows) {
    n <- as.numeric(rows$n_pairs)
    n[!is.finite(n) | n <= 0] <- 1
    p <- pmin(pmax(as.numeric(rows$p_value), 1e-300), 1 - 1e-16)
    z <- stats::qnorm(1 - p)
    z_pooled <- sum(sqrt(n) * z) / sqrt(sum(n))
    p_pooled <- stats::pnorm(-z_pooled)
    out <- data.frame(
      target_cell_type = rows$target_cell_type[[1]],
      source_cell_type = rows$source_cell_type[[1]],
      factor = as.integer(rows$factor[[1]]),
      n_pairs = sum(as.numeric(rows$n_pairs)),
      mean_score = sum(n * rows$mean_score) / sum(n),
      stringsAsFactors = FALSE)
    if (has_null) {
      out$mean_null_score <- sum(n * rows$mean_null_score) / sum(n)
    }
    out$p_value <- p_pooled
    out$neg_log10_p <- -log10(max(p_pooled, 1e-300))
    out$n_samples <- nrow(rows)
    out
  }))
  rownames(pooled) <- NULL
  pooled[order(pooled$target_cell_type, pooled$source_cell_type, pooled$factor), , drop = FALSE]
}

# Column-bind per-sample sparse count matrices (genes x cells) with sample-
# prefixed cell ids, aligning gene rows by name.
.celladmix_bind_sample_counts <- function(counts_by_sample) {
  genes <- rownames(counts_by_sample[[1]])
  mats <- lapply(names(counts_by_sample), function(sample) {
    m <- counts_by_sample[[sample]]
    if (!setequal(rownames(m), genes)) {
      stop("samples do not share one gene panel")
    }
    m <- m[genes, , drop = FALSE]
    colnames(m) <- paste0(sample, "_", colnames(m))
    m
  })
  do.call(cbind, mats)
}
