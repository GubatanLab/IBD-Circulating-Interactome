# Checkpointed MultiNicheNet 2.x workflow. The input is counts-only SCE data;
# group/celltype/sample identifiers must already be syntactically valid and
# mapped back to readable source labels by the caller's separate dictionary.
# Batch is passed as a DE covariate, never to ComBat_seq. Consequently the
# pseudobulk expression values do not use outcome labels for batch correction.

.mnn_workflow_version <- "2026-10-02.5"

.mnn_abundance_tables <- function(abundance_info) {
  # Keep the exact native tables. Native ggplots capture environments that can
  # retain the input SCE and caller frame; discard them before checkpointing.
  # A separate function scope ensures the native object is not retained as a
  # temporary binding in the workflow's execution environment.
  required <- c("abundance_data", "rel_abundance_df")
  if (!all(required %in% names(abundance_info)) ||
      !all(vapply(abundance_info[required], is.data.frame, logical(1)))) {
    stop("Unexpected native abundance table schema")
  }
  abundance_info[required]
}

.mnn_save_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".mnn-", tmpdir = dirname(path))
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary, compress = FALSE)
  if (file.exists(path)) stop("Refusing to overwrite an existing checkpoint: ", path)
  if (!file.rename(temporary, path)) stop("Could not finalize checkpoint: ", path)
  invisible(path)
}

.mnn_count_signature <- function(counts, supplied = NULL) {
  if (!is.null(supplied)) {
    if (length(supplied) != 1L || is.na(supplied) || !nzchar(supplied)) {
      stop("settings$input_signature must be a nonempty scalar provenance hash")
    }
    return(list(method = "caller_supplied_input_provenance", signature = supplied))
  }
  hash_vector <- function(value) {
    if (!length(value)) return(digest::digest(value, algo = "sha256"))
    starts <- seq.int(1, length(value), by = 1000000)
    hashes <- vapply(starts, function(first) {
      digest::digest(value[first:min(first + 999999, length(value))], algo = "sha256")
    }, character(1))
    digest::digest(list(length = length(value), hashes = hashes), algo = "sha256")
  }
  if (methods::is(counts, "dgCMatrix")) {
    signature <- digest::digest(list(
      dim = dim(counts), p = hash_vector(counts@p),
      i = hash_vector(counts@i), x = hash_vector(counts@x)
    ), algo = "sha256")
  } else if (is.matrix(counts)) {
    signature <- hash_vector(as.vector(counts))
  } else {
    stop("Provide a dgCMatrix or ordinary count matrix; delayed input is not supported")
  }
  list(method = "chunked_count_values_sha256", signature = signature)
}

.mnn_validate_counts <- function(counts) {
  values <- if (methods::is(counts, "dgCMatrix")) counts@x else as.vector(counts)
  if (!length(values)) stop("The counts matrix has no nonzero values")
  for (first in seq.int(1, length(values), by = 1000000)) {
    x <- values[first:min(first + 999999, length(values))]
    if (any(!is.finite(x)) || any(x < 0) || any(abs(x - round(x)) > 1e-8)) {
      stop("Actual raw nonnegative integer counts are required; do not round normalized data")
    }
  }
  if (any(Matrix::colSums(counts) <= 0)) stop("Zero-library cells must be audited before analysis")
  invisible(TRUE)
}

.mnn_design_audit <- function(metadata, covariates, min_cells, contrasts) {
  sample_metadata <- unique(metadata[, c("sample_id", "group", covariates), drop = FALSE])
  if (anyDuplicated(sample_metadata$sample_id)) {
    stop("Group or covariates vary within a sample_id")
  }
  cell_counts <- as.data.frame(table(metadata$sample_id, metadata$celltype),
                              stringsAsFactors = FALSE)
  names(cell_counts) <- c("sample_id", "celltype", "n_cells")
  sample_metadata$group <- factor(sample_metadata$group)
  all_groups <- levels(sample_metadata$group)
  designs <- list()
  audit <- lapply(sort(unique(metadata$celltype)), function(celltype) {
    counts_oi <- cell_counts[cell_counts$celltype == celltype, , drop = FALSE]
    retained <- counts_oi$sample_id[counts_oi$n_cells >= min_cells]
    md <- sample_metadata[match(retained, sample_metadata$sample_id), , drop = FALSE]
    md$group <- factor(md$group, levels = all_groups)
    for (field in covariates) {
      if (is.character(md[[field]]) || is.factor(md[[field]])) {
        md[[field]] <- droplevels(factor(md[[field]]))
      }
    }
    number_by_group <- table(factor(md$group, levels = all_groups))
    reason <- character()
    if (any(number_by_group < 2)) reason <- c(reason, "fewer_than_two_samples_in_a_group")
    if (nrow(md) && any(!stats::complete.cases(md))) reason <- c(reason, "missing_covariate")
    constants <- covariates[vapply(covariates, function(x) {
      length(unique(md[[x]][!is.na(md[[x]])])) < 2L
    }, logical(1))]
    # A constant nuisance term adds no information in this cell type. Omit it
    # explicitly; variable but collinear terms must remain and fail the audit.
    covariates_used <- setdiff(covariates, constants)
    rank <- n_parameters <- residual_df <- NA_integer_
    model_error <- NA_character_
    design <- NULL
    if (!length(reason)) {
      result <- tryCatch({
        design <- stats::model.matrix(stats::reformulate(c("group", covariates_used), intercept = FALSE), md)
        colnames(design)[seq_along(all_groups)] <- all_groups
        rownames(design) <- md$sample_id
        contrast_matrix <- limma::makeContrasts(contrasts = contrasts, levels = design)
        rank <- qr(design)$rank
        n_parameters <- ncol(design)
        residual_df <- nrow(design) - rank
        if (rank < n_parameters) reason <- c(reason, "rank_deficient_design")
        if (residual_df <= 0) reason <- c(reason, "no_residual_degrees_of_freedom")
        list(design = design, contrasts = contrast_matrix, metadata = md, covariates_used = covariates_used)
      }, error = function(e) e)
      if (inherits(result, "error")) {
        reason <- c(reason, "design_construction_error")
        model_error <- conditionMessage(result)
      } else {
        designs[[celltype]] <<- result
      }
    }
    data.frame(
      celltype = celltype, n_samples = length(retained),
      samples_per_group = paste(names(number_by_group), as.integer(number_by_group), sep = "=", collapse = ";"),
      min_samples_per_group = if (length(number_by_group)) min(number_by_group) else 0L,
      design_rank = rank, n_parameters = n_parameters, residual_df = residual_df,
      estimable = !length(reason), reason = paste(reason, collapse = " | "),
      error = model_error, covariates = paste(covariates, collapse = ";"),
      covariates_used = paste(covariates_used, collapse = ";"),
      constant_covariates_omitted = paste(constants, collapse = ";"),
      stringsAsFactors = FALSE
    )
  })
  list(audit = dplyr::bind_rows(audit), designs = designs, cell_counts = cell_counts,
       sample_metadata = sample_metadata)
}

.mnn_empty_de <- function() tibble::tibble(
  gene = character(), cluster_id = character(), logFC = double(),
  p_val = double(), p_adj = double(), contrast = character()
)

.mnn_empty_activities <- function() list(
  ligand_activities = tibble::tibble(
    ligand = character(), activity = double(), contrast = character(), target = character(),
    direction_regulation = character(), ligand_target_weight = double(),
    receiver = character(), activity_scaled = double()
  ),
  de_genes_df = tibble::tibble(
    gene = character(), receiver = character(), logFC = double(),
    p_val = double(), p_adj = double(), contrast = character()
  )
)

.mnn_empty_prioritization <- function() list(
  group_prioritization_tbl = tibble::tibble(
    contrast = character(), group = character(), sender = character(), receiver = character(),
    ligand = character(), receptor = character(), lr_interaction = character(), id = character(),
    scaled_lfc_ligand = double(), scaled_p_val_ligand_adapted = double(),
    scaled_lfc_receptor = double(), scaled_p_val_receptor_adapted = double(),
    max_scaled_activity = double(), scaled_pb_ligand = double(), scaled_pb_receptor = double(),
    fraction_expressing_ligand_receptor = double(), prioritization_score = double(), top_group = character()
  ),
  sample_prioritization_tbl = tibble::tibble(
    sample = character(), group = character(), sender = character(), receiver = character(),
    ligand = character(), receptor = character(), lr_interaction = character(), id = character(),
    avg_ligand = double(), avg_receptor = double(), ligand_receptor_prod = double(),
    fraction_ligand = double(), fraction_receptor = double(), ligand_receptor_fraction_prod = double(),
    pb_ligand = double(), pb_receptor = double(), ligand_receptor_pb_prod = double(),
    scaled_LR_prod = double(), scaled_LR_frac = double(), scaled_LR_pb_prod = double(),
    prioritization_score = double(), n_cells_sender = integer(), n_cells_receiver = integer(),
    keep_sender = integer(), keep_receiver = integer(), keep_sender_receiver = character()
  ),
  ligand_activities_target_de_tbl = tibble::tibble(
    contrast = character(), receiver = character(), ligand = character(), activity = double(),
    activity_scaled = double(), target = character(), ligand_target_weight = double(),
    logFC = double(), p_val = double(), p_val_adj = double(), direction_regulation = character()
  ),
  group_prioritization_table_source = tibble::tibble()
)

.mnn_expression_samples <- function(expression_info, grouping_tbl, min_cells) {
  info <- expression_info$sender_receiver_info
  x <- dplyr::inner_join(info$avg_df, info$frq_df)
  x <- dplyr::inner_join(x, info$pb_df)
  x <- dplyr::inner_join(x, grouping_tbl, by = "sample")
  x <- dplyr::left_join(x, expression_info$abundance_data_receiver)
  x <- dplyr::left_join(x, expression_info$abundance_data_sender)
  x$lr_interaction <- paste(x$ligand, x$receptor, sep = "_")
  x$id <- paste(x$lr_interaction, x$sender, x$receiver, sep = "_")
  x$prioritization_score <- NA_real_
  z <- function(values) {
    # Match the installed native sample-export behavior, including constant vectors.
    nichenetr::scaling_zscore(values)
  }
  x <- dplyr::group_by(x, .data$id)
  x <- dplyr::mutate(x, scaled_LR_prod = z(.data$ligand_receptor_prod),
                     scaled_LR_frac = z(.data$ligand_receptor_fraction_prod),
                     scaled_LR_pb_prod = z(.data$ligand_receptor_pb_prod))
  x <- dplyr::ungroup(x)
  x$n_cells_sender[is.na(x$n_cells_sender)] <- 0L
  x$n_cells_receiver[is.na(x$n_cells_receiver)] <- 0L
  x$keep_sender <- as.integer(x$n_cells_sender >= min_cells)
  x$keep_receiver <- as.integer(x$n_cells_receiver >= min_cells)
  x$keep_sender_receiver <- ifelse(x$keep_sender & x$keep_receiver, "Sender & Receiver present",
    ifelse(x$keep_sender, "Receiver absent", ifelse(x$keep_receiver, "Sender absent", "Sender & Receiver absent")))
  x
}

.mnn_compact_fractions <- function(sce, md, settings, lr_network, stage, abundance_info) {
  lr_genes <- union(lr_network$ligand, lr_network$receptor)
  celltypes <- sort(unique(md$celltype))
  pieces <- lapply(celltypes, function(celltype) stage(paste0("02_fraction_", celltype), {
    abundance <- abundance_info$abundance_data
    if (!any(abundance$n[abundance$celltype_id == celltype] >= settings$min_cells)) {
      list(frq_df = tibble::tibble(), frq_df_group = tibble::tibble(),
           expressed_df = tibble::tibble(celltype = celltype, gene = rownames(sce), expressed = FALSE))
    } else {
      result <- multinichenetr::get_frac_exprs(
        sce[, md$celltype == celltype], sample_id = "sample_id", group_id = "group",
        celltype_id = "celltype", batches = NA, min_cells = settings$min_cells,
        fraction_cutoff = settings$fraction_cutoff, min_sample_prop = settings$min_sample_prop)
      result$frq_df <- result$frq_df[result$frq_df$gene %in% lr_genes, , drop = FALSE]
      result$frq_df_group <- result$frq_df_group[result$frq_df_group$gene %in% lr_genes, , drop = FALSE]
      result
    }
  }))
  result <- lapply(c("frq_df", "frq_df_group", "expressed_df"), function(name) {
    dplyr::bind_rows(lapply(pieces, `[[`, name))
  })
  names(result) <- c("frq_df", "frq_df_group", "expressed_df")
  # Official whole-cohort calcExprFreqs includes absent sample/type entries as
  # zero. Add those LR-only rows after blockwise calculation to match exactly.
  missing <- abundance_info$abundance_data
  missing <- missing[missing$n == 0 & missing$celltype_id %in% result$frq_df$celltype, , drop = FALSE]
  if (nrow(missing)) {
    genes <- intersect(rownames(sce), lr_genes)
    padding <- dplyr::bind_rows(lapply(seq_len(nrow(missing)), function(i) {
      tibble::tibble(gene = genes, sample = as.character(missing$sample_id[i]),
        fraction_sample = 0, celltype = as.character(missing$celltype_id[i]),
        group = as.character(missing$group_id[i]), expressed_sample = FALSE)
    }))
    result$frq_df <- dplyr::bind_rows(result$frq_df, padding)
  }
  result
}

.mnn_compact_expression <- function(sce, md, settings, lr_network, stage,
                                    abundance_info, frq_list, communicators) {
  lr_genes <- union(lr_network$ligand, lr_network$receptor)
  # Center factors over the same complete SCE used by the official workflow.
  # Per-type normalization must not recenter those factors.
  normalization_sce <- scater::computeLibraryFactors(sce)
  factors <- SingleCellExperiment::sizeFactors(normalization_sce)
  rm(normalization_sce)
  celltypes <- sort(unique(md$celltype))
  pieces <- lapply(celltypes, function(celltype) stage(paste0("03_expression_", celltype), {
    selected <- which(md$celltype == celltype)
    sce_oi <- sce[, selected]
    sce_oi <- scater::logNormCounts(sce_oi, size.factors = factors[selected], center.size.factors = FALSE)
    result <- multinichenetr::get_avg_pb_exprs(sce_oi, sample_id = "sample_id",
      group_id = "group", celltype_id = "celltype", batches = NA, min_cells = settings$min_cells)
    lapply(result, function(x) x[x$gene %in% lr_genes, , drop = FALSE])
  }))
  celltype_info <- lapply(c("avg_df", "pb_df", "avg_df_group", "pb_df_group"), function(name) {
    dplyr::bind_rows(lapply(pieces, `[[`, name))
  })
  names(celltype_info) <- c("avg_df", "pb_df", "avg_df_group", "pb_df_group")
  celltype_info$frq_df <- frq_list$frq_df
  celltype_info$frq_df_group <- frq_list$frq_df_group
  celltype_info$rel_abundance_df <- abundance_info$rel_abundance_df
  sender <- multinichenetr::process_info_to_ic(celltype_info, "sender", lr_network)
  receiver <- multinichenetr::process_info_to_ic(celltype_info, "receiver", lr_network)
  sender_group <- sender
  receiver_group <- receiver
  for (name in c("avg_df", "frq_df", "pb_df")) {
    sender_group[[name]] <- sender_group[[name]][FALSE, ]
    receiver_group[[name]] <- receiver_group[[name]][FALSE, ]
  }
  group_info <- multinichenetr::combine_sender_receiver_info_ic(sender_group, receiver_group,
    senders_oi = communicators, receivers_oi = communicators, lr_network = lr_network)
  list(celltype_info = celltype_info, sender_info_ic = sender, receiver_info_ic = receiver,
       sender_receiver_info = group_info,
       abundance_data_sender = multinichenetr::process_abund_info(abundance_info$abundance_data, "sender"),
       abundance_data_receiver = multinichenetr::process_abund_info(abundance_info$abundance_data, "receiver"))
}

.mnn_compact_prevalence <- function(expression_info, grouping_tbl, fraction_cutoff) {
  group_pairs <- expression_info$sender_receiver_info$frq_df_group
  keys <- dplyr::distinct(group_pairs[, c("sender", "receiver", "ligand", "receptor")])
  if (!nrow(keys)) return(tibble::tibble(group = character(), sender = character(), receiver = character(),
    ligand = character(), receptor = character(), fraction_expressing_ligand_receptor = double()))
  types <- sort(union(keys$sender, keys$receiver))
  genes <- sort(union(keys$ligand, keys$receptor))
  samples <- as.character(grouping_tbl$sample)
  frq <- expression_info$celltype_info$frq_df
  frq <- frq[frq$celltype %in% types & frq$gene %in% genes, , drop = FALSE]
  detectable <- array(FALSE, dim = c(length(genes), length(types), length(samples)))
  indices <- cbind(match(frq$gene, genes), match(frq$celltype, types), match(frq$sample, samples))
  stopifnot(!anyNA(indices))
  detectable[indices] <- frq$fraction_sample > fraction_cutoff
  pairs <- unique(keys[, c("ligand", "receptor")])
  type_pairs <- expand.grid(sender = types, receiver = types, stringsAsFactors = FALSE)
  results <- lapply(unique(as.character(grouping_tbl$group)), function(group) {
    selection <- which(as.character(grouping_tbl$group) == group)
    dplyr::bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
      left <- matrix(detectable[match(pairs$ligand[i], genes), , selection, drop = FALSE], nrow = length(types))
      right <- matrix(detectable[match(pairs$receptor[i], genes), , selection, drop = FALSE], nrow = length(types))
      proportion <- tcrossprod(left, right) / length(selection)
      data.frame(group = group, type_pairs, ligand = pairs$ligand[i], receptor = pairs$receptor[i],
                 fraction_expressing_ligand_receptor = as.vector(proportion), stringsAsFactors = FALSE)
    }))
  })
  dplyr::semi_join(dplyr::bind_rows(results), keys, by = c("sender", "receiver", "ligand", "receptor"))
}

.mnn_group_scoring_function <- function(prevalence) {
  # Use the installed scoring function unchanged except for replacing its
  # sample-expansion prevalence reduction with its algebraically identical
  # precomputed table and deferring sample-table construction. All global
  # ranking/scaling, activity and six-criterion score code remains untouched.
  scoring <- multinichenetr::generate_prioritization_tables
  statements <- as.list(body(scoring))
  is_assignment <- vapply(statements, function(x) is.call(x) &&
    as.character(x[[1]]) %in% c("=", "<-"), logical(1))
  lhs <- vapply(seq_along(statements), function(i) {
    if (is_assignment[i]) paste(deparse(statements[[i]][[2]]), collapse = "") else ""
  }, character(1))
  prevalence_index <- which(lhs == "ligand_receptor_expressed_prioritization")
  sample_indices <- which(startsWith(lhs, "sample_prioritization_tbl"))
  if (length(prevalence_index) != 1L || length(sample_indices) < 8L) {
    stop("Installed MultiNicheNet scoring structure changed; compact adapter needs review")
  }
  statements[[prevalence_index]] <- quote(ligand_receptor_expressed_prioritization <- .mnn_precomputed_prevalence)
  statements[[sample_indices[1]]] <- quote(sample_prioritization_tbl <- tibble::tibble())
  statements <- statements[-sample_indices[-1]]
  body(scoring) <- as.call(statements)
  environment(scoring) <- list2env(list(.mnn_precomputed_prevalence = prevalence),
                                  parent = environment(multinichenetr::generate_prioritization_tables))
  scoring
}

.mnn_selected_sample_info <- function(expression_info, selected) {
  result <- expression_info$sender_receiver_info
  metrics <- list(avg_df = c("avg_ligand", "avg_receptor", "ligand_receptor_prod"),
                  frq_df = c("fraction_ligand", "fraction_receptor", "ligand_receptor_fraction_prod"),
                  pb_df = c("pb_ligand", "pb_receptor", "ligand_receptor_pb_prod"))
  selected <- dplyr::distinct(selected[, c("sender", "receiver", "ligand", "receptor")])
  for (name in names(metrics)) {
    left <- expression_info$sender_info_ic[[name]]
    right <- expression_info$receiver_info_ic[[name]]
    # Keep the exact official output schema, omitting auxiliary per-gene flags.
    left <- left[, c("sample", "sender", "ligand", metrics[[name]][1])]
    right <- right[, c("sample", "receiver", "receptor", metrics[[name]][2])]
    joined <- dplyr::inner_join(selected, left, by = c("sender", "ligand"))
    joined <- dplyr::inner_join(joined, right, by = c("sample", "receiver", "receptor"))
    joined[[metrics[[name]][3]]] <- joined[[metrics[[name]][1]]] * joined[[metrics[[name]][2]]]
    result[[name]] <- dplyr::distinct(joined)
  }
  result
}

# Materialize native patient measurements for arbitrary chosen edges, without
# changing their globally calculated prioritization scores. Exposed so export
# code can request an additional deterministic selection if its tie rules differ.
mnn_materialize_native_samples <- function(output, selected, min_cells = NULL) {
  if (is.null(min_cells)) min_cells <- output$provenance$settings$min_cells
  expression_info <- if (!is.null(output$sender_info_ic)) output else list(
    celltype_info = output$celltype_info,
    sender_info_ic = output$compact_expression$sender_info_ic,
    receiver_info_ic = output$compact_expression$receiver_info_ic,
    sender_receiver_info = output$sender_receiver_info,
    abundance_data_sender = output$abundance_data_sender,
    abundance_data_receiver = output$abundance_data_receiver)
  if (is.null(expression_info$sender_info_ic) || is.null(expression_info$receiver_info_ic)) {
    stop("Native materialization requires compact_expression retained in the output")
  }
  expression_info$sender_receiver_info <- .mnn_selected_sample_info(expression_info, selected)
  values <- .mnn_expression_samples(expression_info, output$grouping_tbl, min_cells)
  values$prioritization_score <- NULL
  scores <- dplyr::distinct(output$prioritization_tables$group_prioritization_tbl[,
    c("group", "sender", "receiver", "ligand", "receptor", "prioritization_score")])
  dplyr::left_join(values, scores, by = c("group", "sender", "receiver", "ligand", "receptor"))
}

run_mnn_workflow <- function(sce, lr_network, ligand_target_matrix, contrast_tbl,
                             contrasts_oi, out_dir, covariates = NA, settings = list()) {
  required_packages <- c("multinichenetr", "nichenetr", "muscat", "edgeR",
                         "SingleCellExperiment", "SummarizedExperiment", "Matrix",
                         "dplyr", "tibble", "digest", "limma", "scater")
  for (package in required_packages) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Missing package: ", package)
  }
  defaults <- list(min_cells = 10, fraction_cutoff = 0.05, min_sample_prop = 0.5,
                   logFC_threshold = 0.5, p_val_threshold = 0.05, p_val_adj = FALSE,
                   top_n_target = 250, n.cores = 1, seed = 20261002,
                   top_n = c(50, 100, 250, 1000), compact = TRUE,
                   sample_top_n = 1000, input_signature = NULL)
  unknown <- setdiff(names(settings), names(defaults))
  if (length(unknown)) stop("Unknown settings: ", paste(unknown, collapse = ", "))
  settings <- utils::modifyList(defaults, settings)
  settings$min_cells <- as.numeric(settings$min_cells)
  settings$top_n_target <- as.numeric(settings$top_n_target)
  settings$n.cores <- as.numeric(settings$n.cores)
  stopifnot(settings$min_cells >= 1, settings$fraction_cutoff > 0,
            settings$fraction_cutoff <= 1, settings$min_sample_prop > 0,
            settings$min_sample_prop <= 1, settings$n.cores >= 1,
            settings$logFC_threshold > 0, settings$p_val_threshold > 0,
            settings$p_val_threshold <= 1, is.logical(settings$p_val_adj))
  stopifnot(length(settings$compact) == 1L, is.logical(settings$compact), !is.na(settings$compact),
            settings$sample_top_n >= max(settings$top_n), all(settings$top_n > 0))
  if (!methods::is(sce, "SingleCellExperiment")) stop("sce must be SingleCellExperiment")
  if (!"counts" %in% SummarizedExperiment::assayNames(sce)) stop("sce has no counts assay")
  if (anyDuplicated(rownames(sce)) || anyDuplicated(colnames(sce))) stop("Duplicate genes or cells")
  if (is.null(rownames(sce)) || is.null(colnames(sce))) stop("Gene and cell identifiers are required")
  covariates <- unique(as.character(covariates[!is.na(covariates)]))
  fields <- c("sample_id", "celltype", "group", covariates)
  if (!all(fields %in% colnames(SummarizedExperiment::colData(sce)))) stop("Missing required metadata columns")
  if (any(make.names(fields) != fields)) stop("Metadata column names must be syntactically valid")
  md <- as.data.frame(SummarizedExperiment::colData(sce))[, fields, drop = FALSE]
  for (field in c("sample_id", "celltype", "group")) {
    md[[field]] <- as.character(md[[field]])
    if (anyNA(md[[field]]) || any(!nzchar(md[[field]])) ||
        any(make.names(unique(md[[field]])) != unique(md[[field]]))) {
      stop("Use nonmissing, syntactically valid identifiers in ", field,
           "; keep readable labels in a separate dictionary")
    }
  }
  if (!nrow(md) || length(unique(md$group)) < 2) stop("At least two nonempty groups are required")
  for (field in covariates) {
    if (is.character(md[[field]]) || is.factor(md[[field]])) md[[field]] <- droplevels(factor(md[[field]]))
  }
  md$group <- factor(md$group, levels = sort(unique(md$group)))
  SummarizedExperiment::colData(sce) <- S4Vectors::DataFrame(md, row.names = colnames(sce))
  if (!is.data.frame(contrast_tbl) || !all(c("contrast", "group") %in% names(contrast_tbl))) stop("Invalid contrast_tbl")
  if (length(contrasts_oi) != 1L || !is.character(contrasts_oi)) stop("contrasts_oi must be one quoted contrast string")
  contrast_names <- gsub("^'|'$", "", strsplit(contrasts_oi, ",", fixed = TRUE)[[1]])
  if (any(grepl("[[:space:]]", contrasts_oi)) || !setequal(contrast_names, contrast_tbl$contrast)) stop("Contrast string/table mismatch")
  if (!all(contrast_tbl$group %in% md$group)) stop("contrast_tbl refers to an absent group")
  lr_network <- dplyr::distinct(tibble::as_tibble(lr_network[, c("ligand", "receptor")]))
  if (!is.matrix(ligand_target_matrix) || anyDuplicated(rownames(ligand_target_matrix)) ||
      anyDuplicated(colnames(ligand_target_matrix))) stop("Invalid or duplicate ligand-target matrix identifiers")
  if (!all(lr_network$ligand %in% colnames(ligand_target_matrix))) stop("LR ligands missing from ligand-target matrix")
  counts <- SummarizedExperiment::assay(sce, "counts")
  .mnn_validate_counts(counts)
  count_identity <- .mnn_count_signature(counts, settings$input_signature)
  versions <- vapply(required_packages, function(x) as.character(utils::packageVersion(x)), character(1))
  signature <- digest::digest(list(version = .mnn_workflow_version, packages = versions,
    count_identity = count_identity, genes = rownames(sce), cells = colnames(sce),
    metadata = md, lr = lr_network, target_matrix = digest::digest(ligand_target_matrix, algo = "sha256"),
    contrasts_oi = contrasts_oi, contrast_tbl = contrast_tbl, covariates = covariates,
    settings = settings), algo = "sha256")
  rm(counts)
  checkpoint_dir <- file.path(out_dir, "checkpoints", signature)
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  final_file <- file.path(checkpoint_dir, "multinichenet_output.rds")
  if (file.exists(final_file)) {
    message("Reusing completed MultiNicheNet workflow: ", signature)
    return(readRDS(final_file))
  }
  warning_log <- list()
  stage <- function(name, expression) {
    path <- file.path(checkpoint_dir, paste0(name, ".rds"))
    if (file.exists(path)) {
      message("Reusing stage ", name)
      saved <- readRDS(path)
      warning_log[[name]] <<- saved$warnings
      return(saved$value)
    }
    message("Running stage ", name)
    stage_warnings <- character()
    value <- withCallingHandlers(force(expression), warning = function(w) {
      stage_warnings <<- unique(c(stage_warnings, conditionMessage(w)))
    })
    .mnn_save_rds(list(value = value, warnings = stage_warnings, signature = signature), path)
    warning_log[[name]] <<- stage_warnings
    value
  }
  set.seed(settings$seed)
  design_info <- stage("00_design_audit", .mnn_design_audit(md, covariates, settings$min_cells, contrast_names))
  celltypes <- sort(unique(md$celltype))
  grouping_tbl <- unique(md[, c("sample_id", "group"), drop = FALSE])
  names(grouping_tbl) <- c("sample", "group")
  grouping_tbl <- tibble::as_tibble(grouping_tbl)
  abundance_info <- .mnn_abundance_tables(stage("01_abundance", .mnn_abundance_tables(multinichenetr::get_abundance_info(
    sce, sample_id = "sample_id", group_id = "group", celltype_id = "celltype",
    min_cells = settings$min_cells, senders_oi = celltypes, receivers_oi = celltypes, batches = NA))))
  frq_list <- stage("02_gene_expression_filter", if (settings$compact) {
    .mnn_compact_fractions(sce, md, settings, lr_network, stage, abundance_info)
  } else multinichenetr::get_frac_exprs(
    sce, sample_id = "sample_id", group_id = "group", celltype_id = "celltype", batches = NA,
    min_cells = settings$min_cells, fraction_cutoff = settings$fraction_cutoff,
    min_sample_prop = settings$min_sample_prop))
  expressed_genes <- unique(frq_list$expressed_df$gene[frq_list$expressed_df$expressed %in% TRUE])
  if (!length(expressed_genes)) stop("No genes pass the prespecified expression threshold")
  sce <- sce[intersect(rownames(sce), expressed_genes), ]
  expression_info <- stage("03_expression", if (settings$compact) {
    .mnn_compact_expression(sce, md, settings, lr_network, stage, abundance_info,
      frq_list, design_info$audit$celltype[design_info$audit$estimable])
  } else multinichenetr::process_abundance_expression_info(
    sce, sample_id = "sample_id", group_id = "group", celltype_id = "celltype",
    min_cells = settings$min_cells, senders_oi = celltypes, receivers_oi = celltypes,
    lr_network = lr_network, batches = NA, frq_list = frq_list, abundance_info = abundance_info))
  design_audit <- design_info$audit
  design_audit$de_status <- ifelse(design_audit$estimable, "pending", "not_estimable")
  design_audit$de_error <- NA_character_
  de_tables <- list()
  for (celltype in design_audit$celltype[design_audit$estimable]) {
    entry <- which(design_audit$celltype == celltype)
    result <- stage(paste0("04_DE_", celltype), {
      retained <- design_info$designs[[celltype]]$metadata$sample_id
      covariates_used <- design_info$designs[[celltype]]$covariates_used
      select <- md$celltype == celltype & md$sample_id %in% retained
      sce_oi <- sce[, select]
      for (field in covariates) {
        if (is.factor(SummarizedExperiment::colData(sce_oi)[[field]])) {
          SummarizedExperiment::colData(sce_oi)[[field]] <- droplevels(SummarizedExperiment::colData(sce_oi)[[field]])
        }
      }
      tryCatch({
        official <- multinichenetr::perform_muscat_de_analysis(
          sce_oi, sample_id = "sample_id", celltype_id = "celltype", group_id = "group",
          batches = NA, covariates = if (length(covariates_used)) covariates_used else NA,
          contrasts = contrasts_oi, expressed_df = frq_list$expressed_df,
          assay_oi_pb = "counts", fun_oi_pb = "sum", de_method_oi = "edgeR",
          min_cells = settings$min_cells)
        list(table = official$de_output_tidy,
             status = if (nrow(official$de_output_tidy)) "tested" else "empty_DE_result", error = NA_character_)
      }, error = function(e) list(table = .mnn_empty_de(), status = "DE_error", error = conditionMessage(e)))
    })
    design_audit$de_status[entry] <- result$status
    design_audit$de_error[entry] <- result$error
    de_tables[[celltype]] <- result$table
  }
  celltype_de <- dplyr::bind_rows(c(list(.mnn_empty_de()), de_tables))
  tested_celltypes <- unique(celltype_de$cluster_id)
  sender_receiver_de <- stage("05_sender_receiver_DE", {
    if (!length(tested_celltypes)) tibble::tibble() else multinichenetr::combine_sender_receiver_de(
      sender_de = celltype_de, receiver_de = celltype_de, senders_oi = tested_celltypes,
      receivers_oi = tested_celltypes, lr_network = lr_network)
  })
  target_set_audit <- dplyr::bind_rows(lapply(tested_celltypes, function(celltype) {
    dplyr::bind_rows(lapply(contrast_names, function(contrast) {
      x <- celltype_de[celltype_de$cluster_id == celltype & celltype_de$contrast == contrast, , drop = FALSE]
      x <- x[x$gene %in% rownames(ligand_target_matrix), , drop = FALSE]
      p <- if (settings$p_val_adj) x$p_adj else x$p_val
      n_up <- sum(is.finite(p) & p <= settings$p_val_threshold & x$logFC >= settings$logFC_threshold, na.rm = TRUE)
      n_down <- sum(is.finite(p) & p <= settings$p_val_threshold & x$logFC <= -settings$logFC_threshold, na.rm = TRUE)
      data.frame(receiver = celltype, contrast = contrast, background_genes = nrow(x),
                 n_up = n_up, n_down = n_down, up_activity_supported = n_up > 0 && n_up < nrow(x),
                 stringsAsFactors = FALSE)
    }))
  }))
  activities <- stage("06_ligand_activities", {
    if (!length(tested_celltypes)) .mnn_empty_activities() else {
      multinichenetr::get_ligand_activities_targets_DEgenes(
        receiver_de = celltype_de, receivers_oi = tested_celltypes,
        ligand_target_matrix = ligand_target_matrix, logFC_threshold = settings$logFC_threshold,
        p_val_threshold = settings$p_val_threshold, p_val_adj = settings$p_val_adj,
        top_n_target = settings$top_n_target, verbose = TRUE, n.cores = settings$n.cores)
    }
  })
  prioritization_tables <- stage("07_prioritization", {
    valid_up <- activities$ligand_activities[
      activities$ligand_activities$direction_regulation == "up" &
      is.finite(activities$ligand_activities$activity) &
      is.finite(activities$ligand_activities$activity_scaled), , drop = FALSE]
    if (!nrow(sender_receiver_de) || !nrow(valid_up)) {
      tables <- .mnn_empty_prioritization()
      if (!settings$compact) tables$sample_prioritization_tbl <- .mnn_expression_samples(expression_info, grouping_tbl, settings$min_cells)
      tables
    } else {
      scorer <- if (settings$compact) .mnn_group_scoring_function(
        .mnn_compact_prevalence(expression_info, grouping_tbl, settings$fraction_cutoff)) else
        multinichenetr::generate_prioritization_tables
      tables <- scorer(
        sender_receiver_info = expression_info$sender_receiver_info, sender_receiver_de = sender_receiver_de,
        ligand_activities_targets_DEgenes = activities, contrast_tbl = contrast_tbl,
        sender_receiver_tbl = dplyr::distinct(sender_receiver_de[, c("sender", "receiver")]),
        grouping_tbl = grouping_tbl, scenario = "regular", fraction_cutoff = settings$fraction_cutoff,
        abundance_data_receiver = expression_info$abundance_data_receiver,
        abundance_data_sender = expression_info$abundance_data_sender, ligand_activity_down = FALSE)
      # Keep official scores, but never rank a row without calculable upregulated
      # target activity. The untouched source table remains available for audit.
      valid_keys <- dplyr::distinct(valid_up[, c("contrast", "receiver", "ligand")])
      tables$group_prioritization_tbl <- dplyr::semi_join(tables$group_prioritization_tbl, valid_keys,
        by = c("contrast", "receiver", "ligand"))
      tables$group_prioritization_tbl <- dplyr::filter(tables$group_prioritization_tbl,
        is.finite(.data$prioritization_score))
      tables$group_prioritization_tbl <- dplyr::distinct(tables$group_prioritization_tbl[,
        setdiff(names(tables$group_prioritization_tbl), "top_group")])
      top <- dplyr::group_by(tables$group_prioritization_tbl, .data$id)
      top <- dplyr::filter(top, .data$prioritization_score == max(.data$prioritization_score))
      top <- dplyr::distinct(dplyr::ungroup(top), .data$id, top_group = .data$group)
      tables$group_prioritization_tbl <- dplyr::left_join(tables$group_prioritization_tbl, top, by = "id")
      if (settings$compact && nrow(tables$group_prioritization_tbl)) {
        # Include both official top-group ranking and deterministic within-group
        # all-row ranking. Scoring has already been completed over all edges.
        native_selection <- multinichenetr::get_top_n_lr_pairs(tables,
          top_n = settings$sample_top_n, rank_per_group = TRUE)
        deterministic_selection <- dplyr::arrange(tables$group_prioritization_tbl,
          .data$group, dplyr::desc(.data$prioritization_score), .data$sender,
          .data$receiver, .data$ligand, .data$receptor)
        deterministic_selection <- dplyr::group_by(deterministic_selection, .data$group)
        deterministic_selection <- dplyr::ungroup(dplyr::slice_head(deterministic_selection, n = as.integer(settings$sample_top_n)))
        selection <- dplyr::distinct(dplyr::bind_rows(native_selection, deterministic_selection)[,
          c("sender", "receiver", "ligand", "receptor")])
        sample_info <- expression_info
        sample_info$sender_receiver_info <- .mnn_selected_sample_info(expression_info, selection)
        tables$sample_prioritization_tbl <- .mnn_expression_samples(sample_info, grouping_tbl, settings$min_cells)
      } else if (settings$compact) {
        tables$sample_prioritization_tbl <- .mnn_empty_prioritization()$sample_prioritization_tbl
      }
      sample_values <- tables$sample_prioritization_tbl[,
        setdiff(names(tables$sample_prioritization_tbl), "prioritization_score")]
      sample_values <- dplyr::distinct(sample_values)
      scores <- dplyr::distinct(tables$group_prioritization_tbl[,
        c("group", "sender", "receiver", "ligand", "receptor", "prioritization_score")])
      if (nrow(sample_values)) tables$sample_prioritization_tbl <- dplyr::left_join(sample_values, scores,
        by = c("group", "sender", "receiver", "ligand", "receptor"))
      tables
    }
  })
  top_tables <- stage("08_top_prioritized", stats::setNames(lapply(settings$top_n, function(top_n) {
    if (!nrow(prioritization_tables$group_prioritization_tbl)) {
      empty <- prioritization_tables$group_prioritization_tbl
      empty$prioritization_rank <- numeric()
      return(empty)
    }
    multinichenetr::get_top_n_lr_pairs(prioritization_tables, top_n = top_n, rank_per_group = TRUE)
  }), paste0("top", settings$top_n)))
  warning_table <- dplyr::bind_rows(lapply(names(warning_log), function(name) {
    data.frame(stage = rep(name, length(warning_log[[name]])), warning = warning_log[[name]], stringsAsFactors = FALSE)
  }))
  status <- if (!length(tested_celltypes)) "no_estimable_celltypes" else if (!nrow(prioritization_tables$group_prioritization_tbl)) {
    "no_supported_ligand_activity_prioritization"
  } else if (any(design_audit$de_status != "tested")) "complete_with_excluded_celltypes" else "complete"
  output <- list(
    celltype_info = expression_info$celltype_info, celltype_de = celltype_de,
    compact_expression = if (settings$compact) expression_info[c("sender_info_ic", "receiver_info_ic")] else NULL,
    sender_receiver_info = expression_info$sender_receiver_info,
    sender_receiver_de = sender_receiver_de, ligand_activities_targets_DEgenes = activities,
    prioritization_tables = prioritization_tables, lr_prod_mat = NULL,
    grouping_tbl = grouping_tbl, lr_target_prior_cor = NULL,
    abundance_info = abundance_info, abundance_data_receiver = expression_info$abundance_data_receiver,
    abundance_data_sender = expression_info$abundance_data_sender,
    expressed_df = frq_list$expressed_df, design_audit = design_audit,
    design_matrices = design_info$designs, target_set_audit = target_set_audit,
    top_prioritized = top_tables, warnings = warning_table, status = status,
    provenance = list(signature = signature, checkpoint_dir = checkpoint_dir,
      workflow_version = .mnn_workflow_version, package_versions = versions,
      settings = settings, covariates = covariates, batches = NA,
      count_identity = count_identity, contrast_tbl = contrast_tbl, contrasts_oi = contrasts_oi,
      expression_batch_correction = "none; Batch may enter differential-expression covariates",
      native_expression_description = paste("pb_ligand and pb_receptor are log2(1 + TMM-normalized CPM),",
        "calculated from sample-by-celltype summed raw counts with edgeR library size times norm factor.",
        "ligand_receptor_pb_prod is their product. avg_ligand and avg_receptor are mean single-cell",
        "library-size-normalized log2(count + 1) values; fraction values are expressing-cell proportions.",
        "Scaled LR metrics are across-sample z-scores within each sender-receiver-ligand-receptor edge."),
      compact_mode = settings$compact,
      compact_expression_gene_scope = if (settings$compact) "LR genes only, after full-gene pseudobulk normalization" else "all expressed genes",
      sample_measurement_selection = if (settings$compact) paste0("Union of official and deterministic all-row top", settings$sample_top_n,
        " per group; additional edge values available through mnn_materialize_native_samples") else "all native edges",
      empirical_pval = FALSE, scenario = "regular", ligand_activity_down = FALSE,
      lr_target_correlation = "not requested; ligand-target activities and target links are included",
      ml_note = "Group prioritization scores and contrast-selected features are label-informed; sample expression values are not group-corrected",
      created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)))
  .mnn_save_rds(output, final_file)
  message("MultiNicheNet workflow finished: ", status, "; checkpoint ", signature)
  output
}
