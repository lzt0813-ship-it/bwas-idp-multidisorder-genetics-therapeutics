setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())
gc()

packages <- c("tidyverse", "data.table", "cluster", "gridExtra", "viridis",
              "broom", "zoo", "ggplot2", "ComplexHeatmap", "circlize",
              "mgcv", "scales")

for(pkg in packages) {
  if(!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

set.seed(123)

{# Set input and output paths
  base_dir <- "./"
  data_dir <- file.path(base_dir, "HealthTrait")
  output_dir <- file.path(base_dir, "BrainAge Results")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  log_info <- function(message) {
    cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message, "\n"))
  }
  
  # ============================================================== 
  # 1. Data loading and alignment
  # ============================================================== 
  log_info("Reading BrainAge input data...")
  idp_data <- readRDS(file.path(data_dir, "IDP_noAllNA.rds"))
  covariate_data <- readRDS(file.path(data_dir, "Covariate-all.rds"))
  age_data <- readRDS(file.path(data_dir, "Age_i2.rds"))
  
  age_col <- setdiff(colnames(age_data), "eid")[1]
  colnames(age_data)[colnames(age_data) == age_col] <- "Age"
  
  if("age" %in% colnames(covariate_data)) {
    covariate_data <- covariate_data[, !colnames(covariate_data) %in% "age"]
  }
  
  covariate_data <- merge(covariate_data, age_data[, c("eid", "Age")], by = "eid")
  common_eid <- Reduce(intersect, list(idp_data$eid, covariate_data$eid))
  
  idp_data <- idp_data[idp_data$eid %in% common_eid, ]
  idp_data <- idp_data[order(idp_data$eid), ]
  covariate_data <- covariate_data[covariate_data$eid %in% common_eid, ]
  covariate_data <- covariate_data[order(covariate_data$eid), ]
  
  if(!all(idp_data$eid == covariate_data$eid)) {
    stop("eid alignment failed; please check the data")
  }
  
  IDP_cols <- tail(colnames(idp_data), 692)
  covariates_all <- colnames(covariate_data)[2:11]
  age <- covariate_data$Age
  adjustment_covariates <- setdiff(covariates_all, "Age")
  special_IDP <- read.delim("special_IDP.txt")[[1]]
  
  log_info(paste("Aligned sample size:", nrow(idp_data)))
  log_info(paste("Identified", length(IDP_cols), "IDPs"))
  log_info(paste("Using", length(adjustment_covariates), "adjustment covariates before IDP-specific TIV handling"))
  
  idp_matrix <- idp_data[, IDP_cols]
  covariate_matrix <- covariate_data[, adjustment_covariates, drop = FALSE]
  covariate_matrix <- covariate_matrix %>%
    mutate(across(where(~ is.character(.) || is.factor(.)), ~ na_if(trimws(as.character(.)), "")))
  
  # ============================================================== 
  # 2. Covariate adjustment and z-score standardization
  # ============================================================== 
  adjust_and_zscore <- function(value, covs_df) {
    value_clean <- value
    if(any(is.na(value_clean))) {
      value_clean[is.na(value_clean)] <- mean(value_clean, na.rm = TRUE)
    }
    
    analysis_data <- cbind(value = value_clean, covs_df)
    complete_rows <- complete.cases(analysis_data)
    
    if(sum(complete_rows) < 20) {
      return(as.numeric(scale(value_clean)))
    }
    
    formula_line <- as.formula(
      paste("value ~", paste(colnames(covs_df), collapse = " + "))
    )
    model <- lm(formula_line, data = analysis_data[complete_rows, ])
    
    residuals_all <- rep(NA, length(value_clean))
    residuals_all[complete_rows] <- residuals(model)
    residuals_all[!complete_rows] <- 0
    
    sd_resid <- sd(residuals_all[complete_rows], na.rm = TRUE)
    if(is.na(sd_resid) || sd_resid == 0) sd_resid <- 1
    
    as.numeric((residuals_all - mean(residuals_all[complete_rows], na.rm = TRUE)) / sd_resid)
  }
  
  log_info("Adjusting IDPs and calculating z-scores...")
  idp_zscored <- as.data.frame(matrix(NA, nrow = nrow(idp_matrix), ncol = ncol(idp_matrix)))
  colnames(idp_zscored) <- IDP_cols
  
  for(i in seq_along(IDP_cols)) {
    IDP <- IDP_cols[i]
    covariates_for_IDP <- adjustment_covariates
    if(!(IDP %in% special_IDP)) {
      covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
    }
    
    idp_zscored[[IDP]] <- adjust_and_zscore(
      value = idp_matrix[[IDP]],
      covs_df = covariate_matrix[, covariates_for_IDP, drop = FALSE]
    )
    
    if(i %% 50 == 0) log_info(paste("Adjusted IDP", i, "of", length(IDP_cols)))
  }
  
  # ============================================================== 
  # 3. LOESS fitting and clustering
  # ============================================================== 
  log_info("Running LOESS fitting...")
  age_grid <- seq(min(age, na.rm = TRUE), max(age, na.rm = TRUE), length.out = 100)
  loess_fitted <- matrix(NA, nrow = length(IDP_cols), ncol = length(age_grid))
  rownames(loess_fitted) <- IDP_cols
  colnames(loess_fitted) <- paste0("Age_", round(age_grid, 1))
  
  for(i in seq_along(IDP_cols)) {
    y <- idp_zscored[[IDP_cols[i]]]
    valid_idx <- complete.cases(age, y)
    
    if(sum(valid_idx) < 10) next
    
    tryCatch({
      loess_data <- data.frame(x = age[valid_idx], y = y[valid_idx])
      loess_model <- loess(y ~ x, data = loess_data, span = 0.5, degree = 2)
      loess_fitted[i, ] <- predict(loess_model, newdata = data.frame(x = age_grid))
    }, error = function(e) {
      log_info(paste("LOESS failed for", IDP_cols[i], ":", e$message))
    })
    
    if(i %% 50 == 0) log_info(paste("LOESS fitted IDP", i, "of", length(IDP_cols)))
  }
  
  saveRDS(loess_fitted, file.path(output_dir, "Loess_fitted.rds"))
  loess_fitted_clean <- loess_fitted[complete.cases(loess_fitted), ]
  saveRDS(loess_fitted_clean, file.path(output_dir, "Loess_fitted_clean.rds"))
  
  log_info("Running hierarchical clustering...")
  dist_matrix <- dist(loess_fitted_clean, method = "euclidean")
  hc <- hclust(dist_matrix, method = "ward.D2")
  
  k_range <- 2:15
  sil_scores <- numeric(length(k_range))
  for(i in seq_along(k_range)) {
    clusters <- cutree(hc, k = k_range[i])
    sil_scores[i] <- mean(cluster::silhouette(clusters, dist_matrix)[, 3])
  }
  
  optimal_k <- 4
  final_clusters <- cutree(hc, k = optimal_k)
  cluster_df <- data.frame(IDP = rownames(loess_fitted_clean), Cluster = factor(final_clusters))
  write.csv(cluster_df, file.path(output_dir, "brainage_clusters.csv"), row.names = FALSE)
  
  cluster_means <- data.frame(
    Age = age_grid,
    sapply(1:optimal_k, function(k) {
      idx <- which(final_clusters == k)
      colMeans(loess_fitted_clean[idx, , drop = FALSE], na.rm = TRUE)
    })
  )
  colnames(cluster_means)[-1] <- paste0("Cluster_", 1:optimal_k)
  cluster_means_long <- cluster_means %>%
    pivot_longer(cols = -Age, names_to = "Cluster", values_to = "Mean_Level")
  
  p_clusters <- ggplot(cluster_means_long, aes(x = Age, y = Mean_Level, color = Cluster)) +
    geom_line(linewidth = 1.2) +
    scale_color_viridis_d() +
    theme_classic(base_size = 12) +
    labs(title = paste("Mean LOESS Curves by Cluster (k =", optimal_k, ")"),
         x = "Age", y = "Mean adjusted IDP level (z-score)")
  ggsave(file.path(output_dir, "brainage_cluster_loess_curves.pdf"), p_clusters, width = 7, height = 5)
  
  plot_long <- as.data.frame(as.table(loess_fitted_clean)) %>%
    setNames(c("IDP", "Age", "Z_score")) %>%
    mutate(Age = as.numeric(gsub("Age_", "", Age)))
  
  p_all_loess <- ggplot(plot_long, aes(x = Age, y = Z_score, group = IDP)) +
    geom_line(alpha = 0.35, linewidth = 0.25, color = "black") +
    theme_classic(base_size = 12) +
    labs(title = "IDP variations during ageing",
         x = "Age", y = "Adjusted IDP level (z-score)")
  ggsave(file.path(output_dir, "brainage_all_loess_trajectories.pdf"), p_all_loess, width = 10, height = 6)
  
  # ============================================================== 
  # 4. DE-SWAN analysis
  # ============================================================== 
  log_info("Running DE-SWAN analysis...")
  winWidth <- 2
  step <- 1
  winCent <- seq(min(age, na.rm = TRUE) + winWidth, max(age, na.rm = TRUE) - 1, by = step)
  
  idp_scaled <- as.data.frame(lapply(idp_matrix, function(x) as.numeric(scale(x))))
  colnames(idp_scaled) <- IDP_cols
  
  de_res <- map_df(winCent, function(cut) {
    inWin <- which(age >= cut - winWidth + 1 & age <= cut)
    if(length(inWin) < 20) return(NULL)
    
    window_results <- map_df(IDP_cols, function(IDP) {
      covariates_for_IDP <- adjustment_covariates
      if(!(IDP %in% special_IDP)) {
        covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
      }
      
      datWin <- data.frame(
        value = idp_scaled[[IDP]][inWin],
        ageBin = factor(age[inWin] < mean(age[inWin], na.rm = TRUE),
                        levels = c(TRUE, FALSE), labels = c("Low", "High")),
        covariate_matrix[inWin, covariates_for_IDP, drop = FALSE]
      )
      
      datWin <- datWin[complete.cases(datWin), ]
      if(nrow(datWin) < 20) return(NULL)
      
      formula_line <- as.formula(
        paste("value ~ ageBin +", paste(covariates_for_IDP, collapse = " + "))
      )
      
      fit <- tryCatch(lm(formula_line, data = datWin), error = function(e) NULL)
      if(is.null(fit)) return(NULL)
      
      broom::tidy(fit) %>%
        filter(term == "ageBinHigh") %>%
        transmute(IDP = IDP,
                  ageWin = cut,
                  beta = estimate,
                  pval = p.value)
    })
    
    if(nrow(window_results) == 0) return(NULL)
    window_results %>%
      mutate(padj = p.adjust(pval, method = "FDR"),
             dir = case_when(padj < 0.05 & beta < 0 ~ "down",
                             padj < 0.05 & beta > 0 ~ "up",
                             TRUE ~ "ns"))
  })
  
  saveRDS(de_res, file.path(output_dir, "de_res.rds"))
  write.csv(de_res, file.path(output_dir, "de_res.csv"), row.names = FALSE)
  
  # ============================================================== 
  # 5. DE-SWAN plots and heatmap
  # ============================================================== 
  q_thresholds <- c("FDR < 0.05" = 0.05, "FDR < 0.01" = 0.01,
                    "FDR < 0.001" = 0.001, "FDR < 0.0001" = 0.0001)
  curve_dt <- rbindlist(lapply(names(q_thresholds), function(label) {
    threshold <- q_thresholds[[label]]
    as.data.table(de_res)[, .(n = sum(padj < threshold, na.rm = TRUE)), by = ageWin][, q_label := label][]
  }))
  curve_dt[, q_label := factor(q_label, levels = names(q_thresholds))]
  
  smooth_dt <- curve_dt[, {
    if(.N >= 6 && uniqueN(ageWin) >= 6) {
      k <- min(6, uniqueN(ageWin) - 1)
      fit <- try(mgcv::gam(n ~ s(ageWin, k = k, bs = "cs"),
                           data = .SD, family = poisson(link = "log"), method = "REML"),
                 silent = TRUE)
      pred <- if(!inherits(fit, "try-error")) {
        as.numeric(predict(fit, newdata = .SD, type = "response"))
      } else {
        n
      }
    } else {
      pred <- n
    }
    .(ageWin = ageWin, n_smooth = pmax(pred, 0))
  }, by = q_label]
  
  main_curve <- smooth_dt[q_label == names(q_thresholds)[1]][order(ageWin)]
  peak_age <- main_curve[which.max(n_smooth)]$ageWin
  
  p_deswan <- ggplot(smooth_dt, aes(ageWin, n_smooth, color = q_label)) +
    geom_line(linewidth = 0.9) +
    geom_vline(xintercept = peak_age, color = "#D83B3B", linewidth = 0.7) +
    theme_classic(base_size = 12) +
    labs(x = "Age", y = "No. significant IDPs", color = NULL)
  ggsave(file.path(output_dir, "brainage_deswan_significant_idps.pdf"), p_deswan, width = 6, height = 5)
  write.csv(data.frame(peak = "peak", age = peak_age),
            file.path(output_dir, "brainage_deswan_peak_age.csv"), row.names = FALSE)
  
  heat_df <- de_res %>%
    mutate(colorVal = sign(beta) * -log10(padj),
           colorVal = ifelse(is.infinite(colorVal), 0, colorVal)) %>%
    select(IDP, ageWin, colorVal) %>%
    pivot_wider(names_from = ageWin, values_from = colorVal, names_prefix = "Age_")
  
  heat_df <- cluster_df %>%
    arrange(Cluster) %>%
    select(IDP, Cluster) %>%
    left_join(heat_df, by = "IDP")
  
  heat_mat <- as.matrix(heat_df[, !colnames(heat_df) %in% c("IDP", "Cluster")])
  row_split <- heat_df$Cluster
  
  heatmap_obj <- Heatmap(
    name = paste0("signed -log10FDR (", winWidth, "-yr)"),
    matrix = heat_mat,
    col = colorRamp2(c(-6, -2, 0, 2, 6), c("#053061", "#6BBCCD", "white", "#BA2E2D", "#67000d")),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 7, rot = 0),
    row_split = row_split,
    row_title_rot = 0,
    row_title_side = "right",
    width = grid::unit(10, "cm"),
    height = grid::unit(12, "cm")
  )
  
  pdf(file.path(output_dir, "brainage_deswan_heatmap.pdf"), width = 7, height = 8)
  draw(heatmap_obj)
  dev.off()
  
  saveRDS(list(
    idp_zscored = idp_zscored,
    loess_fitted = loess_fitted_clean,
    age_grid = age_grid,
    hierarchical_cluster = hc,
    optimal_k = optimal_k,
    clusters = final_clusters,
    silhouette_scores = data.frame(K = k_range, Silhouette = sil_scores),
    cluster_summary = cluster_df,
    de_swan = de_res
  ), file.path(output_dir, "brainage_analysis_results.rds"))
  
  log_info("BrainAge analysis completed")
}

