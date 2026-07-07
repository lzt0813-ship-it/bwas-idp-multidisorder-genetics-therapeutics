setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())
gc()

# Load required packages
packages <- c("data.table", "tidyverse", "openxlsx", "MASS", "parallel", "doParallel", "foreach", "RNOmni")

# Check and install packages
for(pkg in packages) {
  if(!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

{# Set input and output paths
  base_dir <- "./"
  data_dir <- file.path(base_dir, "HealthTrait")
  output_dir <- file.path(base_dir, "HealthTrait Results")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Logging function
  log_info <- function(message) {
    cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message, "\n"))
    write(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message),
          file = file.path(output_dir, "healthtrait_idp_analysis_log.txt"), append = TRUE)
  }
  
  # Safe linear regression
  safe_lm <- function(formula_line, data, log_file) {
    tryCatch(
      lm(formula_line, data = data),
      error = function(e) {
        cat(deparse(formula_line), sep = "\n", file = log_file, append = TRUE)
        cat("# ERROR:", conditionMessage(e), "\n\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
  }
  
  #  ordinal logistic regression
  safe_polr <- function(outcome, IDP, data, covariates, log_file) {
    tryCatch({
      model_data <- na.omit(data[, c(outcome, IDP, covariates), with = FALSE])
      if(nrow(model_data) < 50) return(NULL)
      if(any(table(model_data[[outcome]]) < 5)) return(NULL)
      
      formula_line <- as.formula(
        paste(outcome, "~", IDP, "+", paste(covariates, collapse = " + "))
      )
      fit <- MASS::polr(formula_line, data = model_data, Hess = TRUE, method = "logistic")
      model_summary <- summary(fit)$coefficients
      
      data.frame(
        IDP = IDP,
        Health_Trait = outcome,
        Coefficient = model_summary[1, "Value"],
        SE_Coefficient = model_summary[1, "Std. Error"],
        Z = model_summary[1, "t value"],
        P_Value = 2 * pnorm(-abs(model_summary[1, "t value"])),
        error = NA
      )
    }, error = function(e) {
      cat(paste0(outcome, " ~ ", IDP, " | ", conditionMessage(e), "\n"),
          file = log_file, append = TRUE)
      return(NULL)
    })
  }
  special_IDP <- read.delim("special_IDP.txt")[[1]]
  
  # Run linear regression for binary or continuous health traits
  run_linear_healthtrait <- function(trait_type, trait_file, output_file, rank_norm = FALSE) {
    log_info(paste("Reading", trait_type, "health trait data..."))
    trait_data <- readRDS(file.path(data_dir, trait_file))
    covariate_data <- readRDS(file.path(data_dir, "Covariate-all.rds"))
    idp_data <- readRDS(file.path(data_dir, "IDP_noAllNA.rds"))
    
    data <- merge(covariate_data, trait_data, by = "eid")
    data <- merge(data, idp_data, by = "eid")
    rm(trait_data, covariate_data, idp_data)
    gc()
    
    covariates <- colnames(data)[2:10]
    trait_cols <- colnames(data)[11:(ncol(data) - 692)]
    IDP_cols <- colnames(data)[(ncol(data) - 691):ncol(data)]
    if(trait_type == "binary") {
      for(col in trait_cols) {
        set(data, j = col, value = as.factor(data[[col]]))
      }
    }
    
    if(rank_norm) {
      data <- data %>%
        mutate(across(all_of(trait_cols), ~ {
          tmp <- .x[!is.na(.x)]
          .x[!is.na(.x)] <- RNOmni::RankNorm(tmp)
          .x
        }))
    }
    
    for(col in IDP_cols) {
      data[[col]] <- as.numeric(scale(data[[col]]))
    }
    
    log_info(paste("Running", trait_type, "linear regression:", length(IDP_cols), "IDPs x", length(trait_cols), "traits"))
    log_file <- file.path(output_dir, paste0("glm_error_formulas_", trait_type, "_healthtrait.log"))
    outcome_list <- list()
    
    for(i in seq_along(IDP_cols)) {
      IDP <- IDP_cols[i]
      results <- list()
      covariates_for_IDP <- covariates
      if(!(IDP %in% special_IDP)) {
        covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
      }
      
      for(j in seq_along(trait_cols)) {
        trait <- trait_cols[j]
        formula_line <- as.formula(
          paste(IDP, "~", trait, "+", paste(covariates_for_IDP, collapse = " + "))
        )
        fit <- safe_lm(formula_line, data, log_file)
        if(is.null(fit)) next
        model_summary <- summary(fit)
        
        results[[trait]] <- data.frame(
          IDP = IDP,
          Health_Trait = trait,
          Coefficient = model_summary$coefficients[2, 1],
          SE_Coefficient = model_summary$coefficients[2, 2],
          Z = model_summary$coefficients[2, 3],
          P_Value = model_summary$coefficients[2, 4]
        )
      }
      
      if(length(results) > 0) {
        results_df <- do.call(rbind, results)
        results_df$P_value_adjusted <- p.adjust(results_df$P_Value, method = "FDR")
        outcome_list[[IDP]] <- results_df
      }
      
      log_info(paste(trait_type, "linear regression:", IDP, i, "of", length(IDP_cols)))
    }
    
    workbook <- createWorkbook()
    for(name in names(outcome_list)) {
      sheet_name <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", name), 1, 31)
      addWorksheet(workbook, sheet_name)
      writeData(workbook, sheet = sheet_name, outcome_list[[name]])
    }
    
    saveWorkbook(workbook, file.path(output_dir, output_file), overwrite = TRUE)
    log_info(paste(trait_type, "linear regression results saved to:", output_file))
  }
  
  # Run ordinal logistic regression for categorical ordered health traits
  run_ordinal_healthtrait <- function() {
    log_info("Reading ordinal health trait data...")
    trait_data <- readRDS(file.path(data_dir, "Catord_dat_health_trait.rds"))
    covariate_data <- readRDS(file.path(data_dir, "Covariate-all.rds"))
    idp_data <- readRDS(file.path(data_dir, "IDP_noAllNA.rds"))
    
    data <- merge(covariate_data, trait_data, by = "eid")
    data <- merge(data, idp_data, by = "eid")
    rm(trait_data, covariate_data, idp_data)
    gc()
    
    covariates <- colnames(data)[2:10]
    trait_cols <- colnames(data)[11:(ncol(data) - 692)]
    IDP_cols <- colnames(data)[(ncol(data) - 691):ncol(data)]
    for(col in trait_cols) {
      levels_col <- sort(unique(na.omit(data[[col]])))
      data[[col]] <- ordered(data[[col]], levels = levels_col)
    }
    
    for(col in IDP_cols) {
      data[[col]] <- as.numeric(scale(data[[col]]))
    }
    
    cores <- max(1, detectCores() - 1)
    cl <- makeCluster(cores)
    registerDoParallel(cl)
    log_info(paste("Running ordinal logistic regression with", cores, "cores"))
    
    log_file <- file.path(output_dir, "glm_error_formulas_ordinal_healthtrait.log")
    outcome_list <- list()
    
    for(i in seq_along(IDP_cols)) {
      IDP <- IDP_cols[i]
      covariates_for_IDP <- covariates
      if(!(IDP %in% special_IDP)) {
        covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
      }
      
      results <- foreach(trait = trait_cols, .combine = rbind,
                         .packages = c("MASS", "data.table")) %dopar% {
        safe_polr(trait, IDP, data, covariates_for_IDP, log_file)
      }
      
      if(!is.null(results) && nrow(results) > 0) {
        results <- results[is.na(results$error), ]
        results <- results[, !names(results) %in% "error"]
        results$P_value_adjusted <- p.adjust(results$P_Value, method = "FDR")
        outcome_list[[IDP]] <- results
      }
      
      log_info(paste("ordinal logistic regression:", IDP, i, "of", length(IDP_cols)))
    }
    
    stopCluster(cl)
    registerDoSEQ()
    
    workbook <- createWorkbook()
    for(name in names(outcome_list)) {
      sheet_name <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", name), 1, 31)
      addWorksheet(workbook, sheet_name)
      writeData(workbook, sheet = sheet_name, outcome_list[[name]])
    }
    
    saveWorkbook(workbook, file.path(output_dir, "ordinal_healthtrait_IDP_results.xlsx"), overwrite = TRUE)
    log_info("ordinal logistic regression results saved to: ordinal_healthtrait_IDP_results.xlsx")
  }
  
  start_time <- Sys.time()
  log_info("=== Health Trait and IDP Association Analysis Started ===")
  
  run_linear_healthtrait("binary", "Binary_health_trait.rds", "binary_healthtrait_IDP_linear_results.xlsx")
  run_linear_healthtrait("continuous", "Continuous_health_trait.rds", "continuous_healthtrait_IDP_linear_results.xlsx", rank_norm = TRUE)
  run_ordinal_healthtrait()
  
  end_time <- Sys.time()
  log_info(paste("Total running time:", round(difftime(end_time, start_time, units = "mins"), 2), "minutes"))
  log_info("=== Health Trait and IDP Association Analysis Completed ===")
}






