setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())
gc()

# Load required packages
packages <- c("tidyverse", "data.table", "openxlsx", "logistf",
              "doParallel", "foreach", "parallel")

# Check and install packages
for(pkg in packages) {
  if(!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

{# Set input and output paths
  base_dir <- "./"
  output_dir <- file.path(base_dir, "Prevalent Logistic Results")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Logging function
  log_info <- function(message) {
    cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message, "\n"))
    write(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message),
          file = file.path(output_dir, "prevalent_logistic_analysis_log.txt"), append = TRUE)
  }
  
  # Firth logistic helper with automatic fallback
  logistf_auto <- function(formula, data) {
    fit <- tryCatch(
      logistf(formula, data = data, pl = TRUE, maxit = 2000),
      error = function(e) {
        if(grepl("dpotrf|logistpl|LAPACK|positive definite", e$message, ignore.case = TRUE)) {
          return(NULL)
        }
        stop(e)
      }
    )
    
    if(is.null(fit)) {
      fit <- logistf(formula, data = data, pl = FALSE, maxit = 2000)
    }
    
    return(fit)
  }
  
  # Single-IDP prevalent disease analysis
  run_firth_logistic <- function(IDP, data, outcome, covariates) {
    event_count <- sum(data[[outcome]] == 1, na.rm = TRUE)
    
    tryCatch({
      full_formula <- as.formula(
        paste(outcome, "~", IDP, "+", paste(covariates, collapse = " + "))
      )
      
      fit <- logistf_auto(full_formula, data = data)
      model_summary <- summary(fit)
      
      data.frame(
        IDP = IDP,
        coefficient = model_summary$coefficients[2],
        odds_ratio = exp(model_summary$coefficients[2]),
        ci_lower = exp(model_summary$ci.lower[2]),
        ci_upper = exp(model_summary$ci.upper[2]),
        p_value = model_summary$prob[2],
        event_count = event_count,
        error = NA
      )
    }, error = function(e) {
      data.frame(
        IDP = IDP,
        coefficient = NA,
        odds_ratio = NA,
        ci_lower = NA,
        ci_upper = NA,
        p_value = NA,
        event_count = event_count,
        error = e$message
      )
    })
  }
  
  # Start timing
  start_time <- Sys.time()
  log_info("=== Prevalent Disease Logistic Regression Analysis Started ===")
  
  # ==============================================================
  # 1. Data loading and preprocessing
  # ==============================================================
  log_info("\n#1. Data Loading and Preprocessing --------------------------")
  
  log_info("Reading data...")
  covariate_path <- file.path(base_dir, "HealthTrait/Covariate-all.rds")
  disease_path <- file.path(base_dir, "HealthTrait/Disease_info.rds")
  idp_path <- file.path(base_dir, "HealthTrait/IDP_noAllNA.rds")
  
  tryCatch({
    covariate_data <- readRDS(covariate_path)
    disease_data <- readRDS(disease_path)
    idp_data <- readRDS(idp_path)
    log_info("Successfully loaded covariate, disease, and IDP data")
  }, error = function(e) {
    log_info(paste("Data loading error:", e$message))
    stop("Unable to load data, please check file paths and formats")
  })
  
  data <- merge(covariate_data, disease_data, by = "eid")
  data <- merge(data, idp_data, by = "eid")
  log_info(paste("Merged data:", nrow(data), "rows and", ncol(data), "columns"))
  
  if(ncol(data) >= 12) {
    data <- data[, -c(1, 12)]
  } else if("eid" %in% colnames(data)) {
    data <- data[, !colnames(data) %in% "eid"]
  }
  
  
  # Identify covariates, IDPs, and prevalent disease outcomes
  covariates <- colnames(data)[1:9]
  special_IDP <- read.delim("special_IDP.txt")[[1]]
  IDP_cols <- tail(colnames(data), 692)
  disease_cols <- colnames(data)[grepl("_final_status", colnames(data))]
  if(length(disease_cols) >= 24) {
    disease_cols <- disease_cols[10:24]
  }
  
  log_info(paste("Identified", length(covariates), "covariates"))
  log_info(paste("Identified", length(IDP_cols), "IDP columns"))
  log_info(paste("Identified", length(disease_cols), "disease outcomes"))
  log_info(paste("Using covariates:", paste(covariates, collapse = " + ")))
  
  log_info("Standardizing IDP values...")
  for(col in IDP_cols) {
    if(col %in% colnames(data)) {
      data[[col]] <- as.numeric(scale(data[[col]]))
    }
  }
  
  
  # ==============================================================
  # 2. logistic regression analysis
  # ==============================================================
  log_info("\n#3. Prevalent Disease Logistic Regression Analysis --------------------------")
  
  outcome_list <- list()
  
  for(j in seq_along(disease_cols)) {
    disease_name <- disease_cols[j]
    log_info(paste("Analyzing disease", j, "of", length(disease_cols), ":", disease_name))
    
    df3 <- data
    df3[["disease_type"]] <- df3[[disease_name]]
    
    results <- foreach(IDP = IDP_cols, .combine = rbind,
                       .packages = c("logistf", "data.table")) %dopar% {
      covariates_for_IDP <- covariates
      if(!(IDP %in% special_IDP)) {
        covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
      }
      run_firth_logistic(IDP, df3, "disease_type", covariates_for_IDP)
    }
    
    # ==============================================================
    # 3. Results analysis and multiple testing correction
    # ==============================================================
    log_info(paste("\n#4. Results Analysis and Multiple Testing Correction:", disease_name, "--------------------------"))
    
    error_count <- sum(!is.na(results$error))
    if(error_count > 0) {
      log_info(paste("Found", error_count, "IDPs with analysis errors"))
    }
    
    valid_results <- results[is.na(results$error), ]
    valid_results <- valid_results[, !names(valid_results) %in% "error"]
    log_info(paste("Successfully analyzed", nrow(valid_results), "IDPs for", disease_name))
    
    if(nrow(valid_results) > 0) {
      valid_results_clean <- valid_results[!is.na(valid_results$p_value), ]
      log_info(paste("Number of IDPs with valid p-values:", nrow(valid_results_clean)))
      
      if(nrow(valid_results_clean) > 0) {
        # FDR correction using Benjamini-Hochberg method
        valid_results_clean$q_value <- p.adjust(valid_results_clean$p_value, method = "BH")
        valid_results_clean$p_value_adjusted <- valid_results_clean$q_value
        
        # Sort by p-value
        valid_results_clean <- valid_results_clean[order(valid_results_clean$p_value), ]
        
        # Count results at different significance thresholds
        sig_p_005 <- sum(valid_results_clean$p_value < 0.05, na.rm = TRUE)
        sig_p_01 <- sum(valid_results_clean$p_value < 0.1, na.rm = TRUE)
        sig_p_02 <- sum(valid_results_clean$p_value < 0.2, na.rm = TRUE)
        sig_q_005 <- sum(valid_results_clean$q_value < 0.05, na.rm = TRUE)
        sig_q_01 <- sum(valid_results_clean$q_value < 0.1, na.rm = TRUE)
        sig_q_02 <- sum(valid_results_clean$q_value < 0.2, na.rm = TRUE)
        
        log_info("Significance statistics:")
        log_info(paste("IDPs with raw p<0.05:", sig_p_005))
        log_info(paste("IDPs with raw p<0.1:", sig_p_01))
        log_info(paste("IDPs with raw p<0.2:", sig_p_02))
        log_info(paste("IDPs with FDR q<0.05:", sig_q_005))
        log_info(paste("IDPs with FDR q<0.1:", sig_q_01))
        log_info(paste("IDPs with FDR q<0.2:", sig_q_02))
        
        output_file <- file.path(output_dir, paste0(disease_name, "_IDP_prevalent_logistic_results.csv"))
        write.csv(valid_results_clean, output_file, row.names = FALSE)
        log_info(paste("Results saved to:", output_file))
        
        outcome_list[[disease_name]] <- valid_results_clean
      } else {
        log_info("Warning: No valid p-value results found, skipping multiple testing correction")
      }
    } else {
      log_info("Warning: No valid IDP analysis results, possibly due to model errors")
    }
  }
  
  stopCluster(cl)
  registerDoSEQ()
  
  # ==============================================================
  # 4. Save combined Excel workbook
  # ==============================================================
  log_info("\n#5. Save Combined Results Workbook --------------------------")
  
  if(length(outcome_list) > 0) {
    logistic_outcome <- createWorkbook()
    
    for(name in names(outcome_list)) {
      sheet_name <- substr(gsub("[\\[\\]\\*\\?/\\\\:]", "_", name), 1, 31)
      addWorksheet(logistic_outcome, sheet_name)
      writeData(logistic_outcome, sheet = sheet_name, outcome_list[[name]])
    }
    
    excel_file <- file.path(output_dir, "prevalent_IDP_logistic_regression_results.xlsx")
    saveWorkbook(logistic_outcome, excel_file, overwrite = TRUE)
    log_info(paste("Combined Excel workbook saved to:", excel_file))
  }
  
  end_time <- Sys.time()
  log_info(paste("Total running time:", round(difftime(end_time, start_time, units = "mins"), 2), "minutes"))
  log_info("=== Prevalent Disease Logistic Regression Analysis Completed ===")
}


