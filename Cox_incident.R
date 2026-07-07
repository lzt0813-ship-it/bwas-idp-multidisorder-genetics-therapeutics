setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())
gc()
# Load required packages - set the correct CRAN mirror
packages <- c("survival", "tidyverse", "data.table", "MatchIt", "coxphf",
              "forestplot", "gridExtra", "scales", "doParallel", "ggrepel")

# Check and install other packages
for(pkg in packages) {
  if(!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

{# Set input and output paths
  base_dir <- "./"
  output_dir <- file.path(base_dir, "COX Results")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Logging function
  log_info <- function(message) {
    cat(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message, "\n"))
    write(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", message),
          file = file.path(output_dir, "cox_r_analysis_log.txt"), append = TRUE)
  }
  
  # Start timing
  start_time <- Sys.time()
  log_info("=== Rare Event Cox Regression Analysis Started ===")
  
  # ==============================================================
  # 1. Data loading and preprocessing
  # ==============================================================
  log_info("\n#1. Data Loading and Preprocessing --------------------------")
  
  # Read data
  log_info("Reading data...")
  data_path <- file.path(base_dir, "HealthTrait/end_df.rds")
  
  # Use fread for faster large-file reading
  tryCatch({
    data <- readRDS(data_path)
    log_info(paste("Successfully loaded data with", nrow(data), "rows and", ncol(data), "columns"))
  }, error = function(e) {
    log_info(paste("Data loading error:", e$message))
    stop("Unable to load data, please check file path and format")
  })
  
  # Identify IDP column positions
  all_columns <- colnames(data)
  IDP_cols <- tail(all_columns, 692)
  log_info(paste("Identified", length(IDP_cols), "IDP columns"))
  
  data <- data %>%
    filter({
      no_missing_rows <- !rowSums(is.na(data[, IDP_cols])) >= 692
      no_missing_rows
    })
  
  # Clean data - handle follow-up time issues
  log_info("Data cleaning and preprocessing...")
  log_info(paste("Original sample size:", nrow(data)))
  
  covariates <- colnames(data)[2:10]
  special_IDP <- read.delim("special_IDP.txt")[[1]]
  for(col in IDP_cols) {
    if(col %in% colnames(data)) {
      data[[col]] <- as.numeric( scale(data[[col]]) )
    }
  }
  
  # ==============================================================
  # 2. Cox regression analysis
  # ==============================================================
  log_info("\n#2. = Cox Regression Analysis --------------------------")
  # Standardize IDP expression levels
  log_info("Standardizing IDP expression levels...")
    
    
  # Run the analysis
  log_info("Executing Cox regression analysis...")
  log_info(paste("Using covariates:", paste(covariates, collapse = " + ")))
    
  results <- foreach(IDP = IDP_cols, .combine = rbind, .packages = c("survival", "coxphf")) %dopar% {
    covariates_for_IDP <- covariates
    if(!(IDP %in% special_IDP)) {
      covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
    }
    result <- run_firth_cox(IDP, df3, covariates_for_IDP)
    if(is.na(result$error)) {
        data.frame(
          IDP = result$IDP,
          coefficient = result$coef,
          hazard_ratio = result$hazard_ratio,
          p_value = result$p_value,
          ci_lower = result$ci_lower,
          ci_upper = result$ci_upper,
          event_count = result$event_count,
          error = NA
        )
      } else {
        data.frame(
          IDP = result$IDP,
          coefficient = NA,
          hazard_ratio = NA,
          p_value = NA,
          ci_lower = NA,
          ci_upper = NA,
          event_count = result$event_count,
          error = result$error
        )
      }
    }
    
    # ==============================================================
    # 3. Results analysis and multiple testing correction 
    # ==============================================================
    log_info("\n#4. Results Analysis and Multiple Testing Correction --------------------------")
    # Check for errors
    error_count <- sum(!is.na(results$error))
    if(error_count > 0) {
      log_info(paste("Found", error_count, "IDPs with analysis errors"))
      if(error_count < 10) {
        for(i in which(!is.na(results$error))) {
          log_info(paste("IDP", results$IDP[i], "error:", results$error[i]))
        }
      }
    }
    
    # Filter valid results
    valid_results <- results[is.na(results$error), ]
    valid_results <- valid_results[, !names(valid_results) %in% "error"]
    log_info(paste("Successfully analyzed", nrow(valid_results), "IDPs"))
    
    # Multiple testing correction - fix NA handling
    if(nrow(valid_results) > 0) {
      # Remove any rows with NA p-values
      valid_results_clean <- valid_results[!is.na(valid_results$p_value), ]
      log_info(paste("Number of IDPs with valid p-values:", nrow(valid_results_clean)))
      
      if(nrow(valid_results_clean) > 0) {
        # FDR correction
        valid_results_clean$q_value <- p.adjust(valid_results_clean$p_value, method = "BH")
        
        # Sort by p-value
        valid_results_clean <- valid_results_clean[order(valid_results_clean$p_value), ]
        
        # Count results at different significance thresholds - safely handle NA values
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
        
        
        valid_results_clean$p_value_adjusted <- p.adjust(valid_results_clean$p_value, method = "FDR")
        # Save results
        write.csv(valid_results_clean, file.path(output_dir, paste0(disease_name[j], "_IDP_cox_results.csv")), row.names = FALSE)
        log_info(paste("All IDP Cox regression results saved to:", file.path(output_dir, paste0(disease_name[j], "_IDP_cox_results.csv"))))
        
        
      } else {
        log_info("Warning: No valid p-value results found, skipping multiple testing correction and visualization")
      }
    } else {
      log_info("Warning: No valid IDP analysis results, possibly due to errors during analysis")
    }
  }


