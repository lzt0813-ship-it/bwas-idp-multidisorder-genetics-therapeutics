#1. Data and environment setup--------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
rm(list = ls())
gc()
library(tableone)
library(dplyr)
library(data.table)
library(tidyverse)
library(openxlsx)

Olink <- readRDS("HealthTrait/Olink_proteins.rds")
df3 <- readRDS("HealthTrait/Covariates-change.rds")
IDP <- readRDS("HealthTrait/IDP_noAllNA.rds")
df3 <- merge(df3, Olink, by = "eid") 
df3 <- merge(df3, IDP, by = "eid")
rm(Olink)
rm(IDP)
df3 <- df3 %>% 
  mutate(across(where(~ is.character(.) || is.factor(.)), 
                ~na_if(trimws(as.character(.)), "")))
covariate_vars <- colnames(df3)[2:10]
IDP_vars <- tail(colnames(df3), 692)
Olink_vars <- setdiff(colnames(df3)[11:ncol(df3)], IDP_vars)
for(col in IDP_vars) {
    df3[[col]] <- as.numeric( scale(df3[[col]]) )
}
for(col in Olink_vars) {
  df3[[col]] <- as.numeric( scale(df3[[col]]) )
}
outcome <- list()
log_file <- "glm_error_formulas_Olink.log"
safe_lm <- function(formula_line, data) {
  tryCatch(
    lm(formula_line, data = data),
    error = function(e) {
      ## Record the formula
      cat(deparse(formula_line), sep = "\n", file = log_file, append = TRUE)
      ## Optional: also log the error message
      cat("# ERROR:", conditionMessage(e), "\n\n", file = log_file, append = TRUE)
      ## Skip: return NULL
      return(NULL)
    }
  )
}
special_IDP <- read.delim("special_IDP.txt")[[1]]
# Compute the association between the features and the outcome
for (i in 1:length(IDP_vars)) {
  var <- IDP_vars[i]
  
  results <- list()
  covariates_for_IDP <- covariate_vars
  if(!(var %in% special_IDP)) {
    covariates_for_IDP <- setdiff(covariates_for_IDP, "brain_volumn")
  }
  
  for (j in 1:length(Olink_vars)) {
    # Run regression between the features and the outcome
    var_name <- Olink_vars[j]
    formula_line <- as.formula(
      paste(var, "~", var_name, "+", paste(covariates_for_IDP, collapse = " + "))
    )
    lm_result <- safe_lm(formula_line, data = df3)
    if (is.null(lm_result)) next
    model_summary <- summary(lm_result)
    result_values <- c(
      name_var = var,  # Add variable name
      name_meta = var_name,
      coef = model_summary$coefficients[2, 1],
      se_coef = model_summary$coefficients[2, 2],
      z = model_summary$coefficients[2, 3],
      p_value = model_summary$coefficients[2, 4]
    )
    names(result_values) <- c("IDP", "Olink protein", "Coefficient", "SE(Coefficient)", "Z", "P-Value")
    results[[var_name]] <- result_values
    print(paste(var_name, j, 'in', length(Olink_vars), "  ", var, i, "in", length(IDP_vars)))  
  }
  results_df <- as.data.frame(do.call(rbind, results))
  colnames(results_df) <- make.names(colnames(results_df), unique = TRUE)
  results_df$P_value_adjusted <- p.adjust(results_df$P.Value, method = "FDR")
  
  # Store the results in the outcome list
  outcome[[var]] <- results_df
  print(paste(var, i, "in", length(IDP_vars)))
}
cox_outcome <- createWorkbook()
for(name in names(outcome)) {
  addWorksheet(cox_outcome, name)
  writeData(cox_outcome, sheet = name, outcome[[name]])
}
saveWorkbook(cox_outcome, "IDP_olink_linear_results.xlsx", overwrite = TRUE)


