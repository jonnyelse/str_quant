#!/usr/bin/env Rscript
install.packages("/usr/bin/purrr_0.3.3.tar.gz", repos = NULL, type = "source")
library(purrr)
library(dplyr)
library(stringr)
install.packages("/usr/bin/tidyr_1.1.0.tar.gz", repos = NULL, type = "source")
library(tidyr)
library(data.table)
library(reshape2)

args <- commandArgs(trailingOnly = TRUE)
AC_min_threshold <- as.numeric(args[1])
samples_list <- read.table("samples_list.txt", stringsAsFactors = F)$V1
covar_pheno <- read.table("covar_pheno.tsv", header=T, stringsAsFactors = F)
print(colnames(covar_pheno))
print(head(covar_pheno))
covar_pheno$IID <- as.factor(covar_pheno$IID)
covar_names <- setdiff(colnames(covar_pheno), c("phenotype", "FID","IID"))
samples_in_covar <- covar_pheno$IID

custom_round <- function(x, significant_digits = 4) {
  if (length(x) > 1) {
    return(sapply(x, custom_round, significant_digits = significant_digits))  # Apply recursively for vectors
  }
  if (x == 0 || is.na(x)) return(x)  # Handle zeros or NA
  if (abs(x) >= 1) {
    return(round(x, digits = significant_digits))  # Fixed decimal places for large numbers
  }
  digits <- -floor(log10(abs(x))) + significant_digits  # Dynamically adjust for small numbers
  round(x, digits = digits)
}

low_cols <- function(locus_data, alt_colnames) {
  locus_data$all_alleles <- rowSums(locus_data[, ..alt_colnames])
  all_allele_count <- sum(locus_data$all_alleles, na.rm = T)
  no_refs <- 2 * sum(!is.na(locus_data$all_alleles)) - all_allele_count
  if(no_refs < AC_min_threshold) {
    return("low_ref_count")
  }
  # Sum across all samples for each allele column
  total_allele_counts <- sapply(alt_colnames, function(col) sum(locus_data[[col]], na.rm = TRUE))
  
  # Identify which allele columns are below threshold
  cols_to_combine <- alt_colnames[total_allele_counts < AC_min_threshold]
  
  # If no columns are below threshold, return NULL
  if (length(cols_to_combine) == 0) {
    return(NULL)
  }
  # If all columns are below threshold, combine them all into one
  else if (length(cols_to_combine) == length(alt_colnames)) {
    # Sort columns by numeric suffix
    sorted_cols <- cols_to_combine[order(as.numeric(sub(".*_", "", cols_to_combine)))]
    return(sorted_cols)
  }
  # Otherwise, partially combine
  else {
    # As an example, we pick the allele with the smallest total AC to force-merge,
    # but details can vary based on your preference
    remaining_cols <- alt_colnames[!alt_colnames %in% cols_to_combine]
    remaining_allele_counts <- total_allele_counts[remaining_cols]
    min_col <- remaining_cols[which.min(remaining_allele_counts)]
    # Combine anything that is below the threshold plus the smallest valid one
    cols_to_merge <- unique(c(cols_to_combine, min_col))
    
    sorted_cols <- cols_to_merge[order(as.numeric(sub(".*_", "", cols_to_merge)))]
    return(sorted_cols)
  }
}

process_and_regress <- function(genotype_chunk, covar_pheno, no_alts) {
  results_df <- data.frame()
  long_gt <- reshape2::melt(genotype_chunk, id.vars=c("locus","alt_lengths"), variable.name="IID", value.name="allele_counts") %>%
    filter(IID %in% samples_in_covar)
  merged_data <- long_gt %>%
    left_join(covar_pheno, by=c("IID" = "IID"))
  if(no_alts == 1){
    for(locus_id in unique(merged_data$locus)) {
      print(locus_id)
      current_data <- merged_data[merged_data$locus == locus_id, ]
      current_data <- current_data %>% filter(!is.na(allele_counts))
      allele_col_names <- paste0(locus_id, "_", current_data$alt_lengths[1])
      AN <- 2* sum(!is.na(current_data$allele_counts))
      if (sum(current_data$allele_counts) < AC_min_threshold) {
        result_row <- data.frame(
          Locus            = locus_id,
          Alleles          = allele_col_names,
          Betas            = NA,
          Std_Errors       = NA,
          T_Values         = NA,
          P_Values         = NA,
          Smallest_P_Value = "low_AC",
          N_Samples        = NA
        )
      }
      else if((AN - sum(current_data$allele_counts)) < AC_min_threshold) {
        result_row <- data.frame(
          Locus = locus_id,
          Alleles = allele_col_names,
          Betas = NA,
          Std_Errors = NA,
          T_Values = NA,
          P_Values = NA,
          Smallest_P_Value = "low_ref_AC",
          N_Samples = NA)
      } 
      else{
        covariate_cols <- covar_names
        formula_str <- paste0("phenotype ~ allele_counts + ", paste(covariate_cols, collapse=" + "))
        model <- lm(as.formula(formula_str), data = current_data)
        n_samples <- nobs(model)
        model_summary <- summary(model)$coefficients
        allele_summary <- model_summary["allele_counts", ]
        beta <- custom_round(unname(allele_summary["Estimate"]),6)
        std_error <-  custom_round(unname(allele_summary["Std. Error"]),6)
        t_value <-  custom_round(unname(allele_summary["t value"]),6)
        p_value <- custom_round(unname(allele_summary["Pr(>|t|)"]),6)
        result_row <- data.frame(
          Locus = locus_id,
          Alleles = allele_col_names,
          Betas = beta,
          Std_Errors = std_error,
          T_Values = t_value,
          P_Values = p_value,
          Smallest_P_Value = p_value,
          N_Samples = n_samples)
        
      }
      
      results_df <- rbind(results_df, result_row)
      
    }
    
  }
  else{
    alt_colnames <- paste0("allele_counts_", 1:no_alts)
    merged_data <- merged_data %>%
      # Use 'separate' to split the 'allele_counts' column into multiple new columns
      separate(col = "allele_counts", 
               into = alt_colnames, 
               sep = ",", 
               remove = TRUE, 
               convert = TRUE)
    
    for(locus_id in unique(merged_data$locus)) {
      print(locus_id)
      current_data <- merged_data[merged_data$locus == locus_id, ]
      cols_to_merge <- low_cols(current_data, alt_colnames)
      #check if cols_to_merge returns "low_ref_count
      if ("low_ref_count" %in% cols_to_merge){
        allele_lengths <- current_data$alt_lengths[1]
        split_alleles <- str_split(allele_lengths, pattern=",")[[1]]
        alleles <- paste(locus_id, split_alleles, sep = "_")
        result_row <- data.frame(
          Locus = locus_id,
          Alleles = paste(alleles, collapse = ", "),
          Betas = NA,
          Std_Errors = NA,
          T_Values = NA,
          P_Values = NA,
          Smallest_P_Value = "low_ref_AC",
          N_Samples = NA)
      }

      else{
        if(is.null(cols_to_merge)){
          allele_lengths <- current_data$alt_lengths[1]
          split_alleles <- str_split(allele_lengths, pattern=",")[[1]]
          alleles <- paste(locus_id, split_alleles, sep = "_")
          covariate_cols <- covar_names
          formula_str <- paste0("phenotype ~ ", paste(alt_colnames, collapse = " + "), " + ", paste(covariate_cols, collapse=" + "))
          model <- lm(as.formula(formula_str), data = current_data)
          n_samples <- nobs(model)
          model_summary <- summary(model)$coefficients
          existing_colnames <- alt_colnames
          allele_summary <- model_summary[existing_colnames, , drop=F]
          betas <- paste(custom_round(as.numeric(allele_summary[, "Estimate"]), 6), collapse = ',')
          std_errors <- paste(custom_round(as.numeric(allele_summary[, "Std. Error"]), 6), collapse = ',')
          t_values <- paste(custom_round(as.numeric(allele_summary[, "t value"]), 6), collapse = ',')
          p_values <- paste(sapply(as.numeric(allele_summary[, "Pr(>|t|)"]), custom_round, significant_digits = 6), collapse = ',')
          numeric_p_values <- as.numeric(strsplit(p_values, ",")[[1]])
          smallest_p <- min(numeric_p_values, na.rm=T)
          
          result_row <- data.frame(
            Locus = locus_id,
            Alleles = paste(alleles, collapse = ','),
            Betas = betas,
            Std_Errors = std_errors,
            T_Values = t_values,
            P_Values = p_values,
            Smallest_P_Value = smallest_p,
            N_Samples = n_samples)
        }
        else{
          numbers <- sub(".*_", "", cols_to_merge)
          new_col_name <- paste("allele_counts", paste(numbers, collapse = "_"), sep = "_")
          current_data[[new_col_name]] <- rowSums(current_data[, ..cols_to_merge])
          current_data <- current_data %>% select(-cols_to_merge)
          indices <- as.numeric(numbers)
          allele_lengths <- current_data$alt_lengths[1]
          split_alleles <- str_split(allele_lengths, pattern = ",")[[1]]
          alleles_to_combine <- split_alleles[indices]
          ordered_alleles <- sort(as.numeric(alleles_to_combine))
          combined_allele_lengths <- paste(ordered_alleles, collapse = "_")
          allele_identifier <- paste(locus_id, combined_allele_lengths, sep = "_")
          alleles_to_leave <- split_alleles[-indices]
          if(length(cols_to_merge) == length(alt_colnames)){
            alleles <- allele_identifier
          }
          else{
            alleles <- paste(locus_id, alleles_to_leave, sep = "_")
            alleles <- c(alleles, allele_identifier)
          }
          AC_new_col <- sum(current_data[[new_col_name]], na.rm = TRUE)
          if(length(cols_to_merge) == length(alt_colnames) & AC_new_col < AC_min_threshold){
            result_row <- data.frame(
              Locus = locus_id,
              Alleles = paste(alleles, collapse = ','),
              Betas = NA,
              Std_Errors = NA,
              T_Values = NA,
              P_Values = NA,
              Smallest_P_Value = "lowAC",
              N_Samples = NA)
          }
          
          else{
            
            covariate_cols <- covar_names
            if(length(cols_to_merge) == length(alt_colnames)){
              #phenotype
              formula_str <- paste0("phenotype ~ ", new_col_name, " + ", paste(covariate_cols, collapse=" + "))
            }
            else{
              #phenotype
              formula_str <- paste0("phenotype ~ ", paste(alt_colnames[-indices], collapse = " + ")," + ", new_col_name, " + ", paste(covariate_cols, collapse=" + "))
            }
            
            model <- lm(as.formula(formula_str), data = current_data)
            n_samples <- nobs(model)
            model_summary <- summary(model)$coefficients
            existing_colnames <- c(paste(alt_colnames[-indices]), new_col_name)
            allele_summary <- model_summary[existing_colnames, , drop=F]
            betas <- paste(custom_round(as.numeric(allele_summary[, "Estimate"]), 6), collapse = ',')
            std_errors <- paste(custom_round(as.numeric(allele_summary[, "Std. Error"]), 6), collapse = ',')
            t_values <- paste(custom_round(as.numeric(allele_summary[, "t value"]), 6), collapse = ',')
            p_values <- paste(sapply(as.numeric(allele_summary[, "Pr(>|t|)"]), custom_round, significant_digits = 6), collapse = ',')
            numeric_p_values <- as.numeric(strsplit(p_values, ",")[[1]])
            smallest_p <- min(numeric_p_values, na.rm=T)
            
            
            result_row <- data.frame(
              Locus = locus_id,
              Alleles = paste(alleles, collapse = ','),
              Betas = betas,
              Std_Errors = std_errors,
              T_Values = t_values,
              P_Values = p_values,
              Smallest_P_Value = smallest_p,
              N_Samples = n_samples)
            
          }
        }
      }
      results_df <- rbind(results_df, result_row)}
    
    
  }
  return(results_df)
  
}

directory <- "QC"
pattern = "_alt_alleles\\.txt$"
process_grouped_files <- function(directory, pattern, covar_pheno) {
  files <- list.files(path = directory, pattern = pattern, full.names = TRUE)
  all_results <- list()
  column_names <- c("locus", "alt_lengths", samples_list)
  for (file in files) {
    print(file)
    no_alts <- as.numeric(gsub("[^0-9]", "", basename(file)))
    total_rows <- nrow(fread(file, select = 1))  # Get total number of rows in the file
    chunk_size <- 100
    chunks <- ceiling(total_rows / chunk_size)  # Calculate the number of chunks
    
    # Initialize an empty list to store results of each chunk
    chunk_results_list <- list()
    for (chunk_idx in 1:chunks) {
      print(chunk_idx)
      start_row <- (chunk_idx - 1) * chunk_size + 1
      nrows <- ifelse(chunk_idx * chunk_size > total_rows, total_rows - (chunk_idx - 1) * chunk_size, chunk_size)
      genotype_chunk <- fread(file, skip = start_row - 1, nrows = nrows, sep='\t',header = FALSE, dec = '.')  # Read chunk_size lines
      colnames(genotype_chunk) <- column_names
      # Process each chunk
      chunk_results <- process_and_regress(genotype_chunk, covar_pheno, no_alts)
      chunk_results_list[[chunk_idx]] <- chunk_results
    }
    
    # Combine results from all chunks for the current file
    results <- rbindlist(chunk_results_list, use.names = TRUE)
    fwrite(results, paste0("results/chunks/", no_alts, "_no_alts_results.tsv"), sep = "\t")
    all_results[[no_alts]] <- results
  }
  
  # Combine results from all files and write to a single file
  final_results_df <- rbindlist(all_results, use.names = TRUE)
  fwrite(final_results_df, paste0("results", "/final_combined_regression_results.tsv"), sep = "\t")
}
process_grouped_files(directory = "QC", pattern = "_alt_alleles\\.txt$", covar_pheno)


