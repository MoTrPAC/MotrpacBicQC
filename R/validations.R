# VALIDATIONS


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Cross-validate assay files (Olink and LAB)
#'
#' @description Checks that values from the results file are available in both the
#' metadata analyte/protein and metadata sample files.
#' @param r_o (data.frame) Results data frame.
#' @param m_s (data.frame) Metadata sample data frame.
#' @param m_p (data.frame) Metadata analyte/protein data frame.
#' @param assay_type (character) The type of assay, either `"olink"` or `"lab"`.
#' @param return_n_issues (logical) If `TRUE`, returns the number of issues.
#' @param verbose (logical) If `TRUE` (default), displays messages during the checking process.
#' @return (int) Number of issues identified if `return_n_issues` is `TRUE`.
#' @examples {
#' \dontrun{
#' # For Olink data
#' check_crossfile_validation(r_o = results_olink,
#'                            m_s = metadata_samples_olink,
#'                            m_p = metadata_proteins_olink,
#'                            assay_type = "olink")
#'
#' # For LAB data
#' check_crossfile_validation(r_o = results_lab,
#'                            m_s = metadata_samples_lab,
#'                            m_p = metadata_analyte_lab,
#'                            assay_type = "lab")
#' }
#' }
#' @export
check_crossfile_validation <- function(r_o,
                                       m_s,
                                       m_p,
                                       assay_type = c("olink", "lab"),
                                       return_n_issues = FALSE,
                                       verbose = TRUE) {
  
  # Match the assay_type argument
  assay_type <- match.arg(assay_type)
  
  # Initialize issue count
  ic <- 0
  
  # Determine identifier columns based on assay type
  if (assay_type == "olink") {
    analyte_id_col <- "olink_id"
    sample_id_col <- "sample_id"
  } else if (assay_type == "lab") {
    analyte_id_col <- "analyte_name"
    sample_id_col <- "sample_id"
  }
  
  # Validate that required columns are present
  if (!analyte_id_col %in% colnames(r_o)) {
    if (verbose) message("   - (-) `", analyte_id_col, "` column missing in results data frame: FAIL")
    ic <- ic + 1
  }
  if (!sample_id_col %in% colnames(m_s)) {
    if (verbose) message("   - (-) `", sample_id_col, "` column missing in metadata sample data frame: FAIL")
    ic <- ic + 1
  }
  if (!analyte_id_col %in% colnames(m_p)) {
    if (verbose) message("   - (-) `", analyte_id_col, "` column missing in metadata analyte data frame: FAIL")
    ic <- ic + 1
  }
  
  # Proceed only if essential columns are present
  if (ic == 0) {
    # Validate sample IDs
    results_sample_ids <- setdiff(names(r_o), analyte_id_col)
    metadata_sample_ids <- unique(m_s[[sample_id_col]])
    
    # Check for discrepancies in sample IDs
    samples_in_results_not_in_metadata <- setdiff(results_sample_ids, metadata_sample_ids)
    samples_in_metadata_not_in_results <- setdiff(metadata_sample_ids, results_sample_ids)
    
    if (length(samples_in_results_not_in_metadata) > 0) {
      if (verbose) message("   - (-) Samples in results missing from metadata samples: FAIL")
      if (verbose) message("\t\t - ", paste(samples_in_results_not_in_metadata, collapse = "\n\t\t - "))
      ic <- ic + 1
    }
    if (length(samples_in_metadata_not_in_results) > 0) {
      if (verbose) message("   - (-) Samples in metadata samples missing from results: FAIL")
      if (verbose) message("\t\t - ", paste(samples_in_metadata_not_in_results, collapse = "\n\t\t - "))
      ic <- ic + 1
    }
    if (length(samples_in_results_not_in_metadata) == 0 && length(samples_in_metadata_not_in_results) == 0) {
      if (verbose) message("  + (+) All sample IDs match between results and metadata samples: OK")
    }
    
    # Validate analyte IDs
    results_analyte_ids <- r_o[[analyte_id_col]]
    metadata_analyte_ids <- m_p[[analyte_id_col]]
    
    analytes_in_results_not_in_metadata <- setdiff(results_analyte_ids, metadata_analyte_ids)
    analytes_in_metadata_not_in_results <- setdiff(metadata_analyte_ids, results_analyte_ids)
    
    if (length(analytes_in_results_not_in_metadata) > 0) {
      if (verbose) message("   - (-) Analytes in results missing from metadata analytes: FAIL")
      if (verbose) message("\t\t - ", paste(analytes_in_results_not_in_metadata, collapse = "\n\t\t - "))
      ic <- ic + 1
    }
    if (length(analytes_in_metadata_not_in_results) > 0) {
      if (verbose) message("   - (-) Analytes in metadata analytes missing from results: FAIL")
      if (verbose) message("\t\t - ", paste(analytes_in_metadata_not_in_results, collapse = "\n\t\t - "))
      ic <- ic + 1
    }
    if (length(analytes_in_results_not_in_metadata) == 0 && length(analytes_in_metadata_not_in_results) == 0) {
      if (verbose) message("  + (+) All analyte IDs match between results and metadata analytes: OK")
    }
  }
  
  if (return_n_issues) return(ic)
} # End of check_crossfile_validation



# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title check failed samples file for reported missing vial label ids
#'
#' @description check failed samples file for reported missing vial label ids
#' @param input_results_folder (char) input path folder
#' @param verbose (logical) `TRUE` (default) shows messages
#' @return (vector) failed reported ids
#' @export
check_failedsamples <- function(input_results_folder,
                                verbose = TRUE){
  
  filepattern <- "metadata_failedsamples.*.txt"
  
  # Get file matching pattern
  file_metametabolites <- list.files(input_results_folder,
                                     pattern=filepattern,
                                     full.names=TRUE,
                                     recursive = TRUE,
                                     ignore.case = TRUE)
  
  # Check if file is found and deal with many files
  if(length(file_metametabolites) != 1){
    if(length(file_metametabolites) >= 1){
      if(verbose) message("   - (-) `open_file`: more than one file detected: FAIL")
      if(verbose) message("\n     - ", paste0("`",file_metametabolites,"`", collapse = "\n     - "))
    }else{
      if(verbose) message("   + ( ) File [`", filepattern, "`] not found")
      if(verbose) message("   + ( ) NO FAILED SAMPLES reported")
    }
    flag <- FALSE
    return(NULL)
  }else{
    flag <- TRUE
    ofile <- read.delim(file_metametabolites[1], stringsAsFactors = FALSE, check.names = FALSE)
  }
  
  if(flag){
    if(nrow(ofile) == 0){
      if(verbose) message("   + ( ) NO FAILED SAMPLES reported")
      return(NULL)
    }else{
      if("sample_id" %in% colnames(ofile)){
        if(verbose) message("   + ( ) Failed samples reported:\n\t - ", paste(ofile$sample_id, collapse = "\n\t - ") )
        return(as.character(ofile$sample_id))
      }else{
        if(verbose) message("   - (-) `sample_id` column not found: FAIL")
        return(NULL)
      }
    }
  }
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title check metadata phase file
#'
#' @description check the existence of the metadata phase file
#' @param input_results_folder (char) input path folder
#' @param verbose (logical) `TRUE` (default) shows messages
#' @return (logical) `TRUE` exist, `FALSE` does not
#' @export
#' 
check_metadata_phase_file <- function(input_results_folder, 
                                      verbose){
  
  batch <- get_full_path2batch(input_results_folder)
  
  file_phase <- list.files(normalizePath(batch),
                           pattern="metadata_phase.txt",
                           ignore.case = TRUE,
                           full.names=TRUE,
                           recursive = TRUE)
  
  # To be adjusted if two different batches are provided:
  if ( (purrr::is_empty(file_phase)) ){
    if(verbose) message("- (-) `BATCH#_YYYYMMDD/metadata_phase.txt` file does not exist: FAIL")
    return(FALSE)
  }else{
    if(length(file_phase) > 1){
      if(verbose) message("- (-) `More than one `metadata_phase.txt` file available. Only one is valid (place the valid one in the BATCH folder): FAIL")
      return(FALSE)
    }else{
      return(TRUE) 
    }
  }
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' Check for Missing Values in a Data Frame Column
#'
#' This function checks for missing values in a specified column of a data frame.
#' It returns TRUE if there are no missing values in the column, and FALSE otherwise.
#'
#' @param df A data frame in which the column to be checked is located.
#' @param column The name of the column to check for missing values, as a string.
#'
#' @return A boolean value; TRUE if the specified column has no missing values, FALSE if it does.
#'
#' @examples
#' data <- data.frame(a = c(1, 2, NA, 4), b = c("A", "B", "C", "D"))
#' check_missing_values(data, "a") # returns TRUE
#' check_missing_values(data, "b") # returns FALSE
#'
#' @export
check_missing_values <- function(df, column) {
  if (!is.data.frame(df)) {
    stop("The first argument must be a data frame.")
  }
  
  if (!column %in% names(df)) {
    stop("The specified column does not exist in the data frame.")
  }
  
  # Check for missing values
  return(any(is.na(df[[column]])))
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Validate vial labels from DMAQC
#'
#' @description validate vial label from DMAQC
#' @param vl_submitted (vector) results df
#' @param dmaqc_shipping_info (data.frame) dmaqc shipping information
#' @param tissue_code (char) tissue code
#' @param cas (char) CAS code
#' @param phase (char) phase code
#' @param failed_samples (char) metadata_metabolites df
#' @param return_n_issues (logical) if `TRUE` returns the number of issues
#' @param out_qc_folder (char) output qc folder (it creates the folder if it doesn't exist)
#' @param outfile_missed_viallabels (char) file name for missed vial labels
#' @param verbose (logical) `TRUE` (default) shows messages
#' @return (int) number of issues identified
#' @export
check_viallabel_dmaqc <- function(vl_submitted,
                                  dmaqc_shipping_info,
                                  tissue_code,
                                  cas,
                                  phase,
                                  failed_samples,
                                  out_qc_folder = NULL,
                                  outfile_missed_viallabels,
                                  return_n_issues = FALSE,
                                  verbose = TRUE){
  
  # issue_count
  ic <- NA
  
  # Remove redundant samples
  vl_submitted <- unique(vl_submitted[!grepl("\\.", vl_submitted)])
  
  # Adjustment for Gerszten lab
  
  if(tolower(cas) == "broad_rg"){
    cas <- "broad"
  }
  
  # There might be multiple phases to check: load both
  ph <- unlist(strsplit(phase, split = "\\|"))
  dmaqc_labels <- vector()
  month <- NULL
  tr <- NULL
  sp <- NULL
  for(i in 1:length(ph)){
    eph <- ph[i]
    if (grepl("HUMAN", eph)) {
      n_hyphens <- stringr::str_count(eph, "-")
      if (n_hyphens == 2) {
        # this must be HUMAN-MAIN-TR## FORMAT
        if (!grepl("^HUMAN-MAIN-TR\\d{2}$", eph)) {
          stop("PROBLEM WITH THE PHASE: ", eph, ": expected format is HUMAN-MAIN-TR## (e.g., HUMAN-MAIN-TR01)")
        }
        sp <- gsub("(.*)(-)(.*)(-)(.*)", "\\1", eph)
        tr <- gsub("(.*)(-)(.*)(-)(.*)", "\\5", eph)
      } else if (n_hyphens == 1) {
        # HUMAN-PRECOVID only
        if (!grepl("^HUMAN-PRECOVID$", eph)) {
          stop("PROBLEM WITH THE PHASE: ", eph, ": not a valid HUMAN phase. Expected HUMAN-PRECOVID or HUMAN-MAIN-TR## (e.g., HUMAN-MAIN-TR01)")
        }
        sp <- gsub("(.*)(-)(.*)", "\\1", eph)
        tr <- "00"
      } else if (n_hyphens == 0) {
        # Plain HUMAN
        sp <- eph
        tr <- "00"
      } else{
        warning(paste("PROBLEM WITH THE PHASE:", eph, ": it doesn't contain a valid format for HUMAN phase"))
      }
    } else if (grepl("PASS", eph)) {
      sp <- gsub("(.*)(-)(.*)", "\\1", eph)
      month <- gsub("(.*)(-)(.*)", "\\3", eph)
      month <- as.integer(month)
    }

    dmaqc_shipping_df <- read.delim(dmaqc_shipping_info, stringsAsFactors = FALSE)
    
    if(tolower(sp) == "human"){
      dmaqc_labels_temp <- dmaqc_shipping_df$vial_label[which(
        dmaqc_shipping_df$bic_tissue_code == tissue_code &
          dmaqc_shipping_df$site_code == tolower(cas) &
          dmaqc_shipping_df$phase == sp & 
          dmaqc_shipping_df$tranche == tr
      )]
    }else{
      dmaqc_labels_temp <- dmaqc_shipping_df$vial_label[which(
        dmaqc_shipping_df$bic_tissue_code == tissue_code &
          dmaqc_shipping_df$site_code == tolower(cas) &
          dmaqc_shipping_df$phase == sp &
          dmaqc_shipping_df$animal_age == month
      )]
    }

    if(i == 1){
      dmaqc_labels <- as.character(dmaqc_labels_temp)
    }else{
      dmaqc_labels <- append(dmaqc_labels, as.character(dmaqc_labels_temp))
    }
  }
  
  if( length(dmaqc_labels) == 0){
    if(verbose) message("  + (+) DMAQC CHECK POINT: sample IDs not available in DMAQC dataset. Most frequent cause of the error: 
                        - Does the tissue code for this folder structure contain the right tissue code?
                        - Are you using the right phase code? E.g., 'human', or 'pass1a-06'
                        - Did you provide the right code for the cas site? (for example, `broad`, instead of `broad_prot`)
                        
                        Otherwise, it needs to be revised with DMAQC")
    ic <- "NOT_AVAILABLE"
  }else{
    # Report summary counts for clarity
    n_expected <- length(dmaqc_labels)
    n_submitted <- length(vl_submitted)
    n_matched <- length(intersect(vl_submitted, dmaqc_labels))
    if(verbose) message("   + ( ) DMAQC summary: ", n_expected, " expected, ", n_submitted, " submitted, ", n_matched, " matched")
    
    if( setequal(vl_submitted, dmaqc_labels) ){
      if(verbose) message("  + (+) DMAQC CHECK POINT: samples sent to CAS have been processed: OK")
      ic <- "OK"
    }else{
      # Initialize ic as OK, will be set to FAIL if issues found
      ic <- "OK"
      
      # CHECK: samples expected by DMAQC but not in submission
      samples_missed <- setdiff(dmaqc_labels, vl_submitted)
      if( !(is.null(failed_samples) & purrr::is_empty(samples_missed)) ) {
        if( all(samples_missed %in% failed_samples) ){
          if(verbose) message("  + (+) DMAQC CHECK POINT: samples sent to CAS have been processed (with known issues for some samples): OK")
        }else{
          samplesmissedonly <- samples_missed[!(samples_missed %in% failed_samples)]
          if(verbose){
            message("   - (-) DMAQC CHECK POINT: samples not found in `metadata_results`: FAIL")
            message("\t - ", paste(samplesmissedonly, collapse = "\n\t - "))
          }
          missed_out <- data.frame(vial_label = samplesmissedonly)
          missed_out$cas <- cas
          
          # Create output folder
          if (is.null(out_qc_folder)){
            out_qc_folder <- getwd()
          }else{
            out_qc_folder <- create_folder(out_qc_folder)
          }
          
          out_plot_large <- file.path(normalizePath(out_qc_folder), paste0(outfile_missed_viallabels,"-missed_viallabels-in-cas.txt"))
          write.table(missed_out, out_plot_large, row.names = FALSE, sep = "\t", quote = FALSE)
          if(verbose) message("   - ( ) File `", paste0(outfile_missed_viallabels,"-missed_viallabels-in-cas.txt"), "` available with missed vial labels")
          ic <- "FAIL"  
        }
      }else{
        if( !purrr::is_empty(samples_missed) ){
          if(verbose){
            message("   - (-) DMAQC CHECK POINT: samples not found in `metadata_results`: FAIL")
            message("\t - ", paste(samples_missed, collapse = "\n\t - "))
          }
          missed_out <- data.frame(vial_label = samples_missed)
          missed_out$cas <- cas
          out_plot_large <- file.path(normalizePath(out_qc_folder), paste0(outfile_missed_viallabels,"-missed_viallabels-in-cas.txt"))
          write.table(missed_out, out_plot_large, row.names = FALSE, sep = "\t", quote = FALSE)
          if(verbose) message("   - ( ) File ", paste0(outfile_missed_viallabels,"-missed_viallabels-in-cas.txt"), " available with missed vial labels")
          ic <- "FAIL"
        }
      }
      # CHECK: extra samples coming in a submission (not available in DMAQC)
      samples_extra <- setdiff(vl_submitted, dmaqc_labels)
      if(!purrr::is_empty(samples_extra)){
        if(verbose){
          message("   - (-) DMAQC CHECK POINT: CAS SITE IS PROVIDING ", length(samples_extra), " SAMPLE IDS THAT ARE NOT IN DMAQC: REVISE!")
          message("\t - ", paste(samples_extra, collapse = "\n\t - "))
        }
        ic <- "FAIL"
      }
    }
  }
  
  if(return_n_issues) return(ic)
}


#' @title extract ASSAY from input folder path
#'
#' @description extract ASSAY from input folder path. The assay folder
#' (right after the tissue folder) must be exactly one of the assay codes:
#' for example, `STER_typo` is not recognized as `STER`.
#' @param input_results_folder (char) input_results_folder path
#' @return (vector) ASSAY code
#' @export
validate_assay <- function(input_results_folder){

  # The lookahead requires the folder name to end after the code
  assay <- stringr::str_extract(string = input_results_folder,
                                pattern = "(?<=T\\d{2}[/\\\\])(IONPNEG|RPNEG|RPPOS|HILICPOS|LRPPOS|LRPNEG|3HIB|AA|AC_DUKE|ACOA|BAIBA|CER_DUKE|KA|NUC|OA|SPHM|OXYLIPNEG|ETAMIDPOS|AC_MAYO|AMINES|CER_MAYO|TCA|STER|LAB_GLC|LAB_INS|PROT_PH|PROT_PR|PROT_AC|PROT_UB|PROT_OL|PROT_OX|LAB_CK|LAB_CRT|LAB_CONV)(?=[/\\\\]|$)")
  if(is.na(assay)){
    stop("ASSAY not found in the folder structure")
  }else{
    return(assay)
  }
}

#' @title extract BATCH_YYYYMMDD folder
#'
#' @description extract BATCH_YYYYMMDD folder from input folder path.
#' Expects the format \code{BATCH#_YYYYMMDD} (batch number required).
#' As a legacy exception, \code{PROT_AC} paths also accept
#' \code{BATCH_YYYYMMDD} (no batch number) to support the historical
#' folder \code{broad/PASS1A-06/T58/PROT_AC/BATCH_20190828/}.
#' @param input_results_folder (char) input_results_folder path
#' @return (vector) BATCH_YYYYMMDD folder name
#' @export
validate_batch <- function(input_results_folder){
  
  # PROT_AC legacy exception: batch number is optional
  is_prot_ac <- grepl("[/\\\\]PROT_AC[/\\\\]", input_results_folder)
  
  if(is_prot_ac){
    pattern <- "(.*[/\\\\]BATCH\\d{0,2}\\_\\d{8})[/\\\\]"
  }else{
    pattern <- "(.*[/\\\\]BATCH\\d{1,2}\\_\\d{8})[/\\\\]"
  }
  
  batch_folder <- stringr::str_extract(string = input_results_folder, 
                                       pattern = pattern)
  
  if(is.na(batch_folder)){
    stop("`BATCH#_YYYYMMDD` folder is not recognized in the folder structure.")
  }else{
    return(batch_folder)
  }
}


#' @title validate cas code
#'
#' @description validate CAS code
#' @param cas (char) cas code
#' @export
validate_cas <- function(cas){
  valid_cas_sites <- c("mssm",
                       "broad_met",
                       "bic",
                       "emory",
                       "mayo",
                       "stanford",
                       "umichigan",
                       "gtech",
                       "duke",
                       "pnnl",
                       "broad_prot",
                       "broad_rg")
  if(!(cas %in% valid_cas_sites)){
    stop("cas: <", cas, "> is not valid. Must be one of the following:\n - ", paste(valid_cas_sites, collapse = "\n - "))
  }
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Validate date-time format in a data frame column
#' 
#' @description
#' This function validates that all the values in a specified column of a given data frame
#' adhere to the date-time format: "MM/DD/YYYY HH:MM:SS AM/PM". If any value does not comply 
#' with this format, it prints out those values.
#' 
#' @param df A data frame containing the column to be validated.
#' @param column_name The name of the column in `df` which contains the date-time values.
#' @param verbose Logical. If TRUE, messages are printed to the console.
#' 
#' @return 
#' This function returns the number of issues detected
#' 
#' @examples 
#' 
#' df <- data.frame(id = 1:6,
#'                  datetime = c("12/31/2023 11:59:59 PM", "01/01/2024 00:00:00 AM", 
#'                                "02/29/2024 12:00:00 PM", "13/01/2024 01:00:00 PM", 
#'                                "02/28/2024 24:00:00 PM", "02/30/2024 12:00:00 PM"))
#' validate_dates_times(df, "datetime", TRUE)
#' 
#' @export
validate_dates_times <- function(df, column_name, verbose = TRUE) {
  
  # issue count
  ic <- 0
  
  # Check if the column exists in the dataframe
  if (!column_name %in% names(df)) {
    stop(paste("Column", column_name, "does not exist in the data frame."))
  }
  
  # Check NA and empty values:
  icna <- validate_na_empty(df = df, col_name = column_name, verbose = verbose)
  ic <- ic + icna
  
  # Validate the dates with the specified format
  datetime_values <- df[[column_name]]
  parsed_datetimes <- lubridate::parse_date_time(datetime_values, 
                                                 orders = c("mdy HM", 
                                                            "mdy HMp", 
                                                            "mdy H:M:S",
                                                            "m/d/y h:M:s a", 
                                                            "m/d/y h:M a",
                                                            "mdY h:M:S p"), 
                                                 quiet = TRUE)
  
  # Detect incorrect format
  incorrect_format <- is.na(parsed_datetimes)
  
  # Print the incorrect dates
  incorrect_values <- datetime_values[incorrect_format]
  if (length(incorrect_values) > 0) {
    if(verbose) message("   - (-)`", column_name, "`: Values in incorrect format: `", paste(incorrect_values, collapse = ", "), "`")
      ic <- ic + 1
  }else{
    if(verbose) message("  + (+) All dates are valid.")
  }
  
  # Return the result
  return(ic)
}


#' @title Validate 'lc_column_id' column
#'
#' @description
#'  This function checks the 'lc_column_id' column of a provided data frame
#' to ensure that it exists, contains no NA values, and contains no spaces
#' in its entries. It also reports the number of unique values in the column.
#'
#' @param df A data frame that should contain the 'lc_column_id' column.
#' @param column_name The name of the column in `df` which contains the date-time values.
#' @param verbose A logical indicating whether to print informative messages.
#' Default is TRUE.
#'
#' @return An invisible NULL. The function is used mainly for its side effects
#' (i.e., printing validation results).
#'
#' @examples
#' df <- data.frame(lc_column_id = c("id1", "id2", "id3", "id1", "id 2", NA))
#' validate_lc_column_id(df, column_name = "lc_column_id")
#' 
#' @export
validate_lc_column_id <- function(df, 
                                  column_name, 
                                  verbose = TRUE) {
  
  # issue counter
  ic <- 0
  
  # Check if the column exists in the dataframe
  if (!column_name %in% names(df)) {
    stop(paste("Column", column_name, "does not exist in the data frame."))
  }
  
  # Check NA and empty values:
  icna <- validate_na_empty(df = df, col_name = column_name, verbose = verbose)
  ic <- ic + icna
  
  # check for spaces in values
  if (any(grepl(" ", df[[column_name]]))) {
    if(verbose) message("   - (-) Spaces detected in column `", column_name, "`: FAIL")
    ic <- ic + 1
  }
  
  # report number of unique values
  num_unique <- length(unique(df[[column_name]]))
  if(verbose) message(paste("   - ( ) Number of unique values in column `", column_name, "`: ", num_unique))
  if(num_unique > 3){
    if(verbose) message(paste("   - (!) Warning: the number of LC columns might be too high. Please, revise "))
  }
  
  return(ic)
}


#' Validate Column for NA and Empty Values
#'
#' This function checks if a specified column in a data frame contains either NA or empty values.
#'
#' @param df A data frame.
#' @param col_name A character string specifying the name of the column to check.
#' @param verbose A logical indicating whether to print informative messages. Default is TRUE.
#'
#' @return Number of issues
#'
#' @examples
#' df <- data.frame(A = c("a", "", NA, "d"), B = 1:4)
#' validate_na_empty(df, "A")
#'
#' @export
validate_na_empty <- function(df, col_name, verbose = TRUE) {
  
  # issue count
  ic <- 0
  
  # check if col_name is in column names
  if (!col_name %in% colnames(df)) {
    if(verbose) message(paste("   - (-) Column `", col_name, "` not found in the data frame: FAIL"))
    stop("This column ", col_name, " does not exist")
  }
  
  # check for NA values
  if (any(is.na(df[[col_name]]))) {
    if(verbose) message(paste("   - (-) NA values detected in column `", col_name, "`: FAIL"))
    ic <- ic + 1
  }
  
  # check for empty values
  # check for empty values, ignoring NA
  if (any(df[[col_name]][!is.na(df[[col_name]])] == "")) {
    if(verbose) message(paste("   - (-) Empty values detected in column `", col_name, "`: FAIL"))
    ic <- ic + 1
  }
  
  return(ic)
}


#' @title Extract PHASE from input folder path
#'
#' @description extract ASSAY from input folder path
#' @param input_results_folder (char) input_results_folder path
#' @param return_phase (char) return the phase only if `TRUE` (default)
#' @return (vector) PHASE code
#' @export
validate_phase <- function(input_results_folder, return_phase = TRUE){
  phase <- stringr::str_extract(string = input_results_folder,
                                pattern = "(PASS1A-06|PASS1A-18|PASS1B-06|PASS1B-18|PASS1C-06|PASS1C-18|PASS1AC-06|HUMAN-PRECOVID|HUMAN)(?=[/\\\\]|$)")
  if( is.na(phase) | phase == "NA" ){
    msg <- "- (-) Project phase is not found in the folder structure. Expected phases: PASS1A-06, PASS1A-18, PASS1B-06, PASS1B-18, PASS1C-06, PASS1C-18, PASS1AC-06, HUMAN, HUMAN-PRECOVID."
    if( grepl("HUMAN", input_results_folder, ignore.case = TRUE) ){
      msg <- paste0(msg, " Note: the valid HUMAN folder is 'HUMAN' (not HUMAN-MAIN-TR##). The HUMAN-MAIN-TR## phase must be specified in metadata_phase.txt")
    }
    stop(msg)
  }else{
    if(return_phase) return(phase)
  }
}


#' @title extract PROCESSED_YYYYMMDD folder from input folder path
#'
#' @description extract PROCESSED_YYYYMMDD folder from input folder path
#' @param input_results_folder (char) input_results_folder path
#' @return (vector) PROCESSED_YYYYMMDD folder name
#' @export
validate_processFolder <- function(input_results_folder){

  processfolder <- stringr::str_extract(string = input_results_folder, pattern = "PROCESSED_[0-9]+")

  if(is.na(processfolder)){
    processfolder <- stringr::str_extract(string = input_results_folder, pattern = "(BIC){0,1}RESULTS_[0-9]+")
  }

  if(is.na(processfolder)){
    stop("`PROCESS_YYYYMMDD` or `RESULTS_YYYYMMDD` folder is not recognize in the folder structure")
  }else{
    return(processfolder)
  }
}


#' @title extract and validate TISSUE CODE from input folder path
#'
#' @description extract and validate TISSUE CODE from input folder path
#' @param input_results_folder (char) input_results_folder path
#' @return (vector) PHASE code
#' @export
validate_tissue <- function(input_results_folder){
  tissue_code <- gsub("(.*)(T[0-9]{2,3})(.*)", "\\2", input_results_folder)

  if(!tissue_code %in% MotrpacBicQC::bic_animal_tissue_code$bic_tissue_code){
    stop("tissue_code: `", tissue_code, "` is not valid. Must be one of the following codes (check data object `MotrpacBicQC::bic_animal_tissue_code`):\n- ", paste(MotrpacBicQC::bic_animal_tissue_code$bic_tissue_code, collapse = ", "))
  }else{
    return(tissue_code)
  }
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title validate a phase with two phases (pass1a and 1c)
#' 
#' @description This function only works to validate two phases reported
#' as for example, 'PASS1A-06|PASS1C-06' using the separator '|'
#' @param phase_details (char) expected output of `set_phase`
#' @param verbose (logical) `TRUE` (default) shows messages
#' @return (char) the expected phase_details function
#' @export
validate_two_phases <- function(phase_details,
                                verbose = TRUE){
  
  if( !grepl("\\|", phase_details) ) 
    stop("This function only validate two phases submitted (e.g PASS1A-06|PASS1C-06), i.e., the variable does not contain the separator '|' required to report two phases")
  
  phase1 <- gsub("(PASS1[A|C]\\-\\d{2})(|.*)", "\\1", phase_details)
  validate_phase(phase1, return_phase = FALSE)
  phase2 <- gsub("(.*|)(PASS1[A|C]\\-\\d{2})", "\\2", phase_details)
  validate_phase(phase2, return_phase = FALSE)
  # only pass1a and 1c expected for this case]
  pass1st <- gsub("(PASS1[A|C])(\\-\\d{2}|.*)", "\\1", phase_details)
  age1st <- gsub("(PASS1[A|C]\\-)(\\d{2})(|.*)", "\\2", phase_details)
  pass2nd <- gsub("(.*|)(PASS1[A|C])(\\-\\d{2})", "\\2", phase_details)
  age2nd <- gsub("(.*|)(PASS1[A|C]\\-)(\\d{2})", "\\3", phase_details)
  
  if(age1st != age2nd){
    stop(paste(phase_details), ": the phase ages reported in `metadata_phase.txt` don't match for these 2 phases: MUST BE CORRECTED")
  }
  if(pass1st == pass2nd){
    stop(paste(phase_details), ": the two reported phases in `metadata_phase.txt` are the same: MUST BE CORRECTED")
  }
  if(verbose) return("Two phases reported and they are ok")
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title validate several phases reported in `metadata_phase.txt`
#'
#' @description Validate a pipe separated combination of phases, dispatching to
#' the right set of rules:
#' - Animal: only the `PASS1A-##|PASS1C-##` pair is supported
#' (see `validate_two_phases()`)
#' - Human: every phase must be either `HUMAN-PRECOVID` or `HUMAN-MAIN-TR##`,
#' and no phase can be reported twice. Any number of phases is accepted.
#'
#' Human and animal phases cannot be combined: it throws an error.
#' @param phase_details (char) expected output of `set_phase`
#' @param verbose (logical) `TRUE` (default) shows messages
#' @return (char) validation message (only if `verbose = TRUE`)
#' @export
validate_multiple_phases <- function(phase_details,
                                     verbose = TRUE){

  if( !grepl("\\|", phase_details) )
    stop("This function only validates several phases submitted (e.g PASS1A-06|PASS1C-06 or HUMAN-MAIN-TR01|HUMAN-MAIN-TR02), i.e., the variable does not contain the separator '|' required to report several phases")

  phases <- trimws(unlist(strsplit(phase_details, "\\|")))

  # `strsplit()` drops a trailing empty field, so leading/trailing/duplicated
  # separators must be detected on the original string
  if( any(!nzchar(phases)) || grepl("^\\s*\\||\\|\\s*$|\\|\\s*\\|", phase_details) ){
    stop(paste(phase_details), ": empty phase reported in `metadata_phase.txt` (check the '|' separators): MUST BE CORRECTED")
  }

  is_human <- grepl("^HUMAN", phases, ignore.case = TRUE)

  if( all(is_human) ){
    # Validates the format of every phase and detects duplications
    generate_human_phase_details(phases = phases)
    if(verbose) return("Human phases reported and they are ok")
    return(invisible(NULL))
  }

  if( any(is_human) ){
    stop(paste(phase_details), ": human and animal phases cannot be combined in `metadata_phase.txt`: MUST BE CORRECTED")
  }

  # `validate_two_phases()` only extracts the first and last PASS1A/PASS1C
  # tokens, so the animal pair must be checked explicitly. Otherwise a third
  # phase goes through unnoticed and generates an invalid phase details
  # (e.g. PASS1A-06|PASS1B-06|PASS1C-06 generates `pass1ac-06|PASS1B-06`)
  if( length(phases) != 2 || !all(grepl("^PASS1[AC]-\\d{2}$", phases, ignore.case = TRUE)) ){
    stop(paste(phase_details), ": only the animal PASS1A-##|PASS1C-## pair is supported in `metadata_phase.txt`: MUST BE CORRECTED")
  }

  validate_two_phases(phase_details = phase_details, verbose = verbose)
}

# Internal: TRUE for each value that follows the official UniProt accession
# format (https://rest.uniprot.org/help/accession_numbers), anchored so the
# whole value must match.
is_uniprot_accession <- function(x) {
  grepl("^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$", x)
}

# Internal: GET a UniProt REST URL. If UniProt rate-limits the request
# (HTTP 429), has a server error (HTTP 5xx) or cannot be reached, wait and
# retry once (for a 429, wait the `Retry-After` seconds, at most 120).
# Returns list(status, body); `status` is NA when there was no connection.
uniprot_request <- function(url, follow_redirects = TRUE) {
  agent <- tryCatch(paste0("MotrpacBicQC/", utils::packageVersion("MotrpacBicQC")),
                    error = function(e) "MotrpacBicQC")
  for (attempt in 1:2) {
    response <- tryCatch(httr::GET(url,
                                   httr::user_agent(agent),
                                   httr::config(followlocation = as.integer(follow_redirects)),
                                   httr::timeout(60)),
                         error = function(e) NULL)
    status <- NA_integer_
    body <- ""
    wait <- 5
    if (!is.null(response)) {
      status <- httr::status_code(response)
      body <- httr::content(response, as = "text", encoding = "UTF-8")
      if (length(body) != 1 || is.na(body)) body <- ""
      retry_after <- suppressWarnings(as.numeric(httr::headers(response)[["retry-after"]]))
      if (length(retry_after) == 1 && !is.na(retry_after)) wait <- min(retry_after, 120)
    }
    if (attempt == 2 || !(is.na(status) || status == 429 || status >= 500)) break
    message("\t  UniProt did not answer (", ifelse(is.na(status), "no connection", paste("HTTP", status)),
            "). Retrying in ", wait, " seconds")
    Sys.sleep(wait)
  }
  list(status = status, body = body)
}

#' Validate UniProt IDs
#'
#' Checks that every ID in a vector is the accession of an active UniProtKB
#' entry.
#'
#' The IDs are cleaned first: `NA`, empty and whitespace-only values are
#' dropped, values that join several accessions with `_` (for example
#' `P69905_P68871`) are split, and white space around each ID is removed.
#' Each unique ID then goes through three steps:
#'
#' 1. **Format check (offline).** An ID that does not follow the official
#'    UniProt accession format is reported as invalid and is never sent to
#'    UniProt.
#' 2. **Batch query.** The well-formed IDs are sent to the UniProt REST API,
#'    up to 1,000 per request. UniProt returns only the active entries.
#' 3. **Classify the rest.** Each ID that the batch query did not return is
#'    looked up on its own and reported as either not found in UniProt, or
#'    inactive (deleted, merged or demerged, with the accessions that replace
#'    it). Both count as failures.
#'
#' If UniProt rate-limits a request (HTTP 429), has a server error (HTTP 5xx)
#' or cannot be reached, the request is retried once (for a 429, after the
#' number of seconds UniProt asks for). If it still fails, no more requests are
#' sent and the IDs left unchecked are reported as "could not check", not as
#' invalid.
#'
#' @param ids A character vector of potential UniProt IDs.
#'
#' @return `TRUE` if every ID is the accession of an active UniProt entry;
#'   `FALSE` if any ID has an invalid format, is not found in UniProt, is
#'   inactive, or could not be checked. A message lists the IDs in each group.
#'
#' @examples
#' \donttest{
#' # Active entries (insulin and hemoglobin subunit alpha): returns TRUE
#' ids1 <- c("P01308", "P69905", NA, "", " ")
#' if(validate_uniprot_ids_with_uniprot(ids1)) print("Valid UNIPROT IDs")
#' # "iamwrong" does not have the UniProt accession format: returns FALSE
#' ids2 <- c("P01308", "P69905", NA, "", " ", "iamwrong")
#' if(!validate_uniprot_ids_with_uniprot(ids2)) print("Invalid UNIPROT IDs")
#' }
#'
#' @note
#' This function needs an internet connection to reach the UniProt REST API
#' (<https://rest.uniprot.org>). It sends one request per 1,000 IDs, plus one
#' request for each ID that is not an active entry.
#'
#' @export
validate_uniprot_ids_with_uniprot <- function(ids) {

  # Clean: drop NAs, split concatenated IDs, trim white space, drop empty values
  ids <- as.character(ids[!is.na(ids)])
  ids <- trimws(unlist(strsplit(ids, "_")))
  ids <- unique(ids[ids != ""])

  # 1. Format check (offline)
  malformed <- ids[!is_uniprot_accession(ids)]
  to_check <- setdiff(ids, malformed)

  active <- character(0)
  not_found <- character(0)
  inactive <- character(0)  # named by accession, value = reason
  stop_status <- NULL       # set when a request fails: no more requests are sent

  # 2. Batch query: UniProt returns only the active entries
  batches <- split(to_check, ceiling(seq_along(to_check) / 1000))
  for (batch in batches) {
    res <- uniprot_request(paste0("https://rest.uniprot.org/uniprotkb/accessions?accessions=",
                                  paste(batch, collapse = ","),
                                  "&fields=accession&format=tsv"))
    if (!isTRUE(res$status == 200)) {
      stop_status <- res$status
      break
    }
    returned <- trimws(strsplit(res$body, "\n")[[1]][-1]) # first line is the header
    active <- c(active, intersect(batch, returned))
  }

  # 3. Classify the IDs that the batch query did not return
  if (is.null(stop_status)) {
    for (id in setdiff(to_check, active)) {
      # Merged entries answer with a redirect (HTTP 303) to the entry that
      # replaced them: do not follow it, the inactive entry is in the body
      res <- uniprot_request(paste0("https://rest.uniprot.org/uniprotkb/", id, ".json"),
                             follow_redirects = FALSE)
      if (isTRUE(res$status == 404)) {
        not_found <- c(not_found, id)
        next
      }
      entry <- tryCatch(jsonlite::fromJSON(res$body), error = function(e) NULL)
      if (isTRUE(res$status %in% c(200, 303)) && is.list(entry)) {
        if (identical(entry$entryType, "Inactive")) {
          reason <- entry$inactiveReason$inactiveReasonType
          if (is.null(reason)) reason <- "INACTIVE"
          replaced_by <- entry$inactiveReason$mergeDemergeTo
          if (length(replaced_by) > 0) reason <- paste0(reason, ", replaced by ", paste(replaced_by, collapse = ", "))
          inactive[id] <- reason
          next
        }
        if (isTRUE(res$status == 200)) {
          active <- c(active, id)
          next
        }
      }
      stop_status <- res$status
      break
    }
  }
  unchecked <- setdiff(to_check, c(active, not_found, names(inactive)))

  # Report
  if (length(malformed) > 0) {
    message("\t- (-) UNIPROT ENTRIES with an invalid accession format (n = ", length(malformed), "): FAIL")
    message("\t\t - ", paste(malformed, collapse = "\n\t\t - "))
  }
  if (length(not_found) > 0) {
    message("\t- (-) UNIPROT ENTRIES not found in UniProt (n = ", length(not_found), "): FAIL")
    message("\t\t - ", paste(not_found, collapse = "\n\t\t - "))
  }
  if (length(inactive) > 0) {
    message("\t- (-) UNIPROT ENTRIES inactive in UniProt (n = ", length(inactive), "): FAIL")
    message("\t\t - ", paste(names(inactive), inactive, sep = ": ", collapse = "\n\t\t - "))
  }
  if (length(unchecked) > 0) {
    message("\t- (-) Could not reach UniProt (", ifelse(is.na(stop_status), "no connection", paste("HTTP", stop_status)),
            "): ", length(unchecked), " UNIPROT ENTRIES NOT CHECKED: FAIL")
  }

  return(length(malformed) == 0 && length(not_found) == 0 &&
           length(inactive) == 0 && length(unchecked) == 0)
}



#' Validate Dates in a Specified Column of a Data Frame
#'
#' This function checks for the validity of dates in a specified column of a given data frame. 
#' Valid dates are in the format YYYY-MM-DD, with year values between 2018 and
#' the current year (taken from the computer's date, so no update is needed each year),
#' month values between 1 and 12, and day values between 1 and 31. 
#' The function prints a list of invalid dates and a success message if all dates are valid.
#'
#' @title Validate YYYY-MM-DD Dates in a Data Frame
#'
#' @param df A data frame that contains the date information to be validated.
#' @param date_column A character string specifying the name of the column in `df` that contains the dates to be validated.
#' @param verbose A logical value indicating whether or not to print messages (default: `TRUE`).
#'
#' @return number of issues found
#'
#' @examples
#' df <- data.frame(
#'   extraction_date = c("2022-01-31", "2023-12-01", "2025-11-30"),
#'   other_column = 1:3
#' )
#' ic <- validate_yyyymmdd_dates(df, "extraction_date")
#' @export
validate_yyyymmdd_dates <- function(df, date_column, verbose = TRUE) {
  
  # set issue count
  ic <- 0
  
  # Check if date_column exists in df
  if(!(date_column %in% colnames(df))){
    stop(paste0("Column ", date_column, " not found in the data frame."))
    ic <- ic + 1
    return(ic)
  }
  
  # Extract the date column as text: dates written without dashes (20260101)
  # are read as numbers, which would make strsplit() below fail
  date_vector <- as.character(df[[date_column]])
  df[[date_column]] <- date_vector  # so the NA/empty check below also gets text (a Date column would fail there)
  
  # Check NA and empty values:
  icna <- validate_na_empty(df = df, col_name = date_column, verbose = verbose)
  ic <- ic + icna
  
  # Check dash intead of -
  check_dash <- grepl("\\/", date_vector)
  if(any(check_dash)){
    if(verbose) message("   - (-)`", date_column, "`: Invalid dates detected using `/` instead of `-`: ", paste(date_vector[check_dash], collapse = ", "))
    ic <- ic + 1
    return(ic)
  }
  
  # Check for invalid date format
  incorrect_format <- !grepl("^\\d{4}-\\d{2}-\\d{2}$", date_vector)
  
  # Check for invalid year, month, or day. Years must be between 2018 and the
  # current year: a later year must be a typo (only the year is checked, so a
  # later date within the current year still passes). Only dates in the
  # YYYY-MM-DD format are split: the others already fail, and parsing them
  # (for example 2026-Jan-01) would give NA with a coercion warning
  current_year <- as.integer(format(Sys.Date(), "%Y"))
  split_dates <- strsplit(date_vector[!incorrect_format], "-")
  incorrect_components <- rep(FALSE, length(date_vector))
  incorrect_components[!incorrect_format] <- vapply(split_dates, function(date_parts) {
    year <- as.integer(date_parts[1])
    month <- as.integer(date_parts[2])
    day <- as.integer(date_parts[3])
    
    year_out_of_range <- year < 2018 | year > current_year
    month_out_of_range <- month < 1 | month > 12
    day_out_of_range <- day < 1 | day > 31
    
    year_out_of_range | month_out_of_range | day_out_of_range
  }, logical(1))

  # Combine results
  incorrect_dates <- incorrect_format | incorrect_components
  
  if(any(incorrect_dates)){
    if(verbose) message("   - (-) `", date_column, "`: Invalid dates detected: ", paste(date_vector[incorrect_dates], collapse = ", "))
    ic <- ic + 1
  } else {
    if(verbose) message("  + (+) `", date_column, "`: All dates are valid.")
  }
  
  return(ic)
}

