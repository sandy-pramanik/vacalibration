#' VA-calibration
#'
#' This is the main function in the package. It calibrates population-level cause-specific mortality fractions (CSMFs) produced by computer-coded verbal autopsy (CCVA) algorithms on WHO-standardized verbal autopsy (VA) surveys. For VA-calibration, the function utilizes the misclassification matrix inventory \link{CCVA_missmat}.
#'
#' The package seamlessly supports VA-calibration for \href{https://pubmed.ncbi.nlm.nih.gov/25969734/}{EAVA}, \href{https://doi.org/10.1080/01621459.2016.1152191}{InSilicoVA}, and \href{https://doi.org/10.3402/gha.v5i0.19281}{InterVA}, as in their CCVA outputs from \href{https://cran.r-project.org/web/packages/openVA/index.html}{openVA} can be directly provided as input. Only the algorithm name(s), age group, and country name needs to be provided.
#'
#' For other CCVA algorithms, the input expects either an individual by cause matrix, or cause-specific death count vector.
#'
#' When causes in the input do not match the broad causes in the stored CCVA misclassification, then either \code{studycause_map} or the misclassification matrices need to be provided.
#'
#' More generally, this calibrates population-level prevalence derived from single-class predictions of discrete classifiers. For this, users need to provide fixed or uncertainty-quantified misclassification matrices.
#'
#' @param va_data Named list. Algorithm-specific unlabeled data.
#'
#' It expects a named list \code{list("algo1" = algo1_output, "algo2" = algo2_output, ...)}.
#'
#' For VA-calibration, only \code{"eava"}, \code{"insilicova"}, and \code{"interva"} algorithms are allowed for using the stored CCVA misclassification matrices in \code{"CCVA_missmat"}. Otherwise need to provide custom misclassification matrices in \code{missmat} (see more details in \code{missmat}).
#'
#' VA data provided for each algorithm (\code{algo1_output}, \code{algo2_output}, ...) can be
#'    1. CCVA outputs (such as from \code{codEAVA()} in \code{EAVA} for EAVA, and \code{codeVA()} and \code{prepCalibration()} in \code{openVA} for InSilicoVA and InterVA),
#'    2. individual broad cause of death (as output from \code{cause_map}), or
#'    3. a vector of cause-specific death counts.
#'
#' For a general purpose of calibrating categorical classifiers, it expects the output provided for each algorithm (\code{algo1_output}, \code{algo2_output}, ...) are one of the following formats:
#'    1. A binary matrix arranged as individuals along rows and class labels as columns. 1 occurs exactly once for each individual indicating the estimated class label.
#'    2. A vector of label-specific counts. This indicates the estimated number of individuals for each label.
#'
#'
#' @param age_group Character.
#'
#' Required only for VA-calibration if \code{missmat} is not provided, and CCVA misclassification matrices stored in \code{"CCVA_missmat"} are to be used (default).
#'
#' Indicates age group. \code{"neonate"} for deaths within 0-27 days after birth, and \code{"child"} for deaths within 1-59 months.
#'
#'
#' @param country Character.
#'
#' Required only for VA-calibration if \code{missmat} is not provided, and CCVA misclassification matrices stored in \code{"CCVA_missmat"} are to be used (default).
#'
#' Indicates the country \code{va_data} is from. Country-specific calibration is performed for "Bangladesh", "Ethiopia", "Kenya", "Mali", "Mozambique", "Sierra Leone", and "South Africa".
#'
#' Any other country is matched with "other".
#'
#'
#' @param missmat_type Character. Indicates the type of misclassification matrices provided in \code{missmat}.
#'
#' \code{"prior"} (default) Dirichlet priors for each row of the misclassification matrix.
#'
#' \code{"fixed"} A fixed misclassification matrix that is used for calibration.
#'
#' \code{"samples"} Misclassification matrix samples.
#'
#' Uncertainty in the misclassification matrix estimates is propagated only when using \code{"prior"} or \code{"samples"}.
#'
#'
#' @param studycause_map Named character vector. A mapping of causes in \code{va_data} to that in \code{"CCVA_missmat"}.
#'
#' Required only when \code{missmat} is missing, and causes in \code{va_data} differ from or are not a subset of causes in \code{"CCVA_missmat"} (see \code{"CCVA_missmat"} for list of causes).
#'
#' For example, if causes in \code{va_data} for neonates are "cause1", "cause2", "cause3", and "cause4", \code{studycause_map} expects \code{c("cause1" = "pneumonia", "cause2" = "ipre", "cause3" = "other", "cause4" = "other")}.
#'
#'
#' @param missmat Named list. Same structure as \code{va_data}.
#'
#' Not needed when using the misclassification matrices stored in \code{"CCVA_missmat"}. Be sure to specify \code{age_group}, \code{country}, \code{missmat_type}, and \code{studycause_map} accordingly.
#'
#' When causes in \code{va_data} are not a subset of causes in \code{"CCVA_missmat"} and \code{studycause_map} is not provided, \code{missmat} expects a named list as \code{list("algo1" = missmat_algo1, "algo2" = missmat_algo2, ...)}.
#'
#' If \code{missmat_type = "prior"}, each of \code{missmat_algo1}, \code{missmat_algo2}, ... is a matrix arranged as CHAMPS cause X VA cause. Each row of the matrix is a Dirichlet approximation of the respective row of the misclassification matrix. This is structured similar to, for example, \code{CCVA_missmat$neonate$eava$asDirich}.
#'
#' If \code{missmat_type = "fixed"}, each of \code{missmat_algo1}, \code{missmat_algo2}, ... is a misclassification matrix arranged as CHAMPS cause X VA cause. This is structured similar to, for example, \code{CCVA_missmat$neonate$eava$postmean} which contain the posterior mean and uses it as a default.
#'
#' If \code{missmat_type = "samples"}, each of \code{missmat_algo1}, \code{missmat_algo2}, ... is an array arranged as samples X CHAMPS cause X VA cause. Each index along the first dimension is a misclassification matrix sample. This is structured similar to, for example, \code{CCVA_missmat$neonate$eava$postsamples} which are available at \href{https://github.com/sandy-pramanik/CCVA-Misclassification-Matrices}{GitHub repository}.
#'
#' Names and length must be identical to \code{va_data}.
#'
#' For a general purpose of calibrating categorical classifiers, CHAMPS and VA causes are replaced by true and estimated labels.
#'
#'
#' @param donotcalib Named list. List of causes that we do not want to calibrate for each algorithm.
#'
#' Default for VA-calibration is \code{list("eava"="other", "insilicova"="other", "interva"="other")}; that is, cause-specific mortality fractions (CSMF) for \code{"other"} cause is not calibrated.
#'
#' When \code{studycause_map} is provided, all causes in \code{va_data} that are matched with the causes in \code{donotcalib} are not calibrated.
#'
#' Set \code{list("eava"=NULL, "insilicova"=NULL, "interva"=NULL)} if calibration for all causes is desired.
#'
#' For a general purpose of calibrating categorical classifiers, causes are replaced by labels.
#'
#'
#' @param donotcalib_type Character. \code{"learn"} (default) or \code{"fixed"}.
#'
#' For \code{"fixed"}, only broad causes that are provided in \code{"donotcalib"} are not calibrated.
#'
#' For \code{"learn"}, it learns additional causes in \code{"missmat"} that cannot be calibrated.
#'
#' When misclassification rates for a VA cause do not change across CHAMPS causes, the calibration equation becomes underdetermined (see the footnote on pg. 1227 in \href{https://projecteuclid.org/journals/annals-of-applied-statistics/volume-19/issue-2/Modeling-structure-and-country-specific-heterogeneity-in-misclassification-matrices-of/10.1214/24-AOAS2006.full}{Pramanik et al. (2025)}). When \code{donotcalib_type="learn"}, it screens VA causes that do not vary beyond \code{nocalib.threshold}.
#'
#' For a general purpose of calibrating categorical classifiers, causes are replaced by labels.
#'
#'
#' @param nocalib.threshold Numeric in \code{(0,1)}.
#'
#' When \code{donotcalib_type="learn"}, this threshold is used to screen VA causes that are not calibrated.
#'
#' Default: 0.1.
#'
#'
#' @param path_correction Logical. Setting \code{TRUE} improves stability in calibration.
#'
#' Default is \code{TRUE}.
#'
#'
#' @param ensemble Logical. Whether to perform ensemble calibration when outputs from multiple algorithms are provided.
#'
#' Default is \code{TRUE}.
#'
#'
#' @param pshrink_strength Positive numeric. Degree of shrinkage of calibrated CSMF estimate towards uncalibrated estimates.
#'
#' \code{pshrink_strength=0} when \code{path_correction=TRUE}.
#'
#' Defaults to 4 when \code{path_correction=FALSE}.
#'
#'
#' @param nMCMC Positive integer. Total number of posterior samples to perform inference on.
#'
#' Total number of iterations are \code{nBurn + nMCMC*nThin}. Default 5000.
#'
#'
#' @param nBurn Positive integer. Total burn-in in posterior sampling.
#'
#' Total number of iterations are \code{nBurn + nMCMC*nThin}. Default 5000.
#'
#'
#' @param nThin Positive integer. Number of thinning in posterior sampling.
#'
#' Total number of iterations are \code{nBurn + nMCMC*nThin}. Default 1.
#'
#'
#' @param nChain Positive integer. Number of chains for Stan sampling. Default 1.
#'
#'
#' @param nCore Positive integer. Number of cores to run multiple chains in parallel for Stan sampling. Default 1.
#'
#'
#' @param adapt_delta_stan Numeric in \code{(0,1)}. \code{"adapt_delta"} parameter in \code{rstan}. Default 0.9.
#'
#' Influences the behavior of the No-U-Turn Sampler (NUTS), the primary MCMC sampling algorithm in Stan.
#'
#'
#' @param refresh.stan Positive integer. Report progress at every \code{refresh.stan}-th iteration.
#'
#' Default \code{(nBurn + nMCMC*nThin)/10}, that is, at every 10% progress.
#'
#'
#' @param seed Numeric. \code{"seed"} parameter in rstan. Default 1.
#'
#'
#' @param verbose Logical. Reports progress or not. Default is \code{TRUE}.
#'
#'
#' @param saveoutput Logical. Save output or not. Default is \code{TRUE}.
#'
#'
#' @param output_filename Character. Output name to save as. Default \code{vacalibration_out}.
#'
#'
#' @param output_dir Output directory or file path to save at. Default \code{getwd()}, the working directory.
#'
#'
#' @param plot_it Logical. Whether to return comparison plot for summary. Default \code{TRUE}.
#'
#'
#' @return A list with components:
#' \itemize{
#'   \item \code{calib_MCMCout} — Output from Stan fits.
#'   \item \code{p_uncalib} — Uncalibrated estimates of CSMF. It is a matrix arranged as algorithm \out{×} VA causes (estimated labels).
#'   \item \code{p_calib} — Posterior samples of calibrated CSMF. It is an array arranged as algorithm \out{×} samples \out{×} VA causes (or estimated labels).
#'   \item \code{pcalib_postsumm} — Posterior summaries (mean and 95% credible interval) of calibrated CSMF. It is an array arranged as algorithm \out{×} summary measures \out{×} VA causes (or estimated labels).
#'   \item \code{va_deaths_uncalib} — Uncalibrated cause-specific death counts. It is a matrix arranged as algorithm \out{×} VA causes (or estimated labels).
#'   \item \code{va_deaths_calib_algo} — Calibrated cause-specific death counts from algorithm-specific calibration. It is a matrix arranged as algorithm \out{×} VA causes (or estimated labels).
#'   \item \code{va_deaths_calib_ensemble} — Calibrated cause-specific death counts from ensemble calibration. It is a matrix arranged as algorithm \out{×} VA causes (or estimated labels).
#'   \item \code{Mmat_input} — \code{"missmat"} as provided in the input. It is an array arranged as algorithm \out{×} CHAMPS cause (or true labels) \out{×} VA causes (or estimated labels).
#'   \item \code{Mmat_study} — Modified \code{Mmat_input} if \code{studycause_map} is provided. It is an array arranged in the same way as \code{Mmat_input}.
#'   \item \code{Mmat_tomodel} — Modified \code{Mmat_study} if \code{path_correction} is \code{TRUE}. This is used for calibration. It is an array arranged in the same way as \code{Mmat_input} and \code{Mmat_study}.
#'   \item \code{donotcalib_study} — This indicates causes that are not calibrated for each algorithm, as specified in the input \code{donotcalib}. It is a logical matrix arranged as algorithm \out{×} VA causes (or estimated labels).
#'   \item \code{donotcalib_tomodel} — This indicates causes that are not calibrated in each calibration. This is a modified \code{donotcalib_study} if \code{donotcalib_type} is provided and \code{ensemble=TRUE}. It is a logical matrix arranged as algorithm \out{×} VA causes (or estimated labels).
#'   \item \code{calibrated} — \code{TRUE} or \code{FALSE} indicating whether Stan sampling was performed for calibration.
#'   \item \code{lambda_calibpath} — When \code{path_correction=TRUE}, this indicates the degree of shrinkage of CSMF for each algorithm towards uncalibrated estimates. This is a vector of numerics in \code{[0,1]} showing degrees of shrinkage for each algorithm.
#'   \item \code{input} — List of inputs.
#' }
#'
#' @examples
#'
#' \donttest{
#' ######### neonatal deaths in COMSA-Mozambique #########
#' vacalibration::comsamoz_CCVAoutput$neonate$eava  # output from running EAVA
#' vacalibration::comsamoz_CCVAoutput$neonate$insilicova  # output from running InSilicoVA
#' vacalibration::comsamoz_CCVAoutput$neonate$interva  # output from running InterVA
#'
#'
#'
#' ######### Algorithm-Specific Calibration #########
#'
#' # EAVA
#' vacalib_out_eava = vacalibration(va_data = vacalibration::comsamoz_CCVAoutput$neonate[1],
#'                                  age_group = "neonate", country = "Mozambique",
#'                                  saveoutput = FALSE)
#'
#' ## CSMF
#' vacalib_out_eava$p_uncalib   # uncalibrated
#' vacalib_out_eava$p_calib   # calibrated
#' vacalib_out_eava$pcalib_postsumm   # summary of calibrated estimates
#'
#' ## death counts
#' vacalib_out_eava$va_deaths_uncalib   # uncalibrated
#' vacalib_out_eava$va_deaths_calib_algo   # calibrated
#'
#'
#' # InSilicoVA
#' vacalib_out_insilicova = vacalibration(va_data = vacalibration::comsamoz_CCVAoutput$neonate[2],
#'                                        age_group = "neonate", country = "Mozambique",
#'                                        saveoutput = FALSE)
#'
#' ## CSMF
#' vacalib_out_insilicova$p_uncalib   # uncalibrated
#' vacalib_out_insilicova$p_calib   # calibrated
#' vacalib_out_insilicova$pcalib_postsumm   # summary of calibrated estimates
#'
#' ## death counts
#' vacalib_out_insilicova$va_deaths_uncalib   # uncalibrated
#' vacalib_out_insilicova$va_deaths_calib_algo   # calibrated
#'
#'
#' # InterVA
#' vacalib_out_interva = vacalibration(va_data = vacalibration::comsamoz_CCVAoutput$neonate[3],
#'                                     age_group = "neonate", country = "Mozambique",
#'                                     saveoutput = FALSE)
#'
#' ## CSMF
#' vacalib_out_interva$p_uncalib   # uncalibrated
#' vacalib_out_interva$p_calib   # calibrated
#' vacalib_out_interva$pcalib_postsumm   # summary of calibrated estimates
#'
#' ## death counts
#' vacalib_out_interva$va_deaths_uncalib   # uncalibrated
#' vacalib_out_interva$va_deaths_calib_algo   # calibrated
#'
#'
#'
#' ######### Ensemble Calibration #########
#' vacalib_out_ensemble = vacalibration(va_data = vacalibration::comsamoz_CCVAoutput$neonate,
#'                                      age_group = "neonate", country = "Mozambique",
#'                                      saveoutput = FALSE)
#'
#' ## CSMF
#' vacalib_out_ensemble$p_uncalib   # uncalibrated
#' vacalib_out_ensemble$p_calib   # calibrated
#' vacalib_out_ensemble$pcalib_postsumm   # summary of calibrated estimates
#'
#' ## death counts
#' vacalib_out_ensemble$va_deaths_uncalib   # uncalibrated
#' vacalib_out_ensemble$va_deaths_calib_algo   # algorithm-specific calibrated death counts
#' vacalib_out_ensemble$va_deaths_calib_ensemble   # ensemble calibrated death counts
#' }
#'
#' @importFrom stats nlminb
#' @importFrom LaplacesDemon ddirichlet
#'
#' @export
vacalibration <- function(va_data = NULL, age_group = NULL, country = NULL,
                          missmat_type = c("prior", "fixed", "samples")[1], studycause_map = NULL,
                          missmat = NULL,
                          donotcalib = NULL,
                          donotcalib_type = c("learn", "fixed")[1], nocalib.threshold = 0.1,
                          path_correction = TRUE, ensemble = NULL,
                          pshrink_strength = NULL,
                          nMCMC = 5000, nBurn = 5000, nThin = 1,
                          nChain = 1, nCore = 1,
                          adapt_delta_stan = .9, refresh.stan = NULL,
                          seed = 1, verbose = TRUE, saveoutput = FALSE,
                          output_filename = NULL, output_dir = NULL,
                          plot_it = TRUE){


  input.list = as.list(environment())

  # default
  # how frequently print stan sampling status
  if(is.null(refresh.stan)){

    if(verbose){

      refresh.stan = max((nBurn + nMCMC*nThin)/10, 1)

    }else{

      refresh.stan = 0

    }

  }

  # default shrinkage towards uncalibrated csmf estimate
  if(path_correction){

    pshrink_strength = 0

  }else{

    if(is.null(pshrink_strength)) pshrink_strength = 4

  }


  # va_data preparation for input into modular_vacalib() ----
  # rewriting as a list of broad-cause-specific death count vector
  if(is.null(va_data)){

    message("Need 'va_data' input.")
    message("")
    message("Provide VA-only (or unlabeled) data in 'va_data' to calibrate.")
    message("For example, 'va_data'=list('eava'=eava_output, 'insilicova'=insilicova_output, 'interva'=interva_output).")
    message("")
    message("For VA calibration, supply a list of outputs from CCVA algorithms:")
    message("     1. For EAVA, provide output from the codEAVA() function in EAVA package.")
    message("     2. For InSilicoVA and InteVA, provide outputs from the openVA package.")
    stop("")

  }else if(!is.list(va_data)){

    message("'va_data' must be a list.")
    message("For example, 'va_data'=list('eava'=eava_output, 'insilicova'=insilicova_output, 'interva'=interva_output).")
    message("")
    message("For VA-calibration:")
    message("     1. For EAVA, provide output from the codEAVA() function in EAVA package.")
    message("     2. For InSilicoVA and InteVA, provide outputs from the openVA package.")
    stop("")

  }else if(is.null(names(va_data))){

    message("'va_data' must be a named list. Component names indicate CCVA algorithms.")
    message("For example, 'va_data'=list('eava'=eava_output, 'insilicova'=insilicova_output, 'interva'=interva_output).")
    stop("")

  }else{

    if(verbose){

      message("Preparing 'va_data' for calibration ...")

    }

    # message(paste0(names(va_data)))

    va_data_tomodel = va_data
    # print(length(va_data))
    # pb = txtProgressBar(min = 1, max = length(va_data), style = 3)
    for(k in 1:length(va_data)){

      if(length(dim(va_data[[k]]))==2){

        if((ncol(va_data[[k]])==2)&&(isTRUE(all.equal(sum(!(colnames(va_data[[k]]) %in% c("ID", "cause", "cause1"))), 0)))){

          # outputs from EAVA and OpenVA

          ## hard check: whether has columns names like cause_map() outputs
          if(is.null(colnames(va_data[[k]]))){

            message(paste0("'va_data' for ", names(va_data)[k], " algorithm matches output from EAVA or OpenVA."))
            message("Must have 'ID' and 'cause'/'cause1' as column names.")
            stop("")
          }

          # broad-cause specific death count vector
          va_data_tomodel[[k]] = colSums(cause_map(df = va_data[[k]], age_group = age_group))

        }else{

          # outputs from cause_map()

          ## hard checks
          ### whether has column names
          if(is.null(colnames(va_data[[k]]))){

            message(paste0("'va_data' for ", names(va_data)[k], " algorithm matches broad cause mapping."))
            message("Must have broad causes as column names.")
            stop("")
          }

          # ### whether has rownames
          # if(is.null(rownames(va_data[[k]]))){
          #
          #   message("")
          #   message(paste0("Note: Rows of 'va_data' for ", names(va_data)[k], " algorithm doesn't have names."))
          #   message("Assuming they correspond to separate individuals.")
          #   message("")
          #
          # }

          ### whether single-cause
          singlecause.check = apply(X = va_data[[k]], 1,
                                    FUN = function(v){

                                      isFALSE(all.equal(sum(v), 1))|(sum(v!=0)>1)

                                    })

          if(sum(singlecause.check)>=2){

            message(va_data[[k]][singlecause.check,])
            message(paste0("'va_data' for ", names(va_data)[k], " algorithm for these rows does not look like single-cause predictions."))
            stop("")

          }

          # broad-cause specific death count vector
          va_data_tomodel[[k]] = colSums(va_data[[k]])

        }

      }else if(length(dim(va_data[[k]]))==0){

        # broad-cause-specific death counts

        ## hard checks: whether is a count vector
        count.check = sum(va_data[[k]])==sum(floor(va_data[[k]]))
        if(!count.check) {

          message(paste0("'va_data' for ", names(va_data)[k], " algorithm must be a vector of death counts for each broad cause."))
          stop("")

        }


        # broad-cause specific death count vector
        va_data_tomodel[[k]] = va_data[[k]]

      }else{

        message(paste0("Unknown format of 'va_data' for ", names(va_data)[k], " algorithm."))
        message("")
        message("Valid input formats for 'va_data' by algorithm:")
        message("     1. For EAVA: Output of codEAVA() in the EAVA package.")
        message("        For InSilicoVA and InterVA: Output of crossVA() in the openVA package.")
        message("        Matrix structured as individuals X 2")
        message("")
        message("     2. Output of cause_map() function in this package.")
        message("        They are broad cause mapping of outputs from codEAVA(), or crossVA().")
        message("        Matrix structured as individual X broad causes")
        message("")
        message("     3. Vector of broad-cause-specific death counts (column sums of output from cause_map()).")
        stop("")

      }
      # print(va_data_tomodel)

      if(k>1){

        if(isTRUE(all.equal(sort(names(va_data_tomodel[[1]])), sort(names(va_data_tomodel[[k]]))))){

          va_data_tomodel[[k]] = va_data_tomodel[[k]][names(va_data_tomodel[[1]])]

        }else{

          message("Causes specified in 'va_data':")
          message(paste0("For algorithm ", names(va_data_tomodel)[1], ": ", paste0(names(va_data_tomodel[[1]]), collapse = ', ')))
          message(paste0("For algorithm ", names(va_data_tomodel)[k], ": ", paste0(names(va_data_tomodel[[k]]), collapse = ', ')))
          message("Causes in 'va_data' for algorithms ", names(va_data_tomodel)[1]," and ", names(va_data_tomodel)[k]," do not match.")
          stop("")

        }

      }

      # if(verbose){setTxtProgressBar(pb, k)}

    } # end of k loop to prepare va data

    if(verbose){

      message("Preparing 'va_data' for calibration ... Done.")
      message("")

    }

  }
  # print(va_data_tomodel)


  # misclassification matrix for calibration ----
  # missmat.asDirich_study = missmat.fixed_tomodel = NULL
  if(!(missmat_type %in% c("fixed", "prior", "samples"))){

    message("Below are valid options for 'missmat_type':")
    message("     1. 'fixed': Fixed misclassification matrix.")
    message("                 Has nonnegative entries, and each row sums to 1.")
    message("")
    message("     2. 'prior': Prior on the misclassification matrix.")
    message("                 A matrix specifying the Dirichlet prior row by row.")
    message("                 Each row specifies the scale parameters for that row of the misclassification matrix.")
    message("")
    message("     3. 'samples': Misclassification matrix samples.")
    message("                   A 3-dimensional array.")
    message("                   Dimensions respectively represent:")
    message("                       (1) samples,")
    message("                       (2) row of misclassification matrix, and")
    message("                       (3) column of misclassification matrix.")
    stop("")

  }else if(missmat_type=="fixed"){

    ## fixed misclassification matrix ----

    if(is.null(missmat)){

      ### default: CHAMPS ----

      utils::data("CCVA_missmat", package = "vacalibration", envir = environment())

      if(is.null(age_group)){

        message("Since 'missmat' is not provided, provide the age group.")
        message("Must be 'neonate' (for 0-27 days) or 'child' (for 1-59 months).")
        message("Otherwise specify your own misclassification matrix with algorithm names in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      if(is.null(country)){

        message("Since 'missmat' is not provided, specify the country of for the 'va_data'")
        message("Must be 'Bangladesh', 'Ethiopia', 'Kenya', 'Mali', 'Mozambique', 'Sierra Leone', or 'South Africa'.")
        message("Otherwise treated as 'other'.")
        message("If this is not desired, specify your own misclassification matrix with algorithm names in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      if(!all(names(va_data_tomodel) %in% c("eava", "insilicova", "interva"))){

        message("Since 'missmat' is not provided, algorithm names must be either 'eava', 'insilicova', or 'interva' to use stored CHAMPS-based estimates.")
        message("Otherwise specify your own misclassification matrix in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      country_tomodel = ifelse(country %in% names(CCVA_missmat[[1]][[1]]$postmean), country, "other")
      # print(country_tomodel)
      message(paste0("Using ", country_tomodel, "'s misclassification matrix for calibration."))

      Mmat.fixed_input = lapply(1:length(va_data_tomodel),
                                FUN = function(k){

                                  CCVA_missmat[[age_group]][[names(va_data_tomodel)[k]]]$postmean[[country_tomodel]]

                                })
      names(Mmat.fixed_input) = names(va_data_tomodel)
      # print(Mmat.asDirich)
      # print(CCVA_missmat[[age_group]][[names(va_data)[k]]]$asDirich[[ifelse(country %in% CCVA_missmat[[age_group]][[names(va_data)[k]]]$asDirich, country, "other")]])

      if(isTRUE(all.equal(max(table(names(va_data_tomodel[[1]]))), 1))&all(names(va_data_tomodel[[1]]) %in% colnames(Mmat.fixed_input[[1]]))){

        # ## study causes subset of CHAMPS ----
        # Mmat.fixed_tomodel = lapply(1:length(va_data_tomodel),
        #                             FUN = function(k){
        #
        #                               tempmat = Mmat.fixed[[k]][names(va_data_tomodel[[k]]),names(va_data_tomodel[[k]])]
        #                               tempmat = tempmat/rowSums(tempmat)
        #                               rownames(tempmat) = colnames(tempmat) = names(va_data_tomodel[[k]])
        #                               return(tempmat)
        #
        #                             })
        # names(Mmat.fixed_tomodel) = names(va_data_tomodel)

      }else{

        ## study causes outside CHAMPS ----

        if(is.null(studycause_map)){

          message(paste0("Study causes: ", names(va_data_tomodel[[1]])))
          message(paste0("CHAMPS causes: ", colnames(CCVA_missmat[[1]][[1]]$postmean[[1]])))
          message("Study causes are not a subset of CHAMPS causes.")
          message("Either map study causes to CHAMPS causes.")
          message("    For example, 'studycause_map' = c('study_cause1' = 'pneumonia', 'study_cause2' = 'ipre', 'study_cause3' = 'other', ...).")
          message("Or specify your own misclassification matrix in 'missmat'.")
          message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
          stop("")

        }

        if(!is.character(studycause_map)){

          message("'studycause_map' must be of the format: c('study_cause1' = 'pneumonia', 'study_cause2' = 'ipre', 'study_cause3' = 'other', ...)}.")
          stop("")

        }

        if(isFALSE(all(names(va_data_tomodel[[1]]) %in% names(studycause_map)))){

          message(paste0("Match not provided for ", paste0(names(va_data_tomodel[[1]])[which(!(names(va_data_tomodel[[1]]) %in% names(studycause_map)))], collapse = ', ')))
          stop("")

        }

      }

    }else{

      ### user provided ----

      # hard checks
      if(!is.list(missmat)){

        message("'missmat' must be a named list like 'va_data', providing algorithm-specific fixed for misclassification matrices.")
        stop("")

      }else if(is.null(names(missmat))||isFALSE(all.equal(sort(names(missmat)), sort(names(va_data_tomodel))))){

        message("The list 'missmat' must have the same names as 'va_data', representing the algorithms.")
        stop("")

      }else{

        Mmat = missmat[names(va_data_tomodel)]

        for(k in 1:length(Mmat)){

          nonsimplex.entries = apply(Mmat[[k]], 1,
                                     FUN = function(v){

                                       any(v<0)||isFALSE(all.equal(sum(v), 1))

                                     })
          if(sum(nonsimplex.entries)>0){

            message(paste0("Row index in misclassification matrix: ", paste0(which(nonsimplex.entries), collapse = ", "), "."))
            message(paste0("The above rows in the fixed misclassification matrix provided for ", names(va_data_tomodel)[k], " algorithm are not in the simplex."))
            message("Each row of the matrix must be non-negative and sum to 1.")
            stop("")

          }

          if(!is.matrix(Mmat[[k]])) stop(paste0("Fixed misclassification matrix for ", names(Mmat)[k]," algorithm must be a matrix."))
          if(is.null(rownames(Mmat[[k]]))) stop(paste0("Fixed misclassification matrix for ", names(Mmat)[k], " algorithm must have causes as row names."))
          if(is.null(colnames(Mmat[[k]]))) stop(paste0("Fixed misclassification matrix for ", names(Mmat)[k], " algorithm must have causes as column names."))
          if(isFALSE(all.equal(rownames(Mmat[[k]]), colnames(Mmat[[k]]), names(va_data_tomodel[[k]])))) stop("Causes specified in rows and columns of 'missmat' do not match.")

        }

        Mmat.fixed_input = Mmat

      }

    }

  }else if(missmat_type=="prior"){

    ## prior on misclassification matrix ----

    if(is.null(missmat)){

      ### default: CHAMPS ----

      utils::data("CCVA_missmat", package = "vacalibration", envir = environment())
      # print(CCVA_missmat$neonate$eava$postmean$Mozambique)
      # print(CCVA_missmat$neonate$eava$asDirich$Mozambique)

      if(is.null(age_group)){

        message("Since 'missmat' is not provided, provide the age group.")
        message("Must be 'neonate' (for 0-27 days) or 'child' (for 1-59 months).")
        message("Otherwise specify your own misclassification matrix with algorithm names in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      if(is.null(country)){

        message("Since 'missmat' is not provided, specify the country of for the 'va_data'")
        message("Must be 'Bangladesh', 'Ethiopia', 'Kenya', 'Mali', 'Mozambique', 'Sierra Leone', or 'South Africa'.")
        message("Otherwise treated as 'other'.")
        message("If this is not desired, specify your own misclassification matrix with algorithm names in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      if(!all(names(va_data_tomodel) %in% c("eava", "insilicova", "interva"))){

        message("Since 'missmat' is not provided, algorithm names must be either 'eava', 'insilicova', or 'interva' to use stored CHAMPS-based estimates.")
        message("Otherwise specify your own misclassification matrix in 'missmat'.")
        message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
        stop("")

      }

      country_tomodel = ifelse(country %in% names(CCVA_missmat[[1]][[1]]$asDirich), country, "other")
      # print(country_tomodel)
      message(paste0("Using ", country_tomodel, "'s misclassification matrix for calibration."))

      # print(1:length(va_data_tomodel))
      # print(names(va_data_tomodel))
      # print(CCVA_missmat[[age_group]][[names(va_data_tomodel)[1]]]$asDirich[[country_tomodel]])
      Mmat.asDirich_input = lapply(1:length(va_data_tomodel),
                                   FUN = function(k){

                                     # print(k)
                                     # print(CCVA_missmat[[age_group]][[names(va_data_tomodel)[k]]]$asDirich)
                                     # print(ifelse(country %in% names(CCVA_missmat[[age_group]][[names(va_data_tomodel)[k]]]$asDirich), country, "other"))
                                     # return(CCVA_missmat[[age_group]][[names(va_data_tomodel)[k]]]$asDirich[[country_tomodel]])

                                     CCVA_missmat[[age_group]][[names(va_data_tomodel)[k]]]$asDirich[[country_tomodel]]

                                   })
      # print(Mmat.asDirich)
      names(Mmat.asDirich_input) = names(va_data_tomodel)
      # print(Mmat.asDirich)
      # print(CCVA_missmat[[age_group]][[names(va_data)[k]]]$asDirich[[ifelse(country %in% CCVA_missmat[[age_group]][[names(va_data)[k]]]$asDirich, country, "other")]])

      # print(va_data_tomodel)
      if(isTRUE(all.equal(max(table(names(va_data_tomodel[[1]]))), 1))&all(names(va_data_tomodel[[1]]) %in% colnames(Mmat.asDirich_input[[1]]))){

        # ## study causes subset of CHAMPS ----
        # Mmat.asDirich_study = lapply(1:length(va_data_tomodel),
        #                              FUN = function(k){
        #
        #                                tempmat = Mmat.asDirich_input[[k]][names(va_data_tomodel[[k]]),names(va_data_tomodel[[k]])]
        #                                rownames(tempmat) = colnames(tempmat) = names(va_data_tomodel[[k]])
        #                                return(tempmat)
        #
        #                              })
        # names(Mmat.asDirich_study) = names(va_data_tomodel)

      }else{

        ## study causes outside CHAMPS ----

        if(is.null(studycause_map)){

          message(paste0("Study causes: ", names(va_data_tomodel[[1]])))
          message(paste0("CHAMPS causes: ", colnames(CCVA_missmat[[1]][[1]]$asDirich[[1]])))
          message("Study causes are not a subset of CHAMPS causes.")
          message("Either map study causes to CHAMPS causes.")
          message("    For example, 'studycause_map' = c('study_cause1' = 'pneumonia', 'study_cause2' = 'ipre', 'study_cause3' = 'other', ...).")
          message("Or specify your own misclassification matrix in 'missmat'.")
          message("    For example, 'missmat' = list('algo1' = missmat1, 'algo2' = missmat2, ...).")
          stop("")

        }

        if(!is.character(studycause_map)){

          message("'studycause_map' must be of the format: c('study_cause1' = 'pneumonia', 'study_cause2' = 'ipre', 'study_cause3' = 'other', ...)}.")
          stop("")

        }

        if(isFALSE(all(names(va_data_tomodel[[1]]) %in% names(studycause_map)))){

          message(paste0("Match not provided for ", paste0(names(va_data_tomodel[[1]])[which(!(names(va_data_tomodel[[1]]) %in% names(studycause_map)))], collapse = ', ')))
          stop("")

        }

        # if(verbose){
        #
        #   # cat("\n")
        #   message("Mapping study causes to CHAMPS causes ... ")
        #
        # }
        #
        # map.cause = data.frame('study' = names(va_data_tomodel[[1]]),
        #                        'champs' = unname(studycause_map[names(va_data_tomodel[[1]])]))
        #
        # eps = 0.001
        #
        # # champs cause frequencies to distribute false positives or maintain sensitivity
        # champs_cause.freq = table(map.cause$champs)
        # multiplied_champs_cause = names(champs_cause.freq)[champs_cause.freq>1]
        # unique_champscause = unique(map.cause$champs)
        #
        # Mmat.asDirich_study = lapply(1:length(va_data_tomodel),
        #                                FUN = function(k){
        #
        #                                  asDirich_champs_k = Mmat.asDirich_input[[k]][unique_champscause,unique_champscause]
        #                                  rownames(asDirich_champs_k) = colnames(asDirich_champs_k) = unique_champscause
        #                                  shapesumDirich_champs_k = rowSums(asDirich_champs_k)
        #                                  meanDirich_champs_k = asDirich_champs_k/shapesumDirich_champs_k
        #                                  # print(meanDirich_champs_k)
        #                                  # print(shapesumDirich_champs_k)
        #
        #                                  ## cause matching
        #                                  # print(map.cause)
        #                                  Mmat_meanDirich_k = meanDirich_champs_k[map.cause$champs,map.cause$champs]
        #                                  # print(Mmat_meanDirich_k)
        #                                  # print(dim(Mmat_meanDirich_k))
        #                                  # print(map.cause$study)
        #                                  # print(length(map.cause$study))
        #                                  # print(rownames(Mmat_meanDirich_k))
        #                                  # print(colnames(Mmat_meanDirich_k))
        #                                  # dimnames(Mmat_meanDirich_k) = list(map.cause$study,map.cause$study)
        #                                  rownames(Mmat_meanDirich_k) = colnames(Mmat_meanDirich_k) = map.cause$study
        #                                  # print(Mmat_meanDirich_k)
        #
        #                                  ## expanding classification rates to study-specific causes
        #                                  if(length(multiplied_champs_cause)>0){
        #
        #                                    for(l in 1:length(multiplied_champs_cause)){
        #
        #                                      (id_l = which(map.cause$champs %in% multiplied_champs_cause[l]))
        #                                      (idothers_l = which(!(map.cause$champs %in% multiplied_champs_cause[l])))
        #
        #                                      tempmat = matrix(data = eps/(champs_cause.freq[multiplied_champs_cause[l]] - 1),
        #                                                       nrow = length(id_l), ncol = length(id_l))
        #                                      diag(tempmat) = 1 - eps
        #                                      Mmat_meanDirich_k[id_l, id_l] = tempmat*Mmat_meanDirich_k[id_l, id_l]
        #
        #                                      Mmat_meanDirich_k[idothers_l, id_l] =
        #                                        Mmat_meanDirich_k[idothers_l, id_l]/champs_cause.freq[multiplied_champs_cause[l]]
        #
        #                                    }
        #
        #                                  }
        #
        #                                  ## misclassification prior to use
        #
        #                                  ## misclassification prior to use
        #                                  Mmat.asDirich_study_k = shapesumDirich_champs_k[map.cause$champs]*Mmat_meanDirich_k
        #                                  rownames(Mmat.asDirich_study_k) = colnames(Mmat.asDirich_study_k) = map.cause$study
        #
        #                                  Mmat.asDirich_study_k
        #
        #                                })
        # names(Mmat.asDirich_study) = names(va_data_tomodel)
        #
        # if(verbose){
        #
        #   # cat("\n")
        #   message("Mapping study causes to CHAMPS causes ... Done.")
        #
        # }

      }

    }else{

      ### user provided ----

      # hard checks
      if(!is.list(missmat)){

        message("'missmat' must be a named list like 'va_data', providing algorithm-specific prior for misclassification matrices.")
        stop("")

      }else if(is.null(names(missmat))||isFALSE(all.equal(sort(names(missmat)), sort(names(va_data_tomodel))))){

        message("The list 'missmat' must have the same names as 'va_data', representing the algorithms.")
        stop("")

      }else{

        Mmat = missmat[names(va_data_tomodel)]

        for(k in 1:length(Mmat)){

          nonpositive.entries = apply(Mmat[[k]], 1, FUN = function(v){sum(v<=0)>0})
          if(sum(nonpositive.entries)>0){

            message(paste0("Row index in misclassification matrix: ", paste0(which(nonpositive.entries), collapse = ", "), "."))
            message(paste0("The above rows in the prior misclassification matrix provided for ", names(va_data_tomodel)[k], " algorithm are not Dirichlet"))
            message("Each row of the matrix must be strictly positive.")
            stop("")

          }

          if(!is.matrix(Mmat[[k]])) stop(paste0("Prior for ", names(Mmat)[k]," algorithm must be a matrix."))
          if(is.null(rownames(Mmat[[k]]))) stop(paste0("Prior for ", names(Mmat)[k], " algorithm must have causes as row names."))
          if(is.null(colnames(Mmat[[k]]))) stop(paste0("Prior for ", names(Mmat)[k], " algorithm must have causes as column names."))
          if(isFALSE(all.equal(rownames(Mmat[[k]]), colnames(Mmat[[k]]), names(va_data_tomodel[[k]])))) stop("Causes specified in rows and columns of 'missmat' do not match.")

        }

        Mmat.asDirich_input = Mmat

      }

    }

  }else if(missmat_type=="samples"){

    ## misclassification matrix samples ----

    if(is.null(missmat)){

      stop("Need to provide samples of misclassification matrix for 'missmat_type'='samples'.")

    }else{

      # hard checks
      if(!is.list(missmat)){

        message("'missmat' must be a named list like 'va_data', providing algorithm-specific misclassification matrix samples.")
        stop("")

      }else if(is.null(names(missmat))){

        stop("The list 'missmat' must have identical names as 'va_data' indicating algorithms.")

      }else if(is.null(names(missmat))||isFALSE(all.equal(sort(names(missmat)), sort(names(va_data_tomodel))))){

        message("The list 'missmat' must have the same names as 'va_data', representing the algorithms.")
        stop("")

      }else{

        Mmat = missmat[names(va_data_tomodel)]

        Mmat.asDirich_input = va_data_tomodel
        for(k in 1:length(Mmat)){

          if(!is.array(Mmat[[k]])){

            message(paste0("Samples for ", names(Mmat)[k]," algorithm must be a 3-dimensional array."))
            message("     Dimensions respectively represent:")
            message("         (1) samples,")
            message("         (2) row of misclassification matrix, and")
            message("         (3) column of misclassification matrix.")
            stop("")

          }

          if(is.null(dimnames(Mmat[[k]])[[2]])) stop(paste0("Misclassification matrix samples for ", names(Mmat)[k], " algorithm must have causes as row names."))

          if(is.null(dimnames(Mmat[[k]])[[3]])) stop(paste0("Misclassification matrix samples for ", names(Mmat)[k], " algorithm must have causes as column names."))

          if(isFALSE(all.equal(dimnames(Mmat[[k]])[[2]], dimnames(Mmat[[k]])[[3]]))){

            message(paste0("Row names: ", paste0(dimnames(Mmat[[k]])[[2]], collapse = ", ")))
            message(paste0("Column names: ", paste0(dimnames(Mmat[[k]])[[3]], collapse = ", ")))
            message(paste0("Causes specified in rows and columns of misclassification matrix samples for ", names(Mmat)[k], " algorithm do not match."))
            stop("")

          }

          Mmat[[k]] = Mmat[[k]][,names(va_data_tomodel[[k]]),names(va_data_tomodel[[k]])]

          nonsimplex.entries = apply(Mmat[[k]], 1:2,
                                     FUN = function(v){

                                       any(v<0)||isFALSE(all.equal(sum(v), 1))

                                     })

          if(sum(nonsimplex.entries)>0){

            arr.ind = which(nonsimplex.entries, arr.ind = T)

            message(paste0("Sample index: ", paste0(arr.ind[,"row"], collapse = ", "), "."))
            message(paste0("Rows in misclassification matrix: ", paste0(arr.ind[,"col"], collapse = ", "), "."))
            message("Above misclassification matrix samples are not in the simplex.")
            message("For each sample, each row of misclassification matrix must be non-negative and sum to 1.")
            stop("")

          }

          if(isFALSE(all.equal(dimnames(Mmat[[k]])[[2]], names(va_data_tomodel[[k]])))){

            message(paste0("Causes in misclassification samples: ", paste0(dimnames(Mmat[[k]])[[2]], collapse = ", ")))
            message(paste0("Causes in 'va_data': ", paste0(names(va_data_tomodel[[k]]), collapse = ", ")))
            message(paste0("Causes specified in misclassification matrix samples and 'va_data' for ", names(Mmat)[k], " algorithm do not match."))
            stop("")

          }

          # posterior mean
          Mmat.mean = apply(Mmat[[k]], 2:3, mean)

          Mmat.asDirich_input[[k]] = do.call("rbind",
                                               lapply(1:dim(Mmat[[k]])[2],
                                                      FUN = function(i){

                                                        mle.out = nlminb(start = 1,
                                                                         lower = 0,
                                                                         upper = Inf,
                                                                         objective = function(lambda_mmat){

                                                                           -sum(LaplacesDemon::ddirichlet(x = (Mmat[[k]])[,i,],
                                                                                                          alpha = dim(Mmat[[k]])[2]*lambda_mmat*Mmat.mean[i,],
                                                                                                          log = T))

                                                                         })

                                                        dim(Mmat[[k]])[2]*mle.out$par*Mmat.mean[i,]

                                                      }))
          rownames(Mmat.asDirich_input[[k]]) = colnames(Mmat.asDirich_input[[k]]) = colnames(Mmat.mean)

        }

      }

    }

  }


  # causes not calibrated ----
  if(is.null(donotcalib)){

    donotcalib = lapply(1:length(va_data_tomodel),
                        FUN = function(k){

                          'other'

                        })
    names(donotcalib) = names(va_data_tomodel)

  }else{

    if(!is.list(donotcalib)){

      stop("'donotcalib' must be a named list like 'va_data', indicating algorithm-specific causes that will not be calibrated.")

    }else if(is.null(names(donotcalib))||isFALSE(all.equal(names(donotcalib), names(va_data_tomodel)))){

      stop("The list 'donotcalib' must have the same names as 'va_data', representing the algorithms.")

    }else{

      for(k in 1:length(va_data_tomodel)){

        if((!is.null(donotcalib[[k]]))&(!all(donotcalib[[k]] %in% names(va_data_tomodel[[k]])))){

          message(paste0(donotcalib[[k]][!(donotcalib[[k]] %in% names(va_data_tomodel[[k]]))], collapse = ', '))
          message(paste0("The above causes listed in 'donotcalib' for ", names(va_data_tomodel)[k], " algorithm are not present in its 'va_data'."))
          stop("")

        }

      }

    }

  }



  # run calibration ----
  if(verbose){

    # cat("\n")
    message("Calibrating ...")

  }

  if(missmat_type %in% c('prior', 'samples')){

    modular_vacalib_output = modular_vacalib_prior(va_unlabeled = va_data_tomodel,
                                                   Mmat_calib = Mmat.asDirich_input, studycause_map = studycause_map,
                                                   donotcalib = donotcalib,
                                                   donotcalib_type = donotcalib_type, nocalib.threshold = nocalib.threshold,
                                                   path_correction = path_correction, ensemble = ensemble,
                                                   # shrink_towards = shrink_towards,
                                                   pshrink_strength = pshrink_strength,
                                                   nMCMC = nMCMC, nBurn = nBurn, nThin = nThin,
                                                   nChain = nChain, nCore = nCore,
                                                   adapt_delta_stan = adapt_delta_stan, refresh.stan = refresh.stan,
                                                   seed = seed, verbose = verbose, plot_it = plot_it)

  }else if(missmat_type %in% c('fixed')){

    modular_vacalib_output = modular_vacalib_fixed(va_unlabeled = va_data_tomodel,
                                                   Mmat_calib = Mmat.fixed_input, studycause_map = studycause_map,
                                                   donotcalib = donotcalib,
                                                   donotcalib_type = donotcalib_type, nocalib.threshold = nocalib.threshold,
                                                   path_correction = path_correction, ensemble = ensemble,
                                                   # shrink_towards = shrink_towards,
                                                   pshrink_strength = pshrink_strength,
                                                   nMCMC = nMCMC, nBurn = nBurn, nThin = nThin,
                                                   nChain = nChain, nCore = nCore,
                                                   adapt_delta_stan = adapt_delta_stan, refresh.stan = refresh.stan,
                                                   seed = seed, verbose = verbose, plot_it = plot_it)

  }

  if(verbose){

    message("Done.")

  }


  # return output ----
  class(modular_vacalib_output) = "vacalibration"

  if(saveoutput){

    if(is.null(output_filename)){output_filename = "vacalibration_out"}

    if(is.null(output_dir)){

      saveRDS(modular_vacalib_output, file.path(tempdir(), output_filename))

    }else{saveRDS(modular_vacalib_output, file.path(output_dir, output_filename))}

  }else{

    return(modular_vacalib_output)

  }

}


