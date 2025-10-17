#' CCVA Misclassification Matrix Inventory
#'
#' This is the inventory of misclassification matrix estimates for EAVA, InSilicoVA, InterVA algorithms.
#' The estimates are derived using the misclassification matrix modeling framework from \href{https://doi.org/10.1214/24-AOAS2006}{Pramanik et al. (2025)}.
#' and paired CHAMPS–VA cause-of-death data from the Child Health and Mortality Prevention Surveillance (\href{https://champshealth.org/}{CHAMPS}) project.
#' Please refer to \href{https://doi.org/10.1101/2025.07.02.25329250}{Pramanik et al. (2025+)} for analysis details.
#' CHAMPS and VA causes are interpreted as the true and estimated causes.
#'
#' @format Nested list.
#' \describe{
#'   \item{age_group}{\code{"neonate"} for 0-27 days, and \code{"child"} for 1-59 months}
#'   \item{va_algo}{\code{"eava"}, \code{"insilicova"}, and \code{"interva"}}
#'   \item{estimate types}{\code{"postsumm"} contains posterior summaries, \code{"postmean"} contains the posterior means, and \code{"asDirich"} contains Dirichlet approximation for each CHAMPS cause and country.}
#'   \item{country}{\code{"Bangladesh"}, \code{"Ethiopia"}, \code{"Kenya"}, \code{"Mali"}, \code{"Mozambique"}, \code{"Sierra Leone"}, \code{"South Africa"}, \code{"other"}}
#'   \item{version}{Character. Date stamp (yyyymmdd) for version control Only for package maintainers.}
#' }
#'
#' @details
#' Format: \code{CCVA_missmat[[age_group]][[va_algo]][[estimate types]][[country]]}.
#'
#' \code{CCVA_missmat[[age_group]][[va_algo]][["postsumm"]][[country]]} contains posterior summaries of misclassification matrices for a given \code{age_group}, \code{va_algo}, and \code{country}.
#' It is an array arranged as the number of posterior summaries X CHAMPS cause X VA cause.
#'
#' Neonatal causes include \code{"congenital_malformation"}, \code{"pneumonia"}, \code{"sepsis_meningitis_inf"}, \code{"ipre"}, \code{"other"}, and \code{"prematurity"}.
#'
#' Child causes encompass \code{"malaria"}, \code{"pneumonia"}, \code{"diarrhea"}, \code{"severe_malnutrition"}, \code{"hiv"}, \code{"injury"}, \code{"other"}, \code{"other_infections"}, and \code{"nn_causes"}.
#'
#' For example, for \code{"neonate"} age group, \code{"eava"} algorithm in \code{"Mozambique"},
#' \itemize{
#'    \item \code{CCVA_missmat$neonate$eava$postsumm$Mozambique[,"pneumonia","pneumonia"]} are posterior summaries of the sensitivity for "pneumonia".
#'    \item \code{CCVA_missmat$neonate$eava$postsumm$Mozambique[,"pneumonia","ipre"]} are posterior summaries of the false negative rate for CHAMPS cause "pneumonia" and VA cause "ipre".
#' }
#'
#' \code{CCVA_missmat[[age_group]][[va_algo]][["postmean"]][[country]]} contains posterior means of misclassification matrices for a given \code{age_group}, \code{va_algo}, and \code{country}.
#' It is a matrix arranged as CHAMPS cause X VA cause.
#'
#' For example, for \code{"neonate"} age group, \code{"eava"} algorithm in \code{"Mozambique"},
#' \itemize{
#'    \item \code{CCVA_missmat$neonate$eava$postmean$Mozambique["pneumonia","pneumonia"]} is the posterior mean of the sensitivity for "pneumonia".
#'    \item \code{CCVA_missmat$neonate$eava$postmean$Mozambique["pneumonia","ipre"]} is the posterior mean of the false negative rate for CHAMPS cause "pneumonia" and VA cause "ipre".
#' }
#'
#' \code{CCVA_missmat[[age_group]][[va_algo]][["asDirich"]][[country]]} contains Dirichlet approximations of misclassification matrices for a given \code{age_group}, \code{va_algo}, and \code{country}.
#' It is a matrix arranged as CHAMPS cause X VA cause.
#' Each row contains Dirichlet scale parameters that best approximates the marginal posterior of misclassification for each CHAMPS cause (rows), \code{age_group}, \code{va_algo}, and \code{country}.
#'
#' For example, for \code{"neonate"} age group, \code{"eava"} algorithm in \code{"Mozambique"},
#' the Dirichlet distribution with scale parameters \code{CCVA_missmat$neonate$eava$asDirich$Mozambique["pneumonia",]} best approximates the marginal posterior of misclassification rates for CHAMPS cause \code{"pneumonia"}.
#'
#' Due to file size limit, the posterior samples corresponding to this inventory are available at \href{https://github.com/sandy-pramanik/CCVA-Misclassification-Matrices}{GitHub repository}. For example, \code{CCVA_missmat$neonate$eava$postsamples$Mozambique} contains misclassification matrix samples for \code{eava} among \code{neonate} in \code{Mozambique}.
#'
#' The .rda file is available under the \href{https://github.com/sandy-pramanik/CCVA-Misclassification-Matrices/releases/tag/20241004}{release}.
#'
#' @references
#' Pramanik, S, et al. (2025)
#' Modeling structure and country-specific heterogeneity in misclassification matrices of verbal autopsy-based cause of death classifiers
#' Annals of Applied Statistics
#' 19(2):1214–1239. ISSN 1932-6157.
#' \href{https://doi.org/10.1214/24-AOAS2006}{Link}
#'
#' Pramanik, S, et al. (2025+)
#' Country-Specific Estimates of Misclassification Rates of Computer-Coded Verbal Autopsy Algorithms
#' medRxiv
#' DOI: 10.1101/2025.07.02.25329250
#' \href{https://doi.org/10.1101/2025.07.02.25329250}{Link}
#'
"CCVA_missmat"
