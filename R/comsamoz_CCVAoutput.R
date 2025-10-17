#' CCVA Outputs for Publicly Available Verbal Autopsy (VA) Data from COMSA–Mozambique
#'
#' This contains CCVA outputs of \href{https://pubmed.ncbi.nlm.nih.gov/25969734/}{EAVA}, \href{https://doi.org/10.1080/01621459.2016.1152191}{InSilicoVA}, \href{https://doi.org/10.3402/gha.v5i0.19281}{InterVA}, applied to publicly available verbal autopsy (VA) data collected in the Countrywide Mortality Surveillance for Action project in Mozambique (\href{https://comsamozambique.org/}{COMSA-Mozambique}).
#'
#' Outputs for EAVA are obtained using \href{https://doi.org/10.32614/CRAN.package.EAVA}{EAVA} package, while outputs for InSilicoVA and InterVA are produced using the \href{https://cran.r-project.org/web/packages/openVA/index.html}{openVA} package.
#'
#' @format List.
#' \describe{
#'   \item{neonate}{List. Outputs of EAVA, InSilicoVA, and InterVA for \code{"neonate"} (0-27 days)}
#'   \item{child}{List. Outputs of EAVA, InSilicoVA, and InterVA for \code{"child"} (1-59 months)}
#'   \item{version}{Character. Date stamp (yyyymmdd) for version control Only for package maintainers.}
#' }
#'
#' @details
#' For example, \code{comsamoz_CCVAoutput$neonate$eava} contains output from the EAVA algorithm for "neonate".
#'
#' @references
#' Wilson E, et al. (2025)
#' EAVA: Deterministic Verbal Autopsy Coding with Expert Algorithm Verbal Autopsy
#' \href{https://doi.org/10.32614/CRAN.package.EAVA}{Link}
#'
#' Zehang Richard Li, et al. (2024)
#' openVA: Automated Method for Verbal Autopsy
#' R package version 1.1.2.
#' \href{https://cran.r-project.org/web/packages/openVA/index.html}{Link}
#'
#' Zehang Richard Li, et al. (2023)
#' The openVA Toolkit for Verbal Autopsies
#' The R Journal \href{https://journal.r-project.org/articles/RJ-2023-020/}{Link}
#'
#' Macicame, I, et al. (2023)
#' Countrywide Mortality Surveillance for Action in Mozambique: Results from a National Sample-Based Vital Statistics System for Mortality and Cause of Death
#' American Journal of Tropical Medicine and Hygiene
#' 108(Suppl 5), pp. 5–16.
#' \href{https://doi.org/10.4269/ajtmh.22-0367}{Link}
#'
#' McCormick, Tyler H., et al. (2016)
#' Probabilistic Cause-of-Death Assignment Using Verbal Autopsies
#' Journal of the American Statistical Association
#' 111, 1036–1049. PMID: 27990036.
#' \href{https://doi.org/10.1080/01621459.2016.1152191}{Link}
#'
#' Kalter, Henry D, et al. (2015)
#' Direct estimates of national neonatal and child cause--specific mortality proportions in Niger by expert algorithm and physician--coded analysis of verbal autopsy interviews
#' Journal of global health. 5.
#' \href{https://pubmed.ncbi.nlm.nih.gov/25969734/}{Link}
#'
#' Byass, Peter, et al. (2012)
#' Strengthening standardised interpretation of verbal autopsy data: the new InterVA-4 tool
#' Global Health Action
#' 5, 19281
#' \href{https://doi.org/10.3402/gha.v5i0.19281}{Link}
#'
"comsamoz_CCVAoutput"
