#' Deriving Broad Cause of Death from CCVA Outputs
#'
#' Takes individual-level cause of deaths (output from CCVA algorithms) as input, and maps them to pre-defined broad causes.
#'
#'
#' @param df Individual-level causes of death in one of these forms:
#'
#'    1. a data frame with columns \code{ID} and \code{cause} (or \code{cause1}), such as the output of \code{codEAVA()} in \code{EAVA}, or of \code{getTopCOD()} in \code{openVA} for InSilicoVA and InterVA;
#'
#'    2. a fitted InSilicoVA or InterVA object from \code{codeVA()} in \code{openVA}, or the individual cause probabilities from \code{getIndivProb()};
#'
#'    3. a character vector (or factor) with one cause of death per individual, for example \code{c("Birth asphyxia", "Neonatal sepsis", "Prematurity")}.
#'
#' Cause labels are matched case-insensitively. Individuals with a missing cause (\code{NA} or \code{""}) or a cause of \code{"Unspecified"} or \code{"Undetermined"} are dropped, with a message giving how many. Cause labels that cannot be mapped to a broad cause give an error listing them.
#'
#'
#' @param age_group Character. Indicates age group.
#'
#' \code{"neonate"} for deaths with 0-27 days of birth, and \code{"child"} for 1-59 months of birth.
#'
#'
#' @return Matrix. Rows are individuals. Columns are broad causes.
#'         This is a binary matrix (entries 0 or 1) with 1 indicating the broad cause of death for the individual.
#'
#' @importFrom reshape2 dcast
#'
#' @examples
#'
#' ## Publicly Available Cause-of-Death (COD) Data from COMSA–Mozambique
#' comsamoz_CCVAoutput$neonate$eava # output from EAVA algorithm for age group "neonate"
#' head(comsamoz_CCVAoutput$neonate$eava)  # specific COD for the first 6 deaths
#'
#' ## broad cause mapping
#' mapped_broad_cause = cause_map(df = comsamoz_CCVAoutput$neonate$eava, age_group = "neonate")
#' head(mapped_broad_cause)  # broad COD for the first 6 deaths
#'
#' @importFrom stats model.matrix quantile setNames na.omit
#' @importFrom utils head
#' @importFrom openVA getIndivProb
#'
#' @export
cause_map <- function(df, age_group){

  if(is.null(age_group) || !(tolower(age_group) %in% c("neonate", "child"))){
    stop("'age_group' must be 'neonate' (0-27 days) or 'child' (1-59 months).")
  }
  age_group <- tolower(age_group)

  # A character vector (or factor) of individual-level causes:
  # restructure into the two-column (ID, cause) format
  if(is.factor(df)) df <- as.character(df)
  if(is.character(df) && is.null(dim(df))){
    df <- data.frame(ID = seq_along(df), cause = df, stringsAsFactors = FALSE)
  }

  # Check object class BEFORE checking number of columns
  is_model <- any(class(df) %in% c("interVA5", "insilico"))

  # Only check for 2-column input if this is NOT a model object
  if(!is_model){
    two_col <- ncol(df) == 2
  } else {
    two_col <- FALSE
  }

  # Standardize the second column to "cause"
  # regardless of whether it was originally called cause or cause1
  if(two_col){
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    names(df)[1] <- "ID"
    names(df)[2] <- "cause"
    df$cause <- trimws(tolower(as.character(df$cause)))
    drop_labels <- c("", "unspecified", "undetermined")
    n_missing <- sum(is.na(df$cause) | df$cause %in% drop_labels)
    df <- df[!(is.na(df$cause) | df$cause %in% drop_labels), , drop = FALSE]
    if(n_missing > 0){
      message(n_missing, " death(s) with a missing, unspecified or undetermined cause were dropped.")
    }
    if(nrow(df) == 0){
      stop("No deaths with a specified cause remain.")
    }
  }

  # Convert interVA5 / insilico objects using getIndivProb()
  if(is_model){
    df <- as.data.frame(getIndivProb(df))
  }

  if(age_group=="neonate"){

    congenital_malformation <- c("congenital malformation","malformation")

    pneumonia <- c("neonatal pneumonia",
                   "acute resp infect incl pneumonia",
                   "pneumonia")

    sepsis_meningitis_inf <- c("neonatal sepsis",
                               "pregnancy-related sepsis",
                               "sepsis (non-obstetric)",
                               "meningitis and encephalitis",
                               "dengue fever",
                               "diarrhoeal diseases",
                               "diarrhea",
                               "haemorrhagic fever (non-dengue)",
                               "hiv/aids related death",
                               "malaria",
                               "measles",
                               "other and unspecified infect dis",
                               "pertussis",
                               "pulmonary tuberculosis",
                               "tetanus",
                               "sepsis",
                               "meningitis",
                               "nnt")

    ipre <- c("birth asphyxia","intrapartum")

    other <- c("abortion-related death",
               "accid poisoning & noxious subs",
               "anaemia of pregnancy",
               "assault",
               "asthma",
               "accid drowning and submersion",
               "accid expos to smoke fire & flame",
               "accid fall",
               "acute abdomen",
               "acute cardiac disease",
               "breast neoplasms",
               "chronic obstructive pulmonary dis",
               "contact with venomous plant/animal",
               "diabetes mellitus",
               "digestive neoplasms",
               "ectopic pregnancy",
               "epilepsy",
               "exposure to force of nature",
               "fresh stillbirth",
               "intentional self-harm",
               "liver cirrhosis",
               "macerated stillbirth",
               "obstetric haemorrhage",
               "obstructed labour",
               "oral neoplasms",
               "other and unspecified cardiac dis",
               "other and unspecified external cod",
               "other and unspecified maternal cod",
               "other and unspecified neonatal cod",
               "other and unspecified neoplasms",
               "other transport accident",
               "other and unspecified ncd",
               "pregnancy-induced hypertension",
               "renal failure",
               "reproductive neoplasms mf",
               "respiratory neoplasms",
               "road traffic accident",
               "ruptured uterus",
               "severe anaemia",
               "severe malnutrition",
               "sickle cell with crisis",
               "stroke",
               "other")

    prematurity <- c("prematurity",
                     "preterm")

    cause_map <- data.frame(
      causes = c(congenital_malformation,
                 pneumonia,
                 sepsis_meningitis_inf,
                 ipre,
                 other,
                 prematurity),
      broad_cause = rep(
        c("congenital_malformation",
          "pneumonia",
          "sepsis_meningitis_inf",
          "ipre",
          "other",
          "prematurity"),
        c(length(congenital_malformation),
          length(pneumonia),
          length(sepsis_meningitis_inf),
          length(ipre),
          length(other),
          length(prematurity))
      )
    )

    causes <- c("congenital_malformation",
                "pneumonia",
                "sepsis_meningitis_inf",
                "ipre",
                "other",
                "prematurity")

    C <- length(causes)
  }


  if(age_group=="child"){

    malaria <- c("malaria")

    pneumonia <- c("acute resp infect incl pneumonia",
                   "neonatal pneumonia",
                   "pneumonia")

    diarrhea <- c("diarrhoeal diseases",
                  "diarrhea/dysentery",
                  "diarrhea")

    severe_malnutrition <- c("severe malnutrition",
                             "malnutrition")

    hiv <- c("hiv/aids related death",
             "aids")

    injury <- c("accid drowning and submersion",
                "accid expos to smoke fire & flame",
                "accid fall",
                "accid poisoning & noxious subs",
                "assault",
                "exposure to force of nature",
                "intentional self-harm",
                "other and unspecified external cod",
                "other transport accident",
                "road traffic accident",
                "injury")

    other <- c("abortion-related death",
               "acute abdomen",
               "acute cardiac disease",
               "anaemia of pregnancy",
               "asthma",
               "breast neoplasms",
               "chronic obstructive pulmonary dis",
               "contact with venomous plant/animal",
               "diabetes mellitus",
               "digestive neoplasms",
               "ectopic pregnancy",
               "epilepsy",
               "fresh stillbirth",
               "liver cirrhosis",
               "macerated stillbirth",
               "obstetric haemorrhage",
               "obstructed labour",
               "oral neoplasms",
               "other and unspecified cardiac dis",
               "other and unspecified maternal cod",
               "other and unspecified ncd",
               "other and unspecified neonatal cod",
               "other and unspecified neoplasms",
               "pregnancy-induced hypertension",
               "renal failure",
               "reproductive neoplasms mf",
               "respiratory neoplasms",
               "ruptured uterus",
               "severe anaemia",
               "sickle cell with crisis",
               "stroke")

    other_infections <- c("dengue fever",
                          "haemorrhagic fever (non-dengue)",
                          "measles",
                          "meningitis and encephalitis",
                          "neonatal sepsis",
                          "other and unspecified infect dis",
                          "pertussis",
                          "pregnancy-related sepsis",
                          "pulmonary tuberculosis",
                          "sepsis (non-obstetric)",
                          "tetanus",
                          "measles",
                          "meningitis/encephalitis",
                          "other infections")

    nn_causes <- c("congenital malformation",
                   "birth asphyxia",
                   "prematurity",
                   "malformation",
                   "intrapartum",
                   "preterm")

    cause_map <- data.frame(
      causes = c(malaria,
                 pneumonia,
                 diarrhea,
                 severe_malnutrition,
                 hiv,
                 injury,
                 other,
                 other_infections,
                 nn_causes),
      broad_cause = rep(
        c("malaria",
          "pneumonia",
          "diarrhea",
          "severe_malnutrition",
          "hiv",
          "injury",
          "other",
          "other_infections",
          "nn_causes"),
        c(length(malaria),
          length(pneumonia),
          length(diarrhea),
          length(severe_malnutrition),
          length(hiv),
          length(injury),
          length(other),
          length(other_infections),
          length(nn_causes))
      )
    )

    causes <- c("malaria",
                "pneumonia",
                "diarrhea",
                "severe_malnutrition",
                "hiv",
                "injury",
                "other",
                "other_infections",
                "nn_causes")

    C <- length(causes)
  }


  # Stop with an informative message if any cause label cannot be mapped
  if(two_col){
    unknown <- setdiff(unique(df$cause), c(cause_map$causes, causes))
    if(length(unknown) > 0){
      stop("These causes cannot be mapped to broad causes for age group '", age_group, "': ",
           paste0("'", unknown, "'", collapse = ", "),
           ". Recode them to recognized causes, or tabulate them as death counts and use 'studycause_map' in vacalibration().")
    }
  }

  # If the input is already broadly categorized,
  # make the 0/1 broad-cause matrix directly

  if(two_col && all(na.omit(df[,2]) %in% causes)){

    df <- reshape2::dcast(
      df,
      ID ~ cause,
      value.var = "cause",
      fun.aggregate = function(x){as.integer(length(x) > 0)}
    )

    row.names(df) <- df$ID
    df$ID <- NULL

    # Add any broad causes that are absent from this dataset
    for(cause in causes){
      if(!(cause %in% colnames(df))){
        df[[cause]] <- 0
      }
    }

    # Put columns in the desired order
    df <- df[, causes, drop = FALSE]

    return(as.matrix(df))
  }


  # Original 2-column processing

  if(two_col){

    df <- reshape2::dcast(
      df,
      ID ~ cause,
      value.var = "cause",
      fun.aggregate = function(x){as.integer(length(x) > 0)}
    )

    row.names(df) <- df$ID
    df$ID <- NULL
  }


  # Map individual causes into broad groups

  df <- as.matrix(df)
  colnames(df) <- trimws(tolower(colnames(df)))

  unknown <- setdiff(colnames(df), cause_map$causes)
  if(length(unknown) > 0){
    stop("These causes cannot be mapped to broad causes for age group '", age_group, "': ",
         paste0("'", unknown, "'", collapse = ", "), ".")
  }

  model_broad_probs <- df

  colnames(model_broad_probs) <- cause_map$broad_cause[
    match(colnames(model_broad_probs),
          cause_map$causes)
  ]

  mn <- model.matrix(~ colnames(model_broad_probs) + 0)

  model_broad_probs <- model_broad_probs %*% mn

  colnames(model_broad_probs) <- gsub(
    "colnames\\(model_broad_probs\\)",
    "",
    colnames(model_broad_probs)
  )

  for(cause in causes){
    if(!(cause %in% colnames(model_broad_probs))){
      model_broad_probs <- cbind(
        model_broad_probs,
        setNames(
          data.frame(rep(0, nrow(model_broad_probs))),
          cause
        )
      )
    }
  }

  model_broad_probs <- model_broad_probs[,causes]

  model_broad_probs <- as.data.frame(model_broad_probs)

  names <- colnames(model_broad_probs)

  model_broad_probs <- t(
    apply(
      model_broad_probs,
      1,
      function(x) as.numeric(x == max(x))
    )
  )

  colnames(model_broad_probs) <- names

  return(as.matrix(model_broad_probs, stringsAsFactors = FALSE))

}
