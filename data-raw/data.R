

## code to prepare inventory of CCVA misclassification matrix estimates
type = 'single'

# data or output paths ----
## output from misclassification modeling of CHAMPS data
champs.output.path = "/Users/sandipanpramanik/mystaff/JHU/research/postdoc/VA/comsa calibration/comsa analysis single/code/10-19-24"

## comsa public version
comsamoz.path = "/Users/sandipanpramanik/mystaff/JHU/research/postdoc/VA/comsa calibration/software/Emily/9-16-25/data"


# storage ----
CCVA_missmat = list('neonate' = list('eava' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL),
                                    'insilicova' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL),
                                    'interva' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL)),
                   'child' = list('eava' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL),
                                  'insilicova' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL),
                                  'interva' = list('postsumm' = NULL, 'postmean' = NULL, 'asDirich' = NULL)))
comsamoz_CCVAoutput = list('neonate' = list('eava' = NULL, 'insilicova' = NULL, 'interva' = NULL),
                       'child' = list('eava' = NULL, 'insilicova' = NULL, 'interva' = NULL))
for(age_group in c('neonate', 'child')){


  ## misclassification estimates ----
  for(va_algo in c('eava', 'insilicova', 'interva')){

    # age_group = 'neonate'
    # va_algo = 'eava'

    if(va_algo=="eava"){

      mismodel_out = readRDS(file.path(champs.output.path,
                                       paste0(type, '_', age_group, '_', va_algo, '_output'),
                                       'hetmis'))

    }else{

      mismodel_out = readRDS(file.path(champs.output.path,
                                       paste0(type, '_', age_group, '_', va_algo, '_output_eava_removed'),
                                       'hetmis'))

    }

    ### posterior summary of misclassification matrix ====
    # "mean", "min", "2.5%" quantile, "25%" quantile, "50%" quantile, "75%" quantile, "97.5%" quantile, "max"
    CCVA_missmat[[age_group]][[va_algo]][["postsumm"]] =
      lapply(1:length(mismodel_out$Mmat),
             FUN = function(k){

               postsumm_k = apply(X = mismodel_out$Mmat[[k]], 2:3,
                                  FUN = function(v){
                                    c(mean(v), min(v), quantile(x = v, probs=c(.025, .25, .5, .75, .975)), max(v))
                                  })
               dimnames(postsumm_k)[[1]] = c("mean", "min", "2.5%", "25%", "50%", "75%", "97.5%", "max")

               postsumm_k

             })
    names(CCVA_missmat[[age_group]][[va_algo]][["postsumm"]]) = names(mismodel_out$Mmat)

    ### separately stored posterior mean ====
    CCVA_missmat[[age_group]][[va_algo]][["postmean"]] = mismodel_out$Mmat.postmean

    ### diriclet approximation of posterior for each age_group, algorithm, country, and CHAMPS cause ====
    CCVA_missmat[[age_group]][[va_algo]][["asDirich"]] = mismodel_out$Mmat.asDirich


    ## CCVA analysis outputs for COMSA-Mozambique public data ----
    comsamoz_CCVAoutput[[age_group]][[va_algo]] = readr::read_csv(file.path(comsamoz.path,
                                                                        paste0(va_algo, '_', age_group, '.csv')))

    print(paste0(age_group, ', ', va_algo))

  }

}


# adding version for tracking future updates ----
# for maintainer's use only

## misclassification ----
CCVA_missmat = c(CCVA_missmat, list("version" = "20241004"))

## COMSA-Mozambique ----
comsamoz_CCVAoutput = c(comsamoz_CCVAoutput, list("version" = "20250916"))


# saving it to make it accessible ----
usethis::use_data(CCVA_missmat, comsamoz_CCVAoutput, overwrite = TRUE)

