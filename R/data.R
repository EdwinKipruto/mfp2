#' Artificial Data with a Continuous Response
#'
#' Simulated data whose predictors copy the distributions and correlations
#' of the GBSG breast cancer study ([gbsg]), with a continuous outcome.
#'
#' @name art
#' @docType data
#' @usage data(art)
#' @keywords data
#' @format A data frame with 250 rows and 11 variables:
#' \describe{
#'   \item{y}{Continuous outcome.}
#'   \item{x1, x3, x5, x6, x7, x10}{Continuous predictors.}
#'   \item{x2, x8}{Binary predictors (0/1).}
#'   \item{x4}{Ordinal predictor with levels 1, 2 and 3.}
#'   \item{x9}{Nominal predictor with levels 1, 2 and 3.}
#' }
#' @source Royston, P. and Sauerbrei, W. (2008). *Multivariable
#'   Model-Building*. Wiley.
#' @examples
#' data(art)
#' str(art)
"art"

#' German Breast Cancer Study Group Data
#'
#' Recurrence-free survival of 686 women with node-positive breast cancer.
#'
#' @name gbsg
#' @docType data
#' @usage data(gbsg)
#' @keywords data
#' @format A data frame with 686 rows and 12 variables:
#' \describe{
#'   \item{id}{Patient identifier.}
#'   \item{age}{Age in years.}
#'   \item{meno}{Menopausal status (0 = premenopausal, 1 = postmenopausal).}
#'   \item{size}{Tumour size in mm.}
#'   \item{grade}{Tumour grade (1, 2 or 3).}
#'   \item{nodes}{Number of positive lymph nodes.}
#'   \item{enodes}{`exp(-0.12 * nodes)`.}
#'   \item{pgr}{Progesterone receptors (fmol).}
#'   \item{er}{Oestrogen receptors (fmol).}
#'   \item{hormon}{Tamoxifen treatment (0 = no, 1 = yes).}
#'   \item{rectime}{Time in days to recurrence or death, or to censoring.}
#'   \item{censrec}{Event indicator (0 = censored, 1 = recurrence or death).}
#' }
#' @source Royston, P. and Sauerbrei, W. (2008). *Multivariable
#'   Model-Building*. Wiley.
#' @examples
#' data(gbsg)
#' str(gbsg)
"gbsg"

#' Prostate Cancer Data
#'
#' Prostate-specific antigen (PSA) and clinical measures in 97 men before
#' radical prostatectomy.
#'
#' @name prostate
#' @docType data
#' @usage data(prostate)
#' @keywords data
#' @format A data frame with 97 rows and 9 variables:
#' \describe{
#'   \item{obsno}{Observation number.}
#'   \item{age}{Age in years.}
#'   \item{svi}{Seminal vesicle invasion (0 = no, 1 = yes).}
#'   \item{pgg45}{Percentage of Gleason scores 4 or 5.}
#'   \item{cavol}{Cancer volume in ml.}
#'   \item{weight}{Prostate weight in g.}
#'   \item{bph}{Amount of benign prostatic hyperplasia in g.}
#'   \item{cp}{Amount of capsular penetration in g.}
#'   \item{lpsa}{Log PSA concentration (the outcome).}
#' }
#' @source Royston, P. and Sauerbrei, W. (2008). *Multivariable
#'   Model-Building*. Wiley.
#' @examples
#' data(prostate)
#' str(prostate)
"prostate"

#' Advanced Prostate Cancer Trial Data
#'
#' Overall survival of 475 men with advanced prostate cancer in a
#' randomised trial, with 338 deaths.
#'
#' @name advanced_prostate_cancer
#' @docType data
#' @usage data(advanced_prostate_cancer)
#' @keywords data
#' @format A data frame with 475 rows and 17 variables:
#' \describe{
#'   \item{patnr}{Patient number.}
#'   \item{age}{Age at diagnosis in years.}
#'   \item{wt}{Weight index: weight in kg - height in cm + 200.}
#'   \item{sbp}{Systolic blood pressure in cm Hg.}
#'   \item{dbp}{Diastolic blood pressure in cm Hg.}
#'   \item{sz}{Size of the primary tumour in square cm.}
#'   \item{ap}{Serum acid phosphatase.}
#'   \item{hg}{Haemoglobin in g/l.}
#'   \item{sg}{Combined index of tumour stage and grade.}
#'   \item{pf}{Performance status (0/1).}
#'   \item{hx}{History of cardiovascular disease (0 = no, 1 = yes).}
#'   \item{bm}{Bone metastases (0 = no, 1 = yes).}
#'   \item{stage}{Clinical stage (3 or 4).}
#'   \item{ekg}{Abnormal electrocardiogram (0 = no, 1 = yes).}
#'   \item{rx}{Treatment (0 = placebo or the lowest dose of
#'     diethylstilboestrol, 1 = higher doses).}
#'   \item{survtime}{Time to death or censoring, in months.}
#'   \item{cens}{Event indicator (0 = censored, 1 = died).}
#' }
#' @source Royston, P. and Sauerbrei, W. (2008). *Multivariable
#'   Model-Building*. Wiley.
#' @examples
#' data(advanced_prostate_cancer)
#' str(advanced_prostate_cancer)
"advanced_prostate_cancer"