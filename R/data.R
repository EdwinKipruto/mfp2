#' Artificial Data with a Continuous Response
#'
#' The ART data set mimics the GBSG breast cancer study in terms of the
#' distribution of predictors and correlation structure.
#'
#' @name art
#' @docType data
#' @usage data(art)
#' @keywords data
#' @format The dataset has 250 observations and 11 variables (1 response and 10 covariates)
#' \describe{
#'   \item{y}{Continuous response variable.}
#'   \item{x1, x3, x5-x7, x10}{Continuous covariates.}
#'   \item{x2}{Binary variable.}
#'   \item{x4}{Ordinal variable with 3 levels.}
#'   \item{x8}{Binary variable.}
#'   \item{x9}{Nominal variable with 3 levels.}
#' }
#' @examples
#' data(art)
#' str(art)
"art"

#' German Breast Cancer Study Group Data
#'
#' Dataset analysed in Royston and Sauerbrei (2008), *Multivariable Model-Building*,
#' Wiley.
#'
#' @name gbsg
#' @docType data
#' @usage data(gbsg)
#' @keywords data
#' @format A dataset with 686 observations and 12 variables.
#' \describe{
#'   \item{id}{Patient identifier.}
#'   \item{age}{Age in years.}
#'   \item{meno}{Menopausal status (0 = premeno, 1 = postmeno).}
#'   \item{size}{Tumor size (mm).}
#'   \item{grade}{Tumor grade.}
#'   \item{nodes}{Number of positive lymph nodes.}
#'   \item{enodes}{exp(-0.12*nodes).}
#'   \item{pgr}{Progesterone receptor status.}
#'   \item{er}{Estrogen receptor status.}
#'   \item{hormon}{Tamoxifen treatment.}
#'   \item{rectime}{Time (days) to death or cancer recurrence.}
#'   \item{censrec}{Censoring (0 = censored, 1 = event).}
#' }
#' @examples
#' data(gbsg)
#' str(gbsg)
"gbsg"


#' Prostate Cancer Data
#'
#' Dataset analysed in Royston and Sauerbrei (2008), *Multivariable Model-Building*,
#' Wiley.
#'
#' @name prostate
#' @docType data
#' @usage data(prostate)
#' @keywords data
#' @format A dataset with 97 observations and 9 variables.
#' \describe{
#'   \item{obsno}{Observation number.}
#'   \item{age}{Age in years.}
#'   \item{svi}{Seminal vesicle invasion (yes/no).}
#'   \item{pgg45}{Percentage Gleason score 4 or 5.}
#'   \item{cavol}{Cancer volume (ml).}
#'   \item{weight}{Prostate weight (g).}
#'   \item{bph}{Amount of benign prostatic hyperplasia (g).}
#'   \item{cp}{Amount of capsular penetration (g).}
#'   \item{lpsa}{Log PSA concentration (outcome variable).}
#' }
#' @examples
#' data(prostate)
#' str(prostate)
"prostate"

#' Advanced Prostate Cancer Trial Data
#'
#' Dataset analysed in Royston and Sauerbrei (2008), *Multivariable Model-Building*,
#' Wiley.
#'
#' @name advanced_prostate_cancer
#' @docType data
#' @usage data(advanced_prostate_cancer)
#' @keywords data
#' @format A dataset with 475 observations (338 deaths) and 17 variables.
#' \describe{
#'   \item{patnr}{Patient number.}
#'   \item{age}{Age at diagnosis in years (continuous).}
#'   \item{wt}{Standardized weight (continuous).}
#'   \item{sbp}{Systolic blood pressure (continuous).}
#'   \item{dbp}{Diastolic blood pressure (continuous).}
#'   \item{sz}{Size of primary tumour (continuous).}
#'   \item{ap}{Serum acid phosphatase (continuous).}
#'   \item{hg}{Haemoglobin (g/100 ml) (continuous).}
#'   \item{sg}{Gleason stage-grade category (continuous).}
#'   \item{pf}{Performance status (binary).}
#'   \item{hx}{History of cardiovascular disease (binary).}
#'   \item{bm}{Presence of bone metastases (binary).}
#'   \item{stage}{Stage 4 vs stage 3 (binary).}
#'   \item{ekg}{Abnormal electrocardiogram (binary).}
#'   \item{rx}{Treatment group (binary).}
#'   \item{survtime}{Time to death (overall survival).}
#'   \item{cens}{Censoring (0 = censored, 1 = event).}
#'   }
#' @examples
#' data(advanced_prostate_cancer)
#' str(advanced_prostate_cancer)
"advanced_prostate_cancer"