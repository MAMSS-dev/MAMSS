# ----- ALLOCATION -----

#' @name alloc.fixed
#' @title Exact allocation function
#' @description [alloc.fixed] allocates the planned number of experimental units (participants) to each active group at a given look, as defined in argument `n.kj` or `m.kj` of [mamss].
#' @param m.k the 'MAMSS' ingredient '`m.k`', a named vector of the number of participants to be allocated to each active group at the current look.
#' @details When the elements of `m.k` are natural numbers, each group receives exactly `m.k` participants. When some are rational (e.g., `rMat*n` of \link[MAMS]{mams} with non-integer cells), each group first receives `floor(m.k)` participants, and the remaining `round(sum(m.k)) - sum(floor(m.k))` participants are allocated by a multinomial draw (\link[stats]{rmultinom}) with probabilities proportional to the fractional parts `m.k - floor(m.k)`. The total is then `round(sum(m.k))` and, when the fractional parts sum to an integer, the expected number of participants of each group equals `m.k`.
#' @return [alloc.fixed] returns an object of class \link[base]{factor} of length `round(sum(m.k))` with levels matching the names of the vector '`m.k`'.
#' @examples
#' alloc.fixed(m.k = c(Control=42, T1=28, T2=28))
#' table(alloc.fixed(m.k = c(Control=42, T1=28, T2=28)))
#' table(alloc.fixed(m.k = c(Control=42, T1=28.5, T2=28.5)))
#' @export
alloc.fixed = function(m.k){
  m.k  = round(m.k,6)
  m0.k = floor(m.k)
  rest = round(sum(m.k))-sum(m0.k)
  if(rest>0){m0.k = m0.k+rmultinom(1,rest,m.k-m0.k)[,1]}
  factor(rep(names(m.k),m0.k),levels=names(m.k))
}


# ----- DROPOUT -----

#' @name dropout.logit
#' @title Logistic dropout function
#' @description At each look, defines which newly recruited participants drop out (i.e., have a missing outcome) according to a logistic model defining the log odds of dropout of each participant via the (one-sided) `formula` evaluated on the data of the newly recruited participants with the vector of coefficients `coef`. Depending on `formula`, dropout is completely at random (`~ 1`), depends on the group (`~ 0 + intervention`, for example), on covariates (`~ intervention + x1`) or on the outcome itself (`~ intervention + outcome`, missing not at random).
#' @param data the 'MAMSS' ingredient '`data`', the data of the participants recruited since the previous look (outcome included).
#' @param formula a one-sided \link[stats]{formula} defining the linear predictor of the dropout model.
#' @param coef a numerical vector of parameter values for the linear predictor of the dropout model (on the logit scale). Its length has to match the number of columns of the model matrix induced by `formula` (check \link[stats]{model.matrix}). 
#' @return [dropout.logit] returns a logical vector with one value per participant, `TRUE` indicating a dropout.
#' @details Note: Infinite values in `coef` are allowed: a coefficient equal to `-Inf` (`qlogis(0)`) leads to a dropout probability of 0 for the participants concerned.
#' @seealso [mamss], argument `dropout`.
#' @examples
#' group = c("Ctrl","A","B")
#' data  = data.frame(intervention = factor(rep(group, each = 1000), levels = group),
#'                    outcome      = rnorm(3000))
#' # dropout rates of 0, 10% and 20% in groups Ctrl, A and B
#' out = dropout.logit(data, formula = ~ 0 + intervention, coef = qlogis(c(0, 0.1, 0.2)))
#' tapply(out, data$intervention, mean)
#' # dropout more likely for lower outcomes (missing not at random)
#' out = dropout.logit(data, formula = ~ outcome, coef = c(qlogis(0.1), -1))
#' tapply(data$outcome, out, mean)
#' @export
dropout.logit = function(data, formula, coef){
    X = model.matrix(formula,data=data)
    if(ncol(X)!=length(coef)){
        stop("length of 'coef' not compatible with the model matrix induced by 'formula'")
    }
    XB = X*rep(coef,each=nrow(X))
    XB[X==0] = 0
    runif(nrow(X))<plogis(rowSums(XB))
}


# ----- TEST STATISTICS -----

#' @name stats.ztest
#' @title Z test statistics (sigma known)
#' @description Computes, for each intervention arm, the Z test statistic comparing its mean to the mean of the reference (control) arm, assuming a known common standard deviation `sigma`. Superiority, non-inferiority and equivalence versions are available via argument `type` (see [stats.ttest] for details).
#' @param data the 'MAMSS' ingredient '`data`', a data frame containing the variables described in arguments '`model`' and '`var`' of [mamss].
#' @param sigma a scalar corresponding to the known standard deviation (to be indicated in `stats.control`).
#' @param outcome the 'MAMSS' ingredient '`outcome`', a string indicating the outcome variable name.
#' @param group the 'MAMSS' ingredient '`group`', a string indicating the grouping variable name.
#' @param type a string indicating the type of test: 'superiority' (default; or 'sup'), 'ni' (non-inferiority; or 'noninf') or 'equivalence' (or 'equiv').
#' @param margin a positive scalar, or a vector of length J (number of looks), indicating the non-inferiority or equivalence margin (ignored when `type = "superiority"`). When a vector is provided, `margin[look]` is used at look `look`.
#' @param look the 'MAMSS' ingredient '`look`', the current look (used only when `margin` is a vector).
#' @return [stats.ztest] returns a vector of test statistics, one per intervention arm (in the order of the levels of the grouping variable).
#' @seealso [stats.ttest] and [stats.welch] for unknown variance(s).
#' @examples
#' set.seed(1)
#' dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
#'                  g = factor(rep(c("Control", "T1", "T2"), each = 20)))
#' stats.ztest(dat, sigma = 1, outcome = "y", group = "g")
#' stats.ztest(dat, sigma = 1, outcome = "y", group = "g", type = "ni", margin = .3)
#' @export
stats.ztest = function(data, sigma, outcome, group, type = "superiority", margin = 0, look = 1){
    mu.arm = tapply(data[,outcome],data[,group],mean)
    n.arm  = tapply(data[,outcome],data[,group],length)
    mamss.stats.type(diff=mu.arm[-1]-mu.arm[1],
                     se=sqrt(sigma^2/n.arm[-1]+sigma^2/n.arm[1]),
                     type=type,margin=margin,look=look)
}

#' @name stats.ttest
#' @title T test statistics (common sigma unknown)
#' @description Computes, for each intervention arm, the Student T test statistic comparing its mean to the mean of the reference (control) arm, the common standard deviation being estimated by pooling the two arms' variances.
#' @details With \eqn{\hat\theta} the estimated mean difference (intervention minus control), \eqn{se} its standard error and \eqn{m} the margin, the statistic equals \eqn{\hat\theta/se} when `type = "superiority"`, \eqn{(\hat\theta+m)/se} when `type = "ni"` (testing \eqn{H_0: \theta \le -m}), and \eqn{\min\{(\hat\theta+m)/se, (m-\hat\theta)/se\}} when `type = "equivalence"` (two one-sided tests of \eqn{H_0: |\theta| \ge m}). All versions are oriented so that large values support the alternative, i.e., they are used with `alternative = "greater"` in [mamss].
#' @inheritParams stats.ztest
#' @return [stats.ttest] returns a vector of test statistics, one per intervention arm (in the order of the levels of the grouping variable).
#' @seealso [stats.ztest] for known variance and [stats.welch] for unequal variances.
#' @examples
#' set.seed(1)
#' dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
#'                  g = factor(rep(c("Control", "T1", "T2"), each = 20)))
#' stats.ttest(dat, outcome = "y", group = "g")
#' stats.ttest(dat, outcome = "y", group = "g", type = "equivalence", margin = c(.4, .3), look = 2)
#' @export
stats.ttest = function(data, outcome, group, type = "superiority", margin = 0, look = 1){
    mu.arm  = tapply(data[,outcome],data[,group],mean)
    var.arm = tapply(data[,outcome],data[,group],var)
    n.arm   = tapply(data[,outcome],data[,group],length)
    mamss.stats.type(diff=mu.arm[-1]-mu.arm[1],
                     se=sqrt((var.arm[-1]*(n.arm[-1]-1)+var.arm[1]*(n.arm[1]-1))/
                             (n.arm[-1]+n.arm[1]-2))*sqrt(1/n.arm[-1]+1/n.arm[1]),
                     type=type,margin=margin,look=look)
}

#' @name stats.welch
#' @title Welch test statistics (unequal variances)
#' @description Computes, for each intervention arm, the Welch test statistic comparing its mean to the mean of the reference (control) arm, the variance of each arm being estimated separately. Superiority, non-inferiority and equivalence versions are available via argument `type` (see [stats.ttest] for details).
#' @inheritParams stats.ztest
#' @return [stats.welch] returns a vector of test statistics, one per intervention arm (in the order of the levels of the grouping variable).
#' @seealso [stats.ztest] and [stats.ttest].
#' @examples
#' set.seed(1)
#' dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20), rep(c(1, 1.5, 1.5), each = 20)),
#'                  g = factor(rep(c("Control", "T1", "T2"), each = 20)))
#' stats.welch(dat, outcome = "y", group = "g")
#' @export
stats.welch = function(data, outcome, group, type = "superiority", margin = 0, look = 1){
    mu.arm  = tapply(data[,outcome],data[,group],mean)
    var.arm = tapply(data[,outcome],data[,group],var)
    n.arm   = tapply(data[,outcome],data[,group],length)
    mamss.stats.type(diff=mu.arm[-1]-mu.arm[1],
                     se=sqrt(var.arm[-1]/n.arm[-1]+var.arm[1]/n.arm[1]),
                     type=type,margin=margin,look=look)
}


#' @name stats.contrast
#' @title Z or t test statistics of linear contrasts
#' @description Computes Z or t test statistics for linear combinations of model parameters defined by the rows of a contrast matrix \eqn{\mathbf{C}}{C}.
#' @param data the 'MAMSS' ingredient '`data`', a data frame containing the variables described in arguments '`model`' and '`var`' of [mamss].
#' @param outcome the 'MAMSS' ingredient '`outcome`', a string indicating the outcome variable name.
#' @param group the 'MAMSS' ingredient '`group`', a string indicating the grouping variable name.
#' @param contrast the 'MAMSS' ingredient '`contrast`', the contrast matrix **C**, one row per target, with columns named as the parameters of `formula`.
#' @param formula an optional model formula, whose coefficients must match the column names of `contrast`. Default to `outcome ~ group`. Use the mu formula of [mamss] when it includes covariates (e.g. ANCOVA).
#' @param sigma an optional known standard deviation (Z test). Default `NULL` (t test, sigma estimated).
#' @param null a numeric vector (of length 1 or `nrow(contrast)`) of null values of the targets. Default 0.
#' @param abs a logical indicating if the absolute values of the test statistics should be returned (two-sided tests, like all pairwise comparisons with [eff.arm.simple]). Default `FALSE`.
#' @return [stats.contrast] returns a vector of test statistics, one per row of `contrast`.
#' @details
#' For each target row \eqn{\mathbf{c}^\top}{c'} of the contrast matrix \eqn{\mathbf{C}}{C} (see argument `which` of [mamss]), the test statistic is computed as:
#' \deqn{T = \frac{\mathbf{c}^\top \hat{\boldsymbol{\beta}} - \theta_0}{\sqrt{\mathbf{c}^\top \mathbf{V} \mathbf{c}}}}{T = (c' beta_hat - null) / sqrt(c' V c)}
#' where:
#' \itemize{
#'   \item \eqn{\hat{\boldsymbol{\beta}}}{beta_hat} is the ordinary least squares
#'     estimate from fitting `formula` to `data`.
#'   \item \eqn{\theta_0}{null} is the null hypothesis value specified by `null`.
#'   \item \eqn{\mathbf{V}}{V} is the covariance matrix of
#'     \eqn{\hat{\boldsymbol{\beta}}}{beta_hat}. When `sigma = NULL` (default),
#'     \eqn{\mathbf{V} = \hat{\sigma}^2 (\mathbf{X}^\top \mathbf{X})^{-1}}{V = sigma_hat^2 (X'X)^(-1)}
#'     is estimated from the residual variance (yielding \eqn{t}-statistics). When
#'     `sigma` is supplied, \eqn{\mathbf{V} = \sigma^2 (\mathbf{X}^\top \mathbf{X})^{-1}}{V = sigma^2 (X'X)^(-1)}
#'     is used (yielding \eqn{Z}-statistics).
#' }
#' @examples
#' set.seed(1)
#' dat = data.frame(y = rnorm(60, rep(c(0, .5, 0), each = 20)),
#'                  g = factor(rep(c("Control", "T1", "T2"), each = 20)))
#' C = rbind("T1-C" = c(0, 1, 0), "T2-C" = c(0, 0, 1), "T2-T1" = c(0, -1, 1))
#' colnames(C) = c("(Intercept)", "gT1", "gT2")
#' stats.contrast(dat, outcome = "y", group = "g", contrast = C)
#' stats.contrast(dat, outcome = "y", group = "g", contrast = C, sigma = 1, abs = TRUE)
#' @export
stats.contrast = function(data, outcome, group, contrast, formula = NULL, sigma = NULL, null = 0, abs = FALSE){
    if(is.null(formula)){formula = reformulate(group,outcome)}
    fit  = lm(formula,data=data)
    beta = coef(fit)
    if(!setequal(names(beta),colnames(contrast))){
        stop("the column names of 'contrast' (",paste(colnames(contrast),collapse=", "),
             ") do not match the coefficients of 'formula' (",paste(names(beta),collapse=", "),")")
    }
    if(is.null(sigma)){
        V = vcov(fit)
    }else{
        V = sigma^2*solve(crossprod(model.matrix(fit)))
    }
    V = V[colnames(contrast),colnames(contrast)]
    z = drop(contrast%*%beta[colnames(contrast)]-null)/sqrt(diag(contrast%*%V%*%t(contrast)))
    if(abs){z = abs(z)}
    z
}

#' @name stats.ptest
#' @title Z test statistics for the difference in two proportions
#' @description Computes, for each intervention arm, the Z test statistic comparing its proportion of successes to the one of the reference (control) arm, using the pooled proportion under the null hypothesis. Only superiority tests are currently available (non-inferiority and equivalence tests of proportions require a restricted estimate of the variance at the margin).
#' @param data the 'MAMSS' ingredient '`data`', a data frame containing the variables described in arguments '`model`' and '`var`' of [mamss].
#' @param outcome the 'MAMSS' ingredient '`outcome`', a string indicating the outcome variable name.
#' @param group the 'MAMSS' ingredient '`group`', a string indicating the grouping variable name.
#' @return [stats.ptest] returns a vector of test statistics, one per intervention arm (in the order of the levels of the grouping variable).
#' @examples
#' set.seed(1)
#' dat = data.frame(y = rbinom(60, 1, rep(c(.3, .5, .3), each = 20)),
#'                  g = factor(rep(c("Control", "T1", "T2"), each = 20)))
#' stats.ptest(dat, outcome = "y", group = "g")
#' @export
stats.ptest = function (data, outcome, group){
    sum.arm = tapply(data[, outcome], data[, group], sum)
    n.arm   = tapply(data[, outcome], data[, group], length)
    mu.arm  = sum.arm/n.arm
    p.hat   = sum(sum.arm)/sum(n.arm)
    (mu.arm[-1] - mu.arm[1])/
        sqrt(p.hat*(1-p.hat)*(1/n.arm[-1] + 1/n.arm[1]))
}


# ----- EFFICACY, ARMS -----

#' @name eff.arm.simple
#' @title Simple arm efficacy stop
#' @description Stops an arm for efficacy at a given look when its test statistic is greater (or smaller, depending on argument `alternative`) than the efficacy limit of that look.
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @param look the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to J, J denoting the number of looks).
#' @param alternative the 'MAMSS' ingredient '`alternative`', a string or a vector of strings (one per active target parameter) indicating the direction of the alternative hypothesis, either 'greater' or 'less'.
#' @param active the 'MAMSS' ingredient '`active`', a logical vector with one value per target parameter indicating the target parameters still active (used to select the columns of `lim` when `lim` is a matrix). Default `NULL` corresponds to all arms being active.
#' @param lim the efficacy cut-off values, either a vector of length J (one value per look, shared by all target parameters) or a J x n.target matrix (one value per look and target parameter), typically defined by using \link[MAMS]{mams}. Limits are on the raw scale of the test statistic. A NA limit means no stop at that look.
#' @return [eff.arm.simple] returns a logical vector indicating, for each active target parameter, if efficacy is declared.
#' @seealso [fut.arm.simple]
#' @examples
#' eff.arm.simple(stats = c(2.9, 1.2), look = 1, lim = c(2.7, 2.2), alternative = "greater")
#' eff.arm.simple(stats = c(-2.9, 1.2), look = 1, lim = -c(2.7, 2.2), alternative = "less")
#' # arm-specific limits (J = 2 looks x K = 2 arms)
#' eff.arm.simple(stats = c(2.9, 2.9), look = 1, lim = cbind(c(2.7, 2.2), c(3, 2.2)),
#'                alternative = "greater")
#' @export
eff.arm.simple = function(stats, look, lim, alternative, active = NULL){
    if(any(is.na(match(alternative,c("greater","less"))))){stop("either greater or less")}
    if(is.matrix(lim)){
        if(is.null(active)){active = rep(TRUE,ncol(lim))}
        limw = lim[look,active]
    }else{
        limw = rep(lim[look],length(stats))
    }
    sgn = ifelse(alternative=="greater",1,-1)
    out = sgn*stats > sgn*limw
    out[is.na(limw)] = FALSE
    out
}


#' @name eff.arm.holm
#' @title Holm step-down arm efficacy stop
#' @description Stops arms for efficacy at a given look using the Holm step-down procedure across the active intervention arms. The test statistics are converted to one-sided p-values assuming a standard normal distribution under the null (`pnorm(-stats)` for `alternative = "greater"`, `pnorm(stats)` for `"less"`). With m active arms and ordered p-values p(1) <= ... <= p(m), efficacy is declared for arms (1), ..., (i) as long as p(i) <= alpha/(m - i + 1), alpha being the nominal level of the current look; the procedure stops at the first non-significant p-value.
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @param look the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to J, J denoting the number of looks).
#' @param alternative the 'MAMSS' ingredient '`alternative`', a string or a vector of strings (one per active target parameter) indicating the direction of the alternative hypothesis, either 'greater' or 'less'.
#' @param alpha a vector of length J of nominal one-sided significance levels, one per look (for example, `pnorm(-mams.fit$u)` or increments of an alpha-spending function). A NA level means no stop at that look.
#' @return [eff.arm.holm] returns a logical vector indicating, for each active target parameter, if efficacy is declared.
#' @details The number of hypotheses m is the number of arms still active at the current look: arms stopped earlier, for efficacy or futility, are no longer counted. Dropping arms for futility therefore relaxes the Holm thresholds of the remaining arms. 
#' @seealso [eff.arm.simple]
#' @examples
#' # 3 active arms, one-sided level 0.025 at look 1
#' eff.arm.holm(stats = c(2.5, 2.3, 0.4), look = 1, alpha = c(0.025, 0.025),
#'              alternative = "greater")
#' # same decisions as stats::p.adjust
#' p.adjust(pnorm(-c(2.5, 2.3, 0.4)), method = "holm") <= 0.025
#' @export
eff.arm.holm = function(stats, look, alpha, alternative){
    if(any(is.na(match(alternative,c("greater","less"))))){stop("either greater or less")}
    out = rep(FALSE,length(stats))
    if(is.na(alpha[look])){return(out)}
    sgn   = ifelse(alternative=="greater",1,-1)
    pval  = pnorm(-sgn*stats)
    pval[is.na(pval)] = 1
    m     = length(pval)
    ord   = order(pval)
    for(iw in 1:m){# iw=1
        if(pval[ord[iw]] <= alpha[look]/(m-iw+1)){
            out[ord[iw]] = TRUE
        }else{
            break
        }
    }# end iw
    out
}


#' @name eff.arm.nostop
#' @title No arm-specific efficacy stop
#' @description Never stops an arm for efficacy (useful, for example, for futility-only designs).
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @return [eff.arm.nostop] returns a logical vector of FALSE values, one per active target parameter.
#' @details Note that an alternative is to use [eff.arm.simple] with NA limits at the looks without stopping.
#' @examples
#' eff.arm.nostop(stats = c(2.9, 1.2))
#' @export
eff.arm.nostop = function(stats){
    rep(FALSE, length(stats))
}


# ----- EFFICACY, TRIAL -----

#' @name eff.trial.all
#' @title Trial efficacy stop when all arms are effective
#' @description Stops the trial for efficacy if *all* target parameters reached efficacy at the look of interest or before.
#' @param eff.target the 'MAMSS' ingredient '`eff.target`' corresponding to a \link[base]{logical} vector with one value per target parameter (i.e., of length `length(which)`, or `nrow(which)` when `which` is a contrast matrix) indicating if efficacy was reached for each target parameter at that stage or at a previous stage.
#' @return [eff.trial.all] returns a logical constant.
#' @examples
#' eff.trial.all(eff.target = c(TRUE, FALSE))
#' @export
eff.trial.all = function(eff.target){all(eff.target)}

#' @name eff.trial.any
#' @title Trial efficacy stop when at least one arm is effective
#' @description Stops the trial for efficacy if *at least one* target parameter reached efficacy at the look of interest or before.
#' @param eff.target the 'MAMSS' ingredient '`eff.target`' corresponding to a \link[base]{logical} vector with one value per target parameter (i.e., of length `length(which)`, or `nrow(which)` when `which` is a contrast matrix) indicating if efficacy was reached for each target parameter at that stage or at a previous stage.
#' @return [eff.trial.any] returns a logical constant.
#' @examples
#' eff.trial.any(eff.target = c(TRUE, FALSE))
#' @export
eff.trial.any = function(eff.target){any(eff.target)}


# ----- FUTILITY, ARMS -----

#' @name fut.arm.simple
#' @title Simple arm futility stop
#' @description Stops an arm for futility at a given look when its test statistic is smaller (or greater, depending on argument `alternative`) than the futility limit of that look.
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @param look the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to J, J denoting the number of looks).
#' @param alternative the 'MAMSS' ingredient '`alternative`', a string or a vector of strings (one per active target parameter) indicating the direction of the alternative hypothesis, either 'greater' or 'less'.
#' @param active the 'MAMSS' ingredient '`active`', a logical vector with one value per target parameter indicating the target parameters still active (used to select the columns of `lim` when `lim` is a matrix). Default `NULL` corresponds to all arms being active.
#' @param lim the futility cut-off values, either a vector of length J (one value per look, shared by all target parameters) or a J x n.target matrix (one value per look and target parameter), typically defined by using \link[MAMS]{mams}. Limits are on the raw scale of the test statistic: with `alternative = "less"`, use for example `-mams.fit$l`. A NA limit means no stop at that look.
#' @return [fut.arm.simple] returns a logical vector indicating, for each active target parameter, if futility is declared.
#' @seealso [eff.arm.simple] and [fut.arm.dtl]
#' @examples
#' fut.arm.simple(stats = c(-0.3, 1.2), look = 1, lim = c(0, 2.2), alternative = "greater")
#' @export
fut.arm.simple = function(stats, look, lim, alternative, active = NULL){
    if(any(is.na(match(alternative,c("greater","less"))))){stop("either greater or less")}
    if(is.matrix(lim)){
        if(is.null(active)){active = rep(TRUE,ncol(lim))}
        limw = lim[look,active]
    }else{
        limw = rep(lim[look],length(stats))
    }
    sgn = ifelse(alternative=="greater",1,-1)
    out = sgn*stats < sgn*limw
    out[is.na(limw)] = FALSE
    out
}

#' @name fut.arm.nostop
#' @title No arm-specific futility stop
#' @description Never stops an arm for futility.
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @return [fut.arm.nostop] returns a logical vector of FALSE values, one per active target parameter.
#' @details Note that an alternative is to use [fut.arm.simple] with NA limits at the looks without stopping.
#' @examples
#' fut.arm.nostop(stats = c(-0.3, 1.2))
#' @export
fut.arm.nostop = function(stats){
    rep(FALSE, length(stats))
}


#' @name fut.arm.dtl
#' @title 'Drop the loser' arm futility stop
#' @description At looks with a NA futility limit, keeps the `n.keep[look]` best active arms and stops the others ('losers') for futility. At looks with a non-NA limit (typically the last one), stops an arm for futility when its test statistic is smaller (or greater, depending on argument `alternative`) than the limit.
#' @param stats the 'MAMSS' ingredient '`stats`', the vector of test statistics of the active target parameters at the current look.
#' @param look the 'MAMSS' ingredient '`look`', the current look (a scalar from 1 to J, J denoting the number of looks).
#' @param alternative the 'MAMSS' ingredient '`alternative`', a string or a vector of strings (one per active target parameter) indicating the direction of the alternative hypothesis, either 'greater' or 'less'.
#' @param active the 'MAMSS' ingredient '`active`', a logical vector with one value per target parameter indicating the target parameters still active (used to select the columns of `lim` when `lim` is a matrix). Default `NULL` corresponds to all arms being active.
#' @param lim the futility cut-off values, either a vector of length J or a J x n.target matrix (see [fut.arm.simple]), defined, for example, by using \link[MAMS]{mams} with `method = "dtl"`. In the 'drop the loser' setting, only the last look should have a non-NA limit value.
#' @param n.keep a vector of integers of length J indicating the number of arms to keep at each look (to be indicated in `fut.arm.control`). Its last value is ignored as futility at look J is defined based on the Jth futility limit.
#' @return [fut.arm.dtl] returns a logical vector indicating, for each active target parameter, if futility is declared.
#' @seealso [fut.arm.simple]
#' @examples
#' fut.arm.dtl(stats = c(0.5, 1.8, 1.1), look = 1, lim = c(NA, 2.1), n.keep = c(1, 1),
#'             alternative = "greater")
#' @export
fut.arm.dtl = function(stats, look, lim, n.keep, alternative, active = NULL){
    if(any(n.keep<1,na.rm=TRUE)){stop("n.keep elements should be > 0")}
    if(NROW(lim)!=length(n.keep)){stop("n.keep and lim should have the same number of looks")}
    if(any(is.na(match(alternative,c("greater","less"))))){stop("either greater or less")}
    if(is.matrix(lim)){
        if(is.null(active)){active = rep(TRUE,ncol(lim))}
        limw = lim[look,active]
    }else{
        limw = rep(lim[look],length(stats))
    }
    sgn = rep_len(ifelse(alternative=="greater",1,-1), length(stats))
    if(all(is.na(limw))){
        cutoff = (sgn*stats)[order(sgn*stats,decreasing=TRUE)][n.keep[look]]
        out    = sgn*stats < cutoff
    }else{
        out    = sgn*stats < sgn*limw
        out[is.na(limw)] = FALSE
    }
    out
}



# ----- FUTILITY, TRIAL -----

#' @name fut.trial.all
#' @title Trial futility stop when all arms are futile
#' @description Stops the trial for futility if *all* target parameters reached futility at the look of interest or before.
#' @param fut.target the 'MAMSS' ingredient '`fut.target`' corresponding to a \link[base]{logical} vector with one value per target parameter (i.e., of length `length(which)`, or `nrow(which)` when `which` is a contrast matrix) indicating if futility was declared for each target parameter at that stage or at a previous stage.
#' @return [fut.trial.all] returns a logical constant.
#' @examples
#' fut.trial.all(fut.target = c(TRUE, TRUE))
#' @export
fut.trial.all = function(fut.target){all(fut.target)}


