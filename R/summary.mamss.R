#' @name summary.mamss
#' @title Summary function for 'MAMSS' outputs
#' @description Summary method function for objects of class 'mamss'. It returns an object of class 'summary.mamss', printed by [print.summary.mamss], whose tables can be saved and reused.
#' @param object An object of class 'mamss' (i.e., output of the function [mamss]).
#' @param extended An integer (0 or 1) or a logical (`FALSE` or `TRUE`) indicating if a standard (`extended = 0` or `FALSE`) or extended output (`extended = 1` or `TRUE`, adding the efficacy and futility probabilities per look, the distribution of the sample size per group and the stopping scenarios) should be returned. Default to `NULL`, in which case the extended output is returned if the argument `extended` of [mamss] used when generating `object` was larger than 0.
#' @param ... Additional arguments affecting the summary produced.
#' @details The efficacy probabilities of the target parameters are reported with 95% Monte Carlo confidence intervals (binomial quantiles over the `n.sim` trials). The cumulative probabilities of efficacy and futility stops are reported for each look, for each target parameter and for at least one and all target parameters, and, for efficacy, for the first target parameter being declared effective with the best test statistic (see below). Under H1, except when `which` is a contrast matrix, the probability that the first target parameter is declared effective with the best test statistic (largest, or smallest when `alternative = "less"`) among the target parameters analysed at the same look is also reported. When the controls of `eff.arm` and `fut.arm` contain a numeric element `lim`, the stopping limits are reported per look.
#' @returns An object of class 'summary.mamss', i.e. a list with the elements `call`, `n.sim` (number of Monte Carlo trials), `variables`, `model`, `beta`, `target` (contrast matrix and target values, only when `which` of [mamss] is a contrast matrix), `group` (sample size per look and arm), `limits` (stopping limits per look, if available), `extended` (0 or 1), `dropout` (logical, whether a dropout function was used), `cumulative` (lists `efficacy` and `futility` of cumulative probabilities per look under H0 and/or H1, `efficacy` including the row '... is best' of the first target parameter, except when `which` is a contrast matrix), and, for each evaluated hypothesis (`H0` and/or `H1`), a list with the elements `target` (with 95% Monte Carlo confidence intervals of the efficacy probabilities), `best` (under H1, except when `which` is a contrast matrix: probability that the first target is declared effective with the best statistic, with its 95% Monte Carlo confidence interval) and, if `extended > 0`, `efficacy`, `futility`, `sample.sizes` (distribution of the number of recruited and observed participants per group, side by side) and `scenario`.
#' @seealso [mamss()], the function generating S3 objects of class 'mamss', and [print.summary.mamss].
#' @examples
#' sim = mamss(model = outcome ~ intervention,
#'             var = list(outcome = rNO, intervention = alloc.fixed),
#'             coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 100,
#'             n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
#'             stats = stats.ztest, stats.control = list(sigma = 1),
#'             eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
#'             eff.trial = eff.trial.any,
#'             fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
#'             computation = "sequential")
#' summary(sim)
#' res = summary(sim, extended = TRUE)
#' res$H1$efficacy
#' @export
summary.mamss = function(object, extended = NULL, ...){
    if(is.null(extended)){
        extended = as.numeric(object$par$extended > 0)
    }
    if(!(is.numeric(extended) || is.logical(extended)) || length(extended) != 1 || is.na(extended) ||
       !is.element(as.numeric(extended), 0:1)){
        stop("'extended' should be 0, 1, TRUE or FALSE")
    }
    # variables: generating functions as named in the call
    if(is.call(object$call$var)){
        variables = vapply(as.list(object$call$var)[-1],function(x){paste(deparse(x),collapse="")},"")
    }else{
        variables = vapply(object$call$var,function(x){
            if(is.function(x)){"<function>"}else{paste(deparse(x),collapse="")}},"")
    }
    res           = list()
    res$call      = object$call
    res$n.sim     = length(object$par$seed)
    res$variables = variables
    res$model     = object$model
    res$beta      = object$beta
    res$target    = if(isTRUE(object$par$contrast)){object$target}else{NULL}
    res$group     = object$par$group
    res$extended  = as.numeric(extended)
    res$dropout   = isTRUE(object$par$dropout)
    n.sim   = res$n.sim
    id.look = object$look
    n.look  = nrow(id.look)
    ci.fun  = function(p){qbinom(c(0.025,0.975),n.sim,p)/n.sim}
    # stopping limits per look (numeric element 'lim' of the controls)
    lim.fun = function(ctrl,lab){
        lim = ctrl$lim
        if(!is.numeric(lim)){return(NULL)}
        if(is.matrix(lim)){
            out  = as.data.frame(t(lim))
            arms = object$par$group$id[!object$par$group$reference]
            if(!is.null(colnames(lim))){
                namesw = colnames(lim)
            }else{
                if(ncol(lim)==length(arms)){namesw = arms}else{namesw = seq_len(ncol(lim))}
            }
            rownames(out) = paste(lab,namesw)
        }else{
            out = as.data.frame(t(lim))
            rownames(out) = lab
        }
        if(ncol(out)==n.look){colnames(out) = id.look$id}
        out
    }
    res$limits = rbind(lim.fun(object$par$eff.arm.control,"Efficacy"),lim.fun(object$par$fut.arm.control,"Futility"))
    res$cumulative = list(efficacy=list(),futility=list())
    for(hw in c("H0","H1")){# hw="H0"
        if(object$par[[hw]]){
            objectw = object[[hw]]
            out     = list()
            temp    = rbind(objectw$target$par,objectw$target$global)
            if(all(temp$both==0)){temp = temp[,colnames(temp)!="both"]}
            if(all(temp$'0/0'==0)){temp = temp[,colnames(temp)!="0/0"]}
            ci     = t(sapply(temp$efficacy,ci.fun))
            pos    = which(colnames(temp)=="efficacy")
            namesw = c(colnames(temp)[1:pos],"CI95.lower","CI95.upper",colnames(temp)[-(1:pos)])
            temp   = cbind(temp[,1:pos],ci[,1],ci[,2],temp[,-(1:pos),drop=FALSE])
            colnames(temp) = namesw
            temp[,1][-(1:nrow(objectw$target$par))] = ""
            out$target = temp
            # cumulative efficacy and futility probabilities per look
            look = objectw$decision$look
            type = objectw$decision$type
            ids  = objectw$target$par$id
            # first target declared effective with the best statistic
            sgn  = ifelse(objectw$target$par$alternative=="less",-1,1)
            stat = objectw$decision$stats*sgn
            is.best = !isTRUE(object$par$contrast)
            best = if(!is.best){NULL}else{sapply(1:ncol(type),function(rw){
                if(!is.element(type[1,rw],c(1,3))){return(FALSE)}
                same = which(look[,rw]==look[1,rw])
                stat[1,rw]>=max(stat[same,rw],na.rm=TRUE)
            })}
            for(ew in c("efficacy","futility")){# ew="efficacy"
                codes = if(ew=="efficacy"){c(1,3)}else{c(2,3)}
                mx.stop = matrix(is.element(type,codes),nrow=nrow(type))
                tabw    = t(sapply(1:n.look,function(jw){
                    stopw = mx.stop&!is.na(look)&look<=jw
                    out   = c(rowMeans(stopw),mean(apply(stopw,2,any)),mean(apply(stopw,2,all)))
                    if(ew=="efficacy" && is.best){
                        out = append(out,mean(best&look[1,]<=jw),after=length(ids)+1)
                    }
                    out
                }))
                tabw = as.data.frame(t(tabw))
                colnames(tabw) = id.look$id
                rownames(tabw) = c(ids,"At least one",if(ew=="efficacy" && is.best){paste0(ids[1]," is best")},"All")
                res$cumulative[[ew]][[hw]] = tabw
            }
            if(hw=="H1" && is.best){
                prob.best = mean(best)
                out$best = c(probability=prob.best,CI95.lower=ci.fun(prob.best)[1],CI95.upper=ci.fun(prob.best)[2])
                names(out$best)[1] = paste0(ids[1]," is best")
            }
            if(res$extended>0){
                temp = rbind(objectw$efficacy$par,objectw$efficacy$global)
                temp[,1][-(1:nrow(objectw$efficacy$par))] = ""
                out$efficacy = temp
                temp = rbind(objectw$futility$par,objectw$futility$global)
                temp[,1][-(1:nrow(objectw$futility$par))] = ""
                out$futility = temp
                ss.fun = function(temp){
                    temp = cbind(temp,Total=apply(temp,1,sum))
                    temp = data.frame(pos      = 1:ncol(temp),
                                      id       = colnames(temp),
                                      'ESS'    = round(apply(temp,2,mean),2),
                                      'St.Dev' = round(sqrt(apply(temp,2,var)),2),
                                      'q10'    = apply(temp,2,quantile,probs=0.1),
                                      'q50'    = apply(temp,2,quantile,probs=0.5),
                                      'q90'    = apply(temp,2,quantile,probs=0.9))
                    colnames(temp)[c(1,5:7)] = c("",paste0("q(",c(0.1,0.5,0.9),")"))
                    temp[,1][nrow(temp)] = ""
                    temp
                }
                rec = ss.fun(objectw$sample$recruited)
                obs = ss.fun(objectw$sample$observed)
                colnames(rec)[-(1:2)] = paste0(colnames(rec)[-(1:2)]," (recruited)")
                colnames(obs)[-(1:2)] = paste0(colnames(obs)[-(1:2)]," (observed)")
                out$sample.sizes = cbind(rec,obs[,-(1:2)])
                colnames(out$sample.sizes)[1] = ""
                out$scenario = objectw$scenario
                out$any.both = any(objectw$scenario[,objectw$target$par$id]==3)
            }
            res[[hw]] = out
        }
    }
    class(res) = "summary.mamss"
    res
}


#' @name print.summary.mamss
#' @title Print function for 'summary.mamss' objects
#' @description Print method function for objects of class 'summary.mamss' (i.e., output of the function [summary.mamss]).
#' @param x An object of class 'summary.mamss'.
#' @param ... Additional arguments affecting the print produced.
#' @returns Prints the summary and returns `x` invisibly.
#' @seealso [summary.mamss()].
#' @examples
#' sim = mamss(model = outcome ~ intervention,
#'             var = list(outcome = rNO, intervention = alloc.fixed),
#'             coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 100,
#'             n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
#'             stats = stats.ztest, stats.control = list(sigma = 1),
#'             eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
#'             eff.trial = eff.trial.any,
#'             fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
#'             computation = "sequential")
#' print(summary(sim, extended = TRUE))
#' @export
print.summary.mamss = function(x, ...){
    cat("\n")
    cli_h1("MAMS Simulation")
    cat("  (",x$n.sim," Monte Carlo samples)\n",sep="")
    cat("\n")
    cli_h3("Variables:")
    for(iw in seq_along(x$variables)){
        cat("  *",names(x$variables)[iw],":",x$variables[iw],"\n")
    }
    cat("\n")
    cli_h3("Model: ")
    for(pw in 1:nrow(x$model)){
        if(x$model$model[pw]!="~1"){
            cat("  *",format(x$model$id)[pw],": ",x$model$model[pw],
                " (with",x$model$link[pw],"link)\n")
        }
    }
    cat("\n")
    cli_h3("Mean parameter values:\n")
    temp = x$beta
    colnames(temp)[1] = ""
    print(temp,row.names=FALSE)
    if(!is.null(x$target)){
        cat("\n")
        cli_h3("Target contrasts:\n")
        temp = x$target
        colnames(temp)[1] = ""
        print(temp,row.names=FALSE)
    }
    cat("\n")
    cli_h3("Sample size per look and arm:\n")
    temp = x$group
    colnames(temp)[1] = ""
    print(temp,row.names=FALSE)
    if(!is.null(x$limits)){
        cat("\n")
        cli_h3("Stopping limits per look:\n")
        print(x$limits)
    }
    for(hw in c("H0","H1")){# hw="H0"
        if(!is.null(x[[hw]])){
            xw = x[[hw]]
            cat("\n\n")
            if(hw=="H0"){
                cli_h2("\n H0: Under the null hypothesis\n")
            }else{
                cli_h2("\n H1: Under the alternative hypothesis\n")
            }
            cat("\n")
            cli_h3("Target parameters:\n")
            print(xw$target,row.names=FALSE)
            cat("  (CI95: 95% Monte Carlo confidence interval of the efficacy probability)\n")
            if(!is.null(xw$best)){
                cat("\n  Probability that",sub(" is best","",names(xw$best)[1]),
                    "is declared effective with the best test statistic:",
                    round(xw$best[1],4),paste0("[",round(xw$best[2],4),", ",round(xw$best[3],4),"]"),"\n")
            }
            if(x$extended > 0){
                cat("\n")
                cli_h3("Efficacy:\n")
                print(xw$efficacy,row.names=FALSE)
                cat("\n")
                cli_h3("Futility:\n")
                print(xw$futility,row.names=FALSE)
                cat("\n")
                if(isTRUE(x$dropout)){
                    cli_h3("Number of recruited and observed (non-dropout) participants per group:\n")
                    temp   = xw$sample.sizes
                    pos    = which(grepl("(recruited)",colnames(temp),fixed=TRUE))
                    namesw = colnames(temp)
                    temp   = cbind(temp[,c(1:2,pos)],"|",temp[,-c(1:2,pos)])
                    colnames(temp) = sub(" (observed)","",sub(" (recruited)","",c(namesw[c(1:2,pos)],"|",namesw[-c(1:2,pos)]),fixed=TRUE),fixed=TRUE)
                    print(temp,row.names=FALSE)
                    cat("  (left of '|': recruited participants, right of '|': observed participants)\n")
                }else{
                    cli_h3("Sample size per group:\n")
                    temp = xw$sample.sizes[,!grepl("(observed)",colnames(xw$sample.sizes),fixed=TRUE)]
                    colnames(temp) = sub(" (recruited)","",colnames(temp),fixed=TRUE)
                    colnames(temp)[1] = ""
                    print(temp,row.names=FALSE)
                }
                cat("\n")
                cli_h3("Scenarios:\n")
                print(xw$scenario,row.names=FALSE)
                cat(" where 0 = no stop (including degenerated 0/0 cases),\n       1 = efficacy stop,\n       2 = futility stop\n")
                if(xw$any.both){
                    cat(",\n       3 = simultaneous efficacy and futility stops")
                }else{
                    cat("\n")
                }
            }
        }
    }
    for(ew in c("efficacy","futility")){# ew="efficacy"
        tabs = x$cumulative[[ew]]
        if(length(tabs)>0){
            cat("\n\n")
            cli_h2(paste0("\n Cumulative probabilities of ",ew," stops per look\n"))
            cat("\n")
            out = NULL
            for(hw in names(tabs)){# hw="H0"
                temp = round(tabs[[hw]],4)
                colnames(temp) = paste0(hw,": ",colnames(temp))
                out = if(is.null(out)){temp}else{cbind(out,"|"="|",temp)}
            }
            print(out)
        }
    }
    cli_h1("")
    cat("\n")
    invisible(x)
}
